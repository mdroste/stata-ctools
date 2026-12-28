/*
 * cmerge_rows.c - plan the rows of the merged data (see cmerge_rows.h)
 */
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "stplugin.h"
#include "ctools_config.h"
#include "ctools_threads.h"
#include "ctools_sort_pairs.h"
#include "cmerge_rows.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#define CM_ROWS_MAX_KEYS 32
#define CM_ROWS_MAX_PARTS 64
/* Rows (both sides) another worker should bring */
#ifndef CM_ROWS_PER_PART
#define CM_ROWS_PER_PART 32768
#endif

void cmerge_rows_free(cmerge_rows *r)
{
    free(r->mrow);
    free(r->urow);
    memset(r, 0, sizeof(*r));
}

static int rows_parts(size_t rows)
{
    int threads = ctools_get_max_threads();
    size_t want = rows / CM_ROWS_PER_PART;
    if (threads < 1) threads = 1;
    if (want > (size_t)threads) want = (size_t)threads;
    if (want > CM_ROWS_MAX_PARTS) want = CM_ROWS_MAX_PARTS;
    return want > 1 ? (int)want : 1;
}

/* The first item of part p of n items in `parts` */
static size_t part_at(size_t n, int parts, int p)
{
    return n / (size_t)parts * (size_t)p + n % (size_t)parts * (size_t)p / (size_t)parts;
}

static int32_t *rows_alloc(size_t n)
{
    return (int32_t *)ctools_safe_malloc2(n ? n : 1, sizeof(int32_t));
}

/* What of keep applies once the results are counted: a result of needs_all
 * that occurs keeps every row. Sets out->filtered. */
static int rows_keep(cmerge_rows *out, int keep, int needs_all)
{
    const int present = (out->n_master ? CMERGE_KEEP_MASTER : 0) | (out->n_using ? CMERGE_KEEP_USING : 0) |
                        (out->n_match ? CMERGE_KEEP_MATCH : 0);
    if (present & needs_all) keep = CMERGE_KEEP_ALL;
    out->filtered = (present & ~keep) != 0;
    return keep;
}

/* ------------------------------------------------------------------ keys */

typedef struct {
    int nkeys, single;
    unsigned char is_str[CM_ROWS_MAX_KEYS];
    const double *mnum[CM_ROWS_MAX_KEYS], *unum[CM_ROWS_MAX_KEYS];
    char *const *mstr[CM_ROWS_MAX_KEYS];
    char *const *ustr[CM_ROWS_MAX_KEYS];
} rows_keys;

/* Numbers compare as doubles (missing values are doubles above all others, in
 * their own order), strings bytewise, NULL as empty. */
static inline int cmp_num(double x, double y) { return (x > y) - (x < y); }
static inline int cmp_str(const char *x, const char *y)
{
    int c = strcmp(x ? x : "", y ? y : "");
    return (c > 0) - (c < 0);
}
static inline int cmp_mu(const rows_keys *K, size_t m, size_t u)
{
    if (K->single) return cmp_num(K->mnum[0][m], K->unum[0][u]);
    for (int k = 0; k < K->nkeys; k++) {
        int c = K->is_str[k] ? cmp_str(K->mstr[k][m], K->ustr[k][u])
                             : cmp_num(K->mnum[k][m], K->unum[k][u]);
        if (c) return c;
    }
    return 0;
}
static inline int same_m(const rows_keys *K, size_t a, size_t b)
{
    for (int k = 0; k < K->nkeys; k++)
        if (K->is_str[k] ? cmp_str(K->mstr[k][a], K->mstr[k][b]) != 0
                         : K->mnum[k][a] != K->mnum[k][b])
            return 0;
    return 1;
}
static inline int same_u(const rows_keys *K, size_t a, size_t b)
{
    for (int k = 0; k < K->nkeys; k++)
        if (K->is_str[k] ? cmp_str(K->ustr[k][a], K->ustr[k][b]) != 0
                         : K->unum[k][a] != K->unum[k][b])
            return 0;
    return 1;
}

static int side_unique(const rows_keys *K, int master, size_t n, int parts)
{
    int dup = 0;
    if (n < 2) return 1;
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(parts) reduction(|:dup) if (parts > 1)
#endif
    for (int p = 0; p < parts; p++) {
        size_t lo = 1 + part_at(n - 1, parts, p), hi = 1 + part_at(n - 1, parts, p + 1);
        for (size_t i = lo; i < hi && !dup; i++)
            if (master ? same_m(K, i - 1, i) : same_u(K, i - 1, i)) dup = 1;
    }
    (void)parts;
    return !dup;
}

/* 1 when no two rows of sorted keys are equal */
int cmerge_rows_unique(const stata_data *keys, int nkeys)
{
    rows_keys K;
    memset(&K, 0, sizeof(K));
    if (nkeys < 1 || nkeys > CM_ROWS_MAX_KEYS) return 0;
    K.nkeys = nkeys;
    for (int k = 0; k < nkeys; k++) {
        K.is_str[k] = keys->vars[k].type == STATA_TYPE_STRING;
        if (K.is_str[k]) K.ustr[k] = keys->vars[k].data.str;
        else K.unum[k] = keys->vars[k].data.dbl;
    }
    return side_unique(&K, 0, keys->nobs, rows_parts(keys->nobs));
}

/* ------------------------------------------------------ join of sorted keys */

typedef struct {
    size_t n1, n2, n3;  /* rows by result */
    size_t t3;          /* matched rows beyond the first one of a master observation */
} part_count;

static size_t part_tail(const part_count *c, int keep)
{
    return (keep & CMERGE_KEEP_USING ? c->n2 : 0) + (keep & CMERGE_KEEP_MATCH ? c->t3 : 0);
}

/* Walk master rows [m0, m1) and using rows [u0, u1) of whole key groups in
 * key order. Without emit: first[m] receives the first using row of master
 * row m (-1 none) and *c the counts. With emit: the kept rows beyond each
 * master row's first one go to mout/uout, in key order. */
static inline size_t walk_part(const rows_keys *K, cmerge_type_t type, size_t m0, size_t m1,
                               size_t u0, size_t u1, int keep, int emit, int32_t *first,
                               part_count *c, int32_t *mout, int32_t *uout)
{
    size_t mi = m0, ui = u0, at = 0, n1 = 0, n2 = 0, n3 = 0, t3 = 0;
    int u_used = 0; /* m:1: the current using row met a master row */
    const int ktail2 = (keep & CMERGE_KEEP_USING) != 0, ktail3 = (keep & CMERGE_KEEP_MATCH) != 0;
#define TAIL(m, u, kept)                     \
    do {                                     \
        if (emit && (kept)) {                \
            mout[at] = (int32_t)(m);         \
            uout[at++] = (int32_t)(u);       \
        }                                    \
    } while (0)
    while (mi < m1 && ui < u1) {
        int cmp = cmp_mu(K, mi, ui);
        if (cmp < 0) {
            if (!emit) first[mi] = -1;
            n1++;
            mi++;
        } else if (cmp > 0) {
            if (!u_used) {
                n2++;
                TAIL(-1, ui, ktail2);
            }
            u_used = 0;
            ui++;
        } else if (type == MERGE_1_1) {
            if (!emit) first[mi] = (int32_t)ui;
            n3++;
            mi++;
            ui++;
        } else if (type == MERGE_M_1) {
            if (!emit) first[mi] = (int32_t)ui;
            n3++;
            mi++;
            u_used = 1;
        } else {
            /* 1:m, m:m: the group's rows pair in order; the shorter side
             * repeats its last row */
            size_t me = mi + 1, ue = ui + 1;
            if (type == MERGE_M_M)
                while (me < m1 && same_m(K, mi, me)) me++;
            while (ue < u1 && same_u(K, ui, ue)) ue++;
            size_t mc = me - mi, uc = ue - ui;
            for (size_t i = 0; !emit && i < mc; i++)
                first[mi + i] = (int32_t)(ui + (i < uc ? i : uc - 1));
            for (size_t i = mc; i < uc; i++) TAIL(me - 1, ui + i, ktail3);
            n3 += mc > uc ? mc : uc;
            t3 += uc > mc ? uc - mc : 0;
            mi = me;
            ui = ue;
        }
    }
    for (; mi < m1; mi++) {
        if (!emit) first[mi] = -1;
        n1++;
    }
    if (ui < u1 && u_used) ui++;
    for (; ui < u1; ui++) {
        n2++;
        TAIL(-1, ui, ktail2);
    }
#undef TAIL
    if (!emit) {
        c->n1 = n1;
        c->n2 = n2;
        c->n3 = n3;
        c->t3 = t3;
    }
    return at;
}

/* Keep only the kept first rows of sorted master rows [0, M), in place: parts
 * move down in order, so a part's destination never passes its source. */
static int first_rows_keep(int32_t **mrow, int32_t **urow, size_t M, size_t extra, int keep, int parts,
                           size_t *kept_out)
{
    size_t at[CM_ROWS_MAX_PARTS + 1];
    const int32_t *m = *mrow, *u = *urow;
    const int k1 = (keep & CMERGE_KEEP_MASTER) != 0, k3 = (keep & CMERGE_KEEP_MATCH) != 0;
    at[0] = 0;
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(parts) if (parts > 1)
#endif
    for (int p = 0; p < parts; p++) {
        size_t n = 0;
        for (size_t i = part_at(M, parts, p), e = part_at(M, parts, p + 1); i < e; i++)
            n += (size_t)(u[i] < 0 ? k1 : k3);
        at[p + 1] = n;
    }
    for (int p = 0; p < parts; p++) at[p + 1] += at[p];
    const size_t kept = at[parts];
    int32_t *m2 = rows_alloc(kept + extra), *u2 = rows_alloc(kept + extra);
    if (!m2 || !u2) {
        free(m2);
        free(u2);
        return CMERGE_ROWS_MEMORY;
    }
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(parts) if (parts > 1)
#endif
    for (int p = 0; p < parts; p++) {
        size_t d = at[p];
        for (size_t i = part_at(M, parts, p), e = part_at(M, parts, p + 1); i < e; i++) {
            if (!(u[i] < 0 ? k1 : k3)) continue;
            m2[d] = m[i];
            u2[d++] = u[i];
        }
    }
    free(*mrow);
    free(*urow);
    *mrow = m2;
    *urow = u2;
    *kept_out = kept;
    return CMERGE_ROWS_OK;
}

/* Rows planned in key order -> master observations in their own order, each
 * with its pairings together, using-only rows last (1:m and m:m) */
static int rows_by_master(cmerge_rows *r, size_t M)
{
    const size_t n = r->n;
    ctools_order_pair_t *pairs = ctools_safe_malloc2(n ? n : 1, sizeof(*pairs));
    int32_t *m2 = rows_alloc(n), *u2 = rows_alloc(n);
    if (!pairs || !m2 || !u2) {
        free(pairs);
        free(m2);
        free(u2);
        return CMERGE_ROWS_MEMORY;
    }
    for (size_t i = 0; i < n; i++) {
        pairs[i].orig_idx = i;
        pairs[i].order_key = r->mrow[i] >= 0 ? (size_t)r->mrow[i] : M + (size_t)r->urow[i];
    }
    ctools_sort_order_pairs(pairs, n);
    for (size_t i = 0; i < n; i++) {
        m2[i] = r->mrow[pairs[i].orig_idx];
        u2[i] = r->urow[pairs[i].orig_idx];
    }
    free(pairs);
    free(r->mrow);
    free(r->urow);
    r->mrow = m2;
    r->urow = u2;
    return CMERGE_ROWS_OK;
}

int cmerge_rows_join(const stata_data *mkeys, const perm_idx_t *mperm, const stata_data *ukeys,
                     int nkeys, cmerge_type_t type, int keep, int needs_all, int preserve_order,
                     cmerge_rows *out)
{
    const size_t M = mkeys->nobs, U = ukeys->nobs;
    memset(out, 0, sizeof(*out));
    if (nkeys < 1 || nkeys > CM_ROWS_MAX_KEYS || M > INT32_MAX || U > INT32_MAX)
        return CMERGE_ROWS_MEMORY;
    rows_keys K;
    memset(&K, 0, sizeof(K));
    K.nkeys = nkeys;
    for (int k = 0; k < nkeys; k++) {
        if (mkeys->vars[k].type != ukeys->vars[k].type) return CMERGE_ROWS_TYPES;
        K.is_str[k] = mkeys->vars[k].type == STATA_TYPE_STRING;
        if (K.is_str[k]) {
            K.mstr[k] = mkeys->vars[k].data.str;
            K.ustr[k] = ukeys->vars[k].data.str;
        } else {
            K.mnum[k] = mkeys->vars[k].data.dbl;
            K.unum[k] = ukeys->vars[k].data.dbl;
        }
    }
    K.single = nkeys == 1 && !K.is_str[0];

    const int parts = rows_parts(M + U);
    /* Every key group is checked, unmatched ones included; a master that is
     * not unique is reported before a using file that is not. */
    if ((type == MERGE_1_1 || type == MERGE_1_M) && !side_unique(&K, 1, M, parts))
        return CMERGE_ROWS_MASTER_DUP;
    if ((type == MERGE_1_1 || type == MERGE_M_1) && !side_unique(&K, 0, U, parts))
        return CMERGE_ROWS_USING_DUP;

    /* Cut at master rows that start a key group and the using rows where
     * their keys begin: every key falls in one part on both sides. */
    size_t mb[CM_ROWS_MAX_PARTS + 1], ub[CM_ROWS_MAX_PARTS + 1];
    mb[0] = ub[0] = 0;
    for (int p = 1; p < parts; p++) {
        size_t b = part_at(M, parts, p);
        if (b < mb[p - 1]) b = mb[p - 1];
        while (b > mb[p - 1] && b < M && same_m(&K, b - 1, b)) b++;
        mb[p] = b;
        size_t lo = ub[p - 1], hi = U;
        if (b >= M) lo = U;
        while (lo < hi) {
            size_t mid = lo + (hi - lo) / 2;
            if (cmp_mu(&K, b, mid) > 0) lo = mid + 1;
            else hi = mid;
        }
        ub[p] = lo;
    }
    mb[parts] = M;
    ub[parts] = U;

    /* At most one row per master row and one more per using row */
    int32_t *mrow = rows_alloc(M + U), *urow = rows_alloc(M + U);
    if (!mrow || !urow) {
        free(mrow);
        free(urow);
        return CMERGE_ROWS_MEMORY;
    }
    part_count count[CM_ROWS_MAX_PARTS];
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 1) num_threads(parts) if (parts > 1)
#endif
    for (int p = 0; p < parts; p++)
        walk_part(&K, type, mb[p], mb[p + 1], ub[p], ub[p + 1], keep, 0, urow, &count[p], NULL, NULL);
    size_t tail = 0, tail_at[CM_ROWS_MAX_PARTS + 1];
    for (int p = 0; p < parts; p++) {
        out->n_master += count[p].n1;
        out->n_using += count[p].n2;
        out->n_match += count[p].n3;
    }
    keep = rows_keep(out, keep, needs_all);
    for (int p = 0; p < parts; p++) {
        tail_at[p] = tail;
        tail += part_tail(&count[p], keep);
    }
    /* the master observation of each first row */
    const int by_master = preserve_order && (type == MERGE_1_1 || type == MERGE_M_1);
    if (by_master && mperm) {
        int32_t *own = rows_alloc(M + U);
        if (!own) {
            free(mrow);
            free(urow);
            return CMERGE_ROWS_MEMORY;
        }
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(parts) if (parts > 1)
#endif
        for (size_t i = 0; i < M; i++) {
            own[mperm[i]] = urow[i];
            mrow[i] = (int32_t)i;
        }
        free(urow);
        urow = own;
    } else {
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(parts) if (parts > 1)
#endif
        for (size_t i = 0; i < M; i++) mrow[i] = mperm ? (int32_t)mperm[i] : (int32_t)i;
    }
    /* The later pairings carry the sorted master row here; map them below. */
    size_t heads = M;
    if ((out->n_master && !(keep & CMERGE_KEEP_MASTER)) || (out->n_match && !(keep & CMERGE_KEEP_MATCH))) {
        int rc = first_rows_keep(&mrow, &urow, M, tail, keep, parts, &heads);
        if (rc) {
            free(mrow);
            free(urow);
            return rc;
        }
    }
    if (tail) {
#ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic, 1) num_threads(parts) if (parts > 1)
#endif
        for (int p = 0; p < parts; p++) {
            const size_t rows = part_tail(&count[p], keep);
            if (!rows) continue;
            int32_t *mo = mrow + heads + tail_at[p], *uo = urow + heads + tail_at[p];
            walk_part(&K, type, mb[p], mb[p + 1], ub[p], ub[p + 1], keep, 1, NULL, NULL, mo, uo);
            if (mperm)
                for (size_t i = 0; i < rows; i++)
                    if (mo[i] >= 0) mo[i] = (int32_t)mperm[mo[i]];
        }
    }
    out->mrow = mrow;
    out->urow = urow;
    out->n = heads + tail;
    if (preserve_order && !by_master) {
        int rc = rows_by_master(out, M);
        if (rc) {
            cmerge_rows_free(out);
            return rc;
        }
    }
    return CMERGE_ROWS_OK;
}

/* ----------------------------------------------------------- direct table */

/* Slots a table may have: this many per row of both sides, and the most */
#define CM_DIRECT_PER_ROW 4
#define CM_DIRECT_FREE 65536
#define CM_DIRECT_MAX ((size_t)1 << 28)
#define CM_MISSING_CODES 27

typedef struct {
    int nkeys;
    double lo[CM_ROWS_MAX_KEYS];
    size_t span[CM_ROWS_MAX_KEYS];    /* integers from lo to the largest */
    size_t extent[CM_ROWS_MAX_KEYS];  /* span, and the missing codes when there are any */
    double missval;
} direct_keys;

/* 0..26 for . .a ... .z, larger for any other value at or above . */
static inline unsigned missing_code(double v)
{
    uint64_t bits;
    memcpy(&bits, &v, sizeof(bits));
    uint64_t d = bits - UINT64_C(0x7FE0000000000000);
    return (d & ((UINT64_C(1) << 40) - 1)) ? 255u : (d >> 40) > 26 ? 255u : (unsigned)(d >> 40);
}

static inline size_t direct_slot(const direct_keys *D, const stata_variable *vars, size_t i)
{
    size_t slot = 0;
    for (int k = 0; k < D->nkeys; k++) {
        double v = vars[k].data.dbl[i];
        size_t s = v < D->missval ? (size_t)(v - D->lo[k]) : D->span[k] + missing_code(v);
        slot = slot * D->extent[k] + s;
    }
    return slot;
}

typedef struct { double lo, hi; int bad, any, miss; } key_range;

static key_range range_of(const double *v, size_t a, size_t b, size_t step, double missval)
{
    key_range r = {0, 0, 0, 0, 0};
    for (size_t i = a; i < b && !r.bad; i += step) {
        double x = v[i];
        if (!(x < missval)) {
            r.miss = 1;
            if (missing_code(x) == 255u) r.bad = 1;
        } else if (!(x >= -9007199254740992.0 && x <= 9007199254740992.0) || x != floor(x)) {
            r.bad = 1;
        } else if (!r.any) {
            r.any = 1;
            r.lo = r.hi = x;
        } else {
            if (x < r.lo) r.lo = x;
            if (x > r.hi) r.hi = x;
        }
    }
    return r;
}

static void range_join(key_range *a, key_range b)
{
    a->bad |= b.bad;
    a->miss |= b.miss;
    if (!b.any) return;
    if (!a->any) {
        a->any = 1;
        a->lo = b.lo;
        a->hi = b.hi;
    } else {
        if (b.lo < a->lo) a->lo = b.lo;
        if (b.hi > a->hi) a->hi = b.hi;
    }
}

/* The combined slots of the keys of both sides, or 0 when a value is not an
 * integer or the slots are too many. The sample can reject a layout early. */
static size_t direct_layout(direct_keys *D, const stata_data *mk, const stata_data *uk, int nkeys,
                            size_t limit, int sampled, int parts)
{
    size_t slots = 1;
    D->nkeys = nkeys;
    D->missval = SV_missval;
    for (int k = 0; k < nkeys; k++) {
        key_range all = {0, 0, 0, 0, 0};
        for (int side = 0; side < 2; side++) {
            const stata_data *d = side ? uk : mk;
            const double *v = d->vars[k].data.dbl;
            const size_t n = d->nobs;
            if (sampled) {
                range_join(&all, range_of(v, 0, n, n / 64 + 1, D->missval));
                /* The loader may already have seen a rare missing key
                 * between the sampled rows. Account for it immediately. */
                if (d->vars[k].missing_state == CTOOLS_MISSING_SOME) all.miss = 1;
                continue;
            }
            key_range part[CM_ROWS_MAX_PARTS];
            const int team = n / CM_ROWS_PER_PART < (size_t)parts ? (int)(n / CM_ROWS_PER_PART) + 1 : parts;
#ifdef _OPENMP
            #pragma omp parallel for schedule(static) num_threads(team) if (team > 1)
#endif
            for (int p = 0; p < team; p++)
                part[p] = range_of(v, part_at(n, team, p), part_at(n, team, p + 1), 1, D->missval);
            for (int p = 0; p < team; p++) range_join(&all, part[p]);
        }
        if (all.bad || (all.any && all.hi - all.lo >= (double)limit)) return 0;
        D->lo[k] = all.any ? all.lo : 0;
        D->span[k] = all.any ? (size_t)(all.hi - all.lo) + 1 : 0;
        /* The full pass recalculates every extent before table allocation. */
        D->extent[k] = D->span[k] + (all.miss ? CM_MISSING_CODES : 0);
        if (D->extent[k] == 0) D->extent[k] = 1;
        if (slots > limit / D->extent[k]) return 0;
        slots *= D->extent[k];
    }
    return slots;
}

/* table[slot] = row + 1 for every row of one side, whose keys must be unique:
 * two rows of one key leave fewer filled slots than rows. Returns 0 then. */
static int table_fill(const direct_keys *D, const stata_data *d, int32_t *table, size_t slots, int parts)
{
    const size_t n = d->nobs;
    size_t filled = 0;
#ifdef _OPENMP
    #pragma omp parallel num_threads(parts) if (parts > 1)
#endif
    {
#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for (size_t i = 0; i < n; i++) {
            int32_t *cell = table + direct_slot(D, d->vars, i);
#if defined(__GNUC__) || defined(__clang__)
            __atomic_store_n(cell, (int32_t)(i + 1), __ATOMIC_RELAXED);
#else
            *cell = (int32_t)(i + 1);
#endif
        }
#ifdef _OPENMP
        #pragma omp for schedule(static) reduction(+:filled)
#endif
        for (size_t s = 0; s < slots; s++) filled += table[s] != 0;
    }
    (void)parts;
    return filled == n;
}

int cmerge_rows_direct(const stata_data *mkeys, const stata_data *ukeys, int nkeys,
                       cmerge_type_t type, int keep, int needs_all, int preserve_order,
                       cmerge_rows *out)
{
    const size_t M = mkeys->nobs, U = ukeys->nobs;
    memset(out, 0, sizeof(*out));
    if ((type != MERGE_1_1 && type != MERGE_M_1) || nkeys < 1 || nkeys > CM_ROWS_MAX_KEYS ||
        M > INT32_MAX - 1 || U > INT32_MAX - 1)
        return CMERGE_ROWS_NOT_DIRECT;
    for (int k = 0; k < nkeys; k++)
        if (mkeys->vars[k].type != STATA_TYPE_DOUBLE || ukeys->vars[k].type != STATA_TYPE_DOUBLE)
            return CMERGE_ROWS_NOT_DIRECT;
    size_t limit = CM_DIRECT_FREE + CM_DIRECT_PER_ROW * (M + U);
    if (limit > CM_DIRECT_MAX) limit = CM_DIRECT_MAX;
    const int parts = rows_parts(M + U);
    direct_keys D;
    if (!direct_layout(&D, mkeys, ukeys, nkeys, limit, 1, 1)) return CMERGE_ROWS_NOT_DIRECT;
    const size_t slots = direct_layout(&D, mkeys, ukeys, nkeys, limit, 0, parts);
    if (!slots) return CMERGE_ROWS_NOT_DIRECT;
    /* m:1 counts the master's slots, once per worker */
    int team = parts;
    if (type == MERGE_M_1 && !preserve_order && slots > CM_DIRECT_FREE) {
        while (team > 1 && slots * (size_t)team > 2 * M) team--;
        if (team < 4 && team < parts) return CMERGE_ROWS_NOT_DIRECT;
    }

    int rc = CMERGE_ROWS_MEMORY;
    /* ut, mt: a side's row + 1 at each slot; met: the master has the slot */
    int32_t *ut = (int32_t *)calloc(slots, sizeof(int32_t)), *mt = NULL;
    int32_t *mrow = rows_alloc(M + U), *urow = rows_alloc(M + U);
    unsigned char *met = NULL;
    uint32_t *hist = NULL;
    size_t c1[CM_ROWS_MAX_PARTS], c2[CM_ROWS_MAX_PARTS], c3[CM_ROWS_MAX_PARTS];
    size_t at[CM_ROWS_MAX_PARTS + 1];
    size_t heads = M;
    if (!ut || !mrow || !urow) goto done;
    if (type == MERGE_1_1) {
        if (!(mt = (int32_t *)calloc(slots, sizeof(int32_t)))) goto done;
        if (!table_fill(&D, mkeys, mt, slots, parts)) {
            rc = CMERGE_ROWS_MASTER_DUP;
            goto done;
        }
    }
    if (!table_fill(&D, ukeys, ut, slots, parts)) {
        rc = CMERGE_ROWS_USING_DUP;
        goto done;
    }

    /* which slots the master has */
    if (!mt) {
        if (!(met = (unsigned char *)calloc(slots, 1))) goto done;
        if (preserve_order) {
#ifdef _OPENMP
            #pragma omp parallel for schedule(static) num_threads(parts) if (parts > 1)
#endif
            for (size_t i = 0; i < M; i++) {
                const size_t s = direct_slot(&D, mkeys->vars, i);
                urow[i] = ut[s] - 1;
#if defined(__GNUC__) || defined(__clang__)
                if (!__atomic_load_n(&met[s], __ATOMIC_RELAXED)) __atomic_store_n(&met[s], 1, __ATOMIC_RELAXED);
#else
                met[s] = 1;
#endif
            }
        } else {
            if (!(hist = (uint32_t *)calloc(slots * (size_t)team, sizeof(uint32_t)))) goto done;
#ifdef _OPENMP
            #pragma omp parallel for schedule(static) num_threads(team) if (team > 1)
#endif
            for (int t = 0; t < team; t++) {
                uint32_t *h = hist + slots * (size_t)t;
                for (size_t i = part_at(M, team, t), e = part_at(M, team, t + 1); i < e; i++)
                    h[direct_slot(&D, mkeys->vars, i)]++;
            }
        }
    }

    /* the results, by share of the slots */
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(parts) if (parts > 1)
#endif
    for (int p = 0; p < parts; p++) {
        size_t a = 0, b = 0, c = 0;
        for (size_t s = part_at(slots, parts, p), e = part_at(slots, parts, p + 1); s < e; s++) {
            size_t n;
            if (mt) n = mt[s] != 0;
            else if (hist) {
                n = 0;
                for (int t = 0; t < team; t++) n += hist[slots * (size_t)t + s];
                met[s] = n != 0;
            } else n = met[s];
            if (!ut[s]) a += n;
            else if (n) c += n;
            else b++;
        }
        c1[p] = a;
        c2[p] = b;
        c3[p] = c;
    }
    for (int p = 0; p < parts; p++) {
        out->n_master += c1[p];
        out->n_using += c2[p];
        out->n_match += c3[p];
    }
    if (!mt && !hist) { /* met says whether, not how often */
        size_t matched = 0;
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(parts) reduction(+:matched) if (parts > 1)
#endif
        for (size_t i = 0; i < M; i++) matched += urow[i] >= 0;
        out->n_match = matched;
        out->n_master = M - matched;
    }
    keep = rows_keep(out, keep, needs_all);
    const int k1 = (keep & CMERGE_KEEP_MASTER) != 0, k3 = (keep & CMERGE_KEEP_MATCH) != 0;

    /* the first rows: the master's observations */
    if (preserve_order) {
        if (mt) {
#ifdef _OPENMP
            #pragma omp parallel for schedule(static) num_threads(parts) if (parts > 1)
#endif
            for (size_t i = 0; i < M; i++) urow[i] = ut[direct_slot(&D, mkeys->vars, i)] - 1;
        }
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(parts) if (parts > 1)
#endif
        for (size_t i = 0; i < M; i++) mrow[i] = (int32_t)i;
        if ((out->n_master && !k1) || (out->n_match && !k3)) {
            rc = first_rows_keep(&mrow, &urow, M, keep & CMERGE_KEEP_USING ? out->n_using : 0, keep, parts, &heads);
            if (rc) goto done;
            rc = CMERGE_ROWS_MEMORY;
        }
    } else {
        at[0] = 0;
        for (int p = 0; p < parts; p++) at[p + 1] = at[p] + (k1 ? c1[p] : 0) + (k3 ? c3[p] : 0);
        heads = at[parts];
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(parts) if (parts > 1)
#endif
        for (int p = 0; p < parts; p++) {
            size_t d = at[p];
            for (size_t s = part_at(slots, parts, p), e = part_at(slots, parts, p + 1); s < e; s++) {
                const int kept = ut[s] ? k3 : k1;
                if (mt) {
                    if (!mt[s] || !kept) continue;
                    mrow[d] = mt[s] - 1;
                    urow[d++] = ut[s] - 1;
                    continue;
                }
                if (!met[s]) continue;
                /* each worker's first position in the slot, and the using
                 * row of all of them */
                const size_t first = d;
                for (int t = 0; t < team; t++) {
                    uint32_t *h = &hist[slots * (size_t)t + s];
                    const uint32_t n = *h;
                    *h = kept ? (uint32_t)d : UINT32_MAX;
                    if (kept) d += n;
                }
                for (size_t i = first; i < d; i++) urow[i] = ut[s] - 1;
            }
        }
        if (hist) {
            /* a stable counting sort: each worker places its observations in order */
#ifdef _OPENMP
            #pragma omp parallel for schedule(static) num_threads(team) if (team > 1)
#endif
            for (int t = 0; t < team; t++) {
                uint32_t *h = hist + slots * (size_t)t;
                for (size_t i = part_at(M, team, t), e = part_at(M, team, t + 1); i < e; i++) {
                    uint32_t *pos = &h[direct_slot(&D, mkeys->vars, i)];
                    if (*pos != UINT32_MAX) mrow[(*pos)++] = (int32_t)i;
                }
            }
        }
    }

    /* the using-only rows, in key order */
    size_t tail = 0;
    if (keep & CMERGE_KEEP_USING) {
        for (int p = 0; p < parts; p++) {
            at[p] = heads + tail;
            tail += c2[p];
        }
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(parts) if (parts > 1 && tail)
#endif
        for (int p = 0; p < parts; p++) {
            size_t d = at[p];
            for (size_t s = part_at(slots, parts, p), e = part_at(slots, parts, p + 1); c2[p] && s < e; s++) {
                if (!ut[s] || (mt ? mt[s] != 0 : met[s] != 0)) continue;
                mrow[d] = -1;
                urow[d++] = ut[s] - 1;
            }
        }
    }
    out->mrow = mrow;
    out->urow = urow;
    out->n = heads + tail;
    mrow = urow = NULL;
    rc = CMERGE_ROWS_OK;

done:
    free(ut);
    free(mt);
    free(met);
    free(hist);
    free(mrow);
    free(urow);
    if (rc) memset(out, 0, sizeof(*out));
    return rc;
}
