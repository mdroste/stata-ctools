/*
 * creshape_scan.c - what the rows say, read while they are staged.
 *
 * Long: whether the rows are in order of i and whether an i repeats, so that
 * the usual ordered data are not read a second time for it. The rest is for
 * wide.
 *
 * creshape_scan_tile() runs on each tile of rows right after it was read,
 * while it is in the worker's cache (ctools_rowstage_load_scan). It notes for
 * every row the number of its j value in a table of the worker's own, whether
 * i differs from the row before, and whether its carried (xi) values do, and
 * checks what can be checked between neighbours: the order of (i, j),
 * repeated pairs, and variables that vary within i. Carried values are
 * constant within i, so they are staged once per run of equal rows (the
 * second part of ctools_rowstage) and not once per row.
 *
 * Afterwards the group of each row and its cell follow from the notes:
 *
 *   ordered rows     the groups are the runs of equal i; when there are as many
 *                    rows as pairs, the cell of a pair is known without a map
 *   other rows       each row's group in key order, by rank for one
 *                    whole-number i and by ccollapse's grouping for the rest;
 *                    the rows are not sorted
 *   listed j values  with unordered rows: creshape_order_rows() and
 *                    creshape_wide_groups()
 *
 * The results do not depend on the number of threads: the tables are merged
 * and sorted, flags are combined with |, and each cell has one row.
 */
#include <stdatomic.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "stplugin.h"
#include "creshape_internal.h"
#include "ctools_config.h"
#include "ccollapse/ccollapse_internal.h"

/* Rows below this run on the calling thread, as in creshape_keys.c */
#define SCAN_PARALLEL_ROWS 50000
/* Rows, and groups, a worker takes at a time: with cores of different speeds
 * equal shares would wait for the slow ones */
#define SCAN_SHARE 8192
#define SCAN_GROUP_SHARE 1024
/* Values of i a bit each may take per row, for ranking without a sort */
#define SCAN_RANGE_PER_ROW 16

typedef struct
{
    double *num; /* numeric j: value by number */
    char **text; /* string j: owned copies by number */
    uint32_t n, cap;
    uint32_t *slots; /* open addressing: number + 1, 0 for empty */
    uint32_t nslots, last;
    char *prev, *prev2; /* the last row of the tile before, its two parts */
    size_t next;        /* the row that follows it */
    double lo, hi;
    int whole;
    int bad, oom, unsorted, equal;
    unsigned char *varying; /* [nxi] */
} scan_worker;

struct creshape_scan
{
    creshape_state *st;
    uint32_t *note; /* [nobs]: CRESHAPE_NOTE_* and the number of j */
    int *chunk_worker;
    size_t *chunk_starts, *chunk_kept; /* rows of each chunk with those notes */
    size_t chunk_rows, nchunks;
    int nworkers;
    scan_worker **workers;
};

/* ------------------------------------------------------------------------
 * A worker's table of j values
 * ------------------------------------------------------------------------ */

static inline uint64_t scan_mix(uint64_t x)
{
    x ^= x >> 33;
    x *= UINT64_C(0xff51afd7ed558ccd);
    x ^= x >> 33;
    x *= UINT64_C(0xc4ceb9fe1a85ec53);
    return x ^ (x >> 33);
}

static uint64_t scan_hash_num(double v)
{
    uint64_t b;
    memcpy(&b, &v, sizeof(b));
    return scan_mix(b);
}

static uint64_t scan_hash_text(const char *s)
{
    uint64_t h = UINT64_C(1469598103934665603);
    for (; *s; s++)
        h = (h ^ (unsigned char)*s) * UINT64_C(1099511628211);
    return scan_mix(h);
}

static int scan_table_grow(scan_worker *w, int strings)
{
    const uint32_t cap = w->cap ? 2 * w->cap : 64, nslots = 4 * cap;
    if (cap > CRESHAPE_NOTE_LEVEL / 4)
        return 920;
    void *grown = strings ? realloc(w->text, cap * sizeof(char *))
                          : realloc(w->num, cap * sizeof(double));
    uint32_t *slots = (uint32_t *)calloc(nslots, sizeof(uint32_t));
    if (grown && strings)
        w->text = (char **)grown;
    else if (grown)
        w->num = (double *)grown;
    if (!grown || !slots)
    {
        free(slots);
        return 920;
    }
    for (uint32_t id = 0; id < w->n; id++)
    {
        uint32_t at = (uint32_t)(strings ? scan_hash_text(w->text[id]) : scan_hash_num(w->num[id])) &
                      (nslots - 1);
        while (slots[at])
            at = (at + 1) & (nslots - 1);
        slots[at] = id + 1;
    }
    free(w->slots);
    w->slots = slots;
    w->nslots = nslots;
    w->cap = cap;
    return 0;
}

/* The number of a value not equal to the last one. Rows usually go through
 * the values in the same order over and over, so the one after the last is
 * tried first. */
static uint32_t scan_number_num(scan_worker *w, double v)
{
    if (w->n)
    {
        const uint32_t next = w->last + 1 < w->n ? w->last + 1 : 0;
        if (w->num[next] == v)
            return next;
    }
    if (v == 0)
        v = 0.0; /* -0 and +0 are one value */
    if (w->n == w->cap && scan_table_grow(w, 0))
    {
        w->oom = 1;
        return 0;
    }
    uint32_t at = (uint32_t)scan_hash_num(v) & (w->nslots - 1);
    for (; w->slots[at]; at = (at + 1) & (w->nslots - 1))
        if (w->num[w->slots[at] - 1] == v)
            return w->slots[at] - 1;
    w->num[w->n] = v;
    w->slots[at] = w->n + 1;
    return w->n++;
}

static uint32_t scan_number_text(scan_worker *w, const char *s)
{
    if (w->n)
    {
        const uint32_t next = w->last + 1 < w->n ? w->last + 1 : 0;
        if (!strcmp(w->text[next], s))
            return next;
    }
    if (w->n == w->cap && scan_table_grow(w, 1))
    {
        w->oom = 1;
        return 0;
    }
    uint32_t at = (uint32_t)scan_hash_text(s) & (w->nslots - 1);
    for (; w->slots[at]; at = (at + 1) & (w->nslots - 1))
        if (!strcmp(w->text[w->slots[at] - 1], s))
            return w->slots[at] - 1;
    if (!(w->text[w->n] = creshape_strdup(s)))
    {
        w->oom = 1;
        return 0;
    }
    w->slots[at] = w->n + 1;
    return w->n++;
}

/* ------------------------------------------------------------------------
 * One tile
 * ------------------------------------------------------------------------ */

static inline double scan_num(const char *row, size_t off)
{
    return *(const double *)(const void *)(row + off);
}

static inline int scan_cmp(const ctools_rowstage *rs, const char *a, const char *b, int col)
{
    const size_t off = rs->offset[col];
    if (rs->width[col])
        return strcmp(a + off, b + off);
    const double x = scan_num(a, off), y = scan_num(b, off);
    return (x > y) - (x < y);
}

/* The carried values of two rows with one i: 1 when b must be kept beside a,
 * because a number differs in any bit (-0 and 0 are equal, and a restore must
 * tell them apart) or a string in its text; notes the variables that vary. */
static inline int scan_carried(const creshape_state *st, scan_worker *w, const char *a,
                               const char *b)
{
    const ctools_rowstage *rs = &st->staged;
    int keep = 0;
    for (size_t x = 0; x < st->nxi; x++)
    {
        const int col = st->xicols[x];
        const size_t off = rs->offset[col];
        if (rs->width[col])
        {
            if (strcmp(a + off, b + off))
                keep = w->varying[x] = 1;
        }
        else if (memcmp(a + off, b + off, sizeof(double)))
        {
            keep = 1;
            if (scan_num(a, off) != scan_num(b, off))
                w->varying[x] = 1;
        }
    }
    return keep;
}

/* What a row says beside the one before it (xa and xb: where their carried
 * values are). Returns 1 when i differs; *keep as scan_carried(). */
static inline int scan_neighbours(const creshape_state *st, scan_worker *w, const char *before,
                                  const char *row, const char *xa, const char *xb, int *keep)
{
    const ctools_rowstage *rs = &st->staged;
    *keep = 1;
    for (size_t k = 0; k < st->ni; k++)
    {
        const int c = scan_cmp(rs, before, row, st->icols[k]);
        if (c)
        {
            w->unsorted |= c > 0;
            return 1;
        }
    }
    const int c = scan_cmp(rs, before, row, st->jcol);
    w->unsorted |= c > 0;
    w->equal |= c == 0;
    *keep = scan_carried(st, w, xa, xb);
    return 0;
}

static inline uint32_t scan_note(uint32_t level, int starts, int keep)
{
    return level | (starts ? CRESHAPE_NOTE_START : 0) | (keep ? CRESHAPE_NOTE_KEPT : 0);
}

/* The rows of a tile, and where the carried values of each are */
typedef struct
{
    size_t count, stride, xstride;
    const char *rows, *xrows;     /* the first row */
    const char *before, *xbefore; /* the row before it, or NULL */
    uint32_t *note;
    unsigned char *keep; /* or NULL */
    size_t starts, kept; /* counted here */
} scan_rows;

/* One numeric i and a numeric j: the usual panel, without calls per row */
static void scan_rows_plain(const creshape_state *st, scan_worker *w, scan_rows *t)
{
    const ctools_rowstage *rs = &st->staged;
    const size_t ioff = rs->offset[st->icols[0]], joff = rs->offset[st->jcol];
    const double missing = SV_missval;
    const char *xbefore = t->xbefore;
    double lo = w->lo, hi = w->hi;
    double pi = t->before ? scan_num(t->before, ioff) : 0;
    double pj = t->before ? scan_num(t->before, joff) : 0;
    double last = w->n ? w->num[w->last] : missing;
    int whole = w->whole, unsorted = 0, equal = 0, bad = 0, have = t->before != NULL;
    size_t starts = 0, kept = 0;
    for (size_t k = 0; k < t->count; k++)
    {
        const char *row = t->rows + k * t->stride, *xrow = t->xrows + k * t->xstride;
        const double i = scan_num(row, ioff), j = scan_num(row, joff);
        if (j >= missing)
            bad = 1;
        else if (j != last)
        {
            w->last = scan_number_num(w, j);
            last = j;
        }
        lo = i < lo ? i : lo;
        hi = i > hi ? i : hi;
        whole &= i < 9007199254740992.0 && i > -9007199254740992.0 && i == (double)(int64_t)i;
        const int differs = !have || i != pi;
        int keep = 1;
        if (!differs)
        {
            unsorted |= j < pj;
            equal |= j == pj;
            keep = scan_carried(st, w, xbefore, xrow);
        }
        else
            unsorted |= have && i < pi;
        t->note[k] = scan_note(w->last, differs, keep);
        if (t->keep)
            t->keep[k] = (unsigned char)keep;
        starts += (size_t)differs;
        kept += (size_t)keep;
        have = 1;
        xbefore = xrow;
        pi = i;
        pj = j;
    }
    w->lo = lo;
    w->hi = hi;
    w->whole = whole;
    w->bad |= bad;
    w->unsorted |= unsorted;
    w->equal |= equal;
    t->starts = starts;
    t->kept = kept;
}

static void scan_rows_any(const creshape_state *st, scan_worker *w, scan_rows *t)
{
    const ctools_rowstage *rs = &st->staged;
    const size_t joff = rs->offset[st->jcol];
    const int strings = st->string_j;
    const double missing = SV_missval;
    const char *before = t->before, *xbefore = t->xbefore;
    w->whole = 0;
    for (size_t k = 0; k < t->count; k++)
    {
        const char *row = t->rows + k * t->stride, *xrow = t->xrows + k * t->xstride;
        if (strings)
        {
            const char *s = row + joff;
            if (!w->n || strcmp(w->text[w->last], s))
            {
                const size_t len = strlen(s), blank = strspn(s, " ");
                if (blank == len)
                    w->bad |= 1;
                else
                {
                    if (blank || s[len - 1] == ' ')
                        w->bad |= 2;
                    w->last = scan_number_text(w, s);
                }
            }
        }
        else
        {
            const double j = scan_num(row, joff);
            if (j >= missing)
                w->bad |= 1;
            else if (!w->n || w->num[w->last] != j)
                w->last = scan_number_num(w, j);
        }
        int keep = 1;
        const int differs = !before || scan_neighbours(st, w, before, row, xbefore, xrow, &keep);
        t->note[k] = scan_note(w->last, differs, keep);
        if (t->keep)
            t->keep[k] = (unsigned char)keep;
        t->starts += (size_t)differs;
        t->kept += (size_t)keep;
        before = row;
        xbefore = xrow;
    }
}

/* Long: order and repeats of i */
static inline void scan_ids(const creshape_state *st, scan_worker *w, const char *before,
                            const char *row)
{
    int c = 0;
    for (size_t k = 0; k < st->ni && !c; k++)
        c = scan_cmp(&st->staged, before, row, st->icols[k]);
    w->unsorted |= c > 0;
    w->equal |= c == 0;
}

void creshape_scan_tile(void *ctx, int worker, const ctools_rowstage_tile *tile)
{
    creshape_scan *sc = (creshape_scan *)ctx;
    const creshape_state *st = sc->st;
    const size_t stride = st->staged.stride, stride2 = st->staged.stride2;
    const size_t chunk = tile->row0 / sc->chunk_rows;
    scan_worker *w = sc->workers[worker];
    const int starts_chunk = tile->row0 % sc->chunk_rows == 0;
    if (st->dir == CRESHAPE_LONG)
    {
        if (!w->prev && !(w->prev = (char *)malloc(stride)))
            w->oom = 1;
        if (w->oom)
            return;
        const char *before = !starts_chunk && w->next == tile->row0 ? w->prev : NULL;
        for (size_t k = 0; k < tile->count; k++)
        {
            const char *row = tile->rows + k * stride;
            if (before)
                scan_ids(st, w, before, row);
            before = row;
        }
        memcpy(w->prev, before, stride);
        w->next = tile->row0 + tile->count;
        return;
    }
    if (starts_chunk)
        sc->chunk_worker[chunk] = worker;
    if (!w->oom && !w->prev &&
        (!(w->prev = (char *)malloc(stride)) || !(w->prev2 = (char *)malloc(stride2 + 8))))
        w->oom = 1;
    if (w->oom)
    {
        if (tile->keep)
            memset(tile->keep, 1, tile->count);
        return;
    }
    scan_rows t;
    memset(&t, 0, sizeof(t));
    t.count = tile->count;
    t.stride = stride;
    t.xstride = stride2 ? stride2 : stride;
    t.rows = tile->rows;
    t.xrows = stride2 ? tile->rows2 : tile->rows;
    t.note = sc->note + tile->row0;
    t.keep = tile->keep;
    /* the first row of a chunk meets the row before it afterwards */
    if (!starts_chunk && w->next == tile->row0)
    {
        t.before = w->prev;
        t.xbefore = stride2 ? w->prev2 : w->prev;
    }
    if (st->ni == 1 && !st->staged.width[st->icols[0]] && !st->string_j)
        scan_rows_plain(st, w, &t);
    else
        scan_rows_any(st, w, &t);
    sc->chunk_starts[chunk] += t.starts;
    sc->chunk_kept[chunk] += t.kept;
    memcpy(w->prev, tile->rows + (tile->count - 1) * stride, stride);
    if (stride2)
        memcpy(w->prev2, tile->rows2 + (tile->count - 1) * stride2, stride2);
    w->next = tile->row0 + tile->count;
}

/* ------------------------------------------------------------------------
 * Before and after the staging
 * ------------------------------------------------------------------------ */

void creshape_scan_free(creshape_scan *sc)
{
    if (!sc)
        return;
    for (int t = 0; sc->workers && t < sc->nworkers; t++)
    {
        scan_worker *w = sc->workers[t];
        if (!w)
            continue;
        for (uint32_t k = 0; w->text && k < w->n; k++)
            free(w->text[k]);
        free(w->text);
        free(w->num);
        free(w->slots);
        free(w->prev);
        free(w->prev2);
        free(w->varying);
        free(w);
    }
    free(sc->workers);
    free(sc->chunk_worker);
    free(sc->chunk_starts);
    free(sc->chunk_kept);
    free(sc->note);
    free(sc);
}

creshape_scan *creshape_scan_new(creshape_state *st, size_t chunk_rows)
{
    creshape_scan *sc = (creshape_scan *)calloc(1, sizeof(*sc));
    if (!sc)
        return NULL;
    sc->st = st;
    sc->chunk_rows = chunk_rows;
    sc->nchunks = (st->nobs + chunk_rows - 1) / chunk_rows;
    sc->nworkers = ctools_get_max_threads();
    if (sc->nworkers < 1)
        sc->nworkers = 1;
    /* long needs no notes: one byte stands for them */
    sc->note = (uint32_t *)malloc(st->dir == CRESHAPE_LONG ? 1 : st->nobs * sizeof(uint32_t));
    sc->chunk_worker = (int *)calloc(sc->nchunks, sizeof(int));
    sc->chunk_starts = (size_t *)calloc(sc->nchunks, sizeof(size_t));
    sc->chunk_kept = (size_t *)calloc(sc->nchunks, sizeof(size_t));
    sc->workers = (scan_worker **)calloc((size_t)sc->nworkers, sizeof(*sc->workers));
    int ok = sc->note && sc->chunk_worker && sc->chunk_starts && sc->chunk_kept && sc->workers;
    for (int t = 0; ok && t < sc->nworkers; t++)
    {
        /* each on its own, so that no two share a cache line */
        scan_worker *w = sc->workers[t] = (scan_worker *)calloc(1, sizeof(*w) + 128);
        ok = w && (w->varying = (unsigned char *)calloc(st->nxi + 128, 1)) != NULL;
        if (ok)
        {
            w->lo = 1e300;
            w->hi = -1e300;
            w->whole = 1;
        }
    }
    if (!ok)
    {
        creshape_scan_free(sc);
        return NULL;
    }
    return sc;
}

int creshape_scan_end(creshape_scan *sc, creshape_scan_result *res)
{
    creshape_state *st = sc->st;
    const ctools_rowstage *rs = &st->staged;
    memset(res, 0, sizeof(*res));
    scan_worker *first = sc->workers[0];
    int oom = 0;
    for (int t = 0; t < sc->nworkers; t++)
        oom |= sc->workers[t]->oom;
    if (oom)
        return 920;
    /* the rows at the seams between chunks; a chunk's first row is always kept,
     * at the row's own place */
    for (size_t c = 1; c < sc->nchunks; c++)
    {
        const size_t r = c * sc->chunk_rows;
        const char *row = rs->rows + r * rs->stride, *before = row - rs->stride;
        if (st->dir == CRESHAPE_LONG)
        {
            scan_ids(st, first, before, row);
            continue;
        }
        const char *xb = row, *xa = before;
        if (rs->stride2)
        {
            xb = rs->rows2 + r * rs->stride2;
            xa = rs->rows2 + (r - sc->chunk_rows + sc->chunk_kept[c - 1] - 1) * rs->stride2;
        }
        int keep;
        if (!scan_neighbours(st, first, before, row, xa, xb, &keep))
        {
            sc->note[r] &= ~CRESHAPE_NOTE_START;
            sc->chunk_starts[c]--;
        }
    }
    res->lo = 1e300;
    res->hi = -1e300;
    res->whole = 1;
    for (int t = 0; t < sc->nworkers; t++)
    {
        const scan_worker *w = sc->workers[t];
        res->bad |= w->bad;
        res->unsorted |= w->unsorted;
        res->equal |= w->equal;
        res->whole &= w->whole;
        res->lo = w->lo < res->lo ? w->lo : res->lo;
        res->hi = w->hi > res->hi ? w->hi : res->hi;
    }
    for (size_t c = 0; c < sc->nchunks; c++)
        res->starts += sc->chunk_starts[c];
    return 0;
}

int creshape_scan_values(const creshape_scan *sc, int (*add)(void *set, double num, const char *text),
                         void *set)
{
    for (int t = 0; t < sc->nworkers; t++)
    {
        const scan_worker *w = sc->workers[t];
        for (uint32_t k = 0; k < w->n; k++)
            if (add(set, w->num ? w->num[k] : 0, w->text ? w->text[k] : NULL))
                return 920;
    }
    return 0;
}

/* ------------------------------------------------------------------------
 * Groups and cells
 * ------------------------------------------------------------------------ */

/* Each worker's numbers to positions in levels[]; -1 for a value j() left out */
static int32_t **scan_level_maps(const creshape_scan *sc)
{
    const creshape_state *st = sc->st;
    int32_t **maps = (int32_t **)calloc((size_t)sc->nworkers, sizeof(*maps));
    int ok = maps != NULL;
    for (int t = 0; ok && t < sc->nworkers; t++)
    {
        const scan_worker *w = sc->workers[t];
        maps[t] = (int32_t *)malloc((w->n ? w->n : 1) * sizeof(int32_t));
        if (!(ok = maps[t] != NULL))
            break;
        for (uint32_t k = 0; k < w->n; k++)
        {
            creshape_level key = {w->num ? w->num[k] : 0, w->text ? w->text[k] : NULL, 0};
            size_t a = 0, b = st->nreport;
            maps[t][k] = -1;
            while (a < b)
            {
                const size_t mid = a + (b - a) / 2;
                const int c = creshape_level_cmp(st, &st->levels[st->report_levels[mid]], &key);
                if (!c)
                {
                    maps[t][k] = (int32_t)st->report_levels[mid];
                    break;
                }
                if (c < 0)
                    a = mid + 1;
                else
                    b = mid;
            }
        }
    }
    if (!ok && maps)
    {
        for (int t = 0; t < sc->nworkers; t++)
            free(maps[t]);
        free(maps);
        maps = NULL;
    }
    return maps;
}

static void scan_free_maps(const creshape_scan *sc, int32_t **maps)
{
    for (int t = 0; maps && t < sc->nworkers; t++)
        free(maps[t]);
    free(maps);
}

static int scan_alloc_groups(creshape_state *st, size_t ngroups, int cells)
{
    const size_t n = ngroups ? ngroups : 1;
    size_t ncells = 0;
    st->ngroups = ngroups;
    st->out_nobs = ngroups;
    if (st->staged.stride2 && !(st->group_carry = (perm_idx_t *)malloc(n * sizeof(perm_idx_t))))
        return 920;
    if (!cells)
        return 0;
    if (ctools_safe_mul_size(ngroups, st->nlevels, &ncells) != 0 ||
        ncells > SIZE_MAX / sizeof(perm_idx_t))
        return 920;
    st->group_row = (perm_idx_t *)malloc(n * sizeof(perm_idx_t));
    st->cell = (perm_idx_t *)malloc((ncells ? ncells : 1) * sizeof(perm_idx_t));
    return st->group_row && st->cell ? 0 : 920;
}

static inline size_t scan_chunk_end(const creshape_scan *sc, size_t c)
{
    const size_t end = (c + 1) * sc->chunk_rows;
    return end < sc->st->nobs ? end : sc->st->nobs;
}

/* Rows in order of (i, j), no pair twice: groups are runs of rows. maps NULL:
 * the panel is complete and needs no cells. */
static int scan_cells_ordered(creshape_scan *sc, int32_t *const *maps, int nt)
{
    creshape_state *st = sc->st;
    const size_t nlevels = st->nlevels, chunk_rows = sc->chunk_rows;
    const uint32_t *note = sc->note;
    size_t *before = (size_t *)malloc((sc->nchunks + 1) * sizeof(size_t));
    if (!before)
        return 920;
    before[0] = 0;
    for (size_t c = 0; c < sc->nchunks; c++)
        before[c + 1] = before[c] + sc->chunk_starts[c];
    const size_t ngroups = before[sc->nchunks];
    int rc = scan_alloc_groups(st, ngroups, maps != NULL);
    perm_idx_t *cell = st->cell, *group_row = st->group_row, *group_carry = st->group_carry;
    if (rc || (!maps && !group_carry))
    {
        free(before);
        return rc;
    }
    (void)nt;
#pragma omp parallel num_threads(nt) if (nt > 1)
    {
        if (maps)
        {
#pragma omp for schedule(dynamic, SCAN_GROUP_SHARE)
            for (size_t g = 0; g < ngroups; g++)
                memset(cell + g * nlevels, 0xff, nlevels * sizeof(perm_idx_t));
        }
#pragma omp for schedule(dynamic)
        for (size_t c = 0; c < sc->nchunks; c++)
        {
            const size_t r0 = c * chunk_rows, r1 = scan_chunk_end(sc, c);
            const int32_t *map = maps ? maps[sc->chunk_worker[c]] : NULL;
            size_t g = before[c]; /* the next group to start */
            size_t next = r0;     /* the place of the next kept part */
            perm_idx_t *cells = maps && g ? cell + (g - 1) * nlevels : cell;
            for (size_t r = r0; r < r1; r++)
            {
                next += (note[r] & CRESHAPE_NOTE_KEPT) != 0;
                if (note[r] & CRESHAPE_NOTE_START)
                {
                    if (group_carry)
                        group_carry[g] = (perm_idx_t)(next - 1);
                    if (maps)
                    {
                        group_row[g] = (perm_idx_t)r;
                        cells = cell + g * nlevels;
                    }
                    g++;
                }
                if (maps)
                {
                    const int32_t l = map[note[r] & CRESHAPE_NOTE_LEVEL];
                    if (l >= 0)
                        cells[l] = (perm_idx_t)r;
                }
            }
        }
    }
    free(before);
    return 0;
}

static inline unsigned scan_popcount(uint64_t x)
{
#if defined(__GNUC__) || defined(__clang__)
    return (unsigned)__builtin_popcountll(x);
#else
    x = x - ((x >> 1) & UINT64_C(0x5555555555555555));
    x = (x & UINT64_C(0x3333333333333333)) + ((x >> 2) & UINT64_C(0x3333333333333333));
    return (unsigned)((((x + (x >> 4)) & UINT64_C(0x0f0f0f0f0f0f0f0f)) *
                       UINT64_C(0x0101010101010101)) >> 56);
#endif
}

/* The group of each row by rank, for one whole-number i: a bit per value of i,
 * and the number of bits below a row's value is its group. */
static int scan_group_ranked(const creshape_scan *sc, int nt, double lo, size_t range,
                             uint32_t *gid, size_t *ngroups)
{
    const creshape_state *st = sc->st;
    const ctools_rowstage *rs = &st->staged;
    const size_t nobs = st->nobs, stride = rs->stride, ioff = rs->offset[st->icols[0]];
    const size_t nwords = range / 64 + 1;
    _Atomic uint64_t *bits = (_Atomic uint64_t *)calloc(nwords, sizeof(*bits));
    uint32_t *below = (uint32_t *)malloc(nwords * sizeof(uint32_t));
    if (!bits || !below)
    {
        free(bits);
        free(below);
        return 920;
    }
    (void)nt;
#pragma omp parallel num_threads(nt) if (nt > 1)
    {
#pragma omp for schedule(dynamic, SCAN_SHARE)
        for (size_t r = 0; r < nobs; r++)
        {
            const size_t x = (size_t)(scan_num(rs->rows + r * stride, ioff) - lo);
            const uint64_t bit = UINT64_C(1) << (x & 63);
            gid[r] = (uint32_t)x;
            if (!(atomic_load_explicit(&bits[x >> 6], memory_order_relaxed) & bit))
                atomic_fetch_or_explicit(&bits[x >> 6], bit, memory_order_relaxed);
        }
#pragma omp single
        {
            uint32_t n = 0;
            for (size_t k = 0; k < nwords; k++)
            {
                below[k] = n;
                n += scan_popcount(atomic_load_explicit(&bits[k], memory_order_relaxed));
            }
            *ngroups = n;
        }
#pragma omp for schedule(dynamic, SCAN_SHARE)
        for (size_t r = 0; r < nobs; r++)
        {
            const uint32_t x = gid[r];
            const uint64_t word = atomic_load_explicit(&bits[x >> 6], memory_order_relaxed);
            gid[r] = below[x >> 6] + scan_popcount(word & ((UINT64_C(1) << (x & 63)) - 1));
        }
    }
    free(bits);
    free(below);
    return 0;
}

/* The group of each row for any i, by ccollapse's grouping: groups in the sort
 * order of their keys, found without sorting the rows where that is cheaper. */
static int scan_group_any(const creshape_scan *sc, int nt, uint32_t **gid, size_t *ngroups)
{
    const creshape_state *st = sc->st;
    stata_data d;
    cc_groups groups;
    memset(&groups, 0, sizeof(groups));
    stata_data_init(&d);
    d.vars = (stata_variable *)ctools_safe_cacheline_alloc2(st->ni, sizeof(stata_variable));
    int rc = d.vars ? 0 : 920;
    if (!rc)
    {
        memset(d.vars, 0, st->ni * sizeof(stata_variable));
        d.nobs = st->nobs;
        d.nvars = st->ni;
        for (size_t k = 0; k < st->ni && !rc; k++)
            rc = ctools_stata_rc(ctools_rowstage_column(&st->staged, (size_t)st->icols[k], &d.vars[k]));
    }
    if (!rc)
        rc = ctools_stata_rc(cc_group_rows(&d, st->ni, nt, &groups));
    stata_data_free(&d);
    if (!rc)
    {
        *gid = groups.gid;
        *ngroups = groups.ngroups;
        groups.gid = NULL;
    }
    cc_groups_free(&groups);
    return rc;
}

/* Cells from the group of each row, for rows in any order. *unique is 0 when
 * a pair repeats: two rows then share a cell, and fewer cells than rows are
 * filled. */
static int scan_cells_grouped(creshape_scan *sc, int32_t *const *maps, int nt, const uint32_t *gid,
                              size_t ngroups, int *unique, unsigned char *varying)
{
    creshape_state *st = sc->st;
    const ctools_rowstage *rs = &st->staged;
    const size_t nobs = st->nobs, nlevels = st->nlevels, nxi = st->nxi, stride2 = rs->stride2;
    const uint32_t *note = sc->note;
    size_t filled = 0;
    int rc = scan_alloc_groups(st, ngroups, 1);
    if (rc)
        return rc;
    perm_idx_t *cell = st->cell, *group_row = st->group_row, *group_carry = st->group_carry;
    (void)nt;
#pragma omp parallel num_threads(nt) if (nt > 1) reduction(+ : filled)
    {
#pragma omp for schedule(dynamic, SCAN_GROUP_SHARE)
        for (size_t g = 0; g < ngroups; g++)
            memset(cell + g * nlevels, 0xff, nlevels * sizeof(perm_idx_t));
#pragma omp for schedule(dynamic)
        for (size_t c = 0; c < sc->nchunks; c++)
        {
            const size_t r1 = scan_chunk_end(sc, c);
            const int32_t *map = maps[sc->chunk_worker[c]];
            for (size_t r = c * sc->chunk_rows; r < r1; r++)
                atomic_store_explicit(
                    (_Atomic perm_idx_t *)&cell[(size_t)gid[r] * nlevels +
                                                (size_t)map[note[r] & CRESHAPE_NOTE_LEVEL]],
                    (perm_idx_t)r, memory_order_relaxed);
        }
#pragma omp for schedule(dynamic, SCAN_GROUP_SHARE)
        for (size_t g = 0; g < ngroups; g++)
        {
            const perm_idx_t *cells = cell + g * nlevels;
            size_t l = 0;
            while (cells[l] == CTOOLS_ROW_NONE)
                l++;
            /* the row with the smallest j speaks for the group */
            group_row[g] = cells[l];
            for (; l < nlevels; l++)
                filled += cells[l] != CTOOLS_ROW_NONE;
        }
        if (nxi)
        {
            /* where each group's carried values are, and then every kept part
             * beside its group's: in the order of the rows, so that only the
             * groups' own parts are read at random */
            unsigned char *mine = (unsigned char *)calloc(nxi, 1);
#pragma omp for schedule(dynamic)
            for (size_t c = 0; c < sc->nchunks; c++)
            {
                const size_t r1 = scan_chunk_end(sc, c);
                size_t next = c * sc->chunk_rows;
                for (size_t r = next; r < r1; r++)
                {
                    next += (note[r] & CRESHAPE_NOTE_KEPT) != 0;
                    if (group_row[gid[r]] == r)
                        group_carry[gid[r]] = (perm_idx_t)(next - 1);
                }
            }
#pragma omp for schedule(dynamic)
            for (size_t c = 0; c < sc->nchunks; c++)
            {
                const size_t r1 = scan_chunk_end(sc, c);
                size_t next = c * sc->chunk_rows;
                for (size_t r = next; r < r1; r++)
                {
                    if (!(note[r] & CRESHAPE_NOTE_KEPT))
                        continue;
                    const size_t at = next++, base = group_carry[gid[r]];
                    for (size_t x = 0; mine && at != base && x < nxi; x++)
                        if (scan_cmp(rs, rs->rows2 + base * stride2, rs->rows2 + at * stride2,
                                     st->xicols[x]))
                            mine[x] = 1;
                }
            }
#pragma omp critical(creshape_scan_varying)
            {
                if (!mine)
                    rc = 920;
                for (size_t x = 0; mine && x < nxi; x++)
                    varying[x] |= mine[x];
            }
            free(mine);
        }
    }
    *unique = filled == nobs;
    return rc;
}

/* Groups and cells from the notes. *done is 0 when the rows need a sort: the
 * state is then as creshape_wide_levels() leaves it. */
int creshape_scan_cells(creshape_scan *sc, const creshape_scan_result *res, int *done, int *unique,
                        unsigned char **varying_out)
{
    creshape_state *st = sc->st;
    int nt = ctools_get_max_threads();
    if (st->nobs < SCAN_PARALLEL_ROWS || nt < 1)
        nt = 1;
    *done = 0;
    *unique = 1;
    *varying_out = NULL;
    const double range = res->hi - res->lo;
    const int ranked = res->unsorted && res->whole && st->ni == 1 &&
                       range < (double)SCAN_RANGE_PER_ROW * (double)st->nobs + 65536.0 &&
                       range < 4294967295.0;
    /* j() listed values: rows of others have no cell to show a repeated pair */
    if (res->unsorted && st->user_levels)
        return 0;
    *done = 1;
    if (!res->unsorted && res->equal)
    {
        *unique = 0;
        return 0;
    }
    unsigned char *varying = (unsigned char *)calloc(st->nxi ? st->nxi : 1, 1);
    if (!varying)
        return 920;
    for (int t = 0; !res->unsorted && t < sc->nworkers; t++)
        for (size_t x = 0; x < st->nxi; x++)
            varying[x] |= sc->workers[t]->varying[x];
    /* as many rows as pairs, in order and none twice: each group has every
     * level, in order */
    st->complete = !res->unsorted && !st->user_levels && st->nobs % st->nlevels == 0 &&
                   st->nobs / st->nlevels == res->starts;
    int32_t **maps = st->complete ? NULL : scan_level_maps(sc);
    int rc = st->complete || maps ? 0 : 920;
    if (!rc && !res->unsorted)
        rc = scan_cells_ordered(sc, maps, nt);
    else if (!rc)
    {
        uint32_t *gid = NULL;
        size_t ngroups = 0;
        if (ranked)
        {
            gid = (uint32_t *)malloc(st->nobs * sizeof(uint32_t));
            rc = gid ? scan_group_ranked(sc, nt, res->lo, (size_t)range + 1, gid, &ngroups) : 920;
        }
        else
            rc = scan_group_any(sc, nt, &gid, &ngroups);
        if (!rc)
            rc = scan_cells_grouped(sc, maps, nt, gid, ngroups, unique, varying);
        free(gid);
    }
    scan_free_maps(sc, maps);
    if (rc)
    {
        free(varying);
        return rc;
    }
    st->scattered = res->unsorted;
    if (st->staged.stride2)
    {
        /* a restore finds each row's carried values by the notes */
        st->note = sc->note;
        st->chunk_rows = sc->chunk_rows;
        sc->note = NULL;
    }
    *varying_out = varying;
    return 0;
}
