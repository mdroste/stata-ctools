/*
 * ctools_conley.c
 *
 * Conley spatial HAC covariance (see ctools_conley.h for the two conventions).
 *
 * The meat sum_i s_i g_i' with g_i = sum_j w_ij s_j. The pairs are found with
 * a grid: the observations of every period sorted by latitude band (bands one
 * search radius high) and longitude within a band, so that observation i's
 * candidates in a band are one run of the sorted rows, found by binary search
 * around i's longitude. Every candidate is then tested with the reference's
 * own distance formula, so the grid only bounds the search: the radii carry
 * a relative slack of 1e-9 and the set of pairs is the reference's. The
 * periods and the rows of a unit that can pair with i are bounded the same
 * way, with a slack of a few units in the last place, and taken by the exact
 * test |t_i - t_j| <= cutoff.
 *
 * Scores are kept in the grid order, row by row, so that the scores of one
 * run of candidates are contiguous. Each g_i is summed over its candidates in
 * a fixed order (its spatial pairs, then the pairs of its unit in time order),
 * and the meat over fixed blocks of rows added in order; the g_i of a block
 * are formed just before the block enters the meat. The result does not
 * depend on the number of threads.
 *
 * Part of the ctools Stata plugin suite
 */

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <stdint.h>
#include <stdio.h>

#include "ctools_conley.h"
#include "ctools_config.h"
#include "ctools_spi.h"
#include "cgeonear/cgeo_math.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef long long conley_i64;

/* Rows per block of the meat; at most CONLEY_MAX_BLOCKS blocks */
#define CONLEY_BLOCK 4096
#define CONLEY_MAX_BLOCKS 512

/* ------------------------------------------------------------------------ */
/* Sorting helpers                                                          */
/* ------------------------------------------------------------------------ */

typedef struct {
    ST_double key;
    ST_int row;
} conley_key;

static int conley_cmp_key(const void *a, const void *b)
{
    const conley_key *x = (const conley_key *)a, *y = (const conley_key *)b;
    if (x->key < y->key) return -1;
    if (x->key > y->key) return 1;
    return (x->row > y->row) - (x->row < y->row);
}

typedef struct {
    conley_i64 cell;
    ST_double lon;
    ST_int row;
} conley_grid;

static int conley_cmp_grid(const void *a, const void *b)
{
    const conley_grid *x = (const conley_grid *)a, *y = (const conley_grid *)b;
    if (x->cell != y->cell) return x->cell < y->cell ? -1 : 1;
    if (x->lon < y->lon) return -1;
    if (x->lon > y->lon) return 1;
    return (x->row > y->row) - (x->row < y->row);
}

/* Sorts n grid entries: with threads, chunks sorted in parallel and merged
 * in pairs. The order is total (the row breaks ties): the result is qsort's. */
static void conley_sort_grid(conley_grid *g, ST_int n, int nthreads)
{
    conley_grid *tmp = nthreads > 1 && n >= 100000 ? (conley_grid *)malloc((size_t)n * sizeof(*tmp)) : NULL;
    if (!tmp) {
        qsort(g, (size_t)n, sizeof(*g), conley_cmp_grid);
        return;
    }
    const int C = nthreads > 64 ? 64 : nthreads;
    ST_int bnd[65];
    for (int c = 0; c <= C; c++) bnd[c] = (ST_int)((long long)n * c / C);
    int c;
    #pragma omp parallel for schedule(static, 1)
    for (c = 0; c < C; c++)
        qsort(g + bnd[c], (size_t)(bnd[c + 1] - bnd[c]), sizeof(*g), conley_cmp_grid);
    for (int width = 1; width < C; width *= 2) {
        #pragma omp parallel for schedule(dynamic, 1)
        for (c = 0; c < C; c += 2 * width) {
            const ST_int lo = bnd[c], mid = bnd[c + width < C ? c + width : C];
            const ST_int hi = bnd[c + 2 * width < C ? c + 2 * width : C];
            ST_int x = lo, y = mid, o = lo;
            while (x < mid && y < hi) tmp[o++] = conley_cmp_grid(&g[y], &g[x]) < 0 ? g[y++] : g[x++];
            while (x < mid) tmp[o++] = g[x++];
            while (y < hi) tmp[o++] = g[y++];
            memcpy(g + lo, tmp + lo, (size_t)(hi - lo) * sizeof(*g));
        }
    }
    free(tmp);
}

/* First position in [lo, hi) of the grid entries with (cell, lon) >=
 * (c, lon) */
static ST_int conley_grid_lower(const conley_i64 *cell, const ST_double *lon, ST_int lo, ST_int hi,
                         conley_i64 c, ST_double x)
{
    while (lo < hi) {
        ST_int mid = lo + (hi - lo) / 2;
        if (cell[mid] < c || (cell[mid] == c && lon[mid] < x)) lo = mid + 1;
        else hi = mid;
    }
    return lo;
}

/* First position in [lo, hi) of the sorted values with value >= x */
static ST_int conley_lower(const ST_double *v, ST_int lo, ST_int hi, ST_double x)
{
    while (lo < hi) {
        ST_int mid = lo + (hi - lo) / 2;
        if (v[mid] < x) lo = mid + 1;
        else hi = mid;
    }
    return lo;
}

/* First position in [lo, hi) of the sorted values with value > x */
static ST_int conley_upper(const ST_double *v, ST_int lo, ST_int hi, ST_double x)
{
    while (lo < hi) {
        ST_int mid = lo + (hi - lo) / 2;
        if (v[mid] <= x) lo = mid + 1;
        else hi = mid;
    }
    return lo;
}

static inline void conley_axpy(ST_double *restrict g, const ST_double *restrict s, ST_double w, ST_int K)
{
    for (ST_int k = 0; k < K; k++) g[k] += w * s[k];
}

/* Slack of a window bound around t of half-width c: more than the rounding
 * of t - c, t + c and of the test |t - t'| <= c together */
static inline ST_double conley_slack(ST_double t, ST_double c)
{
    return 4.0 * DBL_EPSILON * (fabs(t) + c);
}

/* ------------------------------------------------------------------------ */
/* Distinct values: an open-addressing set, the values numbered as they     */
/* first appear (equal values compare equal: -0 is 0)                       */
/* ------------------------------------------------------------------------ */

typedef struct {
    uint64_t *key;
    ST_int *idx;        /* number + 1; 0 = empty slot */
    size_t mask;
    ST_double *vals;    /* the first row's value of every number */
    ST_int count, vcap;
} conley_set;

static uint64_t conley_bits(ST_double v)
{
    uint64_t b;
    if (v == 0) v = 0.0;
    memcpy(&b, &v, sizeof(b));
    return b;
}

static size_t conley_mix(uint64_t x)
{
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33;
    return (size_t)x;
}

static void conley_set_free(conley_set *s)
{
    free(s->key); free(s->idx); free(s->vals);
    memset(s, 0, sizeof(*s));
}

static int conley_set_alloc(conley_set *s, size_t cap)
{
    s->key = (uint64_t *)malloc(cap * sizeof(*s->key));
    s->idx = (ST_int *)calloc(cap, sizeof(*s->idx));
    if (!s->key || !s->idx) return 1;
    s->mask = cap - 1;
    return 0;
}

static int conley_set_init(conley_set *s)
{
    memset(s, 0, sizeof(*s));
    s->vcap = 64;
    s->vals = (ST_double *)malloc((size_t)s->vcap * sizeof(*s->vals));
    if (!s->vals) return 1;
    return conley_set_alloc(s, 256);
}

/* The number of v, a new one when v was not seen; -1 when out of memory */
static ST_int conley_set_add(conley_set *s, ST_double v)
{
    const uint64_t b = conley_bits(v);
    size_t h = conley_mix(b) & s->mask;
    while (s->idx[h]) {
        if (s->key[h] == b) return s->idx[h] - 1;
        h = (h + 1) & s->mask;
    }
    if ((size_t)(s->count + 1) * 2 > s->mask + 1) {
        uint64_t *ok = s->key;
        ST_int *oi = s->idx;
        const size_t ocap = s->mask + 1;
        if (conley_set_alloc(s, ocap * 2)) {
            free(s->key); free(s->idx);
            s->key = ok; s->idx = oi;
            return -1;
        }
        for (size_t q = 0; q < ocap; q++) {
            if (!oi[q]) continue;
            size_t g = conley_mix(ok[q]) & s->mask;
            while (s->idx[g]) g = (g + 1) & s->mask;
            s->key[g] = ok[q];
            s->idx[g] = oi[q];
        }
        free(ok); free(oi);
        h = conley_mix(b) & s->mask;
        while (s->idx[h]) h = (h + 1) & s->mask;
    }
    if (s->count == s->vcap) {
        ST_double *nv = (ST_double *)realloc(s->vals, (size_t)s->vcap * 2 * sizeof(*nv));
        if (!nv) return -1;
        s->vals = nv;
        s->vcap *= 2;
    }
    s->vals[s->count] = v;
    s->key[h] = b;
    s->idx[h] = ++s->count;
    return s->count - 1;
}

/* ------------------------------------------------------------------------ */
/* The pairs of one row                                                     */
/* ------------------------------------------------------------------------ */

typedef struct {
    const ctools_conley_spec *spec;
    ST_int K, P, has_time, within;
    const ST_double *tv, *q_lat, *q_lon;
    const ST_int *period, *g_unit, *ustart, *upos, *u_gpos;
    const ST_double *g_lat, *g_lon, *g_time, *u_time, *S;
    const conley_i64 *g_cell;
    const ST_int *pstart;
    const conley_grid *grid;
    ST_double r_lat, h, slack;
} conley_ctx;

/* g of the row at grid position a (ga zeroed by the caller); returns the
 * number of its pairs */
static ST_double conley_row(const conley_ctx *c, ST_int a, ST_double *ga)
{
    const ctools_conley_spec *spec = c->spec;
    const ST_int K = c->K;
    const ST_double cutoff = spec->cutoff;
    const ST_double d2r = M_PI / 180.0;  /* pi()/180, as x*pi()/180 = x*(pi()/180) */
    const ST_double slack = c->slack, r_lat = c->r_lat, h = c->h;
    const ST_int row = c->grid[a].row;
    const ST_double ql = c->q_lat[row], qo = c->q_lon[row];
    const ST_double lon_scale = cgeo_cos(ql * d2r) * 111.0;
    const ST_double abs_scale = fabs(lon_scale);
    const ST_double r_lon = abs_scale > 0 ? cutoff / abs_scale * slack + 1e-12 : INFINITY;
    const conley_i64 c0 = (conley_i64)floor((ql - r_lat) / h);
    const conley_i64 c1 = (conley_i64)floor((ql + r_lat) / h);
    const ST_int u_a = c->g_unit ? c->g_unit[a] : -1;
    ST_int p_lo, p_hi;
    ST_double t_a = 0;
    if (!spec->acreg || !c->has_time) {
        p_lo = c->period[row];
        p_hi = p_lo + 1;
    } else {
        /* the periods within lagdist, bounded with a slack: the exact test
         * below decides */
        t_a = c->g_time[a];
        const ST_double sl = conley_slack(t_a, spec->lagdist);
        p_lo = conley_lower(c->tv, 0, c->P, (t_a - spec->lagdist) - sl);
        p_hi = conley_lower(c->tv, 0, c->P, nextafter((t_a + spec->lagdist) + sl, INFINITY));
    }
    ST_double npairs = 0;
    for (ST_int p = p_lo; p < p_hi; p++) {
        ST_double tw = 1.0;
        if (spec->acreg && c->has_time) {
            const ST_double gap = fabs(t_a - c->tv[p]);
            if (!(gap <= spec->lagdist)) continue;
            if (spec->hac) tw = 1.0 - gap / (spec->lagdist + 1.0);
        }
        const ST_int pe = c->pstart[p + 1];
        for (conley_i64 cc = c0; cc <= c1; cc++) {
            ST_int b = conley_grid_lower(c->g_cell, c->g_lon, c->pstart[p], pe, cc,
                                         isinf(r_lon) ? -INFINITY : qo - r_lon);
            for (; b < pe && c->g_cell[b] == cc; b++) {
                if (!isinf(r_lon) && c->g_lon[b] > qo + r_lon) break;
                if (spec->acreg && c->g_unit[b] == u_a) continue;
                const ST_double dla = 111.0 * (ql - c->g_lat[b]);
                const ST_double dlo = lon_scale * (qo - c->g_lon[b]);
                const ST_double dist = sqrt(dla * dla + dlo * dlo);
                if (!(dist <= cutoff)) continue;
                ST_double w;
                if (!spec->bartlett) w = tw;
                else if (spec->acreg) w = tw * (1.0 - fabs(dist / cutoff));
                else w = 1.0 - dist / cutoff;
                /* a pair counts by its weight (acreg's w :> 0) */
                if (w == 0.0) continue;
                npairs += 1;
                conley_axpy(ga, c->S + (size_t)b * K, w, K);
            }
        }
    }

    /* pairs within the row's unit, whose rows are in time order: those
     * within the lag, bounded with a slack, in that order */
    if (c->within) {
        const ST_double lag = spec->lag;
        const ST_int u = u_a, x = c->upos[a];
        const ST_int lo = c->ustart[u], hi = c->ustart[u + 1];
        const ST_double ta = c->u_time[x];
        ST_int ylo, yhi;
        if (spec->acreg && !(lag > 0)) {
            ylo = conley_lower(c->u_time, lo, hi, ta);
            yhi = conley_upper(c->u_time, ylo, hi, ta);
        } else {
            const ST_double sl = conley_slack(ta, lag);
            ylo = conley_lower(c->u_time, lo, hi, (ta - lag) - sl);
            yhi = conley_upper(c->u_time, ylo, hi, (ta + lag) + sl);
        }
        for (ST_int y = ylo; y < yhi; y++) {
            const ST_double tb = c->u_time[y];
            const ST_double gap = fabs(ta - tb);
            ST_double w;
            if (spec->acreg) {
                if (lag > 0) {
                    if (!(gap <= lag)) continue;
                    w = spec->hac ? 1.0 - gap / (lag + 1.0) : 1.0;
                } else {
                    if (tb != ta) continue;
                    w = 1.0;
                }
            } else {
                if (tb == ta || !(gap <= lag)) continue;
                w = 1.0 - gap / (lag + 1.0);
            }
            if (w == 0.0) continue;
            npairs += 1;
            conley_axpy(ga, c->S + (size_t)c->u_gpos[y] * K, w, K);
        }
    }
    return npairs;
}

/* m (K x K, column-major) += sum over the n rows of s g', columns l0..l1-1,
 * the rows in order */
static void conley_meat(long double *m, const ST_double *S, const ST_double *G, ST_int n, ST_int K,
                        ST_int l0, ST_int l1)
{
    for (ST_int a = 0; a < n; a++) {
        const ST_double *s = S + (size_t)a * K, *g = G + (size_t)a * K;
        /* column-major (k, l) at l * K + k */
        for (ST_int l = l0; l < l1; l++) {
            const long double gl = g[l];
            long double *col = m + (size_t)l * K;
            for (ST_int k = 0; k < K; k++) col[k] += (long double)s[k] * gl;
        }
    }
}

/* ------------------------------------------------------------------------ */
/* The covariance                                                           */
/* ------------------------------------------------------------------------ */

ST_retcode ctools_vce_conley(const ctools_vce_data *d, const ctools_conley_spec *spec,
                             ST_double dof_adj, ST_double *V, ctools_conley_info *info)
{
    const ST_int N = d->N, K = d->K;
    ST_int i;
    if (N < 1 || K < 1 || !spec || !spec->lat || !spec->lon) return 498;
    if (!(spec->cutoff > 0) || !isfinite(spec->cutoff)) return 498;
    if (!(spec->lag >= 0) || !(spec->lagdist >= 0)) return 498;
    if (!isfinite(dof_adj) || dof_adj <= 0) return 498;
    if (!spec->acreg && spec->lag > 0 && !spec->panel) return 498;
    const ST_double tscale = spec->tscale > 0 && isfinite(spec->tscale) ? spec->tscale : 1.0;

    cgeo_math_init();

    ST_retcode rc = 0;
    ST_double *e_w = NULL, *S = NULL, *tv = NULL, *g_lat = NULL, *g_lon = NULL;
    ST_double *q_lat_buf = NULL, *q_lon_buf = NULL, *g_time = NULL, *t_buf = NULL, *u_time = NULL;
    conley_i64 *g_cell = NULL;
    ST_int *period = NULL, *pstart = NULL, *g_unit = NULL, *unit_row = NULL, *uidx = NULL;
    ST_int *ustart = NULL, *u_rows = NULL, *upos = NULL, *u_gpos = NULL;
    conley_key *keys = NULL;
    conley_grid *grid = NULL;
    long double *blocks = NULL;
    conley_set set;
    memset(&set, 0, sizeof(set));
    ST_double pairs_total = 0;
    ST_int P = 1, U = N;

    /* ---- weighted residuals, as ctools_vce_cluster forms them ---- */
    e_w = (ST_double *)malloc((size_t)N * sizeof(*e_w));
    if (!e_w) { rc = 920; goto done; }
    {
        const int w_norm = d->normalize_weights && d->weights != NULL &&
                           (d->weight_type == 1 || d->weight_type == 3);
        ST_double scale = 1.0;
        if (w_norm && d->normalize_weights != 2) {
            ST_double sum_w = 0.0;
            for (i = 0; i < N; i++) sum_w += d->weights[i];
            if (!isfinite(sum_w) || sum_w <= 0) { rc = 498; goto done; }
            scale = (ST_double)N / sum_w;
        }
        for (i = 0; i < N; i++) {
            if (!d->weights) e_w[i] = d->resid[i];
            else if (d->weight_type == 2) e_w[i] = d->resid[i] * d->weights[i];
            else if (w_norm) {
                const ST_double wn = d->weights[i] * scale;
                e_w[i] = d->resid[i] * wn;
            } else e_w[i] = d->resid[i] * d->weights[i];
        }
    }
    /* the times, divided by the period length when it is not 1 */
    const ST_double *T = spec->time;
    if (T && tscale != 1.0) {
        t_buf = (ST_double *)malloc((size_t)N * sizeof(*t_buf));
        if (!t_buf) { rc = 920; goto done; }
        for (i = 0; i < N; i++) t_buf[i] = spec->time[i] / tscale;
        T = t_buf;
    }
    for (i = 0; i < N; i++) {
        if (!isfinite(spec->lat[i]) || !isfinite(spec->lon[i])) { rc = 498; goto done; }
        if (T && !isfinite(T[i])) { rc = 498; goto done; }
        if (spec->panel && !isfinite(spec->panel[i])) { rc = 498; goto done; }
    }

    /* ---- periods: distinct time values in increasing order ---- */
    period = (ST_int *)malloc((size_t)N * sizeof(*period));
    if (!period) { rc = 920; goto done; }
    if (T) {
        if (conley_set_init(&set)) { rc = 920; goto done; }
        for (i = 0; i < N; i++) {
            const ST_int p = conley_set_add(&set, T[i]);
            if (p < 0) { rc = 920; goto done; }
            period[i] = p;
        }
        P = set.count;
        keys = (conley_key *)malloc((size_t)P * sizeof(*keys));
        tv = (ST_double *)malloc((size_t)P * sizeof(*tv));
        ST_int *rank = (ST_int *)malloc((size_t)P * sizeof(*rank));
        if (!keys || !tv || !rank) { free(rank); rc = 920; goto done; }
        for (ST_int p = 0; p < P; p++) { keys[p].key = set.vals[p]; keys[p].row = p; }
        qsort(keys, (size_t)P, sizeof(*keys), conley_cmp_key);
        for (ST_int p = 0; p < P; p++) { tv[p] = keys[p].key; rank[keys[p].row] = p; }
        for (i = 0; i < N; i++) period[i] = rank[period[i]];
        free(rank);
        free(keys); keys = NULL;
        conley_set_free(&set);
    } else {
        tv = (ST_double *)malloc(sizeof(*tv));
        if (!tv) { rc = 920; goto done; }
        tv[0] = 0;
        for (i = 0; i < N; i++) period[i] = 0;
    }

    /* ---- panel units: rows sorted by (panel, time, row). Needed with
     * acreg (a unit's place and its own pairs) and for the serial pairs;
     * otherwise only their number ---- */
    const int within = spec->acreg || (spec->panel && spec->lag > 0 && T);
    if (within) {
        u_rows = (ST_int *)malloc((size_t)N * sizeof(*u_rows));
        unit_row = (ST_int *)malloc((size_t)N * sizeof(*unit_row));  /* unit of each row */
        if (!u_rows || !unit_row) { rc = 920; goto done; }
        if (spec->panel) {
            const ST_double *pv = spec->panel;
            int sorted = 1;
            for (i = 1; i < N && sorted; i++) {
                if (pv[i - 1] < pv[i]) continue;
                if (pv[i - 1] > pv[i] || (T && T[i - 1] > T[i])) sorted = 0;
            }
            if (sorted) {
                for (i = 0; i < N; i++) u_rows[i] = i;
            } else {
                /* the order of (panel, time, row): the units numbered in
                 * increasing order, their rows gathered in row order, then
                 * each unit's rows sorted by (time, row) */
                if (conley_set_init(&set)) { rc = 920; goto done; }
                for (i = 0; i < N; i++) {
                    const ST_int u = conley_set_add(&set, pv[i]);
                    if (u < 0) { rc = 920; goto done; }
                    unit_row[i] = u;
                }
                U = set.count;
                keys = (conley_key *)malloc((size_t)(N > U ? N : U) * sizeof(*keys));
                ustart = (ST_int *)calloc((size_t)U + 1, sizeof(*ustart));
                ST_int *rank = (ST_int *)malloc((size_t)U * sizeof(*rank));
                if (!keys || !ustart || !rank) { free(rank); rc = 920; goto done; }
                for (ST_int u = 0; u < U; u++) { keys[u].key = set.vals[u]; keys[u].row = u; }
                qsort(keys, (size_t)U, sizeof(*keys), conley_cmp_key);
                for (ST_int u = 0; u < U; u++) rank[keys[u].row] = u;
                conley_set_free(&set);
                for (i = 0; i < N; i++) {
                    unit_row[i] = rank[unit_row[i]];
                    ustart[unit_row[i] + 1]++;
                }
                free(rank);
                for (ST_int u = 0; u < U; u++) ustart[u + 1] += ustart[u];
                for (i = 0; i < N; i++) {
                    const ST_int x = ustart[unit_row[i]]++;
                    u_rows[x] = i;
                }
                for (ST_int u = U; u > 0; u--) ustart[u] = ustart[u - 1];
                ustart[0] = 0;
                if (T) {
                    ST_int u;
                    #pragma omp parallel for schedule(dynamic, 64) if (U > 64 && N > 20000)
                    for (u = 0; u < U; u++) {
                        const ST_int lo = ustart[u], n = ustart[u + 1] - lo;
                        int in_order = 1;
                        for (ST_int x = lo + 1; x < lo + n && in_order; x++)
                            in_order = !(T[u_rows[x - 1]] > T[u_rows[x]]);
                        if (in_order) continue;
                        conley_key *kk = keys + lo;
                        for (ST_int x = 0; x < n; x++) { kk[x].key = T[u_rows[lo + x]]; kk[x].row = u_rows[lo + x]; }
                        qsort(kk, (size_t)n, sizeof(*kk), conley_cmp_key);
                        for (ST_int x = 0; x < n; x++) u_rows[lo + x] = kk[x].row;
                    }
                }
                free(keys); keys = NULL;
                free(ustart); ustart = NULL;
            }
            U = 0;
            for (i = 0; i < N; i++) {
                if (i == 0 || pv[u_rows[i]] != pv[u_rows[i - 1]]) U++;
                unit_row[u_rows[i]] = U - 1;
            }
        } else {
            for (i = 0; i < N; i++) { u_rows[i] = i; unit_row[i] = i; }
            U = N;
        }
        ustart = (ST_int *)malloc((size_t)(U + 1) * sizeof(*ustart));
        if (!ustart) { rc = 920; goto done; }
        for (i = 0; i < N; i++)
            if (i == 0 || unit_row[u_rows[i]] != unit_row[u_rows[i - 1]]) ustart[unit_row[u_rows[i]]] = i;
        ustart[U] = N;
    } else if (spec->panel) {
        if (conley_set_init(&set)) { rc = 920; goto done; }
        for (i = 0; i < N; i++)
            if (conley_set_add(&set, spec->panel[i]) < 0) { rc = 920; goto done; }
        U = set.count;
        conley_set_free(&set);
    }

    /* ---- the query point of every row: its own location (Hsiang) or its
     * unit's first observation (acreg) ---- */
    const ST_double *q_lat = spec->lat, *q_lon = spec->lon;
    if (spec->acreg) {
        q_lat_buf = (ST_double *)malloc((size_t)N * sizeof(*q_lat_buf));
        q_lon_buf = (ST_double *)malloc((size_t)N * sizeof(*q_lon_buf));
        if (!q_lat_buf || !q_lon_buf) { rc = 920; goto done; }
        for (ST_int u = 0; u < U; u++) {
            const ST_int first = u_rows[ustart[u]];
            for (ST_int a = ustart[u]; a < ustart[u + 1]; a++) {
                q_lat_buf[u_rows[a]] = spec->lat[first];
                q_lon_buf[u_rows[a]] = spec->lon[first];
            }
        }
        q_lat = q_lat_buf;
        q_lon = q_lon_buf;
    }

    /* ---- the grid: rows by period, latitude band, longitude ---- */
    const ST_double slack = 1.0 + 1e-9;
    const ST_double r_lat = spec->cutoff / 111.0 * slack + 1e-12;
    ST_double h = r_lat;
    {
        ST_double maxabs = 0;
        for (i = 0; i < N; i++) {
            if (fabs(spec->lat[i]) > maxabs) maxabs = fabs(spec->lat[i]);
            if (fabs(q_lat[i]) > maxabs) maxabs = fabs(q_lat[i]);
        }
        if (maxabs / h > 1e15) h = maxabs / 1e15;
    }
    pstart = (ST_int *)calloc((size_t)P + 1, sizeof(*pstart));
    grid = (conley_grid *)malloc((size_t)N * sizeof(*grid));
    if (!pstart || !grid) { rc = 920; goto done; }
    for (i = 0; i < N; i++) pstart[period[i] + 1]++;
    for (ST_int p = 0; p < P; p++) pstart[p + 1] += pstart[p];
    {
        ST_int *fill = (ST_int *)malloc((size_t)P * sizeof(*fill));
        if (!fill) { rc = 920; goto done; }
        memcpy(fill, pstart, (size_t)P * sizeof(*fill));
        for (i = 0; i < N; i++) {
            conley_grid *gentry = &grid[fill[period[i]]++];
            gentry->cell = (conley_i64)floor(spec->lat[i] / h);
            gentry->lon = spec->lon[i];
            gentry->row = i;
        }
        free(fill);
    }
    int nthreads = 1;
#ifdef _OPENMP
    nthreads = omp_get_max_threads();
#endif
    ST_int pmax = 0;
    for (ST_int p = 0; p < P; p++)
        if (pstart[p + 1] - pstart[p] > pmax) pmax = pstart[p + 1] - pstart[p];
    if (P >= nthreads || pmax < 100000) {
        ST_int p;
        #pragma omp parallel for schedule(dynamic, 1) if (P > 1 && N > 20000)
        for (p = 0; p < P; p++)
            qsort(grid + pstart[p], (size_t)(pstart[p + 1] - pstart[p]), sizeof(*grid), conley_cmp_grid);
    } else {
        /* fewer periods than threads: each sorted by all of them */
        for (ST_int p = 0; p < P; p++)
            conley_sort_grid(grid + pstart[p], pstart[p + 1] - pstart[p], nthreads);
    }

    /* grid-order arrays and the scores in grid order; the unit order's
     * times and grid positions */
    g_cell = (conley_i64 *)malloc((size_t)N * sizeof(*g_cell));
    g_lat = (ST_double *)malloc((size_t)N * sizeof(*g_lat));
    g_lon = (ST_double *)malloc((size_t)N * sizeof(*g_lon));
    S = (ST_double *)malloc((size_t)N * (size_t)K * sizeof(*S));
    if (!g_cell || !g_lat || !g_lon || !S) { rc = 920; goto done; }
    if (spec->acreg && T) {
        g_time = (ST_double *)malloc((size_t)N * sizeof(*g_time));
        if (!g_time) { rc = 920; goto done; }
    }
    if (within) {
        g_unit = (ST_int *)malloc((size_t)N * sizeof(*g_unit));
        upos = (ST_int *)malloc((size_t)N * sizeof(*upos));
        u_gpos = (ST_int *)malloc((size_t)N * sizeof(*u_gpos));
        u_time = (ST_double *)malloc((size_t)N * sizeof(*u_time));
        uidx = (ST_int *)malloc((size_t)N * sizeof(*uidx));  /* unit-order position of each row */
        if (!g_unit || !upos || !u_gpos || !u_time || !uidx) { rc = 920; goto done; }
        for (i = 0; i < N; i++) {
            uidx[u_rows[i]] = i;
            u_time[i] = T ? T[u_rows[i]] : 0.0;
        }
    }
    {
        ST_int a;
        #pragma omp parallel for schedule(static) if ((size_t)N * (size_t)K > 200000)
        for (a = 0; a < N; a++) {
            const ST_int row = grid[a].row;
            g_cell[a] = grid[a].cell;
            g_lat[a] = spec->lat[row];
            g_lon[a] = spec->lon[row];
            if (g_time) g_time[a] = T[row];
            if (within) {
                const ST_int x = uidx[row];
                g_unit[a] = unit_row[row];
                upos[a] = x;
                u_gpos[x] = a;
            }
            const ST_double e = e_w[row];
            ST_double *s = S + (size_t)a * K;
            for (ST_int k = 0; k < K; k++) s[k] = d->X_eff[(size_t)k * N + row] * e;
        }
    }
    free(e_w); e_w = NULL;
    free(uidx); uidx = NULL;
    free(unit_row); unit_row = NULL;

    /* ---- g of every row and the meat sum_a s_a g_a' over fixed blocks of
     * rows, each block's g formed just before it enters ---- */
    const size_t KK = (size_t)K * K;
    ST_int block = CONLEY_BLOCK;
    if ((N + block - 1) / block > CONLEY_MAX_BLOCKS) block = (N + CONLEY_MAX_BLOCKS - 1) / CONLEY_MAX_BLOCKS;
    const ST_int nblocks = (N + block - 1) / block;
    blocks = (long double *)calloc((size_t)nblocks * KK, sizeof(*blocks));
    if (!blocks) { rc = 920; goto done; }
    {
        conley_ctx c;
        c.spec = spec;
        c.K = K;
        c.P = P;
        c.has_time = T != NULL;
        c.within = within;
        c.tv = tv;
        c.q_lat = q_lat;
        c.q_lon = q_lon;
        c.period = period;
        c.g_unit = g_unit;
        c.ustart = ustart;
        c.upos = upos;
        c.u_gpos = u_gpos;
        c.g_lat = g_lat;
        c.g_lon = g_lon;
        c.g_time = g_time;
        c.u_time = u_time;
        c.S = S;
        c.g_cell = g_cell;
        c.pstart = pstart;
        c.grid = grid;
        c.r_lat = r_lat;
        c.h = h;
        c.slack = slack;
        const size_t gsize = (size_t)block * (size_t)K;
        int failed = 0;
        if (nblocks >= 4 * nthreads) {
            /* blocks in parallel, each with its own g */
            #pragma omp parallel reduction(+ : pairs_total)
            {
                ST_double *Gb = (ST_double *)malloc(gsize * sizeof(*Gb));
                ST_int bl;
                if (!Gb) {
                    #pragma omp atomic write
                    failed = 1;
                }
                #pragma omp for schedule(dynamic, 1)
                for (bl = 0; bl < nblocks; bl++) {
                    if (!Gb) continue;
                    const ST_int a0 = bl * block, a1 = a0 + block < N ? a0 + block : N;
                    memset(Gb, 0, (size_t)(a1 - a0) * (size_t)K * sizeof(*Gb));
                    for (ST_int a = a0; a < a1; a++)
                        pairs_total += conley_row(&c, a, Gb + (size_t)(a - a0) * K);
                    conley_meat(blocks + (size_t)bl * KK, S + (size_t)a0 * K, Gb, a1 - a0, K, 0, K);
                }
                free(Gb);
            }
        } else {
            /* blocks in order, the rows of each in parallel */
            ST_double *Gb = (ST_double *)malloc(gsize * sizeof(*Gb));
            if (!Gb) failed = 1;
            for (ST_int bl = 0; bl < nblocks && !failed; bl++) {
                const ST_int a0 = bl * block, a1 = a0 + block < N ? a0 + block : N;
                const ST_int n = a1 - a0;
                ST_int a;
                ST_double bpairs = 0;
                memset(Gb, 0, (size_t)n * (size_t)K * sizeof(*Gb));
                #pragma omp parallel for schedule(dynamic, 256) reduction(+ : bpairs) if (n > 2000)
                for (a = a0; a < a1; a++)
                    bpairs += conley_row(&c, a, Gb + (size_t)(a - a0) * K);
                pairs_total += bpairs;
                long double *m = blocks + (size_t)bl * KK;
                ST_int l;
                #pragma omp parallel for schedule(static) if (K > 1 && (size_t)n * KK > 200000)
                for (l = 0; l < K; l++)
                    conley_meat(m, S + (size_t)a0 * K, Gb, n, K, l, l + 1);
            }
            free(Gb);
        }
        if (failed) { rc = 920; goto done; }
        for (ST_int b = 1; b < nblocks; b++) {
            const long double *m = blocks + (size_t)b * KK;
            for (size_t e = 0; e < KK; e++) blocks[e] += m[e];
        }
    }

    /* ---- V0 = D * M * D * dof_adj, then symmetric ---- */
    {
        const long double *M = blocks;
        long double *temp = (long double *)malloc(KK * sizeof(*temp));
        ST_double *V0 = (ST_double *)malloc(KK * sizeof(*V0));
        if (!temp || !V0) { free(temp); free(V0); rc = 920; goto done; }
        for (ST_int j = 0; j < K; j++)
            for (ST_int r = 0; r < K; r++) {
                long double acc = 0.0L;
                for (ST_int k = 0; k < K; k++)
                    acc += (long double)d->D[(size_t)k * K + r] * M[(size_t)j * K + k];
                temp[(size_t)j * K + r] = acc;
            }
        for (ST_int j = 0; j < K; j++)
            for (ST_int r = 0; r < K; r++) {
                long double acc = 0.0L;
                for (ST_int k = 0; k < K; k++)
                    acc += temp[(size_t)k * K + r] * (long double)d->D[(size_t)j * K + k];
                V0[(size_t)j * K + r] = (ST_double)(acc * (long double)dof_adj);
            }
        for (ST_int j = 0; j < K && !rc; j++)
            for (ST_int r = 0; r < K; r++) {
                const ST_double a = V0[(size_t)j * K + r], b = V0[(size_t)r * K + j];
                ST_double v;
                if (spec->acreg) v = r <= j ? a : b;  /* V0's upper triangle */
                else v = (a + b) / 2;
                if (!isfinite(v)) { rc = 498; break; }
                V[(size_t)j * K + r] = v;
            }
        free(temp); free(V0);
    }

    if (info && !rc) {
        info->pairs = pairs_total;
        info->periods = P;
        info->units = U;
    }

done:
    conley_set_free(&set);
    free(e_w); free(S); free(tv); free(g_lat); free(g_lon); free(q_lat_buf); free(q_lon_buf);
    free(g_time); free(g_cell); free(period); free(pstart); free(g_unit); free(unit_row); free(uidx);
    free(ustart); free(u_rows); free(upos); free(u_gpos); free(u_time); free(t_buf);
    free(keys); free(grid); free(blocks);
    return rc;
}

/* ------------------------------------------------------------------------ */
/* Specification from Stata scalars                                         */
/* ------------------------------------------------------------------------ */

static int conley_read_scalar(const char *prefix, const char *name, ST_double *val)
{
    char buf[96];
    snprintf(buf, sizeof(buf), "%sconley_%s", prefix, name);
    return SF_scal_use(buf, val) == 0;
}

ST_retcode ctools_conley_read_spec(const char *prefix, ctools_conley_spec *spec,
                                   ST_int *has_time, ST_int *has_panel)
{
    ST_double v;
    memset(spec, 0, sizeof(*spec));
    if (!conley_read_scalar(prefix, "cutoff", &v) || !(v > 0) || !isfinite(v)) return 198;
    spec->cutoff = v;
    spec->bartlett = conley_read_scalar(prefix, "bartlett", &v) && v != 0;
    spec->lag = conley_read_scalar(prefix, "lag", &v) && v > 0 && isfinite(v) ? v : 0;
    spec->acreg = conley_read_scalar(prefix, "acreg", &v) && v != 0;
    spec->lagdist = conley_read_scalar(prefix, "lagdist", &v) && v > 0 && isfinite(v) ? v : 0;
    spec->hac = conley_read_scalar(prefix, "hac", &v) && v != 0;
    spec->tscale = conley_read_scalar(prefix, "tscale", &v) && v > 0 && isfinite(v) ? v : 1.0;
    *has_time = conley_read_scalar(prefix, "has_time", &v) && v != 0;
    *has_panel = conley_read_scalar(prefix, "has_panel", &v) && v != 0;
    return 0;
}

ST_retcode ctools_conley_save_info(const char *prefix, const ctools_conley_info *info)
{
    char buf[96];
    ST_retcode rc;
    snprintf(buf, sizeof(buf), "%sconley_pairs", prefix);
    if ((rc = ctools_scal_save(buf, info->pairs))) return rc;
    snprintf(buf, sizeof(buf), "%sconley_periods", prefix);
    if ((rc = ctools_scal_save(buf, (ST_double)info->periods))) return rc;
    snprintf(buf, sizeof(buf), "%sconley_units", prefix);
    return ctools_scal_save(buf, (ST_double)info->units);
}
