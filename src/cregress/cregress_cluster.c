/*
 * cregress_cluster.c
 *
 * Group sums and the clustered middle matrix of cregress (see
 * cregress_cluster.h).
 *
 * A clustered middle matrix is the cross product of the groups' score sums.
 * Two arrangements give it:
 *   - the table: one row of sums per group (cl_scores()), filled in one pass
 *     over the rows per column, then its cross product. It serves while the
 *     table is small next to the data.
 *   - by rows: a group of one row is that row's own outer product, so all of
 *     them together are one weighted cross product of the design
 *     (creg_struct_cross() with weights s_i^2, no grouping at all); the rows
 *     of larger groups are dealt to partitions of consecutive groups, each
 *     small enough for the cache, and every partition forms and squares its
 *     own table (cl_grouped()). Indicators by level stay unformed there too:
 *     a group touches only the levels its rows have.
 * With several cluster variables the groups of a combination are the cells
 * of its variables. What is known about them saves most of the work:
 *   - combinations with the same groups (one variable nested in another)
 *     carry the same middle matrix, and their factors cancel exactly;
 *   - when the finest cells are few next to the rows, one pass over the rows
 *     sums the scores by cell and every combination adds up cells;
 *   - otherwise the rows alone in their cell, as in a panel clustered by
 *     unit and period, are found by a bit per possible cell (which also
 *     numbers cells without a sort: a cell's number is the count of bits set
 *     before it) or, when those would be too many, by hash tables over the
 *     dealt rows; only the other rows are grouped at all.
 *
 * Part of the ctools Stata plugin suite.
 */

#include "cregress_cluster.h"
#include "cregress_cross.h"
#include "../ctools_config.h"
#include "../ctools_hdfe_utils.h"
#include "../ctools_matrix.h"
#include "../ctools_ols.h"
#include "../hdfe/hdfe_remap.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

/* Below this many row-columns the passes run on one thread */
#define CREG_CPARALLEL 200000.0
/* Chunks of rows of the group sums: at most CREG_GCHUNKS, each at least
 * CREG_GBLOCK rows, about CREG_GUNITS of them over all columns, and their
 * tables within CREG_GBUDGET bytes. They depend on N, G and the number of
 * columns alone. */
#define CREG_GBLOCK 65536
#define CREG_GCHUNKS 32
#define CREG_GUNITS 48
/* Groups of a block when the chunks' tables are added up */
#define CREG_GMERGE 512
#define CREG_GBUDGET ((size_t)1 << 28)
/* A table of score sums: its bytes at most, and each factor's cells (group
 * by level) at most */
#define CREG_SCORE_BYTES ((double)(1 << 28))
#define CREG_SCORE_CELLS ((double)(1 << 24))
/* It is filled in row order, by blocks of rows with tables of their own,
 * with at least this many rows per group on average (or at most
 * CREG_TABLE_SMALL groups), and at most CREG_TABLE_LARGE groups; otherwise
 * the rows are dealt to the cache-sized parts of one table */
#define CREG_TABLE_ROWS 16
#define CREG_TABLE_SMALL 4096
#define CREG_TABLE_LARGE 262144
/* The finest cells are summed first, and the combinations from them, with at
 * least this many rows per cell on average */
#define CREG_CELL_ROWS 4
/* The rows alone in their group are taken apart when no more than one row in
 * CREG_ALONE_ROWS is not its group's first */
#define CREG_ALONE_ROWS 4
/* A table of bits, one per possible cell, numbers cells while it has at most
 * this many per row; beyond, the rows are dealt and hashed (cl_hash()) */
#define CREG_CELL_BITS 8.0
/* Bytes of the threads' own tables of bits at most */
#define CREG_OWN_BITS ((double)(1 << 27))
/* Dealt rows: the rows and bytes of score sums a partition aims for, the
 * partitions at most, and the chunks of them whose totals cl_grouped() keeps
 * apart (within CREG_CHUNK_BYTES) */
#define CREG_PART_ROWS 16384
#define CREG_PART_BYTES ((size_t)1 << 19)
#define CREG_PARTS 4096
#define CREG_PCHUNKS 64
#define CREG_CHUNK_BYTES ((size_t)1 << 28)

int creg_level_ids(const ST_double *v, ST_int N, ST_int *cl, ST_int *G)
{
    HDFE_RemapOrder ord;
    memset(&ord, 0, sizeof(ord));
    const int rc = hdfe_remap_levels_ordered(v, N, cl, G, &ord);
    free(ord.first_row);
    free(ord.single_rows);
    if (rc == 0)
        return 0;
    if (rc < 0)
        return -1;
    /* too many clusters for the parallel route: serially */
    return remap_and_count(v, N, cl, G, NULL, NULL, NULL) == 0 ? 0 : -1;
}

/* Rows lo..hi-1 of nc (1 to 4) plain columns x, times w (NULL: one), into
 * their groups' compensated sums: group g has the nc sums, then their
 * errors, at sc + 2 nc (g - 1). Several columns to a pass: a group's next
 * row waits for its last one's sums, and in data sorted by group every row
 * does, so one column at a time would leave the adders idle. */
static CTOOLS_INLINE void cl_sum_columns(const int nc, const ST_double *const *x,
                                         const ST_double *w, const ST_int *lv, ST_int lo,
                                         ST_int hi, ST_double *sc)
{
    const ST_double *x0 = x[0], *x1 = x[nc > 1 ? 1 : 0];
    const ST_double *x2 = x[nc > 2 ? 2 : 0], *x3 = x[nc > 3 ? 3 : 0];
    for (ST_int i = lo; i < hi; i++)
    {
        const ST_double wi = w ? w[i] : 1.0;
        ST_double *p = sc + 2 * nc * (size_t)(lv[i] - 1);
        ST_double v[4] = {x0[i] * wi, x1[i] * wi, x2[i] * wi, x3[i] * wi};
        for (int c = 0; c < nc; c++)
        {
            const ST_double t = p[c] + v[c];
            const ST_double z = t - p[c];
            p[nc + c] += (p[c] - (t - z)) + (v[c] - z);
            p[c] = t;
        }
    }
}

ST_retcode creg_group_sums(const ST_double *const *cols, const ST_double *level, ST_int nc,
                           const ST_double *w, ST_int N, const ST_int *lv, ST_int G,
                           ST_double *gsum, ST_double *counts)
{
    /* passes of up to four plain columns; an indicator column, and the
     * counts (column nc), one of its own */
    const ST_int columns = nc + (counts != NULL);
    if (columns <= 0)
        return 0;
    ST_int *first = (ST_int *)malloc(((size_t)columns + 1) * sizeof(ST_int));
    if (!first)
        return 920;
    ST_int tasks = 0;
    for (ST_int k = 0; k < columns; tasks++)
    {
        first[tasks] = k;
        ST_int n = 1;
        if (k < nc && level[k] < 0)
            while (n < 4 && k + n < nc && level[k + n] < 0)
                n++;
        k += n;
    }
    first[tasks] = columns;
    const size_t table = 2 * (size_t)G; /* per column */
    ST_int nch = N / CREG_GBLOCK;
    if (nch > CREG_GCHUNKS)
        nch = CREG_GCHUNKS;
    /* no more chunks than keep every thread busy, and none whose table has
     * more entries to clear and add up than the chunk has rows */
    if (nch > (CREG_GUNITS + tasks - 1) / tasks)
        nch = (CREG_GUNITS + tasks - 1) / tasks;
    if (nch > N / G)
        nch = N / G;
    while (nch > 1 && (size_t)nch * columns * table * sizeof(ST_double) > CREG_GBUDGET)
        nch /= 2;
    if (nch < 1)
        nch = 1;
    /* a chunk's tables: those of its passes in order, table doubles per
     * column; a pass of n columns keeps each group's sums, then errors */
    ST_double *part = (ST_double *)calloc((size_t)columns * nch * table, sizeof(ST_double));
    if (!part)
    {
        free(first);
        return 920;
    }
    const long long units = (long long)tasks * nch;
    long long u;
#pragma omp parallel for schedule(dynamic, 1) if (units > 1 && (double)N * columns > CREG_CPARALLEL)
    for (u = 0; u < units; u++)
    {
        const ST_int task = (ST_int)(u / nch), ch = (ST_int)(u % nch);
        const ST_int k = first[task], n = first[task + 1] - k;
        const ST_int lo = (ST_int)(((long long)ch * N) / nch);
        const ST_int hi = (ST_int)(((long long)(ch + 1) * N) / nch);
        ST_double *sc = part + ((size_t)ch * columns + k) * table;
        if (k < nc && level[k] < 0)
        {
            switch (n)
            {
            case 1:
                cl_sum_columns(1, cols + k, w, lv, lo, hi, sc);
                break;
            case 2:
                cl_sum_columns(2, cols + k, w, lv, lo, hi, sc);
                break;
            case 3:
                cl_sum_columns(3, cols + k, w, lv, lo, hi, sc);
                break;
            default:
                cl_sum_columns(4, cols + k, w, lv, lo, hi, sc);
                break;
            }
            continue;
        }
        const ST_double *x = k < nc ? cols[k] : NULL;
        for (ST_int i = lo; i < hi; i++)
        {
            const ST_double in = x ? (x[i] == level[k] ? 1.0 : 0.0) : 1.0;
            const ST_double v = w ? in * w[i] : in;
            ST_double *p = sc + 2 * (size_t)(lv[i] - 1);
            const ST_double t = p[0] + v;
            const ST_double z = t - p[0];
            p[1] += (p[0] - (t - z)) + (v - z);
            p[0] = t;
        }
    }
    /* the chunks' tables added in order, blocks of groups in parallel */
    const ST_int gblocks = (G + CREG_GMERGE - 1) / CREG_GMERGE;
    const long long merges = (long long)tasks * gblocks;
    long long e;
#pragma omp parallel for schedule(static) if (merges > 1 && (double)G * columns * nch > CREG_CPARALLEL / 4)
    for (e = 0; e < merges; e++)
    {
        const ST_int task = (ST_int)(e / gblocks), gb = (ST_int)(e % gblocks);
        const ST_int k = first[task], n = first[task + 1] - k;
        const ST_int g0 = gb * CREG_GMERGE, g1 = gb == gblocks - 1 ? G : g0 + CREG_GMERGE;
        dd_real a[4 * CREG_GMERGE];
        for (ST_int g = 0; g < (g1 - g0) * n; g++)
            a[g] = (dd_real){0.0, 0.0};
        for (ST_int ch = 0; ch < nch; ch++)
        {
            const ST_double *p = part + ((size_t)ch * columns + k) * table + 2 * n * (size_t)g0;
            for (ST_int g = 0; g < g1 - g0; g++, p += 2 * n)
                for (ST_int c = 0; c < n; c++)
                    a[g * n + c] = dd_add_d(dd_add_d(a[g * n + c], p[c]), p[n + c]);
        }
        for (ST_int c = 0; c < n; c++)
        {
            ST_double *out = (k < nc ? gsum + (size_t)(k + c) * G : counts) + g0;
            for (ST_int g = 0; g < g1 - g0; g++)
                out[g] = a[g * n + c].hi + a[g * n + c].lo;
        }
    }
    free(first);
    free(part);
    return 0;
}

/* The kept columns: the dense ones, and which factors have a kept indicator */
typedef struct
{
    const creg_scores *z;
    ST_int m;             /* kept columns and the constant */
    ST_int nk;            /* kept dense columns */
    const ST_double **dc; /* nk: the columns */
    ST_int *dj;           /* nk: their positions among the kept columns */
    ST_int *dpos;         /* Kk: the position in dc, or -1 for an indicator */
    int *used;            /* nf: the factor has a kept indicator */
} cl_kept;

static void cl_kept_free(cl_kept *q)
{
    free((void *)q->dc);
    free(q->dj);
    free(q->dpos);
    free(q->used);
}

static ST_retcode cl_kept_init(cl_kept *q, const creg_scores *z)
{
    memset(q, 0, sizeof(*q));
    q->z = z;
    q->m = z->Kk + (z->with_const ? 1 : 0);
    q->dc = (const ST_double **)malloc(((size_t)z->Kk + 1) * sizeof(*q->dc));
    q->dj = (ST_int *)malloc(((size_t)z->Kk + 1) * sizeof(ST_int));
    q->dpos = (ST_int *)malloc(((size_t)z->Kk + 1) * sizeof(ST_int));
    q->used = (int *)calloc((size_t)z->lay->nf + 1, sizeof(int));
    if (!q->dc || !q->dj || !q->dpos || !q->used)
        return 920;
    for (ST_int j = 0; j < z->Kk; j++)
    {
        const ST_int k = z->keep[j];
        q->dpos[j] = -1;
        if (z->lay->dpos[k] < 0)
        {
            q->used[z->lay->fidx[k]] = 1;
            continue;
        }
        q->dpos[j] = q->nk;
        q->dj[q->nk] = j;
        q->dc[q->nk++] = z->D[z->lay->dpos[k]];
    }
    return 0;
}

/* Whether the score sums of G groups fit in a table */
static int cl_fits(const cl_kept *q, double G)
{
    if (G * q->m * sizeof(ST_double) > CREG_SCORE_BYTES)
        return 0;
    for (ST_int f = 0; f < q->z->lay->nf; f++)
        if (q->used[f] && G * q->z->lay->L[f] > CREG_SCORE_CELLS)
            return 0;
    return 1;
}

/* Rows dealt, in their order, to partitions of consecutive groups: a
 * partition's groups (width of them, the last fewer) and its rows are few
 * enough for the cache. Fixed by n, G and the columns alone. */
typedef struct
{
    ST_int parts, width;
    size_t *start; /* parts + 1 */
    size_t most;   /* rows of the largest partition */
    ST_int *row;   /* n: the rows, partition by partition */
    ST_int *cell;  /* n: the row's group less the partition's first */
    ST_int *with;  /* n: a second value of the row, when asked for */
} cl_deal;

static void cl_deal_free(cl_deal *d)
{
    free(d->start);
    free(d->row);
    free(d->cell);
    free(d->with);
    memset(d, 0, sizeof(*d));
}

/* Rows per block of a pass over n rows: fixed by n */
static ST_int cl_blocks(ST_int n)
{
    const ST_int nb = n / CREG_GBLOCK;
    return nb > CREG_PCHUNKS ? CREG_PCHUNKS : nb < 1 ? 1 : nb;
}
static ST_int cl_block_at(ST_int n, ST_int nb, ST_int b) { return (ST_int)(((long long)b * n) / nb); }

/* n rows in groups grp[r], base .. base + G - 1; nd columns of sums per
 * group are kept in the cache. row NULL: row r is r. */
static ST_retcode cl_deal_rows(cl_deal *d, const ST_int *row, const ST_int *grp, ST_int base,
                               const ST_int *with, ST_int n, ST_int G, ST_int nd)
{
    memset(d, 0, sizeof(*d));
    size_t want = (size_t)n / CREG_PART_ROWS;
    const size_t by_bytes = (size_t)G * nd * sizeof(ST_double) / CREG_PART_BYTES;
    if (by_bytes > want)
        want = by_bytes;
    want = want < 1 ? 1 : want > CREG_PARTS ? CREG_PARTS : want;
    int shift = 0;
    while ((size_t)((G - 1) >> shift) + 1 > want)
        shift++;
    d->width = (ST_int)1 << shift;
    d->parts = ((G - 1) >> shift) + 1;
    const ST_int nb = cl_blocks(n), parts = d->parts, mask = d->width - 1;
    size_t *put = (size_t *)calloc((size_t)nb * parts, sizeof(size_t));
    d->start = (size_t *)calloc((size_t)parts + 1, sizeof(size_t));
    d->row = (ST_int *)malloc((size_t)n * sizeof(ST_int));
    d->cell = (ST_int *)malloc((size_t)n * sizeof(ST_int));
    if (with)
        d->with = (ST_int *)malloc((size_t)n * sizeof(ST_int));
    if (!put || !d->start || !d->row || !d->cell || (with && !d->with))
    {
        free(put);
        cl_deal_free(d);
        return 920;
    }
    ST_int b;
#pragma omp parallel for schedule(static) if (n > 100000)
    for (b = 0; b < nb; b++)
    {
        size_t *c = put + (size_t)b * parts;
        for (ST_int r = cl_block_at(n, nb, b); r < cl_block_at(n, nb, b + 1); r++)
            c[(grp[r] - base) >> shift]++;
    }
    size_t at = 0;
    for (ST_int p = 0; p < parts; p++)
    {
        d->start[p] = at;
        for (b = 0; b < nb; b++)
        {
            size_t *c = put + (size_t)b * parts + p;
            const size_t k = *c;
            *c = at;
            at += k;
        }
        if (at - d->start[p] > d->most)
            d->most = at - d->start[p];
    }
    d->start[parts] = at;
#pragma omp parallel for schedule(static) if (n > 100000)
    for (b = 0; b < nb; b++)
    {
        size_t *c = put + (size_t)b * parts;
        for (ST_int r = cl_block_at(n, nb, b); r < cl_block_at(n, nb, b + 1); r++)
        {
            const ST_int g = grp[r] - base;
            const size_t e = c[g >> shift]++;
            d->row[e] = row ? row[r] : r;
            d->cell[e] = g & mask;
            if (with)
                d->with[e] = with[r];
        }
    }
    free(put);
    return 0;
}

/* The groups of partition p */
static ST_int cl_deal_width(const cl_deal *d, ST_int G, ST_int p)
{
    return p == d->parts - 1 ? G - p * d->width : d->width;
}

/* The score sums of n rows, row[r] in group cell[r]: the kept dense column a
 * in U[a * stride + cell], and in T[cell] the sums of the weighted residuals,
 * which also go to sv (n). U and T are zeroed first (w groups). */
static void cl_sum_dealt(const cl_kept *q, const ST_int *row, const ST_int *cell, ST_int n,
                         ST_int w, size_t stride, ST_double *U, ST_double *T, ST_double *sv)
{
    const ST_double *s = q->z->s;
    const ST_int nk = q->nk;
    for (ST_int a = 0; a < nk; a++)
        memset(U + (size_t)a * stride, 0, (size_t)w * sizeof(ST_double));
    memset(T, 0, (size_t)w * sizeof(ST_double));
    for (ST_int r = 0; r < n; r++)
    {
        sv[r] = s[row[r]];
        T[cell[r]] += sv[r];
    }
    ST_int a = 0;
    for (; a + 4 <= nk; a += 4)
    {
        const ST_double *x0 = q->dc[a], *x1 = q->dc[a + 1];
        const ST_double *x2 = q->dc[a + 2], *x3 = q->dc[a + 3];
        ST_double *u0 = U + (size_t)a * stride, *u1 = u0 + stride;
        ST_double *u2 = u1 + stride, *u3 = u2 + stride;
        for (ST_int r = 0; r < n; r++)
        {
            const ST_int i = row[r], c = cell[r];
            const ST_double v = sv[r];
            u0[c] += v * x0[i];
            u1[c] += v * x1[i];
            u2[c] += v * x2[i];
            u3[c] += v * x3[i];
        }
    }
    for (; a < nk; a++)
    {
        const ST_double *x = q->dc[a];
        ST_double *u = U + (size_t)a * stride;
        for (ST_int r = 0; r < n; r++)
            u[cell[r]] += sv[r] * x[row[r]];
    }
}

/* cl_scores() without indicators for many groups: every partition of the
 * dealt rows fills its part of the table */
static ST_retcode cl_scores_dealt(const cl_kept *q, const ST_int *ids, ST_int G, ST_double *U)
{
    const ST_int N = q->z->N, nk = q->nk;
    cl_deal d;
    ST_retcode rc = cl_deal_rows(&d, NULL, ids, 1, NULL, N, G, nk + 1);
    if (rc)
        return rc;
    int fail = 0;
    ST_int p;
#pragma omp parallel for schedule(dynamic, 1) if (d.parts > 1 && (double)N * (nk + 1) > CREG_CPARALLEL) reduction(| : fail)
    for (p = 0; p < d.parts; p++)
    {
        const ST_int n = (ST_int)(d.start[p + 1] - d.start[p]), w = cl_deal_width(&d, G, p);
        const size_t first = (size_t)p * d.width;
        ST_double *sv = (ST_double *)malloc(((size_t)n + 1) * sizeof(ST_double));
        ST_double *own = q->z->with_const ? NULL : (ST_double *)malloc((size_t)w * sizeof(ST_double));
        if (!sv || (!q->z->with_const && !own))
            fail = 1;
        else
            cl_sum_dealt(q, d.row + d.start[p], d.cell + d.start[p], n, w, (size_t)G, U + first,
                         own ? own : U + (size_t)nk * G + first, sv);
        free(sv);
        free(own);
    }
    cl_deal_free(&d);
    return fail ? 920 : 0;
}

/* The number of cells up to which their scores are summed first and the
 * combinations from them (indicators need a table in row order) */
static double cl_most_cells(const cl_kept *q)
{
    const ST_int N = q->z->N;
    double most = N / CREG_CELL_ROWS;
    if (q->nk < q->z->Kk)
        most = N / CREG_TABLE_ROWS < CREG_TABLE_LARGE ? N / CREG_TABLE_ROWS : CREG_TABLE_LARGE;
    for (; most >= 1 && !cl_fits(q, most); most /= 2)
        ;
    return most;
}

/* Whether the score table of G groups is filled in row order */
static int cl_in_order(const cl_kept *q, ST_int G)
{
    return G <= CREG_TABLE_SMALL || (G <= q->z->N / CREG_TABLE_ROWS && G <= CREG_TABLE_LARGE);
}

/* U (G x m, column-major): the sum of the scores of every group's rows */
static ST_retcode cl_scores(const cl_kept *q, const ST_int *ids, ST_int G, ST_double *U)
{
    const creg_scores *z = q->z;
    const creg_layout *lay = z->lay;
    const ST_int nk = q->nk, N = z->N;
    const int plain = nk == z->Kk; /* no indicators: the columns are in place */
    if (plain && !cl_in_order(q, G))
        return cl_scores_dealt(q, ids, G, U);
    ST_retcode rc = 0;
    ST_double *T = z->with_const ? U + (size_t)z->Kk * G : NULL;
    ST_double *Town = NULL, *gs = NULL, *F = NULL;
    ST_int *cell = NULL;
    ST_double *lev = (ST_double *)malloc(((size_t)nk + 1) * sizeof(ST_double));
    if (!plain)
    {
        gs = (ST_double *)malloc(((size_t)nk * G + 1) * sizeof(ST_double));
        cell = (ST_int *)malloc((size_t)N * sizeof(ST_int));
        if (!T)
            T = Town = (ST_double *)malloc((size_t)G * sizeof(ST_double));
    }
    if (!lev || (!plain && (!gs || !cell || !T)))
    {
        rc = 920;
        goto done;
    }
    for (ST_int a = 0; a < nk; a++)
        lev[a] = -1.0;
    if ((rc = creg_group_sums(q->dc, lev, nk, z->s, N, ids, G, plain ? U : gs, T)))
        goto done;
    for (ST_int a = 0; !plain && a < nk; a++)
        memcpy(U + (size_t)q->dj[a] * G, gs + (size_t)a * G, (size_t)G * sizeof(ST_double));
    /* each factor: the sums by group and level, then each kept indicator
     * less its mean times the group's sum */
    for (ST_int f = 0; f < lay->nf; f++)
    {
        if (!q->used[f])
            continue;
        const ST_int L = lay->L[f];
        const ST_double *fv = lay->fv[f];
        free(F);
        F = (ST_double *)malloc((size_t)G * L * sizeof(ST_double));
        if (!F)
        {
            rc = 920;
            goto done;
        }
        ST_int i, j;
#pragma omp parallel for schedule(static) if (N > 200000)
        for (i = 0; i < N; i++)
            cell[i] = (ids[i] - 1) * L + (ST_int)fv[i] + 1;
        if ((rc = creg_group_sums(NULL, NULL, 0, z->s, N, cell, G * L, NULL, F)))
            goto done;
#pragma omp parallel for schedule(static) if ((double)G * z->Kk > CREG_CPARALLEL)
        for (j = 0; j < z->Kk; j++)
        {
            const ST_int k = z->keep[j];
            if (lay->fidx[k] != f)
                continue;
            const ST_double mk = z->mean ? z->mean[k] : 0.0;
            ST_double *u = U + (size_t)j * G;
            const ST_double *v = F + lay->lev[k];
            for (ST_int g = 0; g < G; g++)
                u[g] = v[(size_t)g * L] - mk * T[g];
        }
    }
done:
    free(lev);
    free(gs);
    free(cell);
    free(Town);
    free(F);
    return rc;
}

/* M = U'U for a table of n rows and m columns (column-major) */
static ST_retcode cl_square(const ST_double *U, ST_int n, ST_int m, ST_double *M)
{
    const ST_double **u = (const ST_double **)malloc((size_t)m * sizeof(*u));
    if (!u)
        return 920;
    for (ST_int j = 0; j < m; j++)
        u[j] = U + (size_t)j * n;
    const ST_retcode rc = creg_cross_cols(u, NULL, n, m, 0, M);
    free((void *)u);
    return rc;
}

/* M += sum_i a_i z_i z_i' over the rows */
static ST_retcode cl_weighted(const cl_kept *q, const ST_double *a, ST_double *M)
{
    const creg_scores *z = q->z;
    const ST_int m = q->m;
    if (z->Kk == 0)
    {
        ST_double sum = 0.0;
        const ST_retcode rc = creg_column_sums(&a, NULL, 1, NULL, z->N, NULL, 1, &sum);
        if (!rc)
            M[0] += sum;
        return rc;
    }
    /* without indicators by level the kept columns alone */
    const int plain = q->nk == z->Kk;
    creg_layout sub;
    memset(&sub, 0, sizeof(sub));
    if (plain && creg_layout_dense(&sub, z->Kk) != 0)
        return 920;
    const creg_layout *lay = plain ? &sub : z->lay;
    const ST_int KS = lay->K + (z->with_const ? 1 : 0);
    ST_double *S = (ST_double *)malloc((size_t)KS * KS * sizeof(ST_double));
    ST_retcode rc = S ? creg_struct_cross(lay, plain ? q->dc : z->D, z->N, a,
                                          plain ? NULL : z->mean, z->with_const, 0, S)
                      : 920;
    for (ST_int j = 0; !rc && j < m; j++)
    {
        const ST_int cj = j == z->Kk ? lay->K : (plain ? j : z->keep[j]);
        for (ST_int k = 0; k < m; k++)
            M[(size_t)j * m + k] +=
                S[(size_t)cj * KS + (k == z->Kk ? lay->K : (plain ? k : z->keep[k]))];
    }
    free(S);
    creg_layout_free(&sub);
    return rc;
}

/* Where a chunk's totals are: the dense columns' and the group sum's cross
 * products (nd x nd), then for each used factor the sums of those by level
 * (L x nd), then for each pair of used factors f <= h the products by their
 * two levels (L_f x L_h) */
typedef struct
{
    ST_int nd;
    size_t *by_level; /* nf */
    size_t *by_pair;  /* nf x nf */
    size_t size;
} cl_totals;

static int cl_totals_init(cl_totals *t, const cl_kept *q)
{
    const creg_layout *lay = q->z->lay;
    const ST_int nf = lay->nf;
    t->nd = q->nk + 1;
    t->by_level = (size_t *)calloc((size_t)nf + 1, sizeof(size_t));
    t->by_pair = (size_t *)calloc((size_t)nf * nf + 1, sizeof(size_t));
    if (!t->by_level || !t->by_pair)
        return -1;
    t->size = (size_t)t->nd * t->nd;
    for (ST_int f = 0; f < nf; f++)
    {
        if (!q->used[f])
            continue;
        t->by_level[f] = t->size;
        t->size += (size_t)lay->L[f] * t->nd;
        for (ST_int h = f; h < nf; h++)
        {
            if (!q->used[h])
                continue;
            t->by_pair[(size_t)f * nf + h] = t->size;
            t->size += (size_t)lay->L[f] * lay->L[h];
        }
    }
    return 0;
}

/* The indicators' part of a partition's totals: the rows (row[r], in group
 * cell[r] of w, weighted residual sv[r]) by group, and for every group the
 * products of its levels' sums with each other and with its row of the
 * table U (w x nd). start and ord: w + 1 and n of scratch; at, level and
 * val: the factors' level tables (at all -1 between groups). */
static void cl_partition_levels(const cl_kept *q, const cl_totals *t, const ST_int *row,
                                const ST_int *cell, const ST_double *sv, ST_int n, ST_int w,
                                const ST_double *U, ST_int *start, ST_int *ord, ST_double *u,
                                ST_int *const *at, ST_int *const *level, ST_double *const *val,
                                ST_int *count, ST_double *tot)
{
    const creg_layout *lay = q->z->lay;
    const ST_int nf = lay->nf, nd = t->nd;
    memset(start, 0, ((size_t)w + 1) * sizeof(ST_int));
    for (ST_int r = 0; r < n; r++)
        start[cell[r] + 1]++;
    for (ST_int c = 0; c < w; c++)
        start[c + 1] += start[c];
    for (ST_int r = 0; r < n; r++)
        ord[start[cell[r]]++] = r;
    /* start[c] is now the end of group c */
    for (ST_int c = 0; c < w; c++)
    {
        const ST_int lo = c ? start[c - 1] : 0, hi = start[c];
        if (lo == hi)
            continue;
        for (ST_int a = 0; a < nd; a++)
            u[a] = U[(size_t)a * w + c];
        for (ST_int f = 0; f < nf; f++)
        {
            if (!q->used[f])
                continue;
            const ST_double *fv = lay->fv[f];
            ST_int nl = 0;
            for (ST_int o = lo; o < hi; o++)
            {
                const ST_int r = ord[o], l = (ST_int)fv[row[r]];
                ST_int e = at[f][l];
                if (e < 0)
                {
                    e = at[f][l] = nl++;
                    level[f][e] = l;
                    val[f][e] = 0.0;
                }
                val[f][e] += sv[r];
            }
            count[f] = nl;
        }
        for (ST_int f = 0; f < nf; f++)
        {
            if (!q->used[f])
                continue;
            for (ST_int e = 0; e < count[f]; e++)
            {
                const ST_double v = val[f][e];
                const ST_int l = level[f][e];
                ST_double *g = tot + t->by_level[f] + (size_t)l * nd;
                for (ST_int a = 0; a < nd; a++)
                    g[a] += v * u[a];
                for (ST_int h = f; h < nf; h++)
                {
                    if (!q->used[h])
                        continue;
                    ST_double *p = tot + t->by_pair[(size_t)f * nf + h] + (size_t)l * lay->L[h];
                    for (ST_int e2 = 0; e2 < count[h]; e2++)
                        p[level[h][e2]] += v * val[h][e2];
                }
                at[f][l] = -1;
            }
        }
    }
}

/* M += the totals, every indicator less its mean */
static void cl_assemble(const cl_kept *q, const cl_totals *t, const ST_double *tot, ST_double *M)
{
    const creg_scores *z = q->z;
    const creg_layout *lay = z->lay;
    const ST_int m = q->m, nd = t->nd, T = nd - 1, nf = lay->nf;
    for (ST_int j = 0; j < m; j++)
    {
        const ST_int aj = j == z->Kk ? T : q->dpos[j];
        for (ST_int k = j; k < m; k++)
        {
            const ST_int ak = k == z->Kk ? T : q->dpos[k];
            ST_double v;
            if (aj >= 0 && ak >= 0)
                v = tot[(size_t)aj * nd + ak];
            else if (aj >= 0 || ak >= 0)
            {
                const ST_int c = z->keep[aj >= 0 ? k : j], a = aj >= 0 ? aj : ak;
                const ST_double mean = z->mean ? z->mean[c] : 0.0;
                v = tot[t->by_level[lay->fidx[c]] + (size_t)lay->lev[c] * nd + a] -
                    mean * tot[(size_t)a * nd + T];
            }
            else
            {
                ST_int c = z->keep[j], d = z->keep[k];
                if (lay->fidx[c] > lay->fidx[d])
                {
                    const ST_int swap = c;
                    c = d;
                    d = swap;
                }
                const ST_int f = lay->fidx[c], h = lay->fidx[d];
                const ST_double mc = z->mean ? z->mean[c] : 0.0, md = z->mean ? z->mean[d] : 0.0;
                v = tot[t->by_pair[(size_t)f * nf + h] + (size_t)lay->lev[c] * lay->L[h] +
                        lay->lev[d]] -
                    mc * tot[t->by_level[h] + (size_t)lay->lev[d] * nd + T] -
                    md * tot[t->by_level[f] + (size_t)lay->lev[c] * nd + T] +
                    mc * md * tot[(size_t)T * nd + T];
            }
            M[(size_t)j * m + k] += v;
            if (k != j)
                M[(size_t)k * m + j] += v;
        }
    }
}

/*
 * M += sum over groups of u_g u_g' for n rows: row[r] in group grp[r],
 * 0..G-1, or with row NULL row r in group grp[r], 1..G (a group may be
 * empty). The rows are dealt; each partition sums its groups' scores into a
 * table that stays in the cache and adds its cross products to the totals of
 * its chunk of partitions; the chunks are added in order.
 */
static ST_retcode cl_grouped(const cl_kept *q, const ST_int *row, const ST_int *grp, ST_int n,
                             ST_int G, ST_double *M)
{
    const creg_layout *lay = q->z->lay;
    const ST_int nk = q->nk, nd = nk + 1, nf = lay->nf;
    const int levels = nk < q->z->Kk;
    if (n <= 0 || G <= 0)
        return 0;
    cl_deal d;
    cl_totals t;
    memset(&t, 0, sizeof(t));
    ST_double *tot = NULL;
    ST_retcode rc = cl_deal_rows(&d, row, grp, row ? 0 : 1, NULL, n, G, nd);
    if (rc)
        return rc;
    if (cl_totals_init(&t, q) != 0)
    {
        rc = 920;
        goto done;
    }
    ST_int nch = d.parts < CREG_PCHUNKS ? d.parts : CREG_PCHUNKS;
    while (nch > 1 && (size_t)nch * t.size * sizeof(ST_double) > CREG_CHUNK_BYTES)
        nch /= 2;
    tot = (ST_double *)calloc((size_t)nch * t.size, sizeof(ST_double));
    if (!tot)
    {
        rc = 920;
        goto done;
    }
    int fail = 0;
    ST_int ch;
#pragma omp parallel for schedule(dynamic, 1) if (nch > 1 && (double)n * nd > CREG_CPARALLEL) reduction(| : fail)
    for (ch = 0; ch < nch; ch++)
    {
        ST_double *mine = tot + (size_t)ch * t.size;
        ST_double *U = (ST_double *)malloc((size_t)nd * d.width * sizeof(ST_double));
        ST_double *sv = (ST_double *)malloc((d.most + 1) * sizeof(ST_double));
        ST_double *S = (ST_double *)malloc((size_t)nd * nd * sizeof(ST_double));
        /* the level tables: at (all -1), level and val for every used factor */
        ST_int **at = NULL, **level = NULL, *ibuf = NULL, *first = NULL, *ord = NULL, *count = NULL;
        ST_double **val = NULL, *dbuf = NULL, *u = NULL;
        int ok = U && sv && S;
        if (levels && ok)
        {
            size_t sum = 0;
            for (ST_int f = 0; f < nf; f++)
                sum += q->used[f] ? (size_t)lay->L[f] : 0;
            at = (ST_int **)calloc((size_t)nf, sizeof(*at));
            level = (ST_int **)calloc((size_t)nf, sizeof(*level));
            val = (ST_double **)calloc((size_t)nf, sizeof(*val));
            count = (ST_int *)calloc((size_t)nf, sizeof(ST_int));
            ibuf = (ST_int *)malloc(2 * sum * sizeof(ST_int));
            dbuf = (ST_double *)malloc(sum * sizeof(ST_double));
            first = (ST_int *)malloc(((size_t)d.width + 1) * sizeof(ST_int));
            ord = (ST_int *)malloc((d.most + 1) * sizeof(ST_int));
            u = (ST_double *)malloc((size_t)nd * sizeof(ST_double));
            ok = at && level && val && count && ibuf && dbuf && first && ord && u;
            size_t o = 0;
            for (ST_int f = 0; ok && f < nf; f++)
            {
                if (!q->used[f])
                    continue;
                at[f] = ibuf + o;
                level[f] = ibuf + sum + o;
                val[f] = dbuf + o;
                for (ST_int l = 0; l < lay->L[f]; l++)
                    at[f][l] = -1;
                o += (size_t)lay->L[f];
            }
        }
        for (ST_int p = cl_block_at(d.parts, nch, ch); ok && p < cl_block_at(d.parts, nch, ch + 1); p++)
        {
            const ST_int *pr = d.row + d.start[p], *pc = d.cell + d.start[p];
            const ST_int np = (ST_int)(d.start[p + 1] - d.start[p]), w = cl_deal_width(&d, G, p);
            if (np == 0)
                continue;
            cl_sum_dealt(q, pr, pc, np, w, (size_t)w, U, U + (size_t)nk * w, sv);
            if (cl_square(U, w, nd, S))
            {
                ok = 0;
                break;
            }
            for (size_t e = 0; e < (size_t)nd * nd; e++)
                mine[e] += S[e];
            if (levels)
                cl_partition_levels(q, &t, pr, pc, sv, np, w, U, first, ord, u, at, level, val,
                                    count, mine);
        }
        if (!ok)
            fail = 1;
        free(U);
        free(sv);
        free(S);
        free(at);
        free(level);
        free(val);
        free(count);
        free(ibuf);
        free(dbuf);
        free(first);
        free(ord);
        free(u);
    }
    if (fail)
    {
        rc = 920;
        goto done;
    }
    {
        long long e;
#pragma omp parallel for schedule(static) if ((double)t.size * nch > CREG_CPARALLEL)
        for (e = 0; e < (long long)t.size; e++)
        {
            dd_real sum = {0.0, 0.0};
            for (ST_int c = 0; c < nch; c++)
                sum = dd_add_d(sum, tot[(size_t)c * t.size + (size_t)e]);
            tot[e] = sum.hi + sum.lo;
        }
    }
    cl_assemble(q, &t, tot, M);
done:
    cl_deal_free(&d);
    free(tot);
    free(t.by_level);
    free(t.by_pair);
    return rc;
}

/* The rows that share their group with others, in order, and their groups
 * numbered 0..G-1 among themselves; every other row is alone in its group */
typedef struct
{
    ST_int n;
    ST_int *row, *grp;
    ST_int G;
} cl_shared;

static void cl_shared_free(cl_shared *h)
{
    free(h->row);
    free(h->grp);
    memset(h, 0, sizeof(*h));
}

static int cl_threads(void)
{
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

/* A bit for each cell of the pairs (x, y), x and y one-based: the cell's
 * place is its number (x - 1) Gy + y - 1 */
typedef struct
{
    const ST_int *x, *y;
    size_t Gy;
    size_t words;
    uint64_t *seen;    /* some row has the cell */
    uint64_t *several; /* more than one row has */
} cl_bits;

static inline size_t cl_place(const cl_bits *t, ST_int i)
{
    return (size_t)(t->x[i] - 1) * t->Gy + (size_t)(t->y[i] - 1);
}

static inline int cl_has(const uint64_t *bits, size_t c) { return (int)((bits[c >> 6] >> (c & 63)) & 1); }

/* Fills seen and several (allocated here); *again: the rows less the cells
 * seen. A team's members fill tables of their own, which are then combined,
 * while those are small: rows of all threads fall on the same few cache
 * lines there, and sharing them costs more than the rest of the pass.
 * Beyond that the threads share one table. The bits are the same. */
static ST_retcode cl_bits_fill(cl_bits *t, ST_int n, ST_int *again_out)
{
    const size_t words = t->words;
    ST_int nb = n > 200000 ? cl_threads() : 1;
    if ((double)words * nb * 2 * sizeof(uint64_t) > CREG_OWN_BITS)
        nb = 0; /* one table for all */
    const size_t tables = nb > 1 ? (size_t)nb : 1;
    t->seen = (uint64_t *)calloc(words * tables, sizeof(uint64_t));
    t->several = (uint64_t *)calloc(words * tables, sizeof(uint64_t));
    if (!t->seen || !t->several)
        return 920;
    ST_int i;
    if (nb == 0)
    {
        ST_int again = 0;
#pragma omp parallel for schedule(static) reduction(+ : again)
        for (i = 0; i < n; i++)
        {
            const size_t c = cl_place(t, i);
            const uint64_t bit = (uint64_t)1 << (c & 63);
            if (!(__atomic_load_n(&t->seen[c >> 6], __ATOMIC_RELAXED) & bit) &&
                !(__atomic_fetch_or(&t->seen[c >> 6], bit, __ATOMIC_RELAXED) & bit))
                continue;
            again++;
            if (!(__atomic_load_n(&t->several[c >> 6], __ATOMIC_RELAXED) & bit))
                __atomic_fetch_or(&t->several[c >> 6], bit, __ATOMIC_RELAXED);
        }
        *again_out = again;
        return 0;
    }
    ST_int b;
#pragma omp parallel for schedule(static, 1) if (nb > 1)
    for (b = 0; b < nb; b++)
    {
        uint64_t *seen = t->seen + (size_t)b * words, *several = t->several + (size_t)b * words;
        for (ST_int r = cl_block_at(n, nb, b); r < cl_block_at(n, nb, b + 1); r++)
        {
            const size_t c = cl_place(t, r);
            const uint64_t bit = (uint64_t)1 << (c & 63);
            several[c >> 6] |= seen[c >> 6] & bit;
            seen[c >> 6] |= bit;
        }
    }
    ST_int cells = 0;
    long long w;
#pragma omp parallel for schedule(static) if ((double)words * nb > 100000) reduction(+ : cells)
    for (w = 0; w < (long long)words; w++)
    {
        uint64_t seen = t->seen[w], several = t->several[w];
        for (ST_int m = 1; m < nb; m++)
        {
            const uint64_t more = t->seen[(size_t)m * words + (size_t)w];
            several |= (seen & more) | t->several[(size_t)m * words + (size_t)w];
            seen |= more;
        }
        t->seen[w] = seen;
        t->several[w] = several;
        cells += __builtin_popcountll(seen);
    }
    *again_out = n - cells;
    return 0;
}

static void cl_bits_free(cl_bits *t)
{
    free(t->seen);
    free(t->several);
    t->seen = t->several = NULL;
}

/* The bits set before every word (allocated), and *total of them */
static ST_int *cl_ranks(const uint64_t *bits, size_t words, ST_int *total)
{
    ST_int *before = (ST_int *)malloc(words * sizeof(ST_int));
    if (!before)
        return NULL;
    ST_int sum[CREG_PCHUNKS + 1] = {0};
    const long long nb = words > 65536 ? CREG_PCHUNKS : 1;
    long long b;
#pragma omp parallel for schedule(static) if (nb > 1)
    for (b = 0; b < nb; b++)
    {
        ST_int k = 0;
        for (size_t w = words * (size_t)b / (size_t)nb; w < words * (size_t)(b + 1) / (size_t)nb; w++)
        {
            before[w] = k;
            k += __builtin_popcountll(bits[w]);
        }
        sum[b + 1] = k;
    }
    for (b = 0; b < nb; b++)
        sum[b + 1] += sum[b];
#pragma omp parallel for schedule(static) if (nb > 1)
    for (b = 1; b < nb; b++)
        for (size_t w = words * (size_t)b / (size_t)nb; w < words * (size_t)(b + 1) / (size_t)nb; w++)
            before[w] += sum[b];
    *total = sum[nb];
    return before;
}

static inline ST_int cl_rank(const uint64_t *bits, const ST_int *before, size_t c)
{
    return before[c >> 6] + __builtin_popcountll(bits[c >> 6] & (((uint64_t)1 << (c & 63)) - 1));
}

/* The pairs' bits without their memory; words 0 when they would be more than
 * CREG_CELL_BITS per row */
static cl_bits cl_bits_plan(const ST_int *x, ST_int Gx, const ST_int *y, ST_int Gy, ST_int n)
{
    cl_bits t;
    memset(&t, 0, sizeof(t));
    t.x = x;
    t.y = y;
    t.Gy = (size_t)Gy;
    if ((double)Gx * Gy <= CREG_CELL_BITS * n + 4096.0)
        t.words = ((size_t)Gx * (size_t)Gy + 63) / 64;
    return t;
}

/* The rows that share their cell, with their groups, from the bits */
static ST_retcode cl_shared_bits(const cl_bits *t, ST_int n, cl_shared *h)
{
    const ST_int nb = cl_blocks(n);
    ST_int at[CREG_PCHUNKS + 1] = {0}, b;
#pragma omp parallel for schedule(static) if (n > 100000)
    for (b = 0; b < nb; b++)
    {
        ST_int k = 0;
        for (ST_int i = cl_block_at(n, nb, b); i < cl_block_at(n, nb, b + 1); i++)
            k += cl_has(t->several, cl_place(t, i));
        at[b + 1] = k;
    }
    for (b = 0; b < nb; b++)
        at[b + 1] += at[b];
    h->n = at[nb];
    if (h->n == 0)
        return 0;
    h->row = (ST_int *)malloc((size_t)h->n * sizeof(ST_int));
    h->grp = (ST_int *)malloc((size_t)h->n * sizeof(ST_int));
    ST_int *before = cl_ranks(t->several, t->words, &h->G);
    if (!h->row || !h->grp || !before)
    {
        free(before);
        return 920;
    }
#pragma omp parallel for schedule(static) if (n > 100000)
    for (b = 0; b < nb; b++)
    {
        ST_int e = at[b];
        for (ST_int i = cl_block_at(n, nb, b); i < cl_block_at(n, nb, b + 1); i++)
        {
            const size_t c = cl_place(t, i);
            if (!cl_has(t->several, c))
                continue;
            h->row[e] = i;
            h->grp[e++] = cl_rank(t->several, before, c);
        }
    }
    free(before);
    return 0;
}

/*
 * The cells of the pairs (x, y) of n rows, x in 1..Gx with the more groups,
 * by hash tables: the rows are dealt by x and each partition numbers its
 * pairs in order of first appearance, so data in the order of x keep it.
 * *cells: their number. Then ids (allocated in *ids) with every row's cell,
 * 1..cells, when there are at most `few` cells; otherwise the rows that
 * share theirs in h (NULL when few is n: then ids are always given).
 */
static ST_retcode cl_hash(const ST_int *x, ST_int Gx, const ST_int *y, ST_int n, double few,
                          ST_int *cells, ST_int **ids, cl_shared *h)
{
    cl_deal d;
    ST_retcode rc = cl_deal_rows(&d, NULL, x, 1, y, n, Gx, 1);
    if (rc)
        return rc;
    /* by dealt row its cell in the partition, by cell its rows (a
     * partition's cells are at most its rows and start where they do); by
     * partition the cells, and the shared cells and rows, of those before */
    ST_int *own = (ST_int *)malloc((size_t)n * sizeof(ST_int));
    ST_int *size = (ST_int *)malloc((size_t)n * sizeof(ST_int));
    ST_int *before = (ST_int *)calloc(3 * ((size_t)d.parts + 1), sizeof(ST_int));
    if (!own || !size || !before)
    {
        rc = 920;
        goto done;
    }
    int fail = 0;
    ST_int p;
#pragma omp parallel for schedule(dynamic, 1) if (d.parts > 1 && n > 100000) reduction(| : fail)
    for (p = 0; p < d.parts; p++)
    {
        const size_t lo = d.start[p];
        const ST_int np = (ST_int)(d.start[p + 1] - lo);
        if (np == 0)
            continue;
        const ST_int *a = d.cell + lo, *b = d.with + lo;
        ST_int *o = own + lo, *k = size + lo;
        int bits = 4;
        while (((size_t)1 << bits) < 2 * (size_t)np)
            bits++;
        const size_t mask = ((size_t)1 << bits) - 1;
        /* a slot: 1 + the first row of its cell */
        ST_int *slot = (ST_int *)calloc(mask + 1, sizeof(ST_int));
        if (!slot)
        {
            fail = 1;
            continue;
        }
        ST_int c = 0;
        for (ST_int r = 0; r < np; r++)
        {
            const uint64_t key = ((uint64_t)(uint32_t)a[r] << 32) | (uint32_t)b[r];
            uint64_t v = key * UINT64_C(0xD6E8FEB86659FD93);
            v = (v ^ (v >> 32)) * UINT64_C(0xD6E8FEB86659FD93);
            size_t e = (size_t)(v >> (64 - bits));
            while (slot[e] && (a[slot[e] - 1] != a[r] || b[slot[e] - 1] != b[r]))
                e = (e + 1) & mask;
            if (slot[e])
                k[o[r] = o[slot[e] - 1]]++;
            else
            {
                slot[e] = r + 1;
                k[c] = 1;
                o[r] = c++;
            }
        }
        free(slot);
        ST_int shared = 0, rows = 0;
        for (ST_int g = 0; g < c; g++)
        {
            shared += k[g] > 1;
            rows += k[g] > 1 ? k[g] : 0;
        }
        before[3 * (size_t)(p + 1)] = c;
        before[3 * (size_t)(p + 1) + 1] = shared;
        before[3 * (size_t)(p + 1) + 2] = rows;
    }
    if (fail)
    {
        rc = 920;
        goto done;
    }
    for (p = 0; p < d.parts; p++)
        for (int v = 0; v < 3; v++)
            before[3 * (size_t)(p + 1) + v] += before[3 * (size_t)p + v];
    const ST_int *all = before + 3 * (size_t)d.parts;
    *cells = all[0];
    const int number = (double)all[0] <= few;
    if (number)
        *ids = (ST_int *)malloc((size_t)n * sizeof(ST_int));
    else
    {
        h->G = all[1];
        h->n = all[2];
        h->row = (ST_int *)malloc(((size_t)h->n + 1) * sizeof(ST_int));
        h->grp = (ST_int *)malloc(((size_t)h->n + 1) * sizeof(ST_int));
    }
    if (number ? !*ids : !h->row || !h->grp)
    {
        rc = 920;
        goto done;
    }
#pragma omp parallel for schedule(dynamic, 1) if (d.parts > 1 && n > 100000)
    for (p = 0; p < d.parts; p++)
    {
        const ST_int *at = before + 3 * (size_t)p;
        const size_t lo = d.start[p], hi = d.start[p + 1];
        if (number)
        {
            for (size_t e = lo; e < hi; e++)
                (*ids)[d.row[e]] = at[0] + own[e] + 1;
            continue;
        }
        /* the shared cells' numbers, in place of their sizes */
        ST_int *k = size + lo, g = at[1], e2 = at[2];
        for (ST_int c = 0; c < before[3 * (size_t)(p + 1)] - at[0]; c++)
            k[c] = k[c] > 1 ? g++ : -1;
        for (size_t e = lo; e < hi; e++)
            if (k[own[e]] >= 0)
            {
                h->row[e2] = d.row[e];
                h->grp[e2++] = k[own[e]];
            }
    }
done:
    cl_deal_free(&d);
    free(own);
    free(size);
    free(before);
    return rc;
}

/* The same from the groups ids (1..G) of every row */
static ST_retcode cl_shared_groups(const ST_int *ids, ST_int G, ST_int n, cl_shared *h)
{
    ST_retcode rc = 0;
    ST_int *size = (ST_int *)calloc((size_t)G, sizeof(ST_int));
    if (!size)
        return 920;
    ST_int i;
#pragma omp parallel for schedule(static) if (n > 200000)
    for (i = 0; i < n; i++)
        __atomic_fetch_add(&size[ids[i] - 1], 1, __ATOMIC_RELAXED);
    /* size becomes the group's number among the shared ones, or -1 */
    for (ST_int g = 0; g < G; g++)
    {
        h->n += size[g] > 1 ? size[g] : 0;
        size[g] = size[g] > 1 ? h->G++ : -1;
    }
    if (h->n > 0)
    {
        h->row = (ST_int *)malloc((size_t)h->n * sizeof(ST_int));
        h->grp = (ST_int *)malloc((size_t)h->n * sizeof(ST_int));
        if (!h->row || !h->grp)
            rc = 920;
        else
        {
            const ST_int nb = cl_blocks(n);
            ST_int at[CREG_PCHUNKS + 1] = {0}, b;
#pragma omp parallel for schedule(static) if (n > 100000)
            for (b = 0; b < nb; b++)
            {
                ST_int k = 0;
                for (ST_int r = cl_block_at(n, nb, b); r < cl_block_at(n, nb, b + 1); r++)
                    k += size[ids[r] - 1] >= 0;
                at[b + 1] = k;
            }
            for (b = 0; b < nb; b++)
                at[b + 1] += at[b];
#pragma omp parallel for schedule(static) if (n > 100000)
            for (b = 0; b < nb; b++)
            {
                ST_int e = at[b];
                for (ST_int r = cl_block_at(n, nb, b); r < cl_block_at(n, nb, b + 1); r++)
                    if (size[ids[r] - 1] >= 0)
                    {
                        h->row[e] = r;
                        h->grp[e++] = size[ids[r] - 1];
                    }
            }
        }
    }
    free(size);
    return rc;
}

/* M (zeroed) = sum over groups of u_g u_g' where most groups are small: the
 * rows alone in their group by one weighted cross product, the others by
 * cl_grouped() */
static ST_retcode cl_by_rows(const cl_kept *q, const cl_shared *h, ST_double *M)
{
    const ST_int N = q->z->N;
    const ST_double *s = q->z->s;
    if (h->n < N)
    {
        ST_double *a = (ST_double *)malloc((size_t)N * sizeof(ST_double));
        if (!a)
            return 920;
        ST_int i;
#pragma omp parallel for schedule(static) if (N > 200000)
        for (i = 0; i < N; i++)
            a[i] = s[i] * s[i];
#pragma omp parallel for schedule(static) if (h->n > 200000)
        for (i = 0; i < h->n; i++)
            a[h->row[i]] = 0.0;
        const ST_retcode rc = cl_weighted(q, a, M);
        free(a);
        if (rc)
            return rc;
    }
    return h->n ? cl_grouped(q, h->row, h->grp, h->n, h->G, M) : 0;
}

/* M = sum over the G groups of ids of u_g u_g' */
static ST_retcode cl_meat(const cl_kept *q, const ST_int *ids, ST_int G, ST_double *M)
{
    const ST_int N = q->z->N, m = q->m;
    ST_retcode rc;
    if (cl_fits(q, G) && cl_in_order(q, G))
    {
        ST_double *U = (ST_double *)malloc((size_t)G * m * sizeof(ST_double));
        if (!U)
            return 920;
        rc = cl_scores(q, ids, G, U);
        if (!rc)
            rc = cl_square(U, G, m, M);
        free(U);
        return rc;
    }
    memset(M, 0, (size_t)m * m * sizeof(ST_double));
    /* groups of a few rows: every row grouped, unless most are alone */
    if (G <= N - N / CREG_ALONE_ROWS)
        return cl_grouped(q, NULL, ids, N, G, M);
    cl_shared h;
    memset(&h, 0, sizeof(h));
    rc = G == N ? 0 : cl_shared_groups(ids, G, N, &h);
    if (!rc)
        rc = cl_by_rows(q, &h, M);
    cl_shared_free(&h);
    return rc;
}

/* One combination of cluster variables (or their only variable) */
typedef struct
{
    ST_int G;          /* groups, 0 while not known */
    const ST_int *ids; /* 1..G by row, NULL when not formed */
    ST_int *own;       /* ids allocated for the combination */
    int rep;           /* the first combination with the same groups */
    ST_double coef;    /* of the middle matrix of these groups */
} cl_part;

/* The cells of the pairs of groups of x and y, numbered 1..p->G by the bits
 * t (filled) */
static ST_retcode cl_number(const cl_bits *t, ST_int n, cl_part *p)
{
    p->own = (ST_int *)malloc((size_t)n * sizeof(ST_int));
    ST_int *before = cl_ranks(t->seen, t->words, &p->G);
    if (!p->own || !before)
    {
        free(before);
        return 920;
    }
    p->ids = p->own;
    ST_int i;
#pragma omp parallel for schedule(static) if (n > 200000)
    for (i = 0; i < n; i++)
        p->own[i] = cl_rank(t->seen, before, cl_place(t, i)) + 1;
    free(before);
    return 0;
}

/* The same by the bits or by hash tables, whichever suits */
static ST_retcode cl_intersect(const cl_part *x, const cl_part *y, ST_int n, cl_part *p)
{
    if (x->G < y->G)
    {
        const cl_part *swap = x;
        x = y;
        y = swap;
    }
    cl_bits t = cl_bits_plan(x->ids, x->G, y->ids, y->G, n);
    ST_retcode rc;
    if (t.words)
    {
        ST_int again;
        rc = cl_bits_fill(&t, n, &again);
        if (!rc)
            rc = cl_number(&t, n, p);
        cl_bits_free(&t);
    }
    else
    {
        rc = cl_hash(x->ids, x->G, y->ids, n, (double)n, &p->G, &p->own, NULL);
        p->ids = p->own;
    }
    return rc;
}

/* The combinations' groups over n rows (those not known yet), which of them
 * coincide, and the factor on each distinct set of groups' middle matrix */
static ST_retcode cl_parts(int Q, ST_int n, cl_part *part)
{
    const int full = (1 << Q) - 1;
    for (int mask = 1; mask <= full; mask++)
    {
        cl_part *p = &part[mask];
        int top = 1;
        while (top * 2 <= mask)
            top *= 2;
        const int sub = mask ^ top;
        p->rep = mask;
        if (sub && !p->G)
        {
            const cl_part *same = part[sub].G == n ? &part[sub] : part[top].G == n ? &part[top] : NULL;
            if (same)
            {
                p->G = n;
                p->ids = same->ids;
            }
            else
            {
                const ST_retcode rc = cl_intersect(&part[sub], &part[top], n, p);
                if (rc)
                    return rc;
            }
        }
        /* a combination with no more groups than one of its parts has the
         * same groups */
        for (int d = 1; sub && d <= mask; d *= 2)
            if ((mask & d) && part[mask ^ d].G == p->G)
            {
                p->rep = part[mask ^ d].rep;
                break;
            }
        int odd = 0;
        for (int d = 1; d <= mask; d *= 2)
            odd ^= (mask & d) != 0;
        if (p->G > 1)
        {
            const ST_double f = (ST_double)p->G / (p->G - 1.0);
            part[p->rep].coef += odd ? f : -f;
        }
    }
    return 0;
}

static void cl_parts_free(int Q, cl_part *part)
{
    for (int mask = 1; mask < (1 << Q); mask++)
        free(part[mask].own);
    memset(part, 0, ((size_t)1 << Q) * sizeof(*part));
}

/* M += the middle matrices of every combination from the finest cells'
 * score sums: U (cells x m), ids[d] variable d's group of every cell */
static ST_retcode cl_from_cells(int Q, ST_int cells, ST_int m, const ST_double *U,
                                const ST_int *const *ids, const ST_int *G, cl_part *part,
                                ST_double *M)
{
    const int full = (1 << Q) - 1;
    const size_t mm = (size_t)m * m;
    cl_parts_free(Q, part);
    for (int d = 0; d < Q; d++)
    {
        part[1 << d].G = G[d];
        part[1 << d].ids = ids[d];
    }
    part[full].G = cells;
    ST_retcode rc = cl_parts(Q, cells, part);
    ST_double *Mp = (ST_double *)malloc(mm * sizeof(ST_double));
    if (!Mp)
        rc = 920;
    for (int mask = 1; mask <= full && !rc; mask++)
    {
        const cl_part *p = &part[mask];
        if (p->rep != mask || p->coef == 0.0)
            continue;
        if (p->G == cells)
            rc = cl_square(U, cells, m, Mp);
        else
        {
            const ST_int Gp = p->G;
            const ST_int *g = p->ids;
            ST_double *Up = (ST_double *)calloc((size_t)Gp * m, sizeof(ST_double));
            if (!Up)
            {
                rc = 920;
                break;
            }
            ST_int j;
#pragma omp parallel for schedule(static) if ((double)cells * m > CREG_CPARALLEL)
            for (j = 0; j < m; j++)
            {
                const ST_double *u = U + (size_t)j * cells;
                ST_double *v = Up + (size_t)j * Gp;
                for (ST_int c = 0; c < cells; c++)
                    v[g[c] - 1] += u[c];
            }
            rc = cl_square(Up, Gp, m, Mp);
            free(Up);
        }
        for (size_t e = 0; e < mm && !rc; e++)
            M[e] += p->coef * Mp[e];
    }
    free(Mp);
    return rc;
}

/* The score sums of the finest cells, in *U_out (cells x m), and in cid[d]
 * variable d's group of every cell (all allocated here). known: every row's
 * cell, 1..cells_in; or NULL, and the cells are the cells_in products of
 * the variables' groups, the empty ones left out. *cells: their number. */
static ST_retcode cl_cells(const cl_kept *q, int Q, const ST_int *const *ids, const ST_int *G,
                           const ST_int *known, ST_int cells_in, ST_int *cells, ST_double **U_out,
                           ST_int **cid)
{
    const ST_int N = q->z->N, m = q->m;
    ST_retcode rc = 0;
    ST_int n = cells_in;
    ST_int *code = NULL;
    unsigned char *occ = NULL;
    ST_double *U = NULL;
    ST_int i;
    if (!known)
    {
        code = (ST_int *)malloc((size_t)N * sizeof(ST_int));
        occ = (unsigned char *)calloc((size_t)n, 1);
        if (!code || !occ)
        {
            rc = 920;
            goto done;
        }
#pragma omp parallel for schedule(static) if (N > 200000)
        for (i = 0; i < N; i++)
        {
            ST_int c = ids[0][i] - 1;
            for (int d = 1; d < Q; d++)
                c = c * G[d] + ids[d][i] - 1;
            code[i] = c + 1;
            if (!__atomic_load_n(&occ[c], __ATOMIC_RELAXED))
                __atomic_store_n(&occ[c], 1, __ATOMIC_RELAXED);
        }
        known = code;
    }
    U = (ST_double *)malloc((size_t)n * m * sizeof(ST_double));
    if (!U)
    {
        rc = 920;
        goto done;
    }
    if ((rc = cl_scores(q, known, n, U)))
        goto done;
    if (occ)
    {
        /* the occupied cells, and every variable's group from the code */
        ST_int nc = 0;
        for (ST_int c = 0; c < n; c++)
            nc += occ[c];
        for (int d = 0; d < Q; d++)
            if (!(cid[d] = (ST_int *)malloc((size_t)nc * sizeof(ST_int))))
            {
                rc = 920;
                goto done;
            }
        ST_int o = 0;
        for (ST_int c = 0; c < n; c++)
        {
            if (!occ[c])
                continue;
            ST_int r = c;
            for (int d = Q - 1; d >= 0; d--)
            {
                cid[d][o] = r % G[d] + 1;
                r /= G[d];
            }
            o++;
        }
        for (ST_int j = 0; j < m && nc < n; j++)
        {
            const ST_double *from = U + (size_t)j * n;
            ST_double *to = U + (size_t)j * nc;
            o = 0;
            for (ST_int c = 0; c < n; c++)
                if (occ[c])
                    to[o++] = from[c];
        }
        n = nc;
    }
    else
    {
        for (int d = 0; d < Q; d++)
            if (!(cid[d] = (ST_int *)malloc((size_t)n * sizeof(ST_int))))
            {
                rc = 920;
                goto done;
            }
        /* every row of a cell writes the same groups */
#pragma omp parallel for schedule(static) if (N > 200000)
        for (i = 0; i < N; i++)
            for (int d = 0; d < Q; d++)
                CTOOLS_HDFE_STORE(&cid[d][known[i] - 1], ids[d][i]);
    }
    *cells = n;
    *U_out = U;
    U = NULL;
done:
    free(code);
    free(occ);
    free(U);
    return rc;
}

ST_retcode creg_cluster_meat(const creg_scores *z, int Q, const ST_int *const *ids_in,
                             const ST_int *G_in, ST_int *counts, ST_double *M)
{
    const ST_int N = z->N;
    const int full = (1 << Q) - 1;
    ST_retcode rc = 0;
    cl_kept q;
    rc = cl_kept_init(&q, z);
    const ST_int m = q.m;
    const size_t mm = (size_t)m * m;
    ST_double *Mp = NULL, *U = NULL;
    /* the rows that share their cell of all the variables, when known */
    cl_shared shared;
    int listed = 0;
    memset(&shared, 0, sizeof(shared));
    cl_part *part = (cl_part *)calloc((size_t)1 << Q, sizeof(*part));
    ST_int *cid[CREG_CLUSTER_MAX] = {NULL};
    if (!part)
        rc = 920;
    if (rc)
        goto done;
    memset(M, 0, mm * sizeof(ST_double));
    memset(counts, 0, ((size_t)1 << Q) * sizeof(ST_int));

    /* the variables by their number of groups (the finest last), so that
     * the combinations that are formed first have the fewest cells */
    int perm[CREG_CLUSTER_MAX];
    const ST_int *ids[CREG_CLUSTER_MAX];
    ST_int G[CREG_CLUSTER_MAX];
    for (int d = 0; d < Q; d++)
    {
        int e = d;
        for (; e > 0 && G_in[perm[e - 1]] > G_in[d]; e--)
            perm[e] = perm[e - 1];
        perm[e] = d;
    }
    double product = 1.0;
    for (int d = 0; d < Q; d++)
    {
        ids[d] = ids_in[perm[d]];
        G[d] = G_in[perm[d]];
        product *= G[d];
        part[1 << d].G = G[d];
        part[1 << d].ids = ids[d];
    }

    if (Q == 1)
    {
        counts[1] = G[0];
        if (G[0] > 1 && !(rc = cl_meat(&q, ids[0], G[0], M)))
        {
            const ST_double f = (ST_double)G[0] / (G[0] - 1.0);
            for (size_t e = 0; e < mm; e++)
                M[e] *= f;
        }
        goto done;
    }

    /* few possible cells: the scores by cell in one pass, the rest from them */
    int cells_route = 0;
    ST_int cells = 0;
    if (product <= CREG_TABLE_SMALL ? cl_fits(&q, product) : product <= cl_most_cells(&q))
    {
        cells_route = 1;
        if ((rc = cl_cells(&q, Q, ids, G, NULL, (ST_int)product, &cells, &U, cid)))
            goto done;
    }
    else
    {
        /* the cells of all variables but the finest, then with it */
        int prefix = 1;
        for (int d = 1; d < Q - 1; d++)
        {
            const int next = prefix | (1 << d);
            if (part[prefix].G == N)
            {
                part[next].G = N;
                part[next].ids = part[prefix].ids;
            }
            else if ((rc = cl_intersect(&part[prefix], &part[1 << d], N, &part[next])))
                goto done;
            prefix = next;
        }
        const cl_part *x = &part[1 << (Q - 1)], *y = &part[prefix];
        cl_part *f = &part[full];
        if (x->G == N || y->G == N)
            f->G = N;
        else
        {
            /* the number of cells; then, when they are few enough to sum the
             * scores by cell, every row's cell, and otherwise the rows that
             * share theirs */
            cl_bits t = cl_bits_plan(x->ids, x->G, y->ids, y->G, N);
            const double few = cl_most_cells(&q);
            if (t.words)
            {
                ST_int again = 0;
                rc = cl_bits_fill(&t, N, &again);
                f->G = N - again;
                if (!rc && f->G <= few)
                    rc = cl_number(&t, N, f);
                else if (!rc)
                    rc = cl_shared_bits(&t, N, &shared);
                cl_bits_free(&t);
            }
            else
            {
                rc = cl_hash(x->ids, x->G, y->ids, N, few, &f->G, &f->own, &shared);
                f->ids = f->own;
            }
            listed = f->ids == NULL;
            if (rc)
                goto done;
        }
        if (f->ids && f->G < N)
        {
            cells_route = 1;
            if ((rc = cl_cells(&q, Q, ids, G, f->ids, f->G, &cells, &U, cid)))
                goto done;
        }
    }
    if (cells_route)
    {
        if ((rc = cl_from_cells(Q, cells, m, U, (const ST_int *const *)cid, G, part, M)))
            goto done;
    }
    else
    {
        if ((rc = cl_parts(Q, N, part)))
            goto done;
        Mp = (ST_double *)malloc(mm * sizeof(ST_double));
        if (!Mp)
        {
            rc = 920;
            goto done;
        }
        for (int mask = 1; mask <= full; mask++)
        {
            const cl_part *p = &part[mask];
            if (p->rep != mask || p->coef == 0.0)
                continue;
            if (p->G == N || (mask == full && listed))
            {
                const cl_shared none = {0, NULL, NULL, 0};
                memset(Mp, 0, mm * sizeof(ST_double));
                rc = cl_by_rows(&q, p->G == N ? &none : &shared, Mp);
            }
            else
                rc = cl_meat(&q, p->ids, p->G, Mp);
            if (rc)
                goto done;
            for (size_t e = 0; e < mm; e++)
                M[e] += p->coef * Mp[e];
        }
    }
    for (int mask = 1; mask <= full; mask++)
    {
        int given = 0;
        for (int d = 0; d < Q; d++)
            if (mask & (1 << d))
                given |= 1 << perm[d];
        counts[given] = part[mask].G;
    }
done:
    if (part)
        cl_parts_free(Q, part);
    free(part);
    for (int d = 0; d < CREG_CLUSTER_MAX; d++)
        free(cid[d]);
    free(Mp);
    free(U);
    cl_shared_free(&shared);
    cl_kept_free(&q);
    return rc;
}

/* Whether every eigenvalue of V is clearly above tol: a Cholesky
 * factorization of V - tol I whose pivots keep a share of the diagonal. L:
 * m x m of scratch. */
static int cl_clearly_positive(const ST_double *V, ST_int m, ST_double tol, ST_double *L)
{
    for (ST_int j = 0; j < m; j++)
    {
        ST_double *lj = L + (size_t)j * m;
        const ST_double d = V[(size_t)j * m + j];
        for (ST_int k = 0; k <= j; k++)
        {
            const ST_double *lk = L + (size_t)k * m;
            ST_double v = V[(size_t)j * m + k] - (k == j ? tol : 0.0);
            for (ST_int i = 0; i < k; i++)
                v -= lj[i] * lk[i];
            if (k < j)
                lj[k] = v / lk[k];
            else if (!(v > 1e-12 * d) || !(d > 0))
                return 0;
            else
                lj[j] = sqrt(v);
        }
    }
    return 1;
}

/* x'y, y = yh + yl, in double-double */
static ST_double cl_dot(const ST_double *x, const ST_double *yh, const ST_double *yl, ST_int n)
{
    dd_real s = {0.0, 0.0};
    for (ST_int i = 0; i < n; i++)
    {
        const dd_real p = two_prod(x[i], yh[i]);
        s = dd_add_d(dd_add_d(s, p.hi), p.lo + x[i] * yl[i]);
    }
    return s.hi + s.lo;
}

/*
 * The eigenvalues come out with errors of the order of the rounding of the
 * largest one, but a covariance's variances differ by many orders (that of
 * the constant is often the largest by far), and the part taken away then
 * lands on the smallest. So those that are negative or small (S) are taken
 * again: T = U_S V U' in double-double corrects their eigenvectors to first
 * order for the large ones', and the eigenproblem of the block T_SS, whose
 * own size is that of the small ones, gives their values.
 */
ST_retcode creg_cluster_psd(ST_double *V, ST_int m, ST_int *rank, ST_int *positive, int *clipped)
{
    const ST_double tol = 1e-12;
    *rank = *positive = m;
    *clipped = 0;
    if (m <= 0)
        return 0;
    const size_t mm = (size_t)m * m;
    ST_double *W = (ST_double *)malloc(mm * sizeof(ST_double));
    ST_double *lambda = (ST_double *)malloc((size_t)m * sizeof(ST_double));
    ST_int *tiny = (ST_int *)malloc((size_t)m * sizeof(ST_int));
    ST_double *T = NULL, *B = NULL, *X = NULL, *Z = NULL, *mu = NULL, *part = NULL;
    ST_retcode rc = (W && lambda && tiny) ? 0 : 920;
    if (rc || cl_clearly_positive(V, m, tol, W) || (rc = ctools_sym_eigen(V, m, lambda, W)))
        goto done;
    ST_double top = 0.0;
    for (ST_int e = 0; e < m; e++)
        if (fabs(lambda[e]) > top)
            top = fabs(lambda[e]);
    /* (the bound on an eigenvalue is regress's own, whatever the units: with
     * an outcome of the order of 1e-6 it can pass over all of them, and
     * regress then reports rank zero and no F) */
    ST_int n = 0;
    *rank = *positive = 0;
    for (ST_int e = 0; e < m; e++)
        if (lambda[e] <= 1e-7 * top)
            tiny[n++] = e;
        else
        {
            *rank += lambda[e] > tol;
            ++*positive;
        }
    if (n == 0)
        goto done;
    T = (ST_double *)malloc((size_t)n * m * sizeof(ST_double));
    X = (ST_double *)malloc((size_t)n * m * sizeof(ST_double));
    B = (ST_double *)malloc((size_t)n * n * sizeof(ST_double));
    Z = (ST_double *)malloc((size_t)n * n * sizeof(ST_double));
    mu = (ST_double *)malloc((size_t)n * sizeof(ST_double));
    part = (ST_double *)malloc(2 * (size_t)n * m * sizeof(ST_double));
    if (!T || !X || !B || !Z || !mu || !part)
    {
        rc = 920;
        goto done;
    }
    const int threaded = (double)n * mm > 1e5;
    (void)threaded;
    ST_int a;
#pragma omp parallel for schedule(static) if (threaded)
    for (a = 0; a < n; a++)
    {
        const ST_double *u = W + (size_t)tiny[a] * m;
        ST_double *hi = part + 2 * (size_t)a * m, *lo = hi + m, *x = X + (size_t)a * m;
        for (ST_int i = 0; i < m; i++)
        {
            dd_real s = {0.0, 0.0};
            const ST_double *v = V + (size_t)i * m;
            for (ST_int j = 0; j < m; j++)
            {
                const dd_real p = two_prod(v[j], u[j]);
                s = dd_add_d(dd_add_d(s, p.hi), p.lo);
            }
            hi[i] = s.hi;
            lo[i] = s.lo;
            x[i] = u[i];
        }
        ST_double *t = T + (size_t)a * m;
        for (ST_int e = 0; e < m; e++)
            t[e] = cl_dot(W + (size_t)e * m, hi, lo, m);
        const ST_double own = t[tiny[a]];
        for (ST_int e = 0; e < m; e++)
        {
            const ST_double gap = lambda[e] - own;
            if (lambda[e] <= 1e-7 * top || !(fabs(t[e]) <= 1e-3 * gap))
                continue;
            const ST_double c = -t[e] / gap, *w = W + (size_t)e * m;
            for (ST_int i = 0; i < m; i++)
                x[i] += c * w[i];
        }
    }
    for (a = 0; a < n; a++)
        for (ST_int b = 0; b < n; b++)
            B[(size_t)a * n + b] =
                0.5 * (T[(size_t)a * m + tiny[b]] + T[(size_t)b * m + tiny[a]]);
    if ((rc = ctools_sym_eigen(B, n, mu, Z)))
        goto done;
#pragma omp parallel for schedule(static) if (threaded)
    for (a = 0; a < n; a++)
    {
        ST_double *v = part + (size_t)a * m;
        for (ST_int i = 0; i < m; i++)
            v[i] = 0.0;
        for (ST_int b = 0; b < n; b++)
        {
            const ST_double c = Z[(size_t)a * n + b], *x = X + (size_t)b * m;
            for (ST_int i = 0; i < m; i++)
                v[i] += c * x[i];
        }
    }
    for (a = 0; a < n; a++)
    {
        /* what the rounding of V's elements can make of a zero */
        const ST_double *v = part + (size_t)a * m;
        ST_double noise = 0.0;
        for (ST_int i = 0; i < m; i++)
        {
            ST_double s = 0.0;
            for (ST_int j = 0; j < m; j++)
                s += fabs(V[(size_t)i * m + j] * v[j]);
            noise += s * fabs(v[i]);
        }
        noise *= 16 * 2.220446049250313e-16;
        *positive += mu[a] > noise;
        if (noise < tol)
            noise = tol;
        *rank += mu[a] > noise;
        *clipped |= mu[a] < -noise;
    }
    /* V less its negative part */
    ST_int j;
#pragma omp parallel for schedule(static) if (threaded)
    for (j = 0; j < m; j++)
    {
        ST_double *v = V + (size_t)j * m;
        for (ST_int b = 0; b < n; b++)
        {
            if (!(mu[b] < 0))
                continue;
            const ST_double *w = part + (size_t)b * m, f = mu[b] * w[j];
            for (ST_int k = j; k < m; k++)
                v[k] -= f * w[k];
        }
    }
    for (j = 0; j < m; j++)
    {
        for (ST_int k = j + 1; k < m; k++)
            V[(size_t)k * m + j] = V[(size_t)j * m + k];
        /* a variance that is zero but for rounding */
        if (V[(size_t)j * m + j] < 0)
            V[(size_t)j * m + j] = 0.0;
    }
done:
    free(W);
    free(lambda);
    free(tiny);
    free(T);
    free(X);
    free(B);
    free(Z);
    free(mu);
    free(part);
    return rc;
}
