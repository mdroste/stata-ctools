/*
 * cregress_factor.c
 *
 * Cross products, residuals and scores of a design with indicator columns
 * that are not formed (cregress_factor.h).
 *
 * Part of the ctools Stata plugin suite.
 */

#include "cregress_factor.h"
#include "cregress_cross.h"
#include "../ctools_config.h"
#include "../ctools_ols.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

/* Rows per block of the factor tables at least, and blocks at most */
#define CREG_FBLOCK 16384
#define CREG_FBLOCKS 64
/* Memory for the blocks' tables of one pass */
#define CREG_TABLE_BYTES ((size_t)256 << 20)
/* Memory for all of the tables a layout needs, or it is not used */
#define CREG_LAYOUT_BYTES ((size_t)512 << 20)
/* Rows per block of the residual pass, and of the compensated sums */
#define CREG_FRBLOCK 8192
#define CREG_FSBLOCK 65536
#define CREG_FPARALLEL 200000.0
/* The factor tables: rows per run (plain sums inside a run, compensated
 * across runs) at least, and columns per pass over a run */
#define CREG_FRUN 2048
#define CREG_FCOLS 8
#define CREG_FTABLE ((size_t)32 << 10)

static inline void fact_add(ST_double *s, ST_double *c, ST_double v)
{
    const ST_double t = *s + v;
    if (fabs(*s) >= fabs(v))
        *c += (*s - t) + v;
    else
        *c += (v - t) + *s;
    *s = t;
}

void creg_layout_free(creg_layout *lay)
{
    free(lay->dpos);
    free(lay->fidx);
    free(lay->lev);
    free((void *)lay->fv);
    free(lay->L);
    memset(lay, 0, sizeof(*lay));
}

int creg_levels_present(const ST_double *const *cols, const ST_double *level, ST_int n, ST_int N)
{
    /* the distinct columns, each with a table level -> 0 not wanted, 1
     * wanted, 2 found */
    const size_t cap = (size_t)(n > 0 ? n : 1);
    const ST_double **x = (const ST_double **)malloc(cap * sizeof(ST_double *));
    ST_int *of = (ST_int *)malloc(cap * sizeof(ST_int)), *size = (ST_int *)calloc(cap, sizeof(ST_int));
    unsigned char **seen = (unsigned char **)calloc(cap, sizeof(unsigned char *));
    ST_int nx = 0, pending = 0;
    int ok = x && of && size && seen ? 1 : -1;
    for (ST_int k = 0; k < n && ok == 1; k++)
    {
        if (level[k] < 0)
            continue;
        if (!(level[k] <= CREG_FACTOR_MAXLEVEL) || level[k] != floor(level[k]))
        {
            ok = -1;
            break;
        }
        /* (a term's neighbours are mostly of the same variable) */
        ST_int j = nx - 1;
        while (j >= 0 && x[j] != cols[k])
            j--;
        if (j < 0)
            x[j = nx++] = cols[k];
        of[k] = j;
        if ((ST_int)level[k] + 1 > size[j])
            size[j] = (ST_int)level[k] + 1;
    }
    for (ST_int j = 0; j < nx && ok == 1; j++)
        if (!(seen[j] = (unsigned char *)calloc((size_t)size[j], 1)))
            ok = -1;
    for (ST_int k = 0; k < n && ok == 1; k++)
        if (level[k] >= 0 && !seen[of[k]][(ST_int)level[k]])
        {
            seen[of[k]][(ST_int)level[k]] = 1;
            pending++;
        }
    for (ST_int i = 0; i < N && pending > 0 && ok == 1; i++)
        for (ST_int j = 0; j < nx; j++)
        {
            const ST_double v = x[j][i];
            if (v >= 0 && v < size[j] && v == floor(v) && seen[j][(ST_int)v] == 1)
            {
                seen[j][(ST_int)v] = 2;
                pending--;
            }
        }
    if (ok == 1 && pending > 0)
        ok = 0;
    for (ST_int j = 0; j < nx && seen; j++)
        free(seen[j]);
    free(seen);
    free(size);
    free(of);
    free(x);
    return ok;
}

int creg_layout_dense(creg_layout *lay, ST_int K)
{
    memset(lay, 0, sizeof(*lay));
    lay->K = K;
    lay->nd = K;
    lay->dpos = (ST_int *)malloc((size_t)(K > 0 ? K : 1) * sizeof(ST_int));
    lay->fidx = (ST_int *)malloc((size_t)(K > 0 ? K : 1) * sizeof(ST_int));
    lay->lev = (ST_int *)malloc((size_t)(K > 0 ? K : 1) * sizeof(ST_int));
    if (!lay->dpos || !lay->fidx || !lay->lev)
    {
        creg_layout_free(lay);
        return -1;
    }
    for (ST_int k = 0; k < K; k++)
    {
        lay->dpos[k] = k;
        lay->fidx[k] = -1;
        lay->lev[k] = -1;
    }
    return 0;
}

int creg_layout_init(creg_layout *lay, const ST_double *const *cols, const ST_double *level,
                     ST_int K, ST_int N, ST_int min_ind)
{
    memset(lay, 0, sizeof(*lay));
    ST_int nind = 0;
    for (ST_int k = 0; k < K; k++)
        nind += level[k] >= 0;
    if (nind < min_ind || nind == 0)
        return 0;
    lay->K = K;
    lay->dpos = (ST_int *)malloc((size_t)K * sizeof(ST_int));
    lay->fidx = (ST_int *)malloc((size_t)K * sizeof(ST_int));
    lay->lev = (ST_int *)malloc((size_t)K * sizeof(ST_int));
    lay->fv = (const ST_double **)calloc((size_t)K, sizeof(ST_double *));
    lay->L = (ST_int *)calloc((size_t)K, sizeof(ST_int));
    if (!lay->dpos || !lay->fidx || !lay->lev || !lay->fv || !lay->L)
    {
        creg_layout_free(lay);
        return -1;
    }
    for (ST_int k = 0; k < K; k++)
    {
        lay->dpos[k] = -1;
        lay->fidx[k] = -1;
        lay->lev[k] = -1;
        if (level[k] < 0)
        {
            lay->dpos[k] = lay->nd++;
            continue;
        }
        if (level[k] > CREG_FACTOR_MAXLEVEL)
        {
            creg_layout_free(lay);
            return 0;
        }
        ST_int f = 0;
        while (f < lay->nf && lay->fv[f] != cols[k])
            f++;
        if (f == lay->nf)
            lay->fv[lay->nf++] = cols[k];
        lay->fidx[k] = f;
        lay->lev[k] = (ST_int)level[k];
    }
    /* Each factor's values: integers in 0..CREG_FACTOR_MAXLEVEL (the
     * table index), the table as large as the largest */
    for (ST_int f = 0; f < lay->nf; f++)
    {
        const ST_double *x = lay->fv[f];
        ST_int bad = 0;
        ST_double mx = 0.0;
        ST_int i;
#pragma omp parallel for schedule(static) reduction(| : bad) reduction(max : mx) if (N > 200000)
        for (i = 0; i < N; i++)
        {
            const ST_double v = x[i];
            bad |= !(v >= 0 && v <= CREG_FACTOR_MAXLEVEL && v == floor(v));
            if (v > mx)
                mx = v;
        }
        if (bad)
        {
            creg_layout_free(lay);
            return 0;
        }
        lay->L[f] = (ST_int)mx + 1;
        for (ST_int k = 0; k < K; k++)
            if (lay->fidx[k] == f && lay->lev[k] + 1 > lay->L[f])
                lay->L[f] = lay->lev[k] + 1;
    }
    /* the tables: G for every factor, and one per pair of factors */
    size_t bytes = 0;
    for (ST_int f = 0; f < lay->nf; f++)
    {
        bytes += (size_t)lay->L[f] * ((size_t)lay->nd + 1) * sizeof(ST_double);
        for (ST_int h = f + 1; h < lay->nf; h++)
            bytes += (size_t)lay->L[f] * (size_t)lay->L[h] * sizeof(ST_double);
    }
    if (bytes > CREG_LAYOUT_BYTES)
    {
        creg_layout_free(lay);
        return 0;
    }
    return 1;
}

/* The blocks of a table pass: rows per block and their number, fixed by N
 * and the table width alone */
static void fact_blocks(ST_int N, size_t width, ST_int *nb, ST_int *rows)
{
    ST_int b = N / CREG_FBLOCK + (N % CREG_FBLOCK != 0);
    if (b > CREG_FBLOCKS)
        b = CREG_FBLOCKS;
    if (b < 1)
        b = 1;
    while (b > 1 && (size_t)b * width * sizeof(ST_double) > CREG_TABLE_BYTES)
        b--;
    *nb = b;
    *rows = N / b + (N % b != 0);
}

/* out[j] = the blocks' part[b * width + j] added in block order */
static void fact_combine(const ST_double *part, ST_int nb, size_t width, ST_double *out)
{
    size_t j;
#pragma omp parallel for schedule(static) if (width > 4096)
    for (j = 0; j < width; j++)
    {
        dd_real s = {0.0, 0.0};
        for (ST_int b = 0; b < nb; b++)
            s = dd_add_d(s, part[(size_t)b * width + j]);
        out[j] = s.hi + s.lo;
    }
}

/* creg_factor_sums() for many levels (fewer than 32 rows per level in a
 * block): each block's rows add in plain double into its own tables, one
 * column at a time; the blocks are added in order in double-double */
static ST_retcode fact_sums_plain(const ST_double *fv, ST_int L, const ST_double *const *D, ST_int nd,
                            const ST_double *a, ST_int N, ST_double *T, ST_double *G)
{
    const size_t width = (size_t)L * ((size_t)nd + 1);
    ST_int nb, rows;
    fact_blocks(N, width, &nb, &rows);
    ST_double *part = (ST_double *)calloc((size_t)nb * width, sizeof(ST_double));
    if (!part)
        return 920;
    ST_int b;
#pragma omp parallel for schedule(dynamic, 1) if (nb > 1 && (double)N * (nd + 1) > CREG_FPARALLEL)
    for (b = 0; b < nb; b++)
    {
        ST_double *Tb = part + (size_t)b * width;
        ST_double *Gb = Tb + L;
        const ST_int lo = b * rows;
        const ST_int hi = (N - lo < rows) ? N : lo + rows;
        if (lo >= hi)
            continue;
        for (ST_int i = lo; i < hi; i++)
        {
            const ST_int v = (ST_int)fv[i];
            Tb[v] += a ? a[i] : 1.0;
        }
        /* the columns one at a time: each table row stays in the cache */
        for (ST_int k = 0; k < nd; k++)
        {
            const ST_double *x = D[k];
            ST_double *g = Gb + (size_t)k * L;
            if (a)
            {
                for (ST_int i = lo; i < hi; i++)
                    g[(ST_int)fv[i]] += a[i] * x[i];
            }
            else
            {
                for (ST_int i = lo; i < hi; i++)
                    g[(ST_int)fv[i]] += x[i];
            }
        }
    }
    ST_double *out = (ST_double *)malloc(width * sizeof(ST_double));
    if (!out)
    {
        free(part);
        return 920;
    }
    fact_combine(part, nb, width, out);
    memcpy(T, out, (size_t)L * sizeof(ST_double));
    if (nd > 0)
        memcpy(G, out + L, (size_t)L * nd * sizeof(ST_double));
    free(out);
    free(part);
    return 0;
}

ST_retcode creg_factor_sums(const ST_double *fv, ST_int L, const ST_double *const *D, ST_int nd,
                            const ST_double *a, ST_int N, ST_double *T, ST_double *G)
{
    /* one table per block of rows, (s, c) per entry: G's entries k * L + v,
     * then the counts nd * L + v */
    const size_t width = (size_t)L * ((size_t)nd + 1);
    ST_int nb, rows;
    fact_blocks(N, 2 * width, &nb, &rows);
    if ((size_t)rows < 32 * (size_t)L)
        return fact_sums_plain(fv, L, D, nd, a, N, T, G);
    /* rows per run: within a run every entry adds in plain double, then
     * enters its compensated total (two-sum); CREG_FRUN rows, or 32 per
     * level, so that the folds cost little next to the run. Columns per
     * pass over a run: as many as keep the pass's table (levels by those
     * columns, adjacent per level) within CREG_FTABLE bytes, at most
     * CREG_FCOLS. */
    const ST_int run = (32 * (size_t)L > CREG_FRUN) ? 32 * L : CREG_FRUN;
    ST_int kn_max = (ST_int)(CREG_FTABLE / (sizeof(ST_double) * (size_t)L));
    if (kn_max > CREG_FCOLS)
        kn_max = CREG_FCOLS;
    if (kn_max < 1)
        kn_max = 1;
    ST_double *part = (ST_double *)calloc((size_t)nb * 2 * width, sizeof(ST_double));
    if (!part)
        return 920;
    int fail = 0;
    ST_int b;
#pragma omp parallel for schedule(dynamic, 1) if (nb > 1 && (double)N * (nd + 1) > CREG_FPARALLEL) reduction(| : fail)
    for (b = 0; b < nb; b++)
    {
        ST_double *sc = part + (size_t)b * 2 * width;
        const ST_int lo = b * rows;
        const ST_int hi = (N - lo < rows) ? N : lo + rows;
        if (lo >= hi)
            continue;
        ST_double *acc = (ST_double *)malloc((size_t)L * kn_max * sizeof(ST_double));
        if (!acc)
        {
            fail = 1;
            continue;
        }
        for (ST_int r0 = lo; r0 < hi; r0 += run)
        {
            const ST_int r1 = (hi - r0 < run) ? hi : r0 + run;
            /* the columns kn_max at a time, then the counts (as column nd) */
            for (ST_int k0 = 0; k0 <= nd; k0 = (k0 < nd && k0 + kn_max > nd) ? nd : k0 + kn_max)
            {
                const int counts = k0 == nd;
                const ST_int kn = counts ? 1 : ((nd - k0 < kn_max) ? nd - k0 : kn_max);
                memset(acc, 0, (size_t)L * kn * sizeof(ST_double));
                if (counts)
                {
                    for (ST_int i = r0; i < r1; i++)
                        acc[(ST_int)fv[i]] += a ? a[i] : 1.0;
                }
                else
                {
                    const ST_double *x[CREG_FCOLS];
                    for (ST_int c = 0; c < kn; c++)
                        x[c] = D[k0 + c];
                    for (ST_int i = r0; i < r1; i++)
                    {
                        ST_double *t = acc + (size_t)(ST_int)fv[i] * kn;
                        if (a)
                        {
                            const ST_double ai = a[i];
                            for (ST_int c = 0; c < kn; c++)
                                t[c] += ai * x[c][i];
                        }
                        else
                        {
                            for (ST_int c = 0; c < kn; c++)
                                t[c] += x[c][i];
                        }
                    }
                }
                for (ST_int v = 0; v < L; v++)
                    for (ST_int c = 0; c < kn; c++)
                    {
                        const ST_double val = acc[(size_t)v * kn + c];
                        ST_double *p = sc + 2 * ((size_t)(k0 + c) * L + v);
                        const ST_double t = p[0] + val;
                        const ST_double z = t - p[0];
                        p[1] += (p[0] - (t - z)) + (val - z);
                        p[0] = t;
                    }
                if (counts)
                    break;
            }
        }
        free(acc);
    }
    if (fail)
    {
        free(part);
        return 920;
    }
    /* the blocks' (s, c) added in block order */
    size_t e;
#pragma omp parallel for schedule(static) if (width > 4096)
    for (e = 0; e < width; e++)
    {
        dd_real t = {0.0, 0.0};
        for (ST_int bb = 0; bb < nb; bb++)
        {
            const ST_double *p = part + (size_t)bb * 2 * width + 2 * e;
            t = dd_add_d(dd_add_d(t, p[0]), p[1]);
        }
        if (e >= (size_t)nd * L)
            T[e - (size_t)nd * L] = t.hi + t.lo;
        else
            G[e] = t.hi + t.lo;
    }
    free(part);
    return 0;
}

/* C[v * L2 + u] = sum of a_i over the rows with fv1 == v and fv2 == u */
static ST_retcode fact_pair(const ST_double *fv1, ST_int L1, const ST_double *fv2, ST_int L2,
                            const ST_double *a, ST_int N, ST_double *C)
{
    const size_t width = (size_t)L1 * L2;
    ST_int nb, rows;
    fact_blocks(N, width, &nb, &rows);
    ST_double *part = (ST_double *)calloc((size_t)nb * width, sizeof(ST_double));
    if (!part)
        return 920;
    ST_int b;
#pragma omp parallel for schedule(dynamic, 1) if (nb > 1 && N > 200000)
    for (b = 0; b < nb; b++)
    {
        ST_double *Cb = part + (size_t)b * width;
        const ST_int lo = b * rows;
        const ST_int hi = (N - lo < rows) ? N : lo + rows;
        for (ST_int i = lo; i < hi; i++)
            Cb[(size_t)(ST_int)fv1[i] * L2 + (ST_int)fv2[i]] += a ? a[i] : 1.0;
    }
    fact_combine(part, nb, width, C);
    free(part);
    return 0;
}

ST_retcode creg_struct_cross(const creg_layout *lay, const ST_double *const *D, ST_int N,
                             const ST_double *a, const ST_double *mean, int with_const,
                             int precise, ST_double *S)
{
    const ST_int K = lay->K, nd = lay->nd, nf = lay->nf;
    const ST_int KS = K + (with_const ? 1 : 0);
    ST_retcode rc = 0;
    ST_double *Sdd = (ST_double *)malloc((size_t)nd * nd * sizeof(ST_double));
    ST_double **T = (ST_double **)calloc((size_t)nf, sizeof(ST_double *));
    ST_double **G = (ST_double **)calloc((size_t)nf, sizeof(ST_double *));
    ST_double **C = (ST_double **)calloc((size_t)nf * nf, sizeof(ST_double *));
    ST_double *Ak = (ST_double *)calloc((size_t)nd + 1, sizeof(ST_double));
    if (!Sdd || !T || !G || !C || !Ak)
    {
        rc = 920;
        goto done;
    }

    /* the dense columns' own cross products */
    if ((rc = creg_cross_cols(D, a, N, nd, precise, Sdd)))
        goto done;
    /* each factor's counts and sums of the dense columns by level */
    for (ST_int f = 0; f < nf; f++)
    {
        T[f] = (ST_double *)malloc((size_t)lay->L[f] * sizeof(ST_double));
        G[f] = (ST_double *)malloc((size_t)lay->L[f] * nd * sizeof(ST_double));
        if (!T[f] || !G[f])
        {
            rc = 920;
            goto done;
        }
        if ((rc = creg_factor_sums(lay->fv[f], lay->L[f], D, nd, a, N, T[f], G[f])))
            goto done;
    }
    /* each pair of factors' counts */
    for (ST_int f = 0; f < nf; f++)
        for (ST_int h = f + 1; h < nf; h++)
        {
            C[f * nf + h] = (ST_double *)malloc((size_t)lay->L[f] * lay->L[h] * sizeof(ST_double));
            if (!C[f * nf + h])
            {
                rc = 920;
                goto done;
            }
            if ((rc = fact_pair(lay->fv[f], lay->L[f], lay->fv[h], lay->L[h], a, N,
                                C[f * nf + h])))
                goto done;
        }
    /* the totals: sum of a (A0, last) and of a times each dense column (from
     * the first factor's sums, or without factors by column) */
    if (nf == 0)
    {
        const ST_double **dc = (const ST_double **)malloc((size_t)(nd > 0 ? nd : 1) * sizeof(*dc));
        if (!dc)
        {
            rc = 920;
            goto done;
        }
        for (ST_int k = 0; k < nd; k++)
            dc[k] = D[k];
        rc = creg_column_sums(dc, NULL, nd, a, N, NULL, 1, Ak);
        free(dc);
        if (!rc && a)
        {
            const ST_double *ac[1] = {a};
            rc = creg_column_sums(ac, NULL, 1, NULL, N, NULL, 1, Ak + nd);
        }
        else
            Ak[nd] = (ST_double)N;
        if (rc)
            goto done;
    }
    else
    {
        const ST_int L0 = lay->L[0];
        for (ST_int v = 0; v < L0; v++)
            Ak[nd] += T[0][v];
        for (ST_int k = 0; k < nd; k++)
        {
            dd_real s = {0.0, 0.0};
            for (ST_int v = 0; v < L0; v++)
                s = dd_add_d(s, G[0][(size_t)k * L0 + v]);
            Ak[k] = s.hi + s.lo;
        }
    }
    const ST_double A0 = Ak[nd];

    for (ST_int c1 = 0; c1 < K; c1++)
    {
        const ST_int d1 = lay->dpos[c1], f1 = lay->fidx[c1], v1 = lay->lev[c1];
        const ST_double m1 = (d1 < 0 && mean) ? mean[c1] : 0.0;
        for (ST_int c2 = c1; c2 < K; c2++)
        {
            const ST_int d2 = lay->dpos[c2], f2 = lay->fidx[c2], v2 = lay->lev[c2];
            const ST_double m2 = (d2 < 0 && mean) ? mean[c2] : 0.0;
            ST_double s;
            if (d1 >= 0 && d2 >= 0)
                s = Sdd[(size_t)d1 * nd + d2];
            else if (d1 >= 0 || d2 >= 0)
            {
                /* an indicator and a dense column */
                const ST_int f = d1 >= 0 ? f2 : f1, v = d1 >= 0 ? v2 : v1;
                const ST_int d = d1 >= 0 ? d1 : d2;
                const ST_double m = d1 >= 0 ? m2 : m1;
                s = G[f][(size_t)d * lay->L[f] + v] - m * Ak[d];
            }
            else if (f1 == f2)
            {
                s = (v1 == v2 ? T[f1][v1] : 0.0) - m1 * T[f1][v2] - m2 * T[f1][v1] + m1 * m2 * A0;
            }
            else
            {
                const ST_int fa = f1 < f2 ? f1 : f2, fb = f1 < f2 ? f2 : f1;
                const ST_int va = f1 < f2 ? v1 : v2, vb = f1 < f2 ? v2 : v1;
                s = C[fa * nf + fb][(size_t)va * lay->L[fb] + vb] - m1 * T[f2][v2] -
                    m2 * T[f1][v1] + m1 * m2 * A0;
            }
            S[(size_t)c1 * KS + c2] = s;
            S[(size_t)c2 * KS + c1] = s;
        }
        if (with_const)
        {
            const ST_double s = d1 >= 0 ? Ak[d1] : T[f1][v1] - m1 * A0;
            S[(size_t)c1 * KS + K] = s;
            S[(size_t)K * KS + c1] = s;
        }
    }
    if (with_const)
        S[(size_t)K * KS + K] = A0;

done:
    free(Sdd);
    for (ST_int f = 0; f < nf; f++)
    {
        if (T)
            free(T[f]);
        if (G)
            free(G[f]);
    }
    if (C)
        for (ST_int j = 0; j < nf * nf; j++)
            free(C[j]);
    free(T);
    free(G);
    free(C);
    free(Ak);
    return rc;
}

/* The coefficient of each value of every factor (zero for a value without
 * a kept column) and the dense kept columns: positions and coefficients */
typedef struct
{
    ST_double **coef; /* nf tables */
    ST_int *dpos;     /* nd_keep */
    ST_double *db;
    ST_int nd_keep;
    ST_double offset; /* sum of mean * coefficient over the kept indicators */
} fact_terms;

static void fact_terms_free(fact_terms *t, ST_int nf)
{
    if (t->coef)
        for (ST_int f = 0; f < nf; f++)
            free(t->coef[f]);
    free(t->coef);
    free(t->dpos);
    free(t->db);
    memset(t, 0, sizeof(*t));
}

static ST_retcode fact_terms_init(fact_terms *t, const creg_layout *lay, const ST_int *keep,
                                  ST_int Kk, const ST_double *b, const ST_double *mean)
{
    memset(t, 0, sizeof(*t));
    t->coef = (ST_double **)calloc((size_t)lay->nf, sizeof(ST_double *));
    t->dpos = (ST_int *)malloc(((size_t)Kk + 1) * sizeof(ST_int));
    t->db = (ST_double *)malloc(((size_t)Kk + 1) * sizeof(ST_double));
    if (!t->coef || !t->dpos || !t->db)
        return 920;
    for (ST_int f = 0; f < lay->nf; f++)
    {
        t->coef[f] = (ST_double *)calloc((size_t)lay->L[f], sizeof(ST_double));
        if (!t->coef[f])
            return 920;
    }
    long double off = 0.0L;
    for (ST_int j = 0; j < Kk; j++)
    {
        const ST_int c = keep[j];
        if (lay->dpos[c] >= 0)
        {
            t->dpos[t->nd_keep] = lay->dpos[c];
            t->db[t->nd_keep++] = b[j];
        }
        else
        {
            t->coef[lay->fidx[c]][lay->lev[c]] += b[j];
            if (mean)
                off += (long double)mean[c] * b[j];
        }
    }
    t->offset = (ST_double)off;
    return 0;
}

ST_retcode creg_struct_residuals(const creg_layout *lay, const ST_double *const *D, ST_int N,
                                 const ST_int *keep, ST_int Kk, const ST_double *b,
                                 const ST_double *mean, const ST_double *w, ST_double *e,
                                 ST_double *rss)
{
    fact_terms t;
    ST_retcode rc = fact_terms_init(&t, lay, keep, Kk, b, mean);
    if (rc)
    {
        fact_terms_free(&t, lay->nf);
        return rc;
    }
    const ST_int nb = N > 0 ? N / CREG_FRBLOCK + (N % CREG_FRBLOCK != 0) : 1;
    ST_double *part = (ST_double *)calloc((size_t)nb * 2, sizeof(ST_double));
    if (!part)
    {
        fact_terms_free(&t, lay->nf);
        return 920;
    }
    const ST_int ypos = lay->dpos[0];
    ST_int b0;
#pragma omp parallel for schedule(static) if ((double)N * (t.nd_keep + lay->nf + 1) > CREG_FPARALLEL)
    for (b0 = 0; b0 < nb; b0++)
    {
        ST_double buf[CREG_FRBLOCK];
        const ST_int lo = b0 * CREG_FRBLOCK;
        const ST_int n = (N - lo < CREG_FRBLOCK) ? N - lo : CREG_FRBLOCK;
        ST_double *r = e ? e + lo : buf;
        const ST_double *y = D[ypos] + lo;
        for (ST_int i = 0; i < n; i++)
            r[i] = y[i] + t.offset;
        for (ST_int j = 0; j < t.nd_keep; j++)
        {
            const ST_double *x = D[t.dpos[j]] + lo;
            const ST_double bj = t.db[j];
            for (ST_int i = 0; i < n; i++)
                r[i] -= x[i] * bj;
        }
        for (ST_int f = 0; f < lay->nf; f++)
        {
            const ST_double *fv = lay->fv[f] + lo;
            const ST_double *cf = t.coef[f];
            for (ST_int i = 0; i < n; i++)
                r[i] -= cf[(ST_int)fv[i]];
        }
        ST_double s = 0.0, c = 0.0;
        for (ST_int i = 0; i < n; i++)
        {
            ST_double v = r[i] * r[i];
            if (w)
                v *= w[lo + i];
            fact_add(&s, &c, v);
        }
        part[2 * b0] = s;
        part[2 * b0 + 1] = c;
    }
    dd_real tot = {0.0, 0.0};
    for (ST_int b1 = 0; b1 < nb; b1++)
        tot = dd_add_d(dd_add_d(tot, part[2 * b1]), part[2 * b1 + 1]);
    *rss = tot.hi + tot.lo;
    free(part);
    fact_terms_free(&t, lay->nf);
    return 0;
}

ST_retcode creg_struct_xte(const creg_layout *lay, const ST_double *const *D, ST_int N,
                           const ST_int *keep, ST_int Kk, const ST_double *mean,
                           const ST_double *e, const ST_double *w, ST_double *g)
{
    ST_double *we = (ST_double *)malloc((size_t)N * sizeof(ST_double));
    ST_double **T = (ST_double **)calloc((size_t)lay->nf, sizeof(ST_double *));
    if (!we || !T)
    {
        free(we);
        free(T);
        return 920;
    }
    ST_retcode rc = 0;
    ST_int i;
#pragma omp parallel for schedule(static) if (N > 200000)
    for (i = 0; i < N; i++)
        we[i] = w ? w[i] * e[i] : e[i];
    for (ST_int f = 0; f < lay->nf && !rc; f++)
    {
        T[f] = (ST_double *)malloc((size_t)lay->L[f] * sizeof(ST_double));
        if (!T[f])
            rc = 920;
        else
            rc = creg_factor_sums(lay->fv[f], lay->L[f], NULL, 0, we, N, T[f], NULL);
    }
    /* sum of w e (the indicators' centering), and the dense columns */
    ST_double swe = 0.0;
    if (!rc)
    {
        dd_real s = {0.0, 0.0};
        for (ST_int v = 0; v < lay->L[0]; v++)
            s = dd_add_d(s, T[0][v]);
        swe = s.hi + s.lo;
    }
    const ST_int nbs = N > 0 ? N / CREG_FSBLOCK + (N % CREG_FSBLOCK != 0) : 1;
    for (ST_int j = 0; j < Kk && !rc; j++)
    {
        const ST_int c = keep[j];
        if (lay->dpos[c] < 0)
        {
            const ST_int f = lay->fidx[c];
            g[j] = T[f][lay->lev[c]] - (mean ? mean[c] * swe : 0.0);
            continue;
        }
        const ST_double *x = D[lay->dpos[c]];
        ST_double *part = (ST_double *)calloc((size_t)nbs * 2, sizeof(ST_double));
        if (!part)
        {
            rc = 920;
            break;
        }
        ST_int bb;
#pragma omp parallel for schedule(static) if (N > 200000)
        for (bb = 0; bb < nbs; bb++)
        {
            const ST_int lo = bb * CREG_FSBLOCK;
            const ST_int hi = (N - lo < CREG_FSBLOCK) ? N : lo + CREG_FSBLOCK;
            ST_double s = 0.0, cc = 0.0;
            for (ST_int r = lo; r < hi; r++)
            {
                const dd_real p = two_prod(we[r], x[r]);
                fact_add(&s, &cc, p.hi);
                cc += p.lo;
            }
            part[2 * bb] = s;
            part[2 * bb + 1] = cc;
        }
        dd_real tot = {0.0, 0.0};
        for (ST_int b1 = 0; b1 < nbs; b1++)
            tot = dd_add_d(dd_add_d(tot, part[2 * b1]), part[2 * b1 + 1]);
        g[j] = tot.hi + tot.lo;
        free(part);
    }
    for (ST_int f = 0; f < lay->nf; f++)
        free(T[f]);
    free(T);
    free(we);
    return rc;
}
