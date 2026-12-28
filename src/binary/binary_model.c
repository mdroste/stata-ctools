/*
 * binary_model.c
 *
 * Logit and probit likelihoods, ml's Newton-Raphson iteration, the
 * perfect-prediction screen and the collinearity rule of _rmcoll's logit
 * option (binary_model.h).
 *
 * Sums run over fixed chunks of rows, taken in fixed parts (their number
 * depends on N and the number of parameters alone) that are added in order
 * in double-double: a result is the same at every thread count. A pass
 * takes a chunk's linear predictor, likelihood, gradient and Hessian while
 * it is in the cache (bin_pass()), in the vector loops of
 * binary_kernels.h; with indicators taken by level their cross products
 * come from cregress's structured code (creg_struct_cross(), by level of
 * each factor).
 *
 * Part of the ctools Stata plugin suite.
 */

#include "binary_model.h"
#include "binary_kernels.h"
#include "../cregress/cregress_cross.h"
#include "../ctools_config.h"
#include "../ctools_ols.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

/* Rows per chunk of a pass (10 columns of a chunk are 40 KB; 128 to 1024
 * rows time alike on an M4 Pro), the parts the chunks go in, and the
 * partial sums' memory at most */
#define BIN_ROWS 512
#define BIN_PARTS 96
#define BIN_PART_BYTES ((size_t)64 << 20)
/* Rows per block of the screen's scans */
#define BIN_SCREEN_ROWS 16384
/* Below this many row-parameters a pass stays on the calling thread */
#define BIN_PARALLEL 100000.0

/* ------------------------------------------------------------------------
 * The terms of an observation
 * ------------------------------------------------------------------------ */

ST_double bin_lnnormal(ST_double z)
{
    ST_double l, m;
    bin_k_probit(z, &l, &m);
    return l;
}

ST_double bin_mills(ST_double z)
{
    ST_double l, m;
    bin_k_probit(z, &l, &m);
    return m;
}

/* The bound of the "completely determined" rows: one predicted beyond it on
 * its own side (logit: xb > 18 for a success, xb < -18 for a failure;
 * probit: 6) enters as predicted exactly, as in ml's evaluators for these
 * models: its log likelihood, score and Hessian weight are zero (logit's
 * e(ll), e(gradient) and e(V) agree with these to their last digits, and
 * with the exact terms only to some six) */
static inline ST_double bin_bound(int link)
{
    return link == BIN_PROBIT ? BIN_DETERMINED_PROBIT : BIN_DETERMINED_LOGIT;
}

void bin_row(int link, ST_double xb, ST_double y, ST_double *l, ST_double *u, ST_double *h)
{
    ST_double ll[2] = {0.0, 0.0};
    bin_zrange z = {DBL_MAX, -DBL_MAX};
    bin_k_rows(link, 1, &xb, &y, NULL, u, h, ll, &z);
    *l = ll[0] + ll[1];
}

/* ------------------------------------------------------------------------
 * Blocked sums
 * ------------------------------------------------------------------------ */

/* The parts of a pass over the rows: consecutive chunks of BIN_ROWS rows,
 * in BIN_PARTS parts or as many as there are chunks, fewer when their
 * partial sums (stride doubles each) would pass BIN_PART_BYTES. Fixed by N
 * and stride alone. */
static ST_int bin_nparts(ST_int N, size_t stride, ST_int *nchunks)
{
    const ST_int nc = N > 0 ? N / BIN_ROWS + (N % BIN_ROWS != 0) : 1;
    ST_int np = nc < BIN_PARTS ? nc : BIN_PARTS;
    while (np > 1 && (size_t)np * stride * sizeof(ST_double) > BIN_PART_BYTES)
        np = (np + 1) / 2;
    *nchunks = nc;
    return np;
}

/* First chunk of part k of np */
static inline ST_int bin_part_start(ST_int k, ST_int np, ST_int nchunks)
{
    return (ST_int)(((long long)k * nchunks) / np);
}

/* out[e] = the parts' part[k * stride + e] added in part order, in
 * double-double */
static void bin_combine(const ST_double *part, ST_int np, size_t stride, ST_double *out)
{
    for (size_t e = 0; e < stride; e++)
    {
        dd_real s = {0.0, 0.0};
        for (ST_int k = 0; k < np; k++)
            s = dd_add_d(s, part[(size_t)k * stride + e]);
        out[e] = s.hi + s.lo;
    }
}

/* ------------------------------------------------------------------------
 * The likelihood and its derivatives
 * ------------------------------------------------------------------------ */

/* What the evaluations of one model share: the term of each dense column,
 * each factor's coefficient by level, and for designs with indicators by
 * level the rows' scores and Hessian weights (N each) */
typedef struct
{
    ST_int nd;
    ST_int *term;     /* nd: the parameter of dense column d */
    ST_double **coef; /* nf tables, filled by bin_work_beta() */
    ST_int nf;
    ST_double *s, *h;
} bin_work;

static void bin_work_free(bin_work *k)
{
    if (k->coef)
        for (ST_int f = 0; f < k->nf; f++)
            free(k->coef[f]);
    free(k->coef);
    free(k->term);
    free(k->s);
    free(k->h);
    memset(k, 0, sizeof(*k));
}

/* derivatives: the rows' terms are wanted for a design with indicators */
static ST_retcode bin_work_init(bin_work *k, const bin_model *m, int derivatives)
{
    memset(k, 0, sizeof(*k));
    const creg_layout *lay = m->lay;
    k->nf = lay ? lay->nf : 0;
    k->term = (ST_int *)malloc(((size_t)m->K + 1) * sizeof(ST_int));
    k->coef = (ST_double **)calloc((size_t)k->nf + 1, sizeof(ST_double *));
    int ok = k->term && k->coef;
    for (ST_int f = 0; f < k->nf && ok; f++)
        ok = (k->coef[f] = (ST_double *)malloc((size_t)lay->L[f] * sizeof(ST_double))) != NULL;
    if (ok && k->nf > 0 && derivatives)
    {
        const size_t n = m->N > 0 ? (size_t)m->N : 1;
        k->s = (ST_double *)malloc(n * sizeof(ST_double));
        k->h = (ST_double *)malloc(n * sizeof(ST_double));
        ok = k->s && k->h;
    }
    if (!ok)
    {
        bin_work_free(k);
        return 920;
    }
    for (ST_int c = 0; c < m->K; c++)
    {
        const ST_int d = k->nf > 0 ? lay->dpos[c] : c;
        if (d >= 0)
        {
            k->term[d] = c;
            k->nd++;
        }
    }
    return 0;
}

/* The factors' coefficients by level (zero for a level without a term) */
static void bin_work_beta(bin_work *k, const bin_model *m, const ST_double *beta)
{
    for (ST_int f = 0; f < k->nf; f++)
        memset(k->coef[f], 0, (size_t)m->lay->L[f] * sizeof(ST_double));
    for (ST_int c = 0; c < m->K && k->nf > 0; c++)
        if (m->lay->dpos[c] < 0)
            k->coef[m->lay->fidx[c]][m->lay->lev[c]] += beta[c];
}

/* The linear predictor of rows lo..lo+n-1 into xb */
static void bin_xb_rows(const bin_model *m, const bin_work *k, const ST_double *beta, ST_int lo,
                        ST_int n, ST_double *xb)
{
    const ST_double b0 = m->cons ? beta[m->K] : 0.0;
    const ST_double *const *D = m->D;
    for (ST_int i = 0; i < n; i++)
        xb[i] = (m->off ? m->off[lo + i] : 0.0) + b0;
    ST_int d = 0;
    for (; d + 4 <= k->nd; d += 4)
    {
        const ST_double *x0 = D[d] + lo, *x1 = D[d + 1] + lo, *x2 = D[d + 2] + lo,
                        *x3 = D[d + 3] + lo;
        const ST_double b1 = beta[k->term[d]], b2 = beta[k->term[d + 1]];
        const ST_double b3 = beta[k->term[d + 2]], b4 = beta[k->term[d + 3]];
        for (ST_int i = 0; i < n; i++)
            xb[i] = (((xb[i] + b1 * x0[i]) + b2 * x1[i]) + b3 * x2[i]) + b4 * x3[i];
    }
    for (; d < k->nd; d++)
    {
        const ST_double *x = D[d] + lo;
        const ST_double b = beta[k->term[d]];
        for (ST_int i = 0; i < n; i++)
            xb[i] += b * x[i];
    }
    for (ST_int f = 0; f < k->nf; f++)
    {
        const ST_double *v = m->lay->fv[f] + lo, *b = k->coef[f];
        for (ST_int i = 0; i < n; i++)
            xb[i] += b[(ST_int)v[i]];
    }
}

/* One pass over the rows at beta: the log likelihood, the range *zr of the
 * own-side predictors, and with g the gradient and with A the negative
 * Hessian. A chunk's predictors, terms and products are taken while it is
 * in the cache; the indicators' part of g and A comes after the pass from
 * the rows' scores and weights, by level (work's s and h). */
static ST_retcode bin_pass(const bin_model *m, bin_work *k, const ST_double *beta, ST_double *ll,
                           ST_double *g, ST_double *A, bin_zrange *zr)
{
    const creg_layout *lay = m->lay;
    const ST_int N = m->N, nd = k->nd;
    const ST_int q = nd + (m->cons ? 1 : 0); /* the dense columns and the constant */
    const int by_level = k->nf > 0, dense_a = A && !by_level;
    /* a part's sums: the likelihood's two words, the range of z, then g, A */
    const size_t at_g = 4, at_a = at_g + (g ? (size_t)q : 0);
    const size_t stride = at_a + (dense_a ? (size_t)q * (q + 1) / 2 : 0);
    ST_int nchunks;
    const ST_int np = bin_nparts(N, stride, &nchunks);
    ST_double *part = (ST_double *)calloc(((size_t)np + 1) * stride, sizeof(ST_double));
    if (!part)
        return 920;
    ST_double *tot = part + (size_t)np * stride;
    bin_work_beta(k, m, beta);
    int fail = 0;
#pragma omp parallel if (np > 1 && (double)N * (nd + k->nf + 1) > BIN_PARALLEL) reduction(| : fail)
    {
        /* xb, s, h, two scratch columns and one of ones */
        ST_double *buf = (ST_double *)malloc((size_t)6 * BIN_ROWS * sizeof(ST_double));
        const ST_double **c = (const ST_double **)malloc(((size_t)q + BIN_COL_PAD) * sizeof(*c));
        if (!buf || !c)
            fail = 1;
        else
            for (ST_int i = 0; i < BIN_ROWS; i++)
                buf[5 * BIN_ROWS + i] = 1.0;
        ST_int pp;
#pragma omp for schedule(dynamic, 1)
        for (pp = 0; pp < np; pp++)
        {
            if (fail)
                continue;
            ST_double *a = part + (size_t)pp * stride;
            bin_zrange z = {DBL_MAX, -DBL_MAX};
            const ST_int c1 = bin_part_start(pp + 1, np, nchunks);
            for (ST_int ch = bin_part_start(pp, np, nchunks); ch < c1; ch++)
            {
                const ST_int lo = ch * BIN_ROWS;
                const ST_int n = (N - lo < BIN_ROWS) ? N - lo : BIN_ROWS;
                if (n <= 0)
                    continue;
                ST_double *s = NULL, *h = NULL;
                if (g || A)
                {
                    s = by_level ? k->s + lo : buf + BIN_ROWS;
                    h = by_level ? k->h + lo : buf + 2 * BIN_ROWS;
                }
                bin_xb_rows(m, k, beta, lo, n, buf);
                bin_k_rows(m->link, n, buf, m->y + lo, m->w ? m->w + lo : NULL, s, h, a, &z);
                if (!s)
                    continue;
                for (ST_int j = 0; j < q + BIN_COL_PAD; j++)
                    c[j] = j < nd ? m->D[j] + lo : buf + 5 * BIN_ROWS;
                if (g)
                    bin_k_gemv(c, q, n, s, a + at_g);
                if (dense_a)
                    bin_k_syrk(c, q, n, h, buf + 3 * BIN_ROWS, a + at_a);
            }
            a[2] = z.lo;
            a[3] = z.hi;
        }
        free(buf);
        free(c);
    }
    ST_retcode rc = fail ? 920 : 0;
    if (!rc)
    {
        dd_real t = {0.0, 0.0};
        zr->lo = DBL_MAX;
        zr->hi = -DBL_MAX;
        for (ST_int b = 0; b < np; b++)
        {
            const ST_double *a = part + (size_t)b * stride;
            t = dd_add_d(dd_add_d(t, a[0]), a[1]);
            zr->lo = a[2] < zr->lo ? a[2] : zr->lo;
            zr->hi = a[3] > zr->hi ? a[3] : zr->hi;
        }
        *ll = t.hi + t.lo;
        bin_combine(part, np, stride, tot);
    }
    if (!rc && g)
    {
        for (ST_int d = 0; d < nd; d++)
            g[k->term[d]] = tot[at_g + d];
        if (m->cons)
            g[m->K] = tot[at_g + nd];
        for (ST_int f = 0; f < k->nf && !rc; f++)
        {
            ST_double *T = (ST_double *)malloc((size_t)lay->L[f] * sizeof(ST_double));
            rc = T ? creg_factor_sums(lay->fv[f], lay->L[f], NULL, 0, k->s, N, T, NULL) : 920;
            for (ST_int j = 0; j < m->K && !rc; j++)
                if (lay->fidx[j] == f)
                    g[j] = T[lay->lev[j]];
            free(T);
        }
    }
    if (!rc && dense_a)
    {
        const ST_double *a = tot + at_a;
        for (ST_int j = 0; j < q; j++)
            for (ST_int e = j; e < q; e++)
                A[(size_t)j * q + e] = A[(size_t)e * q + j] = *a++;
    }
    else if (!rc && A)
        rc = creg_struct_cross(lay, m->D, N, k->h, NULL, m->cons, 0, A);
    free(part);
    return rc;
}

ST_retcode bin_eval(const bin_model *m, const ST_double *beta, ST_double *ll, ST_double *g,
                    ST_double *A)
{
    bin_work k;
    bin_zrange z;
    ST_retcode rc = bin_work_init(&k, m, g || A);
    if (!rc)
        rc = bin_pass(m, &k, beta, ll, g, A, &z);
    bin_work_free(&k);
    return rc;
}

ST_retcode bin_xb(const bin_model *m, const ST_double *beta, ST_double *xb)
{
    bin_work k;
    if (bin_work_init(&k, m, 0))
        return 920;
    bin_work_beta(&k, m, beta);
    const ST_int nb = m->N > 0 ? m->N / BIN_ROWS + (m->N % BIN_ROWS != 0) : 0;
    ST_int b;
#pragma omp parallel for schedule(static) if ((double)m->N * (k.nd + k.nf + 1) > BIN_PARALLEL)
    for (b = 0; b < nb; b++)
    {
        const ST_int lo = b * BIN_ROWS;
        bin_xb_rows(m, &k, beta, lo, (m->N - lo < BIN_ROWS) ? m->N - lo : BIN_ROWS, xb + lo);
    }
    bin_work_free(&k);
    return 0;
}

/* ------------------------------------------------------------------------
 * Factorization
 * ------------------------------------------------------------------------ */

/* Columns per step of the factorization: the rows below a step's columns
 * are updated together, in parallel once there is enough work */
#define BIN_CHOL_COLS 48
#define BIN_CHOL_PARALLEL 400000.0

/* Entries c0..c0+nc-1 of rows i and (two) i + 1 of A less the products of
 * L's rows over the columns before c0, into row i and i + 1 of L. A is
 * read from its upper triangle, by rows. */
static void bin_chol_update(const ST_double *A, ST_int p, ST_double *L, ST_int i, int two,
                            ST_int c0, ST_int nc)
{
    const ST_double *l0 = L + (size_t)i * p, *l1 = two ? l0 + p : NULL;
    for (ST_int c = c0; c < c0 + nc; c += 4)
    {
        const ST_int m = c0 + nc - c < 4 ? c0 + nc - c : 4;
        const ST_double *r[4];
        ST_double a[4] = {0.0, 0.0, 0.0, 0.0}, b[4] = {0.0, 0.0, 0.0, 0.0};
        for (ST_int j = 0; j < 4; j++)
            r[j] = L + (size_t)(c + (j < m ? j : 0)) * p;
        if (c0 > 0)
            bin_k_dots(l0, l1, r, c0, a, b);
        for (ST_int j = 0; j < m; j++)
        {
            L[(size_t)i * p + c + j] = A[(size_t)(c + j) * p + i] - a[j];
            if (two)
                L[(size_t)(i + 1) * p + c + j] = A[(size_t)(c + j) * p + i + 1] - b[j];
        }
    }
}

/*
 * The Cholesky factor L (p x p, by rows; only its lower triangle is set)
 * of the symmetric matrix A, columns in order. pivot[j] receives the part
 * of A[j,j] left after the columns before j. Without bound every pivot must
 * be positive: returns 0 at the first that is not (L is then unusable), 1
 * otherwise. With bound (p) a column whose pivot is not above bound[j] is
 * left out: out[j] = 1 and its column of L is zero, so the later pivots
 * ignore it; returns 1. The arithmetic does not depend on the number of
 * threads.
 */
static int bin_cholesky(const ST_double *A, ST_int p, ST_double *L, ST_double *pivot,
                        const ST_double *bound, unsigned char *out)
{
    for (ST_int c0 = 0; c0 < p; c0 += BIN_CHOL_COLS)
    {
        const ST_int nc = p - c0 < BIN_CHOL_COLS ? p - c0 : BIN_CHOL_COLS;
        const ST_int below = c0 + nc;
        /* the step's own rows */
        for (ST_int i = c0; i < below; i++)
        {
            ST_double *li = L + (size_t)i * p;
            bin_chol_update(A, p, L, i, 0, c0, i - c0 + 1);
            for (ST_int c = c0; c <= i; c++)
            {
                const ST_double *lc = L + (size_t)c * p;
                ST_double v = li[c];
                for (ST_int j = c0; j < c; j++)
                    v -= li[j] * lc[j];
                if (c < i)
                {
                    li[c] = lc[c] > 0.0 ? v / lc[c] : 0.0;
                    continue;
                }
                pivot[i] = v;
                if (v > (bound ? bound[i] : 0.0) && isfinite(v))
                    li[i] = sqrt(v);
                else if (bound)
                {
                    li[i] = 0.0;
                    out[i] = 1;
                }
                else
                    return 0;
            }
        }
        /* the rows below, in pairs */
        const ST_int pairs = (p - below + 1) / 2;
        ST_int t;
#pragma omp parallel for schedule(static) if ((double)(p - below) * nc * below > BIN_CHOL_PARALLEL)
        for (t = 0; t < pairs; t++)
        {
            const ST_int i = below + 2 * t;
            const int two = i + 1 < p;
            bin_chol_update(A, p, L, i, two, c0, nc);
            for (ST_int e = i; e <= i + two; e++)
            {
                ST_double *le = L + (size_t)e * p;
                for (ST_int c = c0; c < below; c++)
                {
                    const ST_double *lc = L + (size_t)c * p;
                    ST_double v = le[c];
                    for (ST_int j = c0; j < c; j++)
                        v -= le[j] * lc[j];
                    le[c] = lc[c] > 0.0 ? v / lc[c] : 0.0;
                }
            }
        }
    }
    return 1;
}

/* The factor L of A and the smallest pivot relative to its diagonal (0,
 * and no usable L, when A is not positive definite). pivot: p of scratch. */
static ST_double bin_factor(const ST_double *A, ST_int p, ST_double *L, ST_double *pivot)
{
    if (!bin_cholesky(A, p, L, pivot, NULL, NULL))
        return 0.0;
    ST_double ratio = 1.0;
    for (ST_int j = 0; j < p; j++)
    {
        const ST_double r = pivot[j] / A[(size_t)j * p + j];
        if (r < ratio)
            ratio = r;
    }
    return ratio;
}

/* d = A^-1 g from A's factor L; returns g' A^-1 g */
static ST_double bin_solve(const ST_double *L, ST_int p, const ST_double *g, ST_double *d)
{
    ST_double q = 0.0;
    for (ST_int i = 0; i < p; i++)
    {
        const ST_double *li = L + (size_t)i * p;
        ST_double v = g[i];
        for (ST_int j = 0; j < i; j++)
            v -= li[j] * d[j];
        d[i] = v / li[i];
        q += d[i] * d[i];
    }
    for (ST_int i = p - 1; i >= 0; i--)
    {
        const ST_double *li = L + (size_t)i * p;
        const ST_double v = d[i] / li[i];
        d[i] = v;
        for (ST_int j = 0; j < i; j++)
            d[j] -= li[j] * v;
    }
    return q;
}

ST_retcode bin_spd_inverse(const ST_double *A, ST_int p, ST_double *inv, ST_double *min_ratio)
{
    *min_ratio = 0.0;
    if (p <= 0)
    {
        *min_ratio = 1.0;
        return 0;
    }
    ST_double *L = (ST_double *)malloc((size_t)p * p * sizeof(ST_double));
    ST_double *M = (ST_double *)calloc((size_t)p * p, sizeof(ST_double));
    ST_double *pivot = (ST_double *)malloc((size_t)p * sizeof(ST_double));
    if (!L || !M || !pivot)
    {
        free(L);
        free(M);
        free(pivot);
        return 920;
    }
    const ST_double ratio = bin_factor(A, p, L, pivot);
    if (ratio > 0.0)
    {
#ifdef _OPENMP
        const int parallel = (double)p * p * p > 8.0 * BIN_CHOL_PARALLEL;
#endif
        const ST_int groups = (p + 3) / 4;
        ST_int t;
        /* M = L^-1 by columns (column j at M + j p, zero above row j), four
         * columns at a time */
#pragma omp parallel for schedule(dynamic, 1) if (parallel)
        for (t = 0; t < groups; t++)
        {
            const ST_int j = 4 * t, m = p - j < 4 ? p - j : 4;
            const ST_double *r[4];
            for (ST_int e = 0; e < 4; e++)
                r[e] = M + (size_t)(j + (e < m ? e : 0)) * p + j;
            for (ST_int i = j; i < p; i++)
            {
                const ST_double *li = L + (size_t)i * p;
                ST_double a[4], b[4];
                bin_k_dots(li + j, NULL, r, i - j, a, b);
                for (ST_int e = 0; e < m && j + e <= i; e++)
                    M[(size_t)(j + e) * p + i] = ((i == j + e ? 1.0 : 0.0) - a[e]) / li[i];
            }
        }
        /* inv = M' M */
#pragma omp parallel for schedule(dynamic, 1) if (parallel)
        for (t = 0; t < (p + 1) / 2; t++)
        {
            const ST_int j = 2 * t;
            const int two = j + 1 < p;
            for (ST_int i = j; i < p; i += 4)
            {
                const ST_int m = p - i < 4 ? p - i : 4;
                const ST_double *mj = M + (size_t)j * p + i, *r[4];
                ST_double a[4], b[4];
                for (ST_int e = 0; e < 4; e++)
                    r[e] = M + (size_t)(i + (e < m ? e : 0)) * p + i;
                bin_k_dots(mj, two ? mj + p : NULL, r, p - i, a, b);
                for (ST_int e = 0; e < m; e++)
                {
                    inv[(size_t)j * p + i + e] = a[e];
                    if (two && i + e > j)
                        inv[(size_t)(j + 1) * p + i + e] = b[e];
                }
            }
        }
        for (ST_int j = 0; j < p; j++)
            for (ST_int i = j + 1; i < p; i++)
                inv[(size_t)i * p + j] = inv[(size_t)j * p + i];
        *min_ratio = ratio;
    }
    free(L);
    free(M);
    free(pivot);
    return 0;
}

/* The products of all pairs of rows of X (r x n, by rows) with rows of Y
 * (s x n, by rows): out (r x s, by rows) = X Y' */
static void bin_rows_product(const ST_double *X, ST_int r, const ST_double *Y, ST_int s, ST_int n,
                             ST_double *out)
{
    ST_int t;
#pragma omp parallel for schedule(static) if ((double)r * s * n > 8.0 * BIN_CHOL_PARALLEL)
    for (t = 0; t < (r + 1) / 2; t++)
    {
        const ST_int i = 2 * t;
        const int two = i + 1 < r;
        const ST_double *x = X + (size_t)i * n;
        for (ST_int j = 0; j < s; j += 4)
        {
            const ST_int m = s - j < 4 ? s - j : 4;
            const ST_double *y[4];
            ST_double a[4], b[4];
            for (ST_int e = 0; e < 4; e++)
                y[e] = Y + (size_t)(j + (e < m ? e : 0)) * n;
            bin_k_dots(x, two ? x + n : NULL, y, n, a, b);
            for (ST_int e = 0; e < m; e++)
            {
                out[(size_t)i * s + j + e] = a[e];
                if (two)
                    out[(size_t)(i + 1) * s + j + e] = b[e];
            }
        }
    }
}

ST_retcode bin_sandwich(const ST_double *A, const ST_double *M, ST_int p, ST_double scale,
                        ST_double *V)
{
    ST_double *T = (ST_double *)malloc((size_t)p * p * sizeof(ST_double));
    if (!T)
        return 920;
    bin_rows_product(A, p, M, p, p, T); /* A M, A and M symmetric */
    bin_rows_product(T, p, A, p, p, V);
    for (ST_int j = 0; j < p; j++)
        for (ST_int i = j; i < p; i++)
            V[(size_t)j * p + i] = V[(size_t)i * p + j] = V[(size_t)i * p + j] * scale;
    free(T);
    return 0;
}

ST_retcode bin_cross(const ST_double *X, ST_int n, ST_int p, ST_double *S)
{
    const size_t ntri = (size_t)p * (p + 1) / 2;
    ST_int nchunks;
    const ST_int np = bin_nparts(n, ntri, &nchunks);
    ST_double *part = (ST_double *)calloc(((size_t)np + 1) * ntri, sizeof(ST_double));
    if (!part)
        return 920;
    int fail = 0;
#pragma omp parallel if (np > 1 && (double)n * p * p > 8.0 * BIN_PARALLEL) reduction(| : fail)
    {
        const ST_double **c = (const ST_double **)malloc(((size_t)p + BIN_COL_PAD) * sizeof(*c));
        if (!c)
            fail = 1;
        ST_int pp;
#pragma omp for schedule(dynamic, 1)
        for (pp = 0; pp < np; pp++)
        {
            const ST_int c1 = bin_part_start(pp + 1, np, nchunks);
            for (ST_int ch = bin_part_start(pp, np, nchunks); ch < c1 && !fail; ch++)
            {
                const ST_int lo = ch * BIN_ROWS;
                for (ST_int j = 0; j < p + BIN_COL_PAD; j++)
                    c[j] = X + (size_t)(j < p ? j : 0) * n + lo;
                bin_k_syrk(c, p, n - lo < BIN_ROWS ? n - lo : BIN_ROWS, NULL, NULL,
                           part + (size_t)pp * ntri);
            }
        }
        free(c);
    }
    if (!fail)
    {
        const ST_double *a = part + (size_t)np * ntri;
        bin_combine(part, np, ntri, part + (size_t)np * ntri);
        for (ST_int j = 0; j < p; j++)
            for (ST_int k = j; k < p; k++)
                S[(size_t)j * p + k] = S[(size_t)k * p + j] = *a++;
    }
    free(part);
    return fail ? 920 : 0;
}

/* ------------------------------------------------------------------------
 * Newton-Raphson
 * ------------------------------------------------------------------------ */

static ST_double bin_mreldif(const ST_double *x, const ST_double *y, ST_int p)
{
    ST_double m = 0.0;
    for (ST_int j = 0; j < p; j++)
    {
        const ST_double r = fabs(x[j] - y[j]) / (fabs(y[j]) + 1.0);
        if (r > m || r != r)
            m = r;
    }
    return m;
}

static void bin_ilog_push(bin_nr_result *r, ST_int k, ST_double f)
{
    if (r->lls && k < r->lls_cap)
        r->lls[k] = f;
    if (k < BIN_ILOG)
    {
        r->ilog[k] = f;
        return;
    }
    memmove(r->ilog, r->ilog + 1, (BIN_ILOG - 1) * sizeof(ST_double));
    r->ilog[BIN_ILOG - 1] = f;
}

/* A step raises or lowers the likelihood only by more than this share of
 * it. Near the maximum the full Newton step raises the likelihood by
 * d'Hd / 2 and the step on by an eighth of it lowers it by about d'Hd / 128,
 * both below the rounding of the linear predictors and of each term (up to
 * a few times 1e-16 of the likelihood on small samples with large
 * regressors) once the steps are small: a change there is rounding, which
 * ml's search follows about half of the time, halving a step that is right
 * or ending an eighth of a step past the maximum (some 1e-7 standard errors
 * after a step that just missed ltolerance()). Elsewhere the changes are
 * many orders larger, so the margin changes no other step. */
#define BIN_RISE (64.0 * DBL_EPSILON)

/* At most this many step halvings, as ml (beyond them the step is not taken) */
#define BIN_MAXHALF 60

/* |d ln h / dz| is at most this for z up to the link's BIN_DETERMINED_*
 * bound: |1 - 2p| for logit; for probit 5.833 at z = 6, less below it */
#define BIN_CURVE_LOGIT 1.0
#define BIN_CURVE_PROBIT 5.84

/*
 * Whether ml's search, which after a full step d tries an eighth of it more,
 * cannot find a higher likelihood there, from the evaluation at the full
 * step (f, g, A, with own-side predictors z1; z0 those before the step).
 * Along the step the likelihood f(1 + s) is concave with slope g'd at s = 0
 * and second derivative -sum h_i dz_i^2, whose weights h_i fall at most by
 * the factor exp(-c s |dz_i|), c the bound above; so
 *     f(1 + s) - f(1) <= s g'd - s^2 / 2 exp(-c s max|dz|) d'A d.
 * That holds while no row enters the determined ones, whose terms jump to
 * zero, and with weights that are not negative (the caller's to check).
 */
static int bin_no_rise(const bin_model *m, ST_double f, const ST_double *g, const ST_double *A,
                       const ST_double *d, const bin_zrange *z0, const bin_zrange *z1)
{
    const ST_int p = bin_nparam(m);
    const ST_double s = 0.125, c = m->link == BIN_PROBIT ? BIN_CURVE_PROBIT : BIN_CURVE_LOGIT;
    if (!((1.0 + s) * z1->hi - s * z0->lo <= bin_bound(m->link)))
        return 0;
    ST_double slope = 0.0, curve = 0.0;
    for (ST_int j = 0; j < p; j++)
    {
        const ST_double *a = A + (size_t)j * p;
        ST_double v = 0.0;
        for (ST_int i = 0; i < p; i++)
            v += a[i] * d[i];
        slope += g[j] * d[j];
        curve += v * d[j];
    }
    const ST_double dz = fmax(z1->hi - z0->lo, z0->hi - z1->lo);
    return s * slope - 0.5 * s * s * exp(-c * s * dz) * curve <= BIN_RISE * fabs(f);
}

/* Chunks of rows, evenly spaced, that bin_step_on_likely() reads, and the
 * rows from which it pays: its two likelihoods then cost at most an eighth
 * of one likelihood pass */
#define BIN_PILOT 16
#define BIN_PILOT_MIN (16 * BIN_PILOT * BIN_ROWS)

/*
 * Whether ml's search will probably go on beyond the full step (to beta,
 * from beta - d), judged on a few chunks of rows. With large effects the
 * first steps mostly do, and the derivatives at the full step would be
 * thrown away. The answer decides only which evaluation comes first, never
 * the search's result. trial: p of scratch.
 */
static int bin_step_on_likely(const bin_model *m, bin_work *k, const ST_double *beta,
                              const ST_double *d, ST_double *trial)
{
    if (m->N < BIN_PILOT_MIN)
        return 0;
    const ST_int p = bin_nparam(m), nchunks = m->N / BIN_ROWS;
    ST_double at[2] = {0.0, 0.0}, xb[BIN_ROWS];
    for (ST_int i = 0; i < p; i++)
        trial[i] = beta[i] + 0.125 * d[i];
    for (int t = 0; t < 2; t++)
    {
        const ST_double *b = t ? trial : beta;
        ST_double ll[2] = {0.0, 0.0};
        bin_zrange z = {DBL_MAX, -DBL_MAX};
        bin_work_beta(k, m, b);
        for (ST_int c = 0; c < BIN_PILOT; c++)
        {
            const ST_int lo = bin_part_start(c, BIN_PILOT, nchunks) * BIN_ROWS;
            bin_xb_rows(m, k, b, lo, BIN_ROWS, xb);
            bin_k_rows(m->link, BIN_ROWS, xb, m->y + lo, m->w ? m->w + lo : NULL, NULL, NULL, ll,
                       &z);
        }
        at[t] = ll[0] + ll[1];
    }
    return at[1] > at[0];
}

ST_retcode bin_newton(const bin_model *m, ST_double *beta, const bin_nr_opts *o, ST_double *g,
                      ST_double *A, bin_nr_result *r)
{
    const ST_int p = bin_nparam(m);
    ST_double *lls = r->lls;
    unsigned char *backed = r->backed;
    const ST_int lls_cap = r->lls_cap;
    memset(r, 0, sizeof(*r));
    r->lls = lls;
    r->backed = backed;
    r->lls_cap = lls_cap;
    const size_t pn = (size_t)(p > 0 ? p : 1);
    ST_double *bprev = (ST_double *)malloc(pn * sizeof(ST_double));
    ST_double *L = (ST_double *)malloc(pn * pn * sizeof(ST_double));
    ST_double *pivot = (ST_double *)malloc(pn * sizeof(ST_double));
    ST_double *d = (ST_double *)malloc(pn * sizeof(ST_double));
    ST_double *ba = (ST_double *)malloc(pn * sizeof(ST_double));
    bin_work work;
    ST_retcode rc = bin_work_init(&work, m, 1);
    if (!rc && (!bprev || !L || !pivot || !d || !ba))
        rc = 920;
    if (rc)
        goto done;
    int negative = 0;
    if (m->w)
    {
        ST_int i;
#pragma omp parallel for schedule(static) if ((double)m->N > BIN_PARALLEL) reduction(| : negative)
        for (i = 0; i < m->N; i++)
            negative |= m->w[i] < 0.0;
    }
    ST_double f = 0.0, fprev = 0.0;
    bin_zrange z = {0.0, 0.0}, zprev, ztry;
    if (o->start)
    {
        f = o->start->ll;
        z = o->start->z;
    }
    else if ((rc = bin_pass(m, &work, beta, &f, g, A, &z)))
        goto done;
    if (!isfinite(f))
    {
        r->status = BIN_NR_MISSING;
        goto done;
    }
    bin_ilog_push(r, 0, f);
    ST_int k = 0;
    for (;;)
    {
        const int crit = k >= 1 && (bin_mreldif(beta, bprev, p) <= o->tol ||
                                    fabs(f - fprev) / (fabs(fprev) + 1.0) <= o->ltol);
        if (crit && !o->use_nrtol)
        {
            r->converged = 1;
            break;
        }
        if (!crit && k >= o->maxiter)
            break;
        /* the Newton direction, and g A^-1 g' for the last criterion */
        if (!(bin_factor(A, p, L, pivot) >= BIN_CONCAVE_TOL))
        {
            r->status = BIN_NR_NOTCONCAVE;
            break;
        }
        if (bin_solve(L, p, g, d) < o->nrtol && crit)
        {
            r->converged = 1;
            break;
        }
        if (k >= o->maxiter)
            break;
        memcpy(bprev, beta, (size_t)p * sizeof(ST_double));
        fprev = f;
        zprev = z;
        /* ml's search: the full step; when it lowers the likelihood (or
         * leaves it not finite), halve it until it does not, at most
         * BIN_MAXHALF times (then no step); otherwise step on by 1/8, 1/4,
         * 1/2, ... of it while the likelihood rises, keeping the last point
         * that raised it. Where the search will probably end at the full
         * step everything is evaluated there at once, and the step on is
         * then tried only when it could raise the likelihood. */
        for (ST_int i = 0; i < p; i++)
            beta[i] = bprev[i] + d[i];
        ST_double f1;
        int kback = 0;
        int known = !bin_step_on_likely(m, &work, beta, d, ba); /* g, A and z are beta's */
        if ((rc = bin_pass(m, &work, beta, &f, known ? g : NULL, known ? A : NULL, &z)))
            goto done;
        f1 = f;
        const ST_double low = fprev - BIN_RISE * fabs(fprev);
        if (!isfinite(f1) || f1 < low)
        {
            while (kback < BIN_MAXHALF && (!isfinite(f1) || f1 < low))
            {
                for (ST_int i = 0; i < p; i++)
                    beta[i] = (beta[i] + bprev[i]) / 2.0;
                if ((rc = bin_pass(m, &work, beta, &f1, NULL, NULL, &ztry)))
                    goto done;
                kback++;
            }
            if (kback >= BIN_MAXHALF)
                memcpy(beta, bprev, (size_t)p * sizeof(ST_double));
            known = 0;
        }
        else if (!known || negative || !bin_no_rise(m, f, g, A, d, &zprev, &z))
        {
            for (ST_int i = 0; i < p; i++)
                d[i] *= 0.125;
            for (;;)
            {
                const ST_double fa = f1;
                memcpy(ba, beta, (size_t)p * sizeof(ST_double));
                for (ST_int i = 0; i < p; i++)
                    beta[i] = ba[i] + d[i];
                if ((rc = bin_pass(m, &work, beta, &f1, NULL, NULL, &ztry)))
                    goto done;
                if (!(isfinite(f1) && f1 > fa + BIN_RISE * fabs(fa)))
                    break;
                known = 0;
                for (ST_int i = 0; i < p; i++)
                    d[i] *= 2.0;
            }
            memcpy(beta, ba, (size_t)p * sizeof(ST_double));
        }
        if (!known && (rc = bin_pass(m, &work, beta, &f, g, A, &z)))
            goto done;
        if (!isfinite(f))
        {
            r->status = BIN_NR_MISSING;
            break;
        }
        k++;
        bin_ilog_push(r, k, f);
        if (r->backed && k < r->lls_cap)
            r->backed[k] = kback >= BIN_SAYBACK;
    }
    r->ic = k;
    r->ll = f;
    r->z = z;
done:
    bin_work_free(&work);
    free(bprev);
    free(L);
    free(pivot);
    free(d);
    free(ba);
    return rc;
}

int bin_any_determined(const bin_model *m, const bin_zrange *z)
{
    return !(z->hi <= bin_bound(m->link));
}

ST_retcode bin_scores(const bin_model *m, const ST_double *beta, ST_double *u, ST_double *n_cdf,
                      ST_double *n_cds, int fweights)
{
    bin_work k;
    if (bin_work_init(&k, m, 0))
        return 920;
    bin_work_beta(&k, m, beta);
    const ST_int N = m->N, nb = N > 0 ? N / BIN_ROWS + (N % BIN_ROWS != 0) : 0;
    const ST_double T = bin_bound(m->link);
    ST_double cdf = 0.0, cds = 0.0;
    int fail = 0;
    ST_int b;
    /* (the counts are sums of integers, exact in any order) */
#pragma omp parallel for schedule(static) if ((double)N * (k.nd + k.nf + 2) > BIN_PARALLEL)        \
    reduction(+ : cdf, cds) reduction(| : fail)
    for (b = 0; b < nb; b++)
    {
        const ST_int lo = b * BIN_ROWS;
        const ST_int n = (N - lo < BIN_ROWS) ? N - lo : BIN_ROWS;
        ST_double *buf = (ST_double *)malloc((size_t)3 * BIN_ROWS * sizeof(ST_double));
        if (!buf)
        {
            fail = 1;
            continue;
        }
        ST_double ll[2] = {0.0, 0.0};
        bin_zrange z = {DBL_MAX, -DBL_MAX};
        bin_xb_rows(m, &k, beta, lo, n, buf);
        bin_k_rows(m->link, n, buf, m->y + lo, NULL, u ? u + lo : buf + BIN_ROWS,
                   buf + 2 * BIN_ROWS, ll, &z);
        for (ST_int i = 0; i < n && z.hi > T; i++)
        {
            const ST_double c = (fweights && m->w) ? m->w[lo + i] : 1.0;
            if (m->y[lo + i] == 0.0 && buf[i] < -T)
                cdf += c;
            else if (m->y[lo + i] != 0.0 && buf[i] > T)
                cds += c;
        }
        free(buf);
    }
    bin_work_free(&k);
    *n_cdf = cdf;
    *n_cds = cds;
    return fail ? 920 : 0;
}

/* ------------------------------------------------------------------------
 * The perfect-prediction screen
 * ------------------------------------------------------------------------ */

/* A term's value at row i */
static inline ST_double bin_term_value(const bin_terms *t, ST_int k, ST_int i)
{
    const ST_double v = t->x[k][i];
    return t->level[k] >= 0 ? (v == t->level[k] ? 1.0 : 0.0) : v;
}

/* min and max of a term among the active failures (0) and successes (1) */
typedef struct
{
    ST_double m0, M0, m1, M1;
} bin_range;

/* Whether no rule of the screen can apply to a term with ranges r on some
 * of its rows, whatever its other rows hold: the values vary among the
 * failures and among the successes, and the two ranges overlap by more
 * than a point. More rows only widen the ranges. */
static inline int bin_range_settled(const bin_range *r)
{
    return r->m0 < r->M0 && r->m1 < r->M1 && r->M0 > r->m1 && r->M1 > r->m0;
}

/* The ranges of term k on its first rows, read until they are settled: 1
 * when that happens within BIN_SCREEN_ROWS rows (most terms take a few
 * dozen), 0 otherwise */
static int bin_term_settles(const bin_terms *t, ST_int k, const ST_double *y,
                            const unsigned char *active, ST_int N, bin_range *r)
{
    const ST_int n = N < BIN_SCREEN_ROWS ? N : BIN_SCREEN_ROWS;
    r->m0 = r->m1 = DBL_MAX;
    r->M0 = r->M1 = -DBL_MAX;
    for (ST_int i = 0; i < n; i++)
    {
        if (!active[i])
            continue;
        const ST_double v = bin_term_value(t, k, i);
        ST_double *lo = y[i] != 0.0 ? &r->m1 : &r->m0, *hi = y[i] != 0.0 ? &r->M1 : &r->M0;
        if (v >= *lo && v <= *hi)
            continue;
        *lo = v < *lo ? v : *lo;
        *hi = v > *hi ? v : *hi;
        if (bin_range_settled(r))
            return 1;
    }
    return 0;
}

static void bin_term_range(const bin_terms *t, ST_int k, const ST_double *y,
                           const unsigned char *active, ST_int N, bin_range *out)
{
    ST_double m0 = DBL_MAX, M0 = -DBL_MAX, m1 = DBL_MAX, M1 = -DBL_MAX;
    ST_int i;
#pragma omp parallel for schedule(static) if ((double)N > BIN_PARALLEL) reduction(min : m0, m1)    \
    reduction(max : M0, M1)
    for (i = 0; i < N; i++)
    {
        if (!active[i])
            continue;
        const ST_double v = bin_term_value(t, k, i);
        if (y[i] != 0.0)
        {
            if (v < m1)
                m1 = v;
            if (v > M1)
                M1 = v;
        }
        else
        {
            if (v < m0)
                m0 = v;
            if (v > M0)
                M0 = v;
        }
    }
    out->m0 = m0;
    out->M0 = M0;
    out->m1 = m1;
    out->M1 = M1;
}

/* The ranges of the indicator terms of one factor from its counts by level
 * among the active failures and successes (factor values integers
 * 0..CREG_FACTOR_MAXLEVEL). Returns 0, 1 when the values are not such
 * integers (the caller then takes each term's range by rows), or 920. */
static int bin_factor_ranges(const bin_terms *t, const ST_int *terms, ST_int nt, const ST_double *y,
                             const unsigned char *active, ST_int N, bin_range *out)
{
    const ST_double *x = t->x[terms[0]];
    ST_double mx = 0.0;
    int bad = 0;
    ST_int i;
#pragma omp parallel for schedule(static) if ((double)N > BIN_PARALLEL) reduction(| : bad)         \
    reduction(max : mx)
    for (i = 0; i < N; i++)
    {
        if (!active[i])
            continue;
        const ST_double v = x[i];
        bad |= !(v >= 0 && v <= CREG_FACTOR_MAXLEVEL && v == floor(v));
        if (v > mx)
            mx = v;
    }
    if (bad)
        return 1;
    const ST_int L = (ST_int)mx + 1;
    ST_double *cnt = (ST_double *)calloc(2 * (size_t)L, sizeof(ST_double));
    if (!cnt)
        return 920;
    ST_double n0 = 0.0, n1 = 0.0;
    int fail = 0;
    /* (counts are exact in any order) */
#pragma omp parallel if ((double)N > BIN_PARALLEL && N / 16 > L) reduction(| : fail)
    {
        ST_double *own = (ST_double *)calloc(2 * (size_t)L, sizeof(ST_double));
        if (!own)
            fail = 1;
        ST_int r;
#pragma omp for schedule(static)
        for (r = 0; r < N; r++)
            if (own && active[r])
                own[2 * (size_t)(ST_int)x[r] + (y[r] != 0.0)] += 1.0;
#pragma omp critical(bin_factor_counts)
        for (size_t c = 0; own && c < 2 * (size_t)L; c++)
            cnt[c] += own[c];
        free(own);
    }
    if (fail)
    {
        free(cnt);
        return 920;
    }
    for (ST_int c = 0; c < L; c++)
    {
        n0 += cnt[2 * (size_t)c];
        n1 += cnt[2 * (size_t)c + 1];
    }
    for (ST_int j = 0; j < nt; j++)
    {
        const ST_double lev = t->level[terms[j]];
        ST_double c0 = 0.0, c1 = 0.0;
        if (lev >= 0 && lev < L && lev == floor(lev))
        {
            c0 = cnt[2 * (size_t)(ST_int)lev];
            c1 = cnt[2 * (size_t)(ST_int)lev + 1];
        }
        bin_range *r = &out[j];
        r->M0 = c0 > 0 ? 1.0 : 0.0;
        r->m0 = c0 < n0 ? 0.0 : 1.0;
        r->M1 = c1 > 0 ? 1.0 : 0.0;
        r->m1 = c1 < n1 ? 0.0 : 1.0;
        if (n0 == 0)
        {
            r->m0 = DBL_MAX;
            r->M0 = -DBL_MAX;
        }
        if (n1 == 0)
        {
            r->m1 = DBL_MAX;
            r->M1 = -DBL_MAX;
        }
    }
    free(cnt);
    return 0;
}

/* The ranges of the n plain terms ks (level < 0) together, in one pass over
 * blocks of rows (min and max are exact, so the blocks' order does not
 * matter). Returns 0 or 920. */
static ST_retcode bin_dense_ranges(const bin_terms *t, const ST_int *ks, ST_int n,
                                   const ST_double *y, const unsigned char *active, ST_int N,
                                   bin_range *out)
{
    const ST_int blk = BIN_SCREEN_ROWS;
    const ST_int nb = N > 0 ? N / blk + (N % blk != 0) : 0;
    bin_range *part =
        (bin_range *)malloc((size_t)(nb > 0 ? nb : 1) * (size_t)n * sizeof(bin_range));
    if (!part)
        return 920;
    ST_int b;
#pragma omp parallel for schedule(static) if ((double)N * n > BIN_PARALLEL)
    for (b = 0; b < nb; b++)
    {
        const ST_int lo = b * blk;
        const ST_int hi = (N - lo < blk) ? N : lo + blk;
        for (ST_int j = 0; j < n; j++)
        {
            const ST_double *x = t->x[ks[j]];
            ST_double m0 = DBL_MAX, M0 = -DBL_MAX, m1 = DBL_MAX, M1 = -DBL_MAX;
            for (ST_int i = lo; i < hi; i++)
            {
                if (!active[i])
                    continue;
                const ST_double v = x[i];
                if (y[i] != 0.0)
                {
                    m1 = v < m1 ? v : m1;
                    M1 = v > M1 ? v : M1;
                }
                else
                {
                    m0 = v < m0 ? v : m0;
                    M0 = v > M0 ? v : M0;
                }
            }
            bin_range *r = &part[(size_t)b * n + j];
            r->m0 = m0;
            r->M0 = M0;
            r->m1 = m1;
            r->M1 = M1;
        }
    }
    for (ST_int j = 0; j < n; j++)
    {
        bin_range r = {DBL_MAX, -DBL_MAX, DBL_MAX, -DBL_MAX};
        for (b = 0; b < nb; b++)
        {
            const bin_range *q = &part[(size_t)b * n + j];
            r.m0 = q->m0 < r.m0 ? q->m0 : r.m0;
            r.M0 = q->M0 > r.M0 ? q->M0 : r.M0;
            r.m1 = q->m1 < r.m1 ? q->m1 : r.m1;
            r.M1 = q->M1 > r.M1 ? q->M1 : r.M1;
        }
        out[j] = r;
    }
    free(part);
    return 0;
}

ST_retcode bin_screen(const bin_terms *t, const unsigned char *skip, const ST_double *y, ST_int N,
                      unsigned char *active, unsigned char *omitted, bin_rule *rules,
                      ST_int *nrules, int *abort)
{
    const ST_int K = t->K;
    *nrules = 0;
    *abort = 0;
    if (K <= 0)
        return 0;
    unsigned char *cand = (unsigned char *)malloc((size_t)K);
    bin_range *rg = (bin_range *)malloc((size_t)K * sizeof(bin_range));
    ST_int *grp = (ST_int *)malloc((size_t)K * sizeof(ST_int));
    bin_range *grg = (bin_range *)malloc((size_t)K * sizeof(bin_range));
    unsigned char *done = (unsigned char *)malloc((size_t)K);
    if (!cand || !rg || !grp || !grg || !done)
    {
        free(cand);
        free(rg);
        free(grp);
        free(grg);
        free(done);
        return 920;
    }
    for (ST_int k = 0; k < K; k++)
        cand[k] = !(skip && skip[k]);
    ST_retcode rc = 0;
    for (;;)
    {
        /* every candidate's ranges on the active rows: a plain term's first
         * rows, when they settle that it meets no rule; the other plain
         * terms together in one pass, the indicators of a factor together
         * from its counts by level, any other by rows */
        memset(done, 0, (size_t)K);
        {
            ST_int nd = 0;
            for (ST_int k = 0; k < K; k++)
            {
                if (!cand[k] || t->level[k] >= 0)
                    continue;
                if (bin_term_settles(t, k, y, active, N, &rg[k]))
                    done[k] = 1;
                else
                    grp[nd++] = k;
            }
            if (nd > 0)
            {
                if ((rc = bin_dense_ranges(t, grp, nd, y, active, N, grg)))
                    break;
                for (ST_int j = 0; j < nd; j++)
                {
                    rg[grp[j]] = grg[j];
                    done[grp[j]] = 1;
                }
            }
        }
        for (ST_int k = 0; k < K && !rc; k++)
        {
            if (!cand[k] || done[k])
                continue;
            if (t->level[k] >= 0)
            {
                ST_int nt = 0;
                for (ST_int j = k; j < K; j++)
                    if (cand[j] && !done[j] && t->level[j] >= 0 && t->x[j] == t->x[k])
                        grp[nt++] = j;
                if (nt > 1)
                {
                    const int frc = bin_factor_ranges(t, grp, nt, y, active, N, grg);
                    if (frc == 920)
                    {
                        rc = 920;
                        break;
                    }
                    if (frc == 0)
                    {
                        for (ST_int j = 0; j < nt; j++)
                        {
                            rg[grp[j]] = grg[j];
                            done[grp[j]] = 1;
                        }
                        continue;
                    }
                }
            }
            if (!bin_term_settles(t, k, y, active, N, &rg[k]))
                bin_term_range(t, k, y, active, N, &rg[k]);
            done[k] = 1;
        }
        if (rc)
            break;
        /* the first candidate, in order, that meets a rule */
        ST_int hit = -1;
        bin_rule rule = {0, 0.0, 0, 0, 0};
        for (ST_int k = 0; k < K && hit < 0; k++)
        {
            if (!cand[k])
                continue;
            const ST_double m0 = rg[k].m0, M0 = rg[k].M0, m1 = rg[k].m1, M1 = rg[k].M1;
            /* a term constant on the rows predicts nothing */
            if (m0 == M0 && M0 == m1 && m1 == M1)
                continue;
            if (m0 == M0 && (m0 == m1 || m0 == M1))
                rule.op = 1, rule.value = m0, rule.code = 1, hit = k;
            else if (m1 == M1 && (m1 == m0 || m1 == M0))
                rule.op = 1, rule.value = m1, rule.code = 0, hit = k;
            else if (M0 == m1)
                rule.op = 2, rule.value = M0, rule.code = -1, hit = k;
            else if (M1 == m0)
                rule.op = 3, rule.value = M1, rule.code = -1, hit = k;
            else if (M0 < m1)
                rule.op = 2, rule.value = M0, rule.code = -2, hit = k;
            else if (M1 < m0)
                rule.op = 3, rule.value = M1, rule.code = -2, hit = k;
        }
        if (hit < 0)
            break;
        /* Stata's prediction rules can treat two distinct doubles as the
         * same level. Let Stata do both selection and prediction when a
         * candidate would split that level. No sample marker has been
         * published yet. */
        for (ST_int i = 0; i < N; i++) {
            if (!active[i]) continue;
            const ST_double x = bin_term_value(t, hit, i);
            if (x != rule.value && (fabs(x) > FLT_MAX || fabs(rule.value) > FLT_MAX ||
                                    (float)x == (float)rule.value)) {
                *abort = 2;
                break;
            }
        }
        if (*abort) break;
        rule.term = hit;
        cand[hit] = 0;
        omitted[hit] = 1;
        if (rule.code == -2)
        {
            rule.count = 0;
            rules[(*nrules)++] = rule;
            *abort = 1;
            break;
        }
        /* rules 1 and 2 keep the rows whose value is the rule's */
        ST_int count = 0;
        ST_int i;
#pragma omp parallel for schedule(static) if ((double)N > BIN_PARALLEL) reduction(+ : count)
        for (i = 0; i < N; i++)
        {
            if (active[i] && bin_term_value(t, hit, i) != rule.value)
            {
                active[i] = 0;
                count++;
            }
        }
        rule.count = count;
        rules[(*nrules)++] = rule;
    }
    free(cand);
    free(rg);
    free(grp);
    free(grg);
    free(done);
    return rc;
}

/* ------------------------------------------------------------------------
 * Collinearity, means and the constant-only start
 * ------------------------------------------------------------------------ */

void bin_moments_free(bin_moments *q)
{
    free(q->ix);
    free(q->shift);
    free(q->S);
    free(q->sum);
    memset(q, 0, sizeof(*q));
}

/* The moments of the n terms q->ix from one pass over the rows. The rows
 * of a chunk are gathered by outcome (y NULL: one class, the first) and
 * centered at the first chunk's means (zero without a constant), so the
 * cross products of each class lose nothing to large means. */
static ST_retcode bin_moments_rows(const bin_terms *t, const ST_double *y, const ST_double *w,
                                   ST_int N, int cons, bin_moments *q)
{
    const ST_int n = q->n;
    const size_t ntri = (size_t)n * (n + 1) / 2;
    /* per class: the products, the sums of the n terms, the weights' sum */
    const size_t one_class = ntri + (size_t)n + 1, stride = 2 * one_class;
    ST_int nchunks;
    const ST_int np = bin_nparts(N, stride, &nchunks);
    ST_double *part = (ST_double *)calloc(((size_t)np + 1) * stride, sizeof(ST_double));
    q->shift = (ST_double *)calloc((size_t)n, sizeof(ST_double));
    q->S = (ST_double *)malloc(2 * ntri * sizeof(ST_double));
    q->sum = (ST_double *)malloc(2 * (size_t)n * sizeof(ST_double));
    if (!part || !q->shift || !q->S || !q->sum)
    {
        free(part);
        return 920;
    }
    const ST_int first = N < BIN_ROWS ? N : BIN_ROWS;
    for (ST_int j = 0; j < n && cons; j++)
    {
        ST_double a = 0.0;
        for (ST_int i = 0; i < first; i++)
            a += bin_term_value(t, q->ix[j], i);
        q->shift[j] = a / first;
    }
    int fail = 0;
#pragma omp parallel if (np > 1 && (double)N * (n + 1) > BIN_PARALLEL) reduction(| : fail)
    {
        /* the gathered terms, then two scratch columns, ones and weights */
        ST_double *buf = (ST_double *)malloc(((size_t)n + 4) * BIN_ROWS * sizeof(ST_double));
        const ST_double **c = (const ST_double **)malloc(((size_t)n + BIN_COL_PAD) * sizeof(*c));
        ST_double *hx = NULL, *ones = NULL, *wt = NULL;
        ST_int row[BIN_ROWS];
        if (!buf || !c)
            fail = 1;
        else
        {
            hx = buf + (size_t)n * BIN_ROWS;
            ones = hx + 2 * BIN_ROWS;
            wt = hx + 3 * BIN_ROWS;
            for (ST_int i = 0; i < BIN_ROWS; i++)
                ones[i] = wt[i] = 1.0;
        }
        ST_int pp;
#pragma omp for schedule(dynamic, 1)
        for (pp = 0; pp < np; pp++)
        {
            const ST_int c1 = bin_part_start(pp + 1, np, nchunks);
            for (ST_int ch = bin_part_start(pp, np, nchunks); ch < c1 && !fail; ch++)
            {
                const ST_int lo = ch * BIN_ROWS;
                const ST_int m = (N - lo < BIN_ROWS) ? N - lo : BIN_ROWS;
                /* the failures' rows from the front, the successes' from the back */
                ST_int n0 = 0, back = m;
                for (ST_int i = 0; i < m; i++)
                {
                    const int success = y && y[lo + i] != 0.0;
                    row[success ? back - 1 : n0] = i;
                    back -= success;
                    n0 += !success;
                }
                for (ST_int j = 0; j < n; j++)
                {
                    ST_double *v = buf + (size_t)j * BIN_ROWS;
                    const ST_double *x = t->x[q->ix[j]] + lo;
                    const ST_double lev = t->level[q->ix[j]], s = q->shift[j];
                    if (lev >= 0)
                        for (ST_int i = 0; i < m; i++)
                            v[i] = (x[row[i]] == lev ? 1.0 : 0.0) - s;
                    else
                        for (ST_int i = 0; i < m; i++)
                            v[i] = x[row[i]] - s;
                }
                for (ST_int i = 0; i < m && w; i++)
                    wt[i] = w[lo + row[i]];
                for (int k = 0; k < 2; k++)
                {
                    const ST_int at = k ? n0 : 0, nk = k ? m - n0 : n0;
                    ST_double *a = part + (size_t)pp * stride + (size_t)k * one_class;
                    if (nk == 0)
                        continue;
                    for (ST_int j = 0; j < n + BIN_COL_PAD; j++)
                        c[j] = j < n ? buf + (size_t)j * BIN_ROWS + at : ones;
                    bin_k_syrk(c, n, nk, w ? wt + at : NULL, hx, a);
                    bin_k_gemv(c, n, nk, wt + at, a + ntri);
                    for (ST_int i = 0; i < nk; i++)
                        a[one_class - 1] += wt[at + i];
                }
            }
        }
        free(buf);
        free(c);
    }
    if (!fail)
    {
        ST_double *tot = part + (size_t)np * stride;
        bin_combine(part, np, stride, tot);
        for (int k = 0; k < 2; k++)
        {
            const ST_double *a = tot + (size_t)k * one_class;
            memcpy(q->S + (size_t)k * ntri, a, ntri * sizeof(ST_double));
            memcpy(q->sum + (size_t)k * n, a + ntri, (size_t)n * sizeof(ST_double));
            q->W[k] = a[one_class - 1];
        }
        q->classes = 2;
    }
    free(part);
    return fail ? 920 : 0;
}

/* The moments of a design with indicators by level (layout lay of the
 * terms q->ix): the raw cross products with the constant, all rows
 * together */
static ST_retcode bin_moments_levels(const bin_terms *t, const creg_layout *lay, const ST_double *w,
                                     ST_int N, bin_moments *q)
{
    const ST_int n = q->n;
    const ST_double **D = (const ST_double **)malloc((size_t)n * sizeof(ST_double *));
    q->S = (ST_double *)malloc(((size_t)n + 1) * ((size_t)n + 1) * sizeof(ST_double));
    ST_retcode rc = D && q->S ? 0 : 920;
    if (!rc)
    {
        for (ST_int j = 0; j < n; j++)
            if (lay->dpos[j] >= 0)
                D[lay->dpos[j]] = t->x[q->ix[j]];
        /* the fast arrangement of the compensated sums (cregress_cross.h) */
        rc = creg_struct_cross(lay, D, N, w, NULL, 1, 0, q->S);
        q->classes = 1;
    }
    free(D);
    return rc;
}

ST_retcode bin_collinear_moments(const bin_terms *t, const unsigned char *skip, const ST_double *y,
                                 const ST_double *w, ST_int N, int cons, unsigned char *omitted,
                                 int *gray, ST_double *means, bin_moments *q)
{
    const ST_int K = t->K;
    *gray = 0;
    memset(q, 0, sizeof(*q));
    q->ix = (ST_int *)malloc(((size_t)K + 1) * sizeof(ST_int));
    if (!q->ix)
        return 920;
    for (ST_int k = 0; k < K; k++)
        if (!(skip && skip[k]))
            q->ix[q->n++] = k;
    const ST_int n = q->n;
    if (n == 0)
        return 0;
    const ST_double **cols = (const ST_double **)malloc((size_t)n * sizeof(ST_double *));
    ST_double *lev = (ST_double *)malloc((size_t)n * sizeof(ST_double));
    ST_double *mean = (ST_double *)malloc((size_t)n * sizeof(ST_double));
    ST_double *bound = (ST_double *)calloc((size_t)n, sizeof(ST_double));
    ST_double *pivot = (ST_double *)malloc((size_t)n * sizeof(ST_double));
    ST_double *C = (ST_double *)calloc((size_t)n * n, sizeof(ST_double));
    ST_double *L = (ST_double *)malloc((size_t)n * n * sizeof(ST_double));
    unsigned char *out = (unsigned char *)calloc((size_t)n, 1);
    creg_layout lay;
    memset(&lay, 0, sizeof(lay));
    ST_retcode rc = 0;
    if (!cols || !lev || !mean || !bound || !pivot || !C || !L || !out)
    {
        rc = 920;
        goto done;
    }
    for (ST_int j = 0; j < n; j++)
    {
        cols[j] = t->x[q->ix[j]];
        lev[j] = t->level[q->ix[j]];
    }
    /* the indicators by level when there are enough of them */
    const int st = creg_layout_init(&lay, cols, lev, n, N, BIN_STRUCT_MIN);
    if (st < 0)
        rc = 920;
    else if (st == 1)
        rc = bin_moments_levels(t, &lay, w, N, q);
    else
        rc = bin_moments_rows(t, y, w, N, cons, q);
    if (rc)
        goto done;

    /* the cross products about the means (raw without a constant), and
     * each term's raw weighted sum of squares */
    if (q->classes == 1)
    {
        const ST_double *S = q->S, W = S[((size_t)n + 1) * ((size_t)n + 1) - 1];
        for (ST_int j = 0; j < n; j++)
        {
            const ST_double sj = S[(size_t)j * (n + 1) + n];
            mean[j] = W > 0 ? sj / W : 0.0;
            for (ST_int k = j; k < n; k++)
                C[(size_t)j * n + k] = S[(size_t)j * (n + 1) + k] -
                                       (cons ? mean[j] * S[(size_t)k * (n + 1) + n] : 0.0);
            bound[j] = S[(size_t)j * (n + 1) + j];
        }
    }
    else
    {
        const size_t ntri = (size_t)n * (n + 1) / 2;
        const ST_double *S0 = q->S, *S1 = q->S + ntri, *s0 = q->sum, *s1 = q->sum + n;
        const ST_double W = q->W[0] + q->W[1];
        for (ST_int j = 0; j < n; j++)
        {
            const ST_double mj = W > 0 ? (s0[j] + s1[j]) / W : 0.0;
            mean[j] = q->shift[j] + mj;
            for (ST_int k = j; k < n; k++)
                C[(size_t)j * n + k] = (S0[bin_tri(n, j, k)] + S1[bin_tri(n, j, k)]) -
                                       (cons ? mj * (s0[k] + s1[k]) : 0.0);
            bound[j] = C[(size_t)j * n + j] + (cons ? W * mean[j] * mean[j] : 0.0);
        }
    }
    if (means)
        for (ST_int j = 0; j < n; j++)
            means[q->ix[j]] = mean[j];
    /* the terms in order: each one's pivot is what the constant and the
     * earlier kept terms leave of its sum of squares */
    for (ST_int j = 0; j < n; j++)
        bound[j] = bound[j] > 0.0 ? BIN_COLL_TOL * bound[j] : INFINITY;
    bin_cholesky(C, n, L, pivot, bound, out);
    for (ST_int j = 0; j < n; j++)
    {
        const ST_double r = pivot[j] / bound[j];
        if (r >= 1.0 / BIN_COLL_GRAY && r <= BIN_COLL_GRAY)
            *gray = 1;
        if (out[j])
            omitted[q->ix[j]] = 1;
    }
done:
    creg_layout_free(&lay);
    free(cols);
    free(lev);
    free(mean);
    free(bound);
    free(pivot);
    free(C);
    free(L);
    free(out);
    return rc;
}

ST_retcode bin_collinear(const bin_terms *t, const unsigned char *skip, const ST_double *w,
                         ST_int N, int cons, unsigned char *omitted, int *gray)
{
    bin_moments q;
    const ST_retcode rc = bin_collinear_moments(t, skip, NULL, w, N, cons, omitted, gray, NULL, &q);
    bin_moments_free(&q);
    return rc;
}

ST_retcode bin_start(const bin_model *m, const bin_moments *q, const ST_int *keep,
                     const ST_double *beta, ST_double *g, ST_double *A, bin_point *start, int *have)
{
    const ST_int n = q->n, K = m->K, p = bin_nparam(m);
    const ST_double b0 = m->cons ? beta[K] : 0.0;
    *have = 0;
    if (m->off || !q->S)
        return 0;
    /* one observation's terms for each outcome */
    ST_double l[2], u[2], h[2];
    for (int k = 0; k < 2; k++)
        bin_row(m->link, b0, (ST_double)k, &l[k], &u[k], &h[k]);
    if (q->classes == 1 && h[0] != h[1])
        return 0;
    ST_int *at = (ST_int *)malloc(((size_t)K + 1) * sizeof(ST_int));
    if (!at)
        return 920;
    for (ST_int c = 0, j = 0; c < K; c++)
    {
        while (q->ix[j] != keep[c])
            j++;
        at[c] = j;
    }
    ST_retcode rc = 0;
    if (q->classes == 1)
    {
        /* A is h X'WX; the likelihood and the gradient from the rows */
        at[K] = n;
        for (ST_int a = 0; a < p; a++)
            for (ST_int c = 0; c < p; c++)
                A[(size_t)a * p + c] = h[0] * q->S[(size_t)at[a] * (n + 1) + at[c]];
        bin_work k;
        if (!(rc = bin_work_init(&k, m, 1)))
            rc = bin_pass(m, &k, beta, &start->ll, g, NULL, &start->z);
        bin_work_free(&k);
    }
    else
    {
        memset(g, 0, (size_t)p * sizeof(ST_double));
        memset(A, 0, (size_t)p * p * sizeof(ST_double));
        for (int k = 0; k < 2; k++)
        {
            const ST_double *S = q->S + (size_t)k * ((size_t)n * (n + 1) / 2);
            const ST_double *s = q->sum + (size_t)k * n, W = q->W[k];
            for (ST_int a = 0; a < K; a++)
            {
                /* x = v + shift: sum w x_a, and sum w x_a x_c */
                const ST_double ta = q->shift[at[a]], xa = s[at[a]] + W * ta;
                g[a] += u[k] * xa;
                for (ST_int c = a; c < K; c++)
                    A[(size_t)a * p + c] += h[k] * ((S[bin_tri(n, at[a], at[c])] + ta * s[at[c]]) +
                                                    q->shift[at[c]] * xa);
                if (m->cons)
                    A[(size_t)a * p + K] += h[k] * xa;
            }
            if (m->cons)
            {
                g[K] += u[k] * W;
                A[(size_t)K * p + K] += h[k] * W;
            }
        }
        for (ST_int a = 0; a < p; a++)
            for (ST_int c = a + 1; c < p; c++)
                A[(size_t)c * p + a] = A[(size_t)a * p + c];
        start->ll = q->W[0] * l[0] + q->W[1] * l[1];
        start->z.lo = -fabs(b0);
        start->z.hi = fabs(b0);
    }
    free(at);
    *have = !rc;
    return rc;
}
