/*
 * binary_model.c
 *
 * Logit and probit likelihoods, ml's Newton-Raphson iteration, the
 * perfect-prediction screen and the collinearity rule of _rmcoll's logit
 * option (binary_model.h).
 *
 * Sums run over fixed blocks of rows (their number depends on N and the
 * number of parameters alone), each block in plain double in row order,
 * the blocks added in order in double-double: a result is the same at
 * every thread count. A design without indicators taken by level goes
 * through one fused pass per evaluation (linear predictor, likelihood,
 * gradient and Hessian of a block while it is in the cache); with them the
 * Hessian's cross products come from cregress's structured code
 * (creg_struct_cross(), by level of each factor).
 *
 * Part of the ctools Stata plugin suite.
 */

#include "binary_model.h"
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

/* Rows per chunk of the fused pass (its buffers stay in the first-level
 * cache), and the partial sums' memory at most */
#define BIN_ROWS 2048
#define BIN_PART_BYTES ((size_t)64 << 20)
/* Below this many row-parameters a pass stays on the calling thread */
#define BIN_PARALLEL 100000.0

#define BIN_SQRT1_2 0.70710678118654752440
#define BIN_INV_SQRT2PI 0.39894228040143267794
#define BIN_LN_SQRT2PI 0.91893853320467274178
/* Below this z, normal(z) is taken from its asymptotic series (erfc() of
 * -z / sqrt(2) underflows near -38.5) */
#define BIN_PROBIT_TAIL -37.0

/* ------------------------------------------------------------------------
 * Per-row terms
 * ------------------------------------------------------------------------ */

/* The asymptotic series of normal(z) normalden(z)^-1 (-z) for z << 0:
 * 1 - 1/z^2 + 3/z^4 - 15/z^6 + ... (seven terms: 1e-15 at z = -37) */
static inline ST_double bin_tail_series(ST_double z)
{
    const ST_double t = 1.0 / (z * z);
    return 1.0 + t * (-1.0 + t * (3.0 + t * (-15.0 + t * (105.0 + t * (-945.0 + t * 10395.0)))));
}

/* ln normal(z) and normalden(z) / normal(z) together */
static inline void bin_probit_terms(ST_double z, ST_double *lnphi, ST_double *lambda)
{
    if (z < BIN_PROBIT_TAIL)
    {
        const ST_double s = bin_tail_series(z);
        *lnphi = -0.5 * z * z - BIN_LN_SQRT2PI - log(-z) + log(s);
        *lambda = -z / s;
        return;
    }
    const ST_double dens = BIN_INV_SQRT2PI * exp(-0.5 * z * z);
    if (z >= 0.0)
    {
        const ST_double tail = 0.5 * erfc(z * BIN_SQRT1_2);
        *lnphi = log1p(-tail);
        *lambda = dens / (1.0 - tail);
    }
    else
    {
        const ST_double cdf = 0.5 * erfc(-z * BIN_SQRT1_2);
        *lnphi = log(cdf);
        *lambda = dens / cdf;
    }
}

ST_double bin_lnnormal(ST_double z)
{
    ST_double l, m;
    bin_probit_terms(z, &l, &m);
    return l;
}

ST_double bin_mills(ST_double z)
{
    ST_double l, m;
    bin_probit_terms(z, &l, &m);
    return m;
}

/* An observation predicted beyond the "completely determined" bound on its
 * own side (logit: xb > 18 for a success, xb < -18 for a failure; probit:
 * 6) enters as predicted exactly, as in ml's evaluators for these models:
 * its log likelihood, score and Hessian weight are zero (logit's e(ll),
 * e(gradient) and e(V) agree with these to their last digits, and with
 * the exact terms only to some six) */
static inline int bin_determined(ST_double xb, ST_double y, ST_double bound)
{
    return y != 0.0 ? xb > bound : xb < -bound;
}

static inline void bin_row_logit(ST_double xb, ST_double y, ST_double *l, ST_double *u, ST_double *h)
{
    ST_double p, q, lp, lq;
    const int det = bin_determined(xb, y, BIN_DETERMINED_LOGIT);
    if (xb >= 0.0)
    {
        const ST_double e = exp(-xb), d = 1.0 + e, l1 = log1p(e);
        p = 1.0 / d;
        q = e / d;
        lp = -l1;
        lq = -xb - l1;
    }
    else
    {
        const ST_double e = exp(xb), d = 1.0 + e, l1 = log1p(e);
        p = e / d;
        q = 1.0 / d;
        lp = xb - l1;
        lq = -l1;
    }
    if (det)
    {
        *l = *u = *h = 0.0;
        return;
    }
    if (y != 0.0)
    {
        *l = lp;
        *u = q;
    }
    else
    {
        *l = lq;
        *u = -p;
    }
    *h = p * q;
}

static inline void bin_row_probit(ST_double xb, ST_double y, ST_double *l, ST_double *u, ST_double *h)
{
    const ST_double z = y != 0.0 ? xb : -xb;
    ST_double lam;
    bin_probit_terms(z, l, &lam);
    *u = y != 0.0 ? lam : -lam;
    *h = lam * (lam + z);
    if (bin_determined(xb, y, BIN_DETERMINED_PROBIT))
        *l = *u = *h = 0.0;
}

void bin_row(int link, ST_double xb, ST_double y, ST_double *l, ST_double *u, ST_double *h)
{
    if (link == BIN_PROBIT)
        bin_row_probit(xb, y, l, u, h);
    else
        bin_row_logit(xb, y, l, u, h);
}

/* The log likelihood term alone, by the same operations as the functions
 * above (the step search compares these values with theirs, so they must
 * agree to the bit) */
static inline ST_double bin_ll_logit(ST_double xb, ST_double y)
{
    if (bin_determined(xb, y, BIN_DETERMINED_LOGIT))
        return 0.0;
    if (xb >= 0.0)
    {
        const ST_double l1 = log1p(exp(-xb));
        return y != 0.0 ? -l1 : -xb - l1;
    }
    const ST_double l1 = log1p(exp(xb));
    return y != 0.0 ? xb - l1 : -l1;
}

static inline ST_double bin_ll_probit(ST_double xb, ST_double y)
{
    if (bin_determined(xb, y, BIN_DETERMINED_PROBIT))
        return 0.0;
    const ST_double z = y != 0.0 ? xb : -xb;
    if (z < BIN_PROBIT_TAIL)
        return -0.5 * z * z - BIN_LN_SQRT2PI - log(-z) + log(bin_tail_series(z));
    if (z >= 0.0)
        return log1p(-0.5 * erfc(z * BIN_SQRT1_2));
    return log(0.5 * erfc(-z * BIN_SQRT1_2));
}

/* ------------------------------------------------------------------------
 * Blocked sums
 * ------------------------------------------------------------------------ */

/* (s, c) += v with the addition's exact error (Knuth's two-sum) */
static inline void bin_two_sum(ST_double *s, ST_double *c, ST_double v)
{
    const ST_double t = *s + v;
    const ST_double z = t - *s;
    *c += (*s - (t - z)) + (v - z);
    *s = t;
}

/* The parts of a pass: consecutive chunks of BIN_ROWS rows, as many parts
 * as chunks unless their partial sums (stride doubles each) would pass
 * BIN_PART_BYTES. Fixed by N and stride alone. */
static ST_int bin_nparts(ST_int N, size_t stride, ST_int *nchunks)
{
    const ST_int nc = N > 0 ? N / BIN_ROWS + (N % BIN_ROWS != 0) : 1;
    ST_int np = nc;
    while (np > 1 && (size_t)np * stride * sizeof(ST_double) > BIN_PART_BYTES)
        np = (np + 1) / 2;
    *nchunks = nc;
    return np;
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

/* Index of (j, k), j <= k, in a packed upper triangle of order p */
static inline size_t bin_tri(ST_int p, ST_int j, ST_int k)
{
    return (size_t)j * p - (size_t)j * (j - 1) / 2 + (size_t)(k - j);
}

/* ------------------------------------------------------------------------
 * The fused pass (no indicators by level)
 * ------------------------------------------------------------------------ */

static ST_retcode bin_eval_dense(const bin_model *m, const ST_double *beta, ST_double *ll,
                                 ST_double *g, ST_double *A)
{
    const ST_int N = m->N, K = m->K, p = bin_nparam(m);
    const int cons = m->cons, link = m->link;
    const size_t ntri = (size_t)p * (p + 1) / 2;
    /* a part's sums: the log likelihood as (s, c), then g, then A */
    const size_t off_g = 2, off_a = 2 + (g ? (size_t)p : 0);
    const size_t stride = off_a + (A ? ntri : 0);
    ST_int nchunks;
    const ST_int np = bin_nparts(N, stride, &nchunks);
    ST_double *part = (ST_double *)calloc((size_t)np * stride, sizeof(ST_double));
    if (!part)
        return 920;
    const ST_double bcons = cons ? beta[K] : 0.0;
    const ST_double *const *D = m->D;
    const ST_double *y = m->y, *off = m->off, *w = m->w;
    int fail = 0;
    ST_int pp;
#pragma omp parallel for schedule(dynamic, 1) if (np > 1 && (double)N * (p + 1) > BIN_PARALLEL) reduction(| : fail)
    for (pp = 0; pp < np; pp++)
    {
        ST_double *acc = part + (size_t)pp * stride;
        ST_double *buf = (ST_double *)malloc((size_t)4 * BIN_ROWS * sizeof(ST_double));
        if (!buf)
        {
            fail = 1;
            continue;
        }
        ST_double *xb = buf, *s = buf + BIN_ROWS, *h = buf + 2 * BIN_ROWS, *hx = buf + 3 * BIN_ROWS;
        const ST_int c0 = (ST_int)(((long long)pp * nchunks) / np);
        const ST_int c1 = (ST_int)(((long long)(pp + 1) * nchunks) / np);
        for (ST_int c = c0; c < c1; c++)
        {
            const ST_int lo = c * BIN_ROWS;
            const ST_int n = (N - lo < BIN_ROWS) ? N - lo : BIN_ROWS;
            if (n <= 0)
                continue;
            for (ST_int i = 0; i < n; i++)
                xb[i] = (off ? off[lo + i] : 0.0) + bcons;
            for (ST_int j = 0; j < K; j++)
            {
                const ST_double bj = beta[j];
                const ST_double *x = D[j] + lo;
                for (ST_int i = 0; i < n; i++)
                    xb[i] += bj * x[i];
            }
            /* the log likelihood with each addition's error kept (as the
             * quad-precision sum ml takes), the other sums in double */
            ST_double ls = acc[0], lc = acc[1];
            if (!g && !A)
            {
                if (link == BIN_PROBIT)
                    for (ST_int i = 0; i < n; i++)
                        bin_two_sum(&ls, &lc, (w ? w[lo + i] : 1.0) * bin_ll_probit(xb[i], y[lo + i]));
                else
                    for (ST_int i = 0; i < n; i++)
                        bin_two_sum(&ls, &lc, (w ? w[lo + i] : 1.0) * bin_ll_logit(xb[i], y[lo + i]));
                acc[0] = ls;
                acc[1] = lc;
                continue;
            }
            if (link == BIN_PROBIT)
            {
                for (ST_int i = 0; i < n; i++)
                {
                    ST_double l, u, hh;
                    bin_row_probit(xb[i], y[lo + i], &l, &u, &hh);
                    const ST_double wi = w ? w[lo + i] : 1.0;
                    bin_two_sum(&ls, &lc, wi * l);
                    s[i] = wi * u;
                    h[i] = wi * hh;
                }
            }
            else
            {
                for (ST_int i = 0; i < n; i++)
                {
                    ST_double l, u, hh;
                    bin_row_logit(xb[i], y[lo + i], &l, &u, &hh);
                    const ST_double wi = w ? w[lo + i] : 1.0;
                    bin_two_sum(&ls, &lc, wi * l);
                    s[i] = wi * u;
                    h[i] = wi * hh;
                }
            }
            acc[0] = ls;
            acc[1] = lc;
            if (g)
            {
                for (ST_int j = 0; j < K; j++)
                {
                    const ST_double *x = D[j] + lo;
                    ST_double t = 0.0;
                    for (ST_int i = 0; i < n; i++)
                        t += s[i] * x[i];
                    acc[off_g + j] += t;
                }
                if (cons)
                {
                    ST_double t = 0.0;
                    for (ST_int i = 0; i < n; i++)
                        t += s[i];
                    acc[off_g + K] += t;
                }
            }
            if (A)
            {
                ST_double *a = acc + off_a;
                for (ST_int j = 0; j < K; j++)
                {
                    const ST_double *xj = D[j] + lo;
                    for (ST_int i = 0; i < n; i++)
                        hx[i] = h[i] * xj[i];
                    for (ST_int k = j; k < K; k++)
                    {
                        const ST_double *xk = D[k] + lo;
                        ST_double t = 0.0;
                        for (ST_int i = 0; i < n; i++)
                            t += hx[i] * xk[i];
                        a[bin_tri(p, j, k)] += t;
                    }
                    if (cons)
                    {
                        ST_double t = 0.0;
                        for (ST_int i = 0; i < n; i++)
                            t += hx[i];
                        a[bin_tri(p, j, K)] += t;
                    }
                }
                if (cons)
                {
                    ST_double t = 0.0;
                    for (ST_int i = 0; i < n; i++)
                        t += h[i];
                    a[bin_tri(p, K, K)] += t;
                }
            }
        }
        free(buf);
    }
    if (fail)
    {
        free(part);
        return 920;
    }
    ST_double *tot = (ST_double *)malloc(stride * sizeof(ST_double));
    if (!tot)
    {
        free(part);
        return 920;
    }
    bin_combine(part, np, stride, tot);
    {
        dd_real t = {0.0, 0.0};
        for (ST_int k = 0; k < np; k++)
            t = dd_add_d(dd_add_d(t, part[(size_t)k * stride]), part[(size_t)k * stride + 1]);
        *ll = t.hi + t.lo;
    }
    if (g)
        memcpy(g, tot + off_g, (size_t)p * sizeof(ST_double));
    if (A)
        for (ST_int j = 0; j < p; j++)
            for (ST_int k = j; k < p; k++)
            {
                const ST_double v = tot[off_a + bin_tri(p, j, k)];
                A[(size_t)j * p + k] = v;
                A[(size_t)k * p + j] = v;
            }
    free(tot);
    free(part);
    return 0;
}

/* ------------------------------------------------------------------------
 * Designs with indicators by level
 * ------------------------------------------------------------------------ */

ST_retcode bin_xb(const bin_model *m, const ST_double *beta, ST_double *xb)
{
    const creg_layout *lay = m->lay;
    const ST_int N = m->N, K = m->K, nf = lay->nf;
    ST_double **coef = (ST_double **)calloc((size_t)(nf > 0 ? nf : 1), sizeof(ST_double *));
    ST_int *dk = (ST_int *)malloc((size_t)(K > 0 ? K : 1) * sizeof(ST_int));
    if (!coef || !dk)
    {
        free(coef);
        free(dk);
        return 920;
    }
    ST_retcode rc = 0;
    for (ST_int f = 0; f < nf; f++)
    {
        coef[f] = (ST_double *)calloc((size_t)lay->L[f], sizeof(ST_double));
        if (!coef[f])
            rc = 920;
    }
    /* each dense column's term, in D's order */
    ST_int nd = 0;
    for (ST_int k = 0; k < K && !rc; k++)
    {
        if (lay->dpos[k] >= 0)
            dk[lay->dpos[k]] = k, nd++;
        else
            coef[lay->fidx[k]][lay->lev[k]] += beta[k];
    }
    if (!rc)
    {
        const ST_double bcons = m->cons ? beta[K] : 0.0;
        const ST_int nb = N > 0 ? N / BIN_ROWS + (N % BIN_ROWS != 0) : 0;
        ST_int b;
#pragma omp parallel for schedule(static) if ((double)N * (nd + nf + 1) > BIN_PARALLEL)
        for (b = 0; b < nb; b++)
        {
            const ST_int lo = b * BIN_ROWS;
            const ST_int n = (N - lo < BIN_ROWS) ? N - lo : BIN_ROWS;
            ST_double *r = xb + lo;
            for (ST_int i = 0; i < n; i++)
                r[i] = (m->off ? m->off[lo + i] : 0.0) + bcons;
            for (ST_int d = 0; d < nd; d++)
            {
                const ST_double bj = beta[dk[d]];
                const ST_double *x = m->D[d] + lo;
                for (ST_int i = 0; i < n; i++)
                    r[i] += bj * x[i];
            }
            for (ST_int f = 0; f < nf; f++)
            {
                const ST_double *fv = lay->fv[f] + lo;
                const ST_double *cf = coef[f];
                for (ST_int i = 0; i < n; i++)
                    r[i] += cf[(ST_int)fv[i]];
            }
        }
    }
    for (ST_int f = 0; f < nf; f++)
        free(coef[f]);
    free(coef);
    free(dk);
    return rc;
}

/* sum_i a_i x_i (x NULL: one) over fixed blocks, added in order */
static ST_double bin_blocked_dot(const ST_double *a, const ST_double *x, ST_int N)
{
    const ST_int nb = N > 0 ? N / (16 * BIN_ROWS) + (N % (16 * BIN_ROWS) != 0) : 0;
    if (nb <= 0)
        return 0.0;
    ST_double *part = (ST_double *)malloc((size_t)nb * sizeof(ST_double));
    if (!part)
    {
        /* the same sum, serially */
        dd_real s = {0.0, 0.0};
        for (ST_int b = 0; b < nb; b++)
        {
            const ST_int lo = b * 16 * BIN_ROWS;
            const ST_int hi = (N - lo < 16 * BIN_ROWS) ? N : lo + 16 * BIN_ROWS;
            ST_double t = 0.0;
            for (ST_int i = lo; i < hi; i++)
                t += x ? a[i] * x[i] : a[i];
            s = dd_add_d(s, t);
        }
        return s.hi + s.lo;
    }
    ST_int b;
#pragma omp parallel for schedule(static) if ((double)N > BIN_PARALLEL)
    for (b = 0; b < nb; b++)
    {
        const ST_int lo = b * 16 * BIN_ROWS;
        const ST_int hi = (N - lo < 16 * BIN_ROWS) ? N : lo + 16 * BIN_ROWS;
        ST_double t = 0.0;
        if (x)
            for (ST_int i = lo; i < hi; i++)
                t += a[i] * x[i];
        else
            for (ST_int i = lo; i < hi; i++)
                t += a[i];
        part[b] = t;
    }
    dd_real s = {0.0, 0.0};
    for (b = 0; b < nb; b++)
        s = dd_add_d(s, part[b]);
    free(part);
    return s.hi + s.lo;
}

static ST_retcode bin_eval_struct(const bin_model *m, const ST_double *beta, ST_double *ll,
                                  ST_double *g, ST_double *A)
{
    const creg_layout *lay = m->lay;
    const ST_int N = m->N, K = m->K;
    const int link = m->link;
    ST_double *xb = (ST_double *)malloc((size_t)(N > 0 ? N : 1) * sizeof(ST_double));
    ST_double *s = (ST_double *)malloc((size_t)(N > 0 ? N : 1) * sizeof(ST_double));
    ST_double *h = (ST_double *)malloc((size_t)(N > 0 ? N : 1) * sizeof(ST_double));
    const ST_int nb = N > 0 ? N / BIN_ROWS + (N % BIN_ROWS != 0) : 0;
    ST_double *lpart = (ST_double *)calloc((size_t)(nb > 0 ? 2 * nb : 2), sizeof(ST_double));
    ST_retcode rc = 0;
    if (!xb || !s || !h || !lpart)
    {
        rc = 920;
        goto done;
    }
    if ((rc = bin_xb(m, beta, xb)))
        goto done;
    ST_int b;
#pragma omp parallel for schedule(static) if ((double)N * 4 > BIN_PARALLEL)
    for (b = 0; b < nb; b++)
    {
        const ST_int lo = b * BIN_ROWS;
        const ST_int hi = (N - lo < BIN_ROWS) ? N : lo + BIN_ROWS;
        ST_double ls = 0.0, lc = 0.0;
        if (!g && !A)
        {
            for (ST_int i = lo; i < hi; i++)
            {
                const ST_double l = link == BIN_PROBIT ? bin_ll_probit(xb[i], m->y[i])
                                                       : bin_ll_logit(xb[i], m->y[i]);
                bin_two_sum(&ls, &lc, (m->w ? m->w[i] : 1.0) * l);
            }
        }
        else
            for (ST_int i = lo; i < hi; i++)
            {
                ST_double l, u, hh;
                bin_row(link, xb[i], m->y[i], &l, &u, &hh);
                const ST_double wi = m->w ? m->w[i] : 1.0;
                bin_two_sum(&ls, &lc, wi * l);
                s[i] = wi * u;
                h[i] = wi * hh;
            }
        lpart[2 * b] = ls;
        lpart[2 * b + 1] = lc;
    }
    {
        dd_real t = {0.0, 0.0};
        for (b = 0; b < nb; b++)
            t = dd_add_d(dd_add_d(t, lpart[2 * b]), lpart[2 * b + 1]);
        *ll = t.hi + t.lo;
    }
    if (g)
    {
        /* the dense columns by dot products, the indicators by level */
        for (ST_int k = 0; k < K; k++)
            if (lay->dpos[k] >= 0)
                g[k] = bin_blocked_dot(s, m->D[lay->dpos[k]], N);
        for (ST_int f = 0; f < lay->nf && !rc; f++)
        {
            ST_double *T = (ST_double *)malloc((size_t)lay->L[f] * sizeof(ST_double));
            if (!T)
            {
                rc = 920;
                break;
            }
            rc = creg_factor_sums(lay->fv[f], lay->L[f], NULL, 0, s, N, T, NULL);
            for (ST_int k = 0; k < K && !rc; k++)
                if (lay->fidx[k] == f)
                    g[k] = T[lay->lev[k]];
            free(T);
        }
        if (rc)
            goto done;
        if (m->cons)
            g[K] = bin_blocked_dot(s, NULL, N);
    }
    if (A)
        rc = creg_struct_cross(lay, m->D, N, h, NULL, m->cons, 0, A);
done:
    free(xb);
    free(s);
    free(h);
    free(lpart);
    return rc;
}

ST_retcode bin_eval(const bin_model *m, const ST_double *beta, ST_double *ll, ST_double *g,
                    ST_double *A)
{
    if (m->lay && m->lay->nf > 0)
        return bin_eval_struct(m, beta, ll, g, A);
    return bin_eval_dense(m, beta, ll, g, A);
}

/* ------------------------------------------------------------------------
 * Newton-Raphson
 * ------------------------------------------------------------------------ */

ST_retcode bin_spd_inverse(const ST_double *A, ST_int p, ST_double *inv, ST_double *min_ratio)
{
    *min_ratio = 0.0;
    if (p <= 0)
    {
        *min_ratio = 1.0;
        return 0;
    }
    long double *L = (long double *)calloc((size_t)p * p, sizeof(long double));
    long double *Li = (long double *)calloc((size_t)p * p, sizeof(long double));
    if (!L || !Li)
    {
        free(L);
        free(Li);
        return 920;
    }
    ST_double ratio = 1.0;
    int ok = 1;
    /* L L' = A, L lower triangular (L[i + j p] row i, column j) */
    for (ST_int j = 0; j < p && ok; j++)
    {
        long double d = A[(size_t)j * p + j];
        for (ST_int k = 0; k < j; k++)
            d -= L[j + (size_t)k * p] * L[j + (size_t)k * p];
        const ST_double a = A[(size_t)j * p + j];
        if (!(a > 0.0) || !(d > 0.0L) || !isfinite(a))
        {
            ok = 0;
            break;
        }
        const ST_double r = (ST_double)(d / a);
        if (r < ratio)
            ratio = r;
        const long double ljj = sqrtl(d);
        L[j + (size_t)j * p] = ljj;
        for (ST_int i = j + 1; i < p; i++)
        {
            long double s = A[(size_t)j * p + i];
            for (ST_int k = 0; k < j; k++)
                s -= L[i + (size_t)k * p] * L[j + (size_t)k * p];
            L[i + (size_t)j * p] = s / ljj;
        }
    }
    if (!ok)
    {
        free(L);
        free(Li);
        return 0;
    }
    /* L^-1, then inv = L^-T L^-1 */
    for (ST_int j = 0; j < p; j++)
    {
        Li[j + (size_t)j * p] = 1.0L / L[j + (size_t)j * p];
        for (ST_int i = j + 1; i < p; i++)
        {
            long double s = 0.0L;
            for (ST_int k = j; k < i; k++)
                s += L[i + (size_t)k * p] * Li[k + (size_t)j * p];
            Li[i + (size_t)j * p] = -s / L[i + (size_t)i * p];
        }
    }
    for (ST_int j = 0; j < p; j++)
        for (ST_int i = j; i < p; i++)
        {
            long double s = 0.0L;
            for (ST_int k = i; k < p; k++)
                s += Li[k + (size_t)i * p] * Li[k + (size_t)j * p];
            inv[(size_t)j * p + i] = (ST_double)s;
            inv[(size_t)i * p + j] = (ST_double)s;
        }
    *min_ratio = ratio;
    free(L);
    free(Li);
    return 0;
}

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

/* The log likelihood alone at beta */
static ST_retcode bin_ll(const bin_model *m, const ST_double *beta, ST_double *f)
{
    return bin_eval(m, beta, f, NULL, NULL);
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
    ST_double *Ainv = (ST_double *)malloc(pn * pn * sizeof(ST_double));
    ST_double *d = (ST_double *)malloc(pn * sizeof(ST_double));
    ST_double *ba = (ST_double *)malloc(pn * sizeof(ST_double));
    if (!bprev || !Ainv || !d || !ba)
    {
        free(bprev);
        free(Ainv);
        free(d);
        free(ba);
        return 920;
    }
    ST_retcode rc = 0;
    ST_double f = 0.0, fprev = 0.0;
    if ((rc = bin_eval(m, beta, &f, g, A)))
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
        int have_inv = 0;
        if (k >= 1)
        {
            const int crit =
                bin_mreldif(beta, bprev, p) <= o->tol || fabs(f - fprev) / (fabs(fprev) + 1.0) <= o->ltol;
            if (crit)
            {
                if (!o->use_nrtol)
                {
                    r->converged = 1;
                    break;
                }
                ST_double ratio;
                if ((rc = bin_spd_inverse(A, p, Ainv, &ratio)))
                    goto done;
                if (!(ratio >= BIN_CONCAVE_TOL))
                {
                    r->status = BIN_NR_NOTCONCAVE;
                    break;
                }
                have_inv = 1;
                long double q = 0.0L;
                for (ST_int i = 0; i < p; i++)
                    for (ST_int j = 0; j < p; j++)
                        q += (long double)g[i] * Ainv[(size_t)j * p + i] * g[j];
                if ((ST_double)q < o->nrtol)
                {
                    r->converged = 1;
                    break;
                }
            }
        }
        if (k >= o->maxiter)
            break;
        if (!have_inv)
        {
            ST_double ratio;
            if ((rc = bin_spd_inverse(A, p, Ainv, &ratio)))
                goto done;
            if (!(ratio >= BIN_CONCAVE_TOL))
            {
                r->status = BIN_NR_NOTCONCAVE;
                break;
            }
        }
        /* the Newton direction */
        memcpy(bprev, beta, (size_t)p * sizeof(ST_double));
        fprev = f;
        for (ST_int i = 0; i < p; i++)
        {
            long double s = 0.0L;
            for (ST_int j = 0; j < p; j++)
                s += (long double)Ainv[(size_t)j * p + i] * g[j];
            d[i] = (ST_double)s;
        }
        /* the full step; when it lowers the likelihood (or leaves it not
         * finite), halve it until it does not, at most BIN_MAXHALF times
         * (then no step); otherwise step on by 1/8, 1/4, 1/2, ... of it
         * while the likelihood rises, keeping the last point that raised
         * it (ml's search) */
        for (ST_int i = 0; i < p; i++)
            beta[i] = bprev[i] + d[i];
        ST_double f1;
        if ((rc = bin_ll(m, beta, &f1)))
            goto done;
        int kback = 0;
        const ST_double low = fprev - BIN_RISE * fabs(fprev);
        if (!isfinite(f1) || f1 < low)
        {
            ST_int istep = 1;
            while (istep <= BIN_MAXHALF && (!isfinite(f1) || f1 < low))
            {
                for (ST_int i = 0; i < p; i++)
                    beta[i] = (beta[i] + bprev[i]) / 2.0;
                if ((rc = bin_ll(m, beta, &f1)))
                    goto done;
                istep++;
            }
            if (istep > BIN_MAXHALF)
                memcpy(beta, bprev, (size_t)p * sizeof(ST_double));
            kback = istep - 1;
        }
        else
        {
            for (ST_int i = 0; i < p; i++)
                d[i] *= 0.125;
            ST_double fa;
            do
            {
                fa = f1;
                memcpy(ba, beta, (size_t)p * sizeof(ST_double));
                for (ST_int i = 0; i < p; i++)
                    beta[i] = ba[i] + d[i];
                if ((rc = bin_ll(m, beta, &f1)))
                    goto done;
                for (ST_int i = 0; i < p; i++)
                    d[i] *= 2.0;
            } while (isfinite(f1) && f1 > fa + BIN_RISE * fabs(fa));
            memcpy(beta, ba, (size_t)p * sizeof(ST_double));
        }
        if ((rc = bin_eval(m, beta, &f, g, A)))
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
done:
    free(bprev);
    free(Ainv);
    free(d);
    free(ba);
    return rc;
}

ST_retcode bin_scores(const bin_model *m, const ST_double *beta, ST_double *u, ST_double *n_cdf,
                      ST_double *n_cds, int fweights)
{
    const ST_int N = m->N;
    ST_double *xb = (ST_double *)malloc((size_t)(N > 0 ? N : 1) * sizeof(ST_double));
    if (!xb)
        return 920;
    ST_retcode rc;
    if (m->lay && m->lay->nf > 0)
        rc = bin_xb(m, beta, xb);
    else
    {
        /* the dense linear predictor, row blocks in parallel */
        const ST_int nb = N > 0 ? N / BIN_ROWS + (N % BIN_ROWS != 0) : 0;
        const ST_double bcons = m->cons ? beta[m->K] : 0.0;
        ST_int b;
#pragma omp parallel for schedule(static) if ((double)N * (m->K + 1) > BIN_PARALLEL)
        for (b = 0; b < nb; b++)
        {
            const ST_int lo = b * BIN_ROWS;
            const ST_int n = (N - lo < BIN_ROWS) ? N - lo : BIN_ROWS;
            ST_double *r = xb + lo;
            for (ST_int i = 0; i < n; i++)
                r[i] = (m->off ? m->off[lo + i] : 0.0) + bcons;
            for (ST_int j = 0; j < m->K; j++)
            {
                const ST_double bj = beta[j];
                const ST_double *x = m->D[j] + lo;
                for (ST_int i = 0; i < n; i++)
                    r[i] += bj * x[i];
            }
        }
        rc = 0;
    }
    if (rc)
    {
        free(xb);
        return rc;
    }
    const ST_double T = m->link == BIN_PROBIT ? BIN_DETERMINED_PROBIT : BIN_DETERMINED_LOGIT;
    ST_double cdf = 0.0, cds = 0.0;
    ST_int i;
#pragma omp parallel for schedule(static) if ((double)N * 4 > BIN_PARALLEL) reduction(+ : cdf, cds)
    for (i = 0; i < N; i++)
    {
        ST_double l, uu, hh;
        bin_row(m->link, xb[i], m->y[i], &l, &uu, &hh);
        if (u)
            u[i] = uu;
        const ST_double c = (fweights && m->w) ? m->w[i] : 1.0;
        if (m->y[i] == 0.0 && xb[i] < -T)
            cdf += c;
        else if (m->y[i] != 0.0 && xb[i] > T)
            cds += c;
    }
    *n_cdf = cdf;
    *n_cds = cds;
    free(xb);
    return 0;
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

static void bin_term_range(const bin_terms *t, ST_int k, const ST_double *y,
                           const unsigned char *active, ST_int N, bin_range *out)
{
    ST_double m0 = DBL_MAX, M0 = -DBL_MAX, m1 = DBL_MAX, M1 = -DBL_MAX;
    ST_int i;
#pragma omp parallel for schedule(static) if ((double)N > BIN_PARALLEL) \
    reduction(min : m0, m1) reduction(max : M0, M1)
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
#pragma omp parallel for schedule(static) if ((double)N > BIN_PARALLEL) reduction(| : bad) reduction(max : mx)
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
    for (i = 0; i < N; i++)
    {
        if (!active[i])
            continue;
        const int s = y[i] != 0.0;
        cnt[2 * (size_t)(ST_int)x[i] + s] += 1.0;
        if (s)
            n1 += 1.0;
        else
            n0 += 1.0;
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
static ST_retcode bin_dense_ranges(const bin_terms *t, const ST_int *ks, ST_int n, const ST_double *y,
                                   const unsigned char *active, ST_int N, bin_range *out)
{
    const ST_int blk = 8 * BIN_ROWS;
    const ST_int nb = N > 0 ? N / blk + (N % blk != 0) : 0;
    bin_range *part = (bin_range *)malloc((size_t)(nb > 0 ? nb : 1) * (size_t)n * sizeof(bin_range));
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
        /* every candidate's ranges on the active rows: the plain terms
         * together in one pass, the indicators of a factor together from
         * its counts by level, any other by rows */
        memset(done, 0, (size_t)K);
        {
            ST_int nd = 0;
            for (ST_int k = 0; k < K; k++)
                if (cand[k] && t->level[k] < 0)
                    grp[nd++] = k;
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
 * Collinearity
 * ------------------------------------------------------------------------ */

ST_retcode bin_means(const bin_terms *t, const ST_double *w, ST_int N, ST_double *mns)
{
    const ST_int K = t->K;
    if (K <= 0)
        return 0;
    ST_double W = (ST_double)N;
    if (w)
    {
        const ST_double *wc[1] = {w};
        ST_retcode rc = creg_column_sums(wc, NULL, 1, NULL, N, NULL, 1, &W);
        if (rc)
            return rc;
    }
    ST_retcode rc = creg_column_sums(t->x, t->level, K, w, N, NULL, 1, mns);
    if (rc)
        return rc;
    for (ST_int k = 0; k < K; k++)
        mns[k] = W > 0 ? mns[k] / W : 0.0;
    return 0;
}

ST_retcode bin_collinear(const bin_terms *t, const unsigned char *skip, const ST_double *w, ST_int N,
                         int cons, unsigned char *omitted, int *gray)
{
    const ST_int K = t->K;
    *gray = 0;
    ST_int n = 0;
    for (ST_int k = 0; k < K; k++)
        n += !(skip && skip[k]);
    if (n == 0)
        return 0;
    ST_int *ix = (ST_int *)malloc((size_t)n * sizeof(ST_int));
    const ST_double **cols = (const ST_double **)malloc((size_t)n * sizeof(ST_double *));
    ST_double *lev = (ST_double *)malloc((size_t)n * sizeof(ST_double));
    ST_double *mean = (ST_double *)calloc((size_t)n, sizeof(ST_double));
    ST_double *S = (ST_double *)malloc((size_t)n * n * sizeof(ST_double));
    ST_double *raw = (ST_double *)malloc((size_t)n * sizeof(ST_double));
    ST_double **cen = (ST_double **)calloc((size_t)n, sizeof(ST_double *));
    const ST_double **D = (const ST_double **)malloc((size_t)n * sizeof(ST_double *));
    creg_layout lay;
    memset(&lay, 0, sizeof(lay));
    ST_retcode rc = 0;
    if (!ix || !cols || !lev || !mean || !S || !raw || !cen || !D)
    {
        rc = 920;
        goto done;
    }
    n = 0;
    for (ST_int k = 0; k < K; k++)
        if (!(skip && skip[k]))
        {
            ix[n] = k;
            cols[n] = t->x[k];
            lev[n] = t->level[k];
            n++;
        }
    ST_double W = (ST_double)N;
    if (w)
    {
        const ST_double *wc[1] = {w};
        if ((rc = creg_column_sums(wc, NULL, 1, NULL, N, NULL, 1, &W)))
            goto done;
    }
    if (cons)
    {
        if ((rc = creg_column_sums(cols, lev, n, w, N, NULL, 1, mean)))
            goto done;
        for (ST_int j = 0; j < n; j++)
            mean[j] = W > 0 ? mean[j] / W : 0.0;
    }
    /* the indicators by level when there are enough of them, the other
     * columns centered (copies) */
    const int st = creg_layout_init(&lay, cols, lev, n, N, 3);
    if (st < 0)
    {
        rc = 920;
        goto done;
    }
    ST_int nd = 0;
    for (ST_int j = 0; j < n; j++)
    {
        const int dense = st == 1 ? lay.dpos[j] >= 0 : 1;
        if (!dense)
            continue;
        ST_double *c = (ST_double *)malloc((size_t)(N > 0 ? N : 1) * sizeof(ST_double));
        if (!c)
        {
            rc = 920;
            goto done;
        }
        cen[j] = c;
        const ST_double *x = cols[j];
        const ST_double lj = lev[j], mj = mean[j];
        ST_int i;
#pragma omp parallel for schedule(static) if ((double)N > BIN_PARALLEL)
        for (i = 0; i < N; i++)
            c[i] = (lj >= 0 ? (x[i] == lj ? 1.0 : 0.0) : x[i]) - mj;
        D[nd++] = c;
    }
    /* the fast arrangement of the compensated sums (cregress_cross.h): an
     * error of some 1e-15 of each element's scale, far inside the gray zone
     * that leaves a pivot near the bound to Stata */
    if (st == 1)
        rc = creg_struct_cross(&lay, D, N, w, cons ? mean : NULL, 0, 0, S);
    else
        rc = creg_cross_cols(D, w, N, n, 0, S);
    if (rc)
        goto done;
    /* each term's raw weighted sum of squares: about the mean plus W m^2 */
    for (ST_int j = 0; j < n; j++)
    {
        const ST_double c = S[(size_t)j * n + j];
        raw[j] = cons ? c + W * mean[j] * mean[j] : c;
    }
    /* the sweep in order */
    for (ST_int pv = 0; pv < n; pv++)
    {
        const ST_double d = S[(size_t)pv * n + pv];
        const ST_double bound = BIN_COLL_TOL * raw[pv];
        if (raw[pv] > 0.0 && d > 0.0)
        {
            const ST_double r = d / bound;
            if (r >= 1.0 / BIN_COLL_GRAY && r <= BIN_COLL_GRAY)
                *gray = 1;
        }
        if (!(raw[pv] > 0.0) || !(d > bound))
        {
            omitted[ix[pv]] = 1;
            continue;
        }
        const ST_double inv = 1.0 / d;
        for (ST_int i = 0; i < n; i++)
        {
            if (i == pv)
                continue;
            const ST_double sip = S[(size_t)pv * n + i] * inv;
            if (sip == 0.0)
                continue;
            for (ST_int j = i; j < n; j++)
            {
                if (j == pv)
                    continue;
                S[(size_t)j * n + i] -= sip * S[(size_t)j * n + pv];
                S[(size_t)i * n + j] = S[(size_t)j * n + i];
            }
        }
        /* the pivot row and column no longer enter later pivots */
        for (ST_int i = 0; i < n; i++)
        {
            S[(size_t)pv * n + i] = 0.0;
            S[(size_t)i * n + pv] = 0.0;
        }
    }
done:
    if (cen)
        for (ST_int j = 0; j < n; j++)
            free(cen[j]);
    free(cen);
    free(D);
    creg_layout_free(&lay);
    free(ix);
    free(cols);
    free(lev);
    free(mean);
    free(S);
    free(raw);
    return rc;
}
