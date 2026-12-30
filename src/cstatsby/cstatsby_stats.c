/*
 * cstatsby_stats.c
 *
 * The results of count, summarize and regress on one sample of rows, as the
 * commands return them. A sample is the rows of one group (or the whole
 * sample); one thread computes it, in row order, so a result does not
 * depend on the number of threads.
 *
 * count      r(N): the rows of the sample.
 *
 * summarize  The rows with a nonmissing value (and a positive weight). With
 *            W the sum of their weights (their number n unweighted) and
 *            m_k = sum(w (x - mean)^k), every sum in double-double, as
 *            summarize forms them in quad precision (with ordinary sums the
 *            skewness of values near 1e9 differs from summarize's in the
 *            fifth digit):
 *              r(N)       n; with fweights W
 *              r(sum_w)   W
 *              r(mean)    sum(w x) / W
 *              r(sum)     sum(w x)
 *              r(Var)     m_2 / (n - 1) unweighted, m_2 / W * n / (n - 1)
 *                         with aweights, m_2 / (W - 1) with fweights and
 *                         iweights; missing for one observation (fweights:
 *                         W = 1); r(sd) its root, missing when negative
 *                         (iweights summing to less than one)
 *              r(skewness), r(kurtosis)  (m_3 / W) / (m_2 / W)^1.5 and
 *                         (m_4 / W) / (m_2 / W)^2, missing when m_2 is 0
 *              r(p#)      percentiles (cstatsby_impl.c)
 *            Without a nonmissing value summarize returns only r(N),
 *            r(sum_w) and r(sum), all zero. meanonly returns r(N), r(sum_w),
 *            r(sum), r(mean), r(min) and r(max).
 *
 * mean       The means of the variables over the rows where none is
 *            missing (and the fweight is positive), with
 *            _se = sqrt(sum(w (x - mean)^2) / (N - 1) / N), N the number of
 *            those rows or the sum of their fweights, sums in double-double;
 *            e(N) N, e(df_r) N - 1. Without a row mean fails (r(2000)); a
 *            single one (N = 1) goes to Stata.
 *
 * regress    Least squares with a constant (or without, nocons), with
 *            regress's weights: aweights scaled to sum to n, fweights and
 *            iweights as they are (a negative aweight or fweight leaves its
 *            observation out). The fit follows cregress: weighted means
 *            and the centred cross products of [y, X], compensated (each
 *            product with its exact error), the sweep inverse of the
 *            regressors' block (ctools_invsym_sweep_work), coefficients,
 *            then the residuals in a second pass for the residual sum of
 *            squares. e(N) is n, the sum of fweights, or the truncated sum
 *            of iweights; e(df_r) counts N less the coefficients.
 *
 *            A sample the plugin cannot vouch for goes to Stata
 *            (CSB_STATA): fewer observations than coefficients plus one,
 *            a regressor without variation, a regressor whose variance
 *            inflation reaches CSB_VIF_MAX (regress omits a regressor whose
 *            sweep pivot falls below 1e-9 of its diagonal; the inflation
 *            bounds the inverse of every pivot, so below 1e6 the plugin and
 *            regress keep the same regressors with a factor of 1,000 to
 *            spare, and the coefficients keep about nine digits), no
 *            variation of y, or a residual sum of squares within
 *            CSB_RSS_MARGIN of zero (regress sets one below about 1e-14 of
 *            the total to zero). A sample without observations fails
 *            (regress: r(2000)).
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "cstatsby_internal.h"
#include "ctools_invsym.h"
#include "ctools_ols.h"

#define CSB_VIF_MAX 1e6
#define CSB_RSS_MARGIN 1e-9
#define CSB_LN2PI 1.8378770664093454836

const int csb_pct[CSB_NPCT] = {1, 5, 10, 25, 50, 75, 90, 95, 99};

int csb_pct_slot(int pct)
{
    for (int k = 0; k < CSB_NPCT; k++)
        if (csb_pct[k] == pct)
            return k;
    return -1;
}

int csb_scratch_init(csb_scratch *s, const csb_job *job)
{
    memset(s, 0, sizeof(*s));
    if (job->kind != CSB_KIND_REGRESS)
        return 0;
    size_t m = job->K + 2;
    /* S, Sxx, its workspace and inverse, the inverse with the constant,
     * then vectors */
    s->small = malloc((6 * m * m + 8 * m) * sizeof(double));
    return s->small ? 0 : -1;
}

void csb_scratch_free(csb_scratch *s)
{
    free(s->small);
    free(s->buf);
    memset(s, 0, sizeof(*s));
}

/* A number as Stata stores it: missing when not finite */
static inline double csb_storable(double v)
{
    return v < SV_missval && v > -1.7976931348623157e308 ? v : SV_missval;
}

/* (s, c) += a * b, the product with its exact error (as kahan_dot) */
static inline void csb_acc(double *s, double *c, double a, double b)
{
    dd_real p = two_prod(a, b);
    dd_real t = two_sum(*s, p.hi);
    *s = t.hi;
    *c += t.lo + p.lo;
}

static void csb_fill_missing(const csb_job *job, double *out)
{
    for (size_t t = 0; t < job->nitems; t++)
        out[t] = SV_missval;
}

/* ===========================================================================
   count
   =========================================================================== */

static int csb_count(const csb_job *job, size_t n, double *out)
{
    for (size_t t = 0; t < job->nitems; t++)
        out[t] = job->items[t].code == CSB_ITEM_R_N ? (double)n : SV_missval;
    return CSB_DONE;
}

/* ===========================================================================
   summarize
   =========================================================================== */

static inline double csb_dd(dd_real a)
{
    return a.hi + a.lo;
}

static int csb_summarize(const csb_job *job, const perm_idx_t *rows, size_t n, double *out)
{
    const double missval = SV_missval;
    const double *x = job->y, *w = job->w;
    size_t cnt = 0;
    dd_real sw = {0.0, 0.0}, swx = {0.0, 0.0};
    double lo = HUGE_VAL, hi = -HUGE_VAL;
    for (size_t k = 0; k < n; k++)
    {
        size_t i = rows ? rows[k] : k;
        double v = x[i];
        if (!(v < missval))
            continue;
        cnt++;
        if (w)
        {
            sw = dd_add_d(sw, w[i]);
            swx = dd_add_d(swx, w[i] * v);
        }
        else
            swx = dd_add_d(swx, v);
        if (v < lo)
            lo = v;
        if (v > hi)
            hi = v;
    }
    const double W = w ? csb_dd(sw) : (double)cnt;
    const double sum = csb_dd(swx);

    double N = job->wtype == CSB_W_FW ? W : (double)cnt;
    double mean = SV_missval, var = SV_missval, sd = SV_missval;
    double skew = SV_missval, kurt = SV_missval;
    int spread = 0, moments = 0;
    for (size_t t = 0; t < job->nitems; t++)
    {
        csb_item_code c = job->items[t].code;
        spread |= c == CSB_ITEM_R_VAR || c == CSB_ITEM_R_SD;
        moments |= c == CSB_ITEM_R_SKEWNESS || c == CSB_ITEM_R_KURTOSIS;
    }
    if (cnt)
    {
        mean = sum / W;
        if ((spread || moments) && !job->meanonly)
        {
            dd_real a2 = {0.0, 0.0}, a3 = {0.0, 0.0}, a4 = {0.0, 0.0};
            for (size_t k = 0; k < n; k++)
            {
                size_t i = rows ? rows[k] : k;
                double v = x[i];
                if (!(v < missval))
                    continue;
                double d = v - mean, d2 = d * d;
                double wi = w ? w[i] : 1.0;
                a2 = dd_add_d(a2, w ? wi * d2 : d2);
                if (moments)
                {
                    double d3 = d2 * d, d4 = d2 * d2;
                    a3 = dd_add_d(a3, w ? wi * d3 : d3);
                    a4 = dd_add_d(a4, w ? wi * d4 : d4);
                }
            }
            /* one observation: no spread, whatever the rounding of
             * (w x) / w */
            const double m2 = cnt > 1 ? csb_dd(a2) : 0.0;
            /* summarize leaves the variance missing for one observation
             * (with fweights, a total weight of one) */
            if (job->wtype == CSB_W_NONE)
                var = cnt > 1 ? m2 / (double)(cnt - 1) : missval;
            else if (job->wtype == CSB_W_AW)
                var = cnt > 1 ? m2 / W * ((double)cnt / (double)(cnt - 1)) : missval;
            else if (job->wtype == CSB_W_IW && cnt == 1)
                var = missval;
            else
                var = W != 1.0 ? m2 / (W - 1.0) : missval;
            var = csb_storable(var);
            sd = var < missval && var >= 0 ? sqrt(var) : missval;
            if (moments && job->detail)
            {
                double v2 = m2 / W;
                if (v2 > 0 && cnt > 1)
                {
                    skew = csb_storable((csb_dd(a3) / W) / pow(v2, 1.5));
                    kurt = csb_storable((csb_dd(a4) / W) / (v2 * v2));
                }
            }
        }
    }

    for (size_t t = 0; t < job->nitems; t++)
    {
        double v = missval;
        switch (job->items[t].code)
        {
        case CSB_ITEM_R_N:
            v = N;
            break;
        case CSB_ITEM_R_SUM_W:
            v = W;
            break;
        case CSB_ITEM_R_SUM:
            v = sum;
            break;
        case CSB_ITEM_R_MEAN:
            v = mean;
            break;
        case CSB_ITEM_R_MIN:
            v = cnt ? lo : missval;
            break;
        case CSB_ITEM_R_MAX:
            v = cnt ? hi : missval;
            break;
        case CSB_ITEM_R_VAR:
            v = job->meanonly ? missval : var;
            break;
        case CSB_ITEM_R_SD:
            v = job->meanonly ? missval : sd;
            break;
        case CSB_ITEM_R_SKEWNESS:
            v = job->detail ? skew : missval;
            break;
        case CSB_ITEM_R_KURTOSIS:
            v = job->detail ? kurt : missval;
            break;
        default:
            break; /* percentiles are filled by the caller */
        }
        out[t] = csb_storable(v);
    }
    return CSB_DONE;
}

/* ===========================================================================
   regress
   ===========================================================================

   Three passes over the sample, each a sum over fixed blocks of CSB_BLOCK
   rows: the counts, weights and weighted sums of [y, X]; the centred cross
   products; the residual sum of squares (and the log weights). Within a
   block the sums are compensated and run in row order; the blocks are added
   in order in double-double. The blocks are fixed by the sample alone, so a
   result is the same whether the blocks run on one thread (every group, in
   the parallel loop over groups) or on several (the whole sample and large
   groups). A group's complete rows are gathered first, so its blocks count
   complete rows; the whole sample is read where it was loaded. */

#define CSB_BLOCK ((size_t)65536)

/* The weight of row i when it enters regress's sample, or 0 */
static inline int csb_reg_row(const csb_job *job, size_t i, double *wout)
{
    const double missval = SV_missval;
    double wi = 1.0;
    if (job->w)
    {
        /* regress leaves out a missing or zero weight, and a negative
         * aweight or fweight */
        wi = job->w[i];
        if (!(wi < missval) || wi == 0.0 || (wi < 0.0 && job->wtype != CSB_W_IW))
            return 0;
    }
    if (!(job->y[i] < missval))
        return 0;
    for (size_t j = 0; j < job->K; j++)
        if (!(job->x[j][i] < missval))
            return 0;
    *wout = wi;
    return 1;
}

static inline double csb_reg_col(const csb_job *job, size_t c, size_t i)
{
    return c == 0 ? job->y[i] : job->x[c - 1][i];
}

/* pass 1: nv; sc = (sum w, sum w x_c for c = 0..M-1) */
static void csb_reg_pass1(const csb_job *job, int complete, size_t lo, size_t hi,
                          size_t *nv, double *sc)
{
    const size_t M = job->K + 1;
    memset(sc, 0, 2 * (M + 1) * sizeof(double));
    if (complete && !job->w)
    {
        for (size_t c = 0; c < M; c++)
        {
            const double *x = c ? job->x[c - 1] : job->y;
            double sum = 0, err = 0;
            for (size_t i = lo; i < hi; i++)
            {
                dd_real t = two_sum(sum, x[i]);
                sum = t.hi;
                err += t.lo;
            }
            sc[2 + 2 * c] = sum;
            sc[3 + 2 * c] = err;
        }
        *nv = hi - lo;
        return;
    }
    size_t cnt = 0;
    for (size_t i = lo; i < hi; i++)
    {
        double wi;
        if (complete)
            wi = job->w ? job->w[i] : 1.0;
        else if (!csb_reg_row(job, i, &wi))
            continue;
        cnt++;
        if (job->w)
        {
            dd_real t = two_sum(sc[0], wi);
            sc[0] = t.hi;
            sc[1] += t.lo;
            for (size_t c = 0; c < M; c++)
                csb_acc(&sc[2 + 2 * c], &sc[3 + 2 * c], wi, csb_reg_col(job, c, i));
        }
        else
            for (size_t c = 0; c < M; c++)
            {
                dd_real t = two_sum(sc[2 + 2 * c], csb_reg_col(job, c, i));
                sc[2 + 2 * c] = t.hi;
                sc[3 + 2 * c] += t.lo;
            }
    }
    *nv = cnt;
}

/* pass 2: sc = the upper triangle of sum (w' d_c1) d_c2, row by row */
static void csb_reg_pass2(const csb_job *job, int complete, size_t lo, size_t hi,
                          double scale, const double *means, double *sc)
{
    const size_t M = job->K + 1;
    const size_t npair = M * (M + 1) / 2;
    double d[CSB_MAX_REG + 1];
    /* Gathered groups and a complete first pass need no further row
     * checks. Keep each compensated sum in registers, preserving the
     * order of products and additions within each fixed block. */
    if (complete && !job->w)
    {
        size_t q = 0;
        for (size_t a = 0; a < M; a++)
        {
            const double *x = a ? job->x[a - 1] : job->y;
            const double mx = job->cons ? means[a] : 0;
            for (size_t b = a; b < M; b++, q++)
            {
                const double *y = b ? job->x[b - 1] : job->y;
                const double my = job->cons ? means[b] : 0;
                double sum = 0, err = 0;
                for (size_t i = lo; i < hi; i++)
                    csb_acc(&sum, &err, x[i] - mx, y[i] - my);
                sc[2 * q] = sum;
                sc[2 * q + 1] = err;
            }
        }
        return;
    }
    memset(sc, 0, 2 * npair * sizeof(double));
    for (size_t i = lo; i < hi; i++)
    {
        double wi;
        if (complete)
            wi = job->w ? job->w[i] : 1.0;
        else if (!csb_reg_row(job, i, &wi))
            continue;
        for (size_t c = 0; c < M; c++)
            d[c] = csb_reg_col(job, c, i) - (job->cons ? means[c] : 0.0);
        size_t q = 0;
        if (job->w)
        {
            const double wn = wi * scale;
            for (size_t c1 = 0; c1 < M; c1++)
            {
                const double a = wn * d[c1];
                for (size_t c2 = c1; c2 < M; c2++, q++)
                    csb_acc(&sc[2 * q], &sc[2 * q + 1], a, d[c2]);
            }
        }
        else
            for (size_t c1 = 0; c1 < M; c1++)
                for (size_t c2 = c1; c2 < M; c2++, q++)
                    csb_acc(&sc[2 * q], &sc[2 * q + 1], d[c1], d[c2]);
    }
}

/* pass 3: sc = (residual sum of squares, sum of the log scaled weights) */
static void csb_reg_pass3(const csb_job *job, int complete, size_t lo, size_t hi,
                          double scale, const double *means, const double *b, double *sc)
{
    const size_t K = job->K;
    int log_weights = 0;
    if (job->wtype == CSB_W_AW)
        for (size_t t = 0; t < job->nitems; t++)
            log_weights |= job->items[t].code == CSB_ITEM_E_LL ||
                           job->items[t].code == CSB_ITEM_E_LL_0;
    memset(sc, 0, 4 * sizeof(double));
    for (size_t i = lo; i < hi; i++)
    {
        double wi;
        if (complete)
            wi = job->w ? job->w[i] : 1.0;
        else if (!csb_reg_row(job, i, &wi))
            continue;
        double e = job->y[i] - (job->cons ? means[0] : 0.0);
        for (size_t j = 0; j < K; j++)
            e -= b[j] * (job->x[j][i] - (job->cons ? means[j + 1] : 0.0));
        if (job->w)
        {
            const double wn = wi * scale;
            csb_acc(&sc[0], &sc[1], wn * e, e);
            if (log_weights)
            {
                dd_real t = two_sum(sc[2], log(wn));
                sc[2] = t.hi;
                sc[3] += t.lo;
            }
        }
        else
            csb_acc(&sc[0], &sc[1], e, e);
    }
}

/* Adds block sums sc (npair (s, c) pairs) in order into the double-double
 * totals */
static void csb_reg_add(dd_real *tot, const double *sc, size_t npair)
{
    for (size_t q = 0; q < npair; q++)
    {
        tot[q] = dd_add_d(tot[q], sc[2 * q]);
        tot[q] = dd_add_d(tot[q], sc[2 * q + 1]);
    }
}

enum
{
    CSB_PASS1,
    CSB_PASS2,
    CSB_PASS3
};

/* One pass over the blocks of the sample, the totals into tot (npair). With
 * threads > 1 the blocks run in parallel. Returns 0, or -1 when memory runs
 * out. */
static int csb_reg_blocks(const csb_job *job, int complete, size_t n, int pass,
                          double scale, const double *means, const double *b, int threads,
                          size_t *nv, dd_real *tot, size_t npair)
{
    const size_t nb = n ? (n + CSB_BLOCK - 1) / CSB_BLOCK : 1;
    for (size_t q = 0; q < npair; q++)
        tot[q] = (dd_real){0.0, 0.0};
    size_t count = 0;
    if (threads > 1 && nb > 1)
    {
        double *sc = malloc(nb * 2 * npair * sizeof(double));
        size_t *cnt = calloc(nb, sizeof(size_t));
        if (!sc || !cnt)
        {
            free(sc);
            free(cnt);
            return -1;
        }
        #pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
        for (size_t blk = 0; blk < nb; blk++)
        {
            size_t lo = blk * CSB_BLOCK, hi = lo + CSB_BLOCK < n ? lo + CSB_BLOCK : n;
            double *mine = sc + blk * 2 * npair;
            if (pass == CSB_PASS1)
                csb_reg_pass1(job, complete, lo, hi, &cnt[blk], mine);
            else if (pass == CSB_PASS2)
                csb_reg_pass2(job, complete, lo, hi, scale, means, mine);
            else
                csb_reg_pass3(job, complete, lo, hi, scale, means, b, mine);
        }
        for (size_t blk = 0; blk < nb; blk++)
        {
            csb_reg_add(tot, sc + blk * 2 * npair, npair);
            count += cnt[blk];
        }
        free(sc);
        free(cnt);
    }
    else
    {
        double buf[2 * ((CSB_MAX_REG + 1) * (CSB_MAX_REG + 2) / 2 + CSB_MAX_REG + 2)];
        for (size_t blk = 0; blk < nb; blk++)
        {
            size_t lo = blk * CSB_BLOCK, hi = lo + CSB_BLOCK < n ? lo + CSB_BLOCK : n;
            size_t c = 0;
            if (pass == CSB_PASS1)
                csb_reg_pass1(job, complete, lo, hi, &c, buf);
            else if (pass == CSB_PASS2)
                csb_reg_pass2(job, complete, lo, hi, scale, means, buf);
            else
                csb_reg_pass3(job, complete, lo, hi, scale, means, b, buf);
            csb_reg_add(tot, buf, npair);
            count += c;
        }
    }
    if (nv)
        *nv = count;
    return 0;
}

/* A group's complete rows, gathered into s->buf: a job whose columns are
 * those copies (rows 0 .. *nv) */
static int csb_reg_gather(const csb_job *job, const perm_idx_t *rows, size_t n, csb_scratch *s,
                          csb_job *view, const double **xcols, size_t *nv)
{
    const size_t K = job->K, cols = K + 2;
    if (n > s->cap)
    {
        double *grown = realloc(s->buf, cols * (n ? n : 1) * sizeof(double));
        if (!grown)
            return -1;
        s->buf = grown;
        s->cap = n ? n : 1;
    }
    double *y = s->buf, *w = job->w ? s->buf + (K + 1) * s->cap : NULL;
    size_t m = 0;
    if (job->complete)
    {
        for (size_t k = 0; k < n; k++)
            y[k] = job->y[rows[k]];
        for (size_t j = 0; j < K; j++)
        {
            double *dest = s->buf + (j + 1) * s->cap;
            const double *src = job->x[j];
            for (size_t k = 0; k < n; k++)
                dest[k] = src[rows[k]];
        }
        m = n;
    }
    else
    {
        for (size_t k = 0; k < n; k++)
        {
            size_t i = rows[k];
            double wi;
            if (!csb_reg_row(job, i, &wi))
                continue;
            y[m] = job->y[i];
            for (size_t j = 0; j < K; j++)
                s->buf[(j + 1) * s->cap + m] = job->x[j][i];
            if (w)
                w[m] = wi;
            m++;
        }
    }
    *view = *job;
    view->y = y;
    for (size_t j = 0; j < K; j++)
        xcols[j] = s->buf + (j + 1) * s->cap;
    view->x = xcols;
    view->w = w;
    *nv = m;
    return 0;
}

static int csb_regress(const csb_job *job0, const perm_idx_t *rows, size_t n, csb_scratch *s,
                       double *out, int threads)
{
    const double missval = SV_missval;
    const size_t K = job0->K, M = K + 1;
    const int cons = job0->cons;
    const size_t npair = M * (M + 1) / 2;

    csb_fill_missing(job0, out);
    if (K > CSB_MAX_REG)
        return CSB_STATA;
    dd_real tot[(CSB_MAX_REG + 1) * (CSB_MAX_REG + 2) / 2 + CSB_MAX_REG + 2];

    /* A group's complete rows are gathered first: the passes then read
     * them in order, and the blocks count complete rows */
    csb_job gathered;
    const double *xcols[CSB_MAX_REG];
    const csb_job *job = job0;
    if (rows)
    {
        if (csb_reg_gather(job0, rows, n, s, &gathered, xcols, &n))
            return -1;
        job = &gathered;
    }

    /* The complete rows, their weights and the weighted sums */
    size_t nv = 0;
    if (csb_reg_blocks(job, rows != NULL || job->complete, n, CSB_PASS1, 0.0, NULL, NULL,
                       threads, &nv, tot, M + 1))
        return -1;
    if (nv == 0)
        return CSB_FAIL; /* regress: no observations */
    const size_t kcoef = K + (size_t)cons;
    if (nv <= kcoef)
        return CSB_STATA;

    double *S = s->small;              /* M x M */
    double *Sxx = S + M * M;           /* K x K */
    double *Wk = Sxx + M * M;          /* K x K workspace */
    double *inv = Wk + M * M;          /* K x K */
    double *Afull = inv + M * M;       /* (K + 1) x (K + 1) */
    double *means = Afull + 2 * M * M; /* M */
    double *b = means + M;             /* K */
    ST_int *swept = (ST_int *)(b + M);

    /* Weights: aweights scaled to sum to n */
    double W_raw = (double)nv, scale = 1.0;
    if (job->w)
    {
        W_raw = tot[0].hi + tot[0].lo;
        if (!(W_raw > 0) || !isfinite(W_raw))
            return CSB_STATA;
        if (job->wtype == CSB_W_AW)
            scale = (double)nv / W_raw;
    }
    double N_eff = (double)nv;
    if (job->wtype == CSB_W_FW)
        N_eff = W_raw;
    else if (job->wtype == CSB_W_IW)
        N_eff = trunc(W_raw);
    const double N_dof = job->wtype == CSB_W_IW ? W_raw : N_eff;
    const double df_r_ols = N_dof - (double)kcoef;
    if (!(df_r_ols >= 1.0))
        return CSB_STATA;
    /* the total weight of the fit: n with aweights */
    const double W_fit = job->wtype == CSB_W_AW || !job->w ? (double)nv : W_raw;
    for (size_t c = 0; c < M; c++)
        means[c] = (tot[1 + c].hi + tot[1 + c].lo) / (job->w ? W_raw : (double)nv);

    /* Cross products of [y, X] about the means (with a constant) */
    if (csb_reg_blocks(job, nv == n, n, CSB_PASS2, scale, means, NULL, threads, NULL, tot, npair))
        return -1;
    {
        size_t q = 0;
        for (size_t c1 = 0; c1 < M; c1++)
            for (size_t c2 = c1; c2 < M; c2++, q++)
                S[c1 * M + c2] = S[c2 * M + c1] = tot[q].hi + tot[q].lo;
    }
    const double tss = S[0];
    if (!(tss > 0) || !isfinite(tss))
        return CSB_STATA;
    for (size_t j = 0; j < K; j++)
    {
        for (size_t k = 0; k < K; k++)
            Sxx[j * K + k] = S[(j + 1) * M + (k + 1)];
        if (!(Sxx[j * K + j] > 0) || !isfinite(Sxx[j * K + j]))
            return CSB_STATA;
    }

    /* The sweep inverse; every regressor kept by a wide margin */
    memset(swept, 0, K * sizeof(ST_int));
    ST_int rank = ctools_invsym_sweep_work(Sxx, (ST_int)K, Wk, inv, swept, 0, 0);
    if ((size_t)rank < K)
        return CSB_STATA;
    for (size_t j = 0; j < K; j++)
    {
        double vif = Sxx[j * K + j] * inv[j * K + j];
        if (!(vif < CSB_VIF_MAX) || !(vif > 0))
            return CSB_STATA;
    }
    for (size_t j = 0; j < K; j++)
    {
        long double acc = 0.0L;
        for (size_t k = 0; k < K; k++)
            acc += (long double)inv[j * K + k] * S[(k + 1) * M];
        b[j] = (double)acc;
    }

    /* Residuals */
    if (csb_reg_blocks(job, nv == n, n, CSB_PASS3, scale, means, b, threads, NULL, tot, 2))
        return -1;
    double rss = tot[0].hi + tot[0].lo;
    const double lnw = tot[1].hi + tot[1].lo;
    if (rss < 0)
        rss = 0;
    if (!(rss > CSB_RSS_MARGIN * tss))
        return CSB_STATA;

    const double mss = tss - rss;
    const double s2 = rss / df_r_ols;
    const double rmse = sqrt(s2);
    const double r2 = mss / tss;
    const double r2_a = 1.0 - (1.0 - r2) * (N_eff - (cons ? 1.0 : 0.0)) / df_r_ols;
    const double F = (mss / (double)K) / s2;
    const double ll = -0.5 * N_eff * (CSB_LN2PI + log(rss / N_eff) + 1.0) + 0.5 * lnw;
    const double ll_0 =
        cons ? -0.5 * N_eff * (CSB_LN2PI + log(tss / N_eff) + 1.0) + 0.5 * lnw : missval;
    const double df_r_post = job->wtype == CSB_W_IW ? N_eff - (double)kcoef : df_r_ols;

    /* Coefficients and their covariance, the constant last */
    const size_t m = kcoef;
    double b_cons = 0.0;
    if (cons)
    {
        long double acc = means[0];
        for (size_t j = 0; j < K; j++)
            acc -= (long double)means[j + 1] * b[j];
        b_cons = (double)acc;
        ctools_inverse_add_constant(inv, (ST_int)K, means + 1, W_fit, Afull);
    }
    else
        memcpy(Afull, inv, K * K * sizeof(double));

    for (size_t t = 0; t < job->nitems; t++)
    {
        const csb_item *it = &job->items[t];
        double v = missval;
        size_t j = it->param >= 0 ? (size_t)it->param : m;
        switch (it->code)
        {
        case CSB_ITEM_B:
            if (j < K)
                v = b[j];
            else if (j == K && cons)
                v = b_cons;
            break;
        case CSB_ITEM_SE:
            if (j < m)
            {
                double vj = s2 * Afull[j * m + j];
                v = vj >= 0 ? sqrt(vj) : missval;
            }
            break;
        case CSB_ITEM_E_N:
            v = N_eff;
            break;
        case CSB_ITEM_E_DF_M:
            v = (double)K;
            break;
        case CSB_ITEM_E_DF_R:
            v = df_r_post;
            break;
        case CSB_ITEM_E_F:
            v = F;
            break;
        case CSB_ITEM_E_R2:
            v = r2;
            break;
        case CSB_ITEM_E_RMSE:
            v = rmse;
            break;
        case CSB_ITEM_E_MSS:
            v = mss;
            break;
        case CSB_ITEM_E_RSS:
            v = rss;
            break;
        case CSB_ITEM_E_R2_A:
            v = r2_a;
            break;
        case CSB_ITEM_E_LL:
            v = ll;
            break;
        case CSB_ITEM_E_LL_0:
            v = ll_0;
            break;
        case CSB_ITEM_E_RANK:
            v = (double)m;
            break;
        default:
            break;
        }
        out[t] = csb_storable(v);
    }
    return CSB_DONE;
}

/* ===========================================================================
   mean
   =========================================================================== */

static int csb_mean(const csb_job *job, const perm_idx_t *rows, size_t n, double *out)
{
    const double missval = SV_missval;
    const size_t K = job->K;
    const double *w = job->w;
    dd_real sw = {0.0, 0.0}, sx[CSB_MAX_REG];
    dd_real s2[CSB_MAX_REG];
    double m[CSB_MAX_REG];
    csb_fill_missing(job, out);
    if (K > CSB_MAX_REG || K == 0)
        return CSB_STATA;
    for (size_t j = 0; j < K; j++)
        sx[j] = s2[j] = (dd_real){0.0, 0.0};
    size_t cnt = 0;
    for (size_t k = 0; k < n; k++)
    {
        size_t i = rows ? rows[k] : k;
        double wi = 1.0;
        if (w)
        {
            wi = w[i];
            if (!(wi < missval) || !(wi > 0))
                continue;
        }
        size_t j = 0;
        for (; j < K; j++)
            if (!(job->x[j][i] < missval))
                break;
        if (j < K)
            continue;
        cnt++;
        if (w)
            sw = dd_add_d(sw, wi);
        for (j = 0; j < K; j++)
            sx[j] = dd_add_d(sx[j], w ? wi * job->x[j][i] : job->x[j][i]);
    }
    if (cnt == 0)
        return CSB_FAIL; /* mean: no observations */
    const double W = w ? csb_dd(sw) : (double)cnt;
    /* one observation: mean's own outcome also depends on the rows it leaves
     * out (with a zero weight beside it, mean fails) */
    if (!(W > 1.0) || cnt == 1)
        return CSB_STATA;
    for (size_t j = 0; j < K; j++)
        m[j] = csb_dd(sx[j]) / W;
    int need_se = 0;
    for (size_t t = 0; t < job->nitems; t++)
        need_se |= job->items[t].code == CSB_ITEM_SE;
    for (size_t k = 0; need_se && k < n; k++)
    {
        size_t i = rows ? rows[k] : k;
        double wi = 1.0;
        if (w)
        {
            wi = w[i];
            if (!(wi < missval) || !(wi > 0))
                continue;
        }
        size_t j = 0;
        for (; j < K; j++)
            if (!(job->x[j][i] < missval))
                break;
        if (j < K)
            continue;
        for (j = 0; j < K; j++)
        {
            double d = job->x[j][i] - m[j], d2 = d * d;
            s2[j] = dd_add_d(s2[j], w ? wi * d2 : d2);
        }
    }
    for (size_t t = 0; t < job->nitems; t++)
    {
        const csb_item *it = &job->items[t];
        double v = missval;
        size_t j = it->param >= 0 ? (size_t)it->param : K;
        switch (it->code)
        {
        case CSB_ITEM_B:
            if (j < K)
                v = m[j];
            break;
        case CSB_ITEM_SE:
            if (j < K)
                v = sqrt(csb_dd(s2[j]) / (W - 1.0) / W);
            break;
        case CSB_ITEM_E_N:
            v = W;
            break;
        case CSB_ITEM_E_DF_R:
            v = W - 1.0;
            break;
        default:
            break;
        }
        out[t] = csb_storable(v);
    }
    return CSB_DONE;
}

int csb_eval(const csb_job *job, const perm_idx_t *rows, size_t n, csb_scratch *s, double *out,
             int threads)
{
    switch (job->kind)
    {
    case CSB_KIND_COUNT:
        return csb_count(job, n, out);
    case CSB_KIND_SUMMARIZE:
        return csb_summarize(job, rows, n, out);
    case CSB_KIND_REGRESS:
        return csb_regress(job, rows, n, s, out, threads);
    case CSB_KIND_MEAN:
        return csb_mean(job, rows, n, out);
    default:
        csb_fill_missing(job, out);
        return CSB_STATA;
    }
}
