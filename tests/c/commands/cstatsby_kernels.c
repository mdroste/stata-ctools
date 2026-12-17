/* cstatsby's grouped kernels (cstatsby_stats.c) against direct references:
 * summarize's moments and their weighted forms, regress's coefficients,
 * standard errors and fit statistics, mean, count; the samples the plugin
 * leaves to Stata or marks failed; and regress's block sums, which give the
 * same bits on one thread and on several. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include "cstatsby/cstatsby_internal.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static ST_plugin host;
ST_plugin *_stata_ = &host;

#define MISS 8.98846567431158e307

static double rel(double a, double b)
{
    if (a == b)
        return 0.0;
    return fabs(a - b) / fmax(fabs(a), fabs(b));
}

static unsigned long long state = 88172645463325252ULL;
static double uniform(void)
{
    state ^= state << 13;
    state ^= state >> 7;
    state ^= state << 17;
    return (double)(state >> 11) / 9007199254740992.0;
}
static double normal(void)
{
    double u = uniform() + 1e-300, v = uniform();
    return sqrt(-2.0 * log(u)) * cos(6.283185307179586 * v);
}

static csb_job job_of(csb_kind kind, csb_wtype wtype, const csb_item *items, size_t nitems)
{
    csb_job job;
    memset(&job, 0, sizeof(job));
    job.kind = kind;
    job.wtype = wtype;
    job.cons = 1;
    job.items = items;
    job.nitems = nitems;
    return job;
}

/* summarize against two-pass moments in long double (which is double on some
 * platforms: the references sum values of a moderate mean, and the
 * tolerances allow for their own rounding; Stata checks values near 1e9) */
static void test_summarize(void)
{
    enum { N = 501 };
    static double x[N], w[N], fw[N];
    for (int i = 0; i < N; i++)
    {
        x[i] = i % 17 == 0 ? MISS : 5 + normal();
        w[i] = i % 23 == 0 ? 0.0 : 0.5 + uniform();
        fw[i] = 1 + i % 3;
    }
    csb_item items[] = {{CSB_ITEM_R_N, 0},    {CSB_ITEM_R_SUM_W, 0},    {CSB_ITEM_R_MEAN, 0},
                        {CSB_ITEM_R_VAR, 0},  {CSB_ITEM_R_SD, 0},       {CSB_ITEM_R_MIN, 0},
                        {CSB_ITEM_R_MAX, 0},  {CSB_ITEM_R_SUM, 0},      {CSB_ITEM_R_SKEWNESS, 0},
                        {CSB_ITEM_R_KURTOSIS, 0}, {CSB_ITEM_MISSING, 0}};
    const size_t K = sizeof(items) / sizeof(items[0]);
    for (int wt = 0; wt < 3; wt++)
    {
        csb_wtype wtype = wt == 0 ? CSB_W_NONE : wt == 1 ? CSB_W_AW : CSB_W_FW;
        const double *wv = wt == 0 ? NULL : wt == 1 ? w : fw;
        /* the plugin leaves the rows with a zero weight out by their value */
        static double xs[N];
        for (int i = 0; i < N; i++)
            xs[i] = wv && wv[i] == 0.0 ? MISS : x[i];
        csb_job job = job_of(CSB_KIND_SUMMARIZE, wtype, items, K);
        job.y = xs;
        job.w = wv;
        job.detail = 1;
        double out[16];
        assert(csb_eval(&job, NULL, N, NULL, out, 1) == CSB_DONE);
        long double W = 0, s = 0, n = 0, lo = 1e300, hi = -1e300;
        for (int i = 0; i < N; i++)
            if (xs[i] < MISS)
            {
                long double wi = wv ? wv[i] : 1.0;
                W += wi;
                s += wi * xs[i];
                n += 1;
                lo = fminl(lo, xs[i]);
                hi = fmaxl(hi, xs[i]);
            }
        long double m = s / W, m2 = 0, m3 = 0, m4 = 0;
        for (int i = 0; i < N; i++)
            if (xs[i] < MISS)
            {
                long double wi = wv ? wv[i] : 1.0, d = xs[i] - m;
                m2 += wi * d * d;
                m3 += wi * d * d * d;
                m4 += wi * d * d * d * d;
            }
        long double var = wt == 0   ? m2 / (n - 1)
                          : wt == 1 ? m2 / W * n / (n - 1)
                                    : m2 / (W - 1);
        assert(out[0] == (double)(wt == 2 ? W : n));
        assert(rel(out[1], (double)W) < 1e-13);
        assert(rel(out[2], (double)m) < 1e-13);
        assert(rel(out[3], (double)var) < 1e-12);
        assert(rel(out[4], sqrt((double)var)) < 1e-12);
        assert(out[5] == (double)lo && out[6] == (double)hi);
        assert(rel(out[7], (double)s) < 1e-13);
        assert(rel(out[8], (double)((m3 / W) / powl(m2 / W, 1.5L))) < 1e-9);
        assert(rel(out[9], (double)((m4 / W) / ((m2 / W) * (m2 / W)))) < 1e-12);
        assert(out[10] == MISS);
    }
    /* nothing to summarize: r(N), r(sum_w), r(sum) zero, the others missing */
    {
        double none[3] = {MISS, MISS, MISS};
        csb_job job = job_of(CSB_KIND_SUMMARIZE, CSB_W_NONE, items, K);
        job.y = none;
        double out[16];
        assert(csb_eval(&job, NULL, 3, NULL, out, 1) == CSB_DONE);
        assert(out[0] == 0 && out[1] == 0 && out[7] == 0);
        for (int t = 2; t < 7; t++)
            assert(out[t] == MISS);
    }
    /* one observation: no variance (aweights: whatever (w x) / w rounds to) */
    {
        double one[1] = {0.1}, wone[1] = {2.7974234};
        csb_job job = job_of(CSB_KIND_SUMMARIZE, CSB_W_AW, items, K);
        job.y = one;
        job.w = wone;
        job.detail = 1;
        double out[16];
        assert(csb_eval(&job, NULL, 1, NULL, out, 1) == CSB_DONE);
        assert(out[0] == 1 && out[3] == MISS && out[4] == MISS && out[8] == MISS &&
               out[9] == MISS);
        /* fweights: one observation of weight 3 has variance 0 */
        double three[1] = {3.0};
        job.wtype = CSB_W_FW;
        job.w = three;
        assert(csb_eval(&job, NULL, 1, NULL, out, 1) == CSB_DONE);
        assert(out[0] == 3 && out[3] == 0 && out[8] == MISS);
    }
    /* meanonly: no variance */
    {
        csb_job job = job_of(CSB_KIND_SUMMARIZE, CSB_W_NONE, items, K);
        job.y = x;
        job.meanonly = 1;
        double out[16];
        assert(csb_eval(&job, NULL, N, NULL, out, 1) == CSB_DONE);
        assert(out[2] < MISS && out[3] == MISS && out[4] == MISS && out[8] == MISS);
    }
    printf("summarize ok\n");
}

/* Least squares through the normal equations in long double */
static void reference_ols(const double *y, const double *const *x, const double *w, size_t n,
                          size_t K, long double *b, long double *se, long double *rss_out)
{
    long double A[8][8] = {{0}}, c[8] = {0};
    size_t m = K + 1;
    for (size_t i = 0; i < n; i++)
    {
        long double row[8];
        for (size_t j = 0; j < K; j++)
            row[j] = x[j][i];
        row[K] = 1.0L;
        long double wi = w ? w[i] : 1.0L;
        for (size_t j = 0; j < m; j++)
        {
            c[j] += wi * row[j] * y[i];
            for (size_t k = 0; k < m; k++)
                A[j][k] += wi * row[j] * row[k];
        }
    }
    long double inv[8][8] = {{0}};
    for (size_t j = 0; j < m; j++)
        inv[j][j] = 1.0L;
    for (size_t p = 0; p < m; p++)
    {
        long double d = A[p][p];
        for (size_t k = 0; k < m; k++)
        {
            A[p][k] /= d;
            inv[p][k] /= d;
        }
        for (size_t r = 0; r < m; r++)
            if (r != p)
            {
                long double f = A[r][p];
                for (size_t k = 0; k < m; k++)
                {
                    A[r][k] -= f * A[p][k];
                    inv[r][k] -= f * inv[p][k];
                }
            }
    }
    for (size_t j = 0; j < m; j++)
    {
        b[j] = 0;
        for (size_t k = 0; k < m; k++)
            b[j] += inv[j][k] * c[k];
    }
    long double rss = 0;
    for (size_t i = 0; i < n; i++)
    {
        long double e = y[i] - b[K];
        for (size_t j = 0; j < K; j++)
            e -= b[j] * x[j][i];
        rss += (w ? w[i] : 1.0L) * e * e;
    }
    long double s2 = rss / (long double)(n - m);
    for (size_t j = 0; j < m; j++)
        se[j] = sqrtl(s2 * inv[j][j]);
    *rss_out = rss;
}

static void test_regress(void)
{
    enum { N = 400, K = 3 };
    static double y[N], x0[N], x1[N], x2[N], fw[N];
    const double *x[K] = {x0, x1, x2};
    for (int i = 0; i < N; i++)
    {
        x0[i] = normal();
        x1[i] = normal() + 0.5 * x0[i];
        x2[i] = 100 + 10 * uniform();
        y[i] = 1 + x0[i] - 2 * x1[i] + 0.3 * x2[i] + normal();
        fw[i] = 1 + i % 4;
    }
    csb_item items[] = {{CSB_ITEM_B, 0},   {CSB_ITEM_B, 1},     {CSB_ITEM_B, 2},
                        {CSB_ITEM_B, 3},   {CSB_ITEM_SE, 0},    {CSB_ITEM_SE, 3},
                        {CSB_ITEM_E_N, 0}, {CSB_ITEM_E_DF_R, 0}, {CSB_ITEM_E_RSS, 0},
                        {CSB_ITEM_E_R2, 0}, {CSB_ITEM_E_RANK, 0}, {CSB_ITEM_E_DF_M, 0}};
    const size_t T = sizeof(items) / sizeof(items[0]);
    csb_scratch s;
    for (int weighted = 0; weighted < 2; weighted++)
    {
        csb_job job = job_of(CSB_KIND_REGRESS, weighted ? CSB_W_FW : CSB_W_NONE, items, T);
        job.y = y;
        job.x = x;
        job.K = K;
        job.w = weighted ? fw : NULL;
        assert(!csb_scratch_init(&s, &job));
        double out[16];
        assert(csb_eval(&job, NULL, N, &s, out, 1) == CSB_DONE);
        long double b[4], se[4], rss;
        reference_ols(y, x, job.w, N, K, b, se, &rss);
        long double W = 0;
        for (int i = 0; i < N; i++)
            W += weighted ? fw[i] : 1.0;
        /* the reference's standard errors divide by n - k; fweights by W - k */
        long double scale = sqrtl((long double)(N - 4) / (W - 4));
        for (int j = 0; j < 4; j++)
            assert(rel(out[j], (double)b[j]) < 1e-10);
        assert(rel(out[4], (double)(se[0] * scale)) < 1e-10);
        assert(rel(out[5], (double)(se[3] * scale)) < 1e-9);
        assert(out[6] == (double)W && out[7] == (double)(W - 4));
        assert(rel(out[8], (double)rss) < 1e-11);
        assert(out[10] == 4 && out[11] == 3);
        /* the same group through a row list (gathered) */
        static perm_idx_t rows[N];
        for (int i = 0; i < N; i++)
            rows[i] = (perm_idx_t)i;
        double again[16];
        assert(csb_eval(&job, rows, N, &s, again, 1) == CSB_DONE);
        for (size_t t = 0; t < T; t++)
            assert(rel(again[t], out[t]) < 1e-13);
        csb_scratch_free(&s);
    }

    /* samples the plugin does not vouch for, and an empty one */
    csb_job job = job_of(CSB_KIND_REGRESS, CSB_W_NONE, items, T);
    job.y = y;
    job.x = x;
    job.K = K;
    assert(!csb_scratch_init(&s, &job));
    double out[16];
    static double col[N], ymiss[N], ycon[N];
    for (int i = 0; i < N; i++)
    {
        col[i] = 2 * x0[i];
        ymiss[i] = MISS;
        ycon[i] = 3.0;
    }
    const double *collinear[K] = {x0, col, x2};
    job.x = collinear;
    assert(csb_eval(&job, NULL, N, &s, out, 1) == CSB_STATA);
    for (size_t t = 0; t < T; t++)
        assert(out[t] == MISS);
    job.x = x;
    assert(csb_eval(&job, NULL, 4, &s, out, 1) == CSB_STATA); /* df_r 0 */
    assert(csb_eval(&job, NULL, 5, &s, out, 1) == CSB_DONE);  /* df_r 1 */
    job.y = ymiss;
    assert(csb_eval(&job, NULL, N, &s, out, 1) == CSB_FAIL);
    job.y = ycon;
    assert(csb_eval(&job, NULL, N, &s, out, 1) == CSB_STATA);
    /* a perfect fit */
    static double yfit[N];
    for (int i = 0; i < N; i++)
        yfit[i] = 1 + 2 * x0[i] - x1[i];
    job.y = yfit;
    assert(csb_eval(&job, NULL, N, &s, out, 1) == CSB_STATA);
    /* a negative fweight leaves its observation out */
    static double wneg[N];
    for (int i = 0; i < N; i++)
        wneg[i] = i < 10 ? -1.0 : 1.0;
    job.y = y;
    job.wtype = CSB_W_FW;
    job.w = wneg;
    assert(csb_eval(&job, NULL, N, &s, out, 1) == CSB_DONE);
    assert(out[6] == N - 10);
    csb_scratch_free(&s);
    printf("regress ok\n");
}

/* regress over many blocks: one thread and four give the same bits */
static void test_blocks(void)
{
    enum { N = 300001, K = 2 };
    double *y = malloc(N * sizeof(double)), *x0 = malloc(N * sizeof(double));
    double *x1 = malloc(N * sizeof(double)), *w = malloc(N * sizeof(double));
    assert(y && x0 && x1 && w);
    for (int i = 0; i < N; i++)
    {
        x0[i] = normal();
        x1[i] = i % 1000 == 0 ? MISS : normal();
        y[i] = 0.5 + x0[i] + x1[i] + normal();
        w[i] = 0.25 + uniform();
    }
    const double *x[K] = {x0, x1};
    csb_item items[] = {{CSB_ITEM_B, 0}, {CSB_ITEM_B, 2}, {CSB_ITEM_SE, 1}, {CSB_ITEM_E_LL, 0},
                        {CSB_ITEM_E_R2_A, 0}, {CSB_ITEM_E_N, 0}};
    csb_job job = job_of(CSB_KIND_REGRESS, CSB_W_AW, items, 6);
    job.y = y;
    job.x = x;
    job.K = K;
    job.w = w;
    csb_scratch s;
    assert(!csb_scratch_init(&s, &job));
    double one[6], four[6];
    assert(csb_eval(&job, NULL, N, &s, one, 1) == CSB_DONE);
    assert(csb_eval(&job, NULL, N, &s, four, 4) == CSB_DONE);
    assert(!memcmp(one, four, sizeof(one)));
    assert(one[5] == N - (N + 999) / 1000);
    csb_scratch_free(&s);
    free(y);
    free(x0);
    free(x1);
    free(w);
    printf("blocks ok\n");
}

static void test_mean_count(void)
{
    enum { N = 300 };
    static double a[N], b[N], fw[N];
    for (int i = 0; i < N; i++)
    {
        a[i] = i % 11 == 0 ? MISS : 5 + normal();
        b[i] = 1e8 + normal();
        fw[i] = i % 7 == 0 ? 0.0 : 1 + i % 2;
    }
    const double *x[2] = {a, b};
    csb_item items[] = {{CSB_ITEM_B, 0}, {CSB_ITEM_B, 1}, {CSB_ITEM_SE, 0}, {CSB_ITEM_SE, 1},
                        {CSB_ITEM_E_N, 0}, {CSB_ITEM_E_DF_R, 0}};
    for (int weighted = 0; weighted < 2; weighted++)
    {
        csb_job job = job_of(CSB_KIND_MEAN, weighted ? CSB_W_FW : CSB_W_NONE, items, 6);
        job.x = x;
        job.K = 2;
        job.w = weighted ? fw : NULL;
        double out[6];
        assert(csb_eval(&job, NULL, N, NULL, out, 1) == CSB_DONE);
        for (int v = 0; v < 2; v++)
        {
            long double W = 0, s = 0, m2 = 0;
            for (int i = 0; i < N; i++)
                if (a[i] < MISS && (!weighted || fw[i] > 0))
                {
                    long double wi = weighted ? fw[i] : 1.0L;
                    W += wi;
                    s += wi * x[v][i];
                }
            long double m = s / W;
            for (int i = 0; i < N; i++)
                if (a[i] < MISS && (!weighted || fw[i] > 0))
                {
                    long double wi = weighted ? fw[i] : 1.0L, d = x[v][i] - m;
                    m2 += wi * d * d;
                }
            assert(rel(out[v], (double)m) < 1e-12);
            assert(rel(out[2 + v], (double)sqrtl(m2 / (W - 1) / W)) < 1e-9);
            assert(out[4] == (double)W && out[5] == (double)(W - 1));
        }
    }
    /* one observation goes to Stata, none fails */
    csb_job job = job_of(CSB_KIND_MEAN, CSB_W_NONE, items, 6);
    job.x = x;
    job.K = 2;
    double out[6];
    assert(csb_eval(&job, NULL, 2, NULL, out, 1) == CSB_STATA);
    assert(csb_eval(&job, NULL, 1, NULL, out, 1) == CSB_FAIL);
    /* count: the rows of the sample */
    csb_item n_item[] = {{CSB_ITEM_R_N, 0}, {CSB_ITEM_R_MEAN, 0}};
    csb_job count = job_of(CSB_KIND_COUNT, CSB_W_NONE, n_item, 2);
    assert(csb_eval(&count, NULL, 37, NULL, out, 1) == CSB_DONE);
    assert(out[0] == 37 && out[1] == MISS);
    printf("mean and count ok\n");
}

int main(void)
{
    host.missval = MISS;
    assert(csb_pct_slot(50) == 4 && csb_pct_slot(3) == -1);
    test_summarize();
    test_regress();
    test_blocks();
    test_mean_count();
    return 0;
}
