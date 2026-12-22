/* The projection on effects with heterogeneous slopes (hdfe_coef_slope.inc),
 * held to what defines it: the residuals are orthogonal to every effect, and a
 * column changed by a combination of the effects keeps its residuals. With and
 * without weights, rows grouped by the eliminated effect or not, a slope on
 * its levels or on another effect's, a slope without its intercept, a slope
 * that is constant in some levels, more columns than a batch; the same bits on
 * one thread and four; every allocation refused in turn. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#undef NDEBUG
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "stplugin.h"
static ST_plugin mock;
ST_plugin *_stata_ = &mock;
static int calls, fail_at, live;
static int refuse(void)
{
    int now;
#pragma omp atomic capture
    now = ++calls;
    return now == fail_at;
}
static void *track(void *p)
{
    if (p)
    {
#pragma omp atomic
        live++;
    }
    return p;
}
static void *alloc(size_t n) { return refuse() ? NULL : track(malloc(n)); }
static void *zero(size_t n, size_t k) { return refuse() ? NULL : track(calloc(n, k)); }
static void release(void *p)
{
    if (p)
    {
#pragma omp atomic
        live--;
    }
    free(p);
}
#define malloc alloc
#define calloc zero
#define free release
#include "ctools_cancel.h"
#include "ctools_hdfe_utils.c"
#include "hdfe/hdfe_solver.c"
#include "hdfe/hdfe_coef_core.c"
#include "hdfe/hdfe_coef.c"
#include "hdfe/hdfe_coef_multi.c"
#include "hdfe/hdfe_coef_lap.c"
#undef malloc
#undef calloc
#undef free

enum { N = 60000, UNITS = 5000, FIRMS = 300, YEARS = 12, KMOST = 18 };

static uint64_t seed;
static double uniform(void)
{
    uint64_t z = (seed += UINT64_C(0x9E3779B97F4A7C15));
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    z ^= z >> 31;
    return ((double)(z >> 11) + 0.5) / 9007199254740992.0;
}

/* The loading of row i in factor f */
static double loading(const FE_Factor *f, int i)
{
    return f->slope ? f->slope[i] - (f->slope_center ? f->slope_center[f->levels[i] - 1] : 0) : 1;
}

/* Factor f on levels; a slope when z is given, centred when its intercept is
 * in the model */
static void factor(FE_Factor *f, int *levels, int L, const double *z, int centred, const double *w)
{
    memset(f, 0, sizeof(*f));
    f->num_levels = f->max_level = L;
    f->levels = levels;
    f->counts = calloc(L, sizeof(double));
    f->inv_counts = calloc(L, sizeof(double));
    f->weighted_counts = calloc(L, sizeof(double));
    f->inv_weighted_counts = calloc(L, sizeof(double));
    f->slope = (double *)z;
    if (z && centred)
    {
        double *n = calloc(L, sizeof(double));
        f->slope_center = calloc(L, sizeof(double));
        for (int i = 0; i < N; i++)
        {
            const double wi = w ? w[i] : 1;
            n[levels[i] - 1] += wi;
            f->slope_center[levels[i] - 1] += wi * z[i];
        }
        for (int l = 0; l < L; l++) f->slope_center[l] = n[l] > 0 ? f->slope_center[l] / n[l] : 0;
        free(n);
    }
    for (int i = 0; i < N; i++)
    {
        const double l = loading(f, i);
        f->counts[levels[i] - 1] += l * l;
        f->weighted_counts[levels[i] - 1] += (w ? w[i] : 1) * l * l;
    }
    for (int l = 0; l < L; l++)
    {
        f->inv_counts[l] = f->counts[l] > 1e-16 ? 1 / f->counts[l] : 0;
        f->inv_weighted_counts[l] = f->weighted_counts[l] > 1e-16 ? 1 / f->weighted_counts[l] : 0;
    }
}

static void check(int design, int sorted, int weighted, int K)
{
    int *unit = malloc(N * sizeof(int)), *firm = malloc(N * sizeof(int)), *year = malloc(N * sizeof(int));
    double *z = malloc(N * sizeof(double)), *z2 = malloc(N * sizeof(double)), *w = malloc(N * sizeof(double));
    double *x = malloc((size_t)N * K * sizeof(double)), *r = malloc((size_t)N * K * sizeof(double));
    double *again = malloc((size_t)N * K * sizeof(double));
    FE_Factor f[4];
    HDFE_State S;
    memset(&S, 0, sizeof(S));
    for (int i = 0; i < N; i++)
    {
        const int at = sorted ? i : i < UNITS ? i : (int)(uniform() * N);
        unit[i] = sorted ? i / (N / UNITS) + 1 : at % UNITS + 1;
        firm[i] = i < FIRMS ? i + 1 : (int)((unit[i] * 7 + (uniform() < .3 ? uniform() * FIRMS : 0))) % FIRMS + 1;
        year[i] = i % YEARS + 1;
        w[i] = .5 + uniform();
        /* no variation in some firms and units */
        z[i] = firm[i] <= 3 ? 2 : uniform() * 3 + .1 * firm[i] / FIRMS;
        z2[i] = unit[i] % 50 == 0 ? 1 : uniform() - .3;
    }
    const double *ww = weighted ? w : NULL;
    S.N = N;
    S.maxiter = 10000;
    S.tolerance = 1e-13;
    S.num_threads = 4;
    S.factors = f;
    S.has_weights = weighted;
    S.weights = weighted ? w : NULL;
    if (design == 0)
    {   /* unit firm##c.z */
        S.G = 3;
        factor(&f[0], unit, UNITS, NULL, 0, ww);
        factor(&f[1], firm, FIRMS, NULL, 0, ww);
        factor(&f[2], firm, FIRMS, z, 1, ww);
    }
    else if (design == 1)
    {   /* unit##c.z2 firm: the slope goes with the eliminated effect */
        S.G = 3;
        factor(&f[0], firm, FIRMS, NULL, 0, ww);
        factor(&f[1], unit, UNITS, NULL, 0, ww);
        factor(&f[2], unit, UNITS, z2, 1, ww);
    }
    else if (design == 2)
    {   /* unit firm#c.z year */
        S.G = 3;
        factor(&f[0], firm, FIRMS, z, 0, ww);
        factor(&f[1], unit, UNITS, NULL, 0, ww);
        factor(&f[2], year, YEARS, NULL, 0, ww);
    }
    else
    {   /* unit##c.(z z2) firm: one slope is eliminated, the other is not */
        S.G = 4;
        factor(&f[0], unit, UNITS, NULL, 0, ww);
        factor(&f[1], unit, UNITS, z, 1, ww);
        factor(&f[2], unit, UNITS, z2, 1, ww);
        factor(&f[3], firm, FIRMS, NULL, 0, ww);
    }
    assert(hdfe_coef_slopes_apply(&S));
    for (int k = 0; k < K; k++)
        for (int i = 0; i < N; i++) x[(size_t)k * N + i] = uniform() + .01 * k * z[i] + unit[i] % 7;

    memcpy(r, x, (size_t)N * K * sizeof(double));
#ifdef _OPENMP
    omp_set_num_threads(1);
#endif
    HDFE_SolveResult one = partial_out_columns(&S, r, N, K, 1);
    assert(!one.status && one.converged && one.iterations >= 1);
    /* orthogonal to every effect, in the weights */
    for (int k = 0; k < K; k++)
    {
        const double *rk = r + (size_t)k * N, *xk = x + (size_t)k * N;
        for (int g = 0; g < S.G; g++)
        {
            double *s = calloc(f[g].num_levels, sizeof(double)), *d = calloc(f[g].num_levels, sizeof(double));
            for (int i = 0; i < N; i++)
            {
                const double l = loading(&f[g], i), wi = weighted ? w[i] : 1;
                s[f[g].levels[i] - 1] += wi * l * rk[i];
                d[f[g].levels[i] - 1] += wi * fabs(l * xk[i]);
            }
            for (int l = 0; l < f[g].num_levels; l++) assert(fabs(s[l]) <= 1e-9 * (d[l] + 1));
            free(s);
            free(d);
        }
    }
    /* unchanged by the effects' span, and by the number of threads */
    memcpy(again, x, (size_t)N * K * sizeof(double));
#ifdef _OPENMP
    omp_set_num_threads(4);
#endif
    HDFE_SolveResult four = partial_out_columns(&S, again, N, K, 4);
    assert(!four.status && four.iterations == one.iterations);
    assert(!memcmp(again, r, (size_t)N * K * sizeof(double)));
    for (int k = 0; k < K; k++)
        for (int i = 0; i < N; i++)
        {
            double fit = 0;
            for (int g = 0; g < S.G; g++) fit += sin(k + g + f[g].levels[i]) * loading(&f[g], i);
            again[(size_t)k * N + i] = x[(size_t)k * N + i] + fit;
        }
    four = partial_out_columns(&S, again, N, K, 4);
    assert(!four.status);
    for (size_t j = 0; j < (size_t)N * K; j++) assert(fabs(again[j] - r[j]) <= 1e-9);
    assert(live == 0);

    /* every allocation refused in turn: reported, nothing kept */
    for (int a = 1; K == 2 && a <= 40; a++)
    {
        memcpy(again, x, (size_t)N * K * sizeof(double));
        calls = 0;
        fail_at = a;
        HDFE_SolveResult got = hdfe_coef_slope_partial_out(&S, again, N, K);
        const int reached = calls >= a;
        fail_at = 0;
        assert(live == 0);
        assert(got.status == (reached ? 920 : 0));
        if (!reached) break;
    }
    /* an iteration limit is reported */
    if (K == 2 && one.iterations > 3)
    {
        S.maxiter = 2;
        memcpy(again, x, (size_t)N * K * sizeof(double));
        assert(hdfe_coef_slope_partial_out(&S, again, N, K).status == 430);
    }
    for (int g = 0; g < S.G; g++)
    {
        free(f[g].counts);
        free(f[g].inv_counts);
        free(f[g].weighted_counts);
        free(f[g].inv_weighted_counts);
        free(f[g].slope_center);
    }
    free(unit); free(firm); free(year); free(z); free(z2); free(w); free(x); free(r); free(again);
}

int main(void)
{
    for (int design = 0; design < 4; design++)
        for (int sorted = 0; sorted < 2; sorted++)
            for (int weighted = 0; weighted < 2; weighted++) check(design, sorted, weighted, 2);
    check(0, 0, 0, KMOST);
    check(1, 1, 1, 1);
    puts("PASS: projection on heterogeneous slopes");
    return 0;
}
