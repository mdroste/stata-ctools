/* Weighted reference boundaries and representable extreme deviations.
 * ctools-test: own-includes. Each selector isolates one production module. */
#include <assert.h>
#include <math.h>
#include <stdlib.h>
#include "ctools_types.h"

#if defined(TEST_COLLAPSE)
#include "ccollapse/ccollapse_quantile.c"
#elif defined(TEST_RANGE)
#include "crangestat/crangestat_general.c"
#elif defined(TEST_WINSOR)
#include "cwinsor/cwinsor_impl.c"
#elif defined(TEST_EGEN)
static int fail_calloc;
static void *test_calloc(size_t n, size_t size)
{
    return fail_calloc ? NULL : calloc(n, size);
}
#define calloc test_calloc
#include "cegen/cegen_stats.c"
#undef calloc
int cegen_threads_for(size_t n) { (void)n; return 1; }
#endif

static ST_plugin host;
ST_plugin *_stata_ = &host;

int main(void)
{
    host.missval = 8.98846567431158e307;
    const double step = 0x1p-23;
#if defined(TEST_COLLAPSE)
    cc_quantile_source q = {.npct = 1, .pct = {50}};
    cc_pair a[] = {{0, 1}, {10, 1 + step}};
    cc_weighted_percentiles_sorted(a, 2, &q);
    assert(q.value[0] == 5);
    a[1].w = 1 - step;
    cc_weighted_percentiles_sorted(a, 2, &q);
    assert(q.value[0] == 0); /* asymmetric */
    a[0].w = 10000000; a[1].w = 10000001;
    cc_weighted_percentiles_sorted(a, 2, &q);
    assert(q.value[0] == 10); /* absolute, not relative tolerance */
    cc_pair tiny[] = {{0, 1}, {10, 1e-20}, {20, 1e-20}, {30, 1}};
    cc_weighted_percentiles_sorted(tiny, 4, &q);
    assert(q.value[0] == 25); /* retain last exact cumulative tie */
#elif defined(TEST_RANGE)
    crs_pair a[] = {{0, 1}, {10, 1 + step}};
    assert(crs_weighted_percentile(a, 2, 2 + step, 0, 50) == 5);
    a[1].w = 1 - step;
    assert(crs_weighted_percentile(a, 2, 2 - step, 0, 50) == 5);
    a[0].w = 10000000; a[1].w = 10000001;
    assert(crs_weighted_percentile(a, 2, 20000001, 0, 50) == 5);
    crs_pair tiny[] = {{0, 1}, {10, 2e-9}, {20, 1}};
    assert(crs_weighted_percentile(tiny, 3, 2 + 2e-9, 0, 50) == 10);
    crs_pair signed_weights[] = {{0, -1}, {10, -1}};
    assert(crs_weighted_percentile(signed_weights, 2, -2, 1, 50) == 5);
#elif defined(TEST_WINSOR)
    cwinsor_pair a[] = {{0, 1}, {10, 1 + step}};
    assert(weighted_percentile(a, 2, 2 + step, 50) == 5);
    a[1].w = 1 - step;
    assert(weighted_percentile(a, 2, 2 - step, 50) == 5);
    a[0].w = 10000000; a[1].w = 10000001;
    assert(weighted_percentile(a, 2, 20000001, 50) == 5);
    a[0].w = 1; a[1].w = 1 + 1e-6;
    assert(weighted_percentile(a, 2, 2 + 1e-6, 50) == 5);
    assert(weighted_percentile(a, 2, 2 + 1e-6, 0) == 0);
    assert(weighted_percentile(a, 2, 2 + 1e-6, 100) == 10);
    cwinsor_pair tiny[] = {{0, 1}, {10, 2e-9}, {20, 1}};
    assert(weighted_percentile(tiny, 3, 2 + 2e-9, 50) == 15);
#elif defined(TEST_EGEN)
    (void)step;
    double x[] = {8e307, 8e307, 8e307, 8e307};
    cegen_job job = {.fn = CEGEN_FN_MDEV};
    assert(group_scalar(&job, x, 4, host.missval) == 0);
    x[2] = x[3] = -8e307;
    assert(group_scalar(&job, x, 4, host.missval) == 8e307);
    double values[] = {8e307, 1, 8e307, 2, -8e307, 3, -8e307, 4};
    ST_int ids[] = {1, 2, 1, 2, 1, 2, 1, 2};
    uint32_t count[] = {4, 4};
    double a[] = {INFINITY, 1}, b[2], c[2];
    fail_calloc = 1;
    assert(!mdev_scaled_ids(values, 8, ids, 2, count, a, b, c, host.missval));
    assert(isinf(a[0]) && a[1] == 1);
    fail_calloc = 0;
    assert(mdev_scaled_ids(values, 8, ids, 2, count, a, b, c, host.missval));
    assert(a[0] == 8e307 && a[1] == 1);
#endif
    return 0;
}
