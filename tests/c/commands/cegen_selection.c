/* ctools-test: own-includes
 * Sorted-reference checks and allocation faults for the shared cut/xtile
 * selector. The reference sorts independently and checks only promised ranks.
 */
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdatomic.h>
#include "stplugin.h"

static ST_plugin mock;
ST_plugin *_stata_ = &mock;
static atomic_int allocations, live;
static int fail_at;

static void *fault_malloc(size_t n)
{
    if (atomic_fetch_add(&allocations, 1) + 1 == fail_at) return NULL;
    void *p = malloc(n);
    if (p) atomic_fetch_add(&live, 1);
    return p;
}
static void *fault_calloc(size_t n, size_t s)
{
    if (atomic_fetch_add(&allocations, 1) + 1 == fail_at) return NULL;
    void *p = calloc(n, s);
    if (p) atomic_fetch_add(&live, 1);
    return p;
}
static void fault_free(void *p)
{
    if (p) atomic_fetch_sub(&live, 1);
    free(p);
}
#define malloc fault_malloc
#define calloc fault_calloc
#define free fault_free
#include "cegen/cegen_xtile.c"
#include "cegen/cegen_keys.c"
#include "cegen/cegen_store.c"
#undef malloc
#undef calloc
#undef free

/* The kernel test chooses the worker limit without an embedded Stata host. */
int cegen_threads_for(size_t n) { return n >= 262144 ? 4 : 1; }

static void cut_allocation_failures(void)
{
    double values[17], output[17];
    for (size_t i = 0; i < 17; i++) values[i] = (double)(17 - i);
    stata_variable variable = {.type = STATA_TYPE_DOUBLE, .nobs = 17};
    variable.data.dbl = values;
    stata_data data = {.nobs = 17, .nvars = 1, .vars = &variable};
    cegen_job job = {.fn = CEGEN_FN_CUT, .nsrc = 1, .nq = 1000,
                     .nobs_total = 2000, .icodes = 1};
    mock.missval = 8.98846567431158e307;
    int last_allocation = 0;
    for (int fault = 0; fault <= last_allocation; fault++)
    {
        allocations = 0;
        fail_at = fault;
        cegen_report report = {0};
        for (size_t i = 0; i < 17; i++) output[i] = -1;
        const stata_retcode rc = keys_cut(&job, &data, output, &report);
        if (!fault)
        {
            assert(rc == STATA_OK && report.ncuts == 1001);
            last_allocation = atomic_load(&allocations);
            assert(last_allocation > 0); /* else the sweep below is empty */
            /* Distinct integers: last cut at each value has this category. */
            for (size_t i = 0; i < 17; i++)
                assert(output[i] == (double)(((17 - i) * 1000 - 1) / 17));
        }
        else
        {
            assert(rc == STATA_ERR_MEMORY && report.cuts == NULL);
            for (size_t i = 0; i < 17; i++) assert(output[i] == -1);
        }
        fault_free(report.cuts);
        assert(atomic_load(&live) == 0);
    }
    printf("PASS cut kernel: dense ranks and %d allocation failures\n", last_allocation);
}

static int reference_cmp(const void *a, const void *b)
{
    const double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* The weight carries the original row so that equal values, including the
 * two signed zeros, must retain both their payload and their original order. */
static void weighted_sort_stability(void)
{
    const size_t n = 70001;
    const double pool[] = {-3.5, 0.0, 12.25, -0.0, 1e150, -1e-150};
    const size_t levels = sizeof(pool) / sizeof(pool[0]);
    double *x = malloc(n * sizeof(*x)), *w = malloc(n * sizeof(*w));
    double *tx = malloc(n * sizeof(*tx)), *tw = malloc(n * sizeof(*tw));
    size_t *counts = malloc(XT_RADIX_PASSES * XT_RADIX_SIZE * sizeof(*counts));
    assert(x && w && tx && tw && counts);
    fail_at = 0;
    for (int parallel = 0; parallel <= 1; parallel++)
    {
        for (size_t i = 0; i < n; i++)
        {
            x[i] = pool[i % levels];
            w[i] = (double)i;
        }
        if (parallel)
            assert(radix_sort_parallel(x, w, n, tx, tw, 4));
        else
            radix_sort_serial(x, w, n, tx, tw, counts);
        for (size_t i = 0; i < n; i++)
        {
            size_t row = (size_t)w[i];
            assert(row < n && memcmp(&x[i], &pool[row % levels], sizeof(*x)) == 0);
            if (i)
                assert(x[i - 1] < x[i] || (x[i - 1] == x[i] && w[i - 1] < w[i]));
        }
    }
    assert(atomic_load(&live) == 0);
    free(x); free(w); free(tx); free(tw); free(counts);
}

int main(void)
{
    const size_t sizes[] = {1, 24, 25, 1025, 262143, 262144, 300001};
    size_t checks = 0, failures = 0;
    cegen_select_ranks(NULL, 0, NULL, 0, 4);
    for (size_t s = 0; s < sizeof(sizes) / sizeof(sizes[0]); s++)
    {
        const size_t n = sizes[s];
        double *input = malloc(n * sizeof(double));
        double *sorted = malloc(n * sizeof(double));
        double *work = malloc(n * sizeof(double));
        size_t *ranks = malloc(n * sizeof(size_t));
        assert(input && sorted && work && ranks);
        for (int shape = 0; shape < 9; shape++)
        {
            uint64_t state = 1234567;
            for (size_t i = 0; i < n; i++)
            {
                state = state * UINT64_C(6364136223846793005) + 1;
                switch (shape)
                {
                case 0: input[i] = (double)(state >> 11) * 0x1p-50 - 4; break;
                case 1: input[i] = 7; break;
                case 2: input[i] = (double)(i % 3) - 1; break;
                case 3: input[i] = (double)(n - i); break;
                case 4: input[i] = (double)(i < n / 2 ? i : n - i); break;
                case 5: input[i] = i % 2 ? -0.0 : 0.0; break;
                case 6: input[i] = i % 2 ? 1e300 : -1e300; break;
                case 7: input[i] = i == 0 ? 1e300 : (double)(state % 1009); break;
                default: input[i] = (double)(state % 31) * 0x1p-1074; break;
                }
            }
            memcpy(sorted, input, n * sizeof(double));
            qsort(sorted, n, sizeof(double), reference_cmp);
            /* Adjacent and repeated-cut ranks, a dense prefix, and both ends. */
            size_t nr = 0;
            for (size_t i = 0; i < n; i++)
                if (i < 1024 || i == n / 2 || i == n - 1 || i % 997 == 0)
                    ranks[nr++] = i;
            for (int threads = 1; threads <= 4; threads += 3)
            {
                int last_allocation = 0;
                for (int fault = 0; fault <= last_allocation; fault++)
                {
                    memcpy(work, input, n * sizeof(double));
                    allocations = 0;
                    fail_at = fault;
                    cegen_select_ranks(work, n, ranks, nr, threads);
                    for (size_t j = 0; j < nr; j++)
                        assert(work[ranks[j]] == sorted[ranks[j]]);
                    assert(atomic_load(&live) == 0);
                    if (!fault) last_allocation = atomic_load(&allocations);
                    else failures++;
                    checks++;
                }
            }
        }
        free(input); free(sorted); free(work); free(ranks);
    }
    /* The large inputs allocate scratch space; without failures to inject the
     * allocation sweep tested nothing. */
    assert(failures > 0);
    printf("PASS shared selection: %zu sorted-reference checks, %zu allocation failures\n",
           checks, failures);
    weighted_sort_stability();
    cut_allocation_failures();
    return 0;
}
