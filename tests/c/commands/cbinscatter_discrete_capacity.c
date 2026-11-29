/* discrete refuses more distinct values than the result matrix holds before
 * the per-bin accumulators are allocated: only the O(N) argsort is. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include "cbinscatter/cbinscatter_bins.c"
static ST_boolean missing(ST_double z) { return z >= mock.missval; }
int main(void) {
    setup(); mock.ismissing = missing;
    enum { N = 100000 };
    ST_double *x = (ST_double *)malloc(N * sizeof(ST_double));
    ST_double *y = (ST_double *)malloc(N * sizeof(ST_double));
    assert(x && y);
    for (ST_int i = 0; i < N; i++) { x[i] = (ST_double)((i * 7919) % N); y[i] = i % 3; }
    ByGroupResult group;
    memset(&group, 0, sizeof(group));
    size_t before = live_bytes;
    peak_bytes = live_bytes;
    assert(compute_bins_discrete(y, x, NULL, N, 0, 500, &group, NULL) == CBINSCATTER_ERR_CAPACITY);
    assert(peak_bytes - before <= (size_t)N * sizeof(ST_int));
    assert(live_bytes == before && group.bins == NULL && group.num_bins == 0);
    /* Within capacity, including exactly at it, the bins are computed */
    for (ST_int i = 0; i < N; i++) x[i] = i % 5;
    assert(compute_bins_discrete(y, x, NULL, N, 0, 4, &group, NULL) == CBINSCATTER_ERR_CAPACITY);
    assert(compute_bins_discrete(y, x, NULL, N, 0, 5, &group, NULL) == CBINSCATTER_OK);
    assert(group.num_bins == 5 && group.bins[0].n_obs == N / 5 && group.bins[4].x_mean == 4);
    free(group.bins);
    free(x);
    free(y);
    assert(alive == 0);
    return 0;
}
