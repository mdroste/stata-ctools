/* Full crangestat with mocked Stata: allocation, bound and publication failures. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
/* Full command with mocked Stata loading/output; numerical code is production code. */
#include "../support/alloc.h"
#include "ctools_types.h"
#include "ctools_parse.c"
#include "stplugin.h"
#include <math.h>
static int store_at, store_calls;
static ST_plugin mock;
ST_plugin *_stata_ = &mock;
static ST_int one(void) { return 1; }
static ST_int nvars(void) { return 7; }
static ST_int obs(void) { return 12; }
static ST_boolean selected(int i) { return 1; }
static int save_at, save_calls, save_rc;
static ST_retcode save(char *k, double v) {
    if (++save_calls == save_at)
        return save_rc;
    output_record(k, 0, 0, v);
    return 0;
}
/* The default path's windows are the row itself; the general path's
 * (excludeby() and weights) are not checked here */
static int general_mode;
static ST_retcode store(ST_int v, ST_int i, double x) {
    assert(general_mode || x == (i - 1) % 10);
    if (__atomic_add_fetch(&store_calls, 1, __ATOMIC_RELAXED) == store_at)
        return 459;
    output_record("", v, i, x);
    return 0;
}
/* Weighted mean, min and median over whole by-groups (64 rows: prefix sums,
 * sparse tables and pairs), leaving out rows of the same class */
static const char *general_args =
    "3 3 1 2 3 4 4 5 6 7 1 1 3 7 0 0 1 3 low=0 high=0 low_miss high_miss wtype=1 wsrc=2 nexcl=1";
int ctools_get_max_threads(void) { return 8; }
double ctools_timer_seconds(void) { return 0; }
void ctools_error(const char *a, const char *b, ...) {}
void ctools_error_alloc(const char *a) {}
void ctools_msg(const char *a, const char *b, ...) {}
void ctools_filtered_data_init(ctools_filtered_data *d) { memset(d, 0, sizeof(*d)); }
void ctools_filtered_data_free(ctools_filtered_data *d) {
    for (size_t j = 0; j < d->data.nvars; j++)
        free(d->data.vars[j].data.dbl);
    free(d->data.vars);
    free(d->data.sort_order);
    free(d->obs_map);
    memset(d, 0, sizeof(*d));
}
stata_retcode ctools_data_load(ctools_filtered_data *d, int *v, size_t n, size_t s, size_t e,
                               int f) {
    int N = 512;
    d->data.vars = calloc(n, sizeof(stata_variable));
    if (!d->data.vars)
        return STATA_ERR_MEMORY;
    d->data.nvars = n;
    d->data.nobs = N;
    d->data.sort_order = malloc(N * sizeof(perm_idx_t));
    d->obs_map = malloc(N * sizeof(perm_idx_t));
    if (!d->obs_map || !d->data.sort_order)
        return STATA_ERR_MEMORY;
    for (int i = 0; i < N; i++) {
        d->obs_map[i] = i + 1;
        d->data.sort_order[i] = i;
    }
    for (size_t j = 0; j < n; j++) {
        stata_variable *q = d->data.vars + j;
        q->type = STATA_TYPE_DOUBLE;
        q->nobs = N;
        q->data.dbl = malloc(N * sizeof(double));
        if (!q->data.dbl)
            return STATA_ERR_MEMORY;
        for (int i = 0; i < N; i++)
            q->data.dbl[i] = j == 0 ? i / 64 : j == 1 ? i % 64 : i % 10;
    }
    return STATA_OK;
}
stata_retcode ctools_sort_dispatch(stata_data *d, int *v, size_t n, sort_algorithm_t a) {
    return STATA_OK;
}
stata_retcode ctools_apply_permutation(stata_data *d) { return STATA_OK; }

#include "crangestat/crangestat_impl.c"
#include "crangestat/crangestat_kernels.c"
#include "crangestat/crangestat_reg.c"
#include "crangestat/crangestat_general.c"
#include "ctools_order.c"
int main(int argc, char **argv) {
    store_at = argc > 2 ? atoi(argv[2]) : 0;
    fail_at = argc > 1 ? atoi(argv[1]) : 0;
    mock.nobs1 = one;
    mock.nobs2 = obs;
    mock.nobs = obs;
    mock.nvars = nvars;
    mock.selobs = selected;
    mock.scalsave = save;
    mock.safestore = store;
    mock.store = store;
    mock.missval = 8.98846567431158e307;
    int rc = crangestat_main("2 2 1 2 3 4 5 6 1 3 4 0 1 low=0 high=0");
    /* the general path, under the same allocation failures */
    if (rc == 0) {
        general_mode = 1;
        rc = crangestat_main(general_args);
        general_mode = 0;
    }
    int first_rc = rc, first_calls = calls;
    unsigned long long first_digest = output_digest;
    assert(alive == 0);
    fail_at = 0;
    store_at = 0;
    calls = 0;
    assert(crangestat_main("2 2 1 2 3 4 5 6 1 3 4 0 1 low=0 high=0") == 0);
    assert(alive == 0);
    general_mode = 1;
    assert(crangestat_main(general_args) == 0);
    general_mode = 0;
    assert(alive == 0);
    /* The timing scalars are published only for verbose. */
    save_calls = 0; save_at = 1; save_rc = 459;
    assert(crangestat_main("2 2 1 2 3 4 5 6 1 3 4 0 1 low=0 high=0") == 0);
    assert(alive == 0 && save_calls == 0);
    /* Publication errors and Break must reach the ado rollback. */
    for (int code = 0; code < 2; code++) for (int fault = 1; fault <= 11; fault++) {
        save_calls = 0; save_at = fault; save_rc = code ? 1 : 459;
        assert(crangestat_main("2 2 1 2 3 4 5 6 1 3 4 0 1 low=0 high=0 verbose") == save_rc);
        assert(alive == 0 && save_calls == fault);
    }
    save_at = 0;
    const char *bad[] = {"", "lowsrc=0", "highsrc=0", "lowsrc=-1 highsrc=0",
        "lowsrc=2 highsrc=0", "lowsrc=0 highsrc=100", "lowsrc=1e100 highsrc=0",
        "lowsrc=0 highsrc=0.5", "lowsrc=NaN highsrc=0", "lowsrc=2147483648 highsrc=0"};
    for (size_t j = 0; j < sizeof(bad)/sizeof(bad[0]); j++) {
        char args[256]; snprintf(args, sizeof(args),
            "2 2 1 2 3 4 5 6 1 3 4 0 1 low=0 high=0 varbounds %s", bad[j]);
        int before = calls;
        assert(crangestat_main(args) == 198 && alive == 0 && calls == before);
    }
    rc = first_rc;
    calls = first_calls;
    printf("rc=%d calls=%d alive=%d digest=%016llx\n", rc, calls, alive, first_digest);
    leftovers();
    assert(alive == 0);
    return 0;
}
