/* Full csample and cbsample with mocked Stata: allocation and store failures. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
/* Full command with mocked Stata loading/output; numerical code is production code. */
#include "../support/alloc.h"
#include "ctools_types.h"
#include "ctools_parse.c"
#include "ctools_group.c"
#include "stplugin.h"
#include <math.h>
static int store_at, store_calls, publish_at, publish_calls;
static ST_plugin mock;
ST_plugin *_stata_ = &mock;
static ST_int one(void) { return 1; }
static ST_int obs(void) { return 12; }
static ST_boolean selected(int i) { return 1; }
static ST_retcode save(char *k, double v) {
    if (++publish_calls == publish_at)
        return 459;
    output_record(k, 0, 0, v);
    return 0;
}
static ST_retcode store(ST_int v, ST_int i, double x) {
    if (++store_calls == store_at)
        return 459;
    output_record("", v, i, x);
    return 0;
}
int ctools_get_max_threads(void) { return 8; }
double ctools_timer_seconds(void) { return 0; }
void ctools_error(const char *a, const char *b, ...) {}
void ctools_error_alloc(const char *a) {}
void ctools_msg(const char *a, const char *b, ...) {}
void ctools_filtered_data_init(ctools_filtered_data *d) { memset(d, 0, sizeof(*d)); }
void ctools_filtered_data_free(ctools_filtered_data *d) {}
stata_retcode ctools_data_load(ctools_filtered_data *d, int *v, size_t n, size_t s, size_t e,
                               int f) {
    abort();
}
/* These cases exercise unmarked draws. An unexpected marker read is a failure. */
stata_retcode ctools_data_select(ctools_filtered_data *d, size_t first, size_t last, int flags) {
    (void)d; (void)first; (void)last; (void)flags;
    abort();
}
stata_retcode ctools_sort_dispatch(stata_data *d, int *v, size_t n, sort_algorithm_t a) { abort(); }
stata_retcode ctools_apply_permutation(stata_data *d) { abort(); }
/* csample's compaction of a small sample; these cases do not ask for it */
stata_retcode ctools_data_store(stata_data *d, size_t obs1) { abort(); }
#ifdef BOOTSTRAP
#include "cbsample/cbsample_impl.c"
#else
#include "csample/csample_impl.c"
#endif
int main(int argc, char **argv) {
    publish_at = argc > 3 ? atoi(argv[3]) : 0;
    store_at = argc > 2 ? atoi(argv[2]) : 0;
    fail_at = argc > 1 ? atoi(argv[1]) : 0;
    mock.nobs1 = one;
    mock.nobs2 = obs;
    mock.nobs = obs;
    mock.nvars = one;
    mock.selobs = selected;
    mock.scalsave = save;
    mock.safestore = store;
    mock.store = store;
#ifdef BOOTSTRAP
    int rc = cbsample_main("1 0 0 n=6 seedhi=1 seedlo=2");
#else
    int rc = csample_main("1 0 count=6 seedhi=1 seedlo=2");
#endif
    assert(alive == 0);
    /* Even with eight configured workers, one group gets one RNG/workspace. */
#ifdef BOOTSTRAP
    assert(peak_bytes <= 700);
#else
    assert(peak_bytes <= 512);
#endif
    if (store_at)
        assert(rc == 459);
    if (publish_at) assert(rc == 459);
    printf("rc=%d allocations=%d alive=%d digest=%016llx\n", rc, calls, alive, output_digest);
    leftovers();
    assert(alive == 0);
    return 0;
}
