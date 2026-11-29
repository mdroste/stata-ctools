/* cpsmatch matching under every allocation and publication failure. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include "cpsmatch/cpsmatch_internal.h"
#include "cpsmatch/cpsmatch_kernels.c"
#include "cpsmatch/cpsmatch_options.c"
#include "cpsmatch/cpsmatch_stats.c"
#include "cpsmatch/cpsmatch_radius.c"
#include "cpsmatch/cpsmatch_impl.c"

static ST_plugin host;
ST_plugin *_stata_ = &host;
enum
{
    N = 192
};
static double treatment[N], score[N];
static perm_idx_t observations[N];
static stata_variable columns[2];
static int stores, publish_at, publish_calls;
static double output[16][N], expected_output[16][N];
static ST_int first(void)
{
    return 1;
}
static ST_int last(void)
{
    return N;
}
static ST_boolean missing(double x)
{
    return x >= host.missval;
}
static ST_retcode store(ST_int v, ST_int row, double value)
{
    assert(v >= 0 && v < 16 && row >= 1 && row <= N);
    output[v][row-1] = value;
    stores++;
    return 0;
}
static ST_retcode scalar(char *name, double value)
{
    (void)name;
    (void)value;
    return ++publish_calls == publish_at ? 459 : 0;
}
static ST_retcode message(char *text)
{
    (void)text;
    return 0;
}
double ctools_timer_seconds(void)
{
    return 0;
}
int ctools_get_max_threads(void)
{
    return 4;
}
void ctools_filtered_data_init(ctools_filtered_data *d)
{
    memset(d, 0, sizeof(*d));
}
void ctools_filtered_data_free(ctools_filtered_data *d)
{
    (void)d;
}
stata_retcode ctools_data_load(ctools_filtered_data *d, int *v, size_t nv, size_t start, size_t end,
                               int flags)
{
    (void)v;
    (void)nv;
    (void)start;
    (void)end;
    (void)flags;
    columns[0].data.dbl = treatment;
    columns[1].data.dbl = score;
    d->data.nobs = N;
    d->data.nvars = 2;
    d->data.vars = columns;
    d->obs_map = observations;
    return STATA_OK;
}
int main(void)
{
    host.missval = 8.98846567431158e307;
    host.nobs1 = first;
    host.nobs2 = last;
    host.ismissing = missing;
    host.safestore = store;
    host.store = store;
    host.scalsave = scalar;
    host.spouterr = message;
    for (int i = 0; i < N; i++)
    {
        observations[i] = (perm_idx_t)(i + 1);
        treatment[i] = i % 2;
        score[i] = (double)(i % 17) / 17;
    }
    /* nearest neighbor, radius, and with ate: the sequential scan without
     * replacement with ties, kernel matching, and neighbor(3) with ai() */
    const char *args[] = {"1 2 0 3 4 5 192 0 1 0 0 0 .06 0 0 0",
                          "1 2 0 3 4 5 192 1 1 .1 0 0 .06 1 0 0",
                          "1 2 0 3 4 5 192 0 1 0 0 0 .06 0 1 1 ate",
                          "1 2 0 3 4 5 192 2 1 0 0 0 .1 1 0 0 ate",
                          "1 2 0 3 4 5 192 0 3 .2 0 0 .06 1 1 0 ate ai=2"};
    for (int method = 0; method < 5; method++)
    {
        calls = fail_at = stores = 0;
        assert(cpsmatch_main(args[method]) == 0 && stores > 0 && alive == 0);
        memcpy(expected_output, output, sizeof(output));
        int total = calls;
        for (int fail = 1; fail <= total; fail++)
        {
            calls = stores = 0;
            fail_at = fail;
            int failure_rc = cpsmatch_main(args[method]);
            /* Optional kernel workspaces fall back to the direct scan on
             * allocation failure. That success must preserve every result. */
            if (failure_rc == 0) {
                assert(stores > 0);
                for (int v=0; v<16; v++) for (int i=0; i<N; i++)
                    assert(fabs(output[v][i]-expected_output[v][i]) <= 1e-12*fmax(1,fabs(expected_output[v][i])));
            } else {
                assert(failure_rc == 920 && stores == 0);
            }
            assert(alive == 0);
        }
        printf("path=%d allocation failures checked=%d\n", method, total);
        fail_at = 0;
        publish_calls = 0;
        assert(cpsmatch_main(args[method]) == 0 && alive == 0);
        int publications = publish_calls;
        for (int f = 1; f <= publications; f++) {
            publish_at = f; publish_calls = 0;
            assert(cpsmatch_main(args[method]) == 459 && alive == 0);
        }
        publish_at = publish_calls = 0;
        assert(cpsmatch_main(args[method]) == 0 && alive == 0);
    }
    puts("CPSMATCH_PATHS_OOM_COMPLETE");
}
