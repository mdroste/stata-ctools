/* Full creghdfe regression with mocked Stata: allocation and output failures. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
/* Full command with mocked Stata loading/output; numerical code is production code. */
#include "../support/alloc.h"
#include "ctools_types.h"
#include "stplugin.h"
#include <math.h>
static int store_at, store_calls, scalar_at, scalar_calls, matrix_at, matrix_calls;
static ST_plugin mock;
ST_plugin *_stata_ = &mock;
static int clustered = 0, weighted = 0, mode = 0;
static ST_retcode message(char *s) { return 0; }
static ST_int one(void) { return 1; }
static ST_int obs(void) { return 12; }
static ST_int nvars(void) { return 4 + (mode == 2) + clustered + !!weighted + (mode == 2) + 2*(mode == 3); }
static ST_retcode scalar(char *k, double *v) {
    *v = 0;
    if (!strcmp(k, "__creghdfe_K"))
        *v = 2;
    else if (!strcmp(k, "__creghdfe_G"))
        *v = mode == 2 ? 2 : 1;
    else if (!strcmp(k, "__creghdfe_maxiter"))
        *v = 10000;
    else if (!strcmp(k, "__creghdfe_tolerance"))
        *v = 1e-10;
    else if (!strcmp(k, "__creghdfe_standardize"))
        *v = 1;
    else if (!strcmp(k, "__creghdfe_vce_type"))
        *v = clustered ? 2 : 0;
    else if (!strcmp(k, "__creghdfe_has_weights"))
        *v = !!weighted;
    else if (!strcmp(k, "__creghdfe_weight_type"))
        *v = weighted == 2 ? 2 : 1;
    else if (!strcmp(k, "__creghdfe_sample_idx"))
        *v = nvars();
    else if (!strcmp(k, "__creghdfe_compute_dof") || !strcmp(k, "__creghdfe_compute_groupvar"))
        *v = mode == 2;
    else if (!strcmp(k, "__creghdfe_groupvar_idx"))
        *v = mode == 2 ? nvars() - 1 : 0;
    else if (!strcmp(k, "__creghdfe_savefe") || !strcmp(k, "__creghdfe_compute_resid"))
        *v = mode==3;
    else if (!strcmp(k, "__creghdfe_savefe_idx"))
        *v = mode==3?nvars()-1:0;
    else if (!strcmp(k, "__creghdfe_resid_var_idx"))
        *v = mode==3?nvars()-2:0;
    return 0;
}
static ST_retcode read_value(ST_int v, ST_int row, double *x) {
    int i=row-1;*x=v==1?3+2*i+sin(i):i;return 0;
}
static ST_retcode save(char *k, double v) {
    if (++scalar_calls == scalar_at)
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
static ST_retcode mat(char *k, ST_int i, ST_int j, double x) {
    if (++matrix_calls == matrix_at)
        return 459;
    output_record(k, i, j, x);
    return 0;
}
static ST_boolean missing(double x) { return x >= 8.98846567431158e307; }
int ctools_get_max_threads(void) { return 1; }
int ctools_get_max_threads_used(void) { return 1; }
int ctools_get_num_procs(void) { return 1; }
double ctools_timer_seconds(void) { return 0; }
void ctools_filtered_data_init(ctools_filtered_data *d) { memset(d, 0, sizeof(*d)); }
void stata_data_free(stata_data *d) {
    for (size_t j = 0; j < d->nvars; j++)
        free(d->vars[j].data.dbl);
    free(d->vars);
    memset(d, 0, sizeof(*d));
}
void ctools_filtered_data_free(ctools_filtered_data *d) {
    stata_data_free(&d->data);
    free(d->obs_map);
    d->obs_map = NULL;
}
stata_retcode ctools_data_load(ctools_filtered_data *d, int *v, size_t n, size_t s, size_t e,
                               int f) {
    d->data.vars = calloc(n, sizeof(stata_variable));
    if (!d->data.vars)
        return STATA_ERR_MEMORY;
    d->data.nvars = n;
    d->data.nobs = 12;
    d->obs_map = malloc(12 * sizeof(perm_idx_t));
    if (!d->obs_map)
        return STATA_ERR_MEMORY;
    for (int i = 0; i < 12; i++)
        d->obs_map[i] = i + 1;
    for (size_t j = 0; j < n; j++) {
        d->data.vars[j].nobs = 12;
        d->data.vars[j].type = STATA_TYPE_DOUBLE;
        double *p = malloc(12 * sizeof(double));
        d->data.vars[j].data.dbl = p;
        if (!p)
            return STATA_ERR_MEMORY;
        for (int i = 0; i < 12; i++)
            p[i] = j == 0                              ? (mode == 1 ? 7 : 3 + 2 * i + sin(i))
                   : j == 1                            ? i
                   : j == 2                            ? i % 3
                   : j == 3 && mode == 2               ? i % 2
                   : j == 3 + (mode == 2) && clustered ? i % 4
                                                       : (weighted == 2 ? 300000000 : 1);
    }
    return STATA_OK;
}
/* No release session in these tests: production frees at once too. */
void ctools_filtered_data_release(ctools_filtered_data *d) { ctools_filtered_data_free(d); }
/* creghdfe returns the loaded variables several at a time, and some of them
 * before the others (creghdfe_regress.c, STEP 5-7) */
void stata_variable_free(stata_variable *v) {
    free(v->data.dbl);
    memset(v, 0, sizeof(*v));
}
void stata_data_free_threaded(stata_data *d) { stata_data_free(d); }
#include "creghdfe/creghdfe_hdfe.c"
#include "creghdfe/creghdfe_regress.c"
#include "hdfe/hdfe_missing.c"
#include "creghdfe/creghdfe_result.c"
#include "creghdfe/creghdfe_input.c"
#include "creghdfe/creghdfe_core.c"
#include "hdfe/hdfe_fe_recover.c"
#include "hdfe/hdfe_indiv.c"
#include "hdfe/hdfe_solver.c"
#include "hdfe/hdfe_coef_core.c"
#include "hdfe/hdfe_coef.c"
#include "hdfe/hdfe_coef_multi.c"
#include "hdfe/hdfe_coef_lap.c"
#include "hdfe/hdfe_remap.c"
#include "hdfe/hdfe_sample.c"
#include "creghdfe/creghdfe_vce.c"
#include "ctools_hdfe_utils.c"
#include "ctools_matrix.c"
#include "ctools_ols.c"
#include "ctools_spi.c"
/* vce(conley) */
#include "ctools_conley.c"
#include "cgeonear/cgeo_math.c"
/* No helper pool: creghdfe runs its count jobs and its columns inline, and
 * prepares nothing for the projection ahead of them, as it does when the
 * pool cannot start. */
ctools_persistent_pool *ctools_get_global_pool(void) { return NULL; }
int ctools_persistent_pool_submit_batch(ctools_persistent_pool *pool, ctools_thread_func func,
                                        void *args, size_t count, size_t arg_size) {
    (void)pool; (void)func; (void)args; (void)count; (void)arg_size;
    return -1;
}
int ctools_persistent_pool_submit(ctools_persistent_pool *pool, ctools_thread_func func,
                                  void *arg) {
    (void)pool; (void)func; (void)arg;
    return -1;
}
int ctools_persistent_pool_wait(ctools_persistent_pool *pool) { (void)pool; return 0; }
int main(int argc, char **argv) {
    store_at = argc > 5 ? atoi(argv[5]) : 0;
    scalar_at = argc > 6 ? atoi(argv[6]) : 0;
    matrix_at = argc > 7 ? atoi(argv[7]) : 0;
    fail_at = argc > 1 ? atoi(argv[1]) : 0;
    clustered = argc > 2 ? atoi(argv[2]) : 1;
    weighted = argc > 3 ? atoi(argv[3]) : 1;
    mode = argc > 4 ? atoi(argv[4]) : 0;
    mock.nobs1 = one;
    mock.nobs2 = obs;
    mock.nobs = obs;
    mock.nvars = nvars;
    mock.scalaruse = scalar;
    mock.scalsave = save;
    mock.spouterr = message;
    mock.spoutsml = message;
    mock.safevdata = read_value;
    mock.vdata = read_value;
    mock.safestore = store;
    mock.matstore = mat;
    mock.safematstore = mat;
    mock.ismissing = missing;
    mock.missval = 8.98846567431158e307;
    int rc = do_full_regression(0, NULL);
    cleanup_state();
    int first_rc = rc, first_calls = calls;
    unsigned long long first_digest = output_digest;
    assert(alive == 0);
    fail_at = 0;
    store_at = scalar_at = matrix_at = 0;
    calls = 0;
    assert(do_full_regression(0, NULL) == 0);
    assert(alive == 0);
    rc = first_rc;
    calls = first_calls;
    printf("rc=%d allocations=%d alive=%d digest=%016llx\n", rc, calls, alive, first_digest);
    leftovers();
    assert(alive == 0);
    return 0;
}
