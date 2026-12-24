/* Full IV command: injected allocations must fail cleanly or preserve estimates. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include "../support/alloc.h"
#include "ctools_alloc.h"
#include "ctools_types.h"
#include "stplugin.h"
#include <math.h>

static ST_plugin host;
ST_plugin *_stata_ = &host;
enum
{
    OBS = 40
};
static int weighted, two_fe, singleton;
static int save_at, save_calls; /* nonzero: the save_at-th scalar save fails */
static const char *missing_scalar; /* reported as not set, its destination untouched */
static double coefficient, variance, sample_size;
static ST_retcode message(char *s)
{
    (void)s;
    return 0;
}
static ST_int one(void)
{
    return 1;
}
static ST_int obs(void)
{
    return OBS;
}
static ST_retcode scalar(char *key, double *value)
{
    if (missing_scalar && !strcmp(key, missing_scalar))
        return 111;
    *value = 0;
    if (!strcmp(key, "__civreghdfe_K_endog") || !strcmp(key, "__civreghdfe_K_iv"))
        *value = 1;
    else if (!strcmp(key, "__civreghdfe_G"))
        *value = 1 + two_fe;
    else if (!strcmp(key, "__civreghdfe_has_weights"))
        *value = weighted;
    else if (!strcmp(key, "__civreghdfe_weight_type"))
        *value = 1;
    else if (!strcmp(key, "__civreghdfe_maxiter"))
        *value = 10000;
    else if (!strcmp(key, "__civreghdfe_tolerance"))
        *value = 1e-10;
    return 0;
}
static ST_retcode save(char *key, double value)
{
    if (save_at && ++save_calls == save_at)
        return 459;
    if (!strcmp(key, "__civreghdfe_N"))
        sample_size = value;
    return 0;
}
static ST_retcode matrix(char *key, ST_int row, ST_int col, double value)
{
    (void)row;
    (void)col;
    if (!strcmp(key, "__civreghdfe_b"))
        coefficient = value;
    if (!strcmp(key, "__civreghdfe_V"))
        variance = value;
    return 0;
}
static ST_int absent_matrix(char *name)
{
    (void)name;
    return 0;
}
static ST_boolean missing(double x)
{
    return x >= 8.98846567431158e307;
}
int ctools_get_max_threads(void)
{
    return 1;
}
int ctools_get_max_threads_used(void)
{
    return 1;
}
int ctools_get_num_procs(void)
{
    return 1;
}
double ctools_timer_seconds(void)
{
    return 0;
}
void ctools_filtered_data_init(ctools_filtered_data *data)
{
    memset(data, 0, sizeof(*data));
}
void ctools_filtered_data_free(ctools_filtered_data *data)
{
    for (size_t j = 0; j < data->data.nvars; j++)
        free(data->data.vars[j].data.dbl);
    free(data->data.vars);
    ctools_aligned_free(data->obs_map);
    memset(data, 0, sizeof(*data));
}
stata_retcode ctools_data_load(ctools_filtered_data *data, int *indices, size_t n, size_t start,
                               size_t end, int flags)
{
    (void)indices;
    (void)start;
    (void)end;
    (void)flags;
    data->data.vars = calloc(n, sizeof(stata_variable));
    if (!data->data.vars)
        return STATA_ERR_MEMORY;
    data->data.nvars = n;
    data->data.nobs = OBS;
    data->obs_map = ctools_cacheline_alloc(OBS * sizeof(perm_idx_t));
    if (!data->obs_map)
        return STATA_ERR_MEMORY;
    for (int i = 0; i < OBS; i++)
        data->obs_map[i] = i + 1;
    for (size_t j = 0; j < n; j++)
    {
        double *p = malloc(OBS * sizeof(double));
        data->data.vars[j].data.dbl = p;
        if (!p)
            return STATA_ERR_MEMORY;
        data->data.vars[j].nobs = OBS;
        data->data.vars[j].type = STATA_TYPE_DOUBLE;
        for (int i = 0; i < OBS; i++)
        {
            double z = sin(0.7 * i) + 0.1 * i;
            double x = z + cos(1.3 * i);
            p[i] = j == 0             ? 2 * x + 3 * (i % 4) + sin(2.1 * i)
                   : j == 1           ? x
                   : j == 2           ? z
                   : j == 3           ? (singleton && (i == 3 || i == 18) ? 100 + i : i % 4)
                   : j == 4 && two_fe ? (i / 3) % 3
                                      : 1 + (i % 3);
        }
    }
    return STATA_OK;
}
/* No release session in these tests: production frees at once too. */
void ctools_filtered_data_release(ctools_filtered_data *data)
{
    ctools_filtered_data_free(data);
}
/* These cases ask for no residual variable, so nothing is stored; a call
 * would be a change in that, reported as a failed write. */
stata_retcode ctools_store_filtered_rowpar(double *values, size_t n_filtered, int var_idx,
                                           perm_idx_t *obs_map)
{
    (void)values;
    (void)n_filtered;
    (void)var_idx;
    (void)obs_map;
    return STATA_ERR_STATA_WRITE;
}

/* civreghdfe hands the loaded variables back one at a time when it can, and
 * runs its columns beside the projection's preparation on the helper pool */
void stata_variable_free(stata_variable *v)
{
    free(v->data.dbl);
    memset(v, 0, sizeof(*v));
}
#include "ctools_threads.h"
/* No helper pool: the loaded variables go back at once, and the columns run
 * inline with nothing prepared ahead of them, as when the pool cannot start. */
ctools_persistent_pool *ctools_get_global_pool(void)
{
    return NULL;
}
int ctools_persistent_pool_submit_batch(ctools_persistent_pool *pool, ctools_thread_func func,
                                        void *args, size_t count, size_t arg_size)
{
    (void)pool;
    (void)func;
    (void)args;
    (void)count;
    (void)arg_size;
    return -1;
}
int ctools_persistent_pool_wait(ctools_persistent_pool *pool)
{
    (void)pool;
    return 0;
}

#include "civreghdfe/civreghdfe_impl.c"
#include "civreghdfe/civreghdfe_result.c"
#include "civreghdfe/civreghdfe_input.c"
#include "civreghdfe/civreghdfe_estimate.c"
#include "civreghdfe/civreghdfe_matrix.c"
#include "civreghdfe/civreghdfe_omega.c"
#include "civreghdfe/civreghdfe_tests.c"
#include "civreghdfe/civreghdfe_vce.c"
#include "civreghdfe/civreghdfe_ffirst.c"
/* vce(conley) (civreghdfe_vce.c) */
#include "ctools_conley.c"
#include "cgeonear/cgeo_math.c"
#include "creghdfe/creghdfe_hdfe.c"
#include "hdfe/hdfe_fe_recover.c"
#include "hdfe/hdfe_solver.c"
#include "hdfe/hdfe_coef_core.c"
#include "hdfe/hdfe_coef.c"
#include "hdfe/hdfe_coef_multi.c"
#include "hdfe/hdfe_coef_lap.c"
#include "hdfe/hdfe_remap.c"
#include "hdfe/hdfe_sample.c"
#include "ctools_hdfe_utils.c"
#include "ctools_matrix.c"
#include "ctools_ols.c"
#include "ctools_spi.c"

int main(int argc, char **argv)
{
    int failure = argc > 1 ? atoi(argv[1]) : 0;
    weighted = argc > 2 ? atoi(argv[2]) : 0;
    two_fe = argc > 3 ? atoi(argv[3]) : 0;
    singleton = argc > 4 ? atoi(argv[4]) : 0;
    int save_failure = argc > 5 ? atoi(argv[5]) : 0;
    const char *unset_scalar = argc > 6 ? argv[6] : NULL;
    host.nobs1 = one;
    host.nobs2 = obs;
    host.nobs = obs;
    host.scalaruse = scalar;
    host.scalsave = save;
    host.spouterr = message;
    host.spoutsml = message;
    host.matstore = matrix;
    host.safematstore = matrix;
    host.rowsof = absent_matrix;
    host.colsof = absent_matrix;
    host.ismissing = missing;
    host.missval = 8.98846567431158e307;
    assert(do_iv_regression() == 0);
    assert(alive == 0 && iv_state == NULL);
    double expected_b = coefficient, expected_v = variance, expected_n = sample_size;
    int allocations = calls;
    fail_at = failure;
    calls = 0;
    save_at = save_failure;
    save_calls = 0;
    missing_scalar = unset_scalar;
    coefficient = variance = sample_size = NAN;
    int rc = do_iv_regression();
    printf("failure=%d rc=%d allocations=%d alive=%d b=%.17g expected=%.17g\n", failure, rc,
           allocations, alive, coefficient, expected_b);
    leftovers();
    fflush(stdout);
    assert(alive == 0 && iv_state == NULL);
    /* A failed scalar save is the command's status, never ignored; a
       configuration scalar that is not set is an error, not the value of the
       scalar read before it */
    if (missing_scalar)
        assert(rc == 198);
    else if (save_at)
        assert(rc == 459);
    else if (rc == 0)
    {
        assert(fabs(coefficient - expected_b) < 1e-10);
        assert(fabs(variance - expected_v) < 1e-10);
        assert(sample_size == expected_n);
    }
    else
        assert(rc == 920);
    /* A failed command must not contaminate the next command in the same host. */
    fail_at = 0;
    save_at = 0;
    missing_scalar = NULL;
    assert(do_iv_regression() == 0);
    assert(alive == 0 && iv_state == NULL);
    assert(fabs(coefficient - expected_b) < 1e-10);
    return 0;
}
