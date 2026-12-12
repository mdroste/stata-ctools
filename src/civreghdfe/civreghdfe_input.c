#include "civreghdfe_input.h"
#include <string.h>
#include <stdio.h>

/* A scalar the wrapper always sets: a missing one is a protocol error, not a
 * value left over from the previous read. */
static ST_retcode read_required(const char *name, ST_double *value)
{
    if (SF_scal_use((char *)name, value) == 0)
        return 0;
    char msg[96];
    snprintf(msg, sizeof(msg), "civreghdfe: plugin scalar %s is not set\n", name);
    SF_error(msg);
    return 198;
}

ST_retcode civreghdfe_read_input(civreghdfe_input *input)
{
    ST_double dval = 0;
    ST_retcode rc;
    /* Read configuration scalars */
    ST_int K_endog, K_exog, K_iv, G;
    ST_int has_cluster, has_weights, weight_type;
    ST_int vce_type, maxiter, verbose;
    ST_double tolerance;

    if ((rc = read_required("__civreghdfe_K_endog", &dval)))
        return rc;
    K_endog = (ST_int)dval;
    if ((rc = read_required("__civreghdfe_K_exog", &dval)))
        return rc;
    K_exog = (ST_int)dval;
    if ((rc = read_required("__civreghdfe_K_iv", &dval)))
        return rc;
    K_iv = (ST_int)dval;
    if ((rc = read_required("__civreghdfe_G", &dval)))
        return rc;
    G = (ST_int)dval;
    /* The fit keeps per-factor state in fixed [10] arrays (fe_order,
       fe_loaded, slope_c, slope_flag, fe_absvar), so the limit holds
       for plain intercepts as well as slopes. */
    if (G < 0 || G > 10) {
        SF_error("civreghdfe: at most ten absorbed intercepts and slopes are supported\n");
        return 198;
    }
    if ((rc = read_required("__civreghdfe_has_cluster", &dval)))
        return rc;
    has_cluster = (ST_int)dval;
    ST_int has_cluster2 = 0;
    if ((rc = read_required("__civreghdfe_has_cluster2", &dval)))
        return rc;
    has_cluster2 = (ST_int)dval;
    if ((rc = read_required("__civreghdfe_has_weights", &dval)))
        return rc;
    has_weights = (ST_int)dval;
    if ((rc = read_required("__civreghdfe_weight_type", &dval)))
        return rc;
    weight_type = (ST_int)dval;
    if ((rc = read_required("__civreghdfe_vce_type", &dval)))
        return rc;
    vce_type = (ST_int)dval;
    if ((rc = read_required("__civreghdfe_maxiter", &dval)))
        return rc;
    maxiter = (ST_int)dval;
    if ((rc = read_required("__civreghdfe_tolerance", &dval)))
        return rc;
    tolerance = dval;
    if ((rc = read_required("__civreghdfe_verbose", &dval)))
        return rc;
    verbose = (ST_int)dval;
    /* nested_fe_index from .ado is no longer used — data-based detection in C handles it */

    /* New scalars for estimation method */
    ST_int est_method = 0;
    ST_double kclass_user = 0, fuller_alpha = 0;
    if ((rc = read_required("__civreghdfe_est_method", &dval)))
        return rc;
    est_method = (ST_int)dval;
    if ((rc = read_required("__civreghdfe_kclass", &dval)))
        return rc;
    kclass_user = dval;
    if ((rc = read_required("__civreghdfe_fuller", &dval)))
        return rc;
    fuller_alpha = dval;

    /* HAC parameters */
    ST_int kernel_type = 0, kiefer = 0;
    ST_double bw = 0;
    if ((rc = read_required("__civreghdfe_kernel", &dval)))
        return rc;
    kernel_type = (ST_int)dval;
    if ((rc = read_required("__civreghdfe_bw", &dval)))
        return rc;
    bw = dval;  /* ivreg2 takes a real bandwidth */
    if ((rc = read_required("__civreghdfe_kiefer", &dval)))
        return rc;
    kiefer = (ST_int)dval;

    /* tsset structure for the kernel estimators (HAC, AC, Driscoll-Kraay,
       Kiefer): ts_mode 1 = the time variable, 2 = the panel and time
       variables, passed after the weight; tdelta = tsset delta */
    ST_int ts_mode = 0;
    ST_double tdelta = 1.0;
    if (SF_scal_use("__civreghdfe_ts_mode", &dval) == 0 && dval > 0)
        ts_mode = (dval >= 2) ? 2 : 1;
    if (SF_scal_use("__civreghdfe_tdelta", &dval) == 0 && dval > 0 && !SF_is_missing(dval))
        tdelta = dval;
    ST_int ts_cols = (ts_mode == 2) ? 2 : ts_mode;

    /* DOF adjustment parameters */
    ST_int dofminus = 0, sdofminus_opt = 0, nopartialsmall = 0, center = 0;
    if ((rc = read_required("__civreghdfe_dofminus", &dval)))
        return rc;
    dofminus = (ST_int)dval;
    if ((rc = read_required("__civreghdfe_sdofminus", &dval)))
        return rc;
    sdofminus_opt = (ST_int)dval;
    if ((rc = read_required("__civreghdfe_nopartialsmall", &dval)))
        return rc;
    nopartialsmall = (ST_int)dval;
    if ((rc = read_required("__civreghdfe_center", &dval)))
        return rc;
    center = (ST_int)dval;

    /* The sample marker follows every other variable in place of an if */
    ST_int touse = 0;
    if (SF_scal_use("__civreghdfe_touse", &dval) == 0)
        touse = dval != 0;

    input->K_endog = K_endog;
    input->K_exog = K_exog;
    input->K_iv = K_iv;
    input->G = G;
    input->has_cluster = has_cluster;
    input->has_cluster2 = has_cluster2;
    input->has_weights = has_weights;
    input->weight_type = weight_type;
    input->vce_type = vce_type;
    input->maxiter = maxiter;
    input->verbose = verbose;
    input->est_method = est_method;
    input->kernel_type = kernel_type;
    input->bw = bw;
    input->kiefer = kiefer;
    input->ts_mode = ts_mode;
    input->ts_cols = ts_cols;
    input->dofminus = dofminus;
    input->sdofminus_opt = sdofminus_opt;
    input->nopartialsmall = nopartialsmall;
    input->center = center;
    input->touse = touse;
    input->tolerance = tolerance;
    input->kclass_user = kclass_user;
    input->fuller_alpha = fuller_alpha;
    input->tdelta = tdelta;

    /* Heterogeneous slopes (G <= 10 is checked above) */
    input->num_slopes = 0;
    input->dof_continuous = 1;
    if (SF_scal_use("__civreghdfe_dof_continuous", &dval) == 0)
        input->dof_continuous = dval != 0;
    input->map = 0;
    input->transform = 0;
    input->acceleration = 1;
    if (SF_scal_use("__civreghdfe_map", &dval) == 0) {
        input->map = dval != 0;
        /* The legacy values 0 (automatic) and 1 (standard MAP) require
         * no more scalar reads. Only a requested variant sends codes. */
        if (dval == 2) {
            if ((rc = read_required("__civreghdfe_transform", &dval))) return rc;
            if (!(dval >= 0 && dval <= 2 && (ST_int)dval == dval)) return 198;
            input->transform = (ST_int)dval;
            if ((rc = read_required("__civreghdfe_accel", &dval))) return rc;
            if (!(dval >= 0 && dval <= 3 && (ST_int)dval == dval)) return 198;
            input->acceleration = (ST_int)dval;
        }
    }
    input->conley_nvars = 0;
    if (SF_scal_use("__civreghdfe_conley_nvars", &dval) == 0 && dval > 0) {
        if (dval > 4 || vce_type != 1) {
            SF_error("civreghdfe: invalid vce(conley) variables\n");
            return 198;
        }
        input->conley_nvars = (ST_int)dval;
    }
    for (ST_int g = 0; g < 10; g++) {
        input->slope_flag[g] = 0;
        input->fe_absvar[g] = g + 1;
    }
    if (SF_scal_use("__civreghdfe_num_slopes", &dval) == 0 && dval > 0) {
        char name[48];
        for (ST_int g = 0; g < G; g++) {
            snprintf(name, sizeof(name), "__civreghdfe_slope_%d", (int)(g + 1));
            if ((rc = read_required(name, &dval)))
                return rc;
            input->slope_flag[g] = dval != 0;
            input->num_slopes += input->slope_flag[g];
            snprintf(name, sizeof(name), "__civreghdfe_absvar_%d", (int)(g + 1));
            if ((rc = read_required(name, &dval)))
                return rc;
            input->fe_absvar[g] = (ST_int)dval;
        }
    }
    return 0;
}
