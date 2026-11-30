/*
 * cppmlhdfe_fit.h
 *
 * The PPML fit's numerical phases without the Stata SPI, shared by the full
 * fit (do_ppml_regression) and the bootstrap replicates:
 * the IRLS loop, the final
 * projection and collinearity check, and the final solve. Arrays are the
 * caller's; the functions hand back the ones they allocate in the io
 * struct, also on failure, for the caller to free.
 * Part of the ctools Stata plugin suite
 */

#ifndef CPPMLHDFE_FIT_H
#define CPPMLHDFE_FIT_H

#include "cppmlhdfe_internal.h"

typedef struct
{
    /* Inputs */
    int report;               /* SF_error / SF_display messages (full fit only) */
    int iteration_log;        /* ppmlhdfe's iteration log */
    const PPML_Options *options;
    HDFE_State *S;            /* factors on the sample, IRLS weights */
    ST_double *y, *X;         /* N standardized outcomes, N x K_x regressors */
    const ST_double *offset;  /* N, or NULL */
    const ST_double *w_user;  /* N user weights, or NULL */
    ST_double user_weight_scale, tolerance, irls_tol, stdev_y, inner_tol_override;
    ST_int N, K_x, K_aug, G, irls_maxiter, num_threads, verbose;
    ST_int has_weights, weight_type;
    ST_int K_irls;            /* regressors in IRLS after the collinearity pre-pass */
    /* When positive: aug_copy's regressor columns hold X less the fixed
     * effects at the starting weights, projected to this tolerance (the
     * pre-pass's); the first iteration then projects the working variable
     * only. 0 (a zeroed io): the loop partials everything itself. */
    ST_double x_partialled_tol;
    /* What the fit's projections keep between them (cppmlhdfe_internal.h),
     * or NULL: every projection then stands alone. The caller owns it, and
     * the factors of S must stay as they are while it is in use. */
    ppml_projection *kept;
    /* The unrounded X'WX (K x K) and X'Wz of the last iteration's solve, over
     * the columns normal_cols (normal_K of them; NULL cols: the first
     * normal_K), valid while aug_copy and the weights they were summed from
     * stand. NULL: not kept. */
    dd_real *normal_xtx, *normal_xty;
    const ST_int *normal_cols;
    ST_int normal_K;
    int normal_valid;
    /* N, or NULL: a second weight array, into which the means' pass forms the
     * next weights (not with separation(mu)); the loop then swaps the two,
     * and irls_w (and S->weights) is the current one when it returns */
    ST_double *irls_w_next;
    ST_int *irls_keep_idx;    /* their columns, or NULL for all */
    /* Workspace (caller's) */
    ST_double *mu, *eta, *irls_w, *z_orig, *aug_copy, *previous_working;
    ST_double *xtx, *xty, *irls_beta, *inv_xx, *xb_work, *fe_work;
    ST_double *xtx_k, *xty_k, *beta_k, *inv_xx_k;
    ST_int *sep_m;
    /* ppml_irls_loop */
    ST_double *beta_prev, *eta_refit, *eta_refit_prev;
    ST_int iterations, converged;
    ST_double deviance, subiterations, target_inner_tol;
    /* seconds of the loop by step, for the verbose timing table: the working
     * variable, the fixed-effect projections, the weighted least squares
     * solve, and the update of eta, mu, deviance and weights */
    double time_working, time_partial, time_solve, time_update;
    /* ppml_final_collinear */
    ST_int *is_collinear;
    ST_int num_collinear, K_keep;
    /* ppml_final_solve */
    ST_int *keep_idx;
    ST_double *beta_final, *w_reg, *xtx_keep, *xty_keep, *inv_xx_final, *V_keep;
    dd_real *xty_dd;
    ST_double N_ref, rss;
    /* the final means' deviance sum, twice sum(w d), in the units of the fit
     * and before the user weights' scale */
    ST_double deviance_raw;
    /* Input, may be NULL: N values that receive the residual of the final
     * regression, partialled z less the partialled regressors times b, each
     * row a double-double sum (what the sandwich reads). It is written in
     * the pass that sums e(rss). */
    ST_double *resid_out;
} ppml_irls_io;

ST_retcode ppml_irls_loop(ppml_irls_io *io);
ST_retcode ppml_final_collinear(ppml_irls_io *io);
ST_retcode ppml_final_solve(ppml_irls_io *io);

/* Minimum-norm fixed-effect coefficients of d (N, overwritten) on the
 * factors of S with its weights, by CGLS from zero: alpha[g] holds
 * S->factors[g].num_levels zeros on entry. Returns 0, 430 (not converged
 * within S->maxiter) or 920. */
int ppml_fe_minnorm(HDFE_State *S, double *d, double **alpha, int report);

#endif /* CPPMLHDFE_FIT_H */
