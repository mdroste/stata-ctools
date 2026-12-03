/*
    civreghdfe_estimate.h
    Core IV Estimation: 2SLS, LIML, Fuller, GMM2S, CUE

    This module implements the k-class family of IV estimators.
    VCE computation is handled separately in civreghdfe_vce.c
*/

#ifndef CIVREGHDFE_ESTIMATE_H
#define CIVREGHDFE_ESTIMATE_H

#include "../stplugin.h"
#include "../ctools_types.h"
#include "civreghdfe_omega.h"

/*
    Estimation method constants
*/
#define CIVREGHDFE_EST_2SLS   0
#define CIVREGHDFE_EST_LIML   1
#define CIVREGHDFE_EST_FULLER 2
#define CIVREGHDFE_EST_KCLASS 3
#define CIVREGHDFE_EST_GMM2S  4
#define CIVREGHDFE_EST_CUE    5

/*
    IV Estimation context - holds pre-computed matrices for estimation
*/
typedef struct {
    /* Input dimensions */
    ST_int N;           /* Number of observations */
    ST_int K_exog;      /* Number of exogenous regressors */
    ST_int K_endog;     /* Number of endogenous regressors */
    ST_int K_iv;        /* Number of instruments (must >= K_exog + K_endog) */
    ST_int K_total;     /* K_exog + K_endog */

    /* Weights */
    const ST_double *weights;
    ST_int weight_type; /* 0=none, 1=aweight, 2=fweight, 3=pweight */

    /* Original data (not owned, do not free) */
    const ST_double *Z;     /* Instruments (N x K_iv) - needed for GMM2S/CUE */
    const ST_double *y;     /* Dependent variable (N x 1) */

    /* Pre-computed matrices (owned by context, freed in ivest_free_context) */
    ST_double *ZtZ;         /* Z'Z (K_iv x K_iv) */
    ST_double *ZtZ_inv;     /* (Z'Z)^-1 (K_iv x K_iv) */
    ST_double *ZtX;         /* Z'X (K_iv x K_total) */
    ST_double *Zty;         /* Z'y (K_iv x 1) */
    ST_double *XtPzX;       /* X'P_Z X (K_total x K_total) */
    ST_double *XtPzy;       /* X'P_Z y (K_total x 1) */
    ST_double *temp_kiv_ktotal; /* Temp storage: (Z'Z)^-1 Z'X (K_iv x K_total) */

    /* Combined data arrays (owned by context) */
    const ST_double *X_all; /* [X_exog, X_endog] (N x K_total) */

    /* Estimation method parameters */
    ST_int est_method;      /* CIVREGHDFE_EST_* constant */
    ST_double kclass_user;  /* User-specified k for kclass */
    ST_double fuller_alpha; /* Fuller modification parameter */

    /* Moment covariance of the chosen VCE (CUE weighting matrix) */
    const civ_omega *om;

    /* Verbose output */
    ST_int verbose;

    /* Messages allowed (0 in bootstrap replicates, which run on worker
       threads and may not call the SPI) */
    int report;

    /* Set by the CUE objective when memory runs out (stops the optimizer) */
    int alloc_failed;
} IVEstContext;

/*
    Compute GMM2S (two-step efficient GMM) estimator.

    Uses the optimal weighting matrix W = S^-1, where S is the moment
    covariance of the chosen VCE built from the first-step (2SLS) residuals
    (civ_omega_build: robust, cluster, two-way, HAC, AC, Driscoll-Kraay or
    Kiefer), as ivreg2's s_egmm.

    Parameters:
    - ctx: Initialized estimation context
    - y: Dependent variable
    - S: First-step moment covariance (K_iv x K_iv, raw)
    - beta: Output coefficients
    - resid: Output residuals
    - XZWZX_inv_out: Output GMM Hessian inverse (K_total x K_total), may be NULL

    Returns STATA_OK on success.
*/
ST_retcode ivest_compute_gmm2s(
    IVEstContext *ctx,
    const ST_double *y,
    const ST_double *S,
    ST_double *beta,
    ST_double *resid,
    ST_double *XZWZX_inv_out
);

/*
    Compute CUE (Continuously Updated Estimator).

    Minimizes J(b) = g(b)' S(b)^-1 g(b), where S(b) is the moment covariance
    of the chosen VCE (ctx->om) evaluated at the residuals of b.

    Parameters:
    - ctx: Initialized estimation context (ctx->om set)
    - y: Dependent variable
    - initial_beta: Starting point from 2SLS/GMM2S
    - beta: Output coefficients
    - resid: Output residuals
    - max_iter: Maximum iterations
    - tol: Convergence tolerance
    - XZWZX_inv_out: Output final CUE Hessian inverse (K_total x K_total), may be NULL

    Returns STATA_OK on success.
*/
ST_retcode ivest_compute_cue(
    IVEstContext *ctx,
    const ST_double *y,
    const ST_double *initial_beta,
    ST_double *beta,
    ST_double *resid,
    ST_int max_iter,
    ST_double tol,
    ST_double *XZWZX_inv_out
);

/*
    Columns selected by orthog(), endogtest() and redundant(): distinct 1-based
    positions among the final (post-collinearity) excluded instruments
    (orthog, redundant) or endogenous regressors (endogtest). Built in
    civreghdfe_impl.c from the ado's per-column flags.
*/
typedef struct {
    const ST_int *orthog;     ST_int n_orthog;
    const ST_int *endogtest;  ST_int n_endogtest;
    const ST_int *redundant;  ST_int n_redundant;
    const ST_int *orthog_x;   ST_int n_orthog_x;   /* included instruments (1-based among the kept exogenous regressors) */
} civreghdfe_test_cols;


/*
    Options of ivreg2 that change the estimator or add statistics:
    - S0, W0: smatrix() and wmatrix() (K_iv x K_iv in Z's column order,
      ivreg2's scale: S divided by N), NULL = none
    - abw_z: bw(auto): the row sums of the unpartialled excluded and
      non-partialled included instruments (no constant), which ivreg2's
      Newey-West (1994) bandwidth selection uses; abw_tobs its time span
      T = tmax - tmin + 1; NULL unless bw(auto)
    - ffirst: compute ivreg2's first-stage statistics (civreghdfe_ffirst.c)
    - psd: ivreg2's psd0 (1) or psda (2) for the moment covariance S
    - store_sw: store ivreg2's e(S), e(W), e(condzz) and e(condxx) of the
      main fit (__civreghdfe_S, __civreghdfe_W, created by the caller)
    - conley, conley_nvars: vce(conley): the retained rows' latitude,
      longitude, [time], [panel] (conley_nvars columns of N); the fit runs
      as with vce(robust) and only V is Conley's. NULL/0 otherwise.
    - N_diag: iweights: ivreg2 truncates the sum of the weights after
      estimation, so the first-stage, identification and redundancy
      statistics take this integer N (b, V and J keep N_eff). 0 otherwise.
*/
typedef struct {
    const ST_double *S0;
    const ST_double *W0;
    const ST_double *abw_z;
    ST_double abw_tobs;
    ST_int ffirst;
    ST_int psd;
    ST_int store_sw;
    const ST_double *conley;
    ST_int conley_nvars;
    ST_double N_diag;
    /* Cross products of the estimation columns the caller has formed already,
       the sums the estimation would form itself (ctools' cross products
       depend only on their two columns, the weights and N; the weighted ones
       weight the left column): Z'WZ (K_iv x K_iv), Z'WX (K_iv x K_total),
       Z'Wy (K_iv) and X'WX (K_total x K_total), X = [X_exog, X_endog].
       NULL: formed by the estimation. */
    const ST_double *ZtZ, *ZtX, *Zty, *XtX;
    /* [X_exog, X_endog] laid out together by the caller (N x K_total);
       NULL: the estimation copies them into one matrix */
    const ST_double *X_all;
    /* When resid_out is not NULL, a successful fit hands the caller its
       residuals y - X beta (N, to be freed) and their sum of squares
       (weighted) through resid_out and rss_out */
    ST_double **resid_out;
    ST_double *rss_out;
    /* The caller translated every column but the constant (column
       cons_col of X and of Z) by its mean (cons_means: K_total for X, then
       K_iv for Z; 0 for the constant): e(condzz) and e(condxx) are taken
       on the untranslated cross products, as ivreg2's. cons_means NULL: none. */
    ST_int cons_col;
    const ST_double *cons_means;
} civreghdfe_extra;

/*
    The coefficient phase of ivest_compute_2sls without the Stata SPI (plan
    9.2), shared with the bootstrap replicates: inputs as for
    ivest_compute_2sls, with the moment covariance's kind, kernel and
    bandwidth (s_*) already chosen; beta receives the coefficients. The
    arrays below are allocated here and returned also on failure, for the
    caller to free (om with civ_omega_free). kclass: ivreg2's e(kclass);
    bw_auto: the bandwidth bw(auto) chose.
*/
typedef struct {
    int report;
    const ST_double *y, *X_exog, *X_endog, *Z, *weights;
    ST_int weight_type, N;
    ST_double N_eff;
    ST_int K_exog, K_endog, K_iv, K_total;
    ST_double *beta, *lambda_out;
    ST_int verbose, est_method;
    ST_double kclass_user, fuller_alpha;
    ST_int s_kind, s_kernel, s_noniid;
    ST_double s_bw;
    ST_int center;
    const ST_int *cluster_ids, *cluster2_ids;
    ST_int num_clusters, num_clusters2;
    const civreghdfe_ts *ts;
    const civreghdfe_extra *extra;
    const ST_double *S0, *W0, *b0;
    ST_int dofminus;
    /* bootstrap replicates: the rows' draw counts and whether the clusters
       are the resampled units (civ_omega's mult, mult_groups); NULL/0 for
       the full fit */
    const ST_double *mult;
    ST_int mult_groups;
    /* outputs */
    ST_double *ZtZ, *ZtZ_inv, *ZtX, *Zty, *XtPzX, *XtPzy, *temp1, *X_all, *resid;
    ST_double *X_hat, *ZtZ_inv_Zty, *XtX, *Xty, *XkX, *Xky, *XkX_copy, *beta_temp;
    ST_double *S_main, *gmm_hessian_inv, *W_bread, *W_zx;
    civ_omega om;
    ST_double kclass, bw_auto;
    int kclass_set, bw_auto_set;
    ST_int effic1s, gmmw_ineff, s_fullrank;
} civ_fit_io;

ST_retcode ivest_fit_core(civ_fit_io *io);

/*
    Full k-class IV estimation with VCE and diagnostics.

    This is the main 2SLS/LIML/Fuller/GMM2S/CUE estimation function.
    Computes coefficients, VCE, first-stage F, and diagnostic tests.

    Parameters:
    - y: Dependent variable (N x 1)
    - X_exog: Exogenous regressors (N x K_exog), may be NULL
    - X_endog: Endogenous regressors (N x K_endog)
    - Z: Instruments (N x K_iv)
    - weights, weight_type: Optional weighting
    - N, K_exog, K_endog, K_iv: Dimensions
    - beta: Output coefficients (K_total x 1)
    - V: Output VCE matrix (K_total x K_total)
    - first_stage_F: Output first-stage F-stats (K_endog x 1), may be NULL
    - vce_type: 0=unadjusted, 1=robust, 2=cluster, 3=hac, 4=cluster2
    - cluster_ids, num_clusters: Cluster structure for clustered VCE
    - cluster2_ids, num_clusters2: Second cluster for two-way clustering
    - df_a: Absorbed degrees of freedom
    - nested_adj: Adjustment for nested clusters
    - verbose: Print debug output
    - est_method: 0=2SLS, 1=LIML, 2=Fuller, 3=kclass, 4=GMM2S, 5=CUE
    - kclass_user: User-specified k for kclass estimator
    - fuller_alpha: Fuller modification parameter
    - lambda_out: Output LIML lambda (may be NULL)
    - kernel_type, bw: kernel parameters (HAC with vce_type 1, AC with 0,
      Driscoll-Kraay with 4)
    - kiefer: Use Kiefer (1980) homoskedastic within-panel VCE
    - ts: tsset panel/time structure (required for kernels, Driscoll-Kraay
      and Kiefer; NULL otherwise)
    - test_cols: Columns for the orthog/endogtest/redundant tests (NULL = none)
    - n_absorbed_x, n_absorbed_iv: regressors and instruments absorbed by the
      fixed effects (omitted) that still count in the degrees of freedom, as
      in ivreghdfe's rank counts
    - n_absorbed_iv_all: all absorbed exogenous regressors (included
      instruments), which count in the Cragg-Donald / KP Wald F dof as in
      ivreghdfe's variable-list instrument count
    - dofminus: ivreg2's large-sample dofminus(); df_a and sdofminus already
      include the small-sample sdofminus() and partialled-out regressors

    Returns STATA_OK on success.
*/
ST_retcode ivest_compute_2sls(
    const ST_double *y,
    const ST_double *X_exog,
    const ST_double *X_endog,
    const ST_double *Z,
    const ST_double *weights,
    ST_int weight_type,
    ST_int N,
    ST_double N_eff,  /* Effective sample size: sum(fw) for fweights (may exceed INT_MAX), N otherwise */
    ST_int K_exog,
    ST_int K_endog,
    ST_int K_iv,
    ST_double *beta,
    ST_double *V,
    ST_double *first_stage_F,
    ST_int vce_type,
    const ST_int *cluster_ids,
    ST_int num_clusters,
    const ST_int *cluster2_ids,
    ST_int num_clusters2,
    ST_int df_a,
    ST_int nested_adj,
    ST_int verbose,
    ST_int est_method,
    ST_double kclass_user,
    ST_double fuller_alpha,
    ST_double *lambda_out,
    ST_int kernel_type,
    ST_double bw,
    ST_int kiefer,
    const civreghdfe_ts *ts,
    ST_int sdofminus,
    ST_int center,
    const civreghdfe_test_cols *test_cols,
    ST_int n_absorbed_x,
    ST_int n_absorbed_iv,
    ST_int n_absorbed_iv_all,
    ST_int dofminus, ST_int small,
    const ST_double *b0, ST_int n_excl_dropped,
    const civreghdfe_extra *extra
);

#endif /* CIVREGHDFE_ESTIMATE_H */
