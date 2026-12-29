#ifndef CPPMLHDFE_INTERNAL_H
#define CPPMLHDFE_INTERNAL_H
#include "cppmlhdfe_options.h"
#include "cppmlhdfe_irls.h"
#include "hdfe/hdfe_solver.h"
#include "hdfe/hdfe_coef.h"
#include "ctools_types.h"
#include "ctools_ols.h"
#include "ctools_config.h"
#include <float.h>
#include <limits.h>
/* Private numerical phases. Column-major sample arrays and HDFE workspaces
 * belong to the caller. Options are immutable and never read from Stata here. */
double ppml_quad_dot(const double *x, const double *y, const double *w, int n);
void ppml_uncenter_vce(double *V, const double *means, int K);
int ppml_qrsolve(const double *X, const double *y, const double *w, int N, int K, double *b,
                 double *resid);
int ppml_joint_slope(const HDFE_State *S, int g);
void ppml_project(HDFE_State *S, double *y, int g);
HDFE_SolveResult ppml_reference_partial(HDFE_State *S, double *data, int N, int K, int threads);
double ppml_norm(const double *x, int n);
void ppml_fe_multiply(HDFE_State *S, const int *offset, const double *x, double *out,
                      int transpose);
HDFE_SolveResult ppml_lsmr(const PPML_Options *options, HDFE_State *S, double *data, int N, int K);
void ppml_transform_option(const PPML_Options *options, HDFE_State *S, const double *y, double *out,
                           double *work);
HDFE_SolveResult ppml_map_options(const PPML_Options *options, HDFE_State *S, double *data, int N,
                                  int K);
HDFE_SolveResult ppml_partial(const PPML_Options *options, HDFE_State *S, double *data, int N,
                              int K, int threads);

/* What the projections of one fit keep between them while the factors stay
 * as they are and only the IRLS weights change (the pre-pass, every
 * iteration, the final projection and the refits of eta).
 *
 * plan: the coefficient solver's structure (hdfe_coef.h), built by the first
 * projection that solves for the coefficients; NULL keeps nothing.
 *
 * counts_stale: the solve for the coefficients never reads the factors'
 * weighted level counts, so the loop does not sum them after every weight
 * update: it sets this flag, and ppml_partial_kept() brings the counts up to
 * date (ppml_fe_counts_sync) before any projection that works on the rows.
 * Whoever sets the flag syncs before code that does not go through
 * ppml_partial_kept() reads the counts. */
typedef struct
{
    hdfe_coef_plan *plan;
    int counts_stale;
    /* identifies S->weights for the plan (hdfe_coef_plan_weights_id): the
     * projections between two weight updates then take over the level
     * counts, cells and dense factor of the first. 0: unidentified. Whoever
     * changes the weights changes it. */
    unsigned long long weights_id;
    /* the lightest and heaviest positive weight of the weights numbered
     * range_id, as the weight update found them */
    unsigned long long range_id;
    ST_double lightest, heaviest;
    /* How the fit's last projection on three or more effects under weights
     * that span more than HDFE_COEF_WEIGHT_SPAN went (PPML_WENT_*) and in
     * how many iterations, and the most iterations any of them has taken on
     * the rows: what the next one goes by (ppml_compose_levels) */
    int went;
    ST_int went_iterations;
    ST_int rows_iterations;
} ppml_projection;
enum
{
    PPML_WENT_NOWHERE = 0, /* none yet */
    PPML_WENT_ROWS,        /* the iteration on the rows */
    PPML_WENT_COMPOSED     /* the composition for weights of any range (hdfe_coef.h) */
};
/* The levels beside the two largest effects that the next projection of S
 * through ppml_partial_kept() may compose under weights of wide range
 * (partial_out_columns_wide_levels): 0 sends it to the rows at once. kept
 * may be NULL. */
ST_int ppml_compose_levels(const HDFE_State *S, const ppml_projection *kept);
/* ppml_partial() with kept (may be NULL: then exactly ppml_partial) */
HDFE_SolveResult ppml_partial_kept(const PPML_Options *options, HDFE_State *S,
                                   ppml_projection *kept, double *data, int N, int K,
                                   int threads);
/* The factors' level counts for S->weights, when kept says they lag */
void ppml_fe_counts_sync(HDFE_State *S, ppml_projection *kept);
int ppml_simplex_tableau(double *X, int n, int k, int maxiter, int *separated);
/* w_pos: the weights of the positive rows in the positive-sample
 * projection, or NULL for the fit's rule (w_user with fweights, else 1) */
int ppml_simplex(const PPML_Options *options, HDFE_State *S, const double *y, const double *X,
                 const double *w_user, int weight_type, const double *w_pos, int N, int K,
                 int *separated);
/* ppml_simplex() with the fit's plan (or NULL) and N x K scratch of the
 * caller (or NULL: allocated here) */
int ppml_simplex_ex(const PPML_Options *options, HDFE_State *S, const double *y, const double *X,
                    const double *w_user, int weight_type, const double *w_pos, int N, int K,
                    int *separated, hdfe_coef_plan *plan, double *scratch);
/* ppml_simplex_ex(), also saying in *clear (may be NULL) whether no
 * regressor came near being a suspect (ppml_simplex_clear) */
int ppml_simplex_ex2(const PPML_Options *options, HDFE_State *S, const double *y, const double *X,
                     const double *w_user, int weight_type, const double *w_pos, int N, int K,
                     int *separated, hdfe_coef_plan *plan, double *scratch, int *clear);
/* Whether, on the rows with a positive outcome, no regressor comes near the
 * span of the fixed effects and of the regressors before it: 1 only when
 * that is certain (cppmlhdfe_simplex.c). No certificate of separation then
 * has a regressor in it. data: N x K scratch; S->weights and S->tolerance
 * are left for the caller to set again. */
int ppml_simplex_clear(const PPML_Options *options, HDFE_State *S, const double *y,
                       const double *X, const double *w_user, int weight_type,
                       const double *w_pos, int N, int K, double *data, hdfe_coef_plan *plan);
int ppml_relu_basis(HDFE_State *S, const double *X, int N, int K, double *q, int nthreads,
                    hdfe_coef_plan *plan);
ST_int ppml_relu_ex(const PPML_Options *options, HDFE_State *S, const ST_double *y,
                    const ST_double *X, ST_int N, ST_int K, ST_int *separated, ST_int nthreads,
                    ST_double *certificate);
/* ppml_relu_ex, also returning the number of ReLU iterations run (the one
 * that found the separated observations counted) in *iterations */
ST_int ppml_relu_ex2(const PPML_Options *options, HDFE_State *S, const ST_double *y,
                     const ST_double *X, ST_int N, ST_int K, ST_int *separated, ST_int nthreads,
                     ST_double *certificate, ST_int *iterations);
/* ppml_relu_ex2() with the fit's plan (or NULL) and N (K + 2) doubles of
 * the caller's scratch (or NULL: allocated here) */
ST_int ppml_relu_ex3(const PPML_Options *options, HDFE_State *S, const ST_double *y,
                     const ST_double *X, ST_int N, ST_int K, ST_int *separated, ST_int nthreads,
                     ST_double *certificate, ST_int *iterations, hdfe_coef_plan *plan,
                     ST_double *scratch);
/* What a caller of the ReLU check knows about its sample. pairs: no two of
 * the effects separate a row of it (ppml_pairs_separated found nothing, with
 * no effect left out). clear: ppml_simplex_clear() returned 1 on it (0: not
 * asked, or not clear). w_user, weight_type: the user's weights (or NULL),
 * for that screen. */
typedef struct
{
    int pairs;
    int clear;
    const double *w_user;
    int weight_type;
} ppml_relu_known;
/* ppml_relu_ex3() for a caller that knows the above (known may be NULL:
 * then exactly ppml_relu_ex3). With known->pairs the iteration is not run
 * when nothing is left for it to find: no certificate has a regressor in it
 * (ppml_simplex_clear) and the effects alone separate no row
 * (ppml_effects_settled). Two effects are asked that first; three or more
 * after the one-solve screen, which costs less than asking when it passes. */
ST_int ppml_relu_ex4(const PPML_Options *options, HDFE_State *S, const ST_double *y,
                     const ST_double *X, ST_int N, ST_int K, ST_int *separated, ST_int nthreads,
                     ST_double *certificate, ST_int *iterations, hdfe_coef_plan *plan,
                     ST_double *scratch, const ppml_relu_known *known);
/* ppmlhdfe's messages (Mata %g of a small positive number: d.dddde-XX) */
void ppml_format_small_g(char *buffer, size_t size, double value);
ST_int ppml_relu(const PPML_Options *options, HDFE_State *S, const double *y, const double *X,
                 int N, int K, int *mask, int threads);
void ppml_update_fe_weights(HDFE_State *S, const ST_double *irls_w, ST_int N);
/* The part of ppml_update_fe_weights that the iteration on the rows reads:
 * every factor's weighted level counts (and slope centers) */
void ppml_update_fe_counts(HDFE_State *S, const ST_double *irls_w, ST_int N);

/* One IRLS update in two passes over the rows (cppmlhdfe_moments.c).
 *
 * ppml_irls_step_eta: eta_new = X_part * beta + (z - z_part), the step's
 * linear predictor without the offset; X_part (N x K) and z_part are the
 * partialled regressors and working variable. Sets *eta_not_finite when a
 * value is not finite and *mu_overflow when exp(eta_new + offset) is not
 * (neither flag is cleared).
 *
 * ppml_irls_step_means: eta = eta_new, mu = exp(eta + offset) floored at
 * PPML_MU_FLOOR, and in the same pass the largest change of eta over the
 * rows that count for convergence (the previous mu decides), whether a
 * positive outcome now has its mean at the floor, and the deviance
 * ppml_compute_deviance(y, eta, offset, w_user, N) would return (its sums,
 * in its order, from the means just computed). Rows whose eta_new is not
 * finite are left as they are and reported. Returns 0 or 920.
 *
 * ppml_irls_step_weights: irls_w = max(mu * w_user / user_weight_scale,
 * DBL_MIN), zero where excluded (may be NULL) is set, *sum their sum over
 * the fixed blocks of ppml_update_fe_weights, and *lightest and *heaviest
 * the extremes of the positive ones (INFINITY and 0 without any). Returns 0
 * or 920. */
typedef struct
{
    ST_double max_eta_change, deviance;
    int eta_not_finite, mu_overflow, floored_positive;
} ppml_step_means;
void ppml_irls_step_eta(const ST_double *X_part, ST_int N, ST_int K, const ST_double *beta,
                        const ST_double *z, const ST_double *z_part, const ST_double *offset,
                        ST_double *eta_new, int *eta_not_finite, int *mu_overflow);
/* The weights ppml_irls_step_weights() would form from the new means without
 * excluded rows, formed by the same pass into w (another array than the
 * current weights'), with their sum (in the same blocks) and extremes */
typedef struct
{
    ST_double *w;                /* N; NULL: none are formed */
    ST_double user_weight_scale;
    ST_double sum, lightest, heaviest;
} ppml_next_weights;
ST_retcode ppml_irls_step_means(const ST_double *y, const ST_double *eta_new,
                                const ST_double *offset, const ST_double *w_user, ST_int N,
                                ST_double *eta, ST_double *mu, ppml_step_means *out,
                                ppml_next_weights *next);
ST_retcode ppml_irls_step_weights(const ST_double *mu, const ST_double *w_user,
                                  ST_double user_weight_scale, const ST_int *excluded, ST_int N,
                                  ST_double *irls_w, ST_double *sum, ST_double *lightest,
                                  ST_double *heaviest);
/* ppmlhdfe floors the IRLS mean at Mata's epsilon(100), the spacing of
   doubles at 100 (2^-46), and has no upper bound. */
#define PPML_MU_FLOOR 1.4210854715202004e-14
/* Deviance from the linear predictor eta (+ offset) itself,
   mu = exp(eta + offset) without the IRLS floor; offset may be NULL. */
ST_double ppml_compute_deviance(const ST_double *y, const ST_double *eta, const ST_double *offset,
                                const ST_double *w_user, ST_int N);
/* The saturated log likelihood sum(w (y log y - y - lngamma(y + 1))) of the
 * outcomes y[i] * y_scale and, in the same pass, the null model's log
 * likelihood at eta0. ll at the fit is then saturated less half the raw
 * deviance in the same units. Returns 0 or 920. */
ST_retcode ppml_loglik_saturated(const ST_double *y, ST_double y_scale, const ST_double *w_user,
                                 ST_double eta0, ST_int N, dd_real *saturated, ST_double *ll0);
/* ppml_compute_deviance(y, eta, offset, w_user, N) that also stores the
 * means, mu[i] = exp(eta[i] + offset[i]) floored at PPML_MU_FLOOR: the
 * deviance takes each exp() as evaluated for mu (before the floor), so both
 * are the numbers of the two separate passes. */
ST_double ppml_means_deviance(const ST_double *y, const ST_double *eta, const ST_double *offset,
                              const ST_double *w_user, ST_int N, ST_double *mu);
/* The double-double sum of x over fixed blocks of rows, each in row order,
 * the blocks then added in order: the same at every thread count */
dd_real ppml_block_sum_dd(const ST_double *x, ST_int N);
/* fe = eta - X b for the N x K column-major X: every row accumulates X b's
 * products over the regressors in order from zero, as ctools_matvec_add()
 * into a zeroed vector does. If save is supplied, also save the original eta. */
void ppml_fixed_effect_part(const ST_double *X, ST_int N, ST_int K, const ST_double *beta,
                            const ST_double *eta, ST_double *fe, ST_double *save);
#endif
