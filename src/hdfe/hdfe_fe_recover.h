/*
 * hdfe_fe_recover.h
 *
 * Fixed-effect coefficients from the fixed-effect component of a fit,
 * without the Stata SPI (callers load and store the variables).
 * Part of the ctools Stata plugin suite
 */

#ifndef CTOOLS_HDFE_FE_RECOVER_H
#define CTOOLS_HDFE_FE_RECOVER_H

#include "hdfe_types.h"

/*
 * Recover the additive fixed effects alpha from d = y - Xb - _cons - resid
 * (the N rows of S, in S's row order), as reghdfe's store_alphas does for its
 * default solver: forward Kaczmarz sweeps over the effects accelerated by
 * steepest descent, with each sweep's level means accumulated into the
 * coefficients. Starting from zero, every effect after the first then has a
 * zero (weighted) sum within each connected component it forms with the
 * effect before it, which fixes the normalization reghdfe reports. The
 * iteration stops when the weighted mean of |step| / (|d| + scale) is at
 * most S->tolerance, with scale = max(1, max |d|), and fails after
 * S->maxiter steps. Where the effects are linked in long chains (a rolling
 * panel) steepest descent needs steps in proportion to the square of the
 * chain's length: after HDFE_FE_RECOVER_SWITCH(G) steps the rest is solved
 * by hdfe_fe_recover_cg(). With two effects this keeps the normalization;
 * with more, only the remaining error could shift between components, so
 * the switch comes later.
 *
 * error: the N values of d, overwritten. alpha: G arrays of
 * S->factors[g].num_levels zeros, filled with the coefficients; levels with
 * no weight stay zero. Returns 0, 1 (cancelled), 920 (allocation), or
 * 430 (no convergence).
 */
ST_retcode hdfe_fe_recover(const HDFE_State *S, ST_double *error, ST_double **alpha);

#define HDFE_FE_RECOVER_SWITCH(G) ((G) <= 2 ? 300 : 2000)

/* A symmetric sweep over the effects (first to last and back to the first):
 * proj, the N values to sweep, is overwritten with what the sweep leaves,
 * and the fitted coefficients are added to update (G arrays of
 * S->factors[g].num_levels). */
typedef void (*hdfe_fe_sweep)(void *ctx, ST_double *proj, ST_double **update);

/* Conjugate gradients on the symmetric sweep, continuing from error and
 * alpha after done steps of S->maxiter, with hdfe_fe_recover()'s stopping
 * rule, scale and return codes. sum_w: the sum of the weights. */
ST_retcode hdfe_fe_recover_cg(const HDFE_State *S, hdfe_fe_sweep sweep, void *ctx, ST_double scale,
                              ST_double sum_w, ST_int done, ST_double *error, ST_double **alpha);

#endif /* CTOOLS_HDFE_FE_RECOVER_H */
