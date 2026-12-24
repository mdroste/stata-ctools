/*
 * hdfe_solver.h
 *
 * CG solver, Kaczmarz transforms, FE projections
 * Part of the ctools Stata plugin suite
 */

#ifndef CTOOLS_HDFE_SOLVER_H
#define CTOOLS_HDFE_SOLVER_H

#include "hdfe_types.h"
#include "../ctools_cancel.h"
#include <limits.h>

/* ========================================================================
 * Conjugate Gradient Solver
 * ======================================================================== */

/* Positive iteration count on convergence, negative count on exhaustion,
 * or this distinct sentinel on numerical breakdown (not overridable by abort(0)). */
#define HDFE_CG_BREAKDOWN INT_MIN
ST_int cg_solve_column_threaded(HDFE_State *S, ST_double *y, ST_int thread_id);

/* 1 when the positive values of weights[0..N-1] span more than the iteration
 * on the rows can certify at its rounding floor: there a residual that small
 * is a breakdown, since rows that light can hide an unresolved effect, unless
 * S->floor_any_weight_span. A caller whose own weights are only part of the
 * solver's (cppmlhdfe) applies the same test to them. */
int hdfe_weight_span_too_wide(const ST_double *weights, ST_int N);

/* The CG vectors of S's thread slots that are not allocated yet
 * (ctools_hdfe_alloc_buffers_lazy() leaves them all): nothing to do for a
 * state whose buffers are allocated. Returns 0, or 920. */
ST_retcode hdfe_ensure_cg_buffers(HDFE_State *S);

/* 1 when levels[0..N-1] never decreases: the rows of every level are
 * consecutive (a panel sorted by its unit), and the projection on a single
 * effect takes them run by run. A caller with another way to project rows
 * in no order asks first. */
int hdfe_levels_grouped(const ST_int *levels, ST_int N);

/* ========================================================================
 * Partial Out Multiple Columns (Shared Helper)
 *
 * Partials out fixed effects from K columns of data in parallel.
 * Data should be in column-major format with N rows.
 *
 * Parameters:
 *   S: HDFE state (must be fully initialized)
 *   data: Column-major matrix (N x K), modified in place
 *   N: Number of observations
 *   K: Number of columns to partial out
 *   num_threads: Number of threads to use
 *
 * Returns: status (0, 1 for cancellation, 198 for invalid configuration,
 * 920 for allocation failure, 498 for numerical breakdown, or 430 for nonconvergence),
 * convergence flag, and maximum iterations used across columns.
 *
 * Two to HDFE_COEF_MAX_EFFECTS categorical effects are solved for their
 * coefficients (hdfe_coef.h), and so are heterogeneous slopes in larger
 * samples that also absorb an intercept (hdfe_coef_slope.inc), unless
 * S->maxiter is below HDFE_COEF_MIN_MAXITER. Everything else, and every call of
 * partial_out_columns_options(), runs the iteration on the rows: conjugate
 * gradients on the symmetric Kaczmarz sweep, reghdfe's default.
 * ======================================================================== */
typedef struct
{
    ST_retcode status;
    ST_int converged;
    ST_int iterations;
} HDFE_SolveResult;

HDFE_SolveResult partial_out_columns(HDFE_State *S, ST_double *data, ST_int N, ST_int K,
                                     ST_int num_threads);

/* partial_out_columns() for a caller that projects on the same effects again
 * and again while only S->weights changes (the iterations of a weighted
 * fit). plan (hdfe_coef.h; may be NULL) keeps what the solve for the
 * coefficients finds from the levels alone, so that later calls skip it; the
 * residuals are those of partial_out_columns(), to the last bit.
 *
 * The solve for the coefficients reads the weights but not the factors'
 * level counts (weighted_counts and their inverses); every other path does.
 * A caller that brings the counts up to date only when they are needed
 * passes before_rows: it is called, with ctx, before any of those paths
 * touches the data, and not at all when the coefficients are solved for. */
struct hdfe_coef_plan;
HDFE_SolveResult partial_out_columns_plan(HDFE_State *S, ST_double *data, ST_int N, ST_int K,
                                          ST_int num_threads, struct hdfe_coef_plan *plan,
                                          void (*before_rows)(void *ctx), void *ctx);

/* partial_out_columns_plan() (plan may be NULL: then partial_out_columns())
 * for a caller whose weights may span any range, as the IRLS weights of a
 * Poisson fit do. Weights the other entries solve the coefficients with give
 * the same residuals here, to the last bit. Two categorical effects whose
 * positive weights span more than HDFE_COEF_WEIGHT_SPAN, on which the others
 * iterate on the rows, are solved for their coefficients by
 * hdfe_coef_partial_out_wide() (hdfe_coef.h), and so are three or more
 * whose effects beside the two with the most levels have few levels, unless
 * those two are well connected; the others iterate on the rows. */
HDFE_SolveResult partial_out_columns_wide(HDFE_State *S, ST_double *data, ST_int N, ST_int K,
                                          ST_int num_threads, struct hdfe_coef_plan *plan,
                                          void (*before_rows)(void *ctx), void *ctx);

/* partial_out_columns_wide() for a caller that projects again and again and
 * has seen how its last projection went. levels: how many levels beside the
 * two largest effects, less one for each, three or more effects under
 * weights of wide range may be composed with (hdfe_coef_partial_out_wide_levels
 * in hdfe_coef.h; HDFE_COEF_COMPOSE_LEVELS is what partial_out_columns_wide()
 * passes, 0 sends them to the rows at once). *on_rows (may be NULL) is set
 * to 1 when the iteration on the rows gave the residuals of two or more
 * effects, and to 0 otherwise. */
HDFE_SolveResult partial_out_columns_wide_levels(HDFE_State *S, ST_double *data, ST_int N, ST_int K,
                                                 ST_int num_threads, struct hdfe_coef_plan *plan,
                                                 void (*before_rows)(void *ctx), void *ctx,
                                                 ST_int levels, int *on_rows);

/* partial_out_columns() in two steps, for a caller that has S before it has
 * the columns and builds them meanwhile. partial_out_prepare() does what
 * partial_out_columns() would do before reading a column (the structure the
 * solve for the coefficients needs, hdfe_coef.h) for K columns;
 * partial_out_columns_prepared() projects them, with the residuals of
 * partial_out_columns(), to the last bit.
 *
 * partial_out_prepare() reads S->factors' levels, S->weights, S->tolerance
 * and S->maxiter, which must stay as they are until the projection; it reads
 * neither the level counts nor the thread buffers, which may be completed
 * while it runs. It returns NULL when there is nothing to do ahead (one
 * effect, slopes, an iteration limit below HDFE_COEF_MIN_MAXITER, weights
 * the coefficients are not solved with) or when it failed:
 * partial_out_columns_prepared() with NULL is partial_out_columns(), which
 * then reports a failure itself. Free with partial_out_prepared_free(). */
struct hdfe_coef_prepared;
struct hdfe_coef_prepared *partial_out_prepare(const HDFE_State *S, ST_int K);
HDFE_SolveResult partial_out_columns_prepared(HDFE_State *S, ST_double *data, ST_int N, ST_int K,
                                              ST_int num_threads,
                                              struct hdfe_coef_prepared *prepared);
void partial_out_prepared_free(struct hdfe_coef_prepared *prepared);

/* partial_out_columns_prepared() for a caller that has not counted the levels
 * of two or more effects: need_rows (with ctx) completes what the iteration
 * on the rows reads (counts, weighted counts, inverses, thread buffers) and
 * returns 0; it is called only when that iteration runs, and a nonzero return
 * is the projection's 920. The solve for the coefficients reads none of
 * that. */
HDFE_SolveResult partial_out_columns_lazy(HDFE_State *S, ST_double *data, ST_int N, ST_int K,
                                          struct hdfe_coef_prepared *prepared,
                                          int (*need_rows)(void *ctx), void *ctx);

/* Optional transforms: 0 symmetric Kaczmarz, 1 Kaczmarz, 2 Cimmino, 3 random
 * (symmetric) Kaczmarz, hdfe's experimental transform: a new factor order
 * for every sweep, from a fixed per-column generator.
 * Acceleration: 0 none, 1 CG, 2 steepest descent, 3 Aitken, 4 hybrid (hdfe's
 * experimental acceleration: three plain sweeps, then CG). Every pair runs,
 * Kaczmarz with CG included (CG may then fail to converge, as in hdfe).
 * Always iterates on the rows: (0, 1) is the iteration partial_out_columns()
 * falls back on, for callers whose user named a transform or acceleration.
 * Uses the same state/buffer and column-major ownership contract above. */
HDFE_SolveResult partial_out_columns_options(HDFE_State *S, ST_double *data, ST_int N, ST_int K,
                                            int transform, int acceleration);

#endif /* CTOOLS_HDFE_SOLVER_H */
