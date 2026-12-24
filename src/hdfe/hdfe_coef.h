/*
 * hdfe_coef.h
 *
 * Fixed-effect projection solved for the coefficients of the effects
 * Part of the ctools Stata plugin suite
 *
 * The row-space iteration of hdfe_solver.c runs conjugate gradients on
 * N-length vectors. The same least-squares problem can be solved on the
 * levels of the effects: the effect with the most levels is eliminated
 * exactly (it needs only its level means), and the coefficients of the
 * other effects solve a system whose size is their number of levels,
 *
 *     S b = Dk' W M_B x,     S = Dk' W M_B Dk,
 *
 * with Dk the dummies of the kept effects, W the weights and M_B the
 * annihilator of the eliminated effect. For two effects S is the weighted
 * Laplacian of the graph that links two levels of the kept effect whenever
 * a level of the eliminated effect meets both.
 *
 * S is solved
 *   - by a dense Cholesky factorization when the kept effects have few
 *     levels (year, industry, state): no iteration and no tolerance;
 *   - otherwise by conjugate gradients on the distinct cells of the effects
 *     (on the rows for three or more), for all columns in one sweep,
 *     preconditioned by the diagonal of S. Preconditioned by the level
 *     counts this would be, in exact arithmetic, the row-space iteration;
 *     the diagonal takes a quarter to a half fewer steps;
 *   - for two effects whose graph is poorly connected (workers who rarely
 *     change firm), by conjugate gradients preconditioned with an
 *     approximate Cholesky factor of the Laplacian (Kyng and Sachdeva 2016),
 *     which needs a few dozen iterations whatever the graph.
 *
 * Every sum is accumulated over fixed blocks combined in a fixed order, so
 * results do not depend on the thread count or the schedule. The module has
 * no static data and allocates its own scratch: separate states can be
 * projected concurrently, and parallel regions take their thread count from
 * the calling context (the command's threads, or a bootstrap replicate's
 * share).
 *
 * Not for weights that fall without bound, as the IRLS weights of a Poisson
 * fit do for zero outcomes whose mean heads to zero. An effect tied to the
 * others only through rows that weigh 1e-11 of its other rows has a pivot
 * below rounding: the factorization holds it at zero and the iteration never
 * moves it, where the row-space iteration still carries those rows along.
 * The weighted fit is the same to the tolerance, but the residuals of those
 * rows are not, and cppmlhdfe needs them (cppmlhdfe_solvers.c).
 * hdfe_coef_applies() therefore declines weights whose positive values span
 * more than HDFE_COEF_WEIGHT_SPAN; partial_out_columns() then iterates on
 * the rows. Weights of exactly zero take their rows out and are fine.
 */

#ifndef CTOOLS_HDFE_COEF_H
#define CTOOLS_HDFE_COEF_H

#include "hdfe_solver.h"

typedef enum
{
    /* Dense when the kept effects are few and S is cheap to assemble;
     * otherwise iterate, and leave the plain iteration when it is expected
     * to take long and something better fits in what the iterations left
     * would cost: for two effects the Laplacian preconditioner, judged at
     * HDFE_COEF_PROBE_EARLY, at HDFE_COEF_PROBE_ITERATIONS and at ever longer
     * intervals from then on (hdfe_coef.c); for three or more, judged after
     * 14, the factor of S when the kept effects are few, or else the blocks
     * (hdfe_coef_multi.c). */
    HDFE_COEF_AUTO = 0,
    HDFE_COEF_DENSE,  /* dense Cholesky of S */
    HDFE_COEF_PCG,    /* conjugate gradients preconditioned by the diagonal of S */
    HDFE_COEF_PCG_LAP /* approximate-Cholesky preconditioner of the Laplacian
                         (two effects) or of each large kept effect's block */
} hdfe_coef_method;

/* Largest number of effects solved here; more keep the row-space iteration */
#define HDFE_COEF_MAX_EFFECTS 8

/* partial_out_columns() takes an iteration limit below this as a limit on
 * the row-space iteration and runs that one. reghdfe's iterate() counts its
 * sweeps over the rows; a direct solve has none to count, so iterate(1)
 * could never stop it, and the result after iterate(2) abort(0) is defined
 * by those sweeps alone. Limits users raise for hard problems (tens of
 * thousands) stay above it. */
#define HDFE_COEF_MIN_MAXITER 1000

/* Plain iterations after which a run of two effects is judged for the first
 * time (HDFE_COEF_PROBE_EARLY) and for the second (HDFE_COEF_PROBE_ITERATIONS;
 * more follow every time the iterations since have doubled, hdfe_coef.c):
 * one that is not expected to finish soon goes on with the Laplacian
 * preconditioner when its factor fits the budget. Well connected data
 * converge in 3 to 50 (benchmarks/benchmark_hdfe_coef.c: random, panel and
 * regional worker-firm graphs at 10M rows need 3 to 41); data that need more
 * gain a factor of 10 or more from the preconditioner where the graph is
 * poorly connected. Where such a graph has parts its factor costs about as
 * much as 2 to 9 iterations (hdfe_coef_lap.c), so the first judgement comes
 * as early as the rates allow: after 14 iterations the designs that need the
 * factor are told from the others (hdfe_coef.c), after 10 they are not
 * (firms of twenty workers at 10M rows are then expected to need 41 more,
 * and need 580). */
#define HDFE_COEF_PROBE_EARLY 14
#define HDFE_COEF_PROBE_ITERATIONS 60

/* 1 when S can be projected here: two to HDFE_COEF_MAX_EFFECTS factors, all
 * of them intercepts (no slope). */
/* Largest ratio of the heaviest to the lightest positive weight the module
 * takes; beyond it hdfe_coef_applies() is 0 and the rows are iterated */
#define HDFE_COEF_WEIGHT_SPAN 1e8
int hdfe_coef_applies(const HDFE_State *S);

/*
 * Residuals of the (weighted) projection of K columns on S's factors.
 *
 *   data: column-major N x K, overwritten with the residuals
 *   method: HDFE_COEF_AUTO in production; the others select one path
 *
 * Uses S->factors[g].levels and num_levels, S->weights when S->has_weights,
 * S->tolerance and S->maxiter. Returns the status of partial_out_columns():
 * 0, 1 (Break), 198 (invalid state), 920 (memory) or 430 (no convergence
 * in S->maxiter iterations; data then holds the last iterate, as the
 * row-space solver leaves it). iterations is 1 for a direct solve.
 *
 * The stopping rule is that of the row-space iteration stated on the exact
 * error: a column stops when its last step reduced the squared (weighted)
 * distance to the projection by at most tolerance^2 times the residual sum
 * of squares. A column whose solve reaches the rounding of its own size
 * first (level means far above the within variation, or a tolerance near
 * 1e-13) is solved once more from its residuals, so the tolerance is met
 * relative to what is left and not to what was removed.
 */
HDFE_SolveResult hdfe_coef_partial_out(const HDFE_State *S, ST_double *data, ST_int N, ST_int K,
                                       hdfe_coef_method method);

/*
 * The projection in two steps. Much of hdfe_coef_partial_out() never reads
 * the columns: which rows share a level, the cells of the effects, the
 * choice of method, the factor of S or the preconditioner. A caller that
 * has the effects before it has the columns (creghdfe still builds them
 * from the loaded variables, a few threads' work) does that part meanwhile
 * with hdfe_coef_prepare() and projects with
 * hdfe_coef_partial_out_prepared(): the residuals are those of
 * hdfe_coef_partial_out(S, data, N, K, method), to the last bit.
 *
 * hdfe_coef_prepare() returns NULL when it has nothing to hand over: S is
 * not for this module (hdfe_coef_applies() is 0), the arguments are invalid,
 * memory ran out or Break was pressed. The caller then calls
 * hdfe_coef_partial_out(), which reports whichever it was. S's factors,
 * weights, tolerance and iteration limit must not change between the two
 * steps, K must be the same, and the result is freed with
 * hdfe_coef_prepared_free() (NULL is allowed). It holds what
 * hdfe_coef_partial_out() allocates for its own use, no more.
 */
typedef struct hdfe_coef_prepared hdfe_coef_prepared;
hdfe_coef_prepared *hdfe_coef_prepare(const HDFE_State *S, ST_int K, hdfe_coef_method method);
HDFE_SolveResult hdfe_coef_partial_out_prepared(const HDFE_State *S, hdfe_coef_prepared *prepared,
                                                ST_double *data, ST_int N, ST_int K);
void hdfe_coef_prepared_free(hdfe_coef_prepared *prepared);

/*
 * Repeated projections on the same effects with changing weights (the
 * iterations of a weighted fit). Which rows share a level, the cells of the
 * effects and the plan of the sweeps depend on the levels alone; a call of
 * hdfe_coef_partial_out() finds them again every time, which costs more than
 * the solve itself on a few columns. A plan keeps them: the first call
 * builds what later calls reuse, and every call only brings the weights'
 * part up to date. The residuals are those of hdfe_coef_partial_out() for
 * the same state, to the last bit.
 *
 * A plan describes the level arrays it was first used with (their
 * addresses, N and the numbers of levels; a call with others starts over).
 * The caller must not change the levels in place while it keeps the plan,
 * and frees it with hdfe_coef_plan_free(). One plan serves one projection at
 * a time. Between calls it holds 4 to 8 bytes per row and effect pair, and
 * the scratch of the last solve.
 */
typedef struct hdfe_coef_plan hdfe_coef_plan;
hdfe_coef_plan *hdfe_coef_plan_create(void); /* NULL when memory runs out */
void hdfe_coef_plan_free(hdfe_coef_plan *plan);

/* hdfe_coef_partial_out() with the structure kept in plan (NULL, or a state
 * without weights: nothing is kept). Where hdfe_coef_partial_out() would
 * refuse the state itself (hdfe_coef_applies() is 0), *declined is set, data
 * is left as it is and the result's status is 0: the caller iterates on the
 * rows. */
/*
 * The weights of the plan's next calls: while id (nonzero) stays the same,
 * and S->weights is the same array, the caller guarantees that the values are
 * unchanged since the plan last saw that id, and the calls take over what was
 * derived from them (level counts, cell weights, the dense factor) instead
 * of deriving it again. The residuals are the same to the bit. 0 (a new
 * plan) derives everything at every call. NULL plan: nothing.
 */
void hdfe_coef_plan_weights_id(hdfe_coef_plan *plan, unsigned long long id);

/* The lightest and heaviest positive weight of the array w numbered id, when
 * the caller has them already (heaviest 0: no weight is positive): the
 * plan's check of their span then takes no pass over w. NULL plan or id 0:
 * nothing. */
void hdfe_coef_plan_weights_range(hdfe_coef_plan *plan, const ST_double *w, unsigned long long id,
                                  ST_double lightest, ST_double heaviest);

HDFE_SolveResult hdfe_coef_partial_out_plan(const HDFE_State *S, hdfe_coef_plan *plan,
                                            ST_double *data, ST_int N, ST_int K,
                                            hdfe_coef_method method, int *declined);

/*
 * Effects with heterogeneous slopes (hdfe_coef_slope.inc): whether S, with at
 * least one slope, one categorical effect and enough rows, is projected on in
 * coefficient space, and the projection. Status 198 (the level sums would take
 * too much memory) and 920 leave data as it was or with parts of the effects'
 * span removed: the iteration on the rows can start from it.
 */
int hdfe_coef_slopes_apply(const HDFE_State *S);
HDFE_SolveResult hdfe_coef_slope_partial_out(const HDFE_State *S, ST_double *data, ST_int N,
                                             ST_int K);

#endif /* CTOOLS_HDFE_COEF_H */
