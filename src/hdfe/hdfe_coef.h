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
 * Weights that fall without bound, as the IRLS weights of a Poisson fit do
 * for zero outcomes whose mean heads to zero, need a path of their own. With
 * the sums above, an effect tied to the others only through rows that weigh
 * 1e-11 of its other rows has a pivot below rounding: the factorization
 * holds it at zero and the iteration never moves it, where the row-space
 * iteration still carries those rows along. The weighted fit is the same to
 * the tolerance, but the residuals of those rows are not, and cppmlhdfe
 * needs them (cppmlhdfe_solvers.c). hdfe_coef_applies() therefore declines
 * weights whose positive values span more than HDFE_COEF_WEIGHT_SPAN, and
 * partial_out_columns() then iterates on the rows. A caller with such
 * weights asks for hdfe_coef_partial_out_wide() (partial_out_columns_wide()),
 * which solves two effects from sums that lose nothing to a heavy cell
 * (hdfe_coef.c, "Weights of any range"), and three or more by that solve of
 * the two with the most levels and the indicators of the others' levels
 * ("Three or more effects under weights of any range") where those levels
 * are few and the two are not well connected; the rest it declines.
 * Weights of exactly zero take their rows out and are fine everywhere.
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
 * derived from them (level counts, cell weights, the dense factor, and the
 * block preconditioner when a call comes to make one within the budget the
 * kept one was made within) instead of deriving it again. A call still takes
 * every step that it would take without the plan, so the residuals are the
 * same to the bit. 0 (a new plan) derives everything at every call. NULL
 * plan: nothing.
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
 * hdfe_coef_partial_out_plan() with the automatic method (plan may be NULL:
 * nothing is kept) for a caller whose weights may span any range.
 *
 * A state hdfe_coef_applies() accepts is solved exactly as there: the same
 * residuals, to the last bit. Two effects whose positive weights span more
 * than HDFE_COEF_WEIGHT_SPAN, which every other entry declines, are solved
 * by the path for weights of any range (hdfe_coef.c): the same iteration on
 * a system whose diagonal is the sum of each level's links and whose
 * right-hand side takes every cell against the rest of its level of the
 * eliminated effect, so that neither loses a light cell beside a heavy one.
 * A level of the kept effect tied to the others through rows 1e-13 as heavy
 * as its own has a pivot and a right-hand side with all their digits, and
 * is solved to the tolerance like any other. Against residuals known
 * exactly, every row is right to 4e-12 at a tolerance of 1e-11 with ties of
 * 1e-13, 1e-25 and 1e-40 (tests/c/hdfe/hdfe_coef_wide.c); against a solve
 * in double-double arithmetic on 200,000 rows, the light rows are off by
 * 8e-7 at a tolerance of 1e-8 and by 2e-11 at 1e-12, where the iteration on
 * the rows leaves 0.65 at both (benchmarks/benchmark_hdfe_coef.c, design
 * tied).
 *
 * What stays as it is: the iteration and its stopping rule, on the weighted
 * norm, in which light rows count for little. Two or more levels of the
 * kept effect tied to each other by heavy rows (the firms of one worker,
 * with the workers eliminated, among them) and to the rest by light rows
 * alone move together along a direction whose eigenvalue is those rows'
 * share of the weight. Conjugate gradients preconditioned by the diagonal
 * stop before they find it, and the Laplacian factor places it only
 * roughly (it holds what a pivot leaves to the later neighbours as 1 - f,
 * and of a share of 1e-13 that keeps three digits). The group's common
 * shift then stays near where the iteration started it, as the iteration
 * on the rows leaves it: the light rows that cross are off by the shift,
 * and the weighted distance from the projection by the shift times the
 * root of those rows' share of the weight, which a tight tolerance does not
 * bound (design tiedc: rows off by 0.35 here and on the rows, also when
 * what is left is projected once more; in tests/c/hdfe/hdfe_coef_wide.c,
 * 2e-9 at a tolerance of 1e-11). Products of two weights over a level's
 * weight that underflow (weights near 1e-154 of the heaviest) leave their
 * cells unlinked.
 *
 * Three or more effects under such weights are composed. B and F, the two
 * effects with the most levels, are solved together by the path above; the
 * others enter through the indicators D of their levels, one level of each
 * left out. By Frisch-Waugh-Lovell the residual is M (x - D g), with M the
 * projection off B and F and (D' W M D) g = D' W M x: the indicators are
 * projected off B and F, the system of what is left of them is factored,
 * the columns less D g are projected, and the result is checked against
 * the levels of D and projected again while they still explain more of it
 * than the stopping rule allows. Against a solve in double-double
 * arithmetic on 200,000 rows of workers, firms and years, at a tolerance of
 * 1e-8, the weighted distance is 1e-9 to 1e-8 and the light rows are off by
 * 5e-8 to 2e-5, where the iteration on the rows leaves 5e-6 to 6
 * (benchmarks/benchmark_hdfe_coef.c, designs wfy, wfyh and wfyc, weights 5
 * and 6); against residuals known exactly, every row is right to 2e-9 at a
 * tolerance of 1e-11 where the heavier rows tie every firm
 * (tests/c/hdfe/hdfe_coef_composed.c).
 *
 * Levels in doubt. A level of another effect that B and F, with the levels
 * taken before it, explain but for light rows has a small pivot in the
 * levels' system, and that pivot is the difference of sums known only to
 * the tolerance of the indicators' solves (1e-8, or the call's when
 * tighter). The factor therefore takes no pivot at or below a hundred
 * times that tolerance, as a share of the level's weight. A level it leaves
 * is settled on its own: its indicator, less the combination of the levels
 * taken that the sums give, is projected off B and F as a column is,
 * checked against those levels and projected again while they explain more
 * of it than the indicators' tolerance allows. What is left is a vector off
 * B, F and the levels taken whose weighted square is the pivot, in error by
 * the square of the solves' error and not by the error itself. The level
 * is held at zero when no more than 1e-15 of its weight is left (also when
 * its indicator alone leaves no more off B and F, which needs no second
 * projection), and is otherwise solved for through that vector, in the
 * columns' first solve and in the check of the result alike.
 *
 * With benchmarks/benchmark_hdfe_coef.c (200,000 rows, three columns,
 * tolerance 1e-8, method wide, against the double-double reference):
 * design wfyt, weights 5, a year tied to the others by rows that weigh
 * BENCH_TIE of its own, is solved to a weighted distance of 1.2e-8 for
 * every tie from 1e-2 to 1e-13 (pivots 1e-3 to 1e-14), the tie rows within
 * 8e-7 at 1e-6 and 2e-3 at 1e-13, where the iteration on the rows leaves
 * them off by 0.4 from 1e-4 down; design wfyu with BENCH_TIE=1e-6, a year
 * placed only once another is taken, to 8e-9; the six-effect design wfyocs
 * under weights 6, where two of 131 levels have pivots of 4e-9 and 1e-14,
 * to 3e-9 (6e-4 on the rows). Combinations that B and F explain to the
 * last digit leave 3e-22 to 6e-20 of their weight and are held (designs
 * wfyu with BENCH_TIE=0 and wfyn, weights 5 and 6).
 *
 * What the composition does not solve. B and F keep what is said above of
 * two effects. A level that keeps 1e-15 of its weight or less is held
 * although rows place it: in wfyt with BENCH_TIE=1e-14 the tie rows are off
 * by 0.88 (0.45 on the rows). Such a level moves a column by at most the
 * root of that share, 3e-8, times what the level weighs in the column
 * (1.2e-8 in all in that design, as with the year solved), which a
 * tolerance below 1e-8 does not cover, and the call reports convergence.
 * The vectors of the levels solved for in this way are held together, as
 * many as a batch of indicators at most; with more of them, or when a
 * second projection is still not within the indicators' tolerance after
 * four solves, the call declines (below), and the iteration on the rows
 * then answers with its own accuracy under such weights. A level in doubt
 * costs one to four more solves of B and F: 1 ms of 13 for the year of
 * wfyt, 2 of 14 for the one level of wfyu, 1.5 of 17 to 20 for the four of
 * wfyn, 8 of 68 for the two of wfyocs.
 *
 * *declined is set and status 0 returned (the caller iterates on the rows)
 * where hdfe_coef_partial_out_plan() declines for another reason than the
 * span of the weights (factors the module does not solve for), and for
 * three or more effects under such weights when
 *   - the effects beside B and F have more than 256 levels apart from one
 *     of each: a solve of B and F for every level costs more than the rows;
 *   - the first four indicators take B and F no more than 8 iterations,
 *     or, without the factor that their iteration turns to where it would
 *     take long, fewer than a quarter of the number of levels: the two are
 *     well connected under these weights, and the rows need about as few;
 *   - levels in doubt could not be settled (above);
 *   - a solve of B and F ran out of iterations, or the check still failed
 *     after three further solves.
 * data is left as it is but in the last case, where a combination of the
 * effects may have been taken from the columns: the iteration on the rows
 * gives the same projection from them. With weights that have a number
 * (hdfe_coef_plan_weights_id) the plan remembers the second case, and
 * declines at once.
 *
 * Beside the plan's structure the path for two effects keeps 12 bytes a
 * cell, 16 where the plan's system does not hold S written out, and 12 an
 * entry where the path writes S out itself; its scratch holds 8 bytes a
 * cell and column of a batch. The composition holds 8 bytes a row for
 * every indicator of a batch, up to sixteen of them within 256 MiB and four
 * at least, and as much again at most for the vectors of levels in doubt
 * once a call has projected one; a plan keeps both between its calls.
 */
HDFE_SolveResult hdfe_coef_partial_out_wide(const HDFE_State *S, hdfe_coef_plan *plan,
                                            ST_double *data, ST_int N, ST_int K, int *declined);

/* The levels beside B and F, less one for each of their effects, up to which
 * hdfe_coef_partial_out_wide() composes, and the most a caller may ask
 * for: the factor of their system is dense, cubic in them and serial
 * (0.17 s of a call of 0.45 s at 1,000 levels, where the iteration on the
 * rows takes 4.7 s: benchmarks/benchmark_hdfe_coef.c, design wfyhl with
 * BENCH_LEVELS=1000 and weights 6, 200,000 rows, built with
 * -DHDFE_COEF_COMPOSE_LEVELS=1024). */
#ifndef HDFE_COEF_COMPOSE_LEVELS
#define HDFE_COEF_COMPOSE_LEVELS 256
#endif
#define HDFE_COEF_COMPOSE_LEVELS_MOST 1024

/* hdfe_coef_partial_out_wide() with the caller's limit, `levels`, in place
 * of HDFE_COEF_COMPOSE_LEVELS (0: three or more effects under such weights
 * are declined at once; more than HDFE_COEF_COMPOSE_LEVELS_MOST counts as
 * that). For a caller that knows what the first four indicators cannot
 * tell: that its last projection on these effects took the rows hundreds of
 * iterations, where a solve of B and F for every one of many levels still
 * costs less, or that it took them a few, where even the first four are
 * wasted. The limit is the call's own and nothing of it is kept: with a
 * plan and without, the same call gives the same bits. */
HDFE_SolveResult hdfe_coef_partial_out_wide_levels(const HDFE_State *S, hdfe_coef_plan *plan,
                                                   ST_double *data, ST_int N, ST_int K,
                                                   ST_int levels, int *declined);

/* What hdfe_coef_partial_out_wide() does with S, under the weights as plan
 * (may be NULL) has them numbered */
typedef enum
{
    /* declines it at once: the caller iterates on the rows */
    HDFE_COEF_WIDE_ROWS = 0,
    /* solves it: the states of hdfe_coef_applies(), and two effects whatever
     * their weights */
    HDFE_COEF_WIDE_SOLVED = 1,
    /* composes it (three or more effects whose weights span more than
     * HDFE_COEF_WEIGHT_SPAN): solved, or left to the rows after all */
    HDFE_COEF_WIDE_COMPOSED = 2
} hdfe_coef_wide_route;
hdfe_coef_wide_route hdfe_coef_wide_route_of(const HDFE_State *S, hdfe_coef_plan *plan);
/* the same of hdfe_coef_partial_out_wide_levels() */
hdfe_coef_wide_route hdfe_coef_wide_route_levels(const HDFE_State *S, hdfe_coef_plan *plan,
                                                 ST_int levels);

/* 1 when hdfe_coef_partial_out_wide() does not decline S at once */
int hdfe_coef_applies_wide(const HDFE_State *S);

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
