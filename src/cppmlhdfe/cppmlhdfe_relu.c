#include "cppmlhdfe_internal.h"
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include "cppmlhdfe_separation.h"

/* Iterated rectifier separation uses equality-constrained weighted least squares
 * (Correia, Guimaraes and Zylkin). Positive-y rows receive the Van Loan penalty
 * ceil(eps^(-1/2)). Partialling out FEs keeps memory O(N K). Pivoted, twice
 * orthogonalized QR avoids squaring the condition number. Small positive fitted
 * means alone are never evidence of separation, and no row is dropped without a
 * certificate that is verified in the span of the regressors and the effects;
 * ppmlhdfe takes the iteration's last fit for one, unverified.
 *
 * The rows that two fixed effects separate between them are found before
 * this check, exactly and without a regression (ppml_pairs_separated, called
 * by the fit's sample selection); the iteration is for what is left: rows
 * that a regressor, or three or more effects together, separate. */

/* K columns less the fixed effects, for every projection of the ReLU check:
 * the regressors of its basis, the residual of each step and the candidate
 * certificate. Solved for the coefficients of the effects when that applies
 * (every thread on the rows), with the absorbed-column rule of
 * ppml_reference_partial(); otherwise, and when that solve runs out of
 * iterations, the iteration on the rows.
 *
 * The steps weigh a row with a positive outcome 2^26 times a row with a zero
 * one, and it is the zero rows the check reads. The iteration on the rows
 * stops by the weighted residual, which those rows hardly enter, so it can
 * leave them unsolved: on worker-firm panels of few moves it took a step
 * that had done nothing to them for a step that found nothing, or ran to the
 * limit of steps. The solve for the coefficients ends by the coefficients,
 * light rows included: on the panel of five effects of
 * tests/stata/commands/cppmlhdfe/separation.do (20,000 rows) the iteration
 * ends in 8 steps with 28 rows and a certificate that holds, where on the
 * rows it stops at 100 steps without one, as ppmlhdfe's does. */
static HDFE_SolveResult ppml_relu_partial(HDFE_State *S, double *q, int N, int K, int nthreads,
                                          hdfe_coef_plan *plan)
{
    if (S->G >= 2 && S->maxiter >= HDFE_COEF_MIN_MAXITER && hdfe_coef_applies(S))
    {
        double *before = malloc((size_t)K * sizeof(double));
        if (before)
        {
            for (int k = 0; k < K; k++)
                before[k] = ppml_quad_dot(q + (size_t)k * N, q + (size_t)k * N, NULL, N);
            int declined = 0;
            hdfe_coef_plan_weights_id(plan, 0);
            HDFE_SolveResult direct =
                hdfe_coef_partial_out_plan(S, plan, q, N, K, HDFE_COEF_AUTO, &declined);
            if (declined)
                direct.status = 198;
            if (!direct.status)
                for (int k = 0; k < K; k++)
                {
                    double *column = q + (size_t)k * N;
                    if (ppml_quad_dot(column, column, NULL, N) <=
                        before[k] * fmin(1e-6, S->tolerance / 10))
                        memset(column, 0, (size_t)N * sizeof(double));
                }
            free(before);
            /* 430: the columns hold the last iterate, which differs from the
             * regressors by fixed effects only; the row iteration finishes */
            if (direct.status != 430)
                return direct;
        }
    }
    return ppml_reference_partial(S, q, N, K, nthreads);
}

int ppml_relu_basis(HDFE_State *S, const double *X, int N, int K, double *q, int nthreads,
                    hdfe_coef_plan *plan)
{
    if (!K)
        return 0;
    int rank = 0;

    memcpy(q, X, (size_t)N * K * sizeof(*q));
    HDFE_SolveResult projection = ppml_relu_partial(S, q, N, K, nthreads, plan);
    if (projection.status)
        return -projection.status;
    ST_int col;
    /* Each column is scaled by sqrt(w) row by row; its norm and that of the
     * unprojected column are chains of hypot() over the rows in order. The
     * 2K chains are independent, so each has its own thread (one thread per
     * column ran both of its chains one after the other); the values are
     * the same. */
    ST_double *chain = (ST_double *)malloc((size_t)2 * K * sizeof(ST_double));
    if (!chain)
        return -920;
    for (col = 0; col < K; col++)
    {
        ST_double *column = q + (size_t)col * N;
        ST_int i;
#pragma omp parallel for schedule(static) if (N > 100000)
        for (i = 0; i < N; i++)
            column[i] *= sqrt(S->weights[i]);
    }
#pragma omp parallel for schedule(dynamic, 1) if ((size_t)N * K > 100000)
    for (col = 0; col < 2 * K; col++)
    {
        const ST_int k = col / 2;
        ST_double norm = 0;
        if (col % 2 == 0)
            for (ST_int i = 0; i < N; i++)
                norm = hypot(norm, q[(size_t)k * N + i]);
        else
            for (ST_int i = 0; i < N; i++)
                norm = hypot(norm, X[(size_t)k * N + i] * sqrt(S->weights[i]));
        chain[col] = norm;
    }
    for (col = 0; col < K; col++)
    {
        const ST_int k = col;
        const ST_double norm = chain[2 * k], original_norm = chain[2 * k + 1];
        ST_double *column = q + (size_t)k * N;
        ST_int i;
        /* Do not amplify projection noise in an FE-collinear regressor
         * into an artificial separating direction. */
        if (norm < fmax(1e-9, 1e-8 * original_norm))
            memset(column, 0, (size_t)N * sizeof(*q));
        else
        {
#pragma omp parallel for schedule(static) if (N > 100000)
            for (i = 0; i < N; i++)
                column[i] /= norm;
        }
    }
    free(chain);
    ST_double *norms = (ST_double *)malloc((size_t)K * sizeof(ST_double));
    if (!norms)
        return -920;
    for (ST_int k = 0; k < K; k++)
    {
        ST_int pivot = k;
        ST_double best = 0;
        /* column norms in parallel, then the first largest as before */
#pragma omp parallel for schedule(static) if (K - k > 2 && (size_t)N * (K - k) > 200000)
        for (col = k; col < K; col++)
            norms[col] = fast_dot(q + (size_t)col * N, q + (size_t)col * N, N);
        for (ST_int j = k; j < K; j++)
        {
            if (norms[j] > best)
            {
                best = norms[j];
                pivot = j;
            }
        }
        if (best < 1e-20)
            break;
        for (ST_int i = 0; i < N; i++)
        {
            ST_double tmp = q[(size_t)k * N + i];
            q[(size_t)k * N + i] = q[(size_t)pivot * N + i];
            q[(size_t)pivot * N + i] = tmp;
            q[(size_t)k * N + i] /= sqrt(best);
        }
        rank++;
        /* the later columns are orthogonalized against column k independently */
#pragma omp parallel for schedule(static) if (K - k > 2 && (size_t)N * (K - k) > 200000)
        for (col = k + 1; col < K; col++)
        {
            for (ST_int pass = 0; pass < 2; pass++)
            {
                ST_double dot = fast_dot(q + (size_t)k * N, q + (size_t)col * N, N);
                for (ST_int i = 0; i < N; i++)
                    q[(size_t)col * N + i] -= dot * q[(size_t)k * N + i];
            }
        }
    }
    free(norms);
    return rank;
}

/* How far inside the band that counts as zero every fitted value of the
 * screen's step must be for the check to end there */
#define PPML_RELU_SCREEN_MARGIN 4.0
/* Smallest pivot, on a unit diagonal, that the screen solves the regressors'
 * cross products with */
#define PPML_RELU_SCREEN_PIVOT 1e-9

/* Screen. On data without separation the first step of the iteration ends
 * the check: the fitted values of the zero-outcome rows all fall inside the
 * band that counts as zero. This takes that step ahead of the basis: the
 * regressors and u less the fixed effects from one solve for the effects'
 * coefficients (every thread on the rows; the iteration uses one), u's
 * regression on the regressors from their cross products, and the fitted
 * values in one pass over the rows. A regressor counts as it does in the
 * basis: not when the effects absorb it or what is left of it is projection
 * noise.
 *
 * Returns 1 when every fitted value is inside the band by
 * PPML_RELU_SCREEN_MARGIN: nothing is separated and the basis is never
 * built. Otherwise nothing computed here is used. 2: a fitted value is near
 * or outside the band, or the solve does not apply or did not converge; the
 * iteration decides. 0: the cross products
 * cannot tell which regressors count (one sits at a threshold of the basis,
 * or is nearly a combination of the others); the basis can, and the step is
 * taken again with it. Negative: minus the status of a failure.
 * With one effect the projection is the exact demeaning, which reads S's
 * level counts (the caller updates them), and the basis has no rule for
 * columns the effect absorbs: only its noise rule counts. ss and wss: each
 * regressor's sum of squares, plain and with S->weights. plan: the fit's,
 * or NULL. q is scratch of N (K + 1) doubles. */
static ST_int ppml_relu_screen(const PPML_Options *options, HDFE_State *S, const ST_double *y,
                               const ST_double *X, const ST_double *u, ST_int N, ST_int K,
                               ST_int zeros, ST_double ratio, ST_double penalty,
                               const ST_double *ss, const ST_double *wss, hdfe_coef_plan *plan,
                               ST_double *q)
{
    if (S->G < 1 ||
        (S->G > 1 && (S->maxiter < HDFE_COEF_MIN_MAXITER || !hdfe_coef_applies(S))))
        return 2;
    const ST_int K1 = K + 1;
    ST_int result = 2, used = 0, i, k;
    /* size: each regressor's sum of squares, the same with the weights, and
     * the coefficients; cross: the cross products, their scaled copy for the
     * factorization, and the right-hand side */
    ST_double *size = (ST_double *)malloc((size_t)K1 * 3 * sizeof(ST_double));
    long double *cross = (long double *)malloc(((size_t)K1 * K1 * 2 + K1) * sizeof(long double));
    ST_int *order = (ST_int *)malloc((size_t)K1 * sizeof(ST_int));
    if (!size || !cross || !order)
    {
        result = -920;
        goto out;
    }
    ST_double *beta = size + (size_t)K1 * 2;
    long double *factor = cross + (size_t)K1 * K1;
    long double *rhs = factor + (size_t)K1 * K1;
    for (k = 0; k < K; k++)
    {
        const ST_double *source = X + (size_t)k * N;
        ST_double *column = q + (size_t)k * N;
#pragma omp parallel for schedule(static) if (N > 100000)
        for (i = 0; i < N; i++)
            column[i] = source[i];
        size[k] = ss[k];
        size[K1 + k] = wss[k];
    }
    {
        ST_double *column = q + (size_t)K * N;
#pragma omp parallel for schedule(static) if (N > 100000)
        for (i = 0; i < N; i++)
            column[i] = u[i];
    }
    HDFE_SolveResult direct;
    if (S->G == 1)
        direct = partial_out_columns(S, q, N, K1, 1);
    else
    {
        int declined = 0;
        hdfe_coef_plan_weights_id(plan, 0);
        direct = hdfe_coef_partial_out_plan(S, plan, q, N, K1, HDFE_COEF_AUTO, &declined);
        if (declined)
            direct.status = 198;
    }
    if (direct.status == 1 || direct.status == 920)
    {
        result = -direct.status;
        goto out;
    }
    if (direct.status)
        goto out;
    ctools_kahan_cross_weighted(q, S->weights, N, K1, cross);

    /* Which regressors count: the two rules of the basis (ppml_relu_partial_basis
     * and ppml_relu_basis) on these sums. Within a small factor of either
     * threshold the basis decides. */
    const ST_double absorbed = S->G == 1 ? 0.0 : fmin(1e-6, S->tolerance / 10);
    for (k = 0; k < K; k++)
    {
        const ST_double *column = q + (size_t)k * N;
        const ST_double left = ppml_quad_dot(column, column, NULL, N);
        const ST_double norm = sqrt((ST_double)cross[(size_t)k * K1 + k]);
        const ST_double floor_absorbed = size[k] * absorbed;
        const ST_double floor_noise = fmax(1e-9, 1e-8 * sqrt(size[K1 + k]));
        if (!isfinite(left) || !isfinite(norm) || !isfinite(floor_absorbed) ||
            !isfinite(floor_noise))
            goto out;
        if (left <= floor_absorbed / 4 || norm < floor_noise / 2)
            continue;
        if (left <= floor_absorbed * 4 || norm < floor_noise * 2)
        {
            result = 0;
            goto out;
        }
        order[used++] = k;
    }

    /* u on the regressors that count: Cholesky with pivoting of their cross
     * products scaled to a unit diagonal */
    for (ST_int a = 0; a < used; a++)
    {
        const ST_int ka = order[a];
        const long double scale_a = sqrtl(cross[(size_t)ka * K1 + ka]);
        for (ST_int b = 0; b < used; b++)
        {
            const ST_int kb = order[b];
            const long double scale_b = sqrtl(cross[(size_t)kb * K1 + kb]);
            const long double product =
                ka <= kb ? cross[(size_t)ka * K1 + kb] : cross[(size_t)kb * K1 + ka];
            factor[(size_t)a * K1 + b] = product / (scale_a * scale_b);
        }
        rhs[a] = cross[(size_t)ka * K1 + K] / scale_a;
    }
    for (ST_int j = 0; j < used; j++)
    {
        ST_int pivot = j;
        for (ST_int a = j + 1; a < used; a++)
            if (factor[(size_t)a * K1 + a] > factor[(size_t)pivot * K1 + pivot])
                pivot = a;
        if (!(factor[(size_t)pivot * K1 + pivot] >= PPML_RELU_SCREEN_PIVOT))
        {
            result = 0;
            goto out;
        }
        if (pivot != j)
        {
            for (ST_int b = 0; b < used; b++)
            {
                const long double held = factor[(size_t)j * K1 + b];
                factor[(size_t)j * K1 + b] = factor[(size_t)pivot * K1 + b];
                factor[(size_t)pivot * K1 + b] = held;
            }
            for (ST_int a = 0; a < used; a++)
            {
                const long double held = factor[(size_t)a * K1 + j];
                factor[(size_t)a * K1 + j] = factor[(size_t)a * K1 + pivot];
                factor[(size_t)a * K1 + pivot] = held;
            }
            const long double held = rhs[j];
            rhs[j] = rhs[pivot];
            rhs[pivot] = held;
            const ST_int moved = order[j];
            order[j] = order[pivot];
            order[pivot] = moved;
        }
        const long double diagonal = sqrtl(factor[(size_t)j * K1 + j]);
        factor[(size_t)j * K1 + j] = diagonal;
        for (ST_int a = j + 1; a < used; a++)
            factor[(size_t)a * K1 + j] /= diagonal;
        for (ST_int a = j + 1; a < used; a++)
            for (ST_int b = j + 1; b <= a; b++)
            {
                factor[(size_t)a * K1 + b] -=
                    factor[(size_t)a * K1 + j] * factor[(size_t)b * K1 + j];
                factor[(size_t)b * K1 + a] = factor[(size_t)a * K1 + b];
            }
    }
    for (ST_int a = 0; a < used; a++)
    {
        for (ST_int b = 0; b < a; b++)
            rhs[a] -= factor[(size_t)a * K1 + b] * rhs[b];
        rhs[a] /= factor[(size_t)a * K1 + a];
    }
    for (ST_int a = used - 1; a >= 0; a--)
    {
        for (ST_int b = a + 1; b < used; b++)
            rhs[a] -= factor[(size_t)b * K1 + a] * rhs[b];
        rhs[a] /= factor[(size_t)a * K1 + a];
    }
    for (ST_int a = 0; a < used; a++)
        beta[a] = (ST_double)(rhs[a] / sqrtl(cross[(size_t)order[a] * K1 + order[a]]));

    const ST_double delta =
        fmax((ST_double)zeros / penalty * ratio * ratio, 1e-8) + options->relu_tol;
    const ST_double *projected = q + (size_t)K * N;
    ST_double lowest = 0.0, highest = 0.0;
    int not_finite = 0;
#pragma omp parallel for schedule(static) reduction(min : lowest) reduction(max : highest)       \
    reduction(| : not_finite) if (N > 100000)
    for (i = 0; i < N; i++)
        if (y[i] == 0)
        {
            ST_double residual = projected[i];
            for (ST_int a = 0; a < used; a++)
                residual -= beta[a] * q[(size_t)order[a] * N + i];
            const ST_double fitted = u[i] - residual;
            if (!isfinite(fitted))
                not_finite |= 1;
            else
            {
                if (fitted < lowest)
                    lowest = fitted;
                if (fitted > highest)
                    highest = fitted;
            }
        }
    if (!not_finite && lowest >= -0.1 * delta / PPML_RELU_SCREEN_MARGIN &&
        highest <= delta / PPML_RELU_SCREEN_MARGIN)
        result = 1;
out:
    free(size);
    free(cross);
    free(order);
    return result;
}

/* How far the candidate certificate z (N) is from the span of the regressors
 * and the fixed effects: *gap is the largest absolute residual of its
 * unweighted projection on them. z less its residuals is in the span to
 * rounding whatever the projection's own accuracy, so an inexact projection
 * can only make the gap too large. (With the penalty weights the rows a
 * million times lighter than the others converge too poorly to tell.)
 * z becomes the residuals and q (N K) the unweighted basis; S->weights are
 * left at 1 with their level counts. Returns 0 or minus the status of a
 * failure. */
static ST_int ppml_relu_gap(HDFE_State *S, const ST_double *X, ST_int N, ST_int K, ST_double *q,
                            ST_double *z, ST_int nthreads, hdfe_coef_plan *plan, ST_double *gap)
{
    ST_int i;
#pragma omp parallel for schedule(static) if (N > 100000)
    for (i = 0; i < N; i++)
        S->weights[i] = 1.0;
    ppml_update_fe_weights(S, S->weights, N);
    const ST_int rank = ppml_relu_basis(S, X, N, K, q, nthreads, plan);
    if (rank < 0)
        return rank;
    /* ppml_reference_partial() sets a residual to zero whose sum of squares is
     * below a tenth of the tolerance times the column's: tight, so that this
     * hides no gap that counts */
    const ST_double tolerance = S->tolerance;
    S->tolerance = 1e-12;
    const HDFE_SolveResult projection = ppml_relu_partial(S, z, N, 1, nthreads, plan);
    S->tolerance = tolerance;
    /* 430: the last iterate, like any, differs from z by an element of the span */
    if (projection.status && projection.status != 430)
        return -projection.status;
    for (ST_int pass = 0; pass < 2; pass++)
        for (ST_int k = 0; k < rank; k++)
        {
            const ST_double *column = q + (size_t)k * N;
            const ST_double dot = fast_dot(column, z, N);
#pragma omp parallel for schedule(static) if (N > 100000)
            for (i = 0; i < N; i++)
                z[i] -= dot * column[i];
        }
    ST_double largest = 0.0;
    for (i = 0; i < N; i++)
    {
        if (!isfinite(z[i]))
            largest = INFINITY;
        largest = fmax(largest, fabs(z[i]));
    }
    *gap = largest;
    return 0;
}

ST_int ppml_relu_ex(const PPML_Options *options, HDFE_State *S, const ST_double *y,
                    const ST_double *X, ST_int N, ST_int K, ST_int *separated, ST_int nthreads,
                    ST_double *certificate)
{
    return ppml_relu_ex2(options, S, y, X, N, K, separated, nthreads, certificate, NULL);
}

ST_int ppml_relu_ex2(const PPML_Options *options, HDFE_State *S, const ST_double *y,
                     const ST_double *X, ST_int N, ST_int K, ST_int *separated, ST_int nthreads,
                     ST_double *certificate, ST_int *iterations)
{
    return ppml_relu_ex3(options, S, y, X, N, K, separated, nthreads, certificate, iterations,
                         NULL, NULL);
}

ST_int ppml_relu_ex3(const PPML_Options *options, HDFE_State *S, const ST_double *y,
                     const ST_double *X, ST_int N, ST_int K, ST_int *separated, ST_int nthreads,
                     ST_double *certificate, ST_int *iterations, hdfe_coef_plan *plan,
                     ST_double *scratch)
{
    return ppml_relu_ex4(options, S, y, X, N, K, separated, nthreads, certificate, iterations,
                         plan, scratch, NULL);
}

/* Whether nothing is left for the ReLU iteration to find in a sample in
 * which no two effects separate a row: 1 when no certificate can have a
 * regressor in it (ppml_simplex_clear) and the effects alone separate no
 * row (ppml_effects_settled); 0 when that is not shown; negative: minus the
 * status of a failure. q: N x K scratch. *reset is set when S->weights and
 * S->tolerance were changed (the simplex screen sets its own). */
static ST_int ppml_relu_nothing_left(const PPML_Options *options, HDFE_State *S,
                                     const ST_double *y, const ST_double *X, ST_int N, ST_int K,
                                     hdfe_coef_plan *plan, const ppml_relu_known *known,
                                     ST_double *q, int *reset)
{
    ST_int *levels[10];
    ST_int counts[10];
    if (S->G < 2 || S->G > 10)
        return 0;
    for (ST_int g = 0; g < S->G; g++)
    {
        if (S->factors[g].slope)
            return 0;
        levels[g] = S->factors[g].levels;
        counts[g] = S->factors[g].num_levels;
    }
    const ST_int settled = ppml_effects_settled(y, levels, counts, S->G, N);
    if (settled < 0)
        return -920;
    if (!settled)
        return 0;
    if (K == 0 || known->clear)
        return 1;
    *reset = 1;
    return ppml_simplex_clear(options, S, y, X, known->w_user, known->weight_type, NULL, N, K, q,
                              plan);
}

/* To rule out separation by the effects alone, it suffices to prove that
 * their design on positive outcomes has full rank after omitting one
 * reference level per effect except the largest. Difference within that
 * effect, using one positive row per level. A full set of pivots modulo
 * two exhibits an odd determinant, hence a nonsingular real minor. Failure
 * to find it says nothing and leaves the ordinary screen in charge. */
static int ppml_positive_fe_rank(const HDFE_State *S, const ST_double *y, ST_int N)
{
    enum { max_cols = 1024 };
    if (S->G < 3 || S->G > 10 || N < 100000)
        return 0;
    ST_int base[10], order[10], m = 0;
    /* Eliminate the sparsest columns first. */
    for (ST_int g = 0; g < S->G; g++)
    {
        if (S->factors[g].slope || S->factors[g].num_levels < 1)
            return 0;
        ST_int j = g;
        while (j && S->factors[g].num_levels > S->factors[order[j - 1]].num_levels)
        {
            order[j] = order[j - 1];
            j--;
        }
        order[j] = g;
    }
    const ST_int B = order[0];
    const ST_int L = S->factors[B].num_levels;
    if (L > N / 32 || L > 65536)
        return 0;
    for (ST_int j = 1; j < S->G; j++)
    {
        const ST_int g = order[j];
        if (S->factors[g].num_levels - 1 > max_cols - m)
            return 0;
        base[g] = m;
        m += S->factors[g].num_levels - 1;
    }
    if (!m)
        return 0;
    const ST_int words = (m + 63) / 64;
    const ST_int *lev = S->factors[B].levels;
    ST_int *anchor = calloc((size_t)L, sizeof(*anchor));
    uint64_t *basis = calloc((size_t)m * words, sizeof(*basis));
    int rank = 0;
    if (!anchor || !basis)
        goto done;
    ST_int left = L;
    /* A firm-sorted panel can have its last new level near the very
     * end. Try the start of every run before scanning the prefix. Only
     * observed positive rows with the corresponding level count. */
    if (lev[0] == lev[1] && N % L == 0)
    {
        const ST_int width = N / L;
        for (ST_int start = 0; start < N; start += width)
            for (ST_int i = start; i < start + 16; i++)
                if (y[i] > 0 && !anchor[lev[i] - 1])
                {
                    anchor[lev[i] - 1] = i + 1;
                    left--;
                    break;
                }
    }
    const ST_int stop = N / 8 < 24 * L ? N / 8 : 24 * L;
    for (ST_int i = 0; i < stop && left; i++)
        if (y[i] > 0 && !anchor[lev[i] - 1])
        {
            anchor[lev[i] - 1] = i + 1;
            left--;
        }
    if (left)
        goto done;
    /* Spread the probes over the sample to include time effects. Bound
     * the work on dependent rows, which may eliminate many pivots without
     * adding one. The 1,024-column limit caps the basis at 128 KiB. */
    int budget = 512 * m;
    for (ST_int i = 0; i < 12 * m && rank < m; i++)
    {
        const ST_int r = (ST_int)((long long)(i % 127) * N / 127) + i / 127;
        if (r >= N)
            break;
        const ST_int q = anchor[lev[r] - 1] - 1;
        if (r == q || !(y[r] > 0))
            continue;
        uint64_t row[max_cols / 64] = {0};
        for (ST_int g = 0; g < S->G; g++)
        {
            if (g == B)
                continue;
            const ST_int *v = S->factors[g].levels;
            const ST_int a = base[g] + v[r] - 2, b = base[g] + v[q] - 2;
            if (v[r] > 1)
                row[a / 64] ^= UINT64_C(1) << (a % 64);
            if (v[q] > 1)
                row[b / 64] ^= UINT64_C(1) << (b % 64);
        }
        for (ST_int j = 0; j < words; j++)
        {
            while (row[j])
            {
                const int pivot = 64 * j + __builtin_ctzll(row[j]);
                uint64_t *p = basis + (size_t)pivot * words;
                if (!p[j])
                {
                    memcpy(p + j, row + j, (size_t)(words - j) * sizeof(*row));
                    rank++;
                    break;
                }
                if (--budget == 0)
                    goto done;
                for (ST_int k = j; k < words; k++)
                    row[k] ^= p[k];
            }
            if (row[j])
                break;
        }
    }
done:
    free(basis);
    free(anchor);
    return rank == m;
}

ST_int ppml_relu_ex4(const PPML_Options *options, HDFE_State *S, const ST_double *y,
                     const ST_double *X, ST_int N, ST_int K, ST_int *separated, ST_int nthreads,
                     ST_double *certificate, ST_int *iterations, hdfe_coef_plan *plan,
                     ST_double *scratch, const ppml_relu_known *known)
{
    ST_int zeros = 0, rank = 0, rc = 0;
    if (iterations)
        *iterations = 0;
    ST_double saved_tol = S->tolerance;
    const ST_double penalty = 67108864.0;
    memset(separated, 0, (size_t)N * sizeof(*separated));
#pragma omp parallel for schedule(static) reduction(+ : zeros) if (N > 100000)
    for (ST_int i = 0; i < N; i++)
        zeros += y[i] == 0;
    if (!zeros)
        return 0;
    if (known && known->pairs && (known->clear || !K) && ppml_positive_fe_rank(S, y, N))
        return 0;
    /* q (N (K + 1)) and u (N), from the caller's scratch when there is one;
     * r, fit and last only past the screen */
    ST_double *q = scratch ? scratch : malloc((size_t)N * (K + 1) * sizeof(*q));
    ST_double *u = scratch ? scratch + (size_t)N * (K + 1) : malloc((size_t)N * sizeof(*u));
    ST_double *r = NULL, *fit = NULL, *last = NULL, *constrained = NULL;
    ST_double *squares = malloc((size_t)(K > 0 ? K : 1) * 2 * sizeof(*squares));
    if (!q || !u || !squares)
    {
        rc = -920;
        goto done;
    }
    /* Two effects: whether anything is left to find costs less to ask than
     * the screen below (ppml_relu_nothing_left) */
    if (known && known->pairs && S->G == 2)
    {
        int reset = 0;
        const ST_int nothing = ppml_relu_nothing_left(options, S, y, X, N, K, plan, known, q, &reset);
        if (nothing)
        {
            if (nothing < 0)
                rc = nothing;
            goto done;
        }
    }
    /* The loops over the rows below that are marked parallel compute each
     * row from that row alone (minima and counts are exact in any order),
     * so the threads change no result. */
#pragma omp parallel for schedule(static) if (N > 100000)
    for (ST_int i = 0; i < N; i++)
    {
        S->weights[i] = y[i] == 0 ? 1.0 : penalty;
        u[i] = y[i] == 0;
    }
    /* the one-effect screen reads the level counts; the solve for the
     * coefficients does not */
    if (S->G == 1)
        ppml_update_fe_weights(S, S->weights, N);
    S->tolerance = fmax(1e-13, options->relu_tol * options->relu_tol);
    ST_double norm_zero = 0.0, norm_positive = 0.0;
    /* (a column's two sums run over its rows in order; the columns are
     * independent and their maxima exact in any order) */
#pragma omp parallel for schedule(dynamic, 1) reduction(max : norm_zero, norm_positive)           \
    if (K > 1 && (size_t)N * K > 200000)
    for (ST_int k = 0; k < K; k++)
    {
        ST_double zero_norm = 0.0, positive_norm = 0.0;
        /* the column's sums of squares, plain and weighted, which size the
         * screen's thresholds (far from them by factors) */
        ST_double plain = 0.0, weighted = 0.0;
        for (ST_int i = 0; i < N; i++)
        {
            const ST_double x = X[(size_t)k * N + i];
            const ST_double square = x * x;
            plain += square;
            if (y[i] == 0)
            {
                zero_norm += fabs(x);
                weighted += square;
            }
            else
            {
                positive_norm += fabs(x);
                weighted += penalty * square;
            }
        }
        squares[k] = plain;
        squares[K + k] = weighted;
        norm_zero = fmax(norm_zero, zero_norm);
        norm_positive = fmax(norm_positive, positive_norm);
    }
    ST_double ratio = norm_positive > 0 ? fmax(norm_zero / norm_positive, 1.0) : 1.0;
    const ST_int screened = ppml_relu_screen(options, S, y, X, u, N, K, zeros, ratio, penalty,
                                             squares, squares + K, plan, q);
    if (screened < 0 || screened == 1)
    {
        if (screened < 0)
            rc = screened;
        else if (iterations)
            *iterations = 1;
        goto done;
    }
    /* Three or more effects whose screen did not pass: the same question
     * before the iteration */
    if (known && known->pairs && S->G > 2)
    {
        int reset = 0;
        const ST_int nothing = ppml_relu_nothing_left(options, S, y, X, N, K, plan, known, q, &reset);
        if (nothing)
        {
            if (nothing < 0)
                rc = nothing;
            else if (iterations)
                *iterations = 1;
            goto done;
        }
        if (reset)
        {
#pragma omp parallel for schedule(static) if (N > 100000)
            for (ST_int i = 0; i < N; i++)
                S->weights[i] = y[i] == 0 ? 1.0 : penalty;
            S->tolerance = fmax(1e-13, options->relu_tol * options->relu_tol);
        }
    }
    /* the iteration on the rows, where a projection falls back to it, reads
     * the level counts */
    if (S->G > 1)
        ppml_update_fe_weights(S, S->weights, N);
    r = malloc((size_t)N * sizeof(*r));
    fit = malloc((size_t)N * sizeof(*fit));
    last = calloc((size_t)N * 4, sizeof(*last));
    if (!r || !fit || !last)
    {
        rc = -920;
        goto done;
    }
    rank = ppml_relu_basis(S, X, N, K, q, nthreads, plan);
    if (rank < 0)
    {
        rc = rank;
        goto done;
    }
    /* Where the screen could not tell which regressors count, the same step
     * with the basis, which can: u less the fixed effects from the solve for
     * their coefficients, orthogonalized against the basis. Inside the band
     * by PPML_RELU_SCREEN_MARGIN there is nothing to do; otherwise nothing
     * of it is used and the iteration decides. */
    if (!screened && S->G >= 2 && S->maxiter >= HDFE_COEF_MIN_MAXITER && hdfe_coef_applies(S))
    {
        ST_int i;
#pragma omp parallel for schedule(static) if (N > 100000)
        for (i = 0; i < N; i++)
            r[i] = u[i];
        int declined = 0;
        hdfe_coef_plan_weights_id(plan, 0);
        HDFE_SolveResult direct =
            hdfe_coef_partial_out_plan(S, plan, r, N, 1, HDFE_COEF_AUTO, &declined);
        if (declined)
            direct.status = 198;
        if (direct.status == 1 || direct.status == 920)
        {
            rc = -direct.status;
            goto done;
        }
        if (!direct.status)
        {
#pragma omp parallel for schedule(static) if (N > 100000)
            for (i = 0; i < N; i++)
                r[i] *= sqrt(S->weights[i]);
            for (ST_int pass = 0; pass < 2; pass++)
                for (ST_int k = 0; k < rank; k++)
                {
                    const ST_double dot = fast_dot(q + (size_t)k * N, r, N);
#pragma omp parallel for schedule(static) if (N > 100000)
                    for (i = 0; i < N; i++)
                        r[i] -= dot * q[(size_t)k * N + i];
                }
            const ST_double delta =
                fmax(fast_dot(u, u, N) / penalty * ratio * ratio, 1e-8) + options->relu_tol;
            ST_double lowest = 0.0, highest = 0.0;
            int not_finite = 0;
#pragma omp parallel for schedule(static) reduction(min : lowest) reduction(max : highest)       \
    reduction(| : not_finite) if (N > 100000)
            for (i = 0; i < N; i++)
                if (y[i] == 0)
                {
                    const ST_double fitted = u[i] - r[i] / sqrt(S->weights[i]);
                    if (!isfinite(fitted))
                        not_finite |= 1;
                    else
                    {
                        if (fitted < lowest)
                            lowest = fitted;
                        if (fitted > highest)
                            highest = fitted;
                    }
                }
            if (!not_finite && lowest >= -0.1 * delta / PPML_RELU_SCREEN_MARGIN &&
                highest <= delta / PPML_RELU_SCREEN_MARGIN)
            {
                if (iterations)
                    *iterations = 1;
                goto done;
            }
        }
    }
    double ee_cumulative = 0, ee_boundary = zeros, progress1 = 0, progress2 = 0,
           acceleration_value = 1;
    int candidates1 = -1, candidates2 = -1, stuck = 0;
    for (ST_int iter = 0; iter < options->relu_maxiter; iter++)
    {
        if (ctools_cancel_requested()) { rc = -1; goto done; }
        if (iterations)
            *iterations = iter + 1;
#pragma omp parallel for schedule(static) if (N > 100000)
        for (int i = 0; i < N; i++)
        {
            r[i] = u[i] + last[i] - last[(size_t)N + i];
            last[(size_t)N + i] = u[i];
        }
        HDFE_SolveResult projection = ppml_relu_partial(S, r, N, 1, nthreads, plan);
        memcpy(last, r, (size_t)N * sizeof(*r));
        if (projection.status)
        {
            rc = -projection.status;
            goto done;
        }
#pragma omp parallel for schedule(static) if (N > 100000)
        for (ST_int i = 0; i < N; i++)
            r[i] *= sqrt(S->weights[i]);
        for (ST_int pass = 0; pass < 2; pass++)
        {
            for (ST_int k = 0; k < rank; k++)
            {
                ST_double dot = fast_dot(q + (size_t)k * N, r, N);
#pragma omp parallel for schedule(static) if (N > 100000)
                for (ST_int i = 0; i < N; i++)
                    r[i] -= dot * q[(size_t)k * N + i];
            }
        }
        ST_double delta =
            fmax(fast_dot(u, u, N) / penalty * ratio * ratio, 1e-8) + options->relu_tol;
        ST_double min_fit = 0.0, min_resid = 0.0;
#pragma omp parallel for schedule(static) reduction(min : min_fit, min_resid) if (N > 100000)
        for (ST_int i = 0; i < N; i++)
        {
            r[i] /= sqrt(S->weights[i]);
            fit[i] = y[i] == 0 ? u[i] - r[i] : 0.0;
            if (fit[i] >= -0.1 * delta && fit[i] <= delta)
                fit[i] = 0;
            if (y[i] == 0)
            {
                min_fit = fmin(min_fit, fit[i]);
                min_resid = fmin(min_resid, fabs(r[i]) < options->relu_zero_tol ? 0 : r[i]);
            }
        }
        int candidates = 0;
#pragma omp parallel for schedule(static) reduction(+ : candidates) if (N > 100000)
        for (int i = 0; i < N; i++)
            candidates += y[i] == 0 && fit[i] > delta;
        double ee = ppml_quad_dot(r, r, NULL, N);
        ee_cumulative += iter ? 2 * ee : ee;
        double progress = 100 * ee_cumulative / ee_boundary;
        if (options->relu_accelerate && iter >= 3 && progress - progress2 < 1 &&
            candidates == candidates2)
            stuck = 1;
        progress2 = progress1;
        progress1 = progress;
        candidates2 = candidates1;
        candidates1 = candidates;
        /* The rows at which the iteration may end: with no negative fit, the
         * rows with a positive one; with no negative residual, those of them
         * without a positive residual. (The residuals are orthogonal to every
         * certificate, so a row with a positive one has a zero in all of
         * them.) That shows which rows are not separated, not that the others
         * are: fit on the candidates and zero elsewhere, z, must itself be a
         * certificate, that is in the span of the regressors and the effects.
         *
         * z less the projection's residuals e is in the span. It is a
         * certificate as far as this check can tell zero from positive when
         * |e| <= delta, the band that counts as zero here, and when |e| is
         * small against every candidate's z, which keeps them all positive.
         * At a finite maximum the scores y - mu are orthogonal to z - e, so
         * the candidates' sum of mu z is at most max|e| times the sum of
         * |y - mu|: rows accepted here have fitted means of nearly zero
         * whether or not the maximum is finite. */
        if (min_fit >= 0 || min_resid >= 0)
        {
            ST_int candidates_now = 0;
            ST_double smallest = INFINITY, gap = 0.0;
            for (ST_int i = 0; i < N; i++)
            {
                const int excluded = min_fit < 0 && r[i] > delta;
                separated[i] = y[i] == 0 && fit[i] > 0 && !excluded;
                if (separated[i])
                {
                    candidates_now++;
                    smallest = fmin(smallest, fit[i]);
                }
                else if (y[i] == 0 && excluded)
                    separated[i] = -1;
            }
            if (candidates_now)
            {
#pragma omp parallel for schedule(static) if (N > 100000)
                for (ST_int i = 0; i < N; i++)
                    r[i] = separated[i] == 1 ? fit[i] : 0.0;
                rc = ppml_relu_gap(S, X, N, K, q, r, nthreads, plan, &gap);
                if (rc)
                    goto done;
            }
            if (gap <= fmin(delta, 0.1 * smallest))
            {
                for (ST_int i = 0; i < N; i++)
                {
                    separated[i] = separated[i] == 1;
                    if (certificate)
                        certificate[i] = separated[i] ? fit[i] : 0;
                }
                rc = candidates_now;
                goto done;
            }
            /* Not a certificate: the iteration goes on, with the rows just
             * shown not to be separated held at zero as those with a positive
             * outcome are. (S->weights are 1 now: the update below sets them
             * and rebuilds the basis.) */
            for (ST_int i = 0; i < N; i++)
            {
                if (separated[i] < 0)
                {
                    if (!constrained)
                    {
                        constrained = malloc((size_t)N * sizeof(*constrained));
                        if (!constrained)
                        {
                            rc = -920;
                            goto done;
                        }
                        memcpy(constrained, y, (size_t)N * sizeof(*constrained));
                        y = constrained;
                    }
                    constrained[i] = 1.0;
                    fit[i] = 0.0;
                }
                separated[i] = 0;
            }
        }
        int changed_weights = 0, accelerated = 0;
        if (stuck)
            for (int i = 0; i < N; i++)
                accelerated += y[i] == 0 &&
                               last[(size_t)3 * N + i] < 1.01 * last[(size_t)2 * N + i] &&
                               last[(size_t)2 * N + i] < 1.01 * fit[i] && fit[i] < -.1 * delta;
        acceleration_value = accelerated ? fmin(256, 4 * acceleration_value) : 1;
        for (int i = 0; i < N; i++)
        {
            double w = y[i] > 0 ? penalty : 1;
            if (stuck && y[i] == 0 && last[(size_t)3 * N + i] < 1.01 * last[(size_t)2 * N + i] &&
                last[(size_t)2 * N + i] < 1.01 * fit[i] && fit[i] < -.1 * delta)
                w = acceleration_value;
            changed_weights |= S->weights[i] != w;
            S->weights[i] = w;
            last[(size_t)3 * N + i] = last[(size_t)2 * N + i];
            last[(size_t)2 * N + i] = fit[i];
            u[i] = fmax(fit[i], 0);
        }
        if (changed_weights)
        {
            ppml_update_fe_weights(S, S->weights, N);
            rank = ppml_relu_basis(S, X, N, K, q, nthreads, plan);
            if (rank < 0)
            {
                rc = rank;
                goto done;
            }
        }
    }
    /* As in ppmlhdfe's default non-strict ReLU check, a limit does not
     * certify any observation as separated. IRLS still must converge.
     * *iterations < 0 tells the caller the limit was reached (ppmlhdfe says
     * so). */
    if (options->relu_strict)
        rc = -9010;
    else if (iterations)
        *iterations = -options->relu_maxiter;
done:
    S->tolerance = saved_tol;
    if (!scratch)
    {
        free(q);
        free(u);
    }
    free(squares);
    free(r);
    free(fit);
    free(last);
    free(constrained);
    return rc;
}

ST_int ppml_relu(const PPML_Options *options, HDFE_State *S, const double *y, const double *X,
                 int N, int K, int *mask, int threads)
{
    return ppml_relu_ex(options, S, y, X, N, K, mask, threads, NULL);
}

void ppml_format_small_g(char *buffer, size_t size, double value)
{
    /* Mata's %g of the small positive values ppmlhdfe reports: four
     * decimals and a two-digit exponent (three decimals with three digits) */
    if (!(value > 0) || !isfinite(value)) {
        snprintf(buffer, size, "%g", value);
        return;
    }
    int exponent = (int)floor(log10(value));
    double mantissa = value / pow(10.0, exponent);
    int digits = (exponent <= -100 || exponent >= 100) ? 3 : 4;
    double scale = pow(10.0, digits);
    mantissa = floor(mantissa * scale + 0.5) / scale;
    if (mantissa >= 10.0) {
        mantissa /= 10.0;
        exponent++;
    }
    else if (mantissa < 1.0) {
        mantissa *= 10.0;
        exponent--;
    }
    snprintf(buffer, size, "%.*fe%c%0*d", digits, mantissa, exponent < 0 ? '-' : '+',
             (exponent <= -100 || exponent >= 100) ? 3 : 2, exponent < 0 ? -exponent : exponent);
}
