#include "cppmlhdfe_internal.h"

int ppml_simplex_tableau(double *X, int n, int k, int maxiter, int *separated)
{
    double *A = calloc((size_t)n * k, sizeof(double));
    double *column = malloc((size_t)n * sizeof(double));
    double *row = malloc((size_t)k * sizeof(double));
    double *cost = malloc((size_t)n * sizeof(double));
    int *basic = malloc((size_t)n * sizeof(int));
    int *nonbasic = malloc((size_t)k * sizeof(int));
    int *used = calloc((size_t)n, sizeof(int));
    int rc = 0, rank = 0, m = 0;
    if (!A || !column || !row || !cost || !basic || !nonbasic || !used)
    {
        rc = -920;
        goto done;
    }
    for (int j = 0; j < k; j++)
    {
        int p = -1;
        for (int i = 0; i < n; i++)
            if (fabs(X[(size_t)i * k + j]) > 1.4210854715202004e-14)
            {
                p = i;
                break;
            }
        if (p < 0)
            continue;
        double pivot = -1 / X[(size_t)p * k + j];
        for (int l = 0; l < k; l++)
            row[l] = X[(size_t)p * k + l] * pivot;
        for (int i = 0; i < n; i++)
            column[i] = X[(size_t)i * k + j];
        A[(size_t)p * k + rank] = 1;
        for (int i = 0; i < n; i++)
            if (i != p)
                for (int l = 0; l <= rank; l++)
                {
                    double z = A[(size_t)i * k + l] + column[i] * pivot * A[(size_t)p * k + l];
                    A[(size_t)i * k + l] = fabs(z) < 1.4210854715202004e-14 ? 0 : z;
                }
        memset(A + (size_t)p * k, 0, k * sizeof(double));
        for (int i = 0; i < n; i++)
            for (int l = 0; l < k; l++)
            {
                double z = X[(size_t)i * k + l] + column[i] * row[l];
                X[(size_t)i * k + l] = fabs(z) < 1.4210854715202004e-14 ? 0 : z;
            }
        nonbasic[rank++] = p;
        used[p] = 1;
    }
    for (int i = 0; i < n; i++)
    {
        cost[i] = 1;
        if (!used[i])
            basic[m++] = i;
    }
    if (!rank)
        goto done;
    if (!m)
    {
        for (int i = 0; i < n; i++)
            separated[i] = 1;
        rc = n;
        goto done;
    }
    for (int i = 0; i < m; i++)
        for (int j = 0; j < rank; j++)
            X[(size_t)i * rank + j] = A[(size_t)basic[i] * k + j];
    for (int iter = 0; iter < maxiter; iter++)
    {
        if (ctools_cancel_requested()) { rc = -1; goto done; }
        int enter = -1;
        double gain = 0;
        for (int j = 0; j < rank; j++)
        {
            double reduced = cost[nonbasic[j]];
            for (int i = 0; i < m; i++)
                reduced -= cost[basic[i]] * X[(size_t)i * rank + j];
            if (reduced > gain + 1.4210854715202004e-14)
            {
                gain = reduced;
                enter = j;
            }
        }
        if (enter < 0)
        {
            for (int i = 0; i < n; i++)
            {
                separated[i] = cost[i] == 0;
                rc += separated[i];
            }
            goto done;
        }
        int leave = -1;
        double maximum = 0;
        for (int i = 0; i < m; i++)
            if (X[(size_t)i * rank + enter] > maximum)
            {
                maximum = X[(size_t)i * rank + enter];
                leave = i;
            }
        if (leave < 0)
        {
            cost[nonbasic[enter]] = 0;
            for (int i = 0; i < m; i++)
                if (X[(size_t)i * rank + enter] < 0)
                    cost[basic[i]] = 0;
            continue;
        }
        double pivot = X[(size_t)leave * rank + enter];
        for (int j = 0; j < rank; j++)
            row[j] = X[(size_t)leave * rank + j] / pivot;
        for (int i = 0; i < m; i++)
            column[i] = X[(size_t)i * rank + enter];
        for (int i = 0; i < m; i++)
            for (int j = 0; j < rank; j++)
            {
                double z = i == leave ? row[j] : X[(size_t)i * rank + j] - column[i] * row[j];
                X[(size_t)i * rank + j] = fabs(z) < 1.7763568394002505e-15 ? 0 : z;
            }
        for (int i = 0; i < m; i++)
            X[(size_t)i * rank + enter] = i == leave ? 1 / pivot : -column[i] / pivot;
        int temp = basic[leave];
        basic[leave] = nonbasic[enter];
        nonbasic[enter] = temp;
    }
    rc = -430;
done:
    free(A);
    free(column);
    free(row);
    free(cost);
    free(basic);
    free(nonbasic);
    free(used);
    return rc;
}

/* A column within this factor of a threshold of ppml_simplex() is left to its
 * exact sequence */
#define PPML_SIMPLEX_SCREEN_MARGIN 1e4

/* The smallest permitted pivot also depends on an upper bound on the
 * full sample's largest diagonal when screening on a subset of rows. */
static int ppml_simplex_pivots(const double *data, const double *weights, int N, int K,
                               double largest)
{
    /* cross: the cross products (upper triangle), then the factor */
    long double *cross = (long double *)malloc(2 * (size_t)K * (size_t)K * sizeof(long double));
    if (!cross)
        return 0;
    long double *L = cross + (size_t)K * (size_t)K;
    ctools_kahan_cross_weighted(data, weights, N, K, cross);
    for (int j = 0; j < K; j++)
        largest = fmax(largest, (double)cross[(size_t)j * K + j]);
    int clear = 1;
    for (int j = 0; j < K && clear; j++)
    {
        long double pivot = cross[(size_t)j * K + j];
        for (int m = 0; m < j; m++)
            pivot -= L[(size_t)j * K + m] * L[(size_t)j * K + m];
        if (!((double)pivot > fmax(DBL_MIN, largest * 1e-10) * PPML_SIMPLEX_SCREEN_MARGIN))
        {
            clear = 0;
            break;
        }
        const long double diagonal = sqrtl(pivot);
        for (int r = j + 1; r < K; r++)
        {
            long double entry = cross[(size_t)j * K + r];
            for (int m = 0; m < j; m++)
                entry -= L[(size_t)r * K + m] * L[(size_t)j * K + m];
            L[(size_t)r * K + j] = entry / diagonal;
        }
    }
    free(cross);
    return clear;
}

/* A pivot is the minimum weighted residual sum of squares over the
 * effects and earlier regressors. Dropping rows can only decrease that
 * minimum. For unit weights the full positive sample's largest demeaned
 * sum of squares is at most N times the largest squared entry of X.
 * Use the same safety margin against that upper bound. A short prefix
 * can thus clear a regressor, but can never declare one suspect.
 *
 * The solve borrows the first rows of the factors and the weights.
 * Never put the shorter design into the full fit's projection plan. */
static int ppml_simplex_prefix(const HDFE_State *S, const double *X, int N, int K, double *data)
{
    enum { rows = 16384 };
    if (S->G < 2 || N < 8 * rows || K > 8 || !S->has_weights)
        return 0;
    int levels = 0;
    for (int g = 0; g < S->G; g++)
    {
        if (S->factors[g].num_levels > rows / 2 - levels || S->factors[g].slope)
            return 0;
        levels += S->factors[g].num_levels;
    }
    int positive = 0;
    for (int i = 0; i < rows; i++)
        positive += S->weights[i] > 0;
    if (positive < levels + K)
        return 0;
    HDFE_State prefix = *S;
    prefix.N = rows;
    for (int k = 0; k < K; k++)
        memcpy(data + (size_t)k * rows, X + (size_t)k * N, rows * sizeof(double));
    const HDFE_SolveResult pr = hdfe_coef_partial_out(&prefix, data, rows, K, HDFE_COEF_AUTO);
    if (pr.status || !pr.converged)
        return 0;
    double peak = 0;
#pragma omp parallel for schedule(static) reduction(max : peak)
    for (size_t j = 0; j < (size_t)K * N; j++)
        if (fabs(X[j]) > peak)
            peak = fabs(X[j]);
    const double bound = N * (peak * peak);
    return isfinite(bound) && ppml_simplex_pivots(data, S->weights, rows, K, bound);
}

/* Whether ppml_simplex() would certainly find no suspect regressor, so that
 * it has nothing to do. A regressor is a suspect when, on the rows with a
 * positive outcome, it lies in the span of the fixed effects and of the
 * regressors before it. That is decided by residual norms on rows of
 * positive weight, where the projection is unique whichever method computes
 * it, so the solve for the coefficients (every thread on the rows) can
 * answer it, and with one effect its exact demeaning. The norms at each
 * regressor's turn in the orthogonalization of ppml_simplex() are the
 * pivots of the Cholesky factorization of the demeaned regressors' cross
 * products (one pass over the rows, compensated; the factorization in long
 * double), to far better than the margin below. Returns 1 only when every
 * pivot clears the suspect threshold by PPML_SIMPLEX_SCREEN_MARGIN.
 * Otherwise, and whenever the projection does not apply or fails, 0: the
 * caller then runs the row iteration, whose residuals on the zero rows (the
 * tableau) depend on the solution it picks.
 *
 * The full-sample projection of ppml_simplex() is not needed for this. It
 * only takes regressors the effects absorb out of the orthogonalization, so
 * the later ones are orthogonalized against fewer columns there than here:
 * their norms there are at least the norms found here, and a norm that is
 * clear here is clear there.
 *
 * data is the caller's N x K scratch; S->weights and S->tolerance are left
 * for the caller to set again. plan: the fit's, or NULL. */
int ppml_simplex_clear(const PPML_Options *options, HDFE_State *S, const double *y,
                              const double *X, const double *w_user, int weight_type,
                              const double *w_pos, int N, int K, double *data,
                              hdfe_coef_plan *plan)
{
    if (S->G < 1 || (S->G > 1 && S->maxiter < HDFE_COEF_MIN_MAXITER) || K < 1)
        return 0;

    int i, col;
#pragma omp parallel for schedule(static) if (N > 100000)
    for (i = 0; i < N; i++)
        S->weights[i] = y[i] > 0 ? (w_pos ? w_pos[i] : (weight_type == 2 && w_user ? w_user[i] : 1))
                                 : 0;
    S->tolerance = fmin(1e-12, options->simplex_tol * .1);
    hdfe_coef_plan_weights_id(plan, 0);
    if (!w_pos && weight_type != 2 && ppml_simplex_prefix(S, X, N, K, data))
        return 1;
#pragma omp parallel for schedule(static) if ((size_t)N * (size_t)K > 200000)
    for (col = 0; col < K; col++)
        memcpy(data + (size_t)col * N, X + (size_t)col * N, (size_t)N * sizeof(double));
    if (S->G == 1)
    {
        /* exact demeaning, which reads the level counts */
        ppml_update_fe_weights(S, S->weights, N);
        if (partial_out_columns(S, data, N, K, 1).status)
            return 0;
    }
    else
    {
        /* the solve for the coefficients reads no level counts */
        int declined = 0;
        if (hdfe_coef_partial_out_plan(S, plan, data, N, K, HDFE_COEF_AUTO, &declined).status ||
            declined)
            return 0;
    }
    return ppml_simplex_pivots(data, S->weights, N, K, 0);
}

int ppml_simplex(const PPML_Options *options, HDFE_State *S, const double *y, const double *X,
                 const double *w_user, int weight_type, const double *w_pos, int N, int K,
                 int *separated)
{
    return ppml_simplex_ex(options, S, y, X, w_user, weight_type, w_pos, N, K, separated, NULL,
                           NULL);
}

int ppml_simplex_ex(const PPML_Options *options, HDFE_State *S, const double *y, const double *X,
                    const double *w_user, int weight_type, const double *w_pos, int N, int K,
                    int *separated, hdfe_coef_plan *plan, double *scratch)
{
    return ppml_simplex_ex2(options, S, y, X, w_user, weight_type, w_pos, N, K, separated, plan,
                            scratch, NULL);
}

int ppml_simplex_ex2(const PPML_Options *options, HDFE_State *S, const double *y, const double *X,
                     const double *w_user, int weight_type, const double *w_pos, int N, int K,
                     int *separated, hdfe_coef_plan *plan, double *scratch, int *clear)
{
    if (clear)
        *clear = 0;
    double *data = scratch ? scratch : malloc((size_t)N * K * sizeof(double));
    double *full = NULL, *tableau = NULL;
    int *suspect = NULL, *rows = NULL, *mask = NULL;
    int rc = 0, ns = 0, nz = 0, i;
    double saved_tol = S->tolerance;
    memset(separated, 0, (size_t)N * sizeof(int));
    if (!data)
    {
        rc = -920;
        goto done;
    }
#pragma omp parallel for schedule(static) reduction(+ : nz) if (N > 100000)
    for (i = 0; i < N; i++)
        nz += y[i] == 0;
    if (!nz)
        goto done;
    /* Nothing to do when no regressor comes near being a suspect */
    if (ppml_simplex_clear(options, S, y, X, w_user, weight_type, w_pos, N, K, data, plan))
    {
        if (clear)
            *clear = 1;
        goto done;
    }
    if (ctools_cancel_requested())
    {
        rc = -1;
        goto done;
    }
    /* what only the row iteration and the tableau need */
    full = malloc((size_t)N * K * sizeof(double));
    suspect = malloc((size_t)K * sizeof(int));
    rows = malloc((size_t)nz * sizeof(int));
    mask = calloc((size_t)nz, sizeof(int));
    if (!full || !suspect || !rows || !mask)
    {
        rc = -920;
        goto done;
    }
    for (int i = 0, z = 0; i < N; i++)
        if (y[i] == 0)
            rows[z++] = i;
    for (int i = 0; i < N; i++)
        S->weights[i] = w_user ? w_user[i] : 1;
    S->tolerance = 1e-9;
    ppml_update_fe_weights(S, S->weights, N);
    memcpy(full, X, (size_t)N * K * sizeof(double));
    HDFE_SolveResult pr = ppml_reference_partial(S, full, N, K, 1);
    if (pr.status)
    {
        rc = -pr.status;
        goto done;
    }
    for (int i = 0; i < N; i++)
        S->weights[i] = y[i] > 0 ? (w_pos ? w_pos[i] : (weight_type == 2 && w_user ? w_user[i] : 1))
                                 : 0;
    ppml_update_fe_weights(S, S->weights, N);
    memcpy(data, X, (size_t)N * K * sizeof(double));
    /* The positive-sample null space must be resolved more accurately than
     * the sign threshold; otherwise projection noise can flag extra zeros. */
    S->tolerance = fmin(1e-12, options->simplex_tol * .1);
    /* On the rows: the tableau below reads the residuals of the zero rows,
     * which have no weight here, so they depend on the solution the
     * iteration picks (see ppml_simplex_clear) */
    pr = partial_out_columns_options(S, data, N, K, 0, 1);
    if (pr.status)
    {
        rc = -pr.status;
        goto done;
    }
    double largest = 0;
    int col;
#pragma omp parallel for schedule(static) reduction(max : largest) if (K > 1 && (size_t)N * K > 200000)
    for (col = 0; col < K; col++)
        largest = fmax(largest,
                       ppml_quad_dot(data + (size_t)col * N, data + (size_t)col * N, S->weights, N));
    for (int j = 0; j < K; j++)
    {
        if (ppml_quad_dot(full + (size_t)j * N, full + (size_t)j * N, NULL, N) == 0)
            continue;
        double norm = ppml_quad_dot(data + (size_t)j * N, data + (size_t)j * N, S->weights, N);
        if (norm <= fmax(DBL_MIN, largest * 1e-10))
        {
            suspect[ns++] = j;
            continue;
        }
        norm = sqrt(norm);
        for (int i = 0; i < N; i++)
            data[(size_t)j * N + i] /= norm;
        /* the later columns are orthogonalized against column j independently */
#pragma omp parallel for schedule(static) if (K - j > 2 && (size_t)N * (K - j) > 200000)
        for (col = j + 1; col < K; col++)
            for (int pass = 0; pass < 2; pass++)
            {
                double dot =
                    ppml_quad_dot(data + (size_t)j * N, data + (size_t)col * N, S->weights, N);
                for (int i = 0; i < N; i++)
                    data[(size_t)col * N + i] -= dot * data[(size_t)j * N + i];
            }
    }
    if (!ns)
        goto done;
    tableau = malloc((size_t)nz * ns * sizeof(double));
    if (!tableau)
    {
        rc = -920;
        goto done;
    }
    for (int i = 0; i < nz; i++)
        for (int j = 0; j < ns; j++)
        {
            double z = data[(size_t)suspect[j] * N + rows[i]];
            tableau[(size_t)i * ns + j] = fabs(z) <= options->simplex_tol ? 0 : z;
        }
    rc = ppml_simplex_tableau(tableau, nz, ns, options->simplex_maxiter, mask);
    if (rc >= 0)
        for (int i = 0; i < nz; i++)
            separated[rows[i]] = mask[i];
done:
    S->tolerance = saved_tol;
    if (data != scratch)
        free(data);
    free(full);
    free(suspect);
    free(rows);
    free(mask);
    free(tableau);
    return rc;
}
