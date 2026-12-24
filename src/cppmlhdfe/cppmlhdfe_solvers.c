#include "cppmlhdfe_internal.h"

/* One block: four double-double sums over the rows i % 4 interleave their
 * dependency chains, then are added in lane order. Compiled for the FMA
 * instruction as well (ctools_ols.h): the same sums, the product errors in
 * one instruction where the CPU has it. */
static CTOOLS_INLINE dd_real ppml_quad_dot_block_body(const int fused, const double *x,
                                                      const double *y, const double *w, int lo,
                                                      int hi)
{
    dd_real s[4] = {{0, 0}, {0, 0}, {0, 0}, {0, 0}};
    int i = lo;
    for (; i + 4 <= hi; i += 4)
    {
        for (int l = 0; l < 4; l++)
        {
            double xy = x[i + l] * y[i + l];
            dd_real prod = two_prod_as(fused, xy, w ? w[i + l] : 1.0);
            s[l] = dd_add_d(dd_add_d(s[l], prod.hi), prod.lo);
        }
    }
    for (; i < hi; i++)
    {
        double xy = x[i] * y[i];
        dd_real prod = two_prod_as(fused, xy, w ? w[i] : 1.0);
        s[0] = dd_add_d(dd_add_d(s[0], prod.hi), prod.lo);
    }
    dd_real sum = s[0];
    for (int l = 1; l < 4; l++)
        sum = dd_add_d(dd_add_d(sum, s[l].hi), s[l].lo);
    return sum;
}
CTOOLS_FMA_VARIANTS(static, dd_real, ppml_quad_dot_block,
                    (const double *x, const double *y, const double *w, int lo, int hi), x, y, w,
                    lo, hi)

/* A double-double inner product over fixed blocks of rows, each summed in
 * order and then combined in block order, so the result does not depend on
 * the thread count. The blocks run in parallel unless the caller is already
 * in a parallel region (the column-parallel solvers). */
#define PPML_DOT_BLOCK 32768
double ppml_quad_dot(const double *x, const double *y, const double *w, int n)
{
    int nblocks = (n + PPML_DOT_BLOCK - 1) / PPML_DOT_BLOCK;
    dd_real stack_part[64];
    dd_real *part = nblocks <= 64 ? stack_part : (dd_real *)malloc((size_t)nblocks * sizeof(dd_real));
    dd_real sum = {0, 0};
    if (!part)
    {
        for (int b = 0; b < nblocks; b++)
        {
            int lo = b * PPML_DOT_BLOCK, hi = n - lo > PPML_DOT_BLOCK ? lo + PPML_DOT_BLOCK : n;
            dd_real s = ppml_quad_dot_block(x, y, w, lo, hi);
            sum = dd_add_d(dd_add_d(sum, s.hi), s.lo);
        }
        return sum.hi + sum.lo;
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (nblocks > 8 && !omp_in_parallel())
#endif
    for (int b = 0; b < nblocks; b++)
    {
        int lo = b * PPML_DOT_BLOCK, hi = n - lo > PPML_DOT_BLOCK ? lo + PPML_DOT_BLOCK : n;
        part[b] = ppml_quad_dot_block(x, y, w, lo, hi);
    }
    for (int b = 0; b < nblocks; b++)
        sum = dd_add_d(dd_add_d(sum, part[b].hi), part[b].lo);
    if (part != stack_part)
        free(part);
    return sum.hi + sum.lo;
}

int ppml_qrsolve(const double *X, const double *y, const double *w, int N, int K, double *b,
                 double *resid)
{
    double *q = malloc((size_t)N * (K ? K : 1) * sizeof(double));
    double *R = calloc((size_t)(K ? K * K : 1), sizeof(double));
    double *qy = calloc(K ? K : 1, sizeof(double));
    int *order = malloc((K ? K : 1) * sizeof(int));
    if (!q || !R || !qy || !order)
    {
        free(q);
        free(R);
        free(qy);
        free(order);
        return 920;
    }
    double maximum = 0;
    int rank = 0;
    for (int k = 0; k < K; k++)
    {
        order[k] = k;
        if (b)
            b[k] = 0;
        for (int i = 0; i < N; i++)
            q[(size_t)k * N + i] = X[(size_t)k * N + i] * sqrt(w ? w[i] : 1);
        maximum = fmax(maximum, ppml_quad_dot(q + (size_t)k * N, q + (size_t)k * N, NULL, N));
    }
    for (int k = 0; k < K; k++)
    {
        int pivot = k;
        double norm = 0;
        for (int j = k; j < K; j++)
        {
            double z = ppml_quad_dot(q + (size_t)j * N, q + (size_t)j * N, NULL, N);
            if (z > norm)
            {
                norm = z;
                pivot = j;
            }
        }
        if (norm <= fmax(DBL_MIN, maximum * 1e-24))
            break;
        int index = order[k];
        order[k] = order[pivot];
        order[pivot] = index;
        for (int i = 0; i < N; i++)
        {
            double z = q[(size_t)k * N + i];
            q[(size_t)k * N + i] = q[(size_t)pivot * N + i];
            q[(size_t)pivot * N + i] = z;
        }
        for (int i = 0; i < k; i++)
        {
            double z = R[i * K + k];
            R[i * K + k] = R[i * K + pivot];
            R[i * K + pivot] = z;
        }
        R[k * K + k] = sqrt(norm);
        for (int i = 0; i < N; i++)
            q[(size_t)k * N + i] /= R[k * K + k];
        dd_real sum = {0, 0};
        for (int i = 0; i < N; i++)
            sum = dd_add_d(sum, q[(size_t)k * N + i] * sqrt(w ? w[i] : 1) * y[i]);
        qy[k] = sum.hi + sum.lo;
        for (int j = k + 1; j < K; j++)
            for (int pass = 0; pass < 2; pass++)
            {
                double dot = ppml_quad_dot(q + (size_t)k * N, q + (size_t)j * N, NULL, N);
                R[k * K + j] += dot;
                for (int i = 0; i < N; i++)
                    q[(size_t)j * N + i] -= dot * q[(size_t)k * N + i];
            }
        rank++;
    }
    if (resid)
        for (int i = 0; i < N; i++)
        {
            double z = 0;
            for (int k = 0; k < rank; k++)
                z += q[(size_t)k * N + i] * qy[k];
            resid[i] = y[i] - z / sqrt(w ? w[i] : 1);
        }
    if (b)
        for (int k = rank - 1; k >= 0; k--)
        {
            double z = qy[k];
            for (int j = k + 1; j < rank; j++)
                z -= R[k * K + j] * b[order[j]];
            b[order[k]] = z / R[k * K + k];
        }
    free(q);
    free(R);
    free(qy);
    free(order);
    return 0;
}

/* A loop over the rows whose iterations are independent: in parallel, unless
 * the caller already runs one column per thread. Such a loop computes each
 * row from that row alone, so the threads change no result. */
#ifdef _OPENMP
#define PPML_PRAGMA(text) _Pragma(#text)
#define PPML_ROWS_PARALLEL(n)                                                                      \
    PPML_PRAGMA(omp parallel for schedule(static) if ((n) > 100000 && !omp_in_parallel()))
#else
#define PPML_ROWS_PARALLEL(n)
#endif

int ppml_joint_slope(const HDFE_State *S, int g)
{
    if (S->factors[g].slope || g + 1 >= S->G)
        return 0;
    const FE_Factor *f = &S->factors[g], *h = &S->factors[g + 1];
    return h->slope && h->slope_center && f->num_levels == h->num_levels &&
           !memcmp(f->levels, h->levels, (size_t)S->N * sizeof(int)) &&
           !(g + 2 < S->G && S->factors[g + 2].slope &&
             S->factors[g + 2].num_levels == f->num_levels &&
             !memcmp(f->levels, S->factors[g + 2].levels, (size_t)S->N * sizeof(int)));
}

/* Projection on factor g using the level buffers of thread slot tid; the
 * coefficients are left in S->thread_fe_means[tid * G + g] (and g + 1 for a
 * joint slope). */
static void ppml_project_slot(HDFE_State *S, double *y, int g, int tid)
{
    FE_Factor *f = &S->factors[g];
    double *a = S->thread_fe_means[tid * S->G + g];
    int joint = ppml_joint_slope(S, g);
    FE_Factor *h = joint ? &S->factors[g + 1] : NULL;
    double *b = joint ? S->thread_fe_means[tid * S->G + g + 1] : NULL;
    memset(a, 0, f->num_levels * sizeof(double));
    for (int i = 0; i < S->N; i++)
    {
        int l = f->levels[i] - 1;
        double x = f->slope ? f->slope[i] - (f->slope_center ? f->slope_center[l] : 0) : 1;
        a[l] += y[i] * x * S->weights[i];
    }
    for (int l = 0; l < f->num_levels; l++)
        a[l] *= f->inv_weighted_counts[l];
    if (joint)
    {
        memset(b, 0, f->num_levels * sizeof(double));
        for (int i = 0; i < S->N; i++)
        {
            int l = f->levels[i] - 1;
            b[l] += (h->slope[i] - h->slope_center[l]) * S->weights[i] * (y[i] - a[l]);
        }
        for (int l = 0; l < f->num_levels; l++)
            b[l] *= h->inv_weighted_counts[l];
    }
    /* (the sums above run over the rows in order; each row's own update
     * below is independent of the others) */
    int i;
    PPML_ROWS_PARALLEL(S->N)
    for (i = 0; i < S->N; i++)
    {
        int l = f->levels[i] - 1;
        double x = f->slope ? f->slope[i] - (f->slope_center ? f->slope_center[l] : 0) : 1;
        double fitted = x * a[l];
        if (joint)
            fitted += (h->slope[i] - h->slope_center[l]) * b[l];
        y[i] -= fitted;
    }
}

void ppml_project(HDFE_State *S, double *y, int g)
{
    ppml_project_slot(S, y, g, 0);
}

static void ppml_transform_slot(HDFE_State *S, const double *y, double *ans, int tid)
{
    int i;
    PPML_ROWS_PARALLEL(S->N)
    for (i = 0; i < S->N; i++)
        ans[i] = y[i];
    int groups[10], n = 0;
    for (int g = 0; g < S->G; g++)
    {
        groups[n++] = g;
        if (ppml_joint_slope(S, g))
            g++;
    }
    for (int g = 0; g < n; g++)
        ppml_project_slot(S, ans, groups[g], tid);
    for (int g = n - 2; g >= 0; g--)
        ppml_project_slot(S, ans, groups[g], tid);
    PPML_ROWS_PARALLEL(S->N)
    for (i = 0; i < S->N; i++)
        ans[i] = y[i] - ans[i];
}

/* Rounding floor of the conjugate-gradient loops below, as in
 * cg_solve_column_threaded() (hdfe_solver.c, where the margin is derived):
 * no step is taken from a residual within PPML_CG_ROUNDING^2 of the sum of
 * squares its round started from. reghdfe's absolute thresholds, which these
 * loops keep, end a solve before that for ordinary columns; a column whose
 * mean is around 1e6 standard deviations got past them and diverged until
 * the iteration limit. Returns 1 when the column is finished, else starts
 * the next round from the column as it is (the caller recomputes residual
 * and direction). */
#define PPML_CG_ROUNDING (32.0 * 2.220446049250313e-16)
#define PPML_CG_ROUNDS 3
static int ppml_round_end(const HDFE_State *S, const double *y, int N, int *round,
                          double *potential, double *scale, double *rounding)
{
    double left = ppml_quad_dot(y, y, S->weights, N);
    if (*round >= PPML_CG_ROUNDS || 4.0 * left >= *scale)
        return 1;
    (*round)++;
    *potential = *scale = left;
    *rounding = PPML_CG_ROUNDING * PPML_CG_ROUNDING * left;
    return 0;
}

/* Reference projection: CG on the symmetric Kaczmarz operator with
 * double-double inner products, one column at a time. Columns are independent
 * and each uses the scratch buffers of its own thread slot, so they are solved
 * in parallel with results that do not depend on the thread count. */
HDFE_SolveResult ppml_reference_partial(HDFE_State *S, double *data, int N, int K, int threads)
{
    (void)threads;
    if (ctools_cancel_requested()) return (HDFE_SolveResult){1, 0, 0};
    if (S->G == 1)
        return partial_out_columns(S, data, N, K, 1);
    if (hdfe_ensure_cg_buffers(S))
        return (HDFE_SolveResult){920, 0, 0};
    /* This stays the iteration on the rows, stopped at its tolerance: the
     * ReLU separation check reads the residuals of rows a million times
     * lighter than the others, and what it concludes on quasi-separated
     * panels follows that iteration's (and ppmlhdfe's) inexactness there. An
     * exact solve for the coefficients flagged one more observation on the
     * low-mobility panels of tests/stata/commands/cppmlhdfe/.
     *
     * With columns to spare the columns run in parallel, each on its own
     * thread. With few columns (the single column of each ReLU step, the two
     * or three of its basis) most threads would idle: the columns then run
     * one after the other and the loops over the rows inside them run in
     * parallel. Every sum is taken in the same order either way, so the
     * result is the same bit for bit. */
    int slots = S->num_threads < K ? S->num_threads : K;
    if (slots < 1)
        slots = 1;
    if (2 * K <= S->num_threads)
        slots = 1;
    int maxiter = 0, failed = 0;
    int k;
    ctools_cancel_team team = {0};
#pragma omp parallel num_threads(slots) reduction(max : maxiter) reduction(| : failed) if (slots > 1)
    {
#pragma omp for schedule(dynamic) nowait
        for (k = 0; k < K; k++)
        {
            if (ctools_cancel_requested()) continue;
            int tid = 0;
#ifdef _OPENMP
            tid = omp_get_thread_num();
#endif
            double *r = S->thread_cg_r[tid], *u = S->thread_cg_u[tid], *v = S->thread_cg_v[tid];
            double *y = data + (size_t)k * N;
            double initial = ppml_quad_dot(y, y, NULL, N);
            double potential = ppml_quad_dot(y, y, S->weights, N);
            ppml_transform_slot(S, y, r, tid);
            double ssr = ppml_quad_dot(r, r, S->weights, N);
            memcpy(u, r, N * sizeof(double));
            double scale = potential, rounding = isfinite(scale) ? PPML_CG_ROUNDING * PPML_CG_ROUNDING * scale : -1;
            int round = 1;
            int iter;
            for (iter = 1; iter <= S->maxiter; iter++)
            {
                if (ctools_cancel_requested()) break;
                if (ssr <= rounding)
                {
                    if (ppml_round_end(S, y, N, &round, &potential, &scale, &rounding))
                        break;
                    ppml_transform_slot(S, y, r, tid);
                    ssr = ppml_quad_dot(r, r, S->weights, N);
                    memcpy(u, r, N * sizeof(double));
                    if (ssr <= rounding)
                        break;
                }
                ppml_transform_slot(S, u, v, tid);
                double alpha = ssr / fmax(ppml_quad_dot(u, v, S->weights, N), DBL_EPSILON);
                double recent = alpha * ssr;
                potential -= recent;
                int i;
                PPML_ROWS_PARALLEL(N)
                for (i = 0; i < N; i++)
                {
                    y[i] -= alpha * u[i];
                    r[i] -= alpha * v[i];
                }
                double old = ssr;
                ssr = ppml_quad_dot(r, r, S->weights, N);
                double beta = ssr / fmax(old, DBL_EPSILON);
                PPML_ROWS_PARALLEL(N)
                for (i = 0; i < N; i++)
                    u[i] = r[i] + beta * u[i];
                double error = fabs(recent) < 1e-15 ? 0 : recent / fmax(potential, DBL_EPSILON);
                if (error <= S->tolerance * S->tolerance)
                    break;
            }
            if (iter > S->maxiter)
            {
                failed |= 1;
                continue;
            }
            if (iter > maxiter)
                maxiter = iter;
            if (ppml_quad_dot(y, y, NULL, N) <= initial * fmin(1e-6, S->tolerance / 10))
                memset(y, 0, N * sizeof(double));
        }
        ctools_cancel_wait(&team);
    }
    if (ctools_cancel_requested()) return (HDFE_SolveResult){1, 0, maxiter};
    if (failed)
        return (HDFE_SolveResult){430, 0, S->maxiter + 1};
    return (HDFE_SolveResult){0, 1, maxiter};
}

double ppml_norm(const double *x, int n)
{
    return sqrt(fmax(0, ppml_quad_dot(x, x, NULL, n)));
}

void ppml_fe_multiply(HDFE_State *S, const int *offset, const double *x, double *out, int transpose)
{
    int M = offset[S->G];
    memset(out, 0, (size_t)(transpose ? M : S->N) * sizeof(double));
    for (int g = 0; g < S->G; g++)
    {
        FE_Factor *f = &S->factors[g];
        for (int i = 0; i < S->N; i++)
        {
            int l = f->levels[i] - 1;
            double loading =
                f->slope ? f->slope[i] - (f->slope_center ? f->slope_center[l] : 0) : 1;
            double a = sqrt(S->weights[i]) * loading * sqrt(f->inv_weighted_counts[l]);
            if (transpose)
                out[offset[g] + l] += a * x[i];
            else
                out[i] += a * x[offset[g] + l];
        }
    }
}

HDFE_SolveResult ppml_lsmr(const PPML_Options *options, HDFE_State *S, double *data, int N, int K)
{
    int offset[11] = {0}, M = 0, max_iterations = 0, rc = 0;
    for (int g = 0; g < S->G; g++)
    {
        if (S->factors[g].num_levels > INT_MAX - M)
            return (HDFE_SolveResult){920, 0, 0};
        M += S->factors[g].num_levels;
        offset[g + 1] = M;
    }
    double *obs = calloc((size_t)N * 3, sizeof(double));
    double *coef = calloc((size_t)M * 6, sizeof(double));
    if (!obs || !coef)
    {
        free(obs);
        free(coef);
        return (HDFE_SolveResult){920, 0, 0};
    }
    double *u = obs, *av = obs + N, *b = obs + (size_t)2 * N;
    double *v = coef, *atu = coef + M, *h = coef + (size_t)2 * M, *hbar = coef + (size_t)3 * M,
           *x = coef + (size_t)4 * M;
    for (int col = 0; col < K; col++)
    {
        if (ctools_cancel_requested()) { rc = 1; break; }
        double *y = data + (size_t)col * N;
        for (int i = 0; i < N; i++)
            u[i] = b[i] = y[i] * sqrt(S->weights[i]);
        double beta = ppml_norm(u, N), normb = beta;
        if (beta == 0)
            continue;
        for (int i = 0; i < N; i++)
            u[i] /= beta;
        ppml_fe_multiply(S, offset, u, v, 1);
        double alpha = ppml_norm(v, M);
        if (alpha == 0)
            continue;
        for (int j = 0; j < M; j++)
        {
            v[j] /= alpha;
            h[j] = v[j];
            hbar[j] = x[j] = 0;
        }
        double zetabar = alpha * beta, alphabar = alpha, rho = 1, rhobar = 1, cbar = 1, sbar = 0;
        double betadd = beta, betad = 0, rhodold = 1, tautildeold = 0, thetatilde = 0, zeta = 0;
        double normA2 = alpha * alpha, maxrbar = 0, minrbar = DBL_MAX;
        int iter, converged = 0;
        for (iter = 1; iter <= S->maxiter; iter++)
        {
            if (ctools_cancel_requested()) { rc = 1; break; }
            ppml_fe_multiply(S, offset, v, av, 0);
            for (int i = 0; i < N; i++)
                u[i] = av[i] - alpha * u[i];
            beta = ppml_norm(u, N);
            if (beta > DBL_EPSILON)
                for (int i = 0; i < N; i++)
                    u[i] /= beta;
            ppml_fe_multiply(S, offset, u, atu, 1);
            for (int j = 0; j < M; j++)
                v[j] = atu[j] - beta * v[j];
            alpha = ppml_norm(v, M);
            if (alpha > DBL_EPSILON)
                for (int j = 0; j < M; j++)
                    v[j] /= alpha;
            double rhoold = rho;
            rho = hypot(alphabar, beta);
            if (rho == 0)
            {
                converged = 1;
                break;
            }
            double c = alphabar / rho, s = beta / rho, thetanew = s * alpha;
            alphabar = c * alpha;
            double rhobarold = rhobar, zetaold = zeta, thetabar = sbar * rho, rhotemp = cbar * rho;
            rhobar = hypot(rhotemp, thetanew);
            if (rhobar == 0)
            {
                converged = 1;
                break;
            }
            cbar = rhotemp / rhobar;
            sbar = thetanew / rhobar;
            zeta = cbar * zetabar;
            zetabar = -sbar * zetabar;
            for (int j = 0; j < M; j++)
            {
                hbar[j] = h[j] - (thetabar * rho / (rhoold * rhobarold)) * hbar[j];
                x[j] += zeta / (rho * rhobar) * hbar[j];
                h[j] = v[j] - (thetanew / rho) * h[j];
            }
            double betahat = c * betadd;
            betadd = -s * betadd;
            double oldtheta = thetatilde, rhotildeold = hypot(rhodold, thetabar);
            double ct = rhodold / rhotildeold, st = thetabar / rhotildeold;
            thetatilde = st * rhobar;
            rhodold = ct * rhobar;
            betad = -st * betad + ct * betahat;
            tautildeold = (zetaold - oldtheta * tautildeold) / rhotildeold;
            double taud = (zeta - thetatilde * tautildeold) / rhodold;
            double normr = hypot(betad - taud, betadd);
            normA2 += beta * beta;
            double normA = sqrt(normA2);
            normA2 += alpha * alpha;
            maxrbar = fmax(maxrbar, rhobarold);
            if (iter > 1)
                minrbar = fmin(minrbar, rhobarold);
            double condA =
                fmax(maxrbar, fabs(rhotemp)) / fmax(DBL_MIN, fmin(minrbar, fabs(rhotemp)));
            double rtol = options->btol + S->tolerance * normA * ppml_norm(x, M) / normb;
            if (normr <= rtol * normb || fabs(zetabar) <= S->tolerance * normA * normr ||
                condA >= options->conlim)
            {
                converged = 1;
                break;
            }
        }
        if (rc) break;
        if (!converged)
        {
            rc = 430;
            break;
        }
        if (iter > max_iterations)
            max_iterations = iter;
        ppml_fe_multiply(S, offset, x, av, 0);
        for (int i = 0; i < N; i++)
        {
            if (S->weights[i] > 0)
                y[i] = (b[i] - av[i]) / sqrt(S->weights[i]);
            if (!isfinite(y[i]))
            {
                rc = 430;
                break;
            }
        }
        if (rc)
            break;
    }
    free(obs);
    free(coef);
    return (HDFE_SolveResult){rc, !rc, max_iterations};
}

void ppml_transform_option(const PPML_Options *options, HDFE_State *S, const double *y, double *out,
                           double *work)
{
    int groups[10], n = 0;
    for (int g = 0; g < S->G; g++)
    {
        groups[n++] = g;
        if (ppml_joint_slope(S, g))
            g++;
    }
    if (options->transform == 2)
    {
        memset(out, 0, (size_t)S->N * sizeof(double));
        for (int g = 0; g < n; g++)
        {
            memcpy(work, y, (size_t)S->N * sizeof(double));
            ppml_project(S, work, groups[g]);
            for (int i = 0; i < S->N; i++)
                out[i] += (y[i] - work[i]) / n;
        }
    }
    else
    {
        memcpy(out, y, (size_t)S->N * sizeof(double));
        for (int g = 0; g < n; g++)
            ppml_project(S, out, groups[g]);
        if (!options->transform)
            for (int g = n - 2; g >= 0; g--)
                ppml_project(S, out, groups[g]);
        for (int i = 0; i < S->N; i++)
            out[i] = y[i] - out[i];
    }
}

HDFE_SolveResult ppml_map_options(const PPML_Options *options, HDFE_State *S, double *data, int N,
                                  int K)
{
    double *buffer = calloc((size_t)N * 5, sizeof(double));
    if (!buffer)
        return (HDFE_SolveResult){920, 0, 0};
    double *r = buffer, *u = buffer + N, *v = buffer + (size_t)2 * N,
           *work = buffer + (size_t)3 * N, *last = buffer + (size_t)4 * N;
    int max_iterations = 0, rc = 0;
    for (int k = 0; k < K; k++)
    {
        if (ctools_cancel_requested()) { rc = 1; break; }
        double *y = data + (size_t)k * N;
        double initial = ppml_quad_dot(y, y, NULL, N),
               potential = ppml_quad_dot(y, y, S->weights, N), ssr = 0;
        int method = options->acceleration, iter, round = 1;
        double scale = potential, rounding = isfinite(scale) ? PPML_CG_ROUNDING * PPML_CG_ROUNDING * scale : -1;
        if (method == 0 || method == 4)
        {
            ppml_transform_option(options, S, y, r, work);
            ssr = ppml_quad_dot(r, r, S->weights, N);
            memcpy(u, r, (size_t)N * sizeof(double));
        }
        for (iter = 1; iter <= S->maxiter; iter++)
        {
            if (ctools_cancel_requested()) { rc = 1; break; }
            double error = 0;
            if (method == 0 || (method == 4 && iter > 6))
            {
                if (method == 4 && iter == 7)
                {
                    ppml_transform_option(options, S, y, r, work);
                    ssr = ppml_quad_dot(r, r, S->weights, N);
                    potential = ppml_quad_dot(y, y, S->weights, N);
                    memcpy(u, r, (size_t)N * sizeof(double));
                    scale = potential;
                    rounding = isfinite(scale) ? PPML_CG_ROUNDING * PPML_CG_ROUNDING * scale : -1;
                    round = 1;
                }
                if (ssr <= rounding)
                {
                    if (ppml_round_end(S, y, N, &round, &potential, &scale, &rounding))
                        break;
                    ppml_transform_option(options, S, y, r, work);
                    ssr = ppml_quad_dot(r, r, S->weights, N);
                    memcpy(u, r, (size_t)N * sizeof(double));
                    if (ssr <= rounding)
                        break;
                }
                ppml_transform_option(options, S, u, v, work);
                double alpha = ssr / fmax(ppml_quad_dot(u, v, S->weights, N), DBL_EPSILON);
                double recent = alpha * ssr;
                potential -= recent;
                for (int i = 0; i < N; i++)
                {
                    y[i] -= alpha * u[i];
                    r[i] -= alpha * v[i];
                }
                double old = ssr;
                ssr = ppml_quad_dot(r, r, S->weights, N);
                double beta = ssr / fmax(old, DBL_EPSILON);
                for (int i = 0; i < N; i++)
                    u[i] = r[i] + beta * u[i];
                error = sqrt(fabs(recent) < 1e-15 ? 0 : recent / fmax(potential, DBL_EPSILON));
            }
            else
            {
                ppml_transform_option(options, S, y, r, work);
                double step = 1;
                if (method == 2 || method == 4)
                {
                    double rr = ppml_quad_dot(r, r, S->weights, N);
                    /* Near the solution y'Wr is cancellation dominated. A
                     * unit projection remains stable; a tiny accelerated
                     * step can falsely report convergence before demeaning. */
                    if (rr > DBL_EPSILON * fmax(1, ppml_quad_dot(y, y, S->weights, N)) && iter % 10)
                        step = ppml_quad_dot(y, r, S->weights, N) / rr;
                    if (!isfinite(step) || step <= 0)
                        step = 1;
                }
                for (int i = 0; i < N; i++)
                    v[i] = y[i] - step * r[i];
                if (method == 3 && iter >= 6 && iter % 3 == 0)
                {
                    for (int i = 0; i < N; i++)
                        u[i] = v[i] - 2 * y[i] + last[i];
                    double factor = -ppml_quad_dot(r, u, S->weights, N) /
                                    fmax(ppml_quad_dot(u, u, S->weights, N), DBL_EPSILON);
                    for (int i = 0; i < N; i++)
                        v[i] += factor * r[i];
                }
                double ws = 0;
                for (int i = 0; i < N; i++)
                {
                    error += S->weights[i] * fabs(v[i] - y[i]) / (1 + fabs(y[i]));
                    ws += S->weights[i];
                    last[i] = y[i];
                    y[i] = v[i];
                }
                error /= ws;
            }
            if (error <= S->tolerance)
                break;
        }
        if (rc) break;
        if (iter > S->maxiter)
        {
            rc = 430;
            break;
        }
        if (iter > max_iterations)
            max_iterations = iter;
        if (ppml_quad_dot(y, y, NULL, N) <= initial * fmin(1e-6, S->tolerance / 10))
            memset(y, 0, N * sizeof(double));
    }
    free(buffer);
    return (HDFE_SolveResult){rc, !rc, max_iterations};
}

void ppml_fe_counts_sync(HDFE_State *S, ppml_projection *kept)
{
    if (!kept || !kept->counts_stale)
        return;
    ppml_update_fe_counts(S, S->weights, S->N);
    kept->counts_stale = 0;
}

typedef struct
{
    HDFE_State *S;
    ppml_projection *kept;
} ppml_rows_sync;

/* partial_out_columns_plan() is about to work on the rows */
static void ppml_before_rows(void *ctx)
{
    const ppml_rows_sync *sync = (const ppml_rows_sync *)ctx;
    ppml_fe_counts_sync(sync->S, sync->kept);
}

HDFE_SolveResult ppml_partial(const PPML_Options *options, HDFE_State *S, double *data, int N,
                              int K, int threads)
{
    return ppml_partial_kept(options, S, NULL, data, N, K, threads);
}

/* Three or more effects under weights of wide range are composed from the
 * solve of the two largest (hdfe_coef.h) or iterate on the rows, whichever
 * is the faster. The solve can only tell by projecting four indicators
 * first, and where the rows then do the work that is paid for nothing (2 to
 * 8 ms more on a projection of 6 to 22 ms, 200,000 rows). A fit projects
 * on the same effects again and again under weights that move little from
 * one iteration to the next, so how its last projection under such weights
 * went tells more:
 *
 *   - there was none, or it was composed: the composition is asked for;
 *   - it ran on the rows and took more than PPML_ROWS_FAST iterations: the
 *     composition is asked for;
 *   - it ran on the rows and took no more: the rows, at once.
 *
 * PPML_ROWS_FAST. Under weights 5 and 6 of benchmarks/benchmark_hdfe_coef.c
 * (200,000 rows, three columns, tolerances 1e-4 and 1e-8) the rows are the
 * faster on the designs rry, fgy, pyg, readme3 to readme5 and binrows,
 * where they take 3 to 15 iterations, and the composition is from 10
 * iterations (u3, by a seventh) and 11 (wsy, four times) to 975 (wfyh, 240
 * times). No count parts the two between 10 and 15. At 16 every design of
 * the first group goes to the rows unasked, and what the rows do meanwhile
 * of the second costs at most 16 of their iterations.
 *
 * A projection under weights within the span says nothing here: the solve
 * for the coefficients takes one iteration where it factors a small system
 * whole, however the effects are connected, and 15 on design occ, where the
 * rows take 314.
 *
 * Where a projection on the rows under such weights has taken many
 * iterations, the composition also pays with more levels beside the two
 * largest effects than the 256 the solve takes unasked: a level costs a
 * solve of the two largest effects, about what a ninth of an iteration on
 * the rows does (the two meet at 470 levels where the rows take 52
 * iterations, at 1,400 for 178, 1,700 for 173 and 12,000 for 1,250; the
 * same script, designs wfyl and wfyhl with BENCH_LEVELS). The fit asks for
 * PPML_LEVELS_PER_ITERATION levels for each of the most iterations the rows
 * have taken, half of that, up to the most the solve accepts.
 */
#define PPML_ROWS_FAST 16
#define PPML_LEVELS_PER_ITERATION 4

ST_int ppml_compose_levels(const HDFE_State *S, const ppml_projection *kept)
{
    if (!kept || S->G < 3)
        return HDFE_COEF_COMPOSE_LEVELS;
    if (kept->went == PPML_WENT_ROWS && kept->went_iterations <= PPML_ROWS_FAST)
        return 0;
    ST_int levels = HDFE_COEF_COMPOSE_LEVELS;
    if (kept->rows_iterations >= HDFE_COEF_COMPOSE_LEVELS_MOST / PPML_LEVELS_PER_ITERATION)
        levels = HDFE_COEF_COMPOSE_LEVELS_MOST;
    else if (PPML_LEVELS_PER_ITERATION * kept->rows_iterations > levels)
        levels = PPML_LEVELS_PER_ITERATION * kept->rows_iterations;
    return levels;
}

HDFE_SolveResult ppml_partial_kept(const PPML_Options *options, HDFE_State *S,
                                   ppml_projection *kept, double *data, int N, int K,
                                   int threads)
{
    if (options->acceleration || options->transform)
        ppml_fe_counts_sync(S, kept);
    if (options->acceleration == 5)
        return ppml_lsmr(options, S, data, N, K);
    if (options->acceleration || options->transform)
        return ppml_map_options(options, S, data, N, K);
    ppml_rows_sync sync = {S, kept};
    if (kept)
        hdfe_coef_plan_weights_id(kept->plan, kept->weights_id);
    /* what the fit's last projection says of this one (ppml_compose_levels),
     * and what the solve makes of it */
    const int hinted = kept && S->G >= 3 && S->maxiter >= HDFE_COEF_MIN_MAXITER;
    const ST_int levels = ppml_compose_levels(S, kept);
    const hdfe_coef_wide_route route =
        hinted ? hdfe_coef_wide_route_levels(S, kept->plan, levels) : HDFE_COEF_WIDE_ROWS;
    int rows = 0;
#ifdef HDFE_COEF_TRACE
    if (hinted)
        fprintf(stderr, "  trace            ppml hint: went=%d in %d, rows %d: levels=%d route=%d\n",
                kept->went, (int)kept->went_iterations, (int)kept->rows_iterations, (int)levels,
                (int)route);
#endif
    int pool = options->pool > 0 ? options->pool : K;
    HDFE_SolveResult out = {0, 1, 0};
    for (int k = 0; k < K; k += pool)
    {
        /* partial_out_columns() solves categorical effects for their
         * coefficients (hdfe_coef.h), with every thread on the rows whatever
         * K is; the iteration on the rows runs one column per thread. The
         * IRLS weights of zero outcomes whose mean heads to zero fall
         * without bound, and an effect tied to the others only through such
         * rows then has a pivot below rounding in the sums that solve takes
         * for weights of narrow range (the refit of eta after the last
         * iteration threw those rows back by several units on low-mobility
         * two-way panels at tolerance(1e-12), tests/stata/commands/cppmlhdfe/).
         * partial_out_columns_wide() therefore: weights that span more than
         * HDFE_COEF_WEIGHT_SPAN are solved for two effects from sums that
         * keep that pivot's digits, and for three or more by that solve and
         * the indicators of the smaller effects' levels (hdfe_coef.h) or,
         * where that does not pay, by the iteration on the rows, which
         * never divides by it. */
        /* With kept, the solve's structure stays in its plan between calls,
         * and the level counts, which only the iteration on the rows reads,
         * are brought up to date when that iteration is about to run. */
        int on_rows = 0;
        HDFE_SolveResult part = partial_out_columns_wide_levels(
            S, data + (size_t)k * N, N, K - k < pool ? K - k : pool, threads,
            kept ? kept->plan : NULL, kept ? ppml_before_rows : NULL, kept ? &sync : NULL, levels,
            &on_rows);
        if (part.status)
            return part;
        if (part.iterations > out.iterations)
            out.iterations = part.iterations;
        rows |= on_rows;
    }
    /* weights within the span: nothing to go by (ppml_compose_levels) */
    if (hinted && route != HDFE_COEF_WIDE_SOLVED)
    {
        kept->went = rows ? PPML_WENT_ROWS : PPML_WENT_COMPOSED;
        kept->went_iterations = out.iterations;
        if (rows && out.iterations > kept->rows_iterations)
            kept->rows_iterations = out.iterations;
    }
    return out;
}
