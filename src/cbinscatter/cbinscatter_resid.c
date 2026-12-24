/*
 * cbinscatter_resid.c
 *
 * Residualization implementation for cbinscatter
 * Part of the ctools Stata plugin suite
 */

#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <stdio.h>
#include "stplugin.h"
#include "cbinscatter_resid.h"
#include "../ctools_config.h"
#include "../ctools_ols.h"
#include "../hdfe/hdfe_sample.h"
#include "../hdfe/hdfe_solver.h"
#ifdef _OPENMP
#include <omp.h>
#endif

/* Threads for the loops over independent columns (1 without OpenMP) */
static int resid_threads(void)
{
#ifdef _OPENMP
    int nt = ctools_get_openmp_threads();
    return nt > 1 ? nt : 1;
#else
    return 1;
#endif
}

/* Use SF_is_missing() from stplugin.h for missing value checks */

/* ========================================================================
 * Helper: Solve linear system with collinearity handling
 * Uses modified Cholesky to detect collinear columns, drops them,
 * solves reduced system. beta entries for collinear columns are set to 0.
 * Returns 0 on success, non-zero on failure.
 * ======================================================================== */

ST_int cbinscatter_solve_with_collinearity(
    const ST_double *XtX,
    const ST_double *rhs,
    ST_int K,
    ST_double *beta
) {
    /* Normalize the Gram matrix so rank decisions do not depend on units.
     * Modified Cholesky omits dependent columns and solves the retained span. */
    if (K < 1) return CBINSCATTER_ERR_SINGULAR;
    ST_double *L = ctools_safe_malloc3((size_t)K, (size_t)K, sizeof(*L));
    ST_double *scale = ctools_safe_malloc2((size_t)K, sizeof(*scale));
    ST_double *solution = ctools_safe_calloc2((size_t)K, sizeof(*solution));
    ST_int rc = CBINSCATTER_OK;
    if (!L || !scale || !solution) { rc = CBINSCATTER_ERR_MEMORY; goto done; }
    for (ST_int i = 0; i < K; i++) {
        ST_double diagonal = XtX[(size_t)i * K + i];
        if (!isfinite(diagonal) || diagonal < 0 || !isfinite(rhs[i])) {
            rc = CBINSCATTER_ERR_SINGULAR; goto done;
        }
        scale[i] = sqrt(diagonal);
    }
    for (ST_int i = 0; i < K; i++) {
        for (ST_int j = 0; j < K; j++) {
            L[(size_t)i * K + j] = scale[i] && scale[j] ?
                XtX[(size_t)i * K + j] / scale[i] / scale[j] : 0;
            if (!isfinite(L[(size_t)i * K + j])) { rc = CBINSCATTER_ERR_SINGULAR; goto done; }
        }
    }
    const ST_double tolerance = 1e-10;
    for (ST_int k = 0; k < K; k++) {
        ST_double sum = L[(size_t)k * K + k];
        for (ST_int j = 0; j < k; j++) sum -= L[(size_t)k * K + j] * L[(size_t)k * K + j];
        if (sum <= tolerance) {
            if (sum < -tolerance) { rc = CBINSCATTER_ERR_SINGULAR; goto done; }
            L[(size_t)k * K + k] = 0;
            for (ST_int i = k + 1; i < K; i++) L[(size_t)i * K + k] = 0;
            continue;
        }
        L[(size_t)k * K + k] = sqrt(sum);
        for (ST_int i = k + 1; i < K; i++) {
            sum = L[(size_t)i * K + k];
            for (ST_int j = 0; j < k; j++) sum -= L[(size_t)i * K + j] * L[(size_t)k * K + j];
            L[(size_t)i * K + k] = sum / L[(size_t)k * K + k];
        }
    }
    for (ST_int i = 0; i < K; i++) {
        if (!L[(size_t)i * K + i]) continue;
        ST_double sum = rhs[i] / scale[i];
        for (ST_int j = 0; j < i; j++) sum -= L[(size_t)i * K + j] * solution[j];
        solution[i] = sum / L[(size_t)i * K + i];
    }
    for (ST_int i = K - 1; i >= 0; i--) {
        if (!L[(size_t)i * K + i]) continue;
        ST_double sum = solution[i];
        for (ST_int j = i + 1; j < K; j++) sum -= L[(size_t)j * K + i] * solution[j];
        solution[i] = sum / L[(size_t)i * K + i];
        if (!isfinite(solution[i]) || !isfinite(solution[i] / scale[i])) {
            rc = CBINSCATTER_ERR_SINGULAR; goto done;
        }
    }
    for (ST_int i = 0; i < K; i++) beta[i] = scale[i] ? solution[i] / scale[i] : 0;
done:
    free(L); free(scale); free(solution);
    return rc;
}

/* ========================================================================
 * Weighted X'X Computation
 * ======================================================================== */

static ST_retcode compute_xtx_weighted(
    const ST_double *X,
    ST_int N,
    ST_int K,
    const ST_double *weights,
    ST_double *XtX
) {
    ST_int i, j, k;
    ST_double w, xj;

    /* Initialize to zero */
    memset(XtX, 0, (size_t)K * (size_t)K * sizeof(ST_double));

    /* Compute X'WX: element (j, k) sums (w_i x_ij) x_ik over the
     * observations in order. Each element of the upper triangle is one such
     * chain of additions, independent of the others: the elements run in
     * parallel (K (K + 1) / 2 of them; by row of the triangle, the first row
     * alone was K chains on one thread). */
    const long long pairs = (long long)K * ((long long)K + 1) / 2;
    long long pair;
    #pragma omp parallel for schedule(dynamic) private(i, j, k, w, xj) if (K > 1 && (size_t)N * (size_t)K > 200000)
    for (pair = 0; pair < pairs; pair++) {
        /* the pair-th element (j, k), k >= j, counting along the rows */
        long long left = pair;
        j = 0;
        while (left >= (long long)(K - j)) {
            left -= (long long)(K - j);
            j++;
        }
        k = j + (ST_int)left;
        const ST_double *col_j = X + (size_t)j * N;
        const ST_double *col_k = X + (size_t)k * N;
        ST_double acc = 0.0;
        for (i = 0; i < N; i++) {
            w = (weights != NULL) ? weights[i] : 1.0;
            xj = col_j[i];
            ST_double wxj = w * xj;
            acc += wxj * col_k[i];
        }
        XtX[(size_t)j * K + k] = acc;
    }

    /* Mirror to lower triangle */
    for (j = 0; j < K; j++) {
        for (k = j + 1; k < K; k++) {
            XtX[(size_t)k * K + j] = XtX[(size_t)j * K + k];
        }
    }

    return CBINSCATTER_OK;
}

/* ========================================================================
 * Weighted normal equations by column pairs (see cbinscatter_resid.h)
 * ======================================================================== */

void cbinscatter_normal_equations(
    const ST_double *const *cols,
    ST_int R,
    const ST_double *y,
    const ST_double *weights,
    const ST_int *bin_ids,
    ST_int num_bins,
    ST_int N,
    ST_double *XtX,
    ST_double *Xty
) {
    ST_int j;

    #pragma omp parallel for schedule(dynamic) if (R > 1 && (size_t)N * (size_t)R > 200000)
    for (j = 0; j < R; j++) {
        const ST_double *xj = cols[j];
        /* right-hand columns: y, then x_j .. x_{R-1}, four per pass */
        const ST_int n_rhs = R - j + 1;
        for (ST_int t = 0; t < n_rhs; t += 4) {
            const ST_double *r[4];
            ST_double acc[4] = {0.0, 0.0, 0.0, 0.0};
            const ST_int n_now = (n_rhs - t < 4) ? n_rhs - t : 4;
            for (ST_int q = 0; q < 4; q++) {
                ST_int rhs = t + (q < n_now ? q : 0);
                r[q] = (rhs == 0) ? y : cols[j + rhs - 1];
            }
            for (ST_int i = 0; i < N; i++) {
                if (bin_ids) {
                    ST_int b = bin_ids[i] - 1;
                    if (b < 0 || b >= num_bins) continue;
                }
                ST_double w = (weights != NULL) ? weights[i] : 1.0;
                ST_double wx = w * xj[i];
                acc[0] += wx * r[0][i];
                acc[1] += wx * r[1][i];
                acc[2] += wx * r[2][i];
                acc[3] += wx * r[3][i];
            }
            for (ST_int q = 0; q < n_now; q++) {
                ST_int rhs = t + q;
                if (rhs == 0) Xty[j] = acc[q];
                else XtX[(size_t)j * R + (j + rhs - 1)] = acc[q];
            }
        }
    }
}

/* ========================================================================
 * Ill-conditioned controls
 *
 * The normal equations square the condition of the design. Two kinds of
 * controls are too much for them: a control whose level dwarfs its spread, and
 * controls that nearly repeat each other. year, year^2 and year^3 over a few
 * decades are both. Such a design is centered, and the controls that the
 * reference regression omits are taken out by its own rule. If the others are
 * still too much, they are orthogonalized column by column, twice, which loses
 * only the condition itself. The normal equations then do the rest.
 * ======================================================================== */

/* Least share of a control that the others may leave for the normal equations:
 * their rounding (about 1e-15) then moves the residuals by about 1e-10. It is
 * far above the shares at which a regression omits a control. */
#define CBS_MIN_SHARE 1e-5

/* 1 when the other columns of the design leave less than the limit of a column
 * from first on, whatever the order of the columns, 0 when they do not, -1
 * without memory. The share left is 1 over the diagonal of the inverse of the
 * correlation matrix. A column whose sum of squares is below least is fragile
 * too. Columns of zeros, such as base levels, do not count: the solver leaves
 * them out. */
static int design_is_fragile(const ST_double *XtX, ST_int K, ST_int first, ST_double least)
{
    ST_double *L = ctools_safe_malloc3((size_t)K, (size_t)K, sizeof(*L));
    ST_double *inv = ctools_safe_malloc2((size_t)K, sizeof(*inv));
    int fragile = 0;
    if (!L || !inv) {
        fragile = -1;
        goto done;
    }
    for (ST_int i = 0; i < K; i++) {
        const ST_double di = XtX[(size_t)i * K + i];
        ST_double *Li = L + (size_t)i * K;
        ST_double left = 1.0;
        for (ST_int k = 0; k < i; k++) {
            const ST_double dk = XtX[(size_t)k * K + k], *Lk = L + (size_t)k * K;
            ST_double sum = di > 0 && dk > 0 ? XtX[(size_t)i * K + k] / sqrt(dk) / sqrt(di) : 0.0;
            for (ST_int j = 0; j < k; j++) sum -= Li[j] * Lk[j];
            Li[k] = sum / Lk[k];
            left -= Li[k] * Li[k];
        }
        if (!(di == 0 || di >= least) || !(left >= CBS_MIN_SHARE)) {
            fragile = 1;
            goto done;
        }
        Li[i] = sqrt(left);
    }
    /* Column j of the inverse of L; its sum of squares is the diagonal element */
    for (ST_int j = first; j < K; j++) {
        ST_double diagonal = 0.0;
        for (ST_int i = j; i < K; i++) {
            const ST_double *Li = L + (size_t)i * K;
            ST_double sum = i == j ? 1.0 : 0.0;
            for (ST_int k = j; k < i; k++) sum -= Li[k] * inv[k];
            inv[i] = sum / Li[i];
            diagonal += inv[i] * inv[i];
        }
        if (!(diagonal * CBS_MIN_SHARE <= 1.0)) {
            fragile = 1;
            break;
        }
    }
done:
    free(L);
    free(inv);
    return fragile;
}

/* Mark the controls that a sweep of their cross products S (K x K, overwritten)
 * keeps in keep[], leaving out those with gone[j], and return their number. A
 * control is omitted when the others leave less than tolerance of its sum of
 * squares, or less than CBS_MIN_PIVOT. The sweep takes the controls in order or
 * always the one with the most left, as Mata's invsym(). */
#define CBS_MIN_PIVOT 1e-19
static ST_int sweep_controls(ST_double *S, ST_int K, int in_order, ST_double tolerance,
                             const int *gone, ST_double *total, int *keep)
{
    ST_int kept = 0;
    for (ST_int j = 0; j < K; j++) {
        total[j] = S[(size_t)j * K + j];
        keep[j] = gone[j] ? 0 : -1; /* -1: not yet looked at */
    }
    for (;;) {
        ST_int p = -1;
        for (ST_int j = 0; j < K; j++) {
            if (keep[j] >= 0) continue;
            if (p < 0 || S[(size_t)j * K + j] > S[(size_t)p * K + p]) p = j;
            if (in_order) break;
        }
        if (p < 0) return kept;
        const ST_double d = S[(size_t)p * K + p];
        keep[p] = d >= tolerance * total[p] && d >= CBS_MIN_PIVOT;
        if (!keep[p]) continue;
        kept++;
        for (ST_int i = 0; i < K; i++) {
            if (keep[i] >= 0) continue;
            const ST_double c = S[(size_t)i * K + p] / d;
            for (ST_int j = 0; j < K; j++)
                if (keep[j] < 0) S[(size_t)i * K + j] -= c * S[(size_t)p * K + j];
        }
    }
}

/* Weighted sum of a (b NULL) or of a * b, in blocks that do not depend on the
 * number of threads */
static ST_double block_sum(const ST_double *a, const ST_double *b, const ST_double *weights,
                           ST_int N)
{
    enum { ROWS = 8192, MAX_BLOCKS = 512 };
    ST_double part[MAX_BLOCKS];
    ST_int blocks = N / ROWS + (N % ROWS != 0);
    if (blocks > MAX_BLOCKS) blocks = MAX_BLOCKS;
    ST_int t;
    #pragma omp parallel for schedule(static) if (N > 200000)
    for (t = 0; t < blocks; t++) {
        const ST_int i0 = (ST_int)((long long)N * t / blocks);
        const ST_int i1 = (ST_int)((long long)N * (t + 1) / blocks);
        ST_double sum = 0.0;
        for (ST_int i = i0; i < i1; i++) {
            const ST_double wa = weights ? weights[i] * a[i] : a[i];
            sum += b ? wa * b[i] : wa;
        }
        part[t] = sum;
    }
    ST_double total = 0.0;
    for (t = 0; t < blocks; t++) total += part[t];
    return total;
}

/* v[i] -= c * q[i] (q NULL: a column of ones) */
static void block_subtract(ST_double *v, const ST_double *q, ST_double c, ST_int N)
{
    ST_int i;
    #pragma omp parallel for schedule(static) if (N > 200000)
    for (i = 0; i < N; i++) v[i] -= q ? c * q[i] : c;
}

/* Take the mean and the n_kept orthonormal columns out of v, twice: what the
 * first pass leaves of them is rounding on the scale of v itself */
static void project_out(ST_double *v, const ST_double *Q, ST_int n_kept, const ST_double *weights,
                        ST_double sw, ST_int N)
{
    for (int pass = 0; pass < 2; pass++) {
        block_subtract(v, NULL, block_sum(v, NULL, weights, N) / sw, N);
        for (ST_int k = 0; k < n_kept; k++) {
            const ST_double *q = Q + (size_t)k * N;
            block_subtract(v, q, block_sum(v, q, weights, N), N);
        }
    }
}

/* Cross products S (K x K) of the columns of Q (N x K), in double-double: the
 * shares that decide on a control are as small as 1e-9 */
static ST_retcode precise_cross(const ST_double *Q, ST_int N, ST_int K, const ST_double *weights,
                                ST_double *S)
{
    const ST_double **cols = ctools_safe_malloc2((size_t)K, sizeof(*cols));
    dd_real *sums = ctools_safe_malloc2((size_t)K, sizeof(*sums));
    ST_retcode rc = cols && sums ? CBINSCATTER_OK : CBINSCATTER_ERR_MEMORY;
    for (ST_int j = 0; j < K && rc == CBINSCATTER_OK; j++) cols[j] = Q + (size_t)j * N;
    for (ST_int j = 0; j < K && rc == CBINSCATTER_OK; j++) {
        if (dd_dot_weighted_multi_blocked(cols[j], cols + j, K - j, weights, N, sums) != 0)
            rc = CBINSCATTER_ERR_MEMORY;
        for (ST_int k = j; k < K && rc == CBINSCATTER_OK; k++) {
            const ST_double c = sums[k - j].hi + sums[k - j].lo;
            if (!isfinite(c)) rc = CBINSCATTER_ERR_SINGULAR;
            S[(size_t)j * K + k] = S[(size_t)k * K + j] = c;
        }
    }
    free(cols);
    free(sums);
    return rc;
}

/* Replace the K controls in Q (N x K) by *kept columns, first in Q, that span
 * the same space as the centered controls that the reference regression keeps:
 * those controls themselves, or orthonormal columns when they are still too much
 * for the normal equations. norm scales the weights as that regression does. */
static ST_retcode condition_controls(ST_double *Q, ST_int N, ST_int K, const ST_double *weights,
                                     ST_double sw, ST_double norm, cbinscatter_reference reference,
                                     const int *absorbed, ST_int *kept)
{
    const size_t cells = (size_t)K * (size_t)K;
    ST_double *S = ctools_safe_malloc3((size_t)K, (size_t)K, sizeof(*S));
    ST_double *work = ctools_safe_malloc3((size_t)K, (size_t)K, sizeof(*work));
    ST_double *total = ctools_safe_malloc2((size_t)K, sizeof(*total));
    int *keep = ctools_safe_malloc2((size_t)K, sizeof(*keep));
    int *gone = ctools_safe_malloc2((size_t)K, sizeof(*gone));
    ST_retcode rc = S && work && total && keep && gone ? CBINSCATTER_OK : CBINSCATTER_ERR_MEMORY;
    if (rc != CBINSCATTER_OK) goto done;
    for (ST_int j = 0; j < K; j++) project_out(Q + (size_t)j * N, NULL, 0, weights, sw, N);
    rc = precise_cross(Q, N, K, weights, S);
    if (rc != CBINSCATTER_OK) goto done;
    ST_int present = 0;
    for (ST_int j = 0; j < K; j++) {
        gone[j] = !(S[(size_t)j * K + j] > 0) || (absorbed && absorbed[j]);
        present += !gone[j];
        /* reghdfe divides by the unweighted standard deviation, at least 1e-3 */
        total[j] = 1.0;
        if (reference == CBS_AS_REGHDFE && N > 1) {
            const ST_double *q = Q + (size_t)j * N;
            const ST_double sum = block_sum(q, NULL, NULL, N);
            const ST_double sd = sqrt((block_sum(q, q, NULL, N) - sum * sum / N) / (N - 1));
            total[j] = sd > 1e-3 ? sd : 1e-3;
        }
    }
    for (ST_int j = 0; j < K; j++)
        for (ST_int k = 0; k < K; k++) S[(size_t)j * K + k] *= norm / total[j] / total[k];
    memcpy(work, S, cells * sizeof(*S));
    if (reference == CBS_AS_REGRESS) {
        *kept = sweep_controls(work, K, 0, 1e-9, gone, total, keep);
    } else if (reference == CBS_AS_AREG) {
        *kept = sweep_controls(work, K, 1, 1e-8, gone, total, keep);
    } else {
        *kept = sweep_controls(work, K, 1, 1e-9, gone, total, keep);
        if (*kept < present) {
            /* reghdfe then goes by the most left if that omits another number */
            memcpy(work, S, cells * sizeof(*S));
            if (sweep_controls(work, K, 0, 1e-9, gone, total, keep) == *kept) {
                memcpy(work, S, cells * sizeof(*S));
                sweep_controls(work, K, 1, 1e-9, gone, total, keep);
            }
        }
    }
    for (ST_int j = 0; j < K; j++)
        for (ST_int k = 0; k < K; k++)
            if (!keep[j] || !keep[k]) S[(size_t)j * K + k] = 0.0;
    const int orthogonalize = design_is_fragile(S, K, 0, 0.0);
    if (orthogonalize < 0) {
        rc = CBINSCATTER_ERR_MEMORY;
        goto done;
    }
    *kept = 0;
    for (ST_int j = 0; j < K; j++) {
        ST_double *v = Q + (size_t)j * N, *q = Q + (size_t)*kept * N;
        if (!orthogonalize) {
            if (!keep[j]) continue;
            if (q != v) memcpy(q, v, (size_t)N * sizeof(*Q));
        } else {
            /* In order, the pivots of such controls compound the rounding of
             * the sweep; the columns themselves tell what areg omits. (reghdfe
             * sweeps in double, with the same rounding.) */
            const int decide = reference == CBS_AS_AREG && !gone[j];
            if (!keep[j] && !decide) continue;
            const ST_double before = block_sum(v, v, weights, N);
            project_out(v, Q, *kept, weights, sw, N);
            const ST_double left = block_sum(v, v, weights, N);
            if (decide && !(left >= 1e-8 * before && left * norm >= CBS_MIN_PIVOT)) continue;
            if (!(left > 0)) continue;
            const ST_double length = sqrt(left);
            for (ST_int i = 0; i < N; i++) q[i] = v[i] / length;
        }
        (*kept)++;
    }
done:
    free(S);
    free(work);
    free(total);
    free(keep);
    free(gone);
    return rc;
}

/* ========================================================================
 * OLS Residualization
 * ======================================================================== */

ST_retcode ols_residualize(
    ST_double *y,
    ST_double *x,
    const ST_double *controls,
    ST_int N,
    ST_int K,
    const ST_double *weights,
    ST_int weight_type,
    cbinscatter_reference reference,
    const int *absorbed
) {
    ST_double *X_full = NULL;  /* Controls + constant */
    ST_double *XtX = NULL;
    ST_double *Xty = NULL;
    ST_double *Xtx = NULL;
    ST_double *beta_y = NULL;
    ST_double *beta_x = NULL;
    ST_retcode rc = CBINSCATTER_OK;
    ST_int i, j;
    ST_double w, xj;
    ST_int K_full = K + 1;  /* K controls + 1 constant */

    /* Allocate working arrays (with overflow-safe multiplication)
     * Include an extra column for the constant term */
    X_full = (ST_double *)ctools_safe_malloc3((size_t)N, (size_t)K_full, sizeof(ST_double));
    XtX = (ST_double *)ctools_safe_malloc3((size_t)K_full, (size_t)K_full, sizeof(ST_double));
    Xty = (ST_double *)ctools_safe_calloc2((size_t)K_full, sizeof(ST_double));
    Xtx = (ST_double *)ctools_safe_calloc2((size_t)K_full, sizeof(ST_double));
    beta_y = (ST_double *)ctools_safe_malloc2((size_t)K_full, sizeof(ST_double));
    beta_x = (ST_double *)ctools_safe_malloc2((size_t)K_full, sizeof(ST_double));

    if (!X_full || !XtX || !Xty || !Xtx || !beta_y || !beta_x) {
        rc = CBINSCATTER_ERR_MEMORY;
        goto cleanup;
    }

    /* Build design matrix: [constant | controls], blocks of rows of every
     * column in parallel */
    {
        const ST_int nblk = cbs_num_blocks(N);
        const long long tasks = (long long)nblk * K_full;
        long long t;
        #pragma omp parallel for schedule(static) if ((size_t)N * (size_t)K_full > 200000)
        for (t = 0; t < tasks; t++) {
            ST_int i0, i1;
            const ST_int col = (ST_int)(t / nblk);
            cbs_block_range((ST_int)(t % nblk), N, &i0, &i1);
            ST_double *dst = X_full + (size_t)col * N;
            if (col == 0) {
                /* Column 0: constant (all 1s) */
                for (ST_int r = i0; r < i1; r++) dst[r] = 1.0;
            } else {
                /* Columns 1 to K: controls */
                memcpy(dst + i0, controls + (size_t)(col - 1) * N + i0,
                       (size_t)(i1 - i0) * sizeof(ST_double));
            }
        }
    }

    /* Translating a control does not change the residual space. Avoid raw
     * cross-products losing its variance when the level dwarfs its spread.
     * Leave ordinary designs on their existing arithmetic path. */
    for (j = 1; j < K_full; j++) {
        ST_double *col = X_full + (size_t)j * N;
        long double sum = 0.0L, sw = 0.0L, ss = 0.0L;
        for (i = 0; i < N; i++) {
            const long double wi = weights ? weights[i] : 1.0L;
            sw += wi;
            sum += wi * col[i];
        }
        const ST_double mean = sw > 0 ? (ST_double)(sum / sw) : 0.0;
        for (i = 0; i < N; i++) {
            const long double d = (long double)col[i] - mean;
            ss += (weights ? weights[i] : 1.0L) * d * d;
        }
        if (sw > 0 && (long double)mean * mean * sw > 10000.0L * ss)
            for (i = 0; i < N; i++) col[i] -= mean;
    }

    /* Compute X'X */
    rc = compute_xtx_weighted(X_full, N, K_full, weights, XtX);
    if (rc != CBINSCATTER_OK) goto cleanup;

    /* regress, areg and reghdfe scale aweights and pweights to sum to N */
    ST_double sw = (ST_double)N;
    if (weights) {
        sw = 0.0;
        for (i = 0; i < N; i++) sw += weights[i];
    }
    const ST_double norm = weight_type == 1 || weight_type == 3 ? N / sw : 1.0;
    const ST_double least = CBS_MIN_PIVOT / CBS_MIN_SHARE / norm *
                            (reference == CBS_AS_REGHDFE ? 1e-6 : 1.0);
    int fragile = design_is_fragile(XtX, K_full, 1, least);
    /* A control that the absorbed effects took out whole is all rounding, which
     * the shares cannot see */
    for (j = 0; absorbed && j < K && !fragile; j++) fragile = absorbed[j];
    if (fragile > 0) {
        rc = condition_controls(X_full + N, N, K, weights, sw, norm, reference, absorbed, &K);
        if (rc != CBINSCATTER_OK) goto cleanup;
        K_full = K + 1;
        rc = compute_xtx_weighted(X_full, N, K_full, weights, XtX);
        if (rc != CBINSCATTER_OK) goto cleanup;
    }
    if (fragile < 0) {
        rc = CBINSCATTER_ERR_MEMORY;
        goto cleanup;
    }

    /* Compute X'y and X'x: one independent pair of sums per column */
    #pragma omp parallel for schedule(static) private(i, w, xj) if (K_full > 1 && (size_t)N * (size_t)K_full > 200000)
    for (j = 0; j < K_full; j++) {
        const ST_double *col = X_full + (size_t)j * N;
        ST_double sum_y = 0.0, sum_x = 0.0;
        for (i = 0; i < N; i++) {
            w = (weights != NULL) ? weights[i] : 1.0;
            ST_double wy = w * y[i];
            ST_double wx = w * x[i];
            xj = col[i];
            sum_y += xj * wy;
            sum_x += xj * wx;
        }
        Xty[j] = sum_y;
        Xtx[j] = sum_x;
    }

    /* Solve for beta_y and beta_x. Columns of zeros stop the first solver. */
    const ST_int solved = ctools_solve_cholesky(XtX, Xty, K_full, beta_y);
    if (solved == STATA_ERR_MEMORY) {
        rc = CBINSCATTER_ERR_MEMORY;
        goto cleanup;
    }
    if (solved != 0) {
        rc = cbinscatter_solve_with_collinearity(XtX, Xty, K_full, beta_y);
        if (rc == CBINSCATTER_OK)
            rc = cbinscatter_solve_with_collinearity(XtX, Xtx, K_full, beta_x);
        if (rc != CBINSCATTER_OK) goto cleanup;
    } else {
        const ST_int solved_x = ctools_solve_cholesky(XtX, Xtx, K_full, beta_x);
        if (solved_x != 0) {
            rc = solved_x == STATA_ERR_MEMORY ? CBINSCATTER_ERR_MEMORY : CBINSCATTER_ERR_SINGULAR;
            goto cleanup;
        }
    }

    /* Compute residuals: y - X*beta_y, x - X*beta_x. Each fitted value
     * accumulates over the columns in order; rows are independent, so they
     * run in blocks (a block of the design stays in cache), in parallel. */
    {
        enum { BLOCK = 2048 };
        const ST_int num_blocks = N / BLOCK + (N % BLOCK != 0); /* no N + BLOCK overflow */
        ST_int blk;
        #pragma omp parallel for schedule(static) private(i, j, xj) if ((size_t)N * (size_t)K_full > 200000)
        for (blk = 0; blk < num_blocks; blk++) {
            const ST_int i0 = blk * BLOCK;
            const ST_int i1 = (N - i0 < BLOCK) ? N : i0 + BLOCK;
            ST_double fitted_y[BLOCK], fitted_x[BLOCK];
            for (i = i0; i < i1; i++) {
                fitted_y[i - i0] = 0.0;
                fitted_x[i - i0] = 0.0;
            }
            for (j = 0; j < K_full; j++) {
                const ST_double *col = X_full + (size_t)j * N;
                const ST_double by = beta_y[j], bx = beta_x[j];
                for (i = i0; i < i1; i++) {
                    xj = col[i];
                    fitted_y[i - i0] += xj * by;
                    fitted_x[i - i0] += xj * bx;
                }
            }
            for (i = i0; i < i1; i++) {
                y[i] -= fitted_y[i - i0];
                x[i] -= fitted_x[i - i0];
            }
        }
    }

cleanup:
    free(X_full);
    free(XtX);
    free(Xty);
    free(Xtx);
    free(beta_y);
    free(beta_x);

    return rc;
}

/* ========================================================================
 * HDFE Residualization
 *
 * One absorbed factor is a single exact projection (blocks of rows in
 * parallel); several, or one with too many levels for that, use the shared
 * projection of src/hdfe (partial_out_columns).
 * ======================================================================== */

/* Structure for FE factor */
typedef struct {
    ST_int num_levels;
    ST_int *levels;      /* Level for each observation (0-based) */
    ST_double *weighted_counts;  /* Weighted count per level (the rows without weights) */
} FE_Factor_Simple;

/* The largest level of an FE variable (levels are 1..L) */
static ST_int factor_levels(const ST_int *fe_var, ST_int N)
{
    ST_int i, max_level = 0;
    #pragma omp parallel for schedule(static) reduction(max : max_level) if (N > 200000)
    for (i = 0; i < N; i++) {
        if (fe_var[i] > max_level) max_level = fe_var[i];
    }
    return max_level;
}

/* Row counts that the threads of init_factor() may hold between them */
#define CBS_COUNT_BYTES ((size_t)64 << 20)

/* Initialize factor from FE variable with max_level levels */
static ST_retcode init_factor(
    FE_Factor_Simple *f,
    const ST_int *fe_var,
    const ST_double *weights,
    ST_int N,
    ST_int max_level
) {
    ST_int i;

    f->num_levels = max_level;

    /* Allocate arrays */
    f->levels = (ST_int *)malloc(N * sizeof(ST_int));
    f->weighted_counts = (ST_double *)calloc(max_level, sizeof(ST_double));

    if (!f->levels || !f->weighted_counts) {
        return CBINSCATTER_ERR_MEMORY;
    }

    /* Copy levels (convert to 0-based) */
    #pragma omp parallel for schedule(static) if (N > 200000)
    for (i = 0; i < N; i++) {
        f->levels[i] = fe_var[i] - 1;
    }

    if (weights != NULL) {
        /* each level's weights, added in row order */
        for (i = 0; i < N; i++) {
            f->weighted_counts[fe_var[i] - 1] += weights[i];
        }
        return CBINSCATTER_OK;
    }

    /* Without weights a level's count is its number of rows, the same whole
     * number in whatever order the rows are counted: each thread counts its
     * rows and the counts are added up. (Counting 10M rows on one thread
     * took 20 ms of a 90 ms residualization.) */
    {
        const int team = omp_get_max_threads();
        ST_int *part = NULL;
        if (N > 200000 && team > 1 &&
            (size_t)team * (size_t)max_level <= CBS_COUNT_BYTES / sizeof(ST_int))
            part = (ST_int *)calloc((size_t)team * (size_t)max_level, sizeof(ST_int));
        if (part) {
            ST_int lev;
            #pragma omp parallel
            {
                ST_int *mine = part + (size_t)omp_get_thread_num() * (size_t)max_level;
                #pragma omp for schedule(static)
                for (i = 0; i < N; i++) {
                    mine[fe_var[i] - 1]++;
                }
            }
            #pragma omp parallel for schedule(static) if ((size_t)team * (size_t)max_level > 1000000)
            for (lev = 0; lev < max_level; lev++) {
                ST_int total = 0;
                for (int t = 0; t < team; t++) total += part[(size_t)t * (size_t)max_level + lev];
                f->weighted_counts[lev] = (ST_double)total;
            }
            free(part);
        } else {
            for (i = 0; i < N; i++) {
                f->weighted_counts[fe_var[i] - 1] += 1.0;
            }
        }
    }

    return CBINSCATTER_OK;
}

/* Free factor */
static void free_factor(FE_Factor_Simple *f) {
    free(f->levels);
    free(f->weighted_counts);
}

static void free_factors(FE_Factor_Simple *factors, ST_int G) {
    if (!factors) return;
    for (ST_int g = 0; g < G; g++) free_factor(&factors[g]);
    free(factors);
}

/* The G factors of the absorbed variables; *max_levels is the largest
 * number of levels. The caller frees the result with free_factors(). */
static ST_retcode build_factors(
    FE_Factor_Simple **out,
    const ST_int *fe_vars,
    const ST_double *weights,
    ST_int N,
    ST_int G,
    ST_int *max_levels
) {
    FE_Factor_Simple *factors = (FE_Factor_Simple *)calloc(G > 0 ? G : 1, sizeof(FE_Factor_Simple));
    *out = NULL;
    *max_levels = 0;
    if (!factors) return CBINSCATTER_ERR_MEMORY;
    for (ST_int g = 0; g < G; g++) {
        const ST_int *fe_var = &fe_vars[(size_t)g * N];
        ST_retcode rc = init_factor(&factors[g], fe_var, weights, N, factor_levels(fe_var, N));
        if (rc != CBINSCATTER_OK) {
            free_factors(factors, G);
            return rc;
        }
        if (factors[g].num_levels > *max_levels) *max_levels = factors[g].num_levels;
    }
    *out = factors;
    return CBINSCATTER_OK;
}

/* Per-block level sums of demean_one_factor() may use at most this much memory */
#define CBS_BLOCKED_DEMEAN_MAX_BYTES ((size_t)256 << 20)

/* Whether the per-block level sums of demean_one_factor() for L levels stay
 * within CBS_BLOCKED_DEMEAN_MAX_BYTES */
static int demean_one_factor_fits(ST_int ncols, ST_int L, ST_int N)
{
    size_t cells;
    if (ncols < 1 || L < 1) return 1;
    return ctools_safe_mul_size((size_t)cbs_num_blocks(N), (size_t)ncols * (size_t)L, &cells) == 0 &&
           cells <= CBS_BLOCKED_DEMEAN_MAX_BYTES / sizeof(ST_double);
}

/*
 * Demean ncols columns within the levels of one factor: a single exact
 * projection, in parallel over blocks of rows. Each level's sums are formed
 * per block and added in block order, so results do not depend on the thread
 * count. Returns CBINSCATTER_OK, CBINSCATTER_ERR_MEMORY, or -1 when the
 * per-block sums would need too much memory (the caller falls back).
 */
static ST_retcode demean_one_factor(
    ST_double **cols,
    ST_int ncols,
    const FE_Factor_Simple *f,
    const ST_double *weights,
    ST_int N
) {
    const ST_int num_blocks = cbs_num_blocks(N);
    const ST_int L = f->num_levels;
    const size_t per_block = (size_t)ncols * (size_t)L;
    size_t cells;
    if (ncols < 1 || L < 1) return CBINSCATTER_OK;
    if (!demean_one_factor_fits(ncols, L, N)) return -1;
    cells = (size_t)num_blocks * per_block;
    ST_double *block_sums = (ST_double *)malloc(cells * sizeof(ST_double));
    ST_double *means = (ST_double *)malloc(per_block * sizeof(ST_double));
    if (!block_sums || !means) {
        free(block_sums); free(means);
        return CBINSCATTER_ERR_MEMORY;
    }
    ST_int blk, lev;

    /* Level sums per block */
    #pragma omp parallel for schedule(static) if (num_blocks > 1)
    for (blk = 0; blk < num_blocks; blk++) {
        ST_int i0, i1;
        cbs_block_range(blk, N, &i0, &i1);
        for (ST_int c = 0; c < ncols; c++) {
            ST_double *sc = block_sums + (size_t)blk * per_block + (size_t)c * L;
            const ST_double *col = cols[c];
            memset(sc, 0, (size_t)L * sizeof(ST_double));
            if (weights) {
                for (ST_int i = i0; i < i1; i++) sc[f->levels[i]] += weights[i] * col[i];
            } else {
                for (ST_int i = i0; i < i1; i++) sc[f->levels[i]] += col[i];
            }
        }
    }

    /* Level means: block sums added in block order */
    #pragma omp parallel for schedule(static) if ((size_t)L * ncols * num_blocks > 1000000)
    for (lev = 0; lev < L; lev++) {
        for (ST_int c = 0; c < ncols; c++) {
            ST_double sum = 0.0;
            for (ST_int bb = 0; bb < num_blocks; bb++)
                sum += block_sums[(size_t)bb * per_block + (size_t)c * L + lev];
            if (f->weighted_counts[lev] > 0) sum /= f->weighted_counts[lev];
            means[(size_t)c * L + lev] = sum;
        }
    }

    /* Subtract the means */
    #pragma omp parallel for schedule(static) if (num_blocks > 1)
    for (blk = 0; blk < num_blocks; blk++) {
        ST_int i0, i1;
        cbs_block_range(blk, N, &i0, &i1);
        for (ST_int c = 0; c < ncols; c++) {
            const ST_double *mc = means + (size_t)c * L;
            ST_double *col = cols[c];
            for (ST_int i = i0; i < i1; i++) col[i] -= mc[f->levels[i]];
        }
    }

    free(block_sums);
    free(means);
    return CBINSCATTER_OK;
}

/* The shared solver's per-thread buffers (three columns each) may use at
 * most this much memory */
#define CBS_CG_BUFFER_MAX_BYTES ((size_t)1 << 30)

/*
 * Partial the absorbed factors out of ncols columns with the projection
 * creghdfe and chdfe use, partial_out_columns() (hdfe_solver.h): two or more
 * factors are solved for their coefficients on every thread (hdfe_coef.h),
 * one factor is a single exact projection, and the iteration on the rows
 * remains for what that solver declines. The iteration alone would run one
 * column per thread, and the two columns of a plot would leave all but two
 * threads idle: on 10M rows and two factors it takes 540 ms against 110. The
 * residuals agree with that iteration's to its tolerance, not to the last
 * bit. Results do not
 * depend on the thread
 * count. fe_vars is G x N column-major with levels 1..L. Returns
 * CBINSCATTER_OK, CBINSCATTER_ERR_HDFE when a column does not converge
 * within maxiter iterations, or CBINSCATTER_ERR_MEMORY.
 */
static ST_retcode partial_out_shared(
    ST_double **cols,
    ST_int ncols,
    const ST_int *fe_vars,
    ST_int N,
    ST_int G,
    const ST_double *weights,
    ST_int maxiter,
    ST_double tolerance,
    ST_int verbose
) {
    HDFE_State S;
    ST_retcode rc = CBINSCATTER_OK;
    ST_int **levels = NULL, *level_max = NULL;
    ST_double *block = NULL;

    memset(&S, 0, sizeof(S));
    if (ncols < 1 || G < 1) return CBINSCATTER_OK;
    /* Without iterations the solver would leave the columns as they are */
    if (maxiter < 1) return CBINSCATTER_ERR_HDFE;
    levels = (ST_int **)malloc((size_t)G * sizeof(ST_int *));
    level_max = (ST_int *)calloc((size_t)G, sizeof(ST_int));
    if (!levels || !level_max) {
        rc = CBINSCATTER_ERR_MEMORY;
        goto done;
    }
    for (ST_int g = 0; g < G; g++) {
        const ST_int *col = &fe_vars[(size_t)g * N];
        ST_int mx = 0, i;
        #pragma omp parallel for schedule(static) reduction(max : mx) if (N > 200000)
        for (i = 0; i < N; i++) if (col[i] > mx) mx = col[i];
        levels[g] = (ST_int *)col;
        level_max[g] = mx;
    }
    ST_retcode build_rc = hdfe_build_factors(&S, G, levels, level_max, N, NULL, N, weights, 0);
    if (build_rc != 0) {
        rc = (build_rc == 920) ? CBINSCATTER_ERR_MEMORY : CBINSCATTER_ERR_INVALID;
        goto done;
    }
    S.has_weights = (weights != NULL);
    S.weights = (ST_double *)weights;
    S.maxiter = maxiter;
    S.tolerance = tolerance;
    S.verbose = verbose;
    S.factors_initialized = 1;
    {
        /* One thread per column, within the memory cap */
        int nt = resid_threads();
        size_t per_thread = 3 * (size_t)N * sizeof(ST_double);
        size_t cap = per_thread ? CBS_CG_BUFFER_MAX_BYTES / per_thread : (size_t)nt;
        if (cap < 1) cap = 1;
        if ((size_t)nt > cap) nt = (int)cap;
        S.num_threads = nt;
    }
    if (ctools_hdfe_alloc_buffers(&S, 0, ncols) != 0) {
        rc = CBINSCATTER_ERR_MEMORY;
        goto done;
    }

    /* partial_out_columns() takes the columns as one N x ncols block: the
     * caller's when they already lie one after the other (the controls of a
     * batch), otherwise a copy that goes back when the projection is done.
     * Copying 160 MB each way at 10M rows and two columns is a few
     * milliseconds on every thread. */
    {
        int contiguous = 1;
        ST_int c;
        for (c = 1; c < ncols; c++) {
            if ((uintptr_t)cols[c] != (uintptr_t)cols[0] + (uintptr_t)c * (uintptr_t)N * sizeof(ST_double))
                contiguous = 0;
        }
        const ST_int nblk = cbs_num_blocks(N);
        const ST_int tasks = nblk * ncols;
        ST_double *data = cols[0];
        if (!contiguous) {
            block = (ST_double *)ctools_safe_malloc3((size_t)N, (size_t)ncols, sizeof(ST_double));
            if (!block) {
                rc = CBINSCATTER_ERR_MEMORY;
                goto done;
            }
            ST_int t;
            #pragma omp parallel for schedule(static) if ((size_t)N * (size_t)ncols > 200000)
            for (t = 0; t < tasks; t++) {
                ST_int i0, i1;
                const ST_int k = t / nblk;
                cbs_block_range(t % nblk, N, &i0, &i1);
                memcpy(block + (size_t)k * N + i0, cols[k] + i0, (size_t)(i1 - i0) * sizeof(ST_double));
            }
            data = block;
        }
        const HDFE_SolveResult solved = partial_out_columns(&S, data, N, ncols, S.num_threads);
        if (!contiguous && (solved.status == 0 || solved.status == 430)) {
            ST_int t;
            #pragma omp parallel for schedule(static) if ((size_t)N * (size_t)ncols > 200000)
            for (t = 0; t < tasks; t++) {
                ST_int i0, i1;
                const ST_int k = t / nblk;
                cbs_block_range(t % nblk, N, &i0, &i1);
                memcpy(cols[k] + i0, block + (size_t)k * N + i0, (size_t)(i1 - i0) * sizeof(ST_double));
            }
        }
        /* verbose: the iterations, noted in the timing breakdown */
        if (verbose && !solved.status)
            (void)SF_scal_save("__cbinscatter_hdfe_iterations", (ST_double)solved.iterations);
        if (solved.status == 920) rc = CBINSCATTER_ERR_MEMORY;
        else if (solved.status == 1) rc = CBINSCATTER_ERR_BREAK;
        else if (solved.status == 498) rc = CBINSCATTER_ERR_NUMERIC;
        else if (solved.status) rc = CBINSCATTER_ERR_HDFE;
    }

done:
    S.weights = NULL;  /* owned by the caller */
    ctools_hdfe_state_cleanup(&S);
    free(block);
    free(levels);
    free(level_max);
    return rc;
}

/*
 * Partial the G absorbed factors out of ncols columns: one factor by a single
 * block-parallel projection (or by the shared solver when its per-block sums
 * would be too large), several by the shared solver.
 */
static ST_retcode partial_out_factors(
    ST_double **cols,
    ST_int ncols,
    const ST_int *fe_vars,
    ST_int N,
    ST_int G,
    const ST_double *weights,
    ST_int maxiter,
    ST_double tolerance,
    ST_int verbose
) {
    if (ncols < 1 || G < 1) return CBINSCATTER_OK;
    /* the levels are counted first: a factor too large for the per-block
     * sums need not be built */
    if (G == 1 && demean_one_factor_fits(ncols, factor_levels(fe_vars, N), N)) {
        FE_Factor_Simple *factors = NULL;
        ST_int max_levels = 0;
        ST_retcode rc = build_factors(&factors, fe_vars, weights, N, 1, &max_levels);
        if (rc != CBINSCATTER_OK) return rc;
        rc = demean_one_factor(cols, ncols, &factors[0], weights, N);
        free_factors(factors, 1);
        if (rc != -1) return rc;
    }
    return partial_out_shared(cols, ncols, fe_vars, N, G, weights, maxiter, tolerance, verbose);
}

ST_retcode hdfe_residualize(
    ST_double *y,
    ST_double *x,
    const ST_int *fe_vars,
    ST_int N,
    ST_int G,
    const ST_double *weights,
    ST_int weight_type,
    ST_int maxiter,
    ST_double tolerance,
    ST_int verbose,
    ST_int *dropped
) {
    ST_double *cols[2] = {y, x};

    (void)weight_type;  /* Currently unused */
    *dropped = 0;

    return partial_out_factors(cols, (y == x) ? 1 : 2, fe_vars, N, G, weights, maxiter,
                               tolerance, verbose);
}

/* ========================================================================
 * Y-only OLS Residualization (binsreg method)
 * ======================================================================== */

/* ========================================================================
 * Y-only HDFE Residualization (binsreg method)
 * ======================================================================== */

/* ========================================================================
 * Combined Residualization
 * ======================================================================== */

ST_retcode combined_residualize(
    ST_double *y,
    ST_double *x,
    ST_double *controls,
    const ST_int *fe_vars,
    ST_int N,
    ST_int K_ctrl,
    ST_int G,
    const ST_double *weights,
    ST_int weight_type,
    ST_int maxiter,
    ST_double tolerance,
    ST_int verbose,
    ST_int *dropped
) {
    ST_retcode rc;

    *dropped = 0;

    /* Strategy: first partial the absorbed effects out of y, x and every
     * control together, then OLS on the residuals (FWL) */
    ST_double **cols = (ST_double **)malloc(((size_t)K_ctrl + 2) * sizeof(ST_double *));
    ST_double *before = ctools_safe_malloc2((size_t)K_ctrl, sizeof(*before));
    int *absorbed = ctools_safe_malloc2((size_t)K_ctrl, sizeof(*absorbed));
    if (!cols || !before || !absorbed) {
        free(cols);
        free(before);
        free(absorbed);
        return CBINSCATTER_ERR_MEMORY;
    }
    for (ST_int k = 0; k < K_ctrl; k++) {
        const ST_double *c = &controls[(size_t)k * N];
        before[k] = block_sum(c, c, NULL, N);
    }
    cols[0] = y;
    cols[1] = x;
    for (ST_int k = 0; k < K_ctrl; k++) cols[2 + k] = &controls[(size_t)k * N];
    rc = partial_out_factors(cols, K_ctrl + 2, fe_vars, N, G, weights, maxiter, tolerance, verbose);
    free(cols);
    if (rc == CBINSCATTER_OK) {
        /* The effects take a control out whole when they leave no more than
         * rounding (areg, one effect) or 1e-9 of its uncentered sum of squares
         * (reghdfe, several) */
        const ST_double share = G > 1 ? 1e-9 : 1e-24;
        for (ST_int k = 0; k < K_ctrl; k++) {
            const ST_double *c = &controls[(size_t)k * N];
            absorbed[k] = !(block_sum(c, c, NULL, N) > share * before[k]);
        }
        /* OLS residualize partialled y,x on partialled controls */
        rc = ols_residualize(y, x, controls, N, K_ctrl, weights, weight_type,
                             G > 1 ? CBS_AS_REGHDFE : CBS_AS_AREG, absorbed);
    }
    free(before);
    free(absorbed);
    return rc;
}

/* ========================================================================
 * Batch HDFE Residualization
 *
 * Residualizes multiple variables with the same absorbed factors.
 * ======================================================================== */

ST_retcode hdfe_residualize_batch(
    ST_double **vars,         /* K_vars pointers to N-length arrays to residualize */
    ST_int K_vars,
    const ST_int *fe_vars,
    ST_int N,
    ST_int G,
    const ST_double *weights,
    ST_int weight_type,
    ST_int maxiter,
    ST_double tolerance,
    ST_int verbose,
    ST_int *dropped
) {
    (void)weight_type;
    *dropped = 0;

    if (K_vars == 0) return CBINSCATTER_OK;
    return partial_out_factors(vars, K_vars, fe_vars, N, G, weights, maxiter, tolerance, verbose);
}

/* ========================================================================
 * Combined Y-only Residualization (binsreg method)
 * ======================================================================== */
