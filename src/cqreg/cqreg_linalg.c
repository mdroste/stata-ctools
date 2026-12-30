#include "ctools_linalg.h"
/*
 * cqreg_linalg.c
 *
 * Linear algebra operations for the quantile regression solver.
 * Part of the ctools suite.
 */

#include "cqreg_linalg.h"
#include "ctools_order_numeric.h"
#include "../ctools_select.h"
#include "../ctools_unroll.h"
#include <math.h>
#include <string.h>

/* ============================================================================
 * Dot Products
 * ============================================================================ */

ST_double cqreg_dot(const ST_double * CQREG_RESTRICT x,
                    const ST_double * CQREG_RESTRICT y,
                    ST_int N)
{
    return ctools_dot_unrolled(x, y, N);
}

ST_double cqreg_dot_self(const ST_double * CQREG_RESTRICT x, ST_int N)
{
    return ctools_dot_self_unrolled(x, N);
}

/* ============================================================================
 * Cholesky Decomposition and Solve
 * ============================================================================ */

ST_int cqreg_cholesky(ST_double * CQREG_RESTRICT A, ST_int K)
{
    ST_int j, k, i;

    for (j = 0; j < K; j++) {
        ST_double sum = A[j * K + j];

        /* Subtract L[j,k]^2 for k < j */
        for (k = 0; k < j; k++) {
            ST_double Ljk = A[j * K + k];
            sum -= Ljk * Ljk;
        }

        if (sum <= 0.0) {
            /* Matrix is not positive definite */
            return -1;
        }

        A[j * K + j] = sqrt(sum);

        /* Update column j below diagonal */
        for (i = j + 1; i < K; i++) {
            sum = A[i * K + j];

            for (k = 0; k < j; k++) {
                sum -= A[i * K + k] * A[j * K + k];
            }

            A[i * K + j] = sum / A[j * K + j];
        }
    }

    return 0;
}

static void cqreg_solve_lower(const ST_double * CQREG_RESTRICT L,
                              ST_double * CQREG_RESTRICT b,
                              ST_int K)
{
    ctools_solve_lower_factor(L, b, K, b);
}

static void cqreg_solve_lower_t(const ST_double * CQREG_RESTRICT L,
                                ST_double * CQREG_RESTRICT b,
                                ST_int K)
{
    ctools_solve_lower_transpose(L, b, K, b);
}

void cqreg_solve_cholesky(const ST_double * CQREG_RESTRICT L,
                          ST_double * CQREG_RESTRICT b,
                          ST_int K)
{
    /* Solve A * x = b where A = L * L' */
    /* Step 1: Solve L * y = b */
    cqreg_solve_lower(L, b, K);
    /* Step 2: Solve L' * x = y */
    cqreg_solve_lower_t(L, b, K);
}

void cqreg_invert_cholesky(ST_double * CQREG_RESTRICT Ainv,
                           const ST_double * CQREG_RESTRICT L,
                           ST_int K)
{
    ST_int j;

    /* Compute A^{-1} by solving A * Ainv[:,j] = e_j for each column */
    memset(Ainv, 0, (size_t)K * K * sizeof(ST_double));

    for (j = 0; j < K; j++) {
        /* Set column j to e_j */
        ST_double *col = &Ainv[(size_t)j * K];
        col[j] = 1.0;

        /* Solve L * L' * col = e_j */
        cqreg_solve_cholesky(L, col, K);
    }

    /* Note: result is stored column-major but should be symmetric */
}

/* ============================================================================
 * Utility Functions
 * ============================================================================ */

/* ============================================================================
 * Quantile and Statistics Functions
 * ============================================================================ */

/* Comparison function for qsort */
static int compare_double(const void *a, const void *b)
{
    ST_double da = *(const ST_double *)a;
    ST_double db = *(const ST_double *)b;
    if (da < db) return -1;
    if (da > db) return 1;
    return 0;
}

ST_double cqreg_select(ST_double *values, ST_int N, ST_int k)
{
    ST_int lo = 0, hi = N;
    size_t budget = (size_t)N;
    budget = budget <= SIZE_MAX / 8 ? 8 * budget : SIZE_MAX;

    /* Three-way partitioning removes all copies of the pivot in one pass.
     * Two-way quickselect can take quadratic time on tied residuals. Bound
     * the total partition work, falling back to sorting only the remainder
     * if median-of-three pivots repeatedly fail to shrink the search. */
    while (hi - lo > 1) {
        size_t count = (size_t)(hi - lo);
        if (count > budget) {
            qsort(values + lo, count, sizeof(*values), compare_double);
            return values[k];
        }
        budget -= count;
        ST_double a = values[lo], b = values[lo + (hi - lo) / 2];
        ST_double c = values[hi - 1], tmp;
        if (a > b) { tmp = a; a = b; b = tmp; }
        if (b > c) { b = c; }
        ST_double pivot = a > b ? a : b;
        ST_int lt = lo, i = lo, gt = hi;
        while (i < gt) {
            if (values[i] < pivot) {
                tmp = values[lt]; values[lt++] = values[i]; values[i++] = tmp;
            } else if (values[i] > pivot) {
                tmp = values[--gt]; values[gt] = values[i]; values[i] = tmp;
            } else {
                i++;
            }
        }
        if (k < lt) hi = lt;
        else if (k >= gt) lo = gt;
        else return values[k];
    }
    return values[k];
}

/* Select one or two ranks from a strided input, leaving the input in order.
 * A small sample proposes an interval. Count every value below it and
 * keep all values inside, including ties. If the counts do not certify
 * both ranks, fall back to selection on the entire input. */
void cqreg_select_copy(const ST_double *values, size_t n, size_t stride,
                       ST_double *work, const size_t *ranks, size_t nranks,
                       ST_double *out)
{
    enum { PROBE = 1024, MARGIN = 48 };
    if (n >= 16384 && nranks <= 2) {
        for (size_t i = 0; i < PROBE; i++)
            work[i] = values[(i * n / PROBE) * stride];
        const size_t first = ranks[0] * PROBE / n;
        const size_t last = ranks[nranks - 1] * PROBE / n;
        const size_t bounds[] = {first > MARGIN ? first - MARGIN : 0,
                                 last + MARGIN < PROBE ? last + MARGIN : PROBE - 1};
        ctools_multiselect_double(work, 0, PROBE, bounds, 2);
        const ST_double lo = work[bounds[0]], hi = work[bounds[1]];
        size_t below = 0, kept = 0;
        for (size_t i = 0; i < n; i++) {
            const ST_double v = values[i * stride];
            below += v < lo;
            work[kept] = v;
            kept += (v >= lo) & (v <= hi);
        }
        if (below <= ranks[0] && ranks[nranks - 1] < below + kept) {
            size_t local[2];
            for (size_t j = 0; j < nranks; j++) local[j] = ranks[j] - below;
            ctools_multiselect_double(work, 0, kept, local, nranks);
            for (size_t j = 0; j < nranks; j++) out[j] = work[local[j]];
            /* Preserve cqreg_select's choice between signed zeros. */
            if (nranks == 2 || out[0] != 0.0) return;
        }
    }

    if (stride == 1) memcpy(work, values, n * sizeof(*work));
    else for (size_t i = 0; i < n; i++) work[i] = values[i * stride];
    if (nranks == 1) {
        out[0] = cqreg_select(work, (ST_int)n, (ST_int)ranks[0]);
    } else {
        ctools_multiselect_double(work, 0, n, ranks, nranks);
        for (size_t j = 0; j < nranks; j++) out[j] = work[ranks[j]];
    }
}

ST_double cqreg_compute_quantile(const ST_double *y, ST_int N, ST_double tau)
{
    if (N <= 0) return 0.0;
    /* Select from a copy so the response stays in observation order. */
    ST_double *y_work = (ST_double *)malloc((size_t)N * sizeof(ST_double));
    if (y_work == NULL) {
        return NAN;  /* the caller reports r(920); 0 would pass as a quantile */
    }

    /*
     * Compute quantile using Stata's qreg method:
     * k = floor((N + 1) * tau)
     *
     * Examples:
     * - N=74, tau=0.25: floor(75*0.25) = floor(18.75) = 18, return y[18]
     * - N=74, tau=0.50: floor(75*0.50) = floor(37.5) = 37, return y[37]
     * - N=74, tau=0.75: floor(75*0.75) = floor(56.25) = 56, return y[56]
     * - N=15, tau=0.50: floor(16*0.50) = floor(8.0) = 8, return y[8]
     */
    ST_double pos = ((ST_double)N + 1.0) * tau;
    ST_int k = (ST_int)floor(pos);

    /* Handle boundary cases */
    if (k < 1) k = 1;
    if (k > N) k = N;

    const size_t rank = k - 1;
    ST_double q;
    cqreg_select_copy(y, N, 1, y_work, &rank, 1, &q);

    free(y_work);
    return q;
}

ST_double cqreg_sum_raw_deviations(const ST_double *y, ST_int N, ST_double q, ST_double tau)
{
    ST_double sum = 0.0;
    ST_int i;

    /* Check function: rho_tau(u) = u * (tau - I(u < 0))
     * = tau * u if u >= 0
     * = (tau - 1) * u if u < 0
     */
    for (i = 0; i < N; i++) {
        ST_double u = y[i] - q;
        if (u >= 0.0) {
            sum += tau * u;
        } else {
            sum += (tau - 1.0) * u;
        }
    }

    return sum;
}

/* ============================================================================
 * Weighted order statistics
 * ============================================================================ */

typedef struct {
    ST_double v;
    ST_double w;
} cqreg_vw_pair;

static int compare_vw_pair(const void *a, const void *b)
{
    ST_double va = ((const cqreg_vw_pair *)a)->v;
    ST_double vb = ((const cqreg_vw_pair *)b)->v;
    return (va > vb) - (va < vb);
}

static int cqreg_weight_tie(cqreg_vw_pair a, cqreg_vw_pair b)
{
    return a.v == b.v && (a.w != b.w || signbit(a.v) != signbit(b.v));
}

/* A small probe avoids paying for both sorts on common discrete outcomes.
 * The complete check below still determines whether the order is usable. */
static int cqreg_probe_ties(const ST_double *v, const ST_double *w, ST_int n)
{
    enum { PROBE = 256 };
    cqreg_vw_pair sample[PROBE];
    for (int k = 0; k < PROBE; k++) {
        size_t i = (size_t)k * n / PROBE;
        sample[k].v = v[i];
        sample[k].w = w[i];
    }
    qsort(sample, PROBE, sizeof(*sample), compare_vw_pair);
    for (int k = 1; k < PROBE; k++)
        if (cqreg_weight_tie(sample[k-1], sample[k])) return 1;
    return 0;
}

/* Copy of the (value, weight) pairs sorted by value, and the total weight. */
static cqreg_vw_pair *cqreg_sorted_pairs(const ST_double *values, const ST_double *weights,
                                         ST_int N, ST_double *total)
{
    cqreg_vw_pair *pairs = (cqreg_vw_pair *)malloc((size_t)(N > 0 ? N : 1) * sizeof(cqreg_vw_pair));
    if (pairs == NULL) return NULL;
    ST_double W = 0.0;
    for (ST_int i = 0; i < N; i++)
        W += weights[i];

    /* The total above stays in input order. Preserve qsort's accumulation
     * order when equal values have different weights, or signed zeros mix. */
    perm_idx_t *order = NULL;
    if (N >= CTOOLS_NUMERIC_ORDER_MIN && !cqreg_probe_ties(values, weights, N))
        order = ctools_numeric_indices(values, (size_t)N);
    int use_order = order != NULL;
    if (order) {
        for (ST_int i = 0; i < N; i++) {
            pairs[i].v = values[order[i]];
            pairs[i].w = weights[order[i]];
            if (i && cqreg_weight_tie(pairs[i-1], pairs[i])) {
                use_order = 0;
                break;
            }
        }
        free(order);
    }
    if (!use_order) {
        for (ST_int i = 0; i < N; i++) {
            pairs[i].v = values[i];
            pairs[i].w = weights[i];
        }
        qsort(pairs, (size_t)N, sizeof(cqreg_vw_pair), compare_vw_pair);
    }
    *total = W;
    return pairs;
}

ST_int cqreg_weighted_pctiles(const ST_double *values, const ST_double *weights,
                              ST_int N, const ST_double *pct, ST_int np,
                              ST_double *out)
{
    ST_double W = 0.0;
    cqreg_vw_pair *pairs = cqreg_sorted_pairs(values, weights, N, &W);
    if (pairs == NULL) return 920;

    for (ST_int p = 0; p < np; p++) {
        ST_double f = pct[p] / 100.0;
        ST_double C = 0.0;
        ST_int i = 0;
        for (; i < N - 1; i++) {
            C += pairs[i].w;
            if (C / W >= f - CQREG_WPCTILE_TOL) break;
        }
        if (i < N - 1 && fabs(C / W - f) <= CQREG_WPCTILE_TOL) {
            out[p] = (pairs[i].v + pairs[i + 1].v) / 2.0;
        } else {
            out[p] = pairs[i].v;
        }
    }
    free(pairs);
    return 0;
}

ST_double cqreg_compute_quantile_w(const ST_double *y, const ST_double *w,
                                   ST_int N, ST_double tau)
{
    if (N <= 0) return 0.0;
    ST_double W = 0.0;
    cqreg_vw_pair *pairs = cqreg_sorted_pairs(y, w, N, &W);
    if (pairs == NULL) return NAN;

    ST_double C = 0.0;
    ST_int i = 0;
    for (; i < N - 1; i++) {
        C += pairs[i].w;
        if (C / W >= tau - CQREG_WPCTILE_TOL) break;
    }
    ST_double q = pairs[i].v;
    free(pairs);
    return q;
}

ST_double cqreg_sum_raw_deviations_w(const ST_double *y, const ST_double *w,
                                     ST_int N, ST_double q, ST_double tau)
{
    ST_double sum = 0.0;
    for (ST_int i = 0; i < N; i++) {
        ST_double u = y[i] - q;
        sum += w[i] * ((u >= 0.0) ? tau * u : (tau - 1.0) * u);
    }
    return sum;
}
