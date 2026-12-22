/*
 * ctools_matrix.h
 *
 * Shared matrix operations and sandwich VCE for creghdfe and civreghdfe.
 * Provides optimized matrix multiplication with OpenMP and SIMD,
 * plus robust and clustered variance-covariance estimation.
 * Part of the ctools Stata plugin suite.
 */

#ifndef CTOOLS_MATRIX_H
#define CTOOLS_MATRIX_H

#include "stplugin.h"

/* ============================================================================
 * Matrix Multiplication
 * ============================================================================ */

/*
 * The three cross products below (A'B, A'A, A' diag(w) B) share one kernel:
 * ordinary double arithmetic, one cache-blocked pass over the rows for all
 * pairs of columns, in parallel over fixed chunks of rows. An element is the
 * same sum at every thread count and depends only on its two columns, the
 * weights and N, so ctools_matmul_ata(A), ctools_matmul_atb(A, A) and
 * ctools_matmul_atdb(A, A, NULL) agree bit for bit, and an element of a
 * product equals the same element of a product of more columns. When A and B
 * are the same array with K1 == K2 the result is exactly symmetric (one
 * triangle is computed and mirrored). A scratch allocation that fails only
 * selects a slower arrangement of the same sums. A and B may be the same
 * array; C must not overlap them.
 */

/*
 * Matrix multiply C = A' * B
 * A is N x K1, B is N x K2, Result C is K1 x K2
 * All matrices stored in column-major order.
 */
void ctools_matmul_atb(const ST_double * restrict A, const ST_double * restrict B,
                       ST_int N, ST_int K1, ST_int K2,
                       ST_double * restrict C);

/*
 * Gram matrix C = A' * A
 * A is N x K, Result C is K x K (symmetric), column-major.
 */
void ctools_matmul_ata(const ST_double *A, ST_int N, ST_int K, ST_double *C);

/*
 * y += X * b, with X an N x K column-major matrix and b its K coefficients.
 * Every y[i] accumulates X[i,k] * b[k] in column order k = 0..K-1 with
 * ordinary double arithmetic, exactly as a per-row loop over the columns
 * would; rows are processed in cache-sized blocks, in parallel.
 */
void ctools_matvec_add(const ST_double *X, ST_int N, ST_int K, const ST_double *b, ST_double *y);

/*
 * C = X * B, with X N x K, B K x M and C N x M, all column-major.
 * Each C[i,m] is 0 + X[i,0]*B[0,m] + ... + X[i,K-1]*B[K-1,m], summed in that
 * order (the accumulation order of ctools_matvec_add()).
 */
/* to[0 .. n-1] = from[0 .. n-1], a large copy on all threads */
void ctools_copy_doubles(ST_double *to, const ST_double *from, size_t n);

void ctools_matmul_xb(const ST_double *X, ST_int N, ST_int K, const ST_double *B, ST_int M,
                      ST_double *C);

/*
 * C = diag(sqrt(w)) * X * B: ctools_matmul_xb(), then every C[i,m] replaced
 * by sqrt(w[i]) * C[i,m] (the same values as that multiply done afterwards,
 * without another pass over C).
 */
void ctools_matmul_xb_sqrtw(const ST_double *X, ST_int N, ST_int K, const ST_double *B, ST_int M,
                            const ST_double *w, ST_double *C);

/*
 * Matrix multiply C = A * B
 * A is K1 x K2, B is K2 x K3, Result C is K1 x K3
 * All matrices stored in column-major order.
 *
 * OPTIMIZED: Uses cache-friendly loop order and OpenMP parallelization
 */
void ctools_matmul_ab(const ST_double * restrict A, const ST_double * restrict B,
                      ST_int K1, ST_int K2, ST_int K3,
                      ST_double * restrict C);

/*
 * Weighted matrix multiply C = A' * diag(w) * B
 * A is N x K1, B is N x K2, w is N x 1 (weights, may be NULL)
 * Result C is K1 x K2; element (i, j) sums (w[r] * A[r,i]) * B[r,j].
 */
void ctools_matmul_atdb(const ST_double * restrict A, const ST_double * restrict B,
                        const ST_double * restrict w, ST_int N, ST_int K1, ST_int K2,
                        ST_double * restrict C);
/*
 * ctools_matmul_atdb() with every element computed, also when A and B are the
 * same array: element (i, j) sums (w[r] * A[r,i]) * B[r,j], so with A == B
 * element (j, i) is the sum of A[r,i] * (w[r] * A[r,j]), what
 * ctools_matmul_atb(A, WA) gives as its element (i, j) when WA = w * A was
 * stored first, at no more than the cost of that product and without WA.
 */
void ctools_matmul_atdb_full(const ST_double *A, const ST_double *B, const ST_double *w,
                             ST_int N, ST_int K1, ST_int K2, ST_double *C);

/*
 * Eigenvalues lambda (n, in no particular order) and orthonormal
 * eigenvectors of the symmetric n x n matrix A: row e of U (n x n) is the
 * eigenvector of lambda[e]. A is not changed. Householder reduction to
 * tridiagonal form and implicit QL, errors of the order of the rounding of
 * A's largest elements; O(n^3) work, in parallel for large n, with the same
 * result at every thread count. Returns 0, 920 when memory runs out, or 430
 * when an eigenvalue does not converge (A not finite).
 */
ST_retcode ctools_sym_eigen(const ST_double *A, ST_int n, ST_double *lambda, ST_double *U);

/* ============================================================================
 * Sandwich VCE
 *
 * Computes V = D * meat * D * dof_adj for both OLS and IV estimators.
 * ============================================================================ */

/*
 * Data needed for sandwich VCE computation.
 *
 * The sandwich formula is V = D * meat * D * dof_adj, where:
 * - For OLS:  X_eff = X,     D = (X'X)^-1
 * - For IV:   X_eff = P_Z*X, D = (XkX)^-1
 */
typedef struct {
    const ST_double *X_eff;   /* Effective regressors: N x K, column-major */
    const ST_double *D;       /* Bread: (X'X)^-1 or (XkX)^-1, K x K */
    const ST_double *resid;   /* Residuals: N x 1 */
    const ST_double *weights; /* Weights: N x 1, NULL if unweighted */
    ST_int weight_type;       /* 0=none, 1=aweight, 2=fweight, 3=pweight */
    ST_int N;                 /* Number of observations */
    ST_int K;                 /* Number of effective regressors */
    ST_int normalize_weights; /* 1=normalize aw/pw weights (OLS), 0=use raw (IV),
                               * 2=as 1 for weights that already sum to N: the
                               * same meat, no sum and no rescaling */
} ctools_vce_data;

/* Return 0 on success, 920 on allocation failure, 498 on invalid inputs.
 * Callers must not publish a covariance when the return is nonzero. */
ST_retcode ctools_vce_robust(const ctools_vce_data *d, ST_double dof_adj, ST_double *V);

ST_retcode ctools_vce_cluster(const ctools_vce_data *d,
                        const ST_int *cluster_ids, ST_int num_clusters,
                        ST_double dof_adj, ST_double *V);

/* The same with regressors kept centered: with shift not NULL, d->X_eff
 * holds the first K - 1 columns, read as x_k + shift[k], and column K - 1 is
 * the constant 1. The values, and so V, are those of the stored matrix; NULL
 * shift is ctools_vce_robust() and ctools_vce_cluster(). base: the smallest
 * cluster id (0, or 1 for factor levels used as they are). */
ST_retcode ctools_vce_robust_shifted(const ctools_vce_data *d, const ST_double *shift,
                                     ST_double dof_adj, ST_double *V);
ST_retcode ctools_vce_cluster_shifted(const ctools_vce_data *d, const ST_double *shift,
                        const ST_int *cluster_ids, ST_int base, ST_int num_clusters,
                        ST_double dof_adj, ST_double *V);

#endif /* CTOOLS_MATRIX_H */
