/*
 * ctools_matrix.c
 *
 * Shared matrix operations and sandwich VCE for creghdfe and civreghdfe.
 * Provides optimized matrix multiplication with OpenMP and SIMD,
 * plus robust and clustered variance-covariance estimation.
 * Part of the ctools Stata plugin suite.
 */

#include <stdlib.h>
#include <math.h>
#include <string.h>

#include "ctools_matrix.h"
#include "ctools_config.h"
#include "ctools_unroll.h"
#include "ctools_simd.h"
#include "ctools_ols.h"

/* ============================================================================
 * Matrix Multiplication
 * ============================================================================ */

/*
 * Cross products C = A' diag(w) B (w == NULL: unit weights).
 *
 * Every element is one fixed sum, whatever the thread count and whichever of
 * the two loop arrangements below computes it. The rows are cut into blocks
 * of CTOOLS_CROSS_BLOCK; a block's products (w[i] * a[i]) * b[i] are added by
 * cross_dot(); the blocks of a chunk are added in order, and the chunk sums
 * are added in order. Where the chunks begin depends only on N, so an element
 * depends only on its two columns, the weights and N.
 *
 * One pass over the rows serves every pair of columns: the columns of a block
 * stay in the cache while all their products are taken, where one pass over
 * the whole arrays per pair reads the data K1 * K2 times from memory.
 */
#define CTOOLS_CROSS_BLOCK 512
/* A chunk is at least this many blocks, and there are at most
 * CTOOLS_CROSS_CHUNKS of them */
#define CTOOLS_CROSS_CHUNK_BLOCKS 8
#define CTOOLS_CROSS_CHUNKS 64
/* Chunk sums kept at once by the chunk arrangement (doubles): beyond this
 * the column arrangement runs, which keeps none */
#define CTOOLS_CROSS_SUMS ((size_t)8 << 20)
/* Columns of A per pass of the column arrangement */
#define CTOOLS_CROSS_STRIP 256
/* Element products below which the work stays on the calling thread */
#define CTOOLS_CROSS_PARALLEL 400000

/* Eight sums in the lane order ctools_simd_dot() uses, so that the compiler
 * can vectorize the loop without reassociating anything */
static inline ST_double cross_dot(const ST_double * restrict x, const ST_double * restrict y,
                                  ST_int n)
{
    ST_double s0 = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0, s5 = 0, s6 = 0, s7 = 0;
    ST_int i = 0;
    for (; i + 8 <= n; i += 8) {
        s0 += x[i] * y[i];         s1 += x[i + 1] * y[i + 1];
        s2 += x[i + 2] * y[i + 2]; s3 += x[i + 3] * y[i + 3];
        s4 += x[i + 4] * y[i + 4]; s5 += x[i + 5] * y[i + 5];
        s6 += x[i + 6] * y[i + 6]; s7 += x[i + 7] * y[i + 7];
    }
    ST_double s = ((s0 + s4) + (s2 + s6)) + ((s1 + s5) + (s3 + s7));
    for (; i < n; i++) s += x[i] * y[i];
    return s;
}

/* cross_dot() of (w[i] * x[i]) and y: the value cross_dot(wx, y, n) has when
 * wx[i] = w[i] * x[i] was stored first */
static inline ST_double cross_dot_weighted(const ST_double * restrict w,
                                           const ST_double * restrict x,
                                           const ST_double * restrict y, ST_int n)
{
    ST_double s0 = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0, s5 = 0, s6 = 0, s7 = 0;
    ST_int i = 0;
    for (; i + 8 <= n; i += 8) {
        s0 += (w[i] * x[i]) * y[i];             s1 += (w[i + 1] * x[i + 1]) * y[i + 1];
        s2 += (w[i + 2] * x[i + 2]) * y[i + 2]; s3 += (w[i + 3] * x[i + 3]) * y[i + 3];
        s4 += (w[i + 4] * x[i + 4]) * y[i + 4]; s5 += (w[i + 5] * x[i + 5]) * y[i + 5];
        s6 += (w[i + 6] * x[i + 6]) * y[i + 6]; s7 += (w[i + 7] * x[i + 7]) * y[i + 7];
    }
    ST_double s = ((s0 + s4) + (s2 + s6)) + ((s1 + s5) + (s3 + s7));
    for (; i < n; i++) s += (w[i] * x[i]) * y[i];
    return s;
}

/* Blocks [first, last) of chunk c out of nch, for nblk blocks in all */
static inline void cross_chunk_span(ST_int nblk, ST_int nch, ST_int c, ST_int *first, ST_int *last)
{
    *first = (ST_int)((long long)nblk * c / nch);
    *last = (ST_int)((long long)nblk * (c + 1) / nch);
}

/* The sums of blocks [first, last) for every pair of columns, into acc
 * (K1 x K2; with sym only the elements i <= j) */
static void cross_chunk(const ST_double *A, const ST_double *B, const ST_double *w, ST_int N,
                        ST_int K1, ST_int K2, int sym, ST_int first, ST_int last,
                        ST_double * restrict acc)
{
    ST_double wa[CTOOLS_CROSS_BLOCK];

    memset(acc, 0, (size_t)K1 * (size_t)K2 * sizeof(ST_double));
    for (ST_int blk = first; blk < last; blk++) {
        const ST_int i0 = blk * CTOOLS_CROSS_BLOCK;
        const ST_int len = (N - i0 < CTOOLS_CROSS_BLOCK) ? N - i0 : CTOOLS_CROSS_BLOCK;
        for (ST_int i = 0; i < K1; i++) {
            const ST_double *a = A + (size_t)i * N + i0;
            if (w) {
                const ST_double *wi = w + i0;
                for (ST_int t = 0; t < len; t++) wa[t] = wi[t] * a[t];
                a = wa;
            }
            for (ST_int j = sym ? i : 0; j < K2; j++) {
                acc[(size_t)j * K1 + i] += cross_dot(a, B + (size_t)j * N + i0, len);
            }
        }
    }
}

/* Column j of C by the column arrangement: no scratch beyond the stack, the
 * columns of A taken CTOOLS_CROSS_STRIP at a time */
static void cross_column(const ST_double *A, const ST_double *B, const ST_double *w, ST_int N,
                         ST_int K1, int sym, ST_int nblk, ST_int nch, ST_int j, ST_double *C)
{
    ST_double part[CTOOLS_CROSS_STRIP];
    const ST_int ilim = sym ? j + 1 : K1;
    const ST_double *b = B + (size_t)j * N;
    ST_double *c_col = C + (size_t)j * K1;

    for (ST_int s0 = 0; s0 < ilim; s0 += CTOOLS_CROSS_STRIP) {
        const ST_int sn = (ilim - s0 < CTOOLS_CROSS_STRIP) ? ilim - s0 : CTOOLS_CROSS_STRIP;
        for (ST_int i = 0; i < sn; i++) c_col[s0 + i] = 0.0;
        for (ST_int c = 0; c < nch; c++) {
            ST_int first, last;
            cross_chunk_span(nblk, nch, c, &first, &last);
            for (ST_int i = 0; i < sn; i++) part[i] = 0.0;
            for (ST_int blk = first; blk < last; blk++) {
                const ST_int i0 = blk * CTOOLS_CROSS_BLOCK;
                const ST_int len = (N - i0 < CTOOLS_CROSS_BLOCK) ? N - i0 : CTOOLS_CROSS_BLOCK;
                for (ST_int i = 0; i < sn; i++) {
                    const ST_double *a = A + (size_t)(s0 + i) * N + i0;
                    part[i] += w ? cross_dot_weighted(w + i0, a, b + i0, len)
                                 : cross_dot(a, b + i0, len);
                }
            }
            for (ST_int i = 0; i < sn; i++) c_col[s0 + i] += part[i];
        }
    }
}

/* C = A' diag(w) B. With sym (A and B the same K1 = K2 columns) the elements
 * i <= j are computed and mirrored. */
static void cross_product(const ST_double *A, const ST_double *B, const ST_double *w, ST_int N,
                          ST_int K1, ST_int K2, int sym, ST_double *C)
{
    const size_t cells = (size_t)K1 * (size_t)K2;
    if (K1 <= 0 || K2 <= 0) return;
    if (N < 0) N = 0;

    /* N + CTOOLS_CROSS_BLOCK - 1 would overflow int for N near INT_MAX */
    const ST_int nblk = N / CTOOLS_CROSS_BLOCK + (N % CTOOLS_CROSS_BLOCK != 0);
    ST_int nch = nblk / CTOOLS_CROSS_CHUNK_BLOCKS;
    if (nch > CTOOLS_CROSS_CHUNKS) nch = CTOOLS_CROSS_CHUNKS;
    if (nch < 1) nch = 1;
    const int threaded = (double)N * (double)cells >= (double)CTOOLS_CROSS_PARALLEL;
    ST_double *sums = NULL;
    (void)threaded; /* read only by the OpenMP clauses */

    if (nch == 1) {
        cross_chunk(A, B, w, N, K1, K2, sym, 0, nblk, C);
    } else if (cells <= CTOOLS_CROSS_SUMS / (size_t)nch &&
               (sums = (ST_double *)malloc((size_t)nch * cells * sizeof(ST_double))) != NULL) {
        /* Chunks in parallel, each into its own sums */
        ST_int c;
        #pragma omp parallel for schedule(dynamic, 1) if(threaded)
        for (c = 0; c < nch; c++) {
            ST_int first, last;
            cross_chunk_span(nblk, nch, c, &first, &last);
            cross_chunk(A, B, w, N, K1, K2, sym, first, last, sums + (size_t)c * cells);
        }
        for (size_t e = 0; e < cells; e++) {
            ST_double total = 0.0;
            for (c = 0; c < nch; c++) total += sums[(size_t)c * cells + e];
            C[e] = total;
        }
        free(sums);
    } else {
        /* Many elements, or no memory for the chunk sums: the columns of C in
         * parallel, each adding its chunks in order (the same sums) */
        ST_int j;
        #pragma omp parallel for schedule(dynamic, 1) if(threaded)
        for (j = 0; j < K2; j++) {
            cross_column(A, B, w, N, K1, sym, nblk, nch, j, C);
        }
    }

    if (sym) {
        for (ST_int j = 0; j < K2; j++) {
            for (ST_int i = 0; i < j; i++) {
                C[(size_t)i * K1 + j] = C[(size_t)j * K1 + i];
            }
        }
    }
}

/*
 * Matrix multiply C = A' * B
 * A is N x K1, B is N x K2, Result C is K1 x K2
 */
void ctools_matmul_atb(const ST_double * restrict A, const ST_double * restrict B,
                       ST_int N, ST_int K1, ST_int K2,
                       ST_double * restrict C)
{
    cross_product(A, B, NULL, N, K1, K2, A == B && K1 == K2, C);
}

/*
 * Gram matrix C = A' * A (upper triangle computed, then mirrored)
 */
void ctools_matmul_ata(const ST_double *A, ST_int N, ST_int K, ST_double *C)
{
    cross_product(A, A, NULL, N, K, K, 1, C);
}

/* Rows per block of the row-blocked kernels: a block of a few columns
 * stays in the L2 cache while the K passes over it run */
#define CTOOLS_ROW_BLOCK 2048

/*
 * C = X * B (and y += X * b): row blocks in parallel, columns in order
 */
static void matmul_xb_blocks(const ST_double *X, ST_int N, ST_int K, const ST_double *B, ST_int M,
                             ST_double *C, int zero_first, const ST_double *w)
{
    /* N + CTOOLS_ROW_BLOCK - 1 would overflow int for N within a block of
     * INT_MAX, leaving every row uncomputed */
    const ST_int num_blocks = N / CTOOLS_ROW_BLOCK + (N % CTOOLS_ROW_BLOCK != 0);
    ST_int blk;

    #pragma omp parallel for schedule(static) if((size_t)N * (size_t)K * (size_t)M > 400000)
    for (blk = 0; blk < num_blocks; blk++) {
        const ST_int i0 = blk * CTOOLS_ROW_BLOCK;
        const ST_int i1 = (N - i0 < CTOOLS_ROW_BLOCK) ? N : i0 + CTOOLS_ROW_BLOCK;
        /* with w, each row of the block is multiplied by sqrt(w) once its
         * sums are complete, while the block is still in the cache */
        ST_double sw[CTOOLS_ROW_BLOCK];
        if (w) {
            for (ST_int i = i0; i < i1; i++) sw[i - i0] = sqrt(w[i]);
        }
        for (ST_int m = 0; m < M; m++) {
            ST_double *c = C + (size_t)m * N;
            const ST_double *b = B + (size_t)m * K;
            if (zero_first) {
                for (ST_int i = i0; i < i1; i++) c[i] = 0.0;
            }
            ST_int k = 0;
            /* four terms of each element at a time, in the order of k */
            for (; k + 4 <= K; k += 4) {
                const ST_double *x0 = X + (size_t)k * N, *x1 = x0 + N, *x2 = x1 + N, *x3 = x2 + N;
                const ST_double b0 = b[k], b1 = b[k + 1], b2 = b[k + 2], b3 = b[k + 3];
                for (ST_int i = i0; i < i1; i++)
                    c[i] = (((c[i] + x0[i] * b0) + x1[i] * b1) + x2[i] * b2) + x3[i] * b3;
            }
            for (; k < K; k++) {
                const ST_double *x = X + (size_t)k * N;
                const ST_double bk = b[k];
                for (ST_int i = i0; i < i1; i++) c[i] += x[i] * bk;
            }
            if (w) {
                for (ST_int i = i0; i < i1; i++) c[i] = sw[i - i0] * c[i];
            }
        }
    }
}

void ctools_copy_doubles(ST_double *to, const ST_double *from, size_t n)
{
    const size_t block = 65536;
    const ptrdiff_t blocks = (ptrdiff_t)(n / block + (n % block != 0));
    ptrdiff_t b;
    #pragma omp parallel for schedule(static) if(n > 400000)
    for (b = 0; b < blocks; b++) {
        const size_t at = (size_t)b * block;
        memcpy(to + at, from + at, (n - at < block ? n - at : block) * sizeof(ST_double));
    }
}

void ctools_matvec_add(const ST_double *X, ST_int N, ST_int K, const ST_double *b, ST_double *y)
{
    matmul_xb_blocks(X, N, K, b, 1, y, 0, NULL);
}

void ctools_matmul_xb(const ST_double *X, ST_int N, ST_int K, const ST_double *B, ST_int M,
                      ST_double *C)
{
    matmul_xb_blocks(X, N, K, B, M, C, 1, NULL);
}

void ctools_matmul_xb_sqrtw(const ST_double *X, ST_int N, ST_int K, const ST_double *B, ST_int M,
                            const ST_double *w, ST_double *C)
{
    matmul_xb_blocks(X, N, K, B, M, C, 1, w);
}

/*
 * Matrix multiply C = A * B
 * A is K1 x K2, B is K2 x K3, Result C is K1 x K3
 *
 * OPTIMIZED: Uses cache-friendly loop order and OpenMP parallelization
 */
void ctools_matmul_ab(const ST_double * restrict A, const ST_double * restrict B,
                      ST_int K1, ST_int K2, ST_int K3,
                      ST_double * restrict C)
{
    ST_int j;

    memset(C, 0, (size_t)K1 * K3 * sizeof(ST_double));

    /* C[i,j] = sum_k A[i,k] * B[k,j] */
    /* A is K1 x K2, stored column-major: A[i,k] = A[k*K1 + i] */
    /* B is K2 x K3, stored column-major: B[k,j] = B[j*K2 + k] */
    /* C is K1 x K3, stored column-major: C[i,j] = C[j*K1 + i] */

    /* Reorder loops for better cache locality: k-j-i instead of j-i-k */
    /* This allows sequential access to A columns and B columns */
    #pragma omp parallel for schedule(static) if((size_t)K1 * K3 > 16)
    for (j = 0; j < K3; j++) {
        ST_int i, k;  /* Private to each thread */
        const ST_double *b_col = B + (size_t)j * K2;
        ST_double *c_col = C + (size_t)j * K1;
        for (k = 0; k < K2; k++) {
            ST_double b_kj = b_col[k];
            const ST_double *a_col = A + (size_t)k * K1;
            #pragma omp simd
            for (i = 0; i < K1; i++) {
                c_col[i] += a_col[i] * b_kj;
            }
        }
    }
}

/*
 * Weighted matrix multiply C = A' * diag(w) * B (w == NULL: unit weights)
 */
void ctools_matmul_atdb(const ST_double * restrict A, const ST_double * restrict B,
                        const ST_double * restrict w, ST_int N, ST_int K1, ST_int K2,
                        ST_double * restrict C)
{
    cross_product(A, B, w, N, K1, K2, A == B && K1 == K2, C);
}

void ctools_matmul_atdb_full(const ST_double *A, const ST_double *B, const ST_double *w,
                             ST_int N, ST_int K1, ST_int K2, ST_double *C)
{
    cross_product(A, B, w, N, K1, K2, 0, C);
}

/* ============================================================================
 * Sandwich VCE
 * ============================================================================ */

/*
 * Compute robust (HC1) sandwich VCE.
 */
ST_retcode ctools_vce_robust(const ctools_vce_data *d, ST_double dof_adj, ST_double *V)
{
    return ctools_vce_robust_shifted(d, NULL, dof_adj, V);
}

ST_retcode ctools_vce_robust_shifted(const ctools_vce_data *d, const ST_double *shift,
                                     ST_double dof_adj, ST_double *V)
{
    ST_int idx, i, j, k;
    ST_int N = d->N;
    ST_int K = d->K;

    if (N < 1 || K < 1 || !isfinite(dof_adj) || dof_adj <= 0)
        return 498;

    /* Normalize weights for aweight/pweight (OLS convention): w * scale,
     * rounded to a double, formed where it is used */
    const int w_norm = d->normalize_weights && d->weights != NULL &&
                       (d->weight_type == 1 || d->weight_type == 3);
    ST_double scale = 1.0;
    if (w_norm && d->normalize_weights != 2) {
        ST_double sum_w = 0.0;
        for (idx = 0; idx < N; idx++) sum_w += d->weights[idx];
        if (!isfinite(sum_w) || sum_w <= 0) return 498;
        scale = (ST_double)N / sum_w;
    }

    /* Allocate high-precision meat and temp matrices */
    long double *meat = (long double *)calloc((size_t)K * K, sizeof(long double));
    long double *temp = (long double *)malloc((size_t)K * K * sizeof(long double));

    if (!meat || !temp) {
        if (meat) free(meat);
        if (temp) free(temp);
        return 920;
    }

    /* Compute meat = X_eff' * diag(w_i) * X_eff
     * where w_i depends on weight type and normalization:
     * - No weights:      w_i = e_i^2
     * - fweight:          w_i = e_i^2 * fw_i
     * - aw/pw normalized: w_i = (e_i * w_norm_i)^2
     * - aw/pw raw (IV):   w_i = (w_i * e_i)^2, the square of the score w * e
     *   that the cluster branch sums
     * Symmetric: accumulate upper triangle, then mirror. */
    ST_double *obs_w = (ST_double *)malloc((size_t)N * sizeof(ST_double));
    if (!obs_w) {
        free(meat); free(temp);
        return 920;
    }
    /* one value per row, rows in parallel */
    #pragma omp parallel for schedule(static) if(N > 200000)
    for (idx = 0; idx < N; idx++) {
        ST_double w_i;
        ST_double e = d->resid[idx];

        if (d->weights == NULL) {
            w_i = e * e;
        } else if (d->weight_type == 2) {
            w_i = e * e * d->weights[idx];
        } else if (w_norm) {
            const ST_double wn = d->weights[idx] * scale;
            ST_double ew = e * wn;
            w_i = ew * ew;
        } else {
            /* Raw weights: the score w * e squared, as the cluster branch */
            const ST_double ew = e * d->weights[idx];
            w_i = ew * ew;
        }
        obs_w[idx] = w_i;
    }

    /* meat[j,k] = sum_i (w_i * x_ij) * x_ik with compensated
     * (twice-working-precision) products and sums, as Mata's quadcross()
     * accumulates reghdfe's meat: with nearly collinear regressors D*meat*D
     * cancels most of the digits, and long double is no wider than double on
     * some platforms. Every element of the upper triangle is an independent
     * sum; ctools_kahan_cross_weighted() takes them all in one blocked pass
     * over the rows, in parallel. */
    if (shift)
        ctools_kahan_cross_weighted_shifted(d->X_eff, shift, obs_w, N, K, meat);
    else
        ctools_kahan_cross_weighted(d->X_eff, obs_w, N, K, meat);
    free(obs_w);
    /* Mirror upper triangle to lower */
    for (j = 0; j < K; j++) {
        for (k = j + 1; k < K; k++) {
            meat[(size_t)k * K + j] = meat[(size_t)j * K + k];
        }
    }

    /* High-precision V = D * meat * D * dof_adj (column-major). */
    for (j = 0; j < K; j++) {
        for (i = 0; i < K; i++) {
            long double acc = 0.0L;
            for (k = 0; k < K; k++) {
                acc += (long double)d->D[(size_t)k * K + i] * meat[(size_t)j * K + k];
            }
            temp[(size_t)j * K + i] = acc;
        }
    }
    for (j = 0; j < K; j++) {
        for (i = 0; i < K; i++) {
            long double acc = 0.0L;
            for (k = 0; k < K; k++) {
                acc += temp[(size_t)k * K + i] * (long double)d->D[(size_t)j * K + k];
            }
            ST_double value = (ST_double)(acc * (long double)dof_adj);
            if (!isfinite(value)) { free(meat); free(temp); return 498; }
            meat[(size_t)j * K + i] = value;
        }
    }

    for (size_t entry = 0; entry < (size_t)K * K; entry++) V[entry] = (ST_double)meat[entry];
    free(meat);
    free(temp);
    return 0;
}

/* Column k of the effective regressors. Without shift, column k of X_eff.
 * With it, X_eff holds the first K - 1 columns, read as x + shift[k] (the
 * values a stored matrix of them would hold), and column K - 1 is the
 * constant 1. kind: VCE_PLAIN, VCE_SHIFTED or VCE_ONE */
enum { VCE_PLAIN, VCE_SHIFTED, VCE_ONE };
typedef struct {
    const ST_double *x;
    ST_double add;
    int kind;
} vce_column;

static inline vce_column vce_column_of(const ctools_vce_data *d, const ST_double *shift, ST_int k)
{
    vce_column c = {NULL, 0.0, VCE_PLAIN};
    if (shift && k == d->K - 1) {
        c.kind = VCE_ONE;
        return c;
    }
    c.x = d->X_eff + (size_t)k * d->N;
    if (shift) {
        c.add = shift[k];
        c.kind = VCE_SHIFTED;
    }
    return c;
}

/* e_w[obs] * the column's value at obs, in long double */
static CTOOLS_INLINE long double vce_product(const ST_double *e_w, const vce_column c,
                                             const int kind, ST_int obs)
{
    if (kind == VCE_ONE) return (long double)e_w[obs];
    if (kind == VCE_SHIFTED) {
        const ST_double v = c.x[obs] + c.add;
        return (long double)e_w[obs] * (long double)v;
    }
    return (long double)e_w[obs] * (long double)c.x[obs];
}

/* sums[c] (zeroed here) = the products of the rows of cluster c, the rows in
 * order. A run of rows of one cluster (data sorted by it) is added in a
 * register: the same additions, without a store and a reload of the sum per
 * row */
static CTOOLS_INLINE void vce_sums_by_cluster_kind(long double *sums, ST_int num_clusters,
                                                   const ST_int *ids, ST_int base,
                                                   const ST_double *e_w, const vce_column col,
                                                   const int kind, ST_int N)
{
    for (ST_int c = 0; c < num_clusters; c++) sums[c] = 0.0L;
    for (ST_int obs = 0; obs < N;) {
        const ST_int id = ids[obs];
        long double acc = sums[id - base];
        do {
            acc += vce_product(e_w, col, kind, obs);
            obs++;
        } while (obs < N && ids[obs] == id);
        sums[id - base] = acc;
    }
}

static void vce_sums_by_cluster(long double *sums, ST_int num_clusters, const ST_int *ids,
                                ST_int base, const ST_double *e_w, const vce_column col, ST_int N)
{
    if (col.kind == VCE_ONE)
        vce_sums_by_cluster_kind(sums, num_clusters, ids, base, e_w, col, VCE_ONE, N);
    else if (col.kind == VCE_SHIFTED)
        vce_sums_by_cluster_kind(sums, num_clusters, ids, base, e_w, col, VCE_SHIFTED, N);
    else
        vce_sums_by_cluster_kind(sums, num_clusters, ids, base, e_w, col, VCE_PLAIN, N);
}

/* Cluster sums (long doubles) the column passes may hold at once (see
 * ctools_vce_cluster_shifted) */
#ifndef CTOOLS_VCE_CLUSTER_SUMS
#define CTOOLS_VCE_CLUSTER_SUMS ((size_t)16 << 20)
#endif
/* The next four are choices of speed and memory alone. The times are of
 * benchmarks/benchmark_vce_clusters.c on an Apple M4 Pro: a million rows, 4
 * and 15 regressors. */
/* Cluster sums (long doubles) of a block of clusters when the rows are
 * grouped by cluster. Clusters of two rows, 15 regressors: 3.1 ms, against
 * 11.8 with blocks of 64K sums and 2.6 with 16M, which hold 128 MB. */
#ifndef CTOOLS_VCE_BLOCK_SUMS
#define CTOOLS_VCE_BLOCK_SUMS ((size_t)1 << 20)
#endif
/* Bytes of sums of a bucket of clusters when the rows are not grouped: a
 * bucket's sums stay in the nearest caches while its rows, in any order of
 * the clusters, are added. 12 KB to 1.5 MB are all within 10%. */
#ifndef CTOOLS_VCE_BUCKET_BYTES
#define CTOOLS_VCE_BUCKET_BYTES ((size_t)96 << 10)
#endif
/* Bytes of one column's cluster sums that a thread keeps in its caches: the
 * column passes are taken up to here. Shuffled clusters of five rows (1.6
 * MB): 1.5 and 3.1 ms by columns, 1.3 and 4.7 dealt; of two (4 MB): 2.1 and
 * 5.5 by columns, 1.6 and 5.7 dealt. */
#ifndef CTOOLS_VCE_COLUMN_BYTES
#define CTOOLS_VCE_COLUMN_BYTES ((size_t)2 << 20)
#endif
/* Bytes of rows and sums that a pass over the unsorted rows may hold: this,
 * or half the memory of the regressors if that is more. Shuffled clusters of
 * two rows: 1.6 and 5.7 ms; one pass that holds everything takes 1.7 and 4.8,
 * and 16 MB (or the half) 2.0 and 6.1. */
#ifndef CTOOLS_VCE_PASS_BYTES
#define CTOOLS_VCE_PASS_BYTES ((size_t)64 << 20)
#endif

/* Pieces of the rows, and of the meat, per thread, claimed one at a time: the
 * threads of a CPU with two kinds of cores do not finish equal shares
 * together. Of the meat only two, since each piece reads all the sums. */
#define VCE_ROW_PARTS 4
#define VCE_MEAT_PARTS 2

#ifdef _OPENMP
#define VCE_TEAM() omp_get_num_threads()
#define VCE_MAX_THREADS() omp_get_max_threads()
#else
#define VCE_TEAM() 1
#define VCE_MAX_THREADS() 1
#endif

/* The meat is summed in tiles of elements (j .. j + rows - 1, k .. k + w - 1),
 * each element in a register: one sum waits for its last addition at every
 * cluster, and the others of the tile fill that wait. x87, where long double
 * is wider than double, has eight registers in all, so one row of four there. */
#define VCE_TILE_ROWS (sizeof(long double) == sizeof(double) ? 2 : 1)
#define VCE_TILE_WIDTH (sizeof(long double) == sizeof(double) ? 8 : 4)
typedef struct {
    ST_int j, k, rows, w;
} vce_tile;

/* The cluster sums of a stretch of clusters: element k of cluster c at
 * at[c * cs + k * ks]. ks is 1 (the K sums of a cluster side by side) or cs
 * is (the sums of a column side by side). */
typedef struct {
    const long double *at;
    size_t cs, ks;
} vce_sums;

static CTOOLS_INLINE void vce_tile_add_sized(long double *out, const long double *restrict sj,
                                             const long double *restrict sk, ST_int n, ST_int K,
                                             const size_t cs, const size_t ks, const int rows,
                                             const int w)
{
    long double acc[2][8];
    for (int i = 0; i < rows; i++)
        for (int q = 0; q < w; q++) acc[i][q] = out[(size_t)i * K + q];
    for (ST_int c = 0; c < n; c++, sj += cs, sk += cs)
        for (int i = 0; i < rows; i++) {
            const long double v = sj[(size_t)i * ks];
            for (int q = 0; q < w; q++) acc[i][q] += v * sk[(size_t)q * ks];
        }
    for (int i = 0; i < rows; i++)
        for (int q = 0; q < w; q++) out[(size_t)i * K + q] = acc[i][q];
}

/* The tile's elements += the sum over clusters c0 .. c0 + n - 1 of s_c s_c',
 * every element its own sum over the clusters in order, as when the outer
 * products are added one cluster after another */
static void vce_tile_add(long double *meat, vce_sums s, ST_int c0, ST_int n, ST_int K, vce_tile t)
{
    long double *out = meat + (size_t)t.j * K + t.k;
    const long double *sj = s.at + (size_t)c0 * s.cs + (size_t)t.j * s.ks;
    const long double *sk = s.at + (size_t)c0 * s.cs + (size_t)t.k * s.ks;
#define VCE_TILE_CASE(width)                                                                      \
    case width:                                                                                   \
        if (s.ks == 1 && t.rows == 2) vce_tile_add_sized(out, sj, sk, n, K, s.cs, 1, 2, width);   \
        else if (s.ks == 1) vce_tile_add_sized(out, sj, sk, n, K, s.cs, 1, 1, width);             \
        else if (t.rows == 2) vce_tile_add_sized(out, sj, sk, n, K, 1, s.ks, 2, width);           \
        else vce_tile_add_sized(out, sj, sk, n, K, 1, s.ks, 1, width);                            \
        break
    switch (t.w) {
    VCE_TILE_CASE(1);
    VCE_TILE_CASE(2);
    VCE_TILE_CASE(3);
    VCE_TILE_CASE(4);
    VCE_TILE_CASE(5);
    VCE_TILE_CASE(6);
    VCE_TILE_CASE(7);
    VCE_TILE_CASE(8);
    }
#undef VCE_TILE_CASE
}

/* The tiles that cover the upper triangle (with two rows, also the element
 * below the diagonal between them); NULL only counts them */
static ST_int vce_tiles(ST_int K, vce_tile *tile)
{
    const ST_int width = (ST_int)VCE_TILE_WIDTH;
    ST_int n = 0;
    for (ST_int j = 0; j < K;) {
        const ST_int rows = K - j < (ST_int)VCE_TILE_ROWS ? 1 : (ST_int)VCE_TILE_ROWS;
        for (ST_int k = j; k < K; k += width, n++)
            if (tile) tile[n] = (vce_tile){j, k, rows, K - k < width ? K - k : width};
        j += rows;
    }
    return n;
}

/* meat += the outer products of n clusters, called by every thread of a team:
 * the tiles are claimed a few at a time, for all the clusters, a cache-sized
 * stretch of them after another. One thread adds a tile, and the barrier at
 * the end comes before the next clusters, so each element stays one sum over
 * the clusters in order, whatever the number of threads. */
static void vce_meat_add_all(long double *meat, vce_sums sums, ST_int n, ST_int K,
                             const vce_tile *tile, ST_int tiles, int team)
{
    ST_int stretch = (ST_int)(((size_t)32 << 10) / ((size_t)K * sizeof(long double)));
    if (stretch < 16) stretch = 16;
    const int tasks = tiles < VCE_MEAT_PARTS * team ? (int)tiles : VCE_MEAT_PARTS * team;
    int task;
    #pragma omp for schedule(dynamic, 1)
    for (task = 0; task < tasks; task++) {
        const ST_int t0 = (ST_int)((long long)tiles * task / tasks);
        const ST_int t1 = (ST_int)((long long)tiles * (task + 1) / tasks);
        for (ST_int c = 0; c < n;) {
            const ST_int m = n - c < stretch ? n - c : stretch;
            for (ST_int t = t0; t < t1; t++)
                vce_tile_add(meat, sums, c, m, K, tile[t]);
            c += m;
        }
    }
}

/* sums[c * K] = column col's sum over rows first[c] .. first[c + 1] - 1 */
static CTOOLS_INLINE void vce_runs_column(long double *sums, const ST_int *first, int n, ST_int K,
                                          const ST_double *e_w, const vce_column col,
                                          const int kind)
{
    for (int c = 0; c < n; c++) {
        long double acc = 0.0L;
        for (ST_int r = first[c]; r < first[c + 1]; r++) acc += vce_product(e_w, col, kind, r);
        sums[(size_t)c * K] = acc;
    }
}

/* The sums of the clusters of rows r0 .. r1-1 (whole runs of rows, the
 * clusters' numbers rising by one from run to run), K for each from sums on:
 * a few clusters at a time, one column after another */
static void vce_runs_sums(const ctools_vce_data *d, const ST_double *shift, const ST_int *ids,
                          ST_int r0, ST_int r1, const ST_double *e_w, long double *sums)
{
    enum { RUNS = 128 };
    ST_int first[RUNS + 1];
    const ST_int K = d->K;
    for (ST_int r = r0; r < r1;) {
        int n = 0;
        while (n < RUNS && r < r1) {
            const ST_int id = ids[r];
            first[n++] = r;
            do r++; while (r < r1 && ids[r] == id);
        }
        first[n] = r;
        for (ST_int k = 0; k < K; k++) {
            const vce_column col = vce_column_of(d, shift, k);
            if (col.kind == VCE_ONE)
                vce_runs_column(sums + k, first, n, K, e_w, col, VCE_ONE);
            else if (col.kind == VCE_SHIFTED)
                vce_runs_column(sums + k, first, n, K, e_w, col, VCE_SHIFTED);
            else
                vce_runs_column(sums + k, first, n, K, e_w, col, VCE_PLAIN);
        }
        sums += (size_t)n * K;
    }
}

/* The first of rows lo .. N whose id (ascending along the rows) is id or more */
static ST_int vce_row_of(const ST_int *ids, ST_int N, ST_int lo, ST_int id)
{
    ST_int hi = N;
    while (lo < hi) {
        const ST_int mid = lo + (hi - lo) / 2;
        if (ids[mid] < id) lo = mid + 1;
        else hi = mid;
    }
    return lo;
}

/* The clustered meat (upper triangle) for rows grouped by cluster, the
 * clusters numbered base, base + 1, ... along the rows. The clusters are
 * taken in blocks: the threads form the sums of a block's clusters, a stretch
 * of rows at a time, then add the outer products. Returns 0 or 920. */
static ST_retcode vce_cluster_meat_grouped(const ctools_vce_data *d, const ST_double *shift,
                                           const ST_int *ids, ST_int base, ST_int num_clusters,
                                           const ST_double *e_w, long double *meat)
{
    const ST_int N = d->N, K = d->K, tiles = vce_tiles(K, NULL);
    size_t block = CTOOLS_VCE_BLOCK_SUMS / (size_t)K;
    if (block < 1) block = 1;
    if (block > (size_t)num_clusters) block = (size_t)num_clusters;
    vce_tile *tile = (vce_tile *)malloc((size_t)tiles * sizeof(vce_tile));
    long double *sums = (long double *)malloc(block * (size_t)K * sizeof(long double));
    if (!tile || !sums) {
        free(tile);
        free(sums);
        return 920;
    }
    vce_tiles(K, tile);
    #pragma omp parallel if((size_t)N * (size_t)K > 100000)
    {
        const int team = VCE_TEAM();
        const int parts = VCE_ROW_PARTS * team;
        for (size_t at = 0; at < (size_t)num_clusters; at += block) {
            const ST_int c0 = base + (ST_int)at;
            const ST_int n = (size_t)num_clusters - at < block ? num_clusters - (ST_int)at : (ST_int)block;
            const ST_int r0 = vce_row_of(ids, N, 0, c0), r1 = vce_row_of(ids, N, r0, c0 + n);
            int part;
            #pragma omp for schedule(dynamic, 1)
            for (part = 0; part < parts; part++) {
                /* from the first run that starts in the part to the next part's */
                ST_int s0 = r0 + (ST_int)((long long)(r1 - r0) * part / parts);
                ST_int s1 = r0 + (ST_int)((long long)(r1 - r0) * (part + 1) / parts);
                if (s0 > r0 && s0 < r1 && ids[s0] == ids[s0 - 1]) s0 = vce_row_of(ids, r1, s0, ids[s0] + 1);
                if (s1 > r0 && s1 < r1 && ids[s1] == ids[s1 - 1]) s1 = vce_row_of(ids, r1, s1, ids[s1] + 1);
                if (s0 < s1) vce_runs_sums(d, shift, ids, s0, s1, e_w, sums + (size_t)(ids[s0] - c0) * K);
            }
            vce_meat_add_all(meat, (vce_sums){sums, (size_t)K, 1}, n, K, tile, tiles, team);
        }
    }
    free(tile);
    free(sums);
    return 0;
}

/* The clustered meat (upper triangle) with all the sums at once: a column's
 * pass over the rows adds every row to its cluster's sum, the columns in
 * parallel. Returns 0 or 920. */
static ST_retcode vce_cluster_meat_columns(const ctools_vce_data *d, const ST_double *shift,
                                           const ST_int *ids, ST_int base, ST_int num_clusters,
                                           const ST_double *e_w, long double *meat)
{
    const ST_int N = d->N, K = d->K, tiles = vce_tiles(K, NULL);
    const size_t G = (size_t)num_clusters;
    vce_tile *tile = (vce_tile *)malloc((size_t)tiles * sizeof(vce_tile));
    long double *sums = (long double *)malloc(G * (size_t)K * sizeof(long double));
    ST_int k;
    if (!tile || !sums) {
        free(tile);
        free(sums);
        return 920;
    }
    vce_tiles(K, tile);
    #pragma omp parallel for schedule(static) if(K > 1 && (size_t)N * (size_t)K > 100000)
    for (k = 0; k < K; k++)
        vce_sums_by_cluster(sums + (size_t)k * G, num_clusters, ids, base, e_w,
                            vce_column_of(d, shift, k), N);
    #pragma omp parallel if(G * (size_t)K * (size_t)K > 400000)
    {
        const int team = VCE_TEAM();
        vce_meat_add_all(meat, (vce_sums){sums, 1, G}, num_clusters, K, tile, tiles, team);
    }
    free(tile);
    free(sums);
    return 0;
}

/* The records of rows i0 .. i1-1 whose cluster is in buckets b0 .. b1-1,
 * each to the next free place at[b] of its bucket: the cluster (relative to
 * base), the weighted residual, and the regressors (not the constant that
 * shift stands for) */
static void vce_deal_rows(const ctools_vce_data *d, const ST_double *shift, const ST_int *ids,
                          ST_int base, int bits, ST_int b0, ST_int b1, const ST_double *e_w,
                          ST_int i0, ST_int i1, ST_double *restrict recs, size_t width, size_t *at)
{
    enum { ROWS = 512 };
    ST_int pick[ROWS];
    const ST_int N = d->N, stored = shift ? d->K - 1 : d->K;
    for (ST_int r0 = i0; r0 < i1;) {
        const ST_int r1 = i1 - r0 < ROWS ? i1 : r0 + ROWS;
        int n = 0;
        for (ST_int r = r0; r < r1; r++) {
            const ST_int b = (ids[r] - base) >> bits;
            pick[n] = r;
            n += (b >= b0) & (b < b1);
        }
        for (int q = 0; q < n; q++) {
            const ST_int r = pick[q], c = ids[r] - base;
            ST_double *restrict to = recs + at[c >> bits]++ * width;
            const ST_double *x = d->X_eff + r;
            to[0] = (ST_double)c;
            to[1] = e_w[r];
            if (shift)
                for (ST_int k = 0; k < stored; k++, x += N) to[2 + k] = *x + shift[k];
            else
                for (ST_int k = 0; k < stored; k++, x += N) to[2 + k] = *x;
        }
        r0 = r1;
    }
}

/* Adds n records to the sums of their clusters, K at sums[(c - c0) * K] */
static void vce_add_records(long double *restrict sums, ST_int c0, const ST_double *restrict rec,
                            size_t n, ST_int K, ST_int stored)
{
    for (size_t r = 0; r < n; r++, rec += stored + 2) {
        long double *restrict s = sums + (size_t)((ST_int)rec[0] - c0) * K;
        const long double e = (long double)rec[1];
        for (ST_int k = 0; k < stored; k++) s[k] += e * (long double)rec[2 + k];
        if (stored < K) s[stored] += e;
    }
}

/* The clustered meat (upper triangle) for rows in any order. The clusters are
 * cut into buckets of consecutive numbers whose sums fit in the nearest
 * caches. The threads first deal the rows, with their regressors, to the
 * buckets, every bucket's in row order; then add each bucket's rows to the
 * sums of its clusters; then the outer products, some elements of the meat
 * each. So memory is read and written in order, not one far row after
 * another. Passes over consecutive buckets keep the scratch within
 * CTOOLS_VCE_PASS_BYTES or half the memory of the regressors (more only when
 * one bucket's rows take more). Returns 0 or 920. */
static ST_retcode vce_cluster_meat_dealt(const ctools_vce_data *d, const ST_double *shift,
                                         const ST_int *cluster_ids, ST_int base,
                                         ST_int num_clusters, const ST_double *e_w,
                                         long double *meat)
{
    const ST_int N = d->N, K = d->K, stored = shift ? K - 1 : K;
    const size_t width = (size_t)stored + 2;
    const ST_int tiles = vce_tiles(K, NULL);
    int bits = 0;
    while (((size_t)2 << bits) * (size_t)K * sizeof(long double) <= CTOOLS_VCE_BUCKET_BYTES &&
           bits < 30)
        bits++;
    const ST_int buckets = ((num_clusters - 1) >> bits) + 1;
    const int threads = (size_t)N * (size_t)K > 100000 ? VCE_MAX_THREADS() : 1;
    const int parts = VCE_ROW_PARTS * threads;
    /* where each part of the rows writes in each bucket, then where the buckets start */
    size_t *at = (size_t *)calloc((size_t)parts * (size_t)buckets, sizeof(size_t));
    size_t *start = (size_t *)malloc(((size_t)buckets + 1) * sizeof(size_t));
    ST_int *pass = (ST_int *)malloc(((size_t)buckets + 1) * sizeof(ST_int));
    vce_tile *tile = (vce_tile *)malloc((size_t)tiles * sizeof(vce_tile));
    ST_double *recs = NULL;
    long double *sums = NULL;
    ST_retcode rc = (at && start && pass && tile) ? 0 : 920;
    if (!rc) {
        ST_int passes = 0;
        vce_tiles(K, tile);
        #pragma omp parallel num_threads(threads)
        {
            const int team = VCE_TEAM();
            int part;
            #pragma omp for schedule(dynamic, 1)
            for (part = 0; part < parts; part++) {
                const ST_int i1 = (ST_int)((long long)N * (part + 1) / parts);
                size_t *mine = at + (size_t)part * (size_t)buckets;
                for (ST_int r = (ST_int)((long long)N * part / parts); r < i1; r++)
                    mine[(cluster_ids[r] - base) >> bits]++;
            }
            #pragma omp single
            {
                /* the passes, and every bucket's and thread's place in them */
                size_t budget = (size_t)N * (size_t)K * sizeof(ST_double) / 2;
                if (budget < CTOOLS_VCE_PASS_BYTES) budget = CTOOLS_VCE_PASS_BYTES;
                const size_t bucket_bytes = ((size_t)K << bits) * sizeof(long double);
                size_t rows = 0, most_rows = 0, bytes = 0;
                ST_int most_buckets = 0;
                for (ST_int b = 0; b < buckets; b++) {
                    size_t in_b = 0;
                    for (int t = 0; t < parts; t++) in_b += at[(size_t)t * (size_t)buckets + b];
                    const size_t need = in_b * width * sizeof(ST_double) + bucket_bytes;
                    if (b == 0 || bytes + need > budget) {
                        pass[passes++] = b;
                        rows = bytes = 0;
                    }
                    bytes += need;
                    start[b] = rows;
                    for (int t = 0; t < parts; t++) {
                        size_t *cell = &at[(size_t)t * (size_t)buckets + b];
                        const size_t m = *cell;
                        *cell = rows;
                        rows += m;
                    }
                    if (rows > most_rows) most_rows = rows;
                    if (b + 1 - pass[passes - 1] > most_buckets) most_buckets = b + 1 - pass[passes - 1];
                }
                pass[passes] = buckets;
                recs = (ST_double *)malloc((most_rows ? most_rows : 1) * width * sizeof(ST_double));
                sums = (long double *)malloc((size_t)most_buckets * bucket_bytes);
                if (!recs || !sums) rc = 920;
            }
            for (ST_int p = 0; p < passes && !rc; p++) {
                const ST_int b0 = pass[p], b1 = pass[p + 1], c0 = b0 << bits;
                const ST_int c1 = b1 == buckets ? num_clusters : b1 << bits;
                ST_int b;
                #pragma omp for schedule(dynamic, 1)
                for (part = 0; part < parts; part++)
                    vce_deal_rows(d, shift, cluster_ids, base, bits, b0, b1, e_w,
                                  (ST_int)((long long)N * part / parts),
                                  (ST_int)((long long)N * (part + 1) / parts), recs, width,
                                  at + (size_t)part * (size_t)buckets);
                #pragma omp for schedule(dynamic, 1)
                for (b = b0; b < b1; b++) {
                    const ST_int g0 = b << bits;
                    const ST_int g1 = b + 1 == buckets ? num_clusters : (b + 1) << bits;
                    /* the last part's rows end where the bucket does */
                    const size_t end = at[(size_t)(parts - 1) * (size_t)buckets + b];
                    long double *s = sums + (size_t)(g0 - c0) * K;
                    for (size_t q = 0; q < (size_t)(g1 - g0) * K; q++) s[q] = 0.0L;
                    vce_add_records(s, g0, recs + start[b] * width, end - start[b], K, stored);
                }
                vce_meat_add_all(meat, (vce_sums){sums, (size_t)K, 1}, c1 - c0, K, tile, tiles, team);
            }
        }
    }
    free(at);
    free(start);
    free(pass);
    free(tile);
    free(recs);
    free(sums);
    return rc;
}

/* Rows r0 .. r1-1 (r0 > 0): the runs of rows that start there, *bad set for a
 * number outside base .. base + num_clusters - 1, *grouped cleared unless each
 * number is the previous row's or one more */
static ST_int vce_scan_ids(const ST_int *restrict ids, ST_int base, ST_int num_clusters, ST_int r0,
                           ST_int r1, int *bad, int *grouped)
{
    int out = 0, steps = 1;
    ST_int runs = 0;
    for (ST_int r = r0; r < r1; r++) {
        const unsigned int id = (unsigned int)ids[r] - (unsigned int)base;
        const unsigned int step = (unsigned int)ids[r] - (unsigned int)ids[r - 1];
        out |= id >= (unsigned int)num_clusters;
        steps &= step <= 1u;
        runs += step != 0u;
    }
    *bad |= out;
    *grouped &= steps;
    return runs;
}

/*
 * Compute clustered sandwich VCE.
 */
ST_retcode ctools_vce_cluster(const ctools_vce_data *d,
                        const ST_int *cluster_ids, ST_int num_clusters,
                        ST_double dof_adj, ST_double *V)
{
    return ctools_vce_cluster_shifted(d, NULL, cluster_ids, 0, num_clusters, dof_adj, V);
}

ST_retcode ctools_vce_cluster_shifted(const ctools_vce_data *d, const ST_double *shift,
                        const ST_int *cluster_ids, ST_int base, ST_int num_clusters,
                        ST_double dof_adj, ST_double *V)
{
    ST_int idx;
    ST_int N = d->N;
    ST_int K = d->K;

    if (N < 1 || K < 1 || !isfinite(dof_adj) || dof_adj <= 0)
        return 498;

    if (!cluster_ids || num_clusters <= 1) return 498;
    /* Rows grouped by cluster, the clusters numbered 0, 1, 2, ... along the
     * rows (each id the previous row's or one more, from the first to the
     * last): every cluster one run of rows, as in a panel sorted by its unit */
    int bad = (cluster_ids[0] < base) | (cluster_ids[0] - base >= num_clusters);
    int grouped = cluster_ids[0] == base && cluster_ids[N - 1] == base + num_clusters - 1;
    ST_int runs = 1;
    {
        enum { ROWS = 65536 };
        const ST_int pieces = (N - 1) / ROWS + 1;
        ST_int p;
        #pragma omp parallel for schedule(static) reduction(| : bad) reduction(& : grouped)      \
            reduction(+ : runs) if(N > 200000)
        for (p = 0; p < pieces; p++) {
            const ST_int r1 = p + 1 == pieces ? N : (p + 1) * ROWS;
            runs += vce_scan_ids(cluster_ids, base, num_clusters, p ? p * ROWS : 1, r1, &bad, &grouped);
        }
    }
    if (bad) return 498;
    /* The column passes, one thread per regressor, when all the sums fit and
     * a row finds its cluster's sum in the cache: few clusters, or long runs
     * of rows of one cluster */
    const int threads = VCE_MAX_THREADS();
    const int by_column =
        (size_t)num_clusters <= CTOOLS_VCE_CLUSTER_SUMS / (size_t)K &&
        ((size_t)num_clusters * sizeof(long double) <= CTOOLS_VCE_COLUMN_BYTES ||
         (num_clusters <= N / 4 && runs <= N / 4));

    /* Normalize weights for aweight/pweight (OLS convention): w * scale,
     * rounded to a double, formed where it is used */
    const int w_norm = d->normalize_weights && d->weights != NULL &&
                       (d->weight_type == 1 || d->weight_type == 3);
    ST_double scale = 1.0;
    if (w_norm && d->normalize_weights != 2) {
        ST_double sum_w = 0.0;
        for (idx = 0; idx < N; idx++) sum_w += d->weights[idx];
        if (!isfinite(sum_w) || sum_w <= 0) return 498;
        scale = (ST_double)N / sum_w;
    }

    /* Allocate high-precision buffers */
    long double *meat = (long double *)calloc((size_t)K * K, sizeof(long double));
    long double *temp = (long double *)malloc((size_t)K * K * sizeof(long double));
    /* Weighted residual of every observation (the residual itself without
     * weights: then no copy is made) */
    ST_double *e_w_buf = d->weights ? (ST_double *)malloc((size_t)N * sizeof(ST_double)) : NULL;

    if (!meat || !temp || (d->weights && !e_w_buf)) {
        free(meat);
        free(temp);
        free(e_w_buf);
        return 920;
    }
    /* one value per row, rows in parallel */
    if (d->weights) {
        #pragma omp parallel for schedule(static) if(N > 200000)
        for (idx = 0; idx < N; idx++) {
            if (d->weight_type == 2) {
                e_w_buf[idx] = d->resid[idx] * d->weights[idx];
            } else if (w_norm) {
                const ST_double wn = d->weights[idx] * scale;
                e_w_buf[idx] = d->resid[idx] * wn;
            } else {
                e_w_buf[idx] = d->resid[idx] * d->weights[idx];
            }
        }
    }
    const ST_double *e_w = d->weights ? e_w_buf : d->resid;

    /* e'X of every cluster: each element sums its cluster's observations in
     * row order, and the outer products enter the meat in cluster order, by
     * whichever of three routes is fastest. All give the same bits. */
    ST_retcode meat_rc;
    if (grouped && num_clusters >= (K < threads ? K : threads))
        meat_rc = vce_cluster_meat_grouped(d, shift, cluster_ids, base, num_clusters, e_w, meat);
    else if (by_column)
        meat_rc = vce_cluster_meat_columns(d, shift, cluster_ids, base, num_clusters, e_w, meat);
    else
        meat_rc = vce_cluster_meat_dealt(d, shift, cluster_ids, base, num_clusters, e_w, meat);
    free(e_w_buf);
    if (meat_rc) {
        free(meat);
        free(temp);
        return meat_rc;
    }

    /* Mirror upper triangle to lower */
    for (ST_int jj = 0; jj < K; jj++) {
        for (ST_int kk = jj + 1; kk < K; kk++) {
            meat[(size_t)kk * K + jj] = meat[(size_t)jj * K + kk];
        }
    }

    /* High-precision V = D * meat * D * dof_adj (column-major). */
    for (ST_int jj = 0; jj < K; jj++) {
        for (ST_int ii = 0; ii < K; ii++) {
            long double acc = 0.0L;
            for (ST_int kk = 0; kk < K; kk++) {
                acc += (long double)d->D[(size_t)kk * K + ii] * meat[(size_t)jj * K + kk];
            }
            temp[(size_t)jj * K + ii] = acc;
        }
    }
    for (ST_int jj = 0; jj < K; jj++) {
        for (ST_int ii = 0; ii < K; ii++) {
            long double acc = 0.0L;
            for (ST_int kk = 0; kk < K; kk++) {
                acc += temp[(size_t)kk * K + ii] * (long double)d->D[(size_t)jj * K + kk];
            }
            ST_double value = (ST_double)(acc * (long double)dof_adj);
            if (!isfinite(value)) { free(meat); free(temp); return 498; }
            meat[(size_t)jj * K + ii] = value;
        }
    }

    for (size_t entry = 0; entry < (size_t)K * K; entry++) V[entry] = (ST_double)meat[entry];
    free(meat);
    free(temp);
    return 0;
}

/* ============================================================================
 * Symmetric eigenproblem
 * ============================================================================ */

/* Order from which the reduction's row loops run in parallel, and rows of
 * eigenvectors times rotations from which those do */
#define CTOOLS_EIGEN_PARALLEL 256
#define CTOOLS_EIGEN_ROTATIONS 500000.0
/* Plane rotations kept before they are applied, and columns of the
 * eigenvectors a pass over them takes */
#define CTOOLS_EIGEN_BATCH 16384
#define CTOOLS_EIGEN_COLUMNS 128

/* x'y in eight interleaved sums: a fixed order that vectorizes */
static ST_double eigen_dot(const ST_double *x, const ST_double *y, ST_int n)
{
    ST_double s[8] = {0.0};
    ST_int i = 0;
    for (; i + 8 <= n; i += 8)
        for (int l = 0; l < 8; l++) s[l] += x[i + l] * y[i + l];
    ST_double t = 0.0;
    for (; i < n; i++) t += x[i] * y[i];
    for (int l = 0; l < 8; l++) t += s[l];
    return t;
}

typedef struct { ST_int row; ST_double c, s; } eigen_rotation;

/* The rotations in order, each on rows row and row + 1 of U (n x n) */
static void eigen_rotate(ST_double *U, ST_int n, const eigen_rotation *rot, ST_int count)
{
    const ST_int blocks = (n + CTOOLS_EIGEN_COLUMNS - 1) / CTOOLS_EIGEN_COLUMNS;
    ST_int b;
    #pragma omp parallel for schedule(static) if(blocks > 1 && (double)count * n > CTOOLS_EIGEN_ROTATIONS)
    for (b = 0; b < blocks; b++) {
        const ST_int lo = b * CTOOLS_EIGEN_COLUMNS;
        const ST_int len = n - lo < CTOOLS_EIGEN_COLUMNS ? n - lo : CTOOLS_EIGEN_COLUMNS;
        for (ST_int r = 0; r < count; r++) {
            ST_double *restrict x = U + (size_t)rot[r].row * n + lo;
            ST_double *restrict y = x + n;
            const ST_double c = rot[r].c, s = rot[r].s;
            for (ST_int k = 0; k < len; k++) {
                const ST_double h = y[k];
                y[k] = s * x[k] + c * h;
                x[k] = c * x[k] - s * h;
            }
        }
    }
}

ST_retcode ctools_sym_eigen(const ST_double *A, ST_int n, ST_double *lambda, ST_double *U)
{
    if (n <= 0) return 0;
    const size_t nn = (size_t)n * n;
    for (size_t i = 0; i < nn; i++)
        if (!isfinite(A[i])) return 430;
    ST_double *a = (ST_double *)malloc(nn * sizeof(*a));
    ST_double *e = (ST_double *)calloc((size_t)n + 1, sizeof(*e));
    ST_double *tau = (ST_double *)calloc((size_t)n, sizeof(*tau));
    ST_double *p = (ST_double *)malloc((size_t)n * sizeof(*p));
    eigen_rotation *rot = (eigen_rotation *)malloc((CTOOLS_EIGEN_BATCH + (size_t)n) * sizeof(*rot));
    ST_double *const d = lambda;
    ST_retcode rc = (a && e && tau && p && rot) ? 0 : 920;
    if (rc) goto done;
    memcpy(a, A, nn * sizeof(*a));

    /* Tridiagonal T = Q'AQ, Q = H_0 H_1 ...: H_k = I - tau_k v v' with v in
     * a's row k from column k + 1 (v's first element 1) */
    for (ST_int k = 0; k + 2 < n; k++) {
        ST_double *v = a + (size_t)k * n + k + 1;
        const ST_int len = n - k - 1;
        const ST_double alpha = v[0], tail = eigen_dot(v + 1, v + 1, len - 1);
        e[k] = alpha;
        if (tail == 0.0) continue;
        const ST_double norm = sqrt(alpha * alpha + tail), beta = alpha > 0 ? -norm : norm;
        tau[k] = (beta - alpha) / beta;
        for (ST_int j = 1; j < len; j++) v[j] /= alpha - beta;
        v[0] = 1.0;
        e[k] = beta;
        ST_int i;
        #pragma omp parallel for schedule(static) if(len > CTOOLS_EIGEN_PARALLEL)
        for (i = 0; i < len; i++)
            p[i] = tau[k] * eigen_dot(a + (size_t)(k + 1 + i) * n + k + 1, v, len);
        const ST_double half = 0.5 * tau[k] * eigen_dot(p, v, len);
        for (ST_int j = 0; j < len; j++) p[j] -= half * v[j];
        #pragma omp parallel for schedule(static) if(len > CTOOLS_EIGEN_PARALLEL)
        for (i = 0; i < len; i++) {
            ST_double *restrict row = a + (size_t)(k + 1 + i) * n + k + 1;
            const ST_double vi = v[i], pi = p[i];
            for (ST_int j = 0; j < len; j++) row[j] -= vi * p[j] + pi * v[j];
        }
    }
    for (ST_int i = 0; i < n; i++) d[i] = a[(size_t)i * n + i];
    if (n > 1) e[n - 2] = a[(size_t)(n - 2) * n + n - 1];

    /* U = Q', from the last reflection to the first */
    memset(U, 0, nn * sizeof(*U));
    for (ST_int i = 0; i < n; i++) U[(size_t)i * n + i] = 1.0;
    for (ST_int k = n - 3; k >= 0; k--) {
        if (tau[k] == 0.0) continue;
        const ST_double *v = a + (size_t)k * n + k + 1;
        const ST_int len = n - k - 1;
        ST_int i;
        #pragma omp parallel for schedule(static) if(len > CTOOLS_EIGEN_PARALLEL)
        for (i = k + 1; i < n; i++) {
            ST_double *restrict row = U + (size_t)i * n + k + 1;
            const ST_double t = tau[k] * eigen_dot(row, v, len);
            for (ST_int j = 0; j < len; j++) row[j] -= t * v[j];
        }
    }

    /* Implicit QL on (d, e), as EISPACK's tql2; its rotations of the
     * eigenvectors are kept and applied in batches */
    ST_int kept = 0;
    ST_double shift = 0.0, scale = 0.0;
    for (ST_int l = 0; l < n && !rc; l++) {
        const ST_double here = fabs(d[l]) + fabs(e[l]);
        if (here > scale) scale = here;
        ST_int m = l;
        while (m < n - 1 && fabs(e[m]) > 2.220446049250313e-16 * scale) m++;
        for (int iter = 0; m > l; iter++) {
            if (iter == 100) { rc = 430; break; }
            ST_double g = d[l], q = (d[l + 1] - g) / (2.0 * e[l]), r = hypot(q, 1.0);
            if (q < 0) r = -r;
            d[l] = e[l] / (q + r);
            d[l + 1] = e[l] * (q + r);
            const ST_double dl1 = d[l + 1], h = g - d[l];
            for (ST_int i = l + 2; i < n; i++) d[i] -= h;
            shift += h;
            q = d[m];
            ST_double c = 1.0, c2 = 1.0, c3 = 1.0, s = 0.0, s2 = 0.0;
            const ST_double el1 = e[l + 1];
            for (ST_int i = m - 1; i >= l; i--) {
                c3 = c2;
                c2 = c;
                s2 = s;
                g = c * e[i];
                const ST_double w = c * q;
                r = hypot(q, e[i]);
                e[i + 1] = s * r;
                s = e[i] / r;
                c = q / r;
                q = c * d[i] - s * g;
                d[i + 1] = w + s * (c * g + s * d[i]);
                rot[kept++] = (eigen_rotation){i, c, s};
            }
            q = -s * s2 * c3 * el1 * e[l] / dl1;
            e[l] = s * q;
            d[l] = c * q;
            if (kept >= CTOOLS_EIGEN_BATCH) {
                eigen_rotate(U, n, rot, kept);
                kept = 0;
            }
            if (!(fabs(e[l]) > 2.220446049250313e-16 * scale)) break;
        }
        d[l] += shift;
        e[l] = 0.0;
    }
    if (!rc) eigen_rotate(U, n, rot, kept);
done:
    free(a);
    free(e);
    free(tau);
    free(p);
    free(rot);
    return rc;
}
