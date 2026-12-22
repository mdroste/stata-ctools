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
 * Sort observations by cluster_id using counting sort.
 * cluster_ids are contiguous from base (0 or 1).
 * O(N + num_clusters) time.
 */
static int vce_sort_by_cluster(const ST_int *cluster_ids, ST_int base, ST_int N,
                               ST_int num_clusters, ST_int *sort_perm, ST_int *boundaries)
{
    ST_int i;

    if (N <= 0 || !cluster_ids || !sort_perm || !boundaries || num_clusters <= 0) {
        return -1;
    }

    /* Count observations per cluster */
    ST_int *counts = (ST_int *)calloc(num_clusters, sizeof(ST_int));
    if (!counts) return -1;

    for (i = 0; i < N; i++) {
        ST_int c = cluster_ids[i] - base;
        if (c < 0 || c >= num_clusters) { free(counts); return -1; }
        counts[c]++;
    }

    /* Compute prefix sums to get starting positions */
    boundaries[0] = 0;
    for (ST_int c = 0; c < num_clusters; c++) {
        boundaries[c + 1] = boundaries[c] + counts[c];
    }

    /* Reset counts to use as insertion pointers */
    memset(counts, 0, num_clusters * sizeof(ST_int));

    /* Fill sort_perm */
    for (i = 0; i < N; i++) {
        ST_int c = cluster_ids[i] - base;
        ST_int pos = boundaries[c] + counts[c];
        sort_perm[pos] = i;
        counts[c]++;
    }

    free(counts);
    return 0;
}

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

/* acc plus the products of rows r0 .. r1-1, or of perm[r0 .. r1-1] */
static CTOOLS_INLINE long double vce_rows_sum(long double acc, const ST_double *e_w,
                                              const vce_column c, const int kind,
                                              const ST_int *perm, ST_int r0, ST_int r1)
{
    for (ST_int r = r0; r < r1; r++)
        acc += vce_product(e_w, c, kind, perm ? perm[r] : r);
    return acc;
}

static long double vce_sum(long double acc, const ST_double *e_w, const vce_column c,
                           const ST_int *perm, ST_int r0, ST_int r1)
{
    if (c.kind == VCE_ONE) return vce_rows_sum(acc, e_w, c, VCE_ONE, perm, r0, r1);
    if (c.kind == VCE_SHIFTED) return vce_rows_sum(acc, e_w, c, VCE_SHIFTED, perm, r0, r1);
    return vce_rows_sum(acc, e_w, c, VCE_PLAIN, perm, r0, r1);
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

/* Cluster sums (long doubles) the clustered VCE may hold at once: within
 * this, and with at most a quarter as many clusters as rows, every cluster's
 * e'X is formed in one pass per regressor over the rows; otherwise the
 * observations are sorted by cluster and the clusters taken in blocks */
#ifndef CTOOLS_VCE_CLUSTER_SUMS
#define CTOOLS_VCE_CLUSTER_SUMS ((size_t)16 << 20)
#endif

/* meat (upper triangle) += the sum over n clusters of s_c s_c', element k of
 * cluster c's e'X at sums[c * cs + k * ks]. Every element of the meat is its
 * own sum over the clusters in order, as when the outer products are added
 * one cluster after another, so the elements are summed side by side, each
 * in a register (a long double kept in memory is stored and reloaded at
 * every cluster). */
static void vce_meat_add_all(long double *meat, const long double *sums, ST_int n, size_t cs,
                             size_t ks, ST_int K)
{
    const int npairs = K * (K + 1) / 2;
    int p;
    #pragma omp parallel for schedule(dynamic, 1) if((size_t)n * (size_t)npairs > 200000)
    for (p = 0; p < npairs; p++) {
        /* pair p is (jj, kk), kk >= jj, the upper triangle row by row */
        ST_int jj = 0, rem = p;
        while (rem >= K - jj) {
            rem -= K - jj;
            jj++;
        }
        const ST_int kk = jj + rem;
        const long double *sj = sums + (size_t)jj * ks, *sk = sums + (size_t)kk * ks;
        long double acc = meat[(size_t)jj * K + kk];
        for (ST_int c = 0; c < n; c++) acc += sj[(size_t)c * cs] * sk[(size_t)c * cs];
        meat[(size_t)jj * K + kk] = acc;
    }
}

/* The clustered meat with the observations sorted by cluster: bounded scratch
 * whatever the number of clusters. Returns 0 or 920. */
static ST_retcode vce_cluster_meat_sorted(const ctools_vce_data *d, const ST_double *shift,
                                          const ST_int *cluster_ids, ST_int base,
                                          ST_int num_clusters, const ST_double *e_w,
                                          long double *meat)
{
    const ST_int N = d->N, K = d->K;
    ST_int idx;
    /* Clusters numbered 0, 1, 2, ... along the rows (each id the previous
     * row's or one more, every id present): the counting sort would leave
     * the rows where they are, and each cluster's rows are the stretch from
     * its first row to the next cluster's */
    int in_order = cluster_ids[0] == base && cluster_ids[N - 1] == base + num_clusters - 1;
    #pragma omp parallel for schedule(static) reduction(& : in_order) if(N > 200000)
    for (idx = 1; idx < N; idx++) {
        const ST_int step = cluster_ids[idx] - cluster_ids[idx - 1];
        in_order &= step == 0 || step == 1;
    }
    ST_int *sort_perm = in_order ? NULL : (ST_int *)malloc((size_t)N * sizeof(ST_int));
    ST_int *boundaries = (ST_int *)malloc(((size_t)num_clusters + 1) * sizeof(ST_int));
    /* Clusters are processed in blocks: the e'X sums of a block are formed
     * in parallel (each sum over its cluster's observations in sorted order),
     * then the outer products are added in cluster order. */
    ST_int block_clusters = 262144 / (K > 0 ? K : 1);
    if (block_clusters < 1) block_clusters = 1;
    if (block_clusters > num_clusters) block_clusters = num_clusters;
    long double *block_sums =
        (long double *)malloc((size_t)block_clusters * (size_t)K * sizeof(long double));

    /* Sort observations by cluster using counting sort */
    if ((!in_order && !sort_perm) || !boundaries || !block_sums ||
        (!in_order &&
         vce_sort_by_cluster(cluster_ids, base, N, num_clusters, sort_perm, boundaries) != 0)) {
        free(sort_perm);
        free(boundaries);
        free(block_sums);
        return 920;
    }
    if (in_order) {
        #pragma omp parallel for schedule(static) if(N > 200000)
        for (idx = 0; idx < N; idx++)
            if (idx == 0 || cluster_ids[idx] != cluster_ids[idx - 1])
                boundaries[cluster_ids[idx] - base] = idx;
        boundaries[num_clusters] = N;
    }

    /* c0 advances to c1, which never passes num_clusters (c0 += block_clusters
     * could overflow int on the last block) */
    for (ST_int c0 = 0, c1; c0 < num_clusters; c0 = c1) {
        c1 = (num_clusters - c0 < block_clusters) ? num_clusters : c0 + block_clusters;
        #ifdef _OPENMP
        const size_t block_obs = (size_t)(boundaries[c1] - boundaries[c0]);
        #endif
        ST_int c;
        #pragma omp parallel for schedule(static) if(block_obs * (size_t)K > 100000)
        for (c = c0; c < c1; c++) {
            for (ST_int k = 0; k < K; k++) {
                block_sums[(size_t)(c - c0) * K + k] =
                    vce_sum(0.0L, e_w, vce_column_of(d, shift, k), sort_perm, boundaries[c],
                            boundaries[c + 1]);
            }
        }

        /* Accumulate outer product ecX * ecX' into meat (upper triangle) */
        vce_meat_add_all(meat, block_sums, c1 - c0, (size_t)K, 1, K);
    }
    free(sort_perm);
    free(boundaries);
    free(block_sums);
    return 0;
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
    ST_int k, idx;
    ST_int N = d->N;
    ST_int K = d->K;

    if (N < 1 || K < 1 || !isfinite(dof_adj) || dof_adj <= 0)
        return 498;

    if (!cluster_ids || num_clusters <= 1) return 498;
    {
        int bad = 0;
        #pragma omp parallel for schedule(static) reduction(| : bad) if(N > 200000)
        for (idx = 0; idx < N; idx++)
            bad |= (cluster_ids[idx] < base) | (cluster_ids[idx] - base >= num_clusters);
        if (bad) return 498;
    }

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
     * row order. When all the sums fit, a regressor's pass over the rows adds
     * every observation to its cluster's sum (the regressors in parallel):
     * the rows are read in order and nothing is sorted. Otherwise the
     * observations are sorted by cluster and the clusters taken in blocks;
     * the sums, and the order in which their outer products enter the meat
     * (cluster order), are the same. */
    ST_retcode meat_rc = 0;
    long double *all_sums = NULL;
    /* The sums fit when there are few of them next to the data: at most a
     * quarter as many clusters as rows (the sums then take no more than half
     * the memory of X_eff), and CTOOLS_VCE_CLUSTER_SUMS in all */
    const int sums_fit = num_clusters <= N / 4 &&
                         (size_t)num_clusters <= CTOOLS_VCE_CLUSTER_SUMS / (size_t)K;
    if (sums_fit) {
        all_sums = (long double *)malloc((size_t)num_clusters * (size_t)K * sizeof(long double));
        if (!all_sums) meat_rc = 920;
    }
    /* Rows grouped by cluster, the clusters numbered 0, 1, 2, ... along the
     * rows (each id the previous row's or one more, from 0 to the last: every
     * cluster one run of rows, as in a panel sorted by its unit): the threads
     * take the rows in stretches that begin where a run begins, each run's
     * sums from zero over its rows in order, as the pass below forms them;
     * every thread busy instead of one per regressor. */
    int grouped = 0;
    #ifdef _OPENMP
    if (all_sums && N > 200000 && K < omp_get_max_threads() && cluster_ids[0] == base &&
        cluster_ids[N - 1] == base + num_clusters - 1) {
        int in_order = 1;
        #pragma omp parallel for schedule(static) reduction(& : in_order)
        for (idx = 1; idx < N; idx++) {
            const ST_int step = cluster_ids[idx] - cluster_ids[idx - 1];
            in_order &= step == 0 || step == 1;
        }
        grouped = in_order;
    }
    #endif
    if (all_sums && grouped) {
        #pragma omp parallel
        {
            int team = 1, me = 0;
            #ifdef _OPENMP
            team = omp_get_num_threads();
            me = omp_get_thread_num();
            #endif
            ST_int r0 = (ST_int)((long long)N * me / team);
            ST_int r1 = (ST_int)((long long)N * (me + 1) / team);
            while (r0 > 0 && r0 < N && cluster_ids[r0] == cluster_ids[r0 - 1]) r0++;
            while (r1 > 0 && r1 < N && cluster_ids[r1] == cluster_ids[r1 - 1]) r1++;
            for (ST_int obs = r0; obs < r1;) {
                const ST_int c = cluster_ids[obs] - base;
                ST_int end = obs + 1;
                while (end < N && cluster_ids[end] == cluster_ids[obs]) end++;
                for (ST_int kk = 0; kk < K; kk++) {
                    all_sums[(size_t)kk * num_clusters + c] =
                        vce_sum(0.0L, e_w, vce_column_of(d, shift, kk), NULL, obs, end);
                }
                obs = end;
            }
        }
        vce_meat_add_all(meat, all_sums, num_clusters, 1, (size_t)num_clusters, K);
        free(all_sums);
    } else if (all_sums) {
        #pragma omp parallel for schedule(static) if(K > 1 && (size_t)N * (size_t)K > 100000)
        for (k = 0; k < K; k++) {
            vce_sums_by_cluster(all_sums + (size_t)k * num_clusters, num_clusters, cluster_ids,
                                base, e_w, vce_column_of(d, shift, k), N);
        }
        vce_meat_add_all(meat, all_sums, num_clusters, 1, (size_t)num_clusters, K);
        free(all_sums);
    } else if (!sums_fit) {
        meat_rc = vce_cluster_meat_sorted(d, shift, cluster_ids, base, num_clusters, e_w, meat);
    }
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
