/*
    civreghdfe_tests.c
    IV Diagnostic Tests Implementation

    Implements:
    - First-stage F statistics
    - Underidentification tests (Anderson LM, Kleibergen-Paap rk LM)
    - Weak instrument tests (Cragg-Donald F, Kleibergen-Paap rk Wald F)
    - Overidentification tests (Sargan, Hansen J)
    - Endogeneity tests (Durbin-Wu-Hausman)
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "civreghdfe_tests.h"
#include "civreghdfe_matrix.h"
#include "civreghdfe_vce.h"
#include "../ctools_config.h"
#include "../ctools_spi.h"

/* Shared OLS functions */
#include "../ctools_ols.h"

/* ------------------------------------------------------------------------
   Linear-algebra helpers (column-major, small matrices)
   ------------------------------------------------------------------------ */

/* g = Z'We for the L columns of Z */
static void civ_zwe(const ST_double *Z, ST_int L, const ST_double *e,
                    const ST_double *w, ST_int N, ST_double *g)
{
    ST_int l;
    /* one independent sum per column */
    #pragma omp parallel for schedule(static) if(L > 1 && (size_t)N * (size_t)L > 200000)
    for (l = 0; l < L; l++) {
        const ST_double *z = Z + (size_t)l * N;
        ST_double s = 0.0;
        if (w) { for (ST_int i = 0; i < N; i++) s += z[i] * w[i] * e[i]; }
        else   { for (ST_int i = 0; i < N; i++) s += z[i] * e[i]; }
        g[l] = s;
    }
}

/* A'WB (ka x kb), W = diag(w) or I */
static void civ_cross(const ST_double *A, ST_int ka, const ST_double *B, ST_int kb,
                      const ST_double *w, ST_int N, ST_double *out)
{
    if (w) ctools_matmul_atdb(A, B, w, N, ka, kb, out);
    else   ctools_matmul_atb(A, B, N, ka, kb, out);
}

/* Rows per block of the sums below (civ_block_sum) */
#define CIV_SUM_BLOCK 32768
static ST_double civ_block_sum(const ST_double *a, ST_int N, int squares, ST_double c);

/* Residuals of the ncol columns of A on the P columns of X by weighted least
   squares (ivreg2's and ranktest's partialling), written to out (which may
   be A). XXpre (P x P) and XApre (P x ncol), when given, are X'WX and X'WA
   already formed by the caller: the same sums civ_cross() would take, since
   an element of ctools' cross products depends only on its two columns, the
   weights and N (ctools_matrix.h), and the weighted ones weight the left
   column as here. sums (ncol), when given, receives civ_block_sum() of every
   output column, taken in the same pass. */
static ST_int civ_partial_cols_pre(const ST_double *A, ST_int ncol, const ST_double *X, ST_int P,
                                   const ST_double *w, ST_int N, ST_double *out,
                                   const ST_double *XXpre, const ST_double *XApre,
                                   ST_double *sums)
{
    if (ncol <= 0) return 0;
    const int partial = P > 0;
    ST_double *XX = partial ? (ST_double *)calloc((size_t)P * P, sizeof(ST_double)) : NULL;
    ST_double *XA = partial ? (ST_double *)calloc((size_t)P * ncol, sizeof(ST_double)) : NULL;
    ST_int rc = (!partial || (XX && XA)) ? 0 : -1;
    if (!rc && partial) {
        if (XApre) memcpy(XA, XApre, (size_t)P * ncol * sizeof(ST_double));
        else civ_cross(X, P, A, ncol, w, N, XA);
        if (XXpre) memcpy(XX, XXpre, (size_t)P * P * sizeof(ST_double));
        else civ_cross(X, P, X, P, w, N, XX);
        rc = civ_sym_solve(XX, P, XA, ncol, XA);
    }
    /* every element is a[i] less x[i,p] * b[p] over the regressors in order
       (a[i] itself without regressors, or when they cannot be solved for);
       rows are independent, so blocks of rows run in parallel, each copying
       its rows of A first and summing its rows of out when asked */
    const ST_int nb = N / CIV_SUM_BLOCK + (N % CIV_SUM_BLOCK != 0);
    ST_double *part = sums && nb > 0 ?
        (ST_double *)malloc((size_t)nb * ncol * sizeof(ST_double)) : NULL;
    const int residualize = partial && !rc;
    const ST_int block = 2048;
    ST_int blk;
    #pragma omp parallel for schedule(static) if((size_t)N * (size_t)ncol * (size_t)(P > 0 ? P : 1) > 200000)
    for (blk = 0; blk < nb; blk++) {
        const ST_int b0 = blk * CIV_SUM_BLOCK;
        /* N + CIV_SUM_BLOCK - 1 would overflow int near INT_MAX rows */
        const ST_int b1 = (N - b0 < CIV_SUM_BLOCK) ? N : b0 + CIV_SUM_BLOCK;
        for (ST_int c = 0; c < ncol; c++) {
            ST_double *o = out + (size_t)c * N;
            const ST_double *a = A + (size_t)c * N;
            ST_double t = 0.0;
            for (ST_int i0 = b0, i1; i0 < b1; i0 = i1) {
                i1 = (b1 - i0 < block) ? b1 : i0 + block;
                if (o != a) memcpy(o + i0, a + i0, (size_t)(i1 - i0) * sizeof(ST_double));
                ST_int p = 0;
                /* four regressors at a time, in order (one at a time when a
                   coefficient is zero: its regressor is not read) */
                for (; residualize && p + 4 <= P; p += 4) {
                    const ST_double *bp = XA + (size_t)c * P + p;
                    if (bp[0] == 0.0 || bp[1] == 0.0 || bp[2] == 0.0 || bp[3] == 0.0) break;
                    const ST_double *x0 = X + (size_t)p * N, *x1 = x0 + N, *x2 = x1 + N, *x3 = x2 + N;
                    const ST_double p0 = bp[0], p1 = bp[1], p2 = bp[2], p3 = bp[3];
                    for (ST_int i = i0; i < i1; i++)
                        o[i] = (((o[i] - x0[i] * p0) - x1[i] * p1) - x2[i] * p2) - x3[i] * p3;
                }
                for (; residualize && p < P; p++) {
                    const ST_double *x = X + (size_t)p * N;
                    ST_double bp = XA[(size_t)c * P + p];
                    if (bp != 0.0) for (ST_int i = i0; i < i1; i++) o[i] -= x[i] * bp;
                }
                if (part) for (ST_int i = i0; i < i1; i++) t += o[i];
            }
            if (part) part[(size_t)c * nb + blk] = t;
        }
    }
    if (sums) {
        for (ST_int c = 0; c < ncol; c++) {
            if (part) {
                ST_double t = 0.0;
                for (blk = 0; blk < nb; blk++) t += part[(size_t)c * nb + blk];
                sums[c] = t;
            } else {
                sums[c] = civ_block_sum(out + (size_t)c * N, N, 0, 0.0);
            }
        }
    }
    free(part);
    free(XX); free(XA);
    return rc;
}

static ST_int civ_partial_cols(const ST_double *A, ST_int ncol, const ST_double *X, ST_int P,
                               const ST_double *w, ST_int N, ST_double *out)
{
    return civ_partial_cols_pre(A, ncol, X, P, w, N, out, NULL, NULL, NULL);
}

/* Sum of a[i] (squares: of (a[i] - c)^2) over fixed blocks of rows added in
   block order: the same bits at any thread count; up to one block it is the
   plain serial sum. Without memory for the block sums the same sums are
   taken serially. */
static ST_double civ_block_sum(const ST_double *a, ST_int N, int squares, ST_double c)
{
    const ST_int nb = N / CIV_SUM_BLOCK + (N % CIV_SUM_BLOCK != 0);
    ST_double *part = nb > 1 ? (ST_double *)malloc((size_t)nb * sizeof(ST_double)) : NULL;
    ST_double s = 0.0;
    ST_int b;
    #pragma omp parallel for schedule(static) if(part != NULL)
    for (b = 0; b < (part ? nb : 0); b++) {
        const ST_int i0 = b * CIV_SUM_BLOCK;
        const ST_int i1 = (N - i0 < CIV_SUM_BLOCK) ? N : i0 + CIV_SUM_BLOCK;
        ST_double t = 0.0;
        if (squares) for (ST_int i = i0; i < i1; i++) { ST_double d = a[i] - c; t += d * d; }
        else for (ST_int i = i0; i < i1; i++) t += a[i];
        part[b] = t;
    }
    for (b = 0; b < nb; b++) {
        ST_double t = 0.0;
        if (part) t = part[b];
        else {
            const ST_int i0 = b * CIV_SUM_BLOCK;
            const ST_int i1 = (N - i0 < CIV_SUM_BLOCK) ? N : i0 + CIV_SUM_BLOCK;
            if (squares) for (ST_int i = i0; i < i1; i++) { ST_double d = a[i] - c; t += d * d; }
            else for (ST_int i = i0; i < i1; i++) t += a[i];
        }
        s += t;
    }
    free(part);
    return s;
}

/* Sum of w[i] * a[i] * b[i] (w or b NULL: 1), each term formed in that
   order, over the same fixed blocks of rows as civ_block_sum() */
ST_double civ_block_dot(const ST_double *a, const ST_double *b, const ST_double *w, ST_int N)
{
    const ST_int nb = N / CIV_SUM_BLOCK + (N % CIV_SUM_BLOCK != 0);
    ST_double *part = nb > 1 ? (ST_double *)malloc((size_t)nb * sizeof(ST_double)) : NULL;
    ST_double s = 0.0;
    ST_int blk;
    #pragma omp parallel for schedule(static) if(part != NULL)
    for (blk = 0; blk < (part ? nb : 0); blk++) {
        const ST_int i0 = blk * CIV_SUM_BLOCK;
        const ST_int i1 = (N - i0 < CIV_SUM_BLOCK) ? N : i0 + CIV_SUM_BLOCK;
        ST_double t = 0.0;
        for (ST_int i = i0; i < i1; i++) t += (w ? w[i] : 1.0) * a[i] * (b ? b[i] : 1.0);
        part[blk] = t;
    }
    for (blk = 0; blk < nb; blk++) {
        ST_double t = 0.0;
        if (part) t = part[blk];
        else {
            const ST_int i0 = blk * CIV_SUM_BLOCK;
            const ST_int i1 = (N - i0 < CIV_SUM_BLOCK) ? N : i0 + CIV_SUM_BLOCK;
            for (ST_int i = i0; i < i1; i++) t += (w ? w[i] : 1.0) * a[i] * (b ? b[i] : 1.0);
        }
        s += t;
    }
    free(part);
    return s;
}

/* ranktest divides the partialled variables by their standard deviations
   (unweighted, n - 1; 1 when zero). The rank statistics do not depend on it,
   except through invsym's generalized inverse when their S is singular
   (e.g. too few clusters), so it is replicated. The mean and the sum of
   squares are fixed-block sums (civ_block_sum) over all threads. */
static void civ_standardize_cols(ST_double *A, ST_int ncol, ST_int N, const ST_double *sums)
{
    for (ST_int c = 0; c < ncol; c++) {
        ST_double *a = A + (size_t)c * N;
        ST_double mean = (sums ? sums[c] : civ_block_sum(a, N, 0, 0.0)) / (ST_double)N;
        ST_double ss = civ_block_sum(a, N, 1, mean);
        ST_double sd = (N > 1) ? sqrt(ss / (ST_double)(N - 1)) : 0.0;
        if (!(sd > 0.0)) sd = 1.0;
        ST_int i;
        #pragma omp parallel for schedule(static) if(N > 200000)
        for (i = 0; i < N; i++) a[i] /= sd;
    }
}

/* Lower Cholesky factor of the SPD n x n A (column-major): A = L L' */
static ST_int civ_chol_lower(const ST_double *A, ST_int n, ST_double *Lf)
{
    memset(Lf, 0, (size_t)n * n * sizeof(ST_double));
    for (ST_int j = 0; j < n; j++) {
        ST_double s = A[(size_t)j * n + j];
        for (ST_int k = 0; k < j; k++) s -= Lf[(size_t)k * n + j] * Lf[(size_t)k * n + j];
        if (!(s > 0.0)) return -1;
        ST_double d = sqrt(s);
        Lf[(size_t)j * n + j] = d;
        for (ST_int i = j + 1; i < n; i++) {
            ST_double t = A[(size_t)j * n + i];
            for (ST_int k = 0; k < j; k++) t -= Lf[(size_t)k * n + i] * Lf[(size_t)k * n + j];
            Lf[(size_t)j * n + i] = t / d;
        }
    }
    return 0;
}

/* Inverse of the lower-triangular n x n Lf (column-major) */
static void civ_lower_inverse(const ST_double *Lf, ST_int n, ST_double *Li)
{
    memset(Li, 0, (size_t)n * n * sizeof(ST_double));
    for (ST_int j = 0; j < n; j++) {
        Li[(size_t)j * n + j] = 1.0 / Lf[(size_t)j * n + j];
        for (ST_int i = j + 1; i < n; i++) {
            ST_double s = 0.0;
            for (ST_int k = j; k < i; k++) s -= Lf[(size_t)k * n + i] * Li[(size_t)j * n + k];
            Li[(size_t)j * n + i] = s / Lf[(size_t)i * n + i];
        }
    }
}

/* Eigen-decomposition of the symmetric n x n A (column-major) by cyclic
   Jacobi sweeps: eigenvalues ascending in ev, eigenvectors in the columns of
   Q (optional). Returns 0, or -1 on allocation failure. */
static ST_int civ_sym_eigen(const ST_double *A, ST_int n, ST_double *ev, ST_double *Q)
{
    ST_double *D = (ST_double *)malloc((size_t)n * n * sizeof(ST_double));
    ST_double *V = (ST_double *)calloc((size_t)n * n, sizeof(ST_double));
    ST_int *ord = (ST_int *)malloc((size_t)(n > 0 ? n : 1) * sizeof(ST_int));
    if (!D || !V || !ord) { free(D); free(V); free(ord); return -1; }
    memcpy(D, A, (size_t)n * n * sizeof(ST_double));
    for (ST_int i = 0; i < n; i++) V[(size_t)i * n + i] = 1.0;

    for (ST_int sweep = 0; sweep < 100; sweep++) {
        ST_double off = 0.0, diag = 0.0;
        for (ST_int j = 0; j < n; j++)
            for (ST_int i = 0; i < n; i++) {
                ST_double a = D[(size_t)j * n + i];
                if (i == j) diag += a * a; else off += a * a;
            }
        if (off <= 1e-30 * diag || off == 0.0) break;
        for (ST_int p = 0; p < n - 1; p++) {
            for (ST_int q = p + 1; q < n; q++) {
                ST_double apq = D[(size_t)q * n + p];
                if (apq == 0.0) continue;
                ST_double app = D[(size_t)p * n + p], aqq = D[(size_t)q * n + q];
                ST_double theta = (aqq - app) / (2.0 * apq);
                ST_double t = (theta >= 0.0 ? 1.0 : -1.0) / (fabs(theta) + sqrt(theta * theta + 1.0));
                ST_double c = 1.0 / sqrt(t * t + 1.0), s = t * c;
                for (ST_int k = 0; k < n; k++) {   /* columns p, q */
                    ST_double dkp = D[(size_t)p * n + k], dkq = D[(size_t)q * n + k];
                    D[(size_t)p * n + k] = c * dkp - s * dkq;
                    D[(size_t)q * n + k] = s * dkp + c * dkq;
                }
                for (ST_int k = 0; k < n; k++) {   /* rows p, q */
                    ST_double dpk = D[(size_t)k * n + p], dqk = D[(size_t)k * n + q];
                    D[(size_t)k * n + p] = c * dpk - s * dqk;
                    D[(size_t)k * n + q] = s * dpk + c * dqk;
                }
                for (ST_int k = 0; k < n; k++) {
                    ST_double vkp = V[(size_t)p * n + k], vkq = V[(size_t)q * n + k];
                    V[(size_t)p * n + k] = c * vkp - s * vkq;
                    V[(size_t)q * n + k] = s * vkp + c * vkq;
                }
            }
        }
    }
    for (ST_int i = 0; i < n; i++) ord[i] = i;
    for (ST_int i = 1; i < n; i++) {        /* sort ascending */
        ST_int o = ord[i], j = i;
        while (j > 0 && D[(size_t)ord[j - 1] * n + ord[j - 1]] > D[(size_t)o * n + o]) { ord[j] = ord[j - 1]; j--; }
        ord[j] = o;
    }
    for (ST_int i = 0; i < n; i++) {
        ev[i] = D[(size_t)ord[i] * n + ord[i]];
        if (Q) memcpy(Q + (size_t)i * n, V + (size_t)ord[i] * n, (size_t)n * sizeof(ST_double));
    }
    free(D); free(V); free(ord);
    return 0;
}

/* Solve the general square system A X = B (n x n, nrhs columns) by Gaussian
   elimination with partial pivoting; B is overwritten with X. Returns 0,
   920 when memory runs out, or -1 when A is singular. */
static ST_int civ_gauss_solve(const ST_double *A, ST_int n, ST_double *B, ST_int nrhs)
{
    ST_double *M = (ST_double *)malloc((size_t)n * n * sizeof(ST_double));
    if (!M) return 920;
    memcpy(M, A, (size_t)n * n * sizeof(ST_double));
    for (ST_int k = 0; k < n; k++) {
        ST_int piv = k;
        for (ST_int i = k + 1; i < n; i++)
            if (fabs(M[(size_t)k * n + i]) > fabs(M[(size_t)k * n + piv])) piv = i;
        if (M[(size_t)k * n + piv] == 0.0) { free(M); return -1; }
        if (piv != k) {
            for (ST_int j = 0; j < n; j++) {
                ST_double t = M[(size_t)j * n + k]; M[(size_t)j * n + k] = M[(size_t)j * n + piv]; M[(size_t)j * n + piv] = t;
            }
            for (ST_int j = 0; j < nrhs; j++) {
                ST_double t = B[(size_t)j * n + k]; B[(size_t)j * n + k] = B[(size_t)j * n + piv]; B[(size_t)j * n + piv] = t;
            }
        }
        for (ST_int i = k + 1; i < n; i++) {
            ST_double f = M[(size_t)k * n + i] / M[(size_t)k * n + k];
            if (f == 0.0) continue;
            for (ST_int j = k; j < n; j++) M[(size_t)j * n + i] -= f * M[(size_t)j * n + k];
            for (ST_int j = 0; j < nrhs; j++) B[(size_t)j * n + i] -= f * B[(size_t)j * n + k];
        }
    }
    for (ST_int j = 0; j < nrhs; j++) {
        ST_double *b = B + (size_t)j * n;
        for (ST_int i = n - 1; i >= 0; i--) {
            ST_double s = b[i];
            for (ST_int k = i + 1; k < n; k++) s -= M[(size_t)k * n + i] * b[k];
            b[i] = s / M[(size_t)i * n + i];
        }
    }
    free(M);
    return 0;
}

/* Symmetric square root of the PSD n x n A (negative eigenvalues set to 0) */
static ST_int civ_sym_sqrt(const ST_double *A, ST_int n, ST_double *R)
{
    ST_double *ev = (ST_double *)malloc((size_t)n * sizeof(ST_double));
    ST_double *Q = (ST_double *)malloc((size_t)n * n * sizeof(ST_double));
    ST_int rc = (ev && Q) ? civ_sym_eigen(A, n, ev, Q) : -1;
    if (!rc) {
        for (ST_int j = 0; j < n; j++)
            for (ST_int i = 0; i < n; i++) {
                ST_double s = 0.0;
                for (ST_int k = 0; k < n; k++)
                    s += Q[(size_t)k * n + i] * (ev[k] > 0.0 ? sqrt(ev[k]) : 0.0) * Q[(size_t)k * n + j];
                R[(size_t)j * n + i] = s;
            }
    }
    free(ev); free(Q);
    return rc;
}

/* ------------------------------------------------------------------------
   GMM J statistics
   ------------------------------------------------------------------------ */

/*
    Efficient GMM with the weighting matrix S^-1 (S raw, L x L):
    beta = (X'WZ S^-1 Z'WX)^-1 X'WZ S^-1 Z'Wy, and J = g(e)' S^-1 g(e) at its
    residuals e (ivreg2's s_gmm1s with a supplied S, and the J of s_iegmm).
    Returns 0, or -1 if a matrix is singular or memory runs out.
*/
static ST_int civ_gmm_eff_j(const ST_double *y, const ST_double *X, ST_int K,
                            const ST_double *Z, ST_int L, const ST_double *w, ST_int N,
                            const ST_double *S, const ST_double *ZtX, const ST_double *Zty,
                            ST_double *J)
{
    ST_double *ZX = (ST_double *)calloc((size_t)L * K, sizeof(ST_double));
    ST_double *Zy = (ST_double *)calloc((size_t)L, sizeof(ST_double));
    ST_double *SiZX = (ST_double *)calloc((size_t)L * K, sizeof(ST_double));
    ST_double *Sig = (ST_double *)calloc((size_t)L, sizeof(ST_double));
    ST_double *H = (ST_double *)calloc((size_t)K * K, sizeof(ST_double));
    ST_double *b = (ST_double *)calloc((size_t)K, sizeof(ST_double));
    ST_double *e = (ST_double *)malloc((size_t)N * sizeof(ST_double));
    ST_int rc = (ZX && Zy && SiZX && Sig && H && b && e) ? 0 : -1;
    if (!rc) {
        if (ZtX) memcpy(ZX, ZtX, (size_t)L * K * sizeof(ST_double));
        else civ_cross(Z, L, X, K, w, N, ZX);
        if (Zty) memcpy(Zy, Zty, (size_t)L * sizeof(ST_double));
        else civ_cross(Z, L, y, 1, w, N, Zy);
        memcpy(SiZX, ZX, (size_t)L * K * sizeof(ST_double));
        memcpy(Sig, Zy, (size_t)L * sizeof(ST_double));
        rc = civ_sym_solve(S, L, SiZX, K, SiZX);
        if (!rc) rc = civ_sym_solve(S, L, Sig, 1, Sig);
    }
    if (!rc) {
        /* H = ZX' S^-1 ZX, b = H^-1 ZX' S^-1 Zy */
        for (ST_int c = 0; c < K; c++) {
            for (ST_int r = 0; r < K; r++) {
                ST_double s = 0.0;
                for (ST_int l = 0; l < L; l++) s += ZX[(size_t)r * L + l] * SiZX[(size_t)c * L + l];
                H[(size_t)c * K + r] = s;
            }
            ST_double s = 0.0;
            for (ST_int l = 0; l < L; l++) s += ZX[(size_t)c * L + l] * Sig[l];
            b[c] = s;
        }
        rc = civ_sym_solve(H, K, b, 1, b);
    }
    if (!rc) {
        ctools_matmul_xb(X, N, K, b, 1, e);
        ST_int i;
        #pragma omp parallel for schedule(static) if(N > 200000)
        for (i = 0; i < N; i++) e[i] = y[i] - e[i];
        civ_cross(Z, L, e, 1, w, N, Zy);
        memcpy(Sig, Zy, (size_t)L * sizeof(ST_double));
        rc = civ_sym_solve(S, L, Sig, 1, Sig);
    }
    if (!rc) {
        ST_double j = 0.0;
        for (ST_int l = 0; l < L; l++) j += Zy[l] * Sig[l];
        *J = j;
    }
    free(ZX); free(Zy); free(SiZX); free(Sig); free(H); free(b); free(e);
    return rc;
}

/* J = g(e)' S^-1 g(e) for given residuals e */
static ST_int civ_j_direct(const ST_double *e, const ST_double *Z, ST_int L,
                           const ST_double *w, ST_int N, const ST_double *S, ST_double *J)
{
    ST_double *g = (ST_double *)calloc((size_t)L * 2, sizeof(ST_double));
    if (!g) return -1;
    civ_cross(Z, L, e, 1, w, N, g);
    ST_int rc = civ_sym_solve(S, L, g, 1, g + L);
    if (!rc) {
        ST_double j = 0.0;
        for (ST_int l = 0; l < L; l++) j += g[l] * g[L + l];
        *J = j;
    }
    free(g);
    return rc;
}

/* ------------------------------------------------------------------------
   Kleibergen-Paap rk statistic (ranktest's s_jstat with m_svd)
   ------------------------------------------------------------------------ */

/*
    Kleibergen-Paap rk statistic for H0: rank(Pi) = K - 1, the full-rank test
    behind ivreghdfe's idstat (LM) and widstat (Wald). Y (N x K) and Zx
    (N x L, L >= K) have the included exogenous regressors partialled out;
    om gives the moment covariance (ranktest's m_omega). With
    Qyy = Y'WY/N = Ly Ly', Qzz = Zx'WZx/N = Lz Lz', Pi = Qzz^-1 Zx'WY/N and
    shat0 = S(vhat, Zx)/N (vhat = Y for LM, Y - Zx Pi for Wald):
      that  = Lz' Pi Ly'^-1,  kpvar = (Ly^-1 # Lz^-1) shat0 (Ly^-1 # Lz^-1)'
    and, from the SVD that = U diag(s) V' with U2 = the last L-K+1 columns of
    U, u22 its last L-K+1 rows and v = the last column of V,
      aq = U2 u22^-1 (u22 u22')^1/2,  bq = sign(v[K]) v'
      rk = N lab' (Q kpvar Q')^- lab,  lab = aq' that bq', Q = bq # aq'
    U2 only enters through the orthogonal complement of the first K-1 left
    singular vectors, and v up to sign, so both come from symmetric
    eigen-decompositions of that*that' and that'*that.
    Returns 0 with the statistic in *stat, 920 when memory runs out, or -1
    when a factorization fails.
*/
/* The Wald statistics of Zx in the regressions of each column of Y on Zx,
   under the moment covariance S (KL x KL, raw) of their residuals. With b_a =
   Qzz^-1 g_a and V_a = Qzz^-1 S_aa Qzz^-1 (Qzz = Zx'WZx, g_a = Zx'WY_a, S_aa
   the a-th diagonal block), b_a' V_a^-1 b_a = g_a' S_aa^-1 g_a. By Frisch and
   Waugh it is the first stage's statistic of the excluded instruments, the
   included ones having been partialled out of both. NaN for a block that is
   not of full rank (a generalized inverse would depend on the form taken).
   Returns 0 or 920. */
static ST_retcode civ_rk_first_stage(const ST_double *S, ST_int K, ST_int L, const ST_double *G,
                                     ST_double N_eff, ST_double *wald)
{
    const size_t D = (size_t)K * L, DG = (size_t)L + K;
    ST_double *Sa = (ST_double *)malloc(((size_t)L + 1) * L * sizeof(ST_double));
    if (!Sa) return 920;
    ST_double *x = Sa + (size_t)L * L;
    ST_retcode rc = 0;
    for (ST_int a = 0; a < K && !rc; a++) {
        const ST_double *g = G + (L + (size_t)a) * DG;
        for (ST_int c = 0; c < L; c++)
            memcpy(Sa + (size_t)c * L, S + ((size_t)a * L + c) * D + (size_t)a * L,
                   (size_t)L * sizeof(ST_double));
        const ST_int rank = civ_sym_rank(Sa, L, 1.0 / N_eff);
        if (rank < 0) rc = 920;
        if (rank != L) continue;
        if (civ_sym_solve(Sa, L, g, 1, x) != 0) {
            rc = 920;
            continue;
        }
        ST_double q = 0.0;
        for (ST_int l = 0; l < L; l++) q += g[l] * x[l];
        if (isfinite(q)) wald[a] = q;
    }
    free(Sa);
    return rc;
}

/* G, when given, is the (L + K) x (L + K) cross product of [Zx, Y] (W'd,
   not divided by N), the same sums as the three civ_cross() below. fs_wald,
   with wald and G: see civ_rk_first_stage() */
static ST_int civ_kp_rk(const ST_double *Y, ST_int K, const ST_double *Zx, ST_int L,
                        const ST_double *w, ST_int N, const civ_omega *om,
                        ST_int wald, const ST_double *G, ST_double *stat, ST_double *fs_wald)
{
    const size_t DG = (size_t)L + (size_t)K;
    ST_double NN = om->N_eff;
    ST_int D = K * L, m = L - K + 1, rc = 0;
    if (K <= 0 || L < K) return -1;

    ST_double *Qyy = (ST_double *)calloc((size_t)K * K, sizeof(ST_double));
    ST_double *Qzz = (ST_double *)calloc((size_t)L * L, sizeof(ST_double));
    ST_double *Pi = (ST_double *)calloc((size_t)L * K, sizeof(ST_double));
    ST_double *Ly = (ST_double *)calloc((size_t)K * K, sizeof(ST_double));
    ST_double *Lz = (ST_double *)calloc((size_t)L * L, sizeof(ST_double));
    ST_double *Ay = (ST_double *)calloc((size_t)K * K, sizeof(ST_double));
    ST_double *Az = (ST_double *)calloc((size_t)L * L, sizeof(ST_double));
    ST_double *that = (ST_double *)calloc((size_t)L * K, sizeof(ST_double));
    ST_double *S = (ST_double *)calloc((size_t)D * D, sizeof(ST_double));
    ST_double *B = (ST_double *)calloc((size_t)D * D, sizeof(ST_double));
    ST_double *T = (ST_double *)calloc((size_t)D * D, sizeof(ST_double));
    ST_double *Mu = (ST_double *)calloc((size_t)L * L, sizeof(ST_double));
    ST_double *Uq = (ST_double *)calloc((size_t)L * L, sizeof(ST_double));
    ST_double *evu = (ST_double *)calloc((size_t)L, sizeof(ST_double));
    ST_double *Mv = (ST_double *)calloc((size_t)K * K, sizeof(ST_double));
    ST_double *Vq = (ST_double *)calloc((size_t)K * K, sizeof(ST_double));
    ST_double *evv = (ST_double *)calloc((size_t)K, sizeof(ST_double));
    ST_double *u22 = (ST_double *)calloc((size_t)m * m, sizeof(ST_double));
    ST_double *uu = (ST_double *)calloc((size_t)m * m, sizeof(ST_double));
    ST_double *u22h = (ST_double *)calloc((size_t)m * m, sizeof(ST_double));
    ST_double *aq = (ST_double *)calloc((size_t)L * m, sizeof(ST_double));
    ST_double *Qm = (ST_double *)calloc((size_t)m * D, sizeof(ST_double));
    ST_double *vlab = (ST_double *)calloc((size_t)m * m, sizeof(ST_double));
    ST_double *lab = (ST_double *)calloc((size_t)m * 2, sizeof(ST_double));
    ST_double *vhat = wald ? (ST_double *)ctools_safe_malloc3((size_t)N, (size_t)K, sizeof(ST_double)) : NULL;
    if (!Qyy || !Qzz || !Pi || !Ly || !Lz || !Ay || !Az || !that || !S || !B || !T || !Mu ||
        !Uq || !evu || !Mv || !Vq || !evv || !u22 || !uu || !u22h || !aq || !Qm || !vlab ||
        !lab || (wald && !vhat)) rc = 920;

    if (!rc && G) {
        for (ST_int c = 0; c < K; c++)
            for (ST_int r = 0; r < K; r++)
                Qyy[(size_t)c * K + r] = G[(L + (size_t)c) * DG + L + r];
        for (ST_int c = 0; c < L; c++)
            for (ST_int r = 0; r < L; r++) Qzz[(size_t)c * L + r] = G[(size_t)c * DG + r];
        for (ST_int c = 0; c < K; c++)
            for (ST_int r = 0; r < L; r++) Pi[(size_t)c * L + r] = G[(L + (size_t)c) * DG + r];
    } else if (!rc) {
        civ_cross(Y, K, Y, K, w, N, Qyy);
        civ_cross(Zx, L, Zx, L, w, N, Qzz);
        civ_cross(Zx, L, Y, K, w, N, Pi);
    }
    if (!rc) {
        for (ST_int i = 0; i < K * K; i++) Qyy[i] /= NN;
        for (ST_int i = 0; i < L * L; i++) Qzz[i] /= NN;
        for (ST_int i = 0; i < L * K; i++) Pi[i] /= NN;
        rc = civ_sym_solve(Qzz, L, Pi, K, Pi) ? 920 : 0;   /* fails only when memory runs out */
    }
    if (!rc && wald) {
        /* reduced-form residuals: each element is y less z * p over the
           instruments in order, blocks of rows in parallel */
        const ST_int block = 2048;
        const ST_int num_blocks = N / block + (N % block != 0);
        ST_int blk;
        #pragma omp parallel for schedule(static) if((size_t)N * (size_t)K * (size_t)L > 200000)
        for (blk = 0; blk < num_blocks; blk++) {
            const ST_int i0 = blk * block;
            const ST_int i1 = (N - i0 < block) ? N : i0 + block;
            for (ST_int k = 0; k < K; k++) {
                ST_double *v = vhat + (size_t)k * N;
                memcpy(v + i0, Y + (size_t)k * N + i0, (size_t)(i1 - i0) * sizeof(ST_double));
                for (ST_int l = 0; l < L; l++) {
                    ST_double p = Pi[(size_t)k * L + l];
                    const ST_double *z = Zx + (size_t)l * N;
                    for (ST_int i = i0; i < i1; i++) v[i] -= z[i] * p;
                }
            }
        }
    }
    if (!rc) rc = civ_omega_build(om, wald ? vhat : Y, K, Zx, L, S);   /* 0 or 920 */
    if (!rc && wald && G && fs_wald) rc = civ_rk_first_stage(S, K, L, G, NN, fs_wald);
    if (!rc && K == 1) {
        /* One endogenous regressor: the full-rank test is ranktest's test
           of rank 0, N g' shat0^- g with g = Zx'WY/N and shat0 = S/N
           (algebraically the statistic below; it differs only when shat0
           is singular, e.g. with too few clusters, where both use invsym) */
        ST_double *g = lab, *sg = lab + m;   /* m = L when K = 1 */
        if (G) for (ST_int l = 0; l < L; l++) g[l] = G[(size_t)L * DG + l];
        else civ_cross(Zx, L, Y, 1, w, N, g);
        for (ST_int l = 0; l < L; l++) g[l] /= NN;
        for (size_t i = 0; i < (size_t)D * D; i++) S[i] /= NN;
        rc = civ_sym_solve(S, L, g, 1, sg) ? 920 : 0;
        if (!rc) {
            ST_double q = 0.0;
            for (ST_int l = 0; l < L; l++) q += g[l] * sg[l];
            *stat = NN * q;
        }
        goto kp_done;
    }
    if (!rc) rc = civ_chol_lower(Qyy, K, Ly);
    if (!rc) rc = civ_chol_lower(Qzz, L, Lz);
    if (!rc) {
        civ_lower_inverse(Ly, K, Ay);
        civ_lower_inverse(Lz, L, Az);
        /* that = Lz' Pi Ay' */
        for (ST_int k = 0; k < K; k++)
            for (ST_int l = 0; l < L; l++) {
                ST_double s = 0.0;
                for (ST_int j = 0; j < K; j++) {
                    ST_double lp = 0.0;   /* (Lz' Pi)[l, j] */
                    for (ST_int r = l; r < L; r++) lp += Lz[(size_t)l * L + r] * Pi[(size_t)j * L + r];
                    s += lp * Ay[(size_t)j * K + k];
                }
                that[(size_t)k * L + l] = s;
            }
        /* kpvar = B shat0 B', B = Ay # Az, shat0 = S/N */
        for (ST_int k2 = 0; k2 < K; k2++)
            for (ST_int l2 = 0; l2 < L; l2++)
                for (ST_int k1 = 0; k1 < K; k1++)
                    for (ST_int l1 = 0; l1 < L; l1++)
                        B[(size_t)(k2 * L + l2) * D + (k1 * L + l1)] =
                            Ay[(size_t)k2 * K + k1] * Az[(size_t)l2 * L + l1];
        for (size_t i = 0; i < (size_t)D * D; i++) S[i] /= NN;
        ctools_matmul_ab(B, S, D, D, D, T);           /* T = B shat0 */
        for (ST_int c = 0; c < D; c++)                 /* S <- T B' */
            for (ST_int r = 0; r < D; r++) {
                ST_double s = 0.0;
                for (ST_int j = 0; j < D; j++) s += T[(size_t)j * D + r] * B[(size_t)j * D + c];
                S[(size_t)c * D + r] = s;
            }

        /* Singular vectors: v for the smallest singular value, U2 spanning
           the complement of the first K-1 left singular vectors */
        for (ST_int c = 0; c < K; c++)
            for (ST_int r = 0; r < K; r++) {
                ST_double s = 0.0;
                for (ST_int l = 0; l < L; l++) s += that[(size_t)r * L + l] * that[(size_t)c * L + l];
                Mv[(size_t)c * K + r] = s;
            }
        for (ST_int c = 0; c < L; c++)
            for (ST_int r = 0; r < L; r++) {
                ST_double s = 0.0;
                for (ST_int k = 0; k < K; k++) s += that[(size_t)k * L + r] * that[(size_t)k * L + c];
                Mu[(size_t)c * L + r] = s;
            }
        rc = civ_sym_eigen(Mv, K, evv, Vq) ? 920 : 0;   /* memory only */
        if (!rc) rc = civ_sym_eigen(Mu, L, evu, Uq) ? 920 : 0;
    }
    if (!rc) {
        /* U2 = Uq[:, 0..m-1]; u22 = its rows K-1..L-1 */
        for (ST_int c = 0; c < m; c++)
            for (ST_int r = 0; r < m; r++) u22[(size_t)c * m + r] = Uq[(size_t)c * L + (K - 1 + r)];
        for (ST_int c = 0; c < m; c++)
            for (ST_int r = 0; r < m; r++) {
                ST_double s = 0.0;
                for (ST_int j = 0; j < m; j++) s += u22[(size_t)j * m + r] * u22[(size_t)j * m + c];
                uu[(size_t)c * m + r] = s;
            }
        rc = civ_sym_sqrt(uu, m, u22h) ? 920 : 0;   /* memory only */
        /* u22h <- u22^-1 u22h, then aq = U2 u22h */
        if (!rc) rc = civ_gauss_solve(u22, m, u22h, m);
    }
    ST_double v22 = (!rc) ? Vq[K - 1] : 0.0;   /* last element of v (column 0) */
    if (!rc && v22 == 0.0) rc = -1;
    if (!rc) {
        ST_double sg = (v22 > 0.0) ? 1.0 : -1.0;
        for (ST_int c = 0; c < m; c++)
            for (ST_int l = 0; l < L; l++) {
                ST_double s = 0.0;
                for (ST_int j = 0; j < m; j++) s += Uq[(size_t)j * L + l] * u22h[(size_t)c * m + j];
                aq[(size_t)c * L + l] = s;
            }
        /* lab = aq' that bq', Q = bq # aq', bq = sg * v' */
        for (ST_int r = 0; r < m; r++) {
            ST_double s = 0.0;
            for (ST_int k = 0; k < K; k++) {
                ST_double bk = sg * Vq[k];
                for (ST_int l = 0; l < L; l++) {
                    s += aq[(size_t)r * L + l] * that[(size_t)k * L + l] * bk;
                    Qm[(size_t)(k * L + l) * m + r] = bk * aq[(size_t)r * L + l];
                }
            }
            lab[r] = s;
        }
        /* vlab = Q kpvar Q' */
        ST_double *QS = T;   /* m x D scratch */
        for (ST_int c = 0; c < D; c++)
            for (ST_int r = 0; r < m; r++) {
                ST_double s = 0.0;
                for (ST_int j = 0; j < D; j++) s += Qm[(size_t)j * m + r] * S[(size_t)c * D + j];
                QS[(size_t)c * m + r] = s;
            }
        for (ST_int c = 0; c < m; c++)
            for (ST_int r = 0; r < m; r++) {
                ST_double s = 0.0;
                for (ST_int j = 0; j < D; j++) s += QS[(size_t)j * m + r] * Qm[(size_t)j * m + c];
                vlab[(size_t)c * m + r] = s;
            }
        rc = civ_sym_solve(vlab, m, lab, 1, lab + m) ? 920 : 0;
    }
    if (!rc) {
        ST_double q = 0.0;
        for (ST_int r = 0; r < m; r++) q += lab[r] * lab[m + r];
        *stat = NN * q;
    }

kp_done:
    free(Qyy); free(Qzz); free(Pi); free(Ly); free(Lz); free(Ay); free(Az); free(that);
    free(S); free(B); free(T); free(Mu); free(Uq); free(evu); free(Mv); free(Vq); free(evv);
    free(u22); free(uu); free(u22h); free(aq); free(Qm); free(vlab); free(lab); free(vhat);
    return rc;
}

/*
    Compute underidentification test (Anderson LM / Kleibergen-Paap rk LM)
    and weak identification statistics (Cragg-Donald F / KP rk Wald F).
*/
ST_retcode civreghdfe_compute_underid_test(
    const ST_double *X_endog,
    const ST_double *Z,
    const ST_double *weights,
    ST_int weight_type,
    ST_int N,
    ST_double N_eff,
    ST_int K_exog,
    ST_int K_endog,
    ST_int K_iv,
    ST_int df_a,
    ST_int dofminus,
    const civ_omega *rk_om,
    ST_int rk_cluster,
    ST_int rk_nclust,
    const ST_double *ZtZ_fit,
    const ST_double *ZtX_fit,
    ST_double *underid_stat,
    ST_int *underid_df,
    ST_double *cd_f,
    ST_double *kp_f,
    ST_double *fs_wald
)
{
    ST_int L = K_iv - K_exog;  /* Number of excluded instruments */
    const ST_double *w = (weights && weight_type != 0) ? weights : NULL;
    const ST_int D = L + K_endog;

    *underid_stat = 0.0;
    *underid_df = L - K_endog + 1;
    if (*underid_df < 1) *underid_df = 1;
    *cd_f = 0.0;
    *kp_f = 0.0;

    for (ST_int e = 0; fs_wald && e < K_endog; e++) fs_wald[e] = NAN;
    if (K_endog <= 0 || L < K_endog) return 0;

    /* ivreg2: the clustered rk F keeps dofminus in its residual dof */
    ST_double df_resid_cl = N_eff - K_iv - df_a;
    if (df_resid_cl <= 0) df_resid_cl = 1;
    ST_double df_resid = N_eff - K_iv - df_a - dofminus;
    if (df_resid <= 0) df_resid = 1;
    const ST_double lm_scale = (N_eff - dofminus) / N_eff;

    /* ranktest partials the included exogenous regressors out of the
       endogenous regressors and the excluded instruments. [Zx, Y] are kept
       in one block so that all their cross products take one pass. The
       fit's Z'WZ and Z'WX (ZtZ_fit, K_iv x K_iv; ZtX_fit, K_iv x (K_exog +
       K_endog), columns [X_exog, X_endog]; Z = [Z_exog, Z_excl]) hold the
       partialling's cross products, the same sums, so they are not taken
       again. */
    ST_double *ZY = (ST_double *)ctools_safe_malloc3((size_t)N, (size_t)D, sizeof(ST_double));
    ST_double *Zx = ZY, *Y = ZY ? ZY + (size_t)L * N : NULL;
    ST_double *XXe = NULL, *XAy = NULL, *XAz = NULL;
    if (ZtZ_fit && ZtX_fit && K_exog > 0) {
        XXe = (ST_double *)malloc((size_t)K_exog * K_exog * sizeof(ST_double));
        XAy = (ST_double *)malloc((size_t)K_exog * K_endog * sizeof(ST_double));
        XAz = (ST_double *)malloc((size_t)K_exog * L * sizeof(ST_double));
        if (XXe && XAy && XAz) {
            for (ST_int c = 0; c < K_exog; c++)
                for (ST_int r = 0; r < K_exog; r++)
                    XXe[(size_t)c * K_exog + r] = ZtZ_fit[(size_t)c * K_iv + r];
            for (ST_int e = 0; e < K_endog; e++)
                for (ST_int r = 0; r < K_exog; r++)
                    XAy[(size_t)e * K_exog + r] = ZtX_fit[(size_t)(K_exog + e) * K_iv + r];
            for (ST_int l = 0; l < L; l++)
                for (ST_int r = 0; r < K_exog; r++)
                    XAz[(size_t)l * K_exog + r] = ZtZ_fit[(size_t)(K_exog + l) * K_iv + r];
        } else {
            /* no copies: the partialling takes its own cross products */
            free(XXe); free(XAy); free(XAz);
            XXe = XAy = XAz = NULL;
        }
    }
    /* the sums of [Zx, Y]'s columns, for their standardization */
    ST_double *sums = (ST_double *)malloc((size_t)D * sizeof(ST_double));
    if (!ZY || !sums ||
        civ_partial_cols_pre(X_endog, K_endog, Z, K_exog, w, N, Y, XXe, XAy, sums + L) != 0 ||
        civ_partial_cols_pre(Z + (size_t)K_exog * N, L, Z, K_exog, w, N, Zx, XXe, XAz, sums) != 0) {
        /* civ_partial_cols fails only when memory runs out; the statistics
           are missing, never 0 (p = 1) */
        free(ZY); free(XXe); free(XAy); free(XAz); free(sums);
        *underid_stat = SV_missval;
        *cd_f = SV_missval;
        *kp_f = SV_missval;
        return 920;
    }
    free(XXe); free(XAy); free(XAz);
    ST_retcode trc = 0;
    civ_standardize_cols(Y, K_endog, N, sums + L);
    civ_standardize_cols(Zx, L, N, sums);
    free(sums);
    /* [Zx, Y]'W[Zx, Y]: Qzz, Qzy and Qyy below, and the Kleibergen-Paap
       statistics' cross products */
    ST_double *Gzy = (ST_double *)calloc((size_t)D * D, sizeof(ST_double));
    if (!Gzy) {
        free(ZY);
        *underid_stat = SV_missval;
        *cd_f = SV_missval;
        *kp_f = SV_missval;
        return 920;
    }
    civ_cross(ZY, D, ZY, D, w, N, Gzy);

    {
        /* Squared canonical correlations = eigenvalues of Qyy^-1/2 Qzy'
           Qzz^-1 Qzy Qyy^-1/2; Anderson LM = N * the smallest, Cragg-Donald
           F = ev/(1-ev) * df_resid / L (ivreghdfe's idstat and cdf). With one
           endogenous regressor ev is the partial R2 of the excluded
           instruments; the first-stage F is not used because its residual
           dof keeps nested fixed effects out, which ivreghdfe's cdf does
           not. */
        ST_double *Qyy = (ST_double *)calloc((size_t)K_endog * K_endog, sizeof(ST_double));
        ST_double *Qzz = (ST_double *)calloc((size_t)L * L, sizeof(ST_double));
        ST_double *Qzy = (ST_double *)calloc((size_t)L * K_endog, sizeof(ST_double));
        ST_double *P = (ST_double *)calloc((size_t)L * K_endog, sizeof(ST_double));
        ST_double *M = (ST_double *)calloc((size_t)K_endog * K_endog, sizeof(ST_double));
        ST_double *ev = (ST_double *)calloc((size_t)K_endog, sizeof(ST_double));
        ST_int ok = (Qyy && Qzz && Qzy && P && M && ev);
        if (!ok) trc = 920;
        if (ok) {
            for (ST_int c = 0; c < K_endog; c++)
                for (ST_int r = 0; r < K_endog; r++)
                    Qyy[(size_t)c * K_endog + r] = Gzy[(size_t)(L + c) * D + L + r];
            for (ST_int c = 0; c < L; c++)
                for (ST_int r = 0; r < L; r++) Qzz[(size_t)c * L + r] = Gzy[(size_t)c * D + r];
            for (ST_int c = 0; c < K_endog; c++)
                for (ST_int r = 0; r < L; r++) Qzy[(size_t)c * L + r] = Gzy[(size_t)(L + c) * D + r];
            memcpy(P, Qzy, (size_t)L * K_endog * sizeof(ST_double));
            ok = (civ_sym_solve(Qzz, L, P, K_endog, P) == 0);
            if (!ok) trc = 920;   /* civ_sym_solve fails only when memory runs out */
        }
        if (ok) {
            /* M = Qzy' Qzz^-1 Qzy; the eigenvalues of Qyy^-1/2 M Qyy^-1/2
               are those of Ay M Ay' with Ay = chol(Qyy)^-1 */
            for (ST_int c = 0; c < K_endog; c++)
                for (ST_int r = 0; r < K_endog; r++) {
                    ST_double s = 0.0;
                    for (ST_int l = 0; l < L; l++) s += Qzy[(size_t)r * L + l] * P[(size_t)c * L + l];
                    M[(size_t)c * K_endog + r] = s;
                }
            ST_double *Ly = (ST_double *)calloc((size_t)K_endog * K_endog, sizeof(ST_double));
            ST_double *Ay = (ST_double *)calloc((size_t)K_endog * K_endog, sizeof(ST_double));
            ST_double *T = (ST_double *)calloc((size_t)K_endog * K_endog, sizeof(ST_double));
            if (!Ly || !Ay || !T) trc = 920;
            ok = Ly && Ay && T && civ_chol_lower(Qyy, K_endog, Ly) == 0;
            if (ok) {
                civ_lower_inverse(Ly, K_endog, Ay);
                ctools_matmul_ab(Ay, M, K_endog, K_endog, K_endog, T);
                for (ST_int c = 0; c < K_endog; c++)
                    for (ST_int r = 0; r < K_endog; r++) {
                        ST_double s = 0.0;
                        for (ST_int j = 0; j < K_endog; j++)
                            s += T[(size_t)j * K_endog + r] * Ay[(size_t)j * K_endog + c];
                        M[(size_t)c * K_endog + r] = s;
                    }
                ok = (civ_sym_eigen(M, K_endog, ev, NULL) == 0);
                if (!ok) trc = 920;   /* civ_sym_eigen fails only when memory runs out */
            }
            free(Ly); free(Ay); free(T);
        }
        if (ok) {
            ST_double min_eval = ev[0];
            /* ivreg2's e(ccev): the squared canonical correlations, largest
               first (into __civreghdfe_ccev when the caller created it) */
            if (SF_row("__civreghdfe_ccev") == 1 && SF_col("__civreghdfe_ccev") >= K_endog) {
                for (ST_int e = 0; e < K_endog && !trc; e++)
                    trc = ctools_mat_store("__civreghdfe_ccev", 1, e + 1, ev[K_endog - 1 - e]);
            }
            *underid_stat = (ST_double)N_eff * min_eval * lm_scale;
            if (min_eval > 0.0 && min_eval < 1.0)
                *cd_f = min_eval / (1.0 - min_eval) * ((ST_double)df_resid / (ST_double)L);
        } else {
            /* not computed: missing, never 0 (p = 1) */
            *underid_stat = SV_missval;
            *cd_f = SV_missval;
        }
        free(Qyy); free(Qzz); free(Qzy); free(P); free(M); free(ev);
    }
    if (trc) {
        free(ZY); free(Gzy);
        *kp_f = SV_missval;
        return trc;
    }

    if (rk_om->kind == CIV_OMEGA_IID && rk_om->kernel <= 0) {
        /* ranktest without robust/cluster/bw (default VCE, and kiefer, whose
           bw ivreghdfe sets after parsing): its Wald statistic is the
           Cragg-Donald statistic */
        *kp_f = *cd_f;
    } else {
        /* Kleibergen-Paap rk statistics with ranktest's S (robust, cluster,
           two-way, HAC/AC/Driscoll-Kraay with the Bartlett kernel): LM for
           idstat, Wald for widstat, converted as ivreghdfe does */
        ST_double lm = 0.0, wald = 0.0;
        ST_int lm_rc = civ_kp_rk(Y, K_endog, Zx, L, w, N, rk_om, 0, Gzy, &lm, NULL);
        /* never the iid Anderson LM under the Kleibergen-Paap label */
        *underid_stat = (lm_rc == 0) ? (rk_cluster ? lm : lm * lm_scale) : SV_missval;
        ST_int wald_rc = civ_kp_rk(Y, K_endog, Zx, L, w, N, rk_om, 1, Gzy, &wald, fs_wald);
        if (lm_rc == 920 || wald_rc == 920) trc = 920;
        *kp_f = SV_missval;   /* overwritten on success */
        if (wald_rc == 0) {
            if (rk_cluster) {
                ST_double G = (ST_double)rk_nclust;
                *kp_f = wald / (ST_double)(N_eff - 1) * (ST_double)df_resid_cl *
                        (G > 0 ? (G - 1.0) / G : 1.0) / (ST_double)L;
            } else {
                *kp_f = wald / (ST_double)N_eff * (ST_double)df_resid / (ST_double)L;
            }
        }
    }
    free(ZY); free(Gzy);
    return trc;
}

/*
    Compute Sargan/Hansen J overidentification test: J = g(e)' S^-1 g(e),
    g = Z'We, with the model's residuals (resid != NULL: the Sargan statistic
    when S is iid, and the J of efficient GMM2S / CUE) or with the residuals
    of efficient GMM for S (resid == NULL: the Hansen J of an inefficient
    2SLS / k-class fit, ivreg2's s_iegmm and s_liml).
*/
ST_retcode civreghdfe_compute_hansen_j(
    const ST_double *y,
    const ST_double *X_all,
    ST_int K_total,
    const ST_double *Z,
    ST_int K_iv,
    const ST_double *weights,
    ST_int weight_type,
    ST_int N,
    const ST_double *S,
    const ST_double *resid,
    const ST_double *ZtX,
    const ST_double *Zty,
    ST_double *J,
    ST_int *overid_df
)
{
    const ST_double *w = (weights && weight_type != 0) ? weights : NULL;
    *overid_df = K_iv - K_total;
    *J = 0.0;
    if (*overid_df <= 0) return 0;
    ST_double j = 0.0;
    ST_int rc = resid ? civ_j_direct(resid, Z, K_iv, w, N, S, &j)
                      : civ_gmm_eff_j(y, X_all, K_total, Z, K_iv, w, N, S, ZtX, Zty, &j);
    /* both fail only when memory runs out: missing, never 0 (p = 1) */
    if (rc != 0) {
        *J = SV_missval;
        return 920;
    }
    *J = j;
    return 0;
}

/*
    Compute Durbin-Wu-Hausman endogeneity test.
*/
ST_retcode civreghdfe_compute_dwh_test(
    const ST_double *y,
    const ST_double *X_all,
    const ST_double *XtX,
    const ST_double *Z,
    const ST_double *temp1,
    const ST_double *weights,
    ST_int weight_type,
    ST_int N,
    ST_double N_eff,
    ST_int K_exog,
    ST_int K_endog,
    ST_int K_iv,
    ST_int df_a,
    ST_double *endog_chi2,
    ST_double *endog_f,
    ST_int *endog_df
)
{
    ST_int K_total = K_exog + K_endog;
    ST_int i, j, k;

    *endog_chi2 = 0.0;
    *endog_f = 0.0;
    *endog_df = K_endog;

    if (K_endog <= 0) return 0;

    /* missing, never 0 (p = 1), unless computed below */
    *endog_chi2 = SV_missval;
    *endog_f = SV_missval;

    /* The augmented design is [X, v], X = [X_exog, X_endog] (X_all) and v the
       first-stage residuals X_endog - Z * pi: only v is formed, and of the
       cross products only those with v when the fit has X'WX; v_resid is the
       N-row buffer of the fitted values below */
    ST_int K_aug = K_total + K_endog;
    const ST_double *w = (weights && weight_type != 0) ? weights : NULL;
    ST_double *v_resid = (ST_double *)ctools_safe_malloc2((size_t)N, sizeof(ST_double));
    ST_double *v = (ST_double *)ctools_safe_malloc3((size_t)N, (size_t)K_endog, sizeof(ST_double));
    ST_double *XaXa = (ST_double *)calloc((size_t)K_aug * K_aug, sizeof(ST_double));
    ST_double *Xay = (ST_double *)calloc((size_t)K_aug, sizeof(ST_double));
    ST_double *part = (ST_double *)calloc((size_t)K_aug * K_aug, sizeof(ST_double));

    if (!v_resid || !v || !XaXa || !Xay || !part) {
        free(v_resid); free(v); free(XaXa); free(Xay); free(part);
        return 920;
    }
    ctools_matmul_xb(Z, N, K_iv, temp1 + (size_t)K_exog * K_iv, K_endog, v);
    for (ST_int e = 0; e < K_endog; e++) {
        const ST_double *x_e = X_all + (size_t)(K_exog + e) * N;
        ST_double *v_e = v + (size_t)e * N;
        #pragma omp parallel for schedule(static) if(N > 200000)
        for (i = 0; i < N; i++) v_e[i] = x_e[i] - v_e[i];
    }

    /* [X, v]'W[X, v] */
    if (XtX) memcpy(part, XtX, (size_t)K_total * K_total * sizeof(ST_double));
    else civ_cross(X_all, K_total, X_all, K_total, w, N, part);
    for (j = 0; j < K_total; j++)
        memcpy(XaXa + (size_t)j * K_aug, part + (size_t)j * K_total, (size_t)K_total * sizeof(ST_double));
    civ_cross(X_all, K_total, v, K_endog, w, N, part);
    for (j = 0; j < K_endog; j++)
        for (i = 0; i < K_total; i++)
            XaXa[(size_t)(K_total + j) * K_aug + i] = XaXa[(size_t)i * K_aug + K_total + j] =
                part[(size_t)j * K_total + i];
    civ_cross(v, K_endog, v, K_endog, w, N, part);
    for (j = 0; j < K_endog; j++)
        for (i = 0; i < K_endog; i++)
            XaXa[(size_t)(K_total + j) * K_aug + K_total + i] = part[(size_t)j * K_endog + i];
    free(part);

    /* [X, v]'W y */
    civ_cross(X_all, K_total, y, 1, w, N, Xay);
    civ_cross(v, K_endog, y, 1, w, N, Xay + K_total);

    /* Solve for augmented OLS coefficients */
    ST_double *XaXa_L = (ST_double *)calloc(K_aug * K_aug, sizeof(ST_double));
    ST_double *XaXa_inv = (ST_double *)calloc(K_aug * K_aug, sizeof(ST_double));
    ST_double *beta_aug = (ST_double *)calloc(K_aug, sizeof(ST_double));
    ST_retcode trc = (XaXa_L && XaXa_inv && beta_aug) ? 0 : 920;

    if (XaXa_L && XaXa_inv && beta_aug) {
        memcpy(XaXa_L, XaXa, K_aug * K_aug * sizeof(ST_double));
        if (ctools_cholesky(XaXa_L, K_aug) == 0 &&
            (trc = ctools_stata_rc(ctools_invert_from_cholesky(XaXa_L, K_aug, XaXa_inv))) == 0) {

            /* beta_aug = XaXa_inv * Xay */
            for (i = 0; i < K_aug; i++) {
                ST_double sum = 0.0;
                for (k = 0; k < K_aug; k++) {
                    sum += XaXa_inv[k * K_aug + i] * Xay[k];
                }
                beta_aug[i] = sum;
            }

            /* Compute residuals and sigma^2: the fitted values accumulated
               over the columns in order, then the weighted squares of the
               residuals summed over fixed blocks of rows (civ_block_sum) */
            ctools_matmul_xb(X_all, N, K_total, beta_aug, 1, v_resid);
            ctools_matvec_add(v, N, K_endog, beta_aug + K_total, v_resid);
            #pragma omp parallel for schedule(static) if(N > 200000)
            for (i = 0; i < N; i++) {
                ST_double r = y[i] - v_resid[i];
                v_resid[i] = (w ? w[i] : 1.0) * r * r;
            }
            ST_double sse_aug = civ_block_sum(v_resid, N, 0, 0.0);

            ST_double df_aug = N_eff - K_aug - df_a;
            if (df_aug <= 0) df_aug = 1;
            ST_double sigma2_aug = sse_aug / df_aug;

            /* gamma = beta_aug[K_total:K_aug-1] */
            ST_double *gamma = beta_aug + K_total;

            /* The v block of (X_aug'W X_aug)^-1 and its inverse: the Wald
               statistic of gamma, chi2 = gamma' [inv_vv]^-1 gamma / s^2 */
            ST_double *XaXa_vv = (ST_double *)calloc(K_endog * K_endog, sizeof(ST_double));
            ST_double *vv_inv = (ST_double *)calloc(K_endog * K_endog, sizeof(ST_double));
            if (XaXa_vv && vv_inv) {
                for (j = 0; j < K_endog; j++) {
                    for (i = 0; i < K_endog; i++) {
                        XaXa_vv[j * K_endog + i] = XaXa_inv[(K_total + j) * K_aug + (K_total + i)];
                    }
                }
                stata_retcode vv_rc = STATA_ERR_INVALID_INPUT;
                if (ctools_cholesky(XaXa_vv, K_endog) == 0)
                    vv_rc = ctools_invert_from_cholesky(XaXa_vv, K_endog, vv_inv);
                if (vv_rc == STATA_ERR_MEMORY) trc = 920;
                if (vv_rc == STATA_OK) {
                    ST_double quad = 0.0;
                    for (j = 0; j < K_endog; j++) {
                        ST_double sum = 0.0;
                        for (i = 0; i < K_endog; i++) {
                            sum += vv_inv[j * K_endog + i] * gamma[i];
                        }
                        quad += gamma[j] * sum;
                    }
                    *endog_chi2 = quad / sigma2_aug;
                    *endog_f = (*endog_chi2) / K_endog;
                }
            } else {
                trc = 920;
            }
            free(XaXa_vv);
            free(vv_inv);
        }
    }

    free(v_resid);
    free(v);
    free(XaXa);
    free(Xay);
    free(XaXa_L);
    free(XaXa_inv);
    free(beta_aug);
    return trc;
}

/*
    Compute C-statistic for testing instrument orthogonality (ivreg2's
    orthog()): C = J - J_r, where J_r is the efficient GMM J of the model
    without the tested instruments, weighted by the corresponding block of
    the full model's S, as ivreg2 passes smatrix() to its restricted fit.
    With the iid S = sigma^2 Z'WZ this is the difference of Sargan
    statistics that both use the full model's sigma^2.
*/
ST_retcode civreghdfe_compute_cstat(
    const ST_double *y,
    const ST_double *X_all,
    ST_int K_total,
    const ST_double *Z,
    ST_int K_iv,
    ST_int K_exog,
    const ST_double *weights,
    ST_int weight_type,
    ST_int N,
    const ST_double *S,
    ST_double J_full,
    const ST_int *orthog_indices,
    ST_int n_orthog_excl,
    const ST_int *orthog_x,
    ST_int n_orthog_x,
    ST_double *cstat,
    ST_int *cstat_df
)
{
    const ST_double *w = (weights && weight_type != 0) ? weights : NULL;
    ST_int n_orthog = n_orthog_excl + n_orthog_x;
    ST_int K_rest = K_iv - n_orthog;  /* Instruments not being tested */

    *cstat = 0.0;
    *cstat_df = n_orthog;

    /* A restricted model that is not identified has no C statistic (ivreg2
       posts 0, as when its recursive call fails with r(481)) */
    if (n_orthog <= 0 || K_rest < K_total) return 0;

    /* missing, never 0 (p = 1), unless computed below; no C without J */
    *cstat = SV_missval;
    if (!(J_full < SV_missval)) return 0;

    /* Keep mask: the tested columns are distinct, in-range excluded
       instruments (mapped in civreghdfe_impl.c); refuse anything else */
    ST_int *keep = (ST_int *)malloc((size_t)K_iv * sizeof(ST_int));
    if (!keep) return 920;
    for (ST_int k = 0; k < K_iv; k++) keep[k] = 1;
    ST_int n_masked = 0;
    for (ST_int i = 0; i < n_orthog_excl; i++) {
        ST_int idx = orthog_indices[i] - 1;
        if (idx >= 0 && idx < K_iv - K_exog && keep[K_exog + idx]) {
            keep[K_exog + idx] = 0;
            n_masked++;
        }
    }
    /* included instruments (ivreg2 treats them as endogenous in the
       restricted model: they stay regressors and leave Z) */
    for (ST_int i = 0; i < n_orthog_x; i++) {
        ST_int idx = orthog_x[i] - 1;
        if (idx >= 0 && idx < K_exog && keep[idx]) {
            keep[idx] = 0;
            n_masked++;
        }
    }
    ST_double *Zr = NULL, *Srr = NULL;
    ST_retcode trc = 0;
    if (n_masked == n_orthog) {
        Zr = (ST_double *)ctools_safe_malloc3((size_t)N, (size_t)K_rest, sizeof(ST_double));
        Srr = (ST_double *)calloc((size_t)K_rest * K_rest, sizeof(ST_double));
        if (!Zr || !Srr) trc = 920;
    }
    if (Zr && Srr) {
        /* Z_r and S_rr: the retained instruments and their block of S */
        ST_int a = 0;
        for (ST_int k = 0; k < K_iv; k++) {
            if (!keep[k]) continue;
            memcpy(Zr + (size_t)a * N, Z + (size_t)k * N, (size_t)N * sizeof(ST_double));
            ST_int b = 0;
            for (ST_int k2 = 0; k2 < K_iv; k2++) {
                if (!keep[k2]) continue;
                Srr[(size_t)b * K_rest + a] = S[(size_t)k2 * K_iv + k];
                b++;
            }
            a++;
        }
        ST_double Jr = 0.0;
        if (civ_gmm_eff_j(y, X_all, K_total, Zr, K_rest, w, N, Srr, NULL, NULL, &Jr) == 0) {
            *cstat = J_full - Jr;
            if (*cstat < 0) *cstat = 0;
        } else {
            trc = 920;   /* civ_gmm_eff_j fails only when memory runs out */
        }
    }
    free(keep); free(Zr); free(Srr);
    return trc;
}

/*
    Compute endogeneity test for a subset of endogenous regressors (ivreg2's
    endog()): the C statistic of the model that treats the tested regressors
    as exogenous (they join the instruments). That model is re-estimated
    with the same estimator (2SLS, LIML or GMM2S, as ivreg2 passes liml and
    gmm2s but not cue or kclass) and the S structure in om; its own S comes
    from its residuals (GMM2S: its first step), and
      stat = J_exog - J_r,
    J_r = efficient GMM J of the original model weighted by the block of
    the exogenous model's S for the original instruments. With the iid S
    both J's use the exogenous model's sigma^2.
*/
ST_retcode civreghdfe_compute_endogtest_subset(
    const ST_double *y,
    const ST_double *X_all,
    const ST_double *Z,
    ST_int N,
    const ST_double *weights,
    ST_int weight_type,
    ST_int K_exog,
    ST_int K_endog,
    ST_int K_iv,
    ST_int est_type,
    const civ_omega *om,
    const ST_int *endogtest_indices,
    ST_int n_endogtest,
    ST_double *endogtest_stat,
    ST_int *endogtest_df
)
{
    const ST_double *w = (weights && weight_type != 0) ? weights : NULL;
    ST_int K_total = K_exog + K_endog;
    ST_int K_aug = K_iv + n_endogtest;
    ST_int iid = (om->kind == CIV_OMEGA_IID && om->kernel <= 0);

    *endogtest_stat = 0.0;
    *endogtest_df = n_endogtest;

    if (n_endogtest <= 0 || n_endogtest > K_endog) return 0;

    /* missing, never 0 (p = 1), unless computed below */
    *endogtest_stat = SV_missval;
    ST_retcode trc = 920;   /* until the work arrays exist */

    const ST_double *X_endog = X_all + (size_t)N * K_exog;
    ST_double *Z_aug = (ST_double *)ctools_safe_malloc3((size_t)N, (size_t)K_aug, sizeof(ST_double));
    ST_double *e = (ST_double *)ctools_safe_malloc2((size_t)N, sizeof(ST_double));
    ST_double *S_aug = (ST_double *)calloc((size_t)K_aug * K_aug, sizeof(ST_double));
    ST_double *S_r = (ST_double *)calloc((size_t)K_iv * K_iv, sizeof(ST_double));
    ST_double *ZZ = (ST_double *)calloc((size_t)K_aug * K_aug, sizeof(ST_double));
    ST_double *ZX = (ST_double *)calloc((size_t)K_aug * K_total, sizeof(ST_double));
    ST_double *Zy = (ST_double *)calloc((size_t)K_aug, sizeof(ST_double));
    ST_double *A = (ST_double *)calloc((size_t)K_aug * K_total, sizeof(ST_double));
    ST_double *XkX = (ST_double *)calloc((size_t)K_total * K_total, sizeof(ST_double));
    ST_double *b = (ST_double *)calloc((size_t)K_total, sizeof(ST_double));
    ST_double *X_ex = NULL, *X_en = NULL;
    ST_double kclass = 1.0, J_aug = 0.0, J_r = 0.0;
    if (!Z_aug || !e || !S_aug || !S_r || !ZZ || !ZX || !Zy || !A || !XkX || !b)
        goto endogtest_cleanup;
    trc = 0;

    /* Z_aug = [Z, tested endogenous regressors] (distinct, in range: a
       repeated column would make Z_aug singular) */
    ctools_copy_doubles(Z_aug, Z, (size_t)N * K_iv);
    for (ST_int t = 0; t < n_endogtest; t++) {
        ST_int idx = endogtest_indices[t] - 1;
        if (idx < 0 || idx >= K_endog) goto endogtest_cleanup;
        for (ST_int u = 0; u < t; u++)
            if (endogtest_indices[u] - 1 == idx) goto endogtest_cleanup;
        ctools_copy_doubles(Z_aug + (size_t)(K_iv + t) * N, X_endog + (size_t)idx * N, (size_t)N);
    }

    /* k-class fit of the exogenous model: k = 1 (2SLS, and GMM2S's first
       step) or its LIML lambda (tested regressors exogenous) */
    if (est_type == 1 && K_aug > K_total) {
        ST_int K_en = K_endog - n_endogtest, K_ex = K_exog + n_endogtest;
        X_ex = (ST_double *)ctools_safe_malloc3((size_t)N, (size_t)K_ex, sizeof(ST_double));
        X_en = (ST_double *)ctools_safe_malloc3((size_t)N, (size_t)(K_en > 0 ? K_en : 1), sizeof(ST_double));
        if (!X_ex || !X_en) { trc = 920; goto endogtest_cleanup; }
        if (K_exog > 0) ctools_copy_doubles(X_ex, X_all, (size_t)N * K_exog);
        ctools_copy_doubles(X_ex + (size_t)N * K_exog, Z_aug + (size_t)N * K_iv, (size_t)N * n_endogtest);
        ST_int ne = 0;
        for (ST_int k = 0; k < K_endog; k++) {
            ST_int tested = 0;
            for (ST_int t = 0; t < n_endogtest; t++) if (endogtest_indices[t] - 1 == k) tested = 1;
            if (!tested) ctools_copy_doubles(X_en + (size_t)(ne++) * N, X_endog + (size_t)k * N, (size_t)N);
        }
        kclass = civreghdfe_compute_liml_lambda(y, X_en, X_ex, Z_aug, weights, weight_type,
                                                N, K_ex, K_en, K_aug);
        if (isnan(kclass)) { trc = 920; goto endogtest_cleanup; }   /* memory */
    }
    civ_cross(Z_aug, K_aug, Z_aug, K_aug, w, N, ZZ);
    civ_cross(Z_aug, K_aug, X_all, K_total, w, N, ZX);
    civ_cross(Z_aug, K_aug, y, 1, w, N, Zy);
    memcpy(A, ZX, (size_t)K_aug * K_total * sizeof(ST_double));
    /* civ_sym_solve, civ_omega_build and the J helpers below fail only when
       memory runs out */
    trc = 920;
    if (civ_sym_solve(ZZ, K_aug, A, K_total, A) != 0) goto endogtest_cleanup;   /* (Z'Z)^-1 Z'X */
    /* XkX = (1-k) X'WX + k X'Pz X, b = (1-k) X'Wy + k X'Pz y */
    if (kclass != 1.0) {
        civ_cross(X_all, K_total, X_all, K_total, w, N, XkX);
        civ_cross(X_all, K_total, y, 1, w, N, b);
    }
    for (ST_int c = 0; c < K_total; c++) {
        for (ST_int r = 0; r < K_total; r++) {
            ST_double s = 0.0;
            for (ST_int l = 0; l < K_aug; l++) s += ZX[(size_t)r * K_aug + l] * A[(size_t)c * K_aug + l];
            XkX[(size_t)c * K_total + r] = (1.0 - kclass) * XkX[(size_t)c * K_total + r] + kclass * s;
        }
        ST_double s = 0.0;
        for (ST_int l = 0; l < K_aug; l++) s += A[(size_t)c * K_aug + l] * Zy[l];
        b[c] = (1.0 - kclass) * b[c] + kclass * s;
    }
    if (civ_sym_solve(XkX, K_total, b, 1, b) != 0) goto endogtest_cleanup;
    ctools_matmul_xb(X_all, N, K_total, b, 1, e);
    ST_int row;
    #pragma omp parallel for schedule(static) if(N > 200000)
    for (row = 0; row < N; row++) e[row] = y[row] - e[row];

    /* The exogenous model's S and J: iid Sargan with its sigma^2; otherwise
       the efficient GMM J (GMM2S's own J, or the 2SLS/LIML Hansen J) */
    if (civ_omega_build(om, e, 1, Z_aug, K_aug, S_aug) != 0) goto endogtest_cleanup;
    /* ivreg2 reports no C statistic when that S is rank deficient */
    if (!iid) {
        ST_int rank_aug = civ_sym_rank(S_aug, K_aug, 1.0 / om->N_eff);
        if (rank_aug < 0) goto endogtest_cleanup;
        if (rank_aug < K_aug) {
            *endogtest_stat = SV_missval;
            trc = 0;
            goto endogtest_cleanup;
        }
    }
    if ((iid ?civ_j_direct(e, Z_aug, K_aug, w, N, S_aug, &J_aug)
             : civ_gmm_eff_j(y, X_all, K_total, Z_aug, K_aug, w, N, S_aug, NULL, NULL, &J_aug)) != 0)
        goto endogtest_cleanup;

    /* Original model, efficient GMM with the Z block of S_aug */
    for (ST_int c = 0; c < K_iv; c++)
        memcpy(S_r + (size_t)c * K_iv, S_aug + (size_t)c * K_aug, (size_t)K_iv * sizeof(ST_double));
    if (civ_gmm_eff_j(y, X_all, K_total, Z, K_iv, w, N, S_r, NULL, NULL, &J_r) != 0) goto endogtest_cleanup;

    *endogtest_stat = J_aug - J_r;
    if (*endogtest_stat < 0) *endogtest_stat = 0;
    trc = 0;

endogtest_cleanup:
    free(Z_aug); free(e); free(S_aug); free(S_r); free(ZZ);
    free(ZX); free(Zy); free(A); free(XkX); free(b); free(X_ex); free(X_en);
    return trc;
}

/*
    Compute instrument redundancy test (ivreghdfe's redundant()): ranktest's
    LM test of H0: rank = 0 for the tested instruments Z_t and the
    endogenous regressors Y, both with the included exogenous regressors and
    the other excluded instruments partialled out:
      stat = vec(Z_t'WY)' S^-1 vec(Z_t'WY), S = m_omega(e = Y, Z = Z_t)
    With the iid S this is N times the sum of the squared canonical
    correlations.
*/
ST_retcode civreghdfe_compute_redundant(
    const ST_double *X_endog,
    const ST_double *Z,
    ST_int N,
    const ST_double *weights,
    ST_int weight_type,
    ST_int K_exog,
    ST_int K_endog,
    ST_int K_iv,
    const civ_omega *om,
    const ST_int *redund_indices,
    ST_int n_redund,
    ST_double *redund_stat,
    ST_int *redund_df
)
{
    const ST_double *w = (weights && weight_type != 0) ? weights : NULL;
    ST_int K_rest = K_iv - n_redund;
    ST_int D = K_endog * n_redund;

    *redund_stat = 0.0;
    *redund_df = D;

    if (n_redund <= 0 || K_endog <= 0 || K_rest < K_exog) return 0;

    /* missing, never 0 (p = 1), unless computed below */
    *redund_stat = SV_missval;
    ST_retcode trc = 920;   /* until the work arrays exist */

    ST_int *test = (ST_int *)calloc((size_t)K_iv, sizeof(ST_int));
    ST_double *Z_rest = (ST_double *)ctools_safe_malloc3((size_t)N, (size_t)(K_rest > 0 ? K_rest : 1), sizeof(ST_double));
    ST_double *Z_test = (ST_double *)ctools_safe_malloc3((size_t)N, (size_t)n_redund, sizeof(ST_double));
    ST_double *Y = (ST_double *)ctools_safe_malloc3((size_t)N, (size_t)K_endog, sizeof(ST_double));
    ST_double *g = (ST_double *)calloc((size_t)D * 2, sizeof(ST_double));
    ST_double *S = (ST_double *)calloc((size_t)D * D, sizeof(ST_double));
    if (!test || !Z_rest || !Z_test || !Y || !g || !S) goto redund_cleanup;
    trc = 0;

    /* Tested columns: distinct, in-range excluded instruments (mapped in
       civreghdfe_impl.c); refuse anything else */
    ST_int n_masked = 0;
    for (ST_int i = 0; i < n_redund; i++) {
        ST_int idx = redund_indices[i] - 1;
        if (idx >= 0 && idx < K_iv - K_exog && !test[K_exog + idx]) {
            test[K_exog + idx] = 1;
            n_masked++;
        }
    }
    if (n_masked != n_redund) goto redund_cleanup;
    /* civ_partial_cols, civ_omega_build and civ_sym_solve fail only when
       memory runs out */
    trc = 920;

    ST_int ir = 0, it = 0;
    for (ST_int k = 0; k < K_iv; k++) {
        ST_double *dst = test[k] ? Z_test + (size_t)(it++) * N : Z_rest + (size_t)(ir++) * N;
        memcpy(dst, Z + (size_t)k * N, (size_t)N * sizeof(ST_double));
    }
    if (civ_partial_cols(X_endog, K_endog, Z_rest, K_rest, w, N, Y) != 0 ||
        civ_partial_cols(Z_test, n_redund, Z_rest, K_rest, w, N, Z_test) != 0)
        goto redund_cleanup;
    civ_standardize_cols(Y, K_endog, N, NULL);
    civ_standardize_cols(Z_test, n_redund, N, NULL);

    /* g = vec(Z_t'WY), index k*n_redund + l, as the moments e_k z_l */
    for (ST_int k = 0; k < K_endog; k++)
        civ_zwe(Z_test, n_redund, Y + (size_t)k * N, w, N, g + (size_t)k * n_redund);
    if (civ_omega_build(om, Y, K_endog, Z_test, n_redund, S) != 0) goto redund_cleanup;
    if (civ_sym_solve(S, D, g, 1, g + D) != 0) goto redund_cleanup;
    ST_double q = 0.0;
    for (ST_int d = 0; d < D; d++) q += g[d] * g[D + d];
    *redund_stat = q;
    trc = 0;

redund_cleanup:
    free(test); free(Z_rest); free(Z_test); free(Y); free(g); free(S);
    return trc;
}
