#include "ctools_linalg.h"
/*
 * ctools_ols.c
 *
 * Shared OLS utilities: Cholesky decomposition, matrix inversion,
 * precision arithmetic, dot products, collinearity detection.
 * Used by both creghdfe and civreghdfe.
 * Part of the ctools Stata plugin suite.
 */

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "ctools_ols.h"
#include "ctools_invsym.h"
#include "ctools_config.h"
#include "ctools_unroll.h"

#ifdef _OPENMP
#include <omp.h>
#endif

/* ========================================================================
 * Cholesky decomposition: A = L * L' (in-place, returns L in lower triangle)
 * ======================================================================== */

ST_int ctools_cholesky(ST_double *A, ST_int n)
{
    if (n == 0) return STATA_OK;
    if (!A || n < 0) return STATA_ERR_INVALID_INPUT;
    ST_int i, j, k;

    for (j = 0; j < n; j++) {
        ST_double sum = A[(size_t)j * n + j];
        for (k = 0; k < j; k++) {
            sum -= A[(size_t)j * n + k] * A[(size_t)j * n + k];
        }
        if (!isfinite(sum) || sum <= 0.0) return STATA_ERR_SINGULAR;  /* Not positive definite */
        A[(size_t)j * n + j] = sqrt(sum);

        for (i = j + 1; i < n; i++) {
            sum = A[(size_t)i * n + j];
            for (k = 0; k < j; k++) {
                sum -= A[(size_t)i * n + k] * A[(size_t)j * n + k];
            }
            A[(size_t)i * n + j] = sum / A[(size_t)j * n + j];
        }
    }

    /* Zero upper triangle */
    for (i = 0; i < n; i++) {
        for (j = i + 1; j < n; j++) {
            A[(size_t)i * n + j] = 0.0;
        }
    }

    return 0;
}

/* ========================================================================
 * Matrix inversion via Cholesky (for positive definite matrices)
 * Input: L (lower triangular Cholesky factor)
 * Output: inv (inverse of L*L')
 * ======================================================================== */

ST_int ctools_invert_from_cholesky(const ST_double *L, ST_int n, ST_double *inv)
{
    if (n == 0) return STATA_OK;
    if (!L || !inv || n < 0) return STATA_ERR_INVALID_INPUT;
    ST_int i, j, k;
    ST_double *L_inv = (ST_double *)ctools_safe_calloc3((size_t)n, (size_t)n, sizeof(ST_double));

    if (!L_inv) return STATA_ERR_MEMORY;

    /* Invert L (lower triangular) */
    for (i = 0; i < n; i++) {
        L_inv[(size_t)i * n + i] = 1.0 / L[(size_t)i * n + i];
        for (j = i + 1; j < n; j++) {
            ST_double sum = 0.0;
            for (k = i; k < j; k++) {
                sum -= L[(size_t)j * n + k] * L_inv[(size_t)k * n + i];
            }
            L_inv[(size_t)j * n + i] = sum / L[(size_t)j * n + j];
        }
    }

    /* Compute inv = L_inv' * L_inv */
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            inv[(size_t)i * n + j] = 0.0;
            for (k = (i > j ? i : j); k < n; k++) {
                inv[(size_t)i * n + j] += L_inv[(size_t)k * n + i] * L_inv[(size_t)k * n + j];
            }
        }
    }

    free(L_inv);
    return 0;
}

/* ========================================================================
 * Solve linear system Ax = b using Cholesky decomposition
 * ======================================================================== */

ST_int ctools_solve_cholesky(const ST_double *A, const ST_double *b, ST_int n, ST_double *x)
{
    if (n == 0) return STATA_OK;
    if (!A || !b || !x || n < 0) return STATA_ERR_INVALID_INPUT;
    ST_double *L = (ST_double *)ctools_safe_malloc3((size_t)n, (size_t)n, sizeof(ST_double));
    ST_double *y = (ST_double *)ctools_safe_malloc2((size_t)n, sizeof(ST_double));

    if (!L || !y) {
        free(L);
        free(y);
        return STATA_ERR_MEMORY;
    }

    memcpy(L, A, (size_t)n * (size_t)n * sizeof(ST_double));

    stata_retcode status = ctools_cholesky(L, n);
    if (status != STATA_OK) {
        free(L);
        free(y);
        return status;
    }

    ctools_solve_lower_factor(L, b, n, y);
    ctools_solve_lower_transpose(L, y, n, x);

    free(L);
    free(y);
    return 0;
}

/* ========================================================================
 * Compensated (Kahan) products: every product enters with its exact error.
 * Near-quad-precision accumulation for OLS numerical stability.
 * ======================================================================== */

/* (s, c) += x * y: the running sum in s; in c the rounding errors of the
 * additions and of the products */
#define KAHAN_STEP(s, c, x, y, fused)                                                              \
    do {                                                                                           \
        const ST_double p_ = (x) * (y);                                                            \
        const ST_double pe_ =                                                                      \
            (fused) ? __builtin_fma((x), (y), -p_) : CTOOLS_PROD_ERR((x), (y), p_);                \
        const ST_double t_ = (s) + p_;                                                             \
        const ST_double v_ = t_ - (s);                                                             \
        const ST_double te_ = ((s) - (t_ - v_)) + (p_ - v_);                                       \
        (c) += te_ + pe_;                                                                          \
        (s) = t_;                                                                                  \
    } while (0)

/* n rows of x against nr (1 to 4) right-hand columns. The sums advance
 * together, which keeps up to four dependency chains in flight instead of
 * one; each is the sequential sum over the rows. sc holds (s, c) per
 * right-hand column and is continued, not reset. */
static CTOOLS_INLINE void kahan_rows_body(const int fused, const int nr, const ST_double *x,
                                          const ST_double *const *r, ST_int n, ST_double *sc)
{
    const ST_double *r0 = r[0], *r1 = r[nr > 1 ? 1 : 0];
    const ST_double *r2 = r[nr > 2 ? 2 : 0], *r3 = r[nr > 3 ? 3 : 0];
    ST_double s0 = sc[0], c0 = sc[1];
    ST_double s1 = nr > 1 ? sc[2] : 0.0, c1 = nr > 1 ? sc[3] : 0.0;
    ST_double s2 = nr > 2 ? sc[4] : 0.0, c2 = nr > 2 ? sc[5] : 0.0;
    ST_double s3 = nr > 3 ? sc[6] : 0.0, c3 = nr > 3 ? sc[7] : 0.0;

    for (ST_int i = 0; i < n; i++) {
        const ST_double xi = x[i];
        KAHAN_STEP(s0, c0, xi, r0[i], fused);
        if (nr > 1) KAHAN_STEP(s1, c1, xi, r1[i], fused);
        if (nr > 2) KAHAN_STEP(s2, c2, xi, r2[i], fused);
        if (nr > 3) KAHAN_STEP(s3, c3, xi, r3[i], fused);
    }
    sc[0] = s0; sc[1] = c0;
    if (nr > 1) { sc[2] = s1; sc[3] = c1; }
    if (nr > 2) { sc[4] = s2; sc[5] = c2; }
    if (nr > 3) { sc[6] = s3; sc[7] = c3; }
}

#define KAHAN_ROWS_PARAMS (const ST_double *x, const ST_double *const *r, ST_int n, ST_double *sc)
#define KAHAN_ROWS(nr)                                                                             \
    static CTOOLS_INLINE void kahan_rows##nr##_body(const int fused, const ST_double *x,           \
                                                    const ST_double *const *r, ST_int n,           \
                                                    ST_double *sc)                                 \
    {                                                                                              \
        kahan_rows_body(fused, nr, x, r, n, sc);                                                   \
    }                                                                                              \
    CTOOLS_FMA_VARIANTS_VOID(static, kahan_rows##nr, KAHAN_ROWS_PARAMS, x, r, n, sc)
KAHAN_ROWS(1)
KAHAN_ROWS(2)
KAHAN_ROWS(3)
KAHAN_ROWS(4)

static void kahan_rows(int nr, const ST_double *x, const ST_double *const *r, ST_int n,
                       ST_double *sc)
{
    switch (nr) {
    case 1: kahan_rows1(x, r, n, sc); break;
    case 2: kahan_rows2(x, r, n, sc); break;
    case 3: kahan_rows3(x, r, n, sc); break;
    default: kahan_rows4(x, r, n, sc); break;
    }
}

void ctools_kahan_continue(const ST_double *x, const ST_double *y, ST_int n, ST_double *sc)
{
    const ST_double *r[1] = {y};
    kahan_rows1(x, r, n, sc);
}

ST_double kahan_dot(const ST_double * RESTRICT x,
                    const ST_double * RESTRICT y,
                    ST_int N)
{
    ST_double sc[2] = {0.0, 0.0};
    const ST_double *r[1] = {y};

    kahan_rows1(x, r, N, sc);
    return sc[0] + sc[1];
}

/* ------------------------------------------------------------------------
 * ctools_kahan_cross: X'X and X'y, compensated, blocked and in parallel
 *
 * The pairs of left column j are (x_j, y) when y is given, then (x_j, x_k)
 * for k = j .. K-1, in that order: the right-hand columns of x_j, taken
 * four at a time.
 * ------------------------------------------------------------------------ */

/* Rows per pass inside a block of the block arrangement: the columns of
 * that many rows stay in the cache while every pair is taken. The sums are
 * continued from pass to pass, so this changes no result. */
#define CTOOLS_KAHAN_ROWS 2048
/* Blocks summed at once by the block arrangement, and the (s, c) pairs it
 * may keep per block: beyond that the column arrangement runs */
#define CTOOLS_KAHAN_WAVE 64
#define CTOOLS_KAHAN_PAIRS ((size_t)1 << 16)
/* Element products below which the work stays on the calling thread */
#define CTOOLS_KAHAN_PARALLEL 400000.0

static inline const ST_double *kahan_cross_rhs(const ST_double *X, const ST_double *y, ST_int N,
                                               ST_int j, ST_int rhs)
{
    if (y) {
        if (rhs == 0) return y;
        rhs--;
    }
    return X + (size_t)(j + rhs) * N;
}

/* Where the sums go: doubles (X'X in both triangles, and X'y), or the upper
 * triangle of X'X in long double. shift: the columns are read as
 * x_k + shift[k] for k < K - 1 and column K - 1 is the constant 1 (X then
 * holds K - 1 columns; no y) */
typedef struct {
    ST_double *xtx, *xty;
    long double *wide;
    int has_y;
    ST_int K;
    const ST_double *shift;
    ST_double *yty; /* with y: also y'y, in the same pass; or NULL */
} kahan_cross_out;

/* The pair's value is hi + lo */
static inline void kahan_cross_store(const kahan_cross_out *o, ST_int j, ST_int rhs, ST_double hi,
                                     ST_double lo)
{
    if (o->has_y) {
        if (rhs == 0) {
            o->xty[j] = hi + lo;
            return;
        }
        rhs--;
    }
    const ST_int k = j + rhs;
    if (o->wide) {
        o->wide[(size_t)j * o->K + k] = (long double)hi + (long double)lo;
        return;
    }
    const ST_double value = hi + lo;
    o->xtx[(size_t)j * o->K + k] = value;
    o->xtx[(size_t)k * o->K + j] = value;
}

/* Rows at .. at+rows-1 of column k of the shifted columns, into buf */
static inline const ST_double *kahan_shifted_column(const ST_double *X, const ST_double *shift,
                                                    ST_int N, ST_int K, ST_int k, size_t at,
                                                    ST_int rows, ST_double *buf)
{
    if (k == K - 1) {
        for (ST_int i = 0; i < rows; i++) buf[i] = 1.0;
    } else {
        const ST_double *x = X + (size_t)k * N + at;
        const ST_double m = shift[k];
        for (ST_int i = 0; i < rows; i++) buf[i] = x[i] + m;
    }
    return buf;
}

/* kahan_cross_rows() for shifted columns: each block's columns are formed
 * in buffers first (the values a stored matrix of them would hold) */
static __attribute__((noinline)) void kahan_cross_rows_shifted(
    const ST_double *X, const ST_double *shift, const ST_double *w, ST_int N, ST_int K, ST_int j,
    ST_int t, int n_now, size_t lo, ST_int len, ST_double *sc)
{
    ST_double buf[5][CTOOLS_KAHAN_ROWS];
    const ST_double *r[4];

    for (ST_int r0 = 0; r0 < len; r0 += CTOOLS_KAHAN_ROWS) {
        const ST_int rows = (len - r0 < CTOOLS_KAHAN_ROWS) ? len - r0 : CTOOLS_KAHAN_ROWS;
        const size_t at = lo + (size_t)r0;
        const ST_double *x = kahan_shifted_column(X, shift, N, K, j, at, rows, buf[4]);
        for (int q = 0; q < n_now; q++)
            r[q] = kahan_shifted_column(X, shift, N, K, j + t + q, at, rows, buf[q]);
        if (w) {
            const ST_double *wi = w + at;
            for (ST_int i = 0; i < rows; i++) buf[4][i] = wi[i] * x[i];
        }
        kahan_rows(n_now, x, r, rows, sc);
    }
}

/* Rows lo .. lo+len-1 of left column j against its right-hand columns
 * t .. t+n_now-1, the (s, c) pairs in sc continued. With w the left column
 * is w[i] * x_j[i], rounded before it is multiplied. */
static inline void kahan_cross_rows(const ST_double *X, const ST_double *y, const ST_double *w,
                                    ST_int N, ST_int j, ST_int t, int n_now, size_t lo, ST_int len,
                                    ST_double *sc)
{
    ST_double wx[CTOOLS_KAHAN_ROWS];
    const ST_double *col[4], *r[4];

    for (int q = 0; q < n_now; q++) col[q] = kahan_cross_rhs(X, y, N, j, t + q);
    for (ST_int r0 = 0; r0 < len; r0 += CTOOLS_KAHAN_ROWS) {
        const ST_int rows = (len - r0 < CTOOLS_KAHAN_ROWS) ? len - r0 : CTOOLS_KAHAN_ROWS;
        const size_t at = lo + (size_t)r0;
        const ST_double *x = X + (size_t)j * N + at;
        if (w) {
            const ST_double *wi = w + at;
            for (ST_int i = 0; i < rows; i++) wx[i] = wi[i] * x[i];
            x = wx;
        }
        for (int q = 0; q < n_now; q++) r[q] = col[q] + at;
        kahan_rows(n_now, x, r, rows, sc);
    }
}

/* ------------------------------------------------------------------------
 * The packed form of the passes below: a few hundred rows of all the columns
 * are stored row by row, the right-hand columns of a left column then being
 * neighbours whose chains share vector registers (nearly twice the speed of
 * four separate columns). Every pair's sum still takes its rows in order, so
 * the results are those of kahan_rows() bit for bit.
 * ------------------------------------------------------------------------ */

/* Doubles of a pack (it stays in the first-level cache) and its rows */
#define CTOOLS_KAHAN_PACK 8192
#define CTOOLS_KAHAN_PACK_MOST 512
#define CTOOLS_KAHAN_PACK_LEAST 32

/* n rows of x against wd neighbouring columns of a pack of row length ld:
 * the sums s and their errors c are continued */
static CTOOLS_INLINE void kahan_pack_body(const int fused, const int wd, const ST_double *x,
                                          const ST_double *r, ST_int ld, ST_int n, ST_double *sum,
                                          ST_double *err)
{
    ST_double s[8], c[8];
    for (int l = 0; l < wd; l++) {
        s[l] = sum[l];
        c[l] = err[l];
    }
    for (ST_int i = 0; i < n; i++) {
        const ST_double xi = x[i];
        const ST_double *ri = r + (size_t)i * ld;
        for (int l = 0; l < wd; l++) KAHAN_STEP(s[l], c[l], xi, ri[l], fused);
    }
    for (int l = 0; l < wd; l++) {
        sum[l] = s[l];
        err[l] = c[l];
    }
}

#define KAHAN_PACK_PARAMS                                                                          \
    (const ST_double *x, const ST_double *r, ST_int ld, ST_int n, ST_double *sum, ST_double *err)
#define KAHAN_PACK(wd)                                                                             \
    static CTOOLS_INLINE void kahan_pack##wd##_body(const int fused, const ST_double *x,           \
                                                    const ST_double *r, ST_int ld, ST_int n,       \
                                                    ST_double *sum, ST_double *err)                \
    {                                                                                              \
        kahan_pack_body(fused, wd, x, r, ld, n, sum, err);                                         \
    }                                                                                              \
    CTOOLS_FMA_VARIANTS_VOID(static, kahan_pack##wd, KAHAN_PACK_PARAMS, x, r, ld, n, sum, err)
KAHAN_PACK(1)
KAHAN_PACK(2)
KAHAN_PACK(3)
KAHAN_PACK(4)
KAHAN_PACK(5)
KAHAN_PACK(6)
KAHAN_PACK(7)

/* Rows of a pack of cols columns */
static inline ST_int kahan_pack_rows(ST_int cols)
{
    const ST_int rows = CTOOLS_KAHAN_PACK / cols;
    if (rows > CTOOLS_KAHAN_PACK_MOST) return CTOOLS_KAHAN_PACK_MOST;
    return rows < CTOOLS_KAHAN_PACK_LEAST ? CTOOLS_KAHAN_PACK_LEAST : rows;
}

/* Doubles of scratch that a thread needs for K columns (and y) */
static inline size_t kahan_pack_scratch(ST_int K)
{
    return (size_t)kahan_pack_rows(K + 1) * ((size_t)K + 3);
}

/* Column k of a pack from rows of a column */
static inline void kahan_pack_column(ST_double *pack, ST_int ld, ST_int k, const ST_double *x,
                                     ST_int rows)
{
    ST_double *to = pack + k;
    for (ST_int i = 0; i < rows; i++, to += ld) *to = x[i];
}

/* Left column j (rows of it at x) against columns j .. K-1 of the pack and,
 * with has_y, column K, y. sc: (s, c) of (x_j, y) when has_y, then of
 * (x_j, x_k), k = j .. K-1, continued. */
static void kahan_pack_left(const ST_double *x, const ST_double *pack, ST_int ld, ST_int j,
                            ST_int K, int has_y, ST_int rows, ST_double *sc)
{
    const ST_int end = K + has_y;
    for (ST_int k = j; k < end;) {
        /* four at a time, up to seven at the end: few chains would wait for
         * each other's additions */
        const int wd = end - k < 8 ? (int)(end - k) : 4;
        ST_double s[8], c[8], *at[8];
        for (int l = 0; l < wd; l++) {
            at[l] = sc + 2 * (size_t)(k + l == K ? 0 : k + l - j + has_y);
            s[l] = at[l][0];
            c[l] = at[l][1];
        }
        const ST_double *r = pack + k;
        switch (wd) {
        case 1: kahan_pack1(x, r, ld, rows, s, c); break;
        case 2: kahan_pack2(x, r, ld, rows, s, c); break;
        case 3: kahan_pack3(x, r, ld, rows, s, c); break;
        case 4: kahan_pack4(x, r, ld, rows, s, c); break;
        case 5: kahan_pack5(x, r, ld, rows, s, c); break;
        case 6: kahan_pack6(x, r, ld, rows, s, c); break;
        default: kahan_pack7(x, r, ld, rows, s, c); break;
        }
        for (int l = 0; l < wd; l++) {
            at[l][0] = s[l];
            at[l][1] = c[l];
        }
        k += wd;
    }
}

/* kahan_cross_block() from packs in the scratch buf */
static void kahan_cross_block_packed(const ST_double *X, const ST_double *y, const ST_double *w,
                                     ST_int N, ST_int K, ST_int lo, ST_int len, ST_double *sc,
                                     size_t npairs, const ST_double *shift, int yty, ST_double *buf)
{
    const int has_y = y != NULL;
    const ST_int ld = K + has_y, most = kahan_pack_rows(K + 1);
    ST_double *left = buf + (size_t)most * ld, *column = left + most;

    memset(sc, 0, 2 * npairs * sizeof(ST_double));
    for (ST_int r0 = 0; r0 < len; r0 += most) {
        const ST_int rows = (len - r0 < most) ? len - r0 : most;
        const size_t at = (size_t)lo + (size_t)r0;
        for (ST_int k = 0; k < K; k++)
            kahan_pack_column(buf, ld, k,
                              shift ? kahan_shifted_column(X, shift, N, K, k, at, rows, column)
                                    : X + (size_t)k * N + at, rows);
        if (has_y) kahan_pack_column(buf, ld, K, y + at, rows);
        ST_double *p = sc;
        for (ST_int j = 0; j < K; j++) {
            const ST_double *x = shift ? kahan_shifted_column(X, shift, N, K, j, at, rows, column)
                                       : X + (size_t)j * N + at;
            if (w) {
                const ST_double *wi = w + at;
                for (ST_int i = 0; i < rows; i++) left[i] = wi[i] * x[i];
                x = left;
            }
            kahan_pack_left(x, buf, ld, j, K, has_y, rows, p);
            p += 2 * (size_t)(K - j + has_y);
        }
        if (yty) {
            const ST_double *r[1] = {y + at};
            kahan_rows(1, r[0], r, rows, sc + 2 * (npairs - 1));
        }
    }
}

/* Rows lo .. lo+len-1, every pair: sc receives (s, c) per pair, the pairs in
 * the order of the left columns and their right-hand columns */
static void kahan_cross_block(const ST_double *X, const ST_double *y, const ST_double *w, ST_int N,
                              ST_int K, ST_int lo, ST_int len, ST_double *sc, size_t npairs,
                              const ST_double *shift, int yty)
{
    memset(sc, 0, 2 * npairs * sizeof(ST_double));
    for (ST_int r0 = 0; r0 < len; r0 += CTOOLS_KAHAN_ROWS) {
        const ST_int rows = (len - r0 < CTOOLS_KAHAN_ROWS) ? len - r0 : CTOOLS_KAHAN_ROWS;
        ST_double *p = sc;
        for (ST_int j = 0; j < K; j++) {
            const ST_int n_rhs = K - j + (y != NULL);
            for (ST_int t = 0; t < n_rhs; t += 4) {
                const int n_now = (n_rhs - t < 4) ? (int)(n_rhs - t) : 4;
                if (shift)
                    kahan_cross_rows_shifted(X, shift, w, N, K, j, t, n_now,
                                             (size_t)lo + (size_t)r0, rows, p);
                else
                    kahan_cross_rows(X, y, w, N, j, t, n_now, (size_t)lo + (size_t)r0, rows, p);
                p += 2 * n_now;
            }
        }
        if (yty) {
            /* the last pair: y'y */
            const ST_double *r[1] = {y + (size_t)lo + (size_t)r0};
            kahan_rows(1, r[0], r, rows, sc + 2 * (npairs - 1));
        }
    }
}

static void kahan_cross_core(const ST_double *X, const ST_double *y, const ST_double *w, ST_int N,
                             ST_int K, const kahan_cross_out *out)
{
    const int has_y = out->has_y;
    /* N + CTOOLS_KAHAN_BLOCK - 1 would overflow int for N near INT_MAX */
    const ST_int nblocks = N / CTOOLS_KAHAN_BLOCK + (N % CTOOLS_KAHAN_BLOCK != 0);
    const int yty = out->yty && y && !w;
    const size_t npairs = (size_t)K * ((size_t)K + 1) / 2 + (has_y ? (size_t)K : 0) + (size_t)yty;
    const int threaded = (double)N * (double)npairs >= CTOOLS_KAHAN_PARALLEL;
    const ST_int wave = (nblocks < CTOOLS_KAHAN_WAVE) ? nblocks : CTOOLS_KAHAN_WAVE;
    ST_double *part = NULL;
    dd_real *total = NULL;
    (void)threaded; /* read only by the OpenMP clauses */

    /* Block arrangement: the blocks of a wave in parallel, every pair in one
     * pass over a block's rows, then the wave's blocks added in order */
    if (nblocks > 1 && npairs <= CTOOLS_KAHAN_PAIRS) {
        part = (ST_double *)malloc((size_t)wave * 2 * npairs * sizeof(ST_double));
        total = (dd_real *)malloc(npairs * sizeof(dd_real));
        if (!part || !total) {
            free(part);
            free(total);
            part = NULL;
            total = NULL;
        }
    }
    if (part) {
        for (size_t p = 0; p < npairs; p++) total[p] = (dd_real){0.0, 0.0};
        for (ST_int b0 = 0; b0 < nblocks; b0 += wave) {
            const ST_int nb = (nblocks - b0 < wave) ? nblocks - b0 : wave;
            ST_int b;
#ifdef _OPENMP
            #pragma omp parallel if(threaded)
#endif
            {
                /* without memory for the packs: the same sums, slower */
                ST_double *buf = (ST_double *)malloc(kahan_pack_scratch(K) * sizeof(ST_double));
#ifdef _OPENMP
                #pragma omp for schedule(dynamic, 1)
#endif
                for (b = 0; b < nb; b++) {
                    const ST_int lo = (b0 + b) * CTOOLS_KAHAN_BLOCK;
                    const ST_int len = (N - lo < CTOOLS_KAHAN_BLOCK) ? N - lo : CTOOLS_KAHAN_BLOCK;
                    ST_double *sc = part + (size_t)b * 2 * npairs;
                    if (buf)
                        kahan_cross_block_packed(X, y, w, N, K, lo, len, sc, npairs, out->shift,
                                                 yty, buf);
                    else
                        kahan_cross_block(X, y, w, N, K, lo, len, sc, npairs, out->shift, yty);
                }
                free(buf);
            }
            for (b = 0; b < nb; b++) {
                const ST_double *sc = part + (size_t)b * 2 * npairs;
                for (size_t p = 0; p < npairs; p++) {
                    total[p] = dd_add_d(dd_add_d(total[p], sc[2 * p]), sc[2 * p + 1]);
                }
            }
        }
        size_t p = 0;
        for (ST_int j = 0; j < K; j++) {
            const ST_int n_rhs = K - j + has_y;
            for (ST_int rhs = 0; rhs < n_rhs; rhs++, p++) {
                kahan_cross_store(out, j, rhs, total[p].hi, total[p].lo);
            }
        }
        if (yty) *out->yty = total[p].hi + total[p].lo;
        free(part);
        free(total);
        return;
    }

    /* Column arrangement (one block, very many pairs, or no memory for the
     * block sums): the left columns in parallel, each taking its blocks in
     * order. The same sums, with no scratch beyond the stack. */
    if (yty) {
        dd_real sum = {0.0, 0.0};
        ST_double sc[2] = {0.0, 0.0};
        const ST_double *r[1] = {y};
        for (ST_int b = 0; b < nblocks; b++) {
            const ST_int lo = b * CTOOLS_KAHAN_BLOCK;
            const ST_int len = (N - lo < CTOOLS_KAHAN_BLOCK) ? N - lo : CTOOLS_KAHAN_BLOCK;
            sc[0] = sc[1] = 0.0;
            r[0] = y + lo;
            kahan_rows(1, y + lo, r, len, sc);
            if (nblocks > 1) sum = dd_add_d(dd_add_d(sum, sc[0]), sc[1]);
        }
        *out->yty = nblocks > 1 ? sum.hi + sum.lo : sc[0] + sc[1];
    }
    ST_int j;
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 1) if(threaded && K > 1)
#endif
    for (j = 0; j < K; j++) {
        const ST_int n_rhs = K - j + has_y;
        for (ST_int t = 0; t < n_rhs; t += 4) {
            const int n_now = (n_rhs - t < 4) ? (int)(n_rhs - t) : 4;
            dd_real sum[4] = {{0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}};
            ST_double sc[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            for (ST_int b = 0; b < nblocks; b++) {
                const ST_int lo = b * CTOOLS_KAHAN_BLOCK;
                const ST_int len = (N - lo < CTOOLS_KAHAN_BLOCK) ? N - lo : CTOOLS_KAHAN_BLOCK;
                for (int q = 0; q < 8; q++) sc[q] = 0.0;
                if (out->shift)
                    kahan_cross_rows_shifted(X, out->shift, w, N, K, j, t, n_now, (size_t)lo, len,
                                             sc);
                else
                    kahan_cross_rows(X, y, w, N, j, t, n_now, (size_t)lo, len, sc);
                if (nblocks > 1) {
                    for (int q = 0; q < n_now; q++) {
                        sum[q] = dd_add_d(dd_add_d(sum[q], sc[2 * q]), sc[2 * q + 1]);
                    }
                }
            }
            for (int q = 0; q < n_now; q++) {
                /* one block: the sequential sum's own (s, c) */
                if (nblocks > 1) kahan_cross_store(out, j, t + q, sum[q].hi, sum[q].lo);
                else kahan_cross_store(out, j, t + q, sc[2 * q], sc[2 * q + 1]);
            }
        }
    }
}

void ctools_kahan_cross(const ST_double *X, const ST_double *y, ST_int N, ST_int K,
                        ST_double *xtx, ST_double *xty)
{
    if (K <= 0) return;
    if (N < 0) N = 0;
    if (!xty) y = NULL;
    const kahan_cross_out out = {xtx, xty, NULL, y != NULL, K, NULL, NULL};
    kahan_cross_core(X, y, NULL, N, K, &out);
}

void ctools_kahan_cross_yy(const ST_double *X, const ST_double *y, ST_int N, ST_int K,
                           ST_double *xtx, ST_double *xty, ST_double *yty)
{
    if (N < 0) N = 0;
    if (K < 0) K = 0;
    *yty = 0.0;
    const kahan_cross_out out = {xtx, xty, NULL, 1, K, NULL, yty};
    kahan_cross_core(X, y, NULL, N, K, &out);
}

void ctools_kahan_cross_weighted(const ST_double *X, const ST_double *w, ST_int N, ST_int K,
                                 long double *upper)
{
    if (K <= 0) return;
    if (N < 0) N = 0;
    const kahan_cross_out out = {NULL, NULL, upper, 0, K, NULL, NULL};
    kahan_cross_core(X, NULL, w, N, K, &out);
}

void ctools_kahan_cross_weighted_shifted(const ST_double *X, const ST_double *shift,
                                         const ST_double *w, ST_int N, ST_int K,
                                         long double *upper)
{
    if (K <= 0) return;
    if (N < 0) N = 0;
    const kahan_cross_out out = {NULL, NULL, upper, 0, K, shift, NULL};
    kahan_cross_core(X, NULL, w, N, K, &out);
}

/* Rows [at, at + rows) of X = Z B (N x K) and y = Z b into x (rows x K,
 * stride rows) and y: each element sums Z[i,l] * B[l,k] over l in order, as
 * ctools_matmul_xb() does, times sqrt(w[i]) once summed when w is given
 * (ctools_matmul_xb_sqrtw()) */
static void kahan_xb_rows(const ST_double *restrict Z, ST_int N, ST_int L, const ST_double *B,
                          const ST_double *b, const ST_double *w, size_t at, ST_int rows,
                          ST_int K, ST_int same, ST_double *restrict x, ST_double *restrict y)
{
    ST_double sw[CTOOLS_KAHAN_ROWS];
    if (w) for (ST_int i = 0; i < rows; i++) sw[i] = sqrt(w[at + i]);
    for (ST_int k = 0; k <= K; k++) {
        ST_double *out = k < K ? x + (size_t)k * rows : y;
        const ST_double *coef = k < K ? B + (size_t)k * L : b;
        if (k < same) {
            const ST_double *z = Z + (size_t)k * N + at;
            if (w) for (ST_int i = 0; i < rows; i++) out[i] = sw[i] * z[i];
            else memcpy(out, z, (size_t)rows * sizeof(ST_double));
            continue;
        }
        for (ST_int i = 0; i < rows; i++) out[i] = 0.0;
        ST_int l = 0;
        /* four terms of each element at a time, in the order of l */
        for (; l + 4 <= L; l += 4) {
            const ST_double *z0 = Z + (size_t)l * N + at, *z1 = z0 + N, *z2 = z1 + N, *z3 = z2 + N;
            const ST_double c0 = coef[l], c1 = coef[l + 1], c2 = coef[l + 2], c3 = coef[l + 3];
            for (ST_int i = 0; i < rows; i++)
                out[i] = (((out[i] + z0[i] * c0) + z1[i] * c1) + z2[i] * c2) + z3[i] * c3;
        }
        for (; l < L; l++) {
            const ST_double *z = Z + (size_t)l * N + at;
            const ST_double c = coef[l];
            for (ST_int i = 0; i < rows; i++) out[i] += z[i] * c;
        }
        if (w) for (ST_int i = 0; i < rows; i++) out[i] = sw[i] * out[i];
    }
}

/* kahan_cross_block() on the generated rows lo .. lo+len-1; buf holds two
 * packs of K + 1 columns: the rows as columns, then side by side */
static void kahan_cross_xb_block(const ST_double *Z, ST_int N, ST_int L, const ST_double *B,
                                 const ST_double *b, const ST_double *w, ST_int K, ST_int same,
                                 ST_int lo, ST_int len, ST_double *buf, ST_double *sc, size_t npairs)
{
    const ST_int ld = K + 1, most = kahan_pack_rows(ld);
    ST_double *pack = buf + (size_t)most * ld;

    memset(sc, 0, 2 * npairs * sizeof(ST_double));
    for (ST_int r0 = 0; r0 < len; r0 += most) {
        const ST_int rows = (len - r0 < most) ? len - r0 : most;
        kahan_xb_rows(Z, N, L, B, b, w, (size_t)lo + (size_t)r0, rows, K, same, buf,
                      buf + (size_t)K * rows);
        for (ST_int k = 0; k < ld; k++) kahan_pack_column(pack, ld, k, buf + (size_t)k * rows, rows);
        ST_double *p = sc;
        for (ST_int j = 0; j < K; j++) {
            kahan_pack_left(buf + (size_t)j * rows, pack, ld, j, K, 1, rows, p);
            p += 2 * (size_t)(K - j + 1);
        }
    }
}

int ctools_kahan_cross_xb(const ST_double *Z, ST_int N, ST_int L, const ST_double *B,
                          const ST_double *b, const ST_double *w, ST_int K, ST_double *xtx,
                          ST_double *xty)
{
    return ctools_kahan_cross_xb_same(Z, N, L, B, b, w, K, 0, xtx, xty);
}

int ctools_kahan_cross_xb_same(const ST_double *Z, ST_int N, ST_int L, const ST_double *B,
                               const ST_double *b, const ST_double *w, ST_int K, ST_int same,
                               ST_double *xtx, ST_double *xty)
{
    if (K <= 0 || N <= 0) return 1;
    const ST_int nblocks = N / CTOOLS_KAHAN_BLOCK + (N % CTOOLS_KAHAN_BLOCK != 0);
    const size_t npairs = (size_t)K * ((size_t)K + 1) / 2 + (size_t)K;
    if (npairs > CTOOLS_KAHAN_PAIRS) return 1;
    const int threaded = (double)N * (double)npairs >= CTOOLS_KAHAN_PARALLEL;
    (void)threaded;
    const ST_int wave = (nblocks < CTOOLS_KAHAN_WAVE) ? nblocks : CTOOLS_KAHAN_WAVE;
    int threads = 1;
#ifdef _OPENMP
    threads = omp_get_max_threads();
    if (threads < 1) threads = 1;
#endif
    const size_t per = 2 * (size_t)kahan_pack_rows(K + 1) * ((size_t)K + 1);
    ST_double *part = (ST_double *)malloc((size_t)wave * 2 * npairs * sizeof(ST_double));
    ST_double *buf = (ST_double *)malloc((size_t)threads * per * sizeof(ST_double));
    dd_real *total = (dd_real *)malloc(npairs * sizeof(dd_real));
    if (!part || !buf || !total) {
        free(part);
        free(buf);
        free(total);
        return 1;
    }
    for (size_t p = 0; p < npairs; p++) total[p] = (dd_real){0.0, 0.0};
    for (ST_int b0 = 0; b0 < nblocks; b0 += wave) {
        const ST_int nb = (nblocks - b0 < wave) ? nblocks - b0 : wave;
        ST_int blk;
#ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic, 1) num_threads(threads) if(threaded && nb > 1)
#endif
        for (blk = 0; blk < nb; blk++) {
            int t = 0;
#ifdef _OPENMP
            t = omp_get_thread_num();
#endif
            const ST_int lo = (b0 + blk) * CTOOLS_KAHAN_BLOCK;
            const ST_int len = (N - lo < CTOOLS_KAHAN_BLOCK) ? N - lo : CTOOLS_KAHAN_BLOCK;
            kahan_cross_xb_block(Z, N, L, B, b, w, K, same, lo, len, buf + (size_t)t * per,
                                 part + (size_t)blk * 2 * npairs, npairs);
        }
        for (blk = 0; blk < nb; blk++) {
            const ST_double *sc = part + (size_t)blk * 2 * npairs;
            for (size_t p = 0; p < npairs; p++)
                total[p] = dd_add_d(dd_add_d(total[p], sc[2 * p]), sc[2 * p + 1]);
        }
    }
    const kahan_cross_out out = {xtx, xty, NULL, 1, K, NULL, NULL};
    size_t p = 0;
    for (ST_int j = 0; j < K; j++) {
        const ST_int n_rhs = K - j + 1;
        for (ST_int rhs = 0; rhs < n_rhs; rhs++, p++) {
            /* one block: the sequential sum's own (s, c) */
            if (nblocks > 1) kahan_cross_store(&out, j, rhs, total[p].hi, total[p].lo);
            else kahan_cross_store(&out, j, rhs, part[2 * p], part[2 * p + 1]);
        }
    }
    free(part);
    free(buf);
    free(total);
    return 0;
}

/* ========================================================================
 * Double-double (quad-precision) accumulation functions
 * These match Stata's quadcross() precision for RSS/TSS calculations
 * ======================================================================== */

static CTOOLS_INLINE ST_double dd_sum_sq_body(const int fused, const ST_double *x, ST_int N)
{
    dd_real sum = {0.0, 0.0};
    ST_int i;

    for (i = 0; i < N; i++) {
        dd_real prod = two_prod_as(fused, x[i], x[i]);
        /* Add both hi and lo parts to accumulator */
        sum = dd_add_d(sum, prod.hi);
        sum = dd_add_d(sum, prod.lo);
    }
    return sum.hi + sum.lo;
}
CTOOLS_FMA_VARIANTS(, ST_double, dd_sum_sq, (const ST_double *x, ST_int N), x, N)

static CTOOLS_INLINE ST_double dd_sum_sq_weighted_body(const int fused, const ST_double *x,
                                                       const ST_double *w, ST_int N)
{
    dd_real sum = {0.0, 0.0};
    ST_int i;

    for (i = 0; i < N; i++) {
        /* Compute x[i]^2 with error tracking */
        dd_real sq = two_prod_as(fused, x[i], x[i]);
        /* Multiply by weight: w * sq.hi and w * sq.lo */
        dd_real wsq_hi = two_prod_as(fused, w[i], sq.hi);
        dd_real wsq_lo = two_prod_as(fused, w[i], sq.lo);
        /* Accumulate all parts */
        sum = dd_add_d(sum, wsq_hi.hi);
        sum = dd_add_d(sum, wsq_hi.lo);
        sum = dd_add_d(sum, wsq_lo.hi);
        sum = dd_add_d(sum, wsq_lo.lo);
    }
    return sum.hi + sum.lo;
}
CTOOLS_FMA_VARIANTS(, ST_double, dd_sum_sq_weighted,
                    (const ST_double *x, const ST_double *w, ST_int N), x, w, N)

static CTOOLS_INLINE ST_double dd_sum_sq_dev_body(const int fused, const ST_double *x,
                                                  ST_double mean, ST_int N)
{
    dd_real sum = {0.0, 0.0};
    ST_int i;

    for (i = 0; i < N; i++) {
        ST_double d = x[i] - mean;
        dd_real prod = two_prod_as(fused, d, d);
        sum = dd_add_d(sum, prod.hi);
        sum = dd_add_d(sum, prod.lo);
    }
    return sum.hi + sum.lo;
}
CTOOLS_FMA_VARIANTS(, ST_double, dd_sum_sq_dev, (const ST_double *x, ST_double mean, ST_int N), x,
                    mean, N)

static CTOOLS_INLINE ST_double dd_sum_sq_dev_weighted_body(const int fused, const ST_double *x,
                                                           ST_double mean, const ST_double *w,
                                                           ST_int N)
{
    dd_real sum = {0.0, 0.0};
    ST_int i;

    for (i = 0; i < N; i++) {
        ST_double d = x[i] - mean;
        dd_real sq = two_prod_as(fused, d, d);
        dd_real wsq_hi = two_prod_as(fused, w[i], sq.hi);
        dd_real wsq_lo = two_prod_as(fused, w[i], sq.lo);
        sum = dd_add_d(sum, wsq_hi.hi);
        sum = dd_add_d(sum, wsq_hi.lo);
        sum = dd_add_d(sum, wsq_lo.hi);
        sum = dd_add_d(sum, wsq_lo.lo);
    }
    return sum.hi + sum.lo;
}
CTOOLS_FMA_VARIANTS(, ST_double, dd_sum_sq_dev_weighted,
                    (const ST_double *x, ST_double mean, const ST_double *w, ST_int N), x, mean, w,
                    N)

static CTOOLS_INLINE dd_real dd_dot_weighted_body(const int fused, const ST_double *x,
                                                  const ST_double *y, const ST_double *w, ST_int N)
{
    dd_real sum = {0.0, 0.0};
    ST_int i;

    for (i = 0; i < N; i++) {
        ST_double wx = w ? w[i] * x[i] : x[i];
        dd_real prod = two_prod_as(fused, wx, y[i]);
        sum = dd_add_d(sum, prod.hi);
        sum = dd_add_d(sum, prod.lo);
    }
    return sum;
}
CTOOLS_FMA_VARIANTS(, dd_real, dd_dot_weighted,
                    (const ST_double *x, const ST_double *y, const ST_double *w, ST_int N), x, y,
                    w, N)

static CTOOLS_INLINE void dd_dot_weighted_multi_body(const int fused, const ST_double *x,
                                                     const ST_double *const *ys, ST_int n,
                                                     const ST_double *w, ST_int N, dd_real *out)
{
    ST_int t = 0;

    for (; t + 3 < n; t += 4) {
        const ST_double *y0 = ys[t], *y1 = ys[t + 1], *y2 = ys[t + 2], *y3 = ys[t + 3];
        dd_real s0 = {0.0, 0.0}, s1 = {0.0, 0.0}, s2 = {0.0, 0.0}, s3 = {0.0, 0.0};
        for (ST_int i = 0; i < N; i++) {
            ST_double wx = w ? w[i] * x[i] : x[i];
            dd_real p0 = two_prod_as(fused, wx, y0[i]);
            dd_real p1 = two_prod_as(fused, wx, y1[i]);
            dd_real p2 = two_prod_as(fused, wx, y2[i]);
            dd_real p3 = two_prod_as(fused, wx, y3[i]);
            s0 = dd_add_d(dd_add_d(s0, p0.hi), p0.lo);
            s1 = dd_add_d(dd_add_d(s1, p1.hi), p1.lo);
            s2 = dd_add_d(dd_add_d(s2, p2.hi), p2.lo);
            s3 = dd_add_d(dd_add_d(s3, p3.hi), p3.lo);
        }
        out[t] = s0;
        out[t + 1] = s1;
        out[t + 2] = s2;
        out[t + 3] = s3;
    }
    /* The one to three sums left over, in one pass as well: a double-double
     * sum is one long chain of dependent additions, so sums taken together
     * cost little more than one taken alone (each is still its own sum over
     * the rows in order: the same values as one pass per sum). */
    if (n - t == 3) {
        const ST_double *y0 = ys[t], *y1 = ys[t + 1], *y2 = ys[t + 2];
        dd_real s0 = {0.0, 0.0}, s1 = {0.0, 0.0}, s2 = {0.0, 0.0};
        for (ST_int i = 0; i < N; i++) {
            ST_double wx = w ? w[i] * x[i] : x[i];
            dd_real p0 = two_prod_as(fused, wx, y0[i]);
            dd_real p1 = two_prod_as(fused, wx, y1[i]);
            dd_real p2 = two_prod_as(fused, wx, y2[i]);
            s0 = dd_add_d(dd_add_d(s0, p0.hi), p0.lo);
            s1 = dd_add_d(dd_add_d(s1, p1.hi), p1.lo);
            s2 = dd_add_d(dd_add_d(s2, p2.hi), p2.lo);
        }
        out[t] = s0;
        out[t + 1] = s1;
        out[t + 2] = s2;
    } else if (n - t == 2) {
        const ST_double *y0 = ys[t], *y1 = ys[t + 1];
        dd_real s0 = {0.0, 0.0}, s1 = {0.0, 0.0};
        for (ST_int i = 0; i < N; i++) {
            ST_double wx = w ? w[i] * x[i] : x[i];
            dd_real p0 = two_prod_as(fused, wx, y0[i]);
            dd_real p1 = two_prod_as(fused, wx, y1[i]);
            s0 = dd_add_d(dd_add_d(s0, p0.hi), p0.lo);
            s1 = dd_add_d(dd_add_d(s1, p1.hi), p1.lo);
        }
        out[t] = s0;
        out[t + 1] = s1;
    } else if (n - t == 1) {
        out[t] = dd_dot_weighted_body(fused, x, ys[t], w, N);
    }
}
CTOOLS_FMA_VARIANTS_VOID(, dd_dot_weighted_multi,
                         (const ST_double *x, const ST_double *const *ys, ST_int n,
                          const ST_double *w, ST_int N, dd_real *out),
                         x, ys, n, w, N, out)

/* dd_dot_weighted_multi over fixed blocks of CTOOLS_DD_BLOCK rows: each
 * block's sums run in row order and the blocks are added in block order, so
 * the result is independent of the thread count (and equal to the
 * sequential sums to double-double accuracy). Blocks run in parallel unless
 * the caller is already in a parallel region. Returns 0 or 920. */
#define CTOOLS_DD_BLOCK 32768
int dd_dot_weighted_multi_blocked(const ST_double *x, const ST_double *const *ys, ST_int n,
                                  const ST_double *w, ST_int N, dd_real *out)
{
    ST_int nblocks = (N + CTOOLS_DD_BLOCK - 1) / CTOOLS_DD_BLOCK;
    if (n < 1) return 0;
    if (nblocks <= 1) {
        dd_dot_weighted_multi(x, ys, n, w, N, out);
        return 0;
    }
    dd_real *part = (dd_real *)malloc((size_t)nblocks * (size_t)n * sizeof(dd_real));
    if (!part) return 920;
    int failed = 0;
#ifdef _OPENMP
    #pragma omp parallel if (nblocks > 8 && !omp_in_parallel())
#endif
    {
        const ST_double **ysb = (const ST_double **)malloc((size_t)n * sizeof(*ysb));
        if (!ysb) {
#ifdef _OPENMP
            #pragma omp atomic write
#endif
            failed = 1;
        }
#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for (ST_int b = 0; b < nblocks; b++) {
            if (!ysb) continue;
            ST_int lo = b * CTOOLS_DD_BLOCK;
            ST_int len = N - lo < CTOOLS_DD_BLOCK ? N - lo : CTOOLS_DD_BLOCK;
            for (ST_int t = 0; t < n; t++) ysb[t] = ys[t] + lo;
            dd_dot_weighted_multi(x + lo, ysb, n, w ? w + lo : NULL, len, part + (size_t)b * n);
        }
        free(ysb);
    }
    if (failed) { free(part); return 920; }
    for (ST_int t = 0; t < n; t++) {
        dd_real s = {0.0, 0.0};
        for (ST_int b = 0; b < nblocks; b++) {
            s = dd_add_d(s, part[(size_t)b * n + t].hi);
            s = dd_add_d(s, part[(size_t)b * n + t].lo);
        }
        out[t] = s;
    }
    free(part);
    return 0;
}

/* ========================================================================
 * BLAS-like optimized dot product - uses ctools K-way unrolling abstraction
 * ======================================================================== */

ST_double fast_dot(const ST_double * RESTRICT x,
                   const ST_double * RESTRICT y,
                   ST_int N)
{
    return ctools_dot_unrolled(x, y, N);
}

/* ========================================================================
 * Compute X'X (K x K) and X'y (K x 1) - BLAS-like implementation
 * ======================================================================== */

void compute_xtx_xty(
    const ST_double *data,  /* N x K matrix in column-major order */
    ST_int N,
    ST_int K,               /* K includes y as first column */
    ST_double *xtx,         /* Output: (K-1) x (K-1) */
    ST_double *xty          /* Output: (K-1) x 1 */
)
{
    /* Kahan-compensated dot products for numerical stability.
     * reghdfe uses Mata's quadcross() (quad-precision), so we need
     * compensated summation to match after FE partialling out.
     * BLAS dsyrk would be faster but lacks the precision needed here. */
    ctools_kahan_cross(data + (size_t)N, data, N, K - 1, xtx, xty);
}

/* ========================================================================
 * Compute weighted X'WX and X'Wy: X'WX = sum_i (w_i * x_i * x_i'),
 * compensated as compute_xtx_xty() (reghdfe uses quadcross(data, w, data)).
 * The weights are taken as given: for aweight/pweight the caller has
 * normalized them to sum to N (reghdfe.mata line 3598), as creghdfe does
 * when it loads them.
 * ======================================================================== */

void compute_xtx_xty_weighted(
    const ST_double *data,     /* N x K matrix in column-major order */
    const ST_double *weights,  /* N x 1 weight vector */
    ST_int weight_type,        /* 0=none, 1=aweight, 2=fweight, 3=pweight */
    ST_int N,
    ST_int K,                  /* K includes y as first column */
    ST_double *xtx,            /* Output: (K-1) x (K-1) */
    ST_double *xty             /* Output: (K-1) x 1 */
)
{
    (void)weight_type;
    if (K - 1 <= 0) return;
    if (N < 0) N = 0;
    /* xty[j] = sum_i (w_i x_ij) y_i and xtx[j,k] = sum_i (w_i x_ij) x_ik, the
     * product w_i x_ij rounded to a double and each element a compensated sum
     * over the rows in blocks (the unweighted path's kernel with w) */
    const kahan_cross_out out = {xtx, xty, NULL, 1, K - 1, NULL, NULL};
    kahan_cross_core(data + (size_t)N, data, weights, N, K - 1, &out);
}

/* ========================================================================
 * Detect collinear variables using Cholesky decomposition
 * Returns number of collinear variables detected (-1 on error)
 * Algorithm:
 *  1. Attempt Cholesky decomposition
 *  2. Variables with near-zero diagonal are collinear
 * ======================================================================== */

ST_int detect_collinearity(const ST_double *xx, ST_int K, ST_int *is_collinear, ST_int verbose)
{
    ST_int i, j, k, num_collinear;
    ST_double *L, sum, diag_elem;
    const ST_double abs_tol = 1e-14;
    const ST_double rel_tol = 1e-10;

    (void)verbose;  /* Unused for now */

    L = (ST_double *)ctools_safe_malloc3((size_t)K, (size_t)K, sizeof(ST_double));
    if (!L) return -1;

    memcpy(L, xx, (size_t)K * K * sizeof(ST_double));

    for (i = 0; i < K; i++) {
        is_collinear[i] = 0;
    }

    /* Modified Cholesky that detects collinearity */
    for (k = 0; k < K; k++) {
        /* Save original diagonal before subtraction for relative check */
        ST_double orig_diag = L[(size_t)k * K + k];

        /* Compute L[k,k] */
        sum = L[(size_t)k * K + k];
        for (j = 0; j < k; j++) {
            sum -= L[(size_t)k * K + j] * L[(size_t)k * K + j];
        }

        /* Check if diagonal is effectively zero (collinear)
         * Use both absolute and relative tolerance to handle varying scales.
         * Absolute: catches zero-variance columns
         * Relative: catches collinearity where floating-point cancellation
         *   leaves a residual of O(N * eps * diag), which can exceed abs_tol */
        if (sum < abs_tol || (orig_diag > 0 && sum / orig_diag < rel_tol)) {
            is_collinear[k] = 1;
            L[(size_t)k * K + k] = 0.0;
            for (i = k + 1; i < K; i++) {
                L[(size_t)i * K + k] = 0.0;
            }
            continue;
        }

        diag_elem = sqrt(sum);
        L[(size_t)k * K + k] = diag_elem;

        for (i = k + 1; i < K; i++) {
            sum = L[(size_t)i * K + k];
            for (j = 0; j < k; j++) {
                sum -= L[(size_t)i * K + j] * L[(size_t)k * K + j];
            }
            L[(size_t)i * K + k] = sum / diag_elem;
        }
    }

    num_collinear = 0;
    for (i = 0; i < K; i++) {
        if (is_collinear[i]) num_collinear++;
    }

    free(L);
    return num_collinear;
}

/* ========================================================================
 * Scale-invariant collinearity detection (see ctools_ols.h)
 * ======================================================================== */
ST_int detect_collinearity_scaled(ST_double *xx, ST_int K, ST_int *is_collinear, ST_int verbose)
{
    ST_int i, j, num_collinear;
    ST_int *excluded = (ST_int *)malloc((size_t)(K > 0 ? K : 1) * sizeof(ST_int));

    if (!excluded) return -1;
    memcpy(excluded, is_collinear, (size_t)K * sizeof(ST_int));

    /* Excluded variables get zero rows and columns, so the equilibration
     * leaves them at zero and the factorization flags them without involving
     * the other columns */
    for (i = 0; i < K; i++) {
        if (!excluded[i]) continue;
        for (j = 0; j < K; j++) {
            xx[(size_t)j * K + i] = 0.0;
            xx[(size_t)i * K + j] = 0.0;
        }
    }

    /* Equilibrate to a correlation matrix, which keeps mixed-scale
     * variables from producing false positives */
    for (i = 0; i < K; i++) {
        ST_double d = xx[(size_t)i * K + i];
        if (d > 0.0) {
            ST_double scale = 1.0 / sqrt(d);
            for (j = 0; j < K; j++) {
                xx[(size_t)j * K + i] *= scale;
                xx[(size_t)i * K + j] *= scale;
            }
        }
    }

    /* detect_collinearity() resets the flags; on failure they are restored */
    num_collinear = detect_collinearity(xx, K, is_collinear, verbose);
    if (num_collinear < 0) {
        memcpy(is_collinear, excluded, (size_t)K * sizeof(ST_int));
    } else {
        for (i = 0; i < K; i++) {
            if (excluded[i]) is_collinear[i] = 1;
        }
    }
    free(excluded);
    return num_collinear;
}

/* ========================================================================
 * Inverse cross-product matrix with a constant (see ctools_ols.h)
 * ======================================================================== */
void ctools_inverse_add_constant(const ST_double *inv, ST_int K, const ST_double *means,
                                 ST_double sum_w, ST_double *out)
{
    ST_int i, j;
    const ST_int Kc = K + 1;

    /* side = -inv * means, kept in the last column of out */
    for (j = 0; j < K; j++) {
        ST_double side = 0.0;
        for (i = 0; i < K; i++) {
            side -= means[i] * inv[(size_t)i * K + j];
        }
        out[(size_t)j * Kc + K] = side;
    }

    ST_double corner = 1.0 / sum_w;
    for (i = 0; i < K; i++) {
        corner -= means[i] * out[(size_t)i * Kc + K];
    }

    for (i = 0; i < K; i++) {
        for (j = 0; j < K; j++) {
            out[(size_t)i * Kc + j] = inv[(size_t)i * K + j];
        }
        out[(size_t)K * Kc + i] = out[(size_t)i * Kc + K];
    }
    out[(size_t)K * Kc + K] = corner;
}

/* ========================================================================
 * Sweep-based generalized inverse for symmetric matrices.
 * Matches Mata's invsym() (checked in Stata): the next pivot is the column
 * with the largest remaining diagonal (lowest index on ties); a column whose
 * remaining diagonal is not positive, has fallen below 1e-9 of its own
 * original diagonal, or is below 1e-19 in absolute value is dependent and
 * zeroed, and the sweep continues with the other columns.
 * Returns 0 on success, STATA_ERR_MEMORY on memory error and
 * STATA_ERR_INVALID_INPUT on invalid arguments.
 * Output: inv (K x K), rank_out (number of non-singular pivots)
 * ======================================================================== */
static ST_int invsym_sweep(const ST_double *A, ST_int K, ST_double *inv, ST_int *rank_out,
                           int in_order);

ST_int ctools_invsym(const ST_double *A, ST_int K, ST_double *inv, ST_int *rank_out)
{
    return invsym_sweep(A, K, inv, rank_out, 0);
}

ST_int ctools_invsym_ordered(const ST_double *A, ST_int K, ST_double *inv, ST_int *rank_out)
{
    return invsym_sweep(A, K, inv, rank_out, 1);
}

/* in_order: sweep the columns 0..K-1 in turn (Mata's invsym(A, 1..K));
 * otherwise pivot on the largest remaining diagonal */
static ST_int invsym_sweep(const ST_double *A, ST_int K, ST_double *inv, ST_int *rank_out,
                           int in_order)
{
    if (K == 0) { if (rank_out) *rank_out = 0; return STATA_OK; }
    if (!A || !inv || K < 0) return STATA_ERR_INVALID_INPUT;

    ST_double *W = (ST_double *)malloc((size_t)K * K * sizeof(ST_double));
    ST_int *swept = (ST_int *)calloc(K, sizeof(ST_int));
    if (!W || !swept) { free(W); free(swept); return STATA_ERR_MEMORY; }

    ST_int rank = ctools_invsym_sweep_work(A, K, W, inv, swept, in_order, 0);
    if (rank_out) *rank_out = rank;
    free(W);
    free(swept);
    return 0;
}

