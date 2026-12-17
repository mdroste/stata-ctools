/*
 * cregress_cross.c
 *
 * Compensated column sums and cross products for cregress (see
 * cregress_cross.h). The arithmetic of one step is that of
 * ctools_kahan_cross(): the product with its exact error (fused multiply-add,
 * or Dekker's split on x86-64 without FMA) and the addition with its exact
 * error (Knuth's two-sum, which needs no comparison and so vectorizes). What
 * differs is the order: CREG_LANES chains per sum instead of one, so the
 * results agree with ctools_kahan_cross() to the accuracy of the sums, not
 * bit for bit.
 *
 * The chains run two to a vector register (NEON on arm64; SSE2 with the FMA
 * instruction on x86-64, in functions compiled for it and chosen at run
 * time). Clang vectorizes the scalar chains of creg_pairs_body() by itself
 * (the two arrangements time the same on arm64); the explicit kernels make
 * sure of it for GCC, which builds the Linux and Windows plugins. Without
 * FMA (old x86-64) the same chains run one value at a time with the split
 * product. Every chain performs the same operations in the same order on
 * every path, so the results are identical (checked on arm64 and on x86-64
 * with and without FMA).
 *
 * Part of the ctools Stata plugin suite.
 */

#include "cregress_cross.h"
#include "../ctools_config.h"
#include "../ctools_ols.h"

#include <stdlib.h>
#include <string.h>

#if defined(__aarch64__) || defined(_M_ARM64)
#include <arm_neon.h>
#define CREG_VEC 1
#define CREG_VEC_ATTR
#define CREG_VEC_OK() 1
typedef float64x2_t creg_v;
#define CREG_VLD(p) vld1q_f64(p)
#define CREG_VST(p, v) vst1q_f64((p), (v))
#define CREG_VADD(a, b) vaddq_f64((a), (b))
#define CREG_VSUB(a, b) vsubq_f64((a), (b))
#define CREG_VMUL(a, b) vmulq_f64((a), (b))
#define CREG_VZERO() vdupq_n_f64(0.0)
/* x * y - p with one rounding: the exact error of p = fl(x * y) */
#define CREG_VPERR(x, y, p) vfmaq_f64(vnegq_f64(p), (x), (y))
#elif (defined(__x86_64__) || defined(__i386__)) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#define CREG_VEC 1
/* the vector kernels use the FMA instruction: compiled for it (CTOOLS_FMA_TARGET
 * is empty when the whole build targets FMA) and run where the CPU has it */
#define CREG_VEC_ATTR CTOOLS_FMA_TARGET
#if defined(__FMA__)
#define CREG_VEC_OK() 1
#else
#define CREG_VEC_OK() (__builtin_cpu_supports("fma") != 0)
#endif
typedef __m128d creg_v;
#define CREG_VLD(p) _mm_loadu_pd(p)
#define CREG_VST(p, v) _mm_storeu_pd((p), (v))
#define CREG_VADD(a, b) _mm_add_pd((a), (b))
#define CREG_VSUB(a, b) _mm_sub_pd((a), (b))
#define CREG_VMUL(a, b) _mm_mul_pd((a), (b))
#define CREG_VZERO() _mm_setzero_pd()
#define CREG_VPERR(x, y, p) _mm_fmsub_pd((x), (y), (p))
#else
#define CREG_VEC 0
#endif

/* Rows per block: a left column and four right-hand ones of a block (40 KB)
 * stay in the first-level cache while the pairs are taken (512 to 4096 rows
 * time within 5% of each other at 10M rows) */
#define CREG_X_ROWS 1024
/* Consecutive blocks are added in at most this many chunks, the chunks run
 * in parallel and their totals are added in order; fewer chunks when their
 * totals would pass CREG_X_BUDGET bytes */
#define CREG_X_CHUNKS 64
#define CREG_X_BUDGET ((size_t)1 << 29)
/* Below this many products the work stays on the calling thread */
#define CREG_X_PARALLEL 400000.0
/* Rows per task of the column sums */
#define CREG_S_ROWS 65536

/* (s, c) += x * y: the running sum in s; in c the exact errors of the
 * product and of the addition */
#define CREG_STEP(fused, s, c, x, y)                                                               \
    do                                                                                             \
    {                                                                                              \
        const ST_double p_ = (x) * (y);                                                            \
        const ST_double pe_ = (fused) ? __builtin_fma((x), (y), -p_) : CTOOLS_PROD_ERR((x), (y), p_); \
        const ST_double t_ = (s) + p_;                                                             \
        const ST_double v_ = t_ - (s);                                                             \
        (c) += (((s) - (t_ - v_)) + (p_ - v_)) + pe_;                                              \
        (s) = t_;                                                                                  \
    } while (0)

/* (s, c) += v, the addition's exact error in c */
#define CREG_ADD(s, c, v)                                                                          \
    do                                                                                             \
    {                                                                                              \
        const ST_double a_ = (v);                                                                  \
        const ST_double t_ = (s) + a_;                                                             \
        const ST_double u_ = t_ - (s);                                                             \
        (c) += ((s) - (t_ - u_)) + (a_ - u_);                                                      \
        (s) = t_;                                                                                  \
    } while (0)

/* The lanes' (s, c) pairs added in order */
static inline dd_real creg_lanes_total(const ST_double *s, const ST_double *c)
{
    dd_real t = {0.0, 0.0};
    for (int l = 0; l < CREG_LANES; l++)
        t = dd_add_d(dd_add_d(t, s[l]), c[l]);
    return t;
}

/* n rows of x against nr (1 to 4) right-hand columns r: out receives each
 * pair's (hi, lo) */
static CTOOLS_INLINE void creg_pairs_body(const int fused, const int nr, const ST_double *x,
                                          const ST_double *const *r, ST_int n, ST_double *out)
{
    ST_double s[4][CREG_LANES], c[4][CREG_LANES];
    const ST_double *r0 = r[0], *r1 = r[nr > 1 ? 1 : 0];
    const ST_double *r2 = r[nr > 2 ? 2 : 0], *r3 = r[nr > 3 ? 3 : 0];
    for (int q = 0; q < 4; q++)
        for (int l = 0; l < CREG_LANES; l++)
            s[q][l] = c[q][l] = 0.0;
    ST_int i = 0;
    for (; i + CREG_LANES <= n; i += CREG_LANES)
    {
        for (int l = 0; l < CREG_LANES; l++)
        {
            const ST_double xi = x[i + l];
            CREG_STEP(fused, s[0][l], c[0][l], xi, r0[i + l]);
            if (nr > 1)
                CREG_STEP(fused, s[1][l], c[1][l], xi, r1[i + l]);
            if (nr > 2)
                CREG_STEP(fused, s[2][l], c[2][l], xi, r2[i + l]);
            if (nr > 3)
                CREG_STEP(fused, s[3][l], c[3][l], xi, r3[i + l]);
        }
    }
    for (int l = 0; i < n; i++, l++)
    {
        const ST_double xi = x[i];
        CREG_STEP(fused, s[0][l], c[0][l], xi, r0[i]);
        if (nr > 1)
            CREG_STEP(fused, s[1][l], c[1][l], xi, r1[i]);
        if (nr > 2)
            CREG_STEP(fused, s[2][l], c[2][l], xi, r2[i]);
        if (nr > 3)
            CREG_STEP(fused, s[3][l], c[3][l], xi, r3[i]);
    }
    for (int q = 0; q < nr; q++)
    {
        const dd_real t = creg_lanes_total(s[q], c[q]);
        out[2 * q] = t.hi;
        out[2 * q + 1] = t.lo;
    }
}

#define CREG_PAIRS_PARAMS                                                                          \
    (const ST_double *x, const ST_double *const *r, ST_int n, ST_double *out)
#define CREG_PAIRS(nr)                                                                             \
    static CTOOLS_INLINE void creg_pairs##nr##_body(const int fused, const ST_double *x,           \
                                                    const ST_double *const *r, ST_int n,           \
                                                    ST_double *out)                                \
    {                                                                                              \
        creg_pairs_body(fused, nr, x, r, n, out);                                                  \
    }                                                                                              \
    CTOOLS_FMA_VARIANTS_VOID(static, creg_pairs##nr, CREG_PAIRS_PARAMS, x, r, n, out)
CREG_PAIRS(1)
CREG_PAIRS(2)
CREG_PAIRS(3)
CREG_PAIRS(4)

#if CREG_VEC
#if CREG_LANES != 4
#error "the vector kernels hold four chains in two registers"
#endif
/* CREG_STEP on two chains at once */
#define CREG_VSTEP(s, c, x, y)                                                                     \
    do                                                                                             \
    {                                                                                              \
        const creg_v p_ = CREG_VMUL((x), (y));                                                     \
        const creg_v pe_ = CREG_VPERR((x), (y), p_);                                               \
        const creg_v t_ = CREG_VADD((s), p_);                                                      \
        const creg_v v_ = CREG_VSUB(t_, (s));                                                      \
        (c) = CREG_VADD((c), CREG_VADD(CREG_VADD(CREG_VSUB((s), CREG_VSUB(t_, v_)),               \
                                                 CREG_VSUB(p_, v_)),                               \
                                       pe_));                                                      \
        (s) = t_;                                                                                  \
    } while (0)

/* creg_pairs_body() with the chains in vector registers: chains 0 and 1 in
 * the first register of a pair, 2 and 3 in the second */
CREG_VEC_ATTR static CTOOLS_INLINE void creg_vpairs_body(const int nr, const ST_double *x,
                                                         const ST_double *const *r, ST_int n,
                                                         ST_double *out)
{
    creg_v sa[4], sb[4], ca[4], cb[4];
    for (int q = 0; q < 4; q++)
        sa[q] = sb[q] = ca[q] = cb[q] = CREG_VZERO();
    ST_int i = 0;
    for (; i + CREG_LANES <= n; i += CREG_LANES)
    {
        const creg_v xa = CREG_VLD(x + i), xb = CREG_VLD(x + i + 2);
        for (int q = 0; q < nr; q++)
        {
            const creg_v ya = CREG_VLD(r[q] + i), yb = CREG_VLD(r[q] + i + 2);
            CREG_VSTEP(sa[q], ca[q], xa, ya);
            CREG_VSTEP(sb[q], cb[q], xb, yb);
        }
    }
    for (int q = 0; q < nr; q++)
    {
        ST_double s[CREG_LANES], c[CREG_LANES];
        CREG_VST(s, sa[q]);
        CREG_VST(s + 2, sb[q]);
        CREG_VST(c, ca[q]);
        CREG_VST(c + 2, cb[q]);
        for (ST_int t = i, l = 0; t < n; t++, l++)
            CREG_STEP(1, s[l], c[l], x[t], r[q][t]);
        const dd_real tot = creg_lanes_total(s, c);
        out[2 * q] = tot.hi;
        out[2 * q + 1] = tot.lo;
    }
}

#define CREG_VPAIRS(nr)                                                                            \
    CREG_VEC_ATTR static void creg_vpairs##nr(const ST_double *x, const ST_double *const *r,      \
                                              ST_int n, ST_double *out)                            \
    {                                                                                              \
        creg_vpairs_body(nr, x, r, n, out);                                                        \
    }
CREG_VPAIRS(1)
CREG_VPAIRS(2)
CREG_VPAIRS(3)
CREG_VPAIRS(4)
#endif

/* ------------------------------------------------------------------------
 * The fast arrangement: within a run of CREG_RUN rows per chain the
 * products are added in plain double (a multiply and an add, two
 * roundings, no fused multiply-add, so every processor gives the same
 * bits), and each run's sum then enters the chain's compensated total.
 * About a fifth of the operations of the error-free step; the error of an
 * element stays within some 2 * CREG_RUN units of rounding of the sum of
 * its terms' magnitudes, which Cauchy-Schwarz bounds by the geometric mean
 * of the two columns' own sums of squares: small next to the scale that
 * the sweep, the coefficients and the covariances read.
 * ------------------------------------------------------------------------ */
#define CREG_RUN 16

#if !CREG_VEC
static CTOOLS_INLINE void creg_fpairs_body(const int nr, const ST_double *x,
                                           const ST_double *const *r, ST_int n, ST_double *out)
{
    ST_double s[4][CREG_LANES], c[4][CREG_LANES], q[4][CREG_LANES];
    for (int k = 0; k < 4; k++)
        for (int l = 0; l < CREG_LANES; l++)
            s[k][l] = c[k][l] = q[k][l] = 0.0;
    ST_int i = 0;
    while (i + CREG_LANES <= n)
    {
        const ST_int stop = (n - i < CREG_RUN * CREG_LANES) ? n : i + CREG_RUN * CREG_LANES;
        for (; i + CREG_LANES <= stop; i += CREG_LANES)
            for (int k = 0; k < nr; k++)
                for (int l = 0; l < CREG_LANES; l++)
                    q[k][l] += x[i + l] * r[k][i + l];
        for (int k = 0; k < nr; k++)
            for (int l = 0; l < CREG_LANES; l++)
            {
                CREG_ADD(s[k][l], c[k][l], q[k][l]);
                q[k][l] = 0.0;
            }
    }
    for (int k = 0; k < nr; k++)
    {
        for (ST_int t = i, l = 0; t < n; t++, l++)
            CREG_ADD(s[k][l], c[k][l], x[t] * r[k][t]);
        const dd_real tot = creg_lanes_total(s[k], c[k]);
        out[2 * k] = tot.hi;
        out[2 * k + 1] = tot.lo;
    }
}
#endif

#if CREG_VEC
/* CREG_ADD on two chains at once */
#define CREG_VADDTS(s, c, v)                                                                       \
    do                                                                                             \
    {                                                                                              \
        const creg_v t_ = CREG_VADD((s), (v));                                                     \
        const creg_v u_ = CREG_VSUB(t_, (s));                                                      \
        (c) = CREG_VADD((c), CREG_VADD(CREG_VSUB((s), CREG_VSUB(t_, u_)), CREG_VSUB((v), u_)));    \
        (s) = t_;                                                                                  \
    } while (0)

/* creg_fpairs_body() in vector registers (the same operations in the same
 * order: plain multiplies and adds, so no FMA target is needed) */
static CTOOLS_INLINE void creg_fvpairs_body(const int nr, const ST_double *x,
                                            const ST_double *const *r, ST_int n, ST_double *out)
{
    creg_v sa[4], sb[4], ca[4], cb[4], qa[4], qb[4];
    for (int k = 0; k < 4; k++)
        sa[k] = sb[k] = ca[k] = cb[k] = qa[k] = qb[k] = CREG_VZERO();
    ST_int i = 0;
    while (i + CREG_LANES <= n)
    {
        const ST_int stop = (n - i < CREG_RUN * CREG_LANES) ? n : i + CREG_RUN * CREG_LANES;
        for (; i + CREG_LANES <= stop; i += CREG_LANES)
        {
            const creg_v xa = CREG_VLD(x + i), xb = CREG_VLD(x + i + 2);
            for (int k = 0; k < nr; k++)
            {
                qa[k] = CREG_VADD(qa[k], CREG_VMUL(xa, CREG_VLD(r[k] + i)));
                qb[k] = CREG_VADD(qb[k], CREG_VMUL(xb, CREG_VLD(r[k] + i + 2)));
            }
        }
        for (int k = 0; k < nr; k++)
        {
            CREG_VADDTS(sa[k], ca[k], qa[k]);
            CREG_VADDTS(sb[k], cb[k], qb[k]);
            qa[k] = qb[k] = CREG_VZERO();
        }
    }
    for (int k = 0; k < nr; k++)
    {
        ST_double sv[CREG_LANES], cv[CREG_LANES];
        CREG_VST(sv, sa[k]);
        CREG_VST(sv + 2, sb[k]);
        CREG_VST(cv, ca[k]);
        CREG_VST(cv + 2, cb[k]);
        for (ST_int t = i, l = 0; t < n; t++, l++)
            CREG_ADD(sv[l], cv[l], x[t] * r[k][t]);
        const dd_real tot = creg_lanes_total(sv, cv);
        out[2 * k] = tot.hi;
        out[2 * k + 1] = tot.lo;
    }
}
#define CREG_FPAIRS(nr)                                                                            \
    static void creg_fpairs##nr(const ST_double *x, const ST_double *const *r, ST_int n,          \
                                ST_double *out)                                                    \
    {                                                                                              \
        creg_fvpairs_body(nr, x, r, n, out);                                                       \
    }
#else
#define CREG_FPAIRS(nr)                                                                            \
    static void creg_fpairs##nr(const ST_double *x, const ST_double *const *r, ST_int n,          \
                                ST_double *out)                                                    \
    {                                                                                              \
        creg_fpairs_body(nr, x, r, n, out);                                                        \
    }
#endif
CREG_FPAIRS(1)
CREG_FPAIRS(2)
CREG_FPAIRS(3)
CREG_FPAIRS(4)

static void creg_pairs(int precise, int nr, const ST_double *x, const ST_double *const *r,
                       ST_int n, ST_double *out)
{
    if (!precise)
    {
        switch (nr)
        {
        case 1:
            creg_fpairs1(x, r, n, out);
            return;
        case 2:
            creg_fpairs2(x, r, n, out);
            return;
        case 3:
            creg_fpairs3(x, r, n, out);
            return;
        default:
            creg_fpairs4(x, r, n, out);
            return;
        }
    }
#if CREG_VEC
    if (CREG_VEC_OK())
    {
        switch (nr)
        {
        case 1:
            creg_vpairs1(x, r, n, out);
            return;
        case 2:
            creg_vpairs2(x, r, n, out);
            return;
        case 3:
            creg_vpairs3(x, r, n, out);
            return;
        default:
            creg_vpairs4(x, r, n, out);
            return;
        }
    }
#endif
    switch (nr)
    {
    case 1:
        creg_pairs1(x, r, n, out);
        break;
    case 2:
        creg_pairs2(x, r, n, out);
        break;
    case 3:
        creg_pairs3(x, r, n, out);
        break;
    default:
        creg_pairs4(x, r, n, out);
        break;
    }
}


#if CREG_VEC
/* The fast arrangement for two left-hand columns at once (x0 and x1 against
 * the same nr right-hand columns, each loaded once for both): out0 and out1
 * receive the pairs' (hi, lo). Each pair's operations, and their order, are
 * creg_fvpairs_body()'s, so the sums are the same bits. */
static CTOOLS_INLINE void creg_fv2_body(const int nr, const ST_double *x0, const ST_double *x1,
                                        const ST_double *const *r, ST_int n, ST_double *out0,
                                        ST_double *out1)
{
    creg_v s0a[4], s0b[4], c0a[4], c0b[4], q0a[4], q0b[4];
    creg_v s1a[4], s1b[4], c1a[4], c1b[4], q1a[4], q1b[4];
    for (int k = 0; k < 4; k++)
    {
        s0a[k] = s0b[k] = c0a[k] = c0b[k] = q0a[k] = q0b[k] = CREG_VZERO();
        s1a[k] = s1b[k] = c1a[k] = c1b[k] = q1a[k] = q1b[k] = CREG_VZERO();
    }
    ST_int i = 0;
    while (i + CREG_LANES <= n)
    {
        const ST_int stop = (n - i < CREG_RUN * CREG_LANES) ? n : i + CREG_RUN * CREG_LANES;
        for (; i + CREG_LANES <= stop; i += CREG_LANES)
        {
            const creg_v xa = CREG_VLD(x0 + i), xb = CREG_VLD(x0 + i + 2);
            const creg_v za = CREG_VLD(x1 + i), zb = CREG_VLD(x1 + i + 2);
            for (int k = 0; k < nr; k++)
            {
                const creg_v ya = CREG_VLD(r[k] + i), yb = CREG_VLD(r[k] + i + 2);
                q0a[k] = CREG_VADD(q0a[k], CREG_VMUL(xa, ya));
                q0b[k] = CREG_VADD(q0b[k], CREG_VMUL(xb, yb));
                q1a[k] = CREG_VADD(q1a[k], CREG_VMUL(za, ya));
                q1b[k] = CREG_VADD(q1b[k], CREG_VMUL(zb, yb));
            }
        }
        for (int k = 0; k < nr; k++)
        {
            CREG_VADDTS(s0a[k], c0a[k], q0a[k]);
            CREG_VADDTS(s0b[k], c0b[k], q0b[k]);
            CREG_VADDTS(s1a[k], c1a[k], q1a[k]);
            CREG_VADDTS(s1b[k], c1b[k], q1b[k]);
            q0a[k] = q0b[k] = q1a[k] = q1b[k] = CREG_VZERO();
        }
    }
    for (int k = 0; k < nr; k++)
    {
        ST_double sv[CREG_LANES], cv[CREG_LANES];
        CREG_VST(sv, s0a[k]);
        CREG_VST(sv + 2, s0b[k]);
        CREG_VST(cv, c0a[k]);
        CREG_VST(cv + 2, c0b[k]);
        for (ST_int t = i, l = 0; t < n; t++, l++)
            CREG_ADD(sv[l], cv[l], x0[t] * r[k][t]);
        dd_real tot = creg_lanes_total(sv, cv);
        out0[2 * k] = tot.hi;
        out0[2 * k + 1] = tot.lo;
        CREG_VST(sv, s1a[k]);
        CREG_VST(sv + 2, s1b[k]);
        CREG_VST(cv, c1a[k]);
        CREG_VST(cv + 2, c1b[k]);
        for (ST_int t = i, l = 0; t < n; t++, l++)
            CREG_ADD(sv[l], cv[l], x1[t] * r[k][t]);
        tot = creg_lanes_total(sv, cv);
        out1[2 * k] = tot.hi;
        out1[2 * k + 1] = tot.lo;
    }
}

static void creg_fv2(int nr, const ST_double *x0, const ST_double *x1, const ST_double *const *r,
                     ST_int n, ST_double *out0, ST_double *out1)
{
    switch (nr)
    {
    case 1:
        creg_fv2_body(1, x0, x1, r, n, out0, out1);
        break;
    case 2:
        creg_fv2_body(2, x0, x1, r, n, out0, out1);
        break;
    case 3:
        creg_fv2_body(3, x0, x1, r, n, out0, out1);
        break;
    default:
        creg_fv2_body(4, x0, x1, r, n, out0, out1);
        break;
    }
}
#endif

/* Rows lo .. lo+len-1, every pair j <= k: bt receives each pair's (hi,
 * lo), the pairs in the order of the left columns and their right-hand
 * columns. wx: 2 CREG_X_ROWS doubles of scratch for the weighted left
 * columns. */
static void creg_cross_block(const ST_double *const *cols, const ST_double *w, ST_int K,
                             int precise, ST_int lo, ST_int len, ST_double *wx, ST_double *bt)
{
    const ST_double *r[4];
#if CREG_VEC
    /* the fast arrangement two left-hand columns at a time (12-17% faster
     * at 21 to 56 columns, 10M rows); pair (j, k) at offset off(j) + k - j */
    if (!precise)
    {
        ST_double t0[8], t1[8];
        ST_double *wx1 = wx ? wx + CREG_X_ROWS : NULL;
        size_t off = 0;
        ST_int j = 0;
        for (; j + 1 < K; j += 2)
        {
            const ST_double *x0 = cols[j] + lo, *x1 = cols[j + 1] + lo;
            if (w)
            {
                const ST_double *wi = w + lo;
                for (ST_int i = 0; i < len; i++)
                {
                    wx[i] = wi[i] * x0[i];
                    wx1[i] = wi[i] * x1[i];
                }
                x0 = wx;
                x1 = wx1;
            }
            const size_t off1 = off + (size_t)(K - j);
            r[0] = cols[j] + lo;
            creg_pairs(0, 1, x0, r, len, bt + 2 * off);
            for (ST_int k = j + 1; k < K; k += 4)
            {
                const int nr = (K - k < 4) ? (int)(K - k) : 4;
                for (int q = 0; q < nr; q++)
                    r[q] = cols[k + q] + lo;
                creg_fv2(nr, x0, x1, r, len, t0, t1);
                for (int q = 0; q < nr; q++)
                {
                    const size_t p0 = off + (size_t)(k + q - j), p1 = off1 + (size_t)(k + q - j - 1);
                    bt[2 * p0] = t0[2 * q];
                    bt[2 * p0 + 1] = t0[2 * q + 1];
                    bt[2 * p1] = t1[2 * q];
                    bt[2 * p1 + 1] = t1[2 * q + 1];
                }
            }
            off = off1 + (size_t)(K - j - 1);
        }
        if (j < K)
        {
            const ST_double *x = cols[j] + lo;
            if (w)
            {
                const ST_double *wi = w + lo;
                for (ST_int i = 0; i < len; i++)
                    wx[i] = wi[i] * x[i];
                x = wx;
            }
            r[0] = cols[j] + lo;
            creg_pairs(0, 1, x, r, len, bt + 2 * off);
        }
        return;
    }
#endif
    ST_double *p = bt;
    for (ST_int j = 0; j < K; j++)
    {
        const ST_double *x = cols[j] + lo;
        if (w)
        {
            const ST_double *wi = w + lo;
            for (ST_int i = 0; i < len; i++)
                wx[i] = wi[i] * x[i];
            x = wx;
        }
        for (ST_int k = j; k < K; k += 4)
        {
            const int nr = (K - k < 4) ? (int)(K - k) : 4;
            for (int q = 0; q < nr; q++)
                r[q] = cols[k + q] + lo;
            creg_pairs(precise, nr, x, r, len, p);
            p += 2 * nr;
        }
    }
}

ST_retcode creg_cross_cols(const ST_double *const *cols, const ST_double *w, ST_int N, ST_int K,
                           int precise, ST_double *S)
{
    if (K <= 0)
        return 0;
    const size_t npairs = (size_t)K * ((size_t)K + 1) / 2;
    if (N <= 0)
    {
        memset(S, 0, (size_t)K * K * sizeof(ST_double));
        return 0;
    }
    const ST_int nblocks = N / CREG_X_ROWS + (N % CREG_X_ROWS != 0);
    /* the chunks: consecutive blocks, as many as the budget allows */
    ST_int nchunks = nblocks < CREG_X_CHUNKS ? nblocks : CREG_X_CHUNKS;
    while (nchunks > 1 && (size_t)nchunks * npairs * sizeof(dd_real) > CREG_X_BUDGET)
        nchunks /= 2;
    dd_real *tot = (dd_real *)calloc((size_t)nchunks * npairs, sizeof(dd_real));
    if (!tot)
        return 920;
    int fail = 0;
    const int threaded = (double)N * (double)npairs >= CREG_X_PARALLEL && nchunks > 1;
    (void)threaded;
    ST_int ch;
#pragma omp parallel for schedule(dynamic, 1) if (threaded) reduction(| : fail)
    for (ch = 0; ch < nchunks; ch++)
    {
        const ST_int b0 = (ST_int)(((long long)ch * nblocks) / nchunks);
        const ST_int b1 = (ST_int)(((long long)(ch + 1) * nblocks) / nchunks);
        ST_double *bt = (ST_double *)malloc(2 * npairs * sizeof(ST_double));
        ST_double *wx = w ? (ST_double *)malloc(2 * (size_t)CREG_X_ROWS * sizeof(ST_double)) : NULL;
        if (!bt || (w && !wx))
        {
            free(bt);
            free(wx);
            fail = 1;
            continue;
        }
        dd_real *t = tot + (size_t)ch * npairs;
        for (ST_int b = b0; b < b1; b++)
        {
            const ST_int lo = b * CREG_X_ROWS;
            const ST_int len = (N - lo < CREG_X_ROWS) ? N - lo : CREG_X_ROWS;
            creg_cross_block(cols, w, K, precise, lo, len, wx, bt);
            for (size_t q = 0; q < npairs; q++)
                t[q] = dd_add_d(dd_add_d(t[q], bt[2 * q]), bt[2 * q + 1]);
        }
        free(bt);
        free(wx);
    }
    if (fail)
    {
        free(tot);
        return 920;
    }
    size_t q = 0;
    for (ST_int j = 0; j < K; j++)
    {
        for (ST_int k = j; k < K; k++, q++)
        {
            dd_real a = tot[q];
            for (ST_int c = 1; c < nchunks; c++)
            {
                const dd_real b = tot[(size_t)c * npairs + q];
                a = dd_add_d(dd_add_d(a, b.hi), b.lo);
            }
            const ST_double v = a.hi + a.lo;
            S[(size_t)j * K + k] = v;
            S[(size_t)k * K + j] = v;
        }
    }
    free(tot);
    return 0;
}

ST_retcode creg_cross_dense(const ST_double *D, const ST_double *w, ST_int N, ST_int K,
                            int precise, ST_double *S)
{
    if (K <= 0)
        return 0;
    const ST_double **cols = (const ST_double **)malloc((size_t)K * sizeof(*cols));
    if (!cols)
        return 920;
    for (ST_int k = 0; k < K; k++)
        cols[k] = D + (size_t)k * N;
    const ST_retcode rc = creg_cross_cols(cols, w, N, K, precise, S);
    free(cols);
    return rc;
}

/* ------------------------------------------------------------------------
 * Column sums
 * ------------------------------------------------------------------------ */

/* Rows lo .. hi-1 of one column: (hi, lo) of its sum. power 1 or 2. */
static void creg_sum_rows(const ST_double *x, ST_double lev, const ST_double *w, ST_int lo,
                          ST_int hi, ST_double m, int power, ST_double *out)
{
    ST_double s[CREG_LANES], c[CREG_LANES];
    for (int l = 0; l < CREG_LANES; l++)
        s[l] = c[l] = 0.0;
    ST_int i = lo;
#define CREG_SUM_LOOP(VALUE)                                                                       \
    do                                                                                             \
    {                                                                                              \
        for (; i + CREG_LANES <= hi; i += CREG_LANES)                                              \
            for (int l = 0; l < CREG_LANES; l++)                                                   \
            {                                                                                      \
                const ST_int ii = i + l;                                                           \
                ST_double v = (VALUE) - m;                                                         \
                if (power == 2)                                                                    \
                    v *= v;                                                                        \
                if (w)                                                                             \
                    v *= w[ii];                                                                    \
                CREG_ADD(s[l], c[l], v);                                                           \
            }                                                                                      \
        for (int l = 0; i < hi; i++, l++)                                                          \
        {                                                                                          \
            const ST_int ii = i;                                                                   \
            ST_double v = (VALUE) - m;                                                             \
            if (power == 2)                                                                        \
                v *= v;                                                                            \
            if (w)                                                                                 \
                v *= w[ii];                                                                        \
            CREG_ADD(s[l], c[l], v);                                                               \
        }                                                                                          \
    } while (0)
    if (lev >= 0)
        CREG_SUM_LOOP(x[ii] == lev ? 1.0 : 0.0);
    else
        CREG_SUM_LOOP(x[ii]);
#undef CREG_SUM_LOOP
    const dd_real t = creg_lanes_total(s, c);
    out[0] = t.hi;
    out[1] = t.lo;
}

ST_retcode creg_column_sums(const ST_double *const *cols, const ST_double *level, ST_int nc,
                            const ST_double *w, ST_int N, const ST_double *center, int power,
                            ST_double *out)
{
    if (nc <= 0)
        return 0;
    const ST_int nb = N > 0 ? N / CREG_S_ROWS + (N % CREG_S_ROWS != 0) : 1;
    ST_double *part = (ST_double *)calloc((size_t)nc * nb * 2, sizeof(ST_double));
    if (!part)
        return 920;
    const long long tasks = (long long)nc * nb;
    long long t;
#pragma omp parallel for schedule(dynamic, 1) if (tasks > 1 && (double)N * nc > CREG_X_PARALLEL)
    for (t = 0; t < tasks; t++)
    {
        const ST_int k = (ST_int)(t / nb), b = (ST_int)(t % nb);
        const ST_int lo = b * CREG_S_ROWS;
        const ST_int hi = (N - lo < CREG_S_ROWS) ? N : lo + CREG_S_ROWS;
        creg_sum_rows(cols[k], level ? level[k] : -1.0, w, lo, hi, center ? center[k] : 0.0,
                      power, part + 2 * t);
    }
    for (ST_int k = 0; k < nc; k++)
    {
        dd_real a = {0.0, 0.0};
        for (ST_int b = 0; b < nb; b++)
        {
            const ST_double *p = part + 2 * ((size_t)k * nb + b);
            a = dd_add_d(dd_add_d(a, p[0]), p[1]);
        }
        out[k] = a.hi + a.lo;
    }
    free(part);
    return 0;
}
