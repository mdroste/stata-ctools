/*
 * cqreg_fn.c
 *
 * Frisch-Newton interior point method for quantile regression: a primal-dual
 * method with Mehrotra predictor-corrector steps on the dual linear program
 * (Portnoy, S. and R. Koenker 1997, "The Gaussian Hare and the Laplacian
 * Tortoise: Computability of Squared-error versus Absolute-error Estimators",
 * Statistical Science 12(4): 279-300).
 *
 * The iteration (starting point, predictor and corrector steps, step lengths)
 * is adapted from qreg_coef() in QuantileRegressions.jl, src/InteriorPoint.jl
 * (https://github.com/pkofod/QuantileRegressions.jl), under the BSD 3-clause
 * license; docs/licenses/THIRD_PARTY_NOTICES has the notice. That file traces
 * the code to lp_fnm by Daniel Morillo and Roger Koenker, translated by Paul
 * Eilers, and records their permission for the license. The fused passes, the
 * vector kernels, the QR retry and the crossover to a basis are ctools' own.
 */

#include "cqreg_fn.h"
#include "cqreg_linalg.h"
#include "cqreg_blas.h"
#include "../ctools_runtime.h"
#include "../ctools_cancel.h"
#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>

/* Algorithm parameters */
#define IPM_BETA        0.99995   /* Step size damping factor */
#define IPM_SMALL       1e-14     /* Small number for numerical stability */
#define IPM_TOL_DEFAULT 1e-12     /* Default convergence tolerance for gap */

/* The restart of a fit that stalled; see cqreg_fn_solve */
#define IPM_RESTART_SHIFT 0.1     /* Added to every starting slack z and w */
#define IPM_RESTART_BETA  0.99    /* Step size damping factor */

/* SIMD support for ARM NEON and x86 SSE/AVX */
#if defined(__ARM_NEON) || defined(__ARM_NEON__)
#include <arm_neon.h>
#define CQREG_USE_NEON 1
#elif defined(__SSE2__)
#include <emmintrin.h>
#endif

/* Timing instrumentation for performance analysis */
#define FN_TIMING 0

#if FN_TIMING
#include "../ctools_runtime.h"
/* Thread-local: the two auxiliary fits behind the fitted density run in
 * parallel sections, so shared counters would race. Each thread reports
 * only its own fit. */
static _Thread_local double fn_time_init = 0.0;
static _Thread_local double fn_time_scaling = 0.0;
static _Thread_local double fn_time_xtdx = 0.0;
static _Thread_local double fn_time_cholesky = 0.0;
static _Thread_local double fn_time_direction = 0.0;
static _Thread_local double fn_time_steplength = 0.0;
static _Thread_local double fn_time_corrector = 0.0;
static _Thread_local double fn_time_update = 0.0;
static _Thread_local int fn_iter_count = 0;
/* Detailed corrector timing */
static _Thread_local double fn_corr_loop1 = 0.0;
static _Thread_local double fn_corr_loop2 = 0.0;
static _Thread_local double fn_corr_gemv1 = 0.0;
static _Thread_local double fn_corr_gemv2 = 0.0;
static _Thread_local double fn_corr_loop3 = 0.0;
static _Thread_local double fn_corr_step = 0.0;

static void fn_timing_reset(void) {
    fn_time_init = 0.0;
    fn_time_scaling = 0.0;
    fn_time_xtdx = 0.0;
    fn_time_cholesky = 0.0;
    fn_time_direction = 0.0;
    fn_time_steplength = 0.0;
    fn_time_corrector = 0.0;
    fn_time_update = 0.0;
    fn_iter_count = 0;
    fn_corr_loop1 = fn_corr_loop2 = fn_corr_gemv1 = fn_corr_gemv2 = fn_corr_loop3 = fn_corr_step = 0.0;
}

static void fn_timing_report(ST_int N, ST_int K, ST_int verbose) {
    if (!verbose) return;  /* Only report timing in verbose mode */
    double total = fn_time_init + fn_time_scaling + fn_time_xtdx + fn_time_cholesky +
                   fn_time_direction + fn_time_steplength + fn_time_corrector + fn_time_update;
    char buf[1024];
    snprintf(buf, sizeof(buf),
        "FN Timing (N=%d, K=%d, iters=%d): total=%.3fs\n"
        "  init=%.3fs  scaling=%.3fs  X'DX=%.3fs  chol=%.3fs\n"
        "  direction=%.3fs  steplength=%.3fs  corrector=%.3fs  update=%.3fs\n"
        "  Corrector breakdown:\n"
        "    loop1=%.3fs  loop2=%.3fs  gemv1=%.3fs  gemv2=%.3fs  loop3=%.3fs  step=%.3fs\n",
        N, K, fn_iter_count, total,
        fn_time_init, fn_time_scaling, fn_time_xtdx, fn_time_cholesky,
        fn_time_direction, fn_time_steplength, fn_time_corrector, fn_time_update,
        fn_corr_loop1, fn_corr_loop2, fn_corr_gemv1, fn_corr_gemv2, fn_corr_loop3, fn_corr_step);
    SF_display(buf);
}
#else
#define fn_timing_reset()
#define fn_timing_report(N, K, verbose)
#endif

/* Debug logging */
#define IPM_DEBUG 0
#if IPM_DEBUG
static FILE *ipm_debug_file = NULL;
static void ipm_debug_open(void) {
    if (!ipm_debug_file) {
        ipm_debug_file = fopen("/tmp/ipm_debug.log", "w");
    }
}
static void ipm_debug_close(void) {
    if (ipm_debug_file) { fclose(ipm_debug_file); ipm_debug_file = NULL; }
}
#define IPM_LOG(...) do { if (ipm_debug_file) { fprintf(ipm_debug_file, __VA_ARGS__); fflush(ipm_debug_file); } } while(0)
#else
#define ipm_debug_open()
#define ipm_debug_close()
#define IPM_LOG(...)
#endif

/* ============================================================================
 * SIMD-optimized corrector loop helpers
 * These optimize the hottest loops in the corrector step (loop1, loop3)
 * ============================================================================ */

#if CQREG_USE_NEON
/*
 * NEON-optimized loop1: compute g0, gfpfd, and corrector intermediates
 * Processes 2 doubles per iteration using NEON float64x2 vectors
 */
static void corrector_loop1_neon(
    ST_double *g0_out, ST_double *gfpfd_out,
    ST_double *CQREG_RESTRICT dxdz,
    ST_double *CQREG_RESTRICT dsdw,
    ST_double *CQREG_RESTRICT xinv,
    ST_double *CQREG_RESTRICT sinv,
    const ST_double *CQREG_RESTRICT z,
    const ST_double *CQREG_RESTRICT x_p,
    const ST_double *CQREG_RESTRICT w,
    const ST_double *CQREG_RESTRICT s,
    const ST_double *CQREG_RESTRICT dz,
    const ST_double *CQREG_RESTRICT dx,
    const ST_double *CQREG_RESTRICT dw,
    const ST_double *CQREG_RESTRICT ds,
    ST_double fp, ST_double fd, ST_int N)
{
    float64x2_t g0_vec = vdupq_n_f64(0.0);
    float64x2_t gfpfd_vec = vdupq_n_f64(0.0);
    float64x2_t fp_vec = vdupq_n_f64(fp);
    float64x2_t fd_vec = vdupq_n_f64(fd);
    float64x2_t one_vec = vdupq_n_f64(1.0);

    ST_int N2 = N - (N % 2);
    ST_int i;

    for (i = 0; i < N2; i += 2) {
        /* Load vectors */
        float64x2_t z_v = vld1q_f64(&z[i]);
        float64x2_t xp_v = vld1q_f64(&x_p[i]);
        float64x2_t w_v = vld1q_f64(&w[i]);
        float64x2_t s_v = vld1q_f64(&s[i]);
        float64x2_t dz_v = vld1q_f64(&dz[i]);
        float64x2_t dx_v = vld1q_f64(&dx[i]);
        float64x2_t dw_v = vld1q_f64(&dw[i]);
        float64x2_t ds_v = vld1q_f64(&ds[i]);

        /* g0 += z[i] * x_p[i] + w[i] * s[i] */
        g0_vec = vfmaq_f64(g0_vec, z_v, xp_v);
        g0_vec = vfmaq_f64(g0_vec, w_v, s_v);

        /* gfpfd terms */
        float64x2_t z_fd_dz = vfmaq_f64(z_v, fd_vec, dz_v);  /* z + fd*dz */
        float64x2_t xp_fp_dx = vfmaq_f64(xp_v, fp_vec, dx_v); /* xp + fp*dx */
        float64x2_t w_fd_dw = vfmaq_f64(w_v, fd_vec, dw_v);   /* w + fd*dw */
        float64x2_t s_fp_ds = vfmaq_f64(s_v, fp_vec, ds_v);   /* s + fp*ds */

        gfpfd_vec = vfmaq_f64(gfpfd_vec, z_fd_dz, xp_fp_dx);
        gfpfd_vec = vfmaq_f64(gfpfd_vec, w_fd_dw, s_fp_ds);

        /* Corrector intermediates */
        vst1q_f64(&dxdz[i], vmulq_f64(dx_v, dz_v));
        vst1q_f64(&dsdw[i], vmulq_f64(ds_v, dw_v));
        vst1q_f64(&xinv[i], vdivq_f64(one_vec, xp_v));
        vst1q_f64(&sinv[i], vdivq_f64(one_vec, s_v));
    }

    /* Horizontal sum */
    ST_double g0 = vgetq_lane_f64(g0_vec, 0) + vgetq_lane_f64(g0_vec, 1);
    ST_double gfpfd = vgetq_lane_f64(gfpfd_vec, 0) + vgetq_lane_f64(gfpfd_vec, 1);

    /* Handle remainder */
    for (; i < N; i++) {
        g0 += z[i] * x_p[i] + w[i] * s[i];
        gfpfd += (z[i] + fd * dz[i]) * (x_p[i] + fp * dx[i])
               + (w[i] + fd * dw[i]) * (s[i] + fp * ds[i]);
        dxdz[i] = dx[i] * dz[i];
        dsdw[i] = ds[i] * dw[i];
        xinv[i] = 1.0 / x_p[i];
        sinv[i] = 1.0 / s[i];
    }

    *g0_out = g0;
    *gfpfd_out = gfpfd;
}

/*
 * NEON-optimized loop3: recompute corrected directions
 * This is the most expensive loop in the corrector step
 */
static void corrector_loop3_neon(
    ST_double *CQREG_RESTRICT dx,
    ST_double *CQREG_RESTRICT ds,
    ST_double *CQREG_RESTRICT dz,
    ST_double *CQREG_RESTRICT dw,
    const ST_double *CQREG_RESTRICT q,
    const ST_double *CQREG_RESTRICT tmp,
    const ST_double *CQREG_RESTRICT xi,
    const ST_double *CQREG_RESTRICT z,
    const ST_double *CQREG_RESTRICT w,
    const ST_double *CQREG_RESTRICT dxdz,
    const ST_double *CQREG_RESTRICT dsdw,
    const ST_double *CQREG_RESTRICT xinv,
    const ST_double *CQREG_RESTRICT sinv,
    ST_double mu, ST_int N)
{
    float64x2_t mu_vec = vdupq_n_f64(mu);
    ST_int N2 = N - (N % 2);
    ST_int i;

    for (i = 0; i < N2; i += 2) {
        /* Load vectors */
        float64x2_t q_v = vld1q_f64(&q[i]);
        float64x2_t tmp_v = vld1q_f64(&tmp[i]);
        float64x2_t xi_v = vld1q_f64(&xi[i]);
        float64x2_t z_v = vld1q_f64(&z[i]);
        float64x2_t w_v = vld1q_f64(&w[i]);
        float64x2_t dxdz_v = vld1q_f64(&dxdz[i]);
        float64x2_t dsdw_v = vld1q_f64(&dsdw[i]);
        float64x2_t xinv_v = vld1q_f64(&xinv[i]);
        float64x2_t sinv_v = vld1q_f64(&sinv[i]);

        /* dx[i] = q[i] * (tmp[i] + xi[i] - (z[i] - w[i]) - dxdz[i] + dsdw[i]) */
        float64x2_t z_minus_w = vsubq_f64(z_v, w_v);
        float64x2_t inner = vsubq_f64(vaddq_f64(tmp_v, xi_v), z_minus_w);
        inner = vsubq_f64(inner, dxdz_v);
        inner = vaddq_f64(inner, dsdw_v);
        float64x2_t dx_v = vmulq_f64(q_v, inner);

        /* ds[i] = -dx[i] */
        float64x2_t ds_v = vnegq_f64(dx_v);

        /* dz[i] = (mu - z[i] * dx[i]) * xinv[i] - z[i] - dxdz[i] */
        float64x2_t z_dx = vmulq_f64(z_v, dx_v);
        float64x2_t mu_minus_zdx = vsubq_f64(mu_vec, z_dx);
        float64x2_t dz_v = vfmsq_f64(vsubq_f64(vmulq_f64(mu_minus_zdx, xinv_v), z_v), vdupq_n_f64(1.0), dxdz_v);

        /* dw[i] = (mu - w[i] * ds[i]) * sinv[i] - w[i] - dsdw[i] */
        float64x2_t w_ds = vmulq_f64(w_v, ds_v);
        float64x2_t mu_minus_wds = vsubq_f64(mu_vec, w_ds);
        float64x2_t dw_v = vfmsq_f64(vsubq_f64(vmulq_f64(mu_minus_wds, sinv_v), w_v), vdupq_n_f64(1.0), dsdw_v);

        /* Store results */
        vst1q_f64(&dx[i], dx_v);
        vst1q_f64(&ds[i], ds_v);
        vst1q_f64(&dz[i], dz_v);
        vst1q_f64(&dw[i], dw_v);
    }

    /* Handle remainder */
    for (; i < N; i++) {
        dx[i] = q[i] * (tmp[i] + xi[i] - (z[i] - w[i]) - dxdz[i] + dsdw[i]);
        ds[i] = -dx[i];
        dz[i] = (mu - z[i] * dx[i]) * xinv[i] - z[i] - dxdz[i];
        dw[i] = (mu - w[i] * ds[i]) * sinv[i] - w[i] - dsdw[i];
    }
}
#endif /* CQREG_USE_NEON */

/* Scalar fallback versions (also used when N is small) */
static void corrector_loop1_scalar(
    ST_double *g0_out, ST_double *gfpfd_out,
    ST_double *CQREG_RESTRICT dxdz,
    ST_double *CQREG_RESTRICT dsdw,
    ST_double *CQREG_RESTRICT xinv,
    ST_double *CQREG_RESTRICT sinv,
    const ST_double *CQREG_RESTRICT z,
    const ST_double *CQREG_RESTRICT x_p,
    const ST_double *CQREG_RESTRICT w,
    const ST_double *CQREG_RESTRICT s,
    const ST_double *CQREG_RESTRICT dz,
    const ST_double *CQREG_RESTRICT dx,
    const ST_double *CQREG_RESTRICT dw,
    const ST_double *CQREG_RESTRICT ds,
    ST_double fp, ST_double fd, ST_int N)
{
    ST_double g0 = 0.0, gfpfd = 0.0;

    for (ST_int i = 0; i < N; i++) {
        g0 += z[i] * x_p[i] + w[i] * s[i];
        gfpfd += (z[i] + fd * dz[i]) * (x_p[i] + fp * dx[i])
               + (w[i] + fd * dw[i]) * (s[i] + fp * ds[i]);
        dxdz[i] = dx[i] * dz[i];
        dsdw[i] = ds[i] * dw[i];
        xinv[i] = 1.0 / x_p[i];
        sinv[i] = 1.0 / s[i];
    }

    *g0_out = g0;
    *gfpfd_out = gfpfd;
}

static void corrector_loop3_scalar(
    ST_double *CQREG_RESTRICT dx,
    ST_double *CQREG_RESTRICT ds,
    ST_double *CQREG_RESTRICT dz,
    ST_double *CQREG_RESTRICT dw,
    const ST_double *CQREG_RESTRICT q,
    const ST_double *CQREG_RESTRICT tmp,
    const ST_double *CQREG_RESTRICT xi,
    const ST_double *CQREG_RESTRICT z,
    const ST_double *CQREG_RESTRICT w,
    const ST_double *CQREG_RESTRICT dxdz,
    const ST_double *CQREG_RESTRICT dsdw,
    const ST_double *CQREG_RESTRICT xinv,
    const ST_double *CQREG_RESTRICT sinv,
    ST_double mu, ST_int N)
{
    for (ST_int i = 0; i < N; i++) {
        dx[i] = q[i] * (tmp[i] + xi[i] - (z[i] - w[i]) - dxdz[i] + dsdw[i]);
        ds[i] = -dx[i];
        dz[i] = (mu - z[i] * dx[i]) * xinv[i] - z[i] - dxdz[i];
        dw[i] = (mu - w[i] * ds[i]) * sinv[i] - w[i] - dsdw[i];
    }
}

/* Dispatcher functions that select SIMD or scalar based on availability */
static inline void corrector_loop1(
    ST_double *g0_out, ST_double *gfpfd_out,
    ST_double *dxdz, ST_double *dsdw, ST_double *xinv, ST_double *sinv,
    const ST_double *z, const ST_double *x_p, const ST_double *w, const ST_double *s,
    const ST_double *dz, const ST_double *dx, const ST_double *dw, const ST_double *ds,
    ST_double fp, ST_double fd, ST_int N)
{
#if CQREG_USE_NEON
    if (N >= 64) {
        corrector_loop1_neon(g0_out, gfpfd_out, dxdz, dsdw, xinv, sinv,
                             z, x_p, w, s, dz, dx, dw, ds, fp, fd, N);
        return;
    }
#endif
    corrector_loop1_scalar(g0_out, gfpfd_out, dxdz, dsdw, xinv, sinv,
                           z, x_p, w, s, dz, dx, dw, ds, fp, fd, N);
}

static inline void corrector_loop3(
    ST_double *dx, ST_double *ds, ST_double *dz, ST_double *dw,
    const ST_double *q, const ST_double *tmp, const ST_double *xi,
    const ST_double *z, const ST_double *w,
    const ST_double *dxdz, const ST_double *dsdw,
    const ST_double *xinv, const ST_double *sinv,
    ST_double mu, ST_int N)
{
#if CQREG_USE_NEON
    if (N >= 64) {
        corrector_loop3_neon(dx, ds, dz, dw, q, tmp, xi, z, w,
                             dxdz, dsdw, xinv, sinv, mu, N);
        return;
    }
#endif
    corrector_loop3_scalar(dx, ds, dz, dw, q, tmp, xi, z, w,
                           dxdz, dsdw, xinv, sinv, mu, N);
}

/* ============================================================================
 * SIMD-optimized scaling loop: compute q and r
 * q[i] = 1.0 / (z[i]/x_p[i] + w[i]/s[i])
 * r[i] = z[i] - w[i]
 * ============================================================================ */
#if CQREG_USE_NEON
static void compute_scaling_neon(
    ST_double *CQREG_RESTRICT q,
    ST_double *CQREG_RESTRICT r,
    const ST_double *CQREG_RESTRICT z,
    const ST_double *CQREG_RESTRICT x_p,
    const ST_double *CQREG_RESTRICT w,
    const ST_double *CQREG_RESTRICT s,
    ST_int N)
{
    ST_int N2 = N - (N % 2);
    ST_int i;

    for (i = 0; i < N2; i += 2) {
        float64x2_t z_v = vld1q_f64(&z[i]);
        float64x2_t xp_v = vld1q_f64(&x_p[i]);
        float64x2_t w_v = vld1q_f64(&w[i]);
        float64x2_t s_v = vld1q_f64(&s[i]);

        /* q = 1 / (z/x_p + w/s) */
        float64x2_t zx = vdivq_f64(z_v, xp_v);
        float64x2_t ws = vdivq_f64(w_v, s_v);
        float64x2_t sum = vaddq_f64(zx, ws);
        float64x2_t q_v = vdivq_f64(vdupq_n_f64(1.0), sum);

        /* r = z - w */
        float64x2_t r_v = vsubq_f64(z_v, w_v);

        vst1q_f64(&q[i], q_v);
        vst1q_f64(&r[i], r_v);
    }

    for (; i < N; i++) {
        q[i] = 1.0 / (z[i] / x_p[i] + w[i] / s[i]);
        r[i] = z[i] - w[i];
    }
}
#endif

static void compute_scaling_scalar(
    ST_double *CQREG_RESTRICT q,
    ST_double *CQREG_RESTRICT r,
    const ST_double *CQREG_RESTRICT z,
    const ST_double *CQREG_RESTRICT x_p,
    const ST_double *CQREG_RESTRICT w,
    const ST_double *CQREG_RESTRICT s,
    ST_int N)
{
    for (ST_int i = 0; i < N; i++) {
        q[i] = 1.0 / (z[i] / x_p[i] + w[i] / s[i]);
        r[i] = z[i] - w[i];
    }
}

static inline void compute_scaling(
    ST_double *q, ST_double *r,
    const ST_double *z, const ST_double *x_p,
    const ST_double *w, const ST_double *s, ST_int N)
{
#if CQREG_USE_NEON
    if (N >= 64) {
        compute_scaling_neon(q, r, z, x_p, w, s, N);
        return;
    }
#endif
    compute_scaling_scalar(q, r, z, x_p, w, s, N);
}

/* ============================================================================
 * SIMD-optimized direction computation (fused loops)
 * Computes dx, ds, dz, dw in a single pass
 * ============================================================================ */
#if CQREG_USE_NEON
static void compute_directions_neon(
    ST_double *CQREG_RESTRICT dx,
    ST_double *CQREG_RESTRICT ds,
    ST_double *CQREG_RESTRICT dz,
    ST_double *CQREG_RESTRICT dw,
    const ST_double *CQREG_RESTRICT q,
    const ST_double *CQREG_RESTRICT tmp,
    const ST_double *CQREG_RESTRICT r,
    const ST_double *CQREG_RESTRICT z,
    const ST_double *CQREG_RESTRICT x_p,
    const ST_double *CQREG_RESTRICT w,
    const ST_double *CQREG_RESTRICT s,
    ST_int N)
{
    float64x2_t one = vdupq_n_f64(1.0);
    float64x2_t neg_one = vdupq_n_f64(-1.0);
    ST_int N2 = N - (N % 2);
    ST_int i;

    for (i = 0; i < N2; i += 2) {
        float64x2_t q_v = vld1q_f64(&q[i]);
        float64x2_t tmp_v = vld1q_f64(&tmp[i]);
        float64x2_t r_v = vld1q_f64(&r[i]);
        float64x2_t z_v = vld1q_f64(&z[i]);
        float64x2_t xp_v = vld1q_f64(&x_p[i]);
        float64x2_t w_v = vld1q_f64(&w[i]);
        float64x2_t s_v = vld1q_f64(&s[i]);

        /* dx = q * (tmp - r) */
        float64x2_t dx_v = vmulq_f64(q_v, vsubq_f64(tmp_v, r_v));
        /* ds = -dx */
        float64x2_t ds_v = vmulq_f64(neg_one, dx_v);

        /* dz = -z * (1 + dx/x_p) */
        float64x2_t dz_v = vmulq_f64(vnegq_f64(z_v),
                                      vaddq_f64(one, vdivq_f64(dx_v, xp_v)));
        /* dw = -w * (1 + ds/s) */
        float64x2_t dw_v = vmulq_f64(vnegq_f64(w_v),
                                      vaddq_f64(one, vdivq_f64(ds_v, s_v)));

        vst1q_f64(&dx[i], dx_v);
        vst1q_f64(&ds[i], ds_v);
        vst1q_f64(&dz[i], dz_v);
        vst1q_f64(&dw[i], dw_v);
    }

    for (; i < N; i++) {
        dx[i] = q[i] * (tmp[i] - r[i]);
        ds[i] = -dx[i];
        dz[i] = -z[i] * (1.0 + dx[i] / x_p[i]);
        dw[i] = -w[i] * (1.0 + ds[i] / s[i]);
    }
}
#endif

static void compute_directions_scalar(
    ST_double *CQREG_RESTRICT dx,
    ST_double *CQREG_RESTRICT ds,
    ST_double *CQREG_RESTRICT dz,
    ST_double *CQREG_RESTRICT dw,
    const ST_double *CQREG_RESTRICT q,
    const ST_double *CQREG_RESTRICT tmp,
    const ST_double *CQREG_RESTRICT r,
    const ST_double *CQREG_RESTRICT z,
    const ST_double *CQREG_RESTRICT x_p,
    const ST_double *CQREG_RESTRICT w,
    const ST_double *CQREG_RESTRICT s,
    ST_int N)
{
    for (ST_int i = 0; i < N; i++) {
        ST_double dx_i = q[i] * (tmp[i] - r[i]);
        ST_double ds_i = -dx_i;
        dx[i] = dx_i;
        ds[i] = ds_i;
        dz[i] = -z[i] * (1.0 + dx_i / x_p[i]);
        dw[i] = -w[i] * (1.0 + ds_i / s[i]);
    }
}

static inline void compute_directions(
    ST_double *dx, ST_double *ds, ST_double *dz, ST_double *dw,
    const ST_double *q, const ST_double *tmp, const ST_double *r,
    const ST_double *z, const ST_double *x_p,
    const ST_double *w, const ST_double *s, ST_int N)
{
#if CQREG_USE_NEON
    if (N >= 64) {
        compute_directions_neon(dx, ds, dz, dw, q, tmp, r, z, x_p, w, s, N);
        return;
    }
#endif
    compute_directions_scalar(dx, ds, dz, dw, q, tmp, r, z, x_p, w, s, N);
}

/* ============================================================================
 * SIMD-optimized update loop with parallel gap reduction
 * Updates x_p, s, z, w and computes gap = sum(z*x_p + s*w)
 * ============================================================================ */
#if CQREG_USE_NEON
static ST_double update_variables_neon(
    ST_double *CQREG_RESTRICT x_p,
    ST_double *CQREG_RESTRICT s,
    ST_double *CQREG_RESTRICT z,
    ST_double *CQREG_RESTRICT w,
    const ST_double *CQREG_RESTRICT dx,
    const ST_double *CQREG_RESTRICT ds,
    const ST_double *CQREG_RESTRICT dz,
    const ST_double *CQREG_RESTRICT dw,
    ST_double fp, ST_double fd, ST_int N)
{
    float64x2_t fp_v = vdupq_n_f64(fp);
    float64x2_t fd_v = vdupq_n_f64(fd);
    float64x2_t gap_v = vdupq_n_f64(0.0);
    ST_int N2 = N - (N % 2);
    ST_int i;

    for (i = 0; i < N2; i += 2) {
        float64x2_t xp_v = vld1q_f64(&x_p[i]);
        float64x2_t s_v = vld1q_f64(&s[i]);
        float64x2_t z_v = vld1q_f64(&z[i]);
        float64x2_t w_v = vld1q_f64(&w[i]);

        float64x2_t dx_v = vld1q_f64(&dx[i]);
        float64x2_t ds_v = vld1q_f64(&ds[i]);
        float64x2_t dz_v = vld1q_f64(&dz[i]);
        float64x2_t dw_v = vld1q_f64(&dw[i]);

        /* Update */
        xp_v = vfmaq_f64(xp_v, fp_v, dx_v);
        s_v = vfmaq_f64(s_v, fp_v, ds_v);
        z_v = vfmaq_f64(z_v, fd_v, dz_v);
        w_v = vfmaq_f64(w_v, fd_v, dw_v);

        vst1q_f64(&x_p[i], xp_v);
        vst1q_f64(&s[i], s_v);
        vst1q_f64(&z[i], z_v);
        vst1q_f64(&w[i], w_v);

        /* Accumulate gap: z*x_p + s*w */
        gap_v = vfmaq_f64(gap_v, z_v, xp_v);
        gap_v = vfmaq_f64(gap_v, s_v, w_v);
    }

    ST_double gap = vgetq_lane_f64(gap_v, 0) + vgetq_lane_f64(gap_v, 1);

    for (; i < N; i++) {
        x_p[i] += fp * dx[i];
        s[i] += fp * ds[i];
        z[i] += fd * dz[i];
        w[i] += fd * dw[i];
        gap += z[i] * x_p[i] + s[i] * w[i];
    }

    return gap;
}
#endif

static ST_double update_variables_scalar(
    ST_double *CQREG_RESTRICT x_p,
    ST_double *CQREG_RESTRICT s,
    ST_double *CQREG_RESTRICT z,
    ST_double *CQREG_RESTRICT w,
    const ST_double *CQREG_RESTRICT dx,
    const ST_double *CQREG_RESTRICT ds,
    const ST_double *CQREG_RESTRICT dz,
    const ST_double *CQREG_RESTRICT dw,
    ST_double fp, ST_double fd, ST_int N)
{
    ST_double gap = 0.0;
    for (ST_int i = 0; i < N; i++) {
        x_p[i] += fp * dx[i];
        s[i] += fp * ds[i];
        z[i] += fd * dz[i];
        w[i] += fd * dw[i];
        gap += z[i] * x_p[i] + s[i] * w[i];
    }
    return gap;
}

static inline ST_double update_variables(
    ST_double *x_p, ST_double *s, ST_double *z, ST_double *w,
    const ST_double *dx, const ST_double *ds,
    const ST_double *dz, const ST_double *dw,
    ST_double fp, ST_double fd, ST_int N)
{
#if CQREG_USE_NEON
    if (N >= 64) {
        return update_variables_neon(x_p, s, z, w, dx, ds, dz, dw, fp, fd, N);
    }
#endif
    return update_variables_scalar(x_p, s, z, w, dx, ds, dz, dw, fp, fd, N);
}

/* ============================================================================
 * Helper: compute primal and dual step lengths using chunked parallel reduction
 *
 * Optimization strategy:
 * 1. OpenMP parallel for with reduction(min:...) handles thread-private mins
 * 2. 4-way unrolling for better instruction pipelining
 * 3. Tree reduction within each 4-element group reduces comparisons
 *
 * ds = -dx always, so we compute ds bound from dx directly.
 * ============================================================================ */

static void compute_step_lengths_fused(ST_double *fp_out, ST_double *fd_out,
                                       const ST_double *CQREG_RESTRICT x_p,
                                       const ST_double *CQREG_RESTRICT s,
                                       const ST_double *CQREG_RESTRICT z,
                                       const ST_double *CQREG_RESTRICT w,
                                       const ST_double *CQREG_RESTRICT dx,
                                       const ST_double *CQREG_RESTRICT ds,
                                       const ST_double *CQREG_RESTRICT dz,
                                       const ST_double *CQREG_RESTRICT dw,
                                       ST_double damping, ST_int N)
{
    (void)ds;  /* ds = -dx, so we don't need to read it */

    ST_double fp_min = 1e20, fd_min = 1e20;
    ST_int N4 = N - (N % 4);

#ifdef _OPENMP
    /*
     * OpenMP parallel for with reduction clause.
     * Key improvement: 4-way unrolling inside the loop for better pipelining.
     * schedule(static) gives each thread a contiguous chunk for cache locality.
     */
    #pragma omp parallel for schedule(static) reduction(min:fp_min, fd_min)
    for (ST_int i = 0; i < N4; i += 4) {
        /* Load and compute bounds for 4 elements */
        ST_double dx_0 = dx[i];
        ST_double bx_0 = (dx_0 < 0.0) ? -x_p[i] / dx_0 : 1e20;
        ST_double bs_0 = (dx_0 > 0.0) ? s[i] / dx_0 : 1e20;
        ST_double bp_0 = (bx_0 < bs_0) ? bx_0 : bs_0;
        ST_double bz_0 = (dz[i] < 0.0) ? -z[i] / dz[i] : 1e20;
        ST_double bw_0 = (dw[i] < 0.0) ? -w[i] / dw[i] : 1e20;
        ST_double bd_0 = (bz_0 < bw_0) ? bz_0 : bw_0;

        ST_double dx_1 = dx[i+1];
        ST_double bx_1 = (dx_1 < 0.0) ? -x_p[i+1] / dx_1 : 1e20;
        ST_double bs_1 = (dx_1 > 0.0) ? s[i+1] / dx_1 : 1e20;
        ST_double bp_1 = (bx_1 < bs_1) ? bx_1 : bs_1;
        ST_double bz_1 = (dz[i+1] < 0.0) ? -z[i+1] / dz[i+1] : 1e20;
        ST_double bw_1 = (dw[i+1] < 0.0) ? -w[i+1] / dw[i+1] : 1e20;
        ST_double bd_1 = (bz_1 < bw_1) ? bz_1 : bw_1;

        ST_double dx_2 = dx[i+2];
        ST_double bx_2 = (dx_2 < 0.0) ? -x_p[i+2] / dx_2 : 1e20;
        ST_double bs_2 = (dx_2 > 0.0) ? s[i+2] / dx_2 : 1e20;
        ST_double bp_2 = (bx_2 < bs_2) ? bx_2 : bs_2;
        ST_double bz_2 = (dz[i+2] < 0.0) ? -z[i+2] / dz[i+2] : 1e20;
        ST_double bw_2 = (dw[i+2] < 0.0) ? -w[i+2] / dw[i+2] : 1e20;
        ST_double bd_2 = (bz_2 < bw_2) ? bz_2 : bw_2;

        ST_double dx_3 = dx[i+3];
        ST_double bx_3 = (dx_3 < 0.0) ? -x_p[i+3] / dx_3 : 1e20;
        ST_double bs_3 = (dx_3 > 0.0) ? s[i+3] / dx_3 : 1e20;
        ST_double bp_3 = (bx_3 < bs_3) ? bx_3 : bs_3;
        ST_double bz_3 = (dz[i+3] < 0.0) ? -z[i+3] / dz[i+3] : 1e20;
        ST_double bw_3 = (dw[i+3] < 0.0) ? -w[i+3] / dw[i+3] : 1e20;
        ST_double bd_3 = (bz_3 < bw_3) ? bz_3 : bw_3;

        /* Tree reduction: find min of 4 in 3 comparisons instead of 4 */
        ST_double bp_01 = (bp_0 < bp_1) ? bp_0 : bp_1;
        ST_double bp_23 = (bp_2 < bp_3) ? bp_2 : bp_3;
        ST_double bp_min4 = (bp_01 < bp_23) ? bp_01 : bp_23;
        if (bp_min4 < fp_min) fp_min = bp_min4;

        ST_double bd_01 = (bd_0 < bd_1) ? bd_0 : bd_1;
        ST_double bd_23 = (bd_2 < bd_3) ? bd_2 : bd_3;
        ST_double bd_min4 = (bd_01 < bd_23) ? bd_01 : bd_23;
        if (bd_min4 < fd_min) fd_min = bd_min4;
    }
#else
    /* Sequential version with 4-way unrolling */
    for (ST_int i = 0; i < N4; i += 4) {
        ST_double dx_0 = dx[i];
        ST_double bx_0 = (dx_0 < 0.0) ? -x_p[i] / dx_0 : 1e20;
        ST_double bs_0 = (dx_0 > 0.0) ? s[i] / dx_0 : 1e20;
        ST_double bp_0 = (bx_0 < bs_0) ? bx_0 : bs_0;
        ST_double bz_0 = (dz[i] < 0.0) ? -z[i] / dz[i] : 1e20;
        ST_double bw_0 = (dw[i] < 0.0) ? -w[i] / dw[i] : 1e20;
        ST_double bd_0 = (bz_0 < bw_0) ? bz_0 : bw_0;

        ST_double dx_1 = dx[i+1];
        ST_double bx_1 = (dx_1 < 0.0) ? -x_p[i+1] / dx_1 : 1e20;
        ST_double bs_1 = (dx_1 > 0.0) ? s[i+1] / dx_1 : 1e20;
        ST_double bp_1 = (bx_1 < bs_1) ? bx_1 : bs_1;
        ST_double bz_1 = (dz[i+1] < 0.0) ? -z[i+1] / dz[i+1] : 1e20;
        ST_double bw_1 = (dw[i+1] < 0.0) ? -w[i+1] / dw[i+1] : 1e20;
        ST_double bd_1 = (bz_1 < bw_1) ? bz_1 : bw_1;

        ST_double dx_2 = dx[i+2];
        ST_double bx_2 = (dx_2 < 0.0) ? -x_p[i+2] / dx_2 : 1e20;
        ST_double bs_2 = (dx_2 > 0.0) ? s[i+2] / dx_2 : 1e20;
        ST_double bp_2 = (bx_2 < bs_2) ? bx_2 : bs_2;
        ST_double bz_2 = (dz[i+2] < 0.0) ? -z[i+2] / dz[i+2] : 1e20;
        ST_double bw_2 = (dw[i+2] < 0.0) ? -w[i+2] / dw[i+2] : 1e20;
        ST_double bd_2 = (bz_2 < bw_2) ? bz_2 : bw_2;

        ST_double dx_3 = dx[i+3];
        ST_double bx_3 = (dx_3 < 0.0) ? -x_p[i+3] / dx_3 : 1e20;
        ST_double bs_3 = (dx_3 > 0.0) ? s[i+3] / dx_3 : 1e20;
        ST_double bp_3 = (bx_3 < bs_3) ? bx_3 : bs_3;
        ST_double bz_3 = (dz[i+3] < 0.0) ? -z[i+3] / dz[i+3] : 1e20;
        ST_double bw_3 = (dw[i+3] < 0.0) ? -w[i+3] / dw[i+3] : 1e20;
        ST_double bd_3 = (bz_3 < bw_3) ? bz_3 : bw_3;

        ST_double bp_01 = (bp_0 < bp_1) ? bp_0 : bp_1;
        ST_double bp_23 = (bp_2 < bp_3) ? bp_2 : bp_3;
        ST_double bp_min4 = (bp_01 < bp_23) ? bp_01 : bp_23;
        if (bp_min4 < fp_min) fp_min = bp_min4;

        ST_double bd_01 = (bd_0 < bd_1) ? bd_0 : bd_1;
        ST_double bd_23 = (bd_2 < bd_3) ? bd_2 : bd_3;
        ST_double bd_min4 = (bd_01 < bd_23) ? bd_01 : bd_23;
        if (bd_min4 < fd_min) fd_min = bd_min4;
    }
#endif

    /* Handle remainder (up to 3 elements) */
    for (ST_int i = N4; i < N; i++) {
        ST_double dx_i = dx[i];
        ST_double bx = (dx_i < 0.0) ? -x_p[i] / dx_i : 1e20;
        ST_double bs = (dx_i > 0.0) ? s[i] / dx_i : 1e20;
        ST_double bp = (bx < bs) ? bx : bs;
        if (bp < fp_min) fp_min = bp;

        ST_double bz = (dz[i] < 0.0) ? -z[i] / dz[i] : 1e20;
        ST_double bw = (dw[i] < 0.0) ? -w[i] / dw[i] : 1e20;
        ST_double bd = (bz < bw) ? bz : bw;
        if (bd < fd_min) fd_min = bd;
    }

    /* Apply damping and cap at 1 */
    *fp_out = (damping * fp_min > 1.0) ? 1.0 : damping * fp_min;
    *fd_out = (damping * fd_min > 1.0) ? 1.0 : damping * fd_min;
}

/* Weighted Householder QR avoids squaring the condition number when the
 * barrier weights concentrate on a nearly singular set of active observations.
 * weighted_rhs is q*r (or its predictor-corrector counterpart). */
static int cqreg_weighted_qr(const ST_double *X, const ST_double *q,
    const ST_double *weighted_rhs, ST_int N, ST_int K, ST_double *solution)
{
    ST_double *A = malloc((size_t)N * K * sizeof(*A));
    ST_double *b = malloc((size_t)N * sizeof(*b));
    ST_double *scale = calloc((size_t)K, sizeof(*scale));
    int rc = -1;
    if (!A || !b || !scale) goto cleanup;
    for (ST_int i = 0; i < N; i++) {
        if (!(q[i] > 0) || !isfinite(q[i])) goto cleanup;
        ST_double root = sqrt(q[i]);
        b[i] = weighted_rhs[i] / root;
        for (ST_int j = 0; j < K; j++) {
            A[(size_t)j*N+i] = root * X[(size_t)j*N+i];
            if (fabs(A[(size_t)j*N+i]) > scale[j]) scale[j] = fabs(A[(size_t)j*N+i]);
        }
    }
    for (ST_int j = 0; j < K; j++) {
        if (!(scale[j] > 0)) goto cleanup;
        for (ST_int i = 0; i < N; i++) A[(size_t)j*N+i] /= scale[j];
    }
    for (ST_int j = 0; j < K; j++) {
        ST_double *Aj = A + (size_t)j*N;
        ST_double norm = 0.0;
        for (ST_int i = j; i < N; i++) norm = hypot(norm, Aj[i]);
        if (!(norm > 0) || !isfinite(norm)) goto cleanup;
        ST_double diag = -copysign(norm, Aj[j]);
        ST_double first = Aj[j] - diag;
        ST_double tau = (diag - Aj[j]) / diag;
        Aj[j] = diag;
        for (ST_int i = j+1; i < N; i++) Aj[i] /= first;
        for (ST_int k = j+1; k <= K; k++) {
            ST_double *column = k == K ? b : A + (size_t)k*N;
            ST_double dot = column[j];
            for (ST_int i = j+1; i < N; i++) dot += Aj[i] * column[i];
            dot *= tau;
            column[j] -= dot;
            for (ST_int i = j+1; i < N; i++) column[i] -= Aj[i] * dot;
        }
    }
    for (ST_int j = K-1; j >= 0; j--) {
        ST_double value = b[j];
        for (ST_int k = j+1; k < K; k++) value -= A[(size_t)k*N+j] * solution[k];
        solution[j] = value / A[(size_t)j*N+j];
        if (!isfinite(solution[j])) goto cleanup;
    }
    for (ST_int j = 0; j < K; j++) solution[j] /= scale[j];
    rc = 0;
cleanup:
    free(A); free(b); free(scale);
    return rc;
}

/* ============================================================================
 * Crossover helpers: objective, basic solution, purification
 * ============================================================================ */

/* Quantile regression objective sum_i rho_tau(y_i - x_i'beta) */
static ST_double cqreg_fn_objective(const ST_double *Y, const ST_double *X,
                                    ST_int N, ST_int K, ST_double tau,
                                    const ST_double *beta)
{
    ST_double obj = 0.0;
    for (ST_int i = 0; i < N; i++) {
        ST_double xb = 0.0;
        for (ST_int j = 0; j < K; j++)
            xb += X[(size_t)j * N + i] * beta[j];
        ST_double ri = Y[i] - xb;
        obj += (ri >= 0) ? tau * ri : (tau - 1.0) * ri;
    }
    return obj;
}

/*
 * Basic solution through the K observations basis[0..K-1]: solve
 * X_b * beta = y_b by Gaussian elimination with partial pivoting instead of
 * normal equations (X'X), which would square the condition number.
 * Ab is K x (K+1) workspace. Returns 0, or -1 if the rows are dependent.
 */
static int cqreg_basis_solve(const ST_double *Y, const ST_double *X,
                             ST_int N, ST_int K, const ST_int *basis,
                             ST_double *Ab, ST_double *beta)
{
    ST_int j;

    /* Build augmented matrix [X_b | y_b] in row-major order.
     * X is stored column-major as X[col * N + row], so
     * X_b[row=bi, col=j] = X[j * N + basis[bi]]. */
    for (ST_int bi = 0; bi < K; bi++) {
        for (j = 0; j < K; j++)
            Ab[bi * (K + 1) + j] = X[(size_t)j * N + basis[bi]];
        Ab[bi * (K + 1) + K] = Y[basis[bi]];
    }

    /* Gaussian elimination with partial pivoting */
    for (j = 0; j < K; j++) {
        /* Find pivot */
        ST_int pivot = j;
        ST_double max_val = fabs(Ab[j * (K + 1) + j]);
        for (ST_int bi = j + 1; bi < K; bi++) {
            ST_double val = fabs(Ab[bi * (K + 1) + j]);
            if (val > max_val) {
                max_val = val;
                pivot = bi;
            }
        }
        if (max_val < 1e-15) return -1;
        /* Swap rows */
        if (pivot != j) {
            for (ST_int c = j; c <= K; c++) {
                ST_double tmp_val = Ab[j * (K + 1) + c];
                Ab[j * (K + 1) + c] = Ab[pivot * (K + 1) + c];
                Ab[pivot * (K + 1) + c] = tmp_val;
            }
        }
        /* Eliminate below */
        ST_double diag = Ab[j * (K + 1) + j];
        for (ST_int bi = j + 1; bi < K; bi++) {
            ST_double factor = Ab[bi * (K + 1) + j] / diag;
            Ab[bi * (K + 1) + j] = 0.0;
            for (ST_int c = j + 1; c <= K; c++)
                Ab[bi * (K + 1) + c] -= factor * Ab[j * (K + 1) + c];
        }
    }

    /* Back substitution */
    for (ST_int bi = K - 1; bi >= 0; bi--) {
        ST_double sum = Ab[bi * (K + 1) + K];
        for (ST_int c = bi + 1; c < K; c++)
            sum -= Ab[bi * (K + 1) + c] * beta[c];
        beta[bi] = sum / Ab[bi * (K + 1) + bi];
    }
    return 0;
}

/* v -= projection of v onto the orthonormal rows Q[0..m-1] (two passes of
 * Gram-Schmidt keep v orthogonal to Q in floating point) */
static void cqreg_project_out(const ST_double *Q, ST_int m, ST_int K, ST_double *v)
{
    for (int pass = 0; pass < 2; pass++) {
        for (ST_int p = 0; p < m; p++) {
            ST_double c = 0.0;
            for (ST_int j = 0; j < K; j++) c += Q[p * K + j] * v[j];
            for (ST_int j = 0; j < K; j++) v[j] -= c * Q[p * K + j];
        }
    }
}

/*
 * Purification: find a basic solution whose objective is no larger than that
 * of the interior solution with residuals r. Needed on tied or discrete data,
 * where the K smallest |r| are often linearly dependent (e.g. zero residuals
 * of one group) or the interior point lies inside an optimal face.
 *
 * Each step moves along d = P X'psi, the steepest descent direction of the
 * objective projected onto the null space of the rows already selected (any
 * null-space direction if that projection vanishes), up to the first
 * residual that reaches zero; that observation joins the basis. The rows
 * selected so far keep zero residuals because x_b'd = 0. K steps of O(NK).
 *
 * r (N) holds the residuals and is overwritten; a, psi and in_basis are
 * N-vector workspace. Returns 0 with the K observations in basis, or -1.
 */
static int cqreg_purify_basis(const ST_double *X, ST_int N, ST_int K,
                              ST_double tau, ST_double *r, ST_double *a,
                              ST_double *psi, ST_double *in_basis,
                              ST_int *basis)
{
    ST_double *Q = (ST_double *)calloc((size_t)K * K, sizeof(ST_double));
    ST_double *g = (ST_double *)malloc((size_t)K * sizeof(ST_double));
    ST_double *d = (ST_double *)malloc((size_t)K * sizeof(ST_double));
    int rc = -1;
    ST_int i, j, m, p;

    if (!Q || !g || !d) goto done;
    for (i = 0; i < N; i++) in_basis[i] = 0.0;

    for (m = 0; m < K; m++) {
        /* g = X'psi: minus the gradient of the objective over the rows
         * outside the basis (rows at a kink contribute nothing) */
        for (i = 0; i < N; i++) {
            psi[i] = (in_basis[i] != 0.0) ? 0.0 :
                     (r[i] > 0.0) ? tau : (r[i] < 0.0) ? tau - 1.0 : 0.0;
        }
        blas_dgemv(1, N, K, 1.0, X, N, psi, 0.0, g);

        /* d = P g, P the projector onto the complement of the rows of Q */
        ST_double gnorm = 0.0, dnorm = 0.0;
        for (j = 0; j < K; j++) { d[j] = g[j]; gnorm += g[j] * g[j]; }
        cqreg_project_out(Q, m, K, d);
        for (j = 0; j < K; j++) dnorm += d[j] * d[j];
        int flat = !(dnorm > 1e-24 * gnorm) || !(dnorm > 0.0);
        if (flat) {
            /* Objective constant on the null space: use the projection of
             * the coordinate direction that is least in the span of Q */
            ST_int jbest = 0;
            ST_double best = -1.0;
            for (j = 0; j < K; j++) {
                ST_double proj = 1.0;
                for (p = 0; p < m; p++) proj -= Q[p * K + j] * Q[p * K + j];
                if (proj > best) { best = proj; jbest = j; }
            }
            for (j = 0; j < K; j++) d[j] = (j == jbest) ? 1.0 : 0.0;
            cqreg_project_out(Q, m, K, d);
        }

        /* a = X d: rate at which each residual decreases along d */
        blas_dgemv(0, N, K, 1.0, X, N, d, 0.0, a);
        ST_double amax = 0.0;
        for (i = 0; i < N; i++) {
            if (in_basis[i] == 0.0 && fabs(a[i]) > amax) amax = fabs(a[i]);
        }
        if (!(amax > 0.0) || !isfinite(amax)) goto done;
        ST_double atol = 1e-12 * amax;

        /* Ratio test: first residual to reach zero (r_i - t a_i = 0, t >= 0);
         * among ties prefer the largest |a_i| for a well-conditioned basis.
         * Without a descent component, either sign of d is admissible. */
        ST_int best = -1;
        ST_double t_best = 0.0, a_best = 0.0;
        for (int sign = 0; sign < (flat ? 2 : 1) && best < 0; sign++) {
            if (sign == 1) {
                for (j = 0; j < K; j++) d[j] = -d[j];
                for (i = 0; i < N; i++) a[i] = -a[i];
            }
            for (i = 0; i < N; i++) {
                if (in_basis[i] != 0.0 || !(fabs(a[i]) > atol)) continue;
                ST_double t = r[i] / a[i];
                if (!(t >= 0.0)) continue;
                if (best < 0 || t < t_best || (t == t_best && fabs(a[i]) > a_best)) {
                    best = i; t_best = t; a_best = fabs(a[i]);
                }
            }
        }
        if (best < 0 || !isfinite(t_best)) goto done;

        /* Move to the ratio-test point; basis rows stay at zero */
        for (i = 0; i < N; i++) {
            if (in_basis[i] == 0.0) r[i] -= t_best * a[i];
        }
        r[best] = 0.0;

        /* Add row best to the orthonormal basis Q */
        ST_double xnorm = 0.0, vnorm = 0.0;
        ST_double *v = &Q[(size_t)m * K];
        for (j = 0; j < K; j++) {
            v[j] = X[(size_t)j * N + best];
            xnorm += v[j] * v[j];
        }
        cqreg_project_out(Q, m, K, v);
        for (j = 0; j < K; j++) vnorm += v[j] * v[j];
        if (!(vnorm > 1e-20 * xnorm)) goto done;
        vnorm = sqrt(vnorm);
        for (j = 0; j < K; j++) v[j] /= vnorm;

        basis[m] = best;
        in_basis[best] = 1.0;
    }
    rc = 0;

done:
    free(Q); free(g); free(d);
    return rc;
}

/* ============================================================================
 * Main Frisch-Newton Interior Point Solver
 *
 * Solves: min_beta  sum_i rho_tau(y_i - x_i'beta)
 * where rho_tau(u) = u*(tau - I(u<0)) is the check function
 *
 * The iteration follows QuantileRegressions.jl (see the top of this file).
 *
 * Parameters:
 *   ipm   - Pre-allocated IPM state (provides workspace arrays)
 *   Y     - Response vector (N)
 *   X     - Design matrix (N x K, column-major)
 *   tau   - Quantile (0 < tau < 1)
 *   beta  - Output: coefficient estimates (K)
 *
 * Returns:
 *   Number of iterations on success, negative on error
 * ============================================================================ */
/* ============================================================================
 * Fused iteration passes (builds without the NEON kernels and Accelerate)
 *
 * One predictor-corrector iteration written loop by loop reads or writes an
 * N-vector about 150 times when K = 4, and on a desktop the solver then runs
 * at the speed of memory, not of the processor. The passes below do the same
 * arithmetic in six sweeps over the rows: everything between two points where
 * the iteration needs a whole-sample result (the normal equations, a step
 * length, the centering sum) is computed for a block of rows while that block
 * is in cache. Values that only carry one loop's result to the next (r, ds,
 * q*r, X*dy, dx*dz, ds*dw, 1/x, 1/s, xi) are recomputed per block from the
 * arrays the pass reads anyway, with the same operations in the same order,
 * and are never stored.
 *
 * The rows are split into chunks that depend only on N and K, never on the
 * number of threads. A chunk adds up its rows in order starting from zero and
 * the chunk sums are then added in chunk order, so the result is the same for
 * any thread count. With one chunk every sum is formed exactly as the loops
 * the passes replace form it.
 * ============================================================================ */

#if !CQREG_USE_NEON
#define CQREG_FUSED 1
#else
#define CQREG_FUSED 0
#endif

#if CQREG_FUSED

#define FUSE_BLOCK_MAX 1024     /* rows per cache block; a multiple of 4 */
#define FUSE_CHUNK_MIN 8192     /* fewer rows than this are one chunk */
#define FUSE_CHUNKS_MAX 256

typedef struct {
    ST_int N, K;
    ST_int block;               /* rows per cache block (multiple of 4) */
    ST_int chunk;               /* rows per chunk (multiple of 4) */
    ST_int nchunks;
    ST_int nacc;                /* sums a chunk keeps: K(K+1)/2 + K */
    ST_double *partial;         /* nchunks * nacc chunk sums */
    ST_double *total;           /* nacc sums over all chunks */
} fuse_plan;

/* Returns 0, or -1 when the chunk sums cannot be allocated. */
static int fuse_plan_init(fuse_plan *fp, ST_int N, ST_int K)
{
    fp->N = N;
    fp->K = K;
    fp->nacc = K * (K + 1) / 2 + K;
    if (fp->nacc < 2) fp->nacc = 2;
    /* Keep the K columns of a block within about 256 KB */
    ST_int block = 32768 / (K > 0 ? K : 1);
    if (block > FUSE_BLOCK_MAX) block = FUSE_BLOCK_MAX;
    if (block < 64) block = 64;
    fp->block = block & ~(ST_int)3;
    ST_int chunk = (N + FUSE_CHUNKS_MAX - 1) / FUSE_CHUNKS_MAX;
    if (chunk < FUSE_CHUNK_MIN) chunk = FUSE_CHUNK_MIN;
#ifdef CQREG_FUSE_ONE_CHUNK
    chunk = N > 4 ? N : 4;      /* test builds: every sum in row order */
#endif
    chunk = (chunk + 3) & ~(ST_int)3;
    /* At most 64 MB of chunk sums when K is large */
    while ((size_t)((N + chunk - 1) / chunk) * (size_t)fp->nacc > ((size_t)8 << 20) &&
           chunk < N) {
        chunk *= 2;
    }
    fp->chunk = chunk;
    fp->nchunks = N > 0 ? (N + chunk - 1) / chunk : 1;
    fp->partial = (ST_double *)malloc(((size_t)fp->nchunks + 1) * (size_t)fp->nacc * sizeof(ST_double));
    fp->total = fp->partial ? fp->partial + (size_t)fp->nchunks * fp->nacc : NULL;
    return fp->partial ? 0 : -1;
}

/* out[a] = sum over the chunks, in chunk order, of sum a */
static void fuse_combine(const fuse_plan *fp, ST_int count, ST_double *out)
{
    for (ST_int a = 0; a < count; a++) {
        ST_double sum = fp->partial[a];
        for (ST_int c = 1; c < fp->nchunks; c++) sum += fp->partial[(size_t)c * fp->nacc + a];
        out[a] = sum;
    }
}

/* out = X * dy over the rows [b, b + n), added column by column as dgemv adds them */
static inline void fuse_xdy(ST_double *CQREG_RESTRICT out, const ST_double *X, ST_int N,
                            ST_int K, const ST_double *dy, ST_int b, ST_int n)
{
    for (ST_int i = 0; i < n; i++) out[i] = 0.0;
    for (ST_int j = 0; j < K; j++) {
        const ST_double a = dy[j];
        const ST_double *CQREG_RESTRICT Xj = X + (size_t)j * N + b;
        for (ST_int i = 0; i < n; i++) out[i] += a * Xj[i];
    }
}

/* sum_j += X_j . v over the rows [b, b + n), one row at a time as dgemv does */
static inline void fuse_xtv(ST_double *sums, const ST_double *X, ST_int N, ST_int K,
                            const ST_double *CQREG_RESTRICT v, ST_int b, ST_int n)
{
    for (ST_int j = 0; j < K; j++) {
        const ST_double *CQREG_RESTRICT Xj = X + (size_t)j * N + b;
        ST_double sum = sums[j];
        for (ST_int i = 0; i < n; i++) sum += Xj[i] * v[i];
        sums[j] = sum;
    }
}

/* Step-length bounds of rows [0, n): the largest step keeping x, s, z, w positive */
static inline void fuse_bounds(ST_double *fp_min, ST_double *fd_min, ST_int n,
                               const ST_double *CQREG_RESTRICT x, const ST_double *CQREG_RESTRICT s,
                               const ST_double *CQREG_RESTRICT z, const ST_double *CQREG_RESTRICT w,
                               const ST_double *CQREG_RESTRICT dx, const ST_double *CQREG_RESTRICT dz,
                               const ST_double *CQREG_RESTRICT dw)
{
    ST_double fpm = *fp_min, fdm = *fd_min;
    for (ST_int i = 0; i < n; i++) {
        const ST_double dx_i = dx[i];
        const ST_double bx = (dx_i < 0.0) ? -x[i] / dx_i : 1e20;
        const ST_double bs = (dx_i > 0.0) ? s[i] / dx_i : 1e20;
        const ST_double bp = (bx < bs) ? bx : bs;
        const ST_double bz = (dz[i] < 0.0) ? -z[i] / dz[i] : 1e20;
        const ST_double bw = (dw[i] < 0.0) ? -w[i] / dw[i] : 1e20;
        const ST_double bd = (bz < bw) ? bz : bw;
        if (bp < fpm) fpm = bp;
        if (bd < fdm) fdm = bd;
    }
    *fp_min = fpm;
    *fd_min = fdm;
}

/*
 * Pass A: the scaling q = 1/(z/x + w/s), X'QX (both triangles) and
 * X'(q.*(z - w)). q is stored; the rest is summed.
 */
static void fuse_normal(const fuse_plan *fp, const ST_double *X,
                        const ST_double *z, const ST_double *x, const ST_double *w,
                        const ST_double *s, ST_double *q,
                        ST_double *XqX, ST_double *Xqr)
{
    const ST_int N = fp->N, K = fp->K, ntri = K * (K + 1) / 2;
    ST_int c;
    #pragma omp parallel for schedule(static) if(fp->nchunks > 1)
    for (c = 0; c < fp->nchunks; c++) {
        ST_double qr[FUSE_BLOCK_MAX], dxj[FUSE_BLOCK_MAX];
        ST_double *acc = fp->partial + (size_t)c * fp->nacc;
        const ST_int lo = c * fp->chunk;
        const ST_int hi = (N - lo < fp->chunk) ? N : lo + fp->chunk;
        for (ST_int a = 0; a < ntri + K; a++) acc[a] = 0.0;
        for (ST_int b = lo; b < hi; b += fp->block) {
            const ST_int n = (hi - b < fp->block) ? hi - b : fp->block;
            const ST_int n4 = n & ~(ST_int)3;
            for (ST_int i = 0; i < n; i++) {
                const ST_double qi = 1.0 / (z[b + i] / x[b + i] + w[b + i] / s[b + i]);
                q[b + i] = qi;
                qr[i] = qi * (z[b + i] - w[b + i]);
            }
            fuse_xtv(acc + ntri, X, N, K, qr, b, n);
            ST_int t = 0;
            for (ST_int j = 0; j < K; j++) {
                const ST_double *CQREG_RESTRICT Xj = X + (size_t)j * N + b;
                for (ST_int i = 0; i < n; i++) dxj[i] = q[b + i] * Xj[i];
                for (ST_int k = j; k < K; k++, t++) {
                    const ST_double *CQREG_RESTRICT Xk = X + (size_t)k * N + b;
                    ST_double sum = acc[t];
                    ST_int i = 0;
                    /* four rows at a time, as blas_xtdx adds them */
                    for (; i < n4; i += 4) {
                        sum += dxj[i] * Xk[i] + dxj[i + 1] * Xk[i + 1] +
                               dxj[i + 2] * Xk[i + 2] + dxj[i + 3] * Xk[i + 3];
                    }
                    for (; i < n; i++) sum += dxj[i] * Xk[i];
                    acc[t] = sum;
                }
            }
        }
    }
    const ST_double *sum = fp->total;
    fuse_combine(fp, ntri + K, fp->total);
    ST_int t = 0;
    for (ST_int j = 0; j < K; j++) {
        for (ST_int k = j; k < K; k++, t++) {
            XqX[j + k * K] = sum[t];
            XqX[k + j * K] = sum[t];
        }
    }
    for (ST_int j = 0; j < K; j++) Xqr[j] = sum[ntri + j];
}

/*
 * Pass B: the affine directions dx = q.*(X*dy - (z - w)), dz and dw
 * (ds = -dx is not stored) and their step lengths.
 */
static void fuse_affine(const fuse_plan *fp, const ST_double *X, const ST_double *dy,
                        const ST_double *q, const ST_double *z, const ST_double *x,
                        const ST_double *w, const ST_double *s,
                        ST_double *dx, ST_double *dz, ST_double *dw,
                        ST_double *fp_out, ST_double *fd_out)
{
    const ST_int N = fp->N, K = fp->K;
    ST_double fp_min = 1e20, fd_min = 1e20;
    ST_int c;
    #pragma omp parallel for schedule(static) reduction(min:fp_min, fd_min) if(fp->nchunks > 1)
    for (c = 0; c < fp->nchunks; c++) {
        ST_double xdy[FUSE_BLOCK_MAX];
        const ST_int lo = c * fp->chunk;
        const ST_int hi = (N - lo < fp->chunk) ? N : lo + fp->chunk;
        for (ST_int b = lo; b < hi; b += fp->block) {
            const ST_int n = (hi - b < fp->block) ? hi - b : fp->block;
            fuse_xdy(xdy, X, N, K, dy, b, n);
            for (ST_int i = 0; i < n; i++) {
                const ST_double r_i = z[b + i] - w[b + i];
                const ST_double dx_i = q[b + i] * (xdy[i] - r_i);
                const ST_double ds_i = -dx_i;
                dx[b + i] = dx_i;
                dz[b + i] = -z[b + i] * (1.0 + dx_i / x[b + i]);
                dw[b + i] = -w[b + i] * (1.0 + ds_i / s[b + i]);
            }
            fuse_bounds(&fp_min, &fd_min, n, x + b, s + b, z + b, w + b, dx + b, dz + b, dw + b);
        }
    }
    *fp_out = (IPM_BETA * fp_min > 1.0) ? 1.0 : IPM_BETA * fp_min;
    *fd_out = (IPM_BETA * fd_min > 1.0) ? 1.0 : IPM_BETA * fd_min;
}

/*
 * Pass C: the complementarity now, g0 = sum(z.*x + w.*s), and after the
 * affine step, gfpfd.
 */
static void fuse_centering(const fuse_plan *fp, ST_double step_p, ST_double step_d,
                           const ST_double *z, const ST_double *x, const ST_double *w,
                           const ST_double *s, const ST_double *dx, const ST_double *dz,
                           const ST_double *dw, ST_double *g0_out, ST_double *gfpfd_out)
{
    const ST_int N = fp->N;
    ST_int c;
    #pragma omp parallel for schedule(static) if(fp->nchunks > 1)
    for (c = 0; c < fp->nchunks; c++) {
        const ST_int lo = c * fp->chunk;
        const ST_int hi = (N - lo < fp->chunk) ? N : lo + fp->chunk;
        ST_double g0 = 0.0, gfpfd = 0.0;
        for (ST_int i = lo; i < hi; i++) {
            const ST_double ds_i = -dx[i];
            g0 += z[i] * x[i] + w[i] * s[i];
            gfpfd += (z[i] + step_d * dz[i]) * (x[i] + step_p * dx[i])
                   + (w[i] + step_d * dw[i]) * (s[i] + step_p * ds_i);
        }
        fp->partial[(size_t)c * fp->nacc] = g0;
        fp->partial[(size_t)c * fp->nacc + 1] = gfpfd;
    }
    ST_double sums[2];
    fuse_combine(fp, 2, sums);
    *g0_out = sums[0];
    *gfpfd_out = sums[1];
}

/*
 * Pass D: the corrector right-hand side X'(q.*r) with
 * r = z - w + dx.*dz - ds.*dw - mu*(1/x - 1/s).
 */
static void fuse_corrector_rhs(const fuse_plan *fp, const ST_double *X, ST_double mu,
                               const ST_double *q, const ST_double *z, const ST_double *x,
                               const ST_double *w, const ST_double *s, const ST_double *dx,
                               const ST_double *dz, const ST_double *dw, ST_double *Xqr)
{
    const ST_int N = fp->N, K = fp->K;
    ST_int c;
    #pragma omp parallel for schedule(static) if(fp->nchunks > 1)
    for (c = 0; c < fp->nchunks; c++) {
        ST_double qr[FUSE_BLOCK_MAX];
        ST_double *acc = fp->partial + (size_t)c * fp->nacc;
        const ST_int lo = c * fp->chunk;
        const ST_int hi = (N - lo < fp->chunk) ? N : lo + fp->chunk;
        for (ST_int j = 0; j < K; j++) acc[j] = 0.0;
        for (ST_int b = lo; b < hi; b += fp->block) {
            const ST_int n = (hi - b < fp->block) ? hi - b : fp->block;
            for (ST_int i = 0; i < n; i++) {
                const ST_double ds_i = -dx[b + i];
                const ST_double dxdz = dx[b + i] * dz[b + i];
                const ST_double dsdw = ds_i * dw[b + i];
                const ST_double xinv = 1.0 / x[b + i];
                const ST_double sinv = 1.0 / s[b + i];
                const ST_double xi_i = mu * (xinv - sinv);
                const ST_double r_i = z[b + i] - w[b + i] + dxdz - dsdw - xi_i;
                qr[i] = q[b + i] * r_i;
            }
            fuse_xtv(acc, X, N, K, qr, b, n);
        }
    }
    fuse_combine(fp, K, Xqr);
}

/*
 * Pass E: the corrected directions, written over the affine ones, and their
 * step lengths.
 */
static void fuse_corrector(const fuse_plan *fp, const ST_double *X, const ST_double *dy,
                           ST_double mu, const ST_double *q, const ST_double *z,
                           const ST_double *x, const ST_double *w, const ST_double *s,
                           ST_double *dx, ST_double *dz, ST_double *dw,
                           ST_double *fp_out, ST_double *fd_out)
{
    const ST_int N = fp->N, K = fp->K;
    ST_double fp_min = 1e20, fd_min = 1e20;
    ST_int c;
    #pragma omp parallel for schedule(static) reduction(min:fp_min, fd_min) if(fp->nchunks > 1)
    for (c = 0; c < fp->nchunks; c++) {
        ST_double xdy[FUSE_BLOCK_MAX];
        const ST_int lo = c * fp->chunk;
        const ST_int hi = (N - lo < fp->chunk) ? N : lo + fp->chunk;
        for (ST_int b = lo; b < hi; b += fp->block) {
            const ST_int n = (hi - b < fp->block) ? hi - b : fp->block;
            fuse_xdy(xdy, X, N, K, dy, b, n);
            for (ST_int i = 0; i < n; i++) {
                const ST_double z_i = z[b + i], w_i = w[b + i];
                const ST_double dxdz = dx[b + i] * dz[b + i];
                const ST_double dsdw = -dx[b + i] * dw[b + i];
                const ST_double xinv = 1.0 / x[b + i];
                const ST_double sinv = 1.0 / s[b + i];
                const ST_double xi_i = mu * (xinv - sinv);
                const ST_double dx_i = q[b + i] * (xdy[i] + xi_i - (z_i - w_i) - dxdz + dsdw);
                const ST_double ds_i = -dx_i;
                dx[b + i] = dx_i;
                dz[b + i] = (mu - z_i * dx_i) * xinv - z_i - dxdz;
                dw[b + i] = (mu - w_i * ds_i) * sinv - w_i - dsdw;
            }
            fuse_bounds(&fp_min, &fd_min, n, x + b, s + b, z + b, w + b, dx + b, dz + b, dw + b);
        }
    }
    *fp_out = (IPM_BETA * fp_min > 1.0) ? 1.0 : IPM_BETA * fp_min;
    *fd_out = (IPM_BETA * fd_min > 1.0) ? 1.0 : IPM_BETA * fd_min;
}

/* Pass F: take the step and return the new gap sum(z.*x + s.*w). */
static ST_double fuse_update(const fuse_plan *fp, ST_double step_p, ST_double step_d,
                             ST_double *x, ST_double *s, ST_double *z, ST_double *w,
                             const ST_double *dx, const ST_double *dz, const ST_double *dw)
{
    const ST_int N = fp->N;
    ST_int c;
    #pragma omp parallel for schedule(static) if(fp->nchunks > 1)
    for (c = 0; c < fp->nchunks; c++) {
        const ST_int lo = c * fp->chunk;
        const ST_int hi = (N - lo < fp->chunk) ? N : lo + fp->chunk;
        ST_double gap = 0.0;
        for (ST_int i = lo; i < hi; i++) {
            const ST_double ds_i = -dx[i];
            x[i] += step_p * dx[i];
            s[i] += step_p * ds_i;
            z[i] += step_d * dz[i];
            w[i] += step_d * dw[i];
            gap += z[i] * x[i] + s[i] * w[i];
        }
        fp->partial[(size_t)c * fp->nacc] = gap;
    }
    ST_double gap;
    fuse_combine(fp, 1, &gap);
    return gap;
}

#endif /* CQREG_FUSED */

/* use_qr solves the weighted least-squares steps by QR instead of the normal
 * equations; restart takes the start and steps described at cqreg_fn_solve. */
static ST_int cqreg_fn_solve_core(cqreg_ipm_state *ipm,
                       const ST_double *Y,
                       const ST_double *X,
                       ST_double tau,
                       ST_double *beta, int use_qr, int restart)
{
    const ST_double damping = restart ? IPM_RESTART_BETA : IPM_BETA;
    ST_int N = ipm->N;
    ST_int K = ipm->K;
    ST_int i, j, iter;
    ipm->iterations = 0;
    ipm->converged = 0;
    ipm->basis_ok = 0;
    ipm->no_memory = 0;

    ipm_debug_open();
    IPM_LOG("=== IPM Solver Start ===\n");
    IPM_LOG("N=%d, K=%d, tau=%.4f\n", N, K, tau);

    /* Runtime phase timing (always collected, very low overhead) */
    double rt_phase_start = ctools_timer_seconds();

#if FN_TIMING
    fn_timing_reset();
    double t_start = rt_phase_start;
#endif

    /* Use pre-allocated working arrays from IPM state (avoids malloc in hot loop) */
    ST_double *x_p = ipm->fn_xp;      /* Primal x (N) */
    ST_double *s = ipm->fn_s;         /* Primal s (N) */
    ST_double *y_d = ipm->fn_yd;      /* Dual y = -beta (K) */
    ST_double *z = ipm->fn_z;         /* Dual slack z (N) */
    ST_double *w = ipm->fn_w;         /* Dual slack w (N) */
    ST_double *dx = ipm->fn_dx;       /* Direction for x (N) */
    ST_double *ds = ipm->fn_ds;       /* Direction for s (N) */
    ST_double *dy = ipm->fn_dy;       /* Direction for y (K) */
    ST_double *dz = ipm->fn_dz;       /* Direction for z (N) */
    ST_double *dw = ipm->fn_dw;       /* Direction for w (N) */
    ST_double *fx = ipm->fn_fx;       /* Bound for x (N) */
    ST_double *fs = ipm->fn_fs;       /* Bound for s (N) */
    ST_double *fz = ipm->fn_fz;       /* Bound for z (N) */
    ST_double *fw = ipm->fn_fw;       /* Bound for w (N) */
    ST_double *q = ipm->fn_q;         /* Diagonal scaling (N) */
    ST_double *r = ipm->fn_r;         /* Residual (N) */
    ST_double *tmp = ipm->fn_tmp;     /* Temp array (N) */
    ST_double *sinv = ipm->fn_sinv;   /* 1/s for corrector (N) */
    ST_double *Xq = ipm->fn_Xq;       /* Weighted RHS (N) */
    ST_double *XqX = ipm->XDX;        /* Reuse existing XDX (K*K) */
    ST_double *Xqr = ipm->rhs;        /* Reuse existing rhs (K) */

    /* A caller that already holds a solution (preprocessing) needs only the
     * crossover and residuals below */
    if (ipm->config.start_is_solution && ipm->config.start_beta && !ipm->config.skip_crossover) {
        memcpy(beta, ipm->config.start_beta, (size_t)K * sizeof(ST_double));
        iter = 1;
        ipm->iterations = 1;
        ipm->converged = 1;
        ipm->time_init = 0.0;
        ipm->time_iterate = 0.0;
        rt_phase_start = ctools_timer_seconds();
        goto crossover_from_beta;
    }

    /* ========================================================================
     * INITIALIZATION (as in QuantileRegressions.jl)
     * ======================================================================== */

    /* c = -Y (the objective coefficients in dual formulation) */
    /* x_p = (1 - tau) * ones(N) */
    /* s = 1 - x_p = tau * ones(N) */
    for (i = 0; i < N; i++) {
        x_p[i] = 1.0 - tau;
        s[i] = tau;
    }

    /* b = X' * x_p (constraint RHS in dual) */
    /* In Julia: b = X'x, but we don't need to store b explicitly */

    /* y_d = -X \ Y (OLS with sign flip - this is the dual variable) */
    /* Compute X'X */
    memset(XqX, 0, (size_t)K * K * sizeof(ST_double));
    /* Each element is a plain sum over the rows in order; the rows of the
     * triangle are independent and take four columns k per pass */
    #pragma omp parallel for schedule(dynamic) private(i) if(K > 1 && (size_t)N * (size_t)K > 200000)
    for (j = 0; j < K; j++) {
        const ST_double *Xj = &X[(size_t)j * N];
        for (ST_int k0 = j; k0 < K; k0 += 4) {
            const ST_int nk = (K - k0 < 4) ? K - k0 : 4;
            const ST_double *Xk[4];
            ST_double sum[4] = {0.0, 0.0, 0.0, 0.0};
            for (ST_int q = 0; q < 4; q++) Xk[q] = &X[(size_t)(k0 + (q < nk ? q : 0)) * N];
            for (i = 0; i < N; i++) {
                const ST_double xj = Xj[i];
                sum[0] += xj * Xk[0][i];
                sum[1] += xj * Xk[1][i];
                sum[2] += xj * Xk[2][i];
                sum[3] += xj * Xk[3][i];
            }
            for (ST_int q = 0; q < nk; q++) {
                XqX[j * K + (k0 + q)] = sum[q];
                XqX[(k0 + q) * K + j] = sum[q];
            }
        }
    }

    /* Compute X'Y */
    for (j = 0; j < K; j++) {
        y_d[j] = cqreg_dot(&X[(size_t)j * N], Y, N);
    }

    /* Solve (X'X) * tmp = X'Y, then y_d = -tmp */
    /* Diagonal ridge for every factorization: IPM_SMALL, but at most
     * IPM_SMALL times the column's sum of squares, so it cannot dominate a
     * regressor measured on a small scale (a column with sum x^2 near 1e-13
     * would otherwise be shrunk by a few percent and the objective missed).
     * Columns with sum x^2 >= 1 keep the absolute IPM_SMALL. Without the
     * workspace every column gets IPM_SMALL. */
    ST_double *ridge = (ST_double *)malloc((size_t)K * sizeof(ST_double));
#if CQREG_FUSED
    /* The normal-equations iteration runs as fused passes; the restart, the
     * QR retry and a failed allocation keep the loop-by-loop form below. */
    fuse_plan fuse;
    fuse.partial = NULL;
    const int fused = !use_qr && !restart && fuse_plan_init(&fuse, N, K) == 0;
#endif
    for (j = 0; j < K; j++) {
        ST_double ridge_j = IPM_SMALL * fmin(1.0, XqX[j * K + j]);
        if (!(ridge_j > 0.0)) ridge_j = IPM_SMALL;
        if (ridge) ridge[j] = ridge_j;
        XqX[j * K + j] += ridge ? ridge_j : IPM_SMALL;
    }

    if (cqreg_cholesky(XqX, K) != 0) {
        /* Cholesky failed - use zero */
        memset(y_d, 0, K * sizeof(ST_double));
    } else {
        cqreg_solve_cholesky(XqX, y_d, K);
        /* y_d now contains OLS solution, negate it */
        for (j = 0; j < K; j++) {
            y_d[j] = -y_d[j];
        }
    }

    /* A caller that knows a nearby solution starts from it instead */
    if (ipm->config.start_beta) {
        for (j = 0; j < K; j++) y_d[j] = -ipm->config.start_beta[j];
    }

    /* Compute r = c - X * y_d = -Y - X * y_d */
    blas_dgemv(0, N, K, 1.0, X, N, y_d, 0.0, r);  /* r = X * y_d */
    for (i = 0; i < N; i++) {
        r[i] = -Y[i] - r[i];  /* r = -Y - X*y_d */
    }

    /* Initialize z and w from r */
    /* z = max(r, 0), w = max(-r, 0) */
    /* If |r| <= small, add small to both */
    for (i = 0; i < N; i++) {
        ST_double ri = r[i];
        z[i] = (ri > 0) ? ri : 0.0;
        w[i] = (ri < 0) ? -ri : 0.0;
        if (fabs(ri) <= IPM_SMALL) {
            z[i] += IPM_SMALL;
            w[i] += IPM_SMALL;
        }
        if (restart) {
            z[i] += IPM_RESTART_SHIFT;
            w[i] += IPM_RESTART_SHIFT;
        }
    }

    /* Compute initial duality gap */
    ST_double gap = 0.0;
    for (i = 0; i < N; i++) {
        gap += z[i] * x_p[i] + s[i] * w[i];
    }

    /* Debug: print initial values */
    IPM_LOG("\n=== Initialization ===\n");
    IPM_LOG("y_d (OLS negated): [");
    for (j = 0; j < K; j++) IPM_LOG("%.6f ", y_d[j]);
    IPM_LOG("]\n");
    IPM_LOG("Initial gap: %.6e\n", gap);
    IPM_LOG("x_p[0..2]: %.6f %.6f %.6f\n", x_p[0], x_p[1], x_p[2]);
    IPM_LOG("s[0..2]: %.6f %.6f %.6f\n", s[0], s[1], s[2]);
    IPM_LOG("z[0..2]: %.6f %.6f %.6f\n", z[0], z[1], z[2]);
    IPM_LOG("w[0..2]: %.6f %.6f %.6f\n", w[0], w[1], w[2]);

    /* ========================================================================
     * MAIN INTERIOR POINT LOOP
     * ======================================================================== */

    ipm->time_init = ctools_timer_seconds() - rt_phase_start;
    rt_phase_start = ctools_timer_seconds();

#if FN_TIMING
    fn_time_init = ctools_timer_seconds() - t_start;
    double t_phase;
#endif

    /* Get tolerance from config (use default if not set) */
    ST_double ipm_tol = ipm->config.tol_gap;
    if (ipm_tol <= 0.0 || ipm_tol > 1.0) {
        ipm_tol = IPM_TOL_DEFAULT;
    }

    for (iter = 0; iter < ipm->config.maxiter; iter++) {

        /* Check convergence using configurable tolerance */
        if (gap < ipm_tol || !isfinite(gap)) {
            IPM_LOG("Converged at iter %d, gap=%.6e (tol=%.6e)\n", iter, gap, ipm_tol);
            break;
        }
        /* Break: stops without convergence; the callers return r(1) */
        if (ctools_cancel_requested()) break;

#if FN_TIMING
        fn_iter_count++;
#endif

        /* Log every 10 iterations or first 5 */
        if (iter < 5 || iter % 50 == 0) {
            IPM_LOG("\n=== Iter %d ===\n", iter);
            IPM_LOG("gap=%.6e\n", gap);
            IPM_LOG("y_d: [");
            for (j = 0; j < K; j++) IPM_LOG("%.6f ", y_d[j]);
            IPM_LOG("]\n");
        }

#if CQREG_FUSED
        if (fused) {
            /* Predictor: scaling, normal equations and affine directions */
            fuse_normal(&fuse, X, z, x_p, w, s, q, XqX, Xqr);
            for (j = 0; j < K; j++) XqX[j * K + j] += ridge ? ridge[j] : IPM_SMALL;
            if (cqreg_cholesky(XqX, K) != 0) break;
            memcpy(dy, Xqr, K * sizeof(ST_double));
            cqreg_solve_cholesky(XqX, dy, K);
            ST_double fp, fd;
            fuse_affine(&fuse, X, dy, q, z, x_p, w, s, dx, dz, dw, &fp, &fd);

            /* Corrector, if the full affine step is not feasible */
            if (fp < 1.0 || fd < 1.0) {
                ST_double g0, gfpfd;
                fuse_centering(&fuse, fp, fd, z, x_p, w, s, dx, dz, dw, &g0, &gfpfd);
                ST_double mu = pow(gfpfd / g0, 3.0) * g0 / (2.0 * N);
                fuse_corrector_rhs(&fuse, X, mu, q, z, x_p, w, s, dx, dz, dw, Xqr);
                /* q and X are unchanged: reuse the predictor's Cholesky factor. */
                memcpy(dy, Xqr, K * sizeof(ST_double));
                cqreg_solve_cholesky(XqX, dy, K);
                fuse_corrector(&fuse, X, dy, mu, q, z, x_p, w, s, dx, dz, dw, &fp, &fd);
            }

            for (j = 0; j < K; j++) y_d[j] += fd * dy[j];
            gap = fuse_update(&fuse, fp, fd, x_p, s, z, w, dx, dz, dw);
            continue;
        }
#endif

        /* ====================================================================
         * AFFINE (PREDICTOR) STEP
         * ==================================================================== */

#if FN_TIMING
        t_phase = ctools_timer_seconds();
#endif
        /* SIMD-optimized scaling: compute diagonal scaling q and residual r */
        compute_scaling(q, r, z, x_p, w, s, N);
#if FN_TIMING
        fn_time_scaling += ctools_timer_seconds() - t_phase;
        t_phase = ctools_timer_seconds();
#endif

        /* QR works directly on the weighted design and does not use X'QX. */
        if (!use_qr) blas_xtdx(XqX, X, N, K, q);
#if FN_TIMING
        fn_time_xtdx += ctools_timer_seconds() - t_phase;
        t_phase = ctools_timer_seconds();
#endif

        /* Add regularization */
        if (!use_qr) {
            for (j = 0; j < K; j++) XqX[j * K + j] += ridge ? ridge[j] : IPM_SMALL;
        }

        /* Compute qr = q .* r for the RHS */
        for (i = 0; i < N; i++) {
            Xq[i] = q[i] * r[i];  /* Reuse Xq as temp for q.*r */
        }

        /* Compute Xqr = X' * (q .* r) using single BLAS dgemv transpose */
        if (!use_qr) blas_dgemv(1, N, K, 1.0, X, N, Xq, 0.0, Xqr);

        /* Solve (X'QX) * dy = Xqr via Cholesky */
        if (use_qr) {
            if (cqreg_weighted_qr(X, q, Xq, N, K, dy)) break;
        } else {
            if (cqreg_cholesky(XqX, K) != 0) break;
            memcpy(dy, Xqr, K * sizeof(ST_double));
            cqreg_solve_cholesky(XqX, dy, K);
        }
#if FN_TIMING
        fn_time_cholesky += ctools_timer_seconds() - t_phase;
        t_phase = ctools_timer_seconds();
#endif

        /* Compute tmp = X * dy using BLAS for vectorization */
        blas_dgemv(0, N, K, 1.0, X, N, dy, 0.0, tmp);

        /* SIMD-optimized fused direction computation:
         * dx = q .* (X*dy - r), ds = -dx
         * dz = -z .* (1 + dx./x_p), dw = -w .* (1 + ds./s)
         */
        compute_directions(dx, ds, dz, dw, q, tmp, r, z, x_p, w, s, N);
#if FN_TIMING
        fn_time_direction += ctools_timer_seconds() - t_phase;
        t_phase = ctools_timer_seconds();
#endif

        /* ====================================================================
         * COMPUTE STEP LENGTHS (fused loop for 8x speedup)
         * ==================================================================== */

        ST_double fp, fd;
        compute_step_lengths_fused(&fp, &fd, x_p, s, z, w, dx, ds, dz, dw, damping, N);
#if FN_TIMING
        fn_time_steplength += ctools_timer_seconds() - t_phase;
        t_phase = ctools_timer_seconds();
#endif

        if (iter < 5 || iter % 50 == 0) {
            IPM_LOG("Affine: fp=%.6f, fd=%.6f\n", fp, fd);
            IPM_LOG("dy: [");
            for (j = 0; j < K; j++) IPM_LOG("%.6f ", dy[j]);
            IPM_LOG("]\n");
        }

        /* ====================================================================
         * CORRECTOR STEP (if full step not feasible)
         * ==================================================================== */

        if (fp < 1.0 || fd < 1.0) {
#if FN_TIMING
            double t_corr = ctools_timer_seconds();
#endif
            /* SIMD-optimized loop1: compute g0, gfpfd, and corrector intermediates */
            ST_double g0 = 0.0, gfpfd = 0.0;
            ST_double *dxdz = fx;
            ST_double *dsdw = fs;
            ST_double *xinv = fw;
            /* sinv already points to pre-allocated ipm->fn_sinv */

            corrector_loop1(&g0, &gfpfd, dxdz, dsdw, xinv, sinv,
                           z, x_p, w, s, dz, dx, dw, ds, fp, fd, N);
            /* The second-order terms of dz and dw are dx*dz/x and ds*dw/s; the
             * first attempt leaves out the divisions. */
            if (use_qr || restart) for (i = 0; i < N; i++) {
                dxdz[i] *= xinv[i];
                dsdw[i] *= sinv[i];
            }

            ST_double mu = pow(gfpfd / g0, 3.0) * g0 / (2.0 * N);
#if FN_TIMING
            fn_corr_loop1 += ctools_timer_seconds() - t_corr;
            t_corr = ctools_timer_seconds();
#endif

            /* Fused loop: compute xi, r, and qr in one pass */
            for (i = 0; i < N; i++) {
                ST_double xi_i = mu * (xinv[i] - sinv[i]);
                ST_double r_i = z[i] - w[i] + dxdz[i] - dsdw[i] - xi_i;
                Xq[i] = q[i] * r_i;  /* qr for RHS */
                fz[i] = xi_i;  /* Store xi for later use */
            }
            ST_double *xi = fz;
#if FN_TIMING
            fn_corr_loop2 += ctools_timer_seconds() - t_corr;
            t_corr = ctools_timer_seconds();
#endif

            /* Recompute Xqr = X' * (q .* r) using single BLAS dgemv transpose */
            if (!use_qr) blas_dgemv(1, N, K, 1.0, X, N, Xq, 0.0, Xqr);

            if (use_qr) {
                if (cqreg_weighted_qr(X, q, Xq, N, K, dy)) break;
            } else {
                /* q and X are unchanged: reuse the predictor's Cholesky factor. */
                memcpy(dy, Xqr, K * sizeof(ST_double));
                cqreg_solve_cholesky(XqX, dy, K);
            }
#if FN_TIMING
            fn_corr_gemv1 += ctools_timer_seconds() - t_corr;
            t_corr = ctools_timer_seconds();
#endif

            /* Recompute tmp = X * dy using BLAS */
            blas_dgemv(0, N, K, 1.0, X, N, dy, 0.0, tmp);
#if FN_TIMING
            fn_corr_gemv2 += ctools_timer_seconds() - t_corr;
            t_corr = ctools_timer_seconds();
#endif

            /* SIMD-optimized loop3: recompute corrected directions */
            corrector_loop3(dx, ds, dz, dw, q, tmp, xi, z, w,
                           dxdz, dsdw, xinv, sinv, mu, N);
#if FN_TIMING
            fn_corr_loop3 += ctools_timer_seconds() - t_corr;
            t_corr = ctools_timer_seconds();
#endif

            /* Recompute step lengths (fused loop) */
            compute_step_lengths_fused(&fp, &fd, x_p, s, z, w, dx, ds, dz, dw, damping, N);
#if FN_TIMING
            fn_corr_step += ctools_timer_seconds() - t_corr;
#endif

            if (iter < 5 || iter % 50 == 0) {
                IPM_LOG("Corrector: fp=%.6f, fd=%.6f, mu=%.6e\n", fp, fd, mu);
                IPM_LOG("Corrector dy: [");
                for (j = 0; j < K; j++) IPM_LOG("%.6f ", dy[j]);
                IPM_LOG("]\n");

                /* Debug: find why fd = 0 */
                ST_double min_fz = 1e20, min_fw = 1e20;
                ST_int min_fz_idx = -1, min_fw_idx = -1;
                for (i = 0; i < N; i++) {
                    if (fz[i] < min_fz) { min_fz = fz[i]; min_fz_idx = i; }
                    if (fw[i] < min_fw) { min_fw = fw[i]; min_fw_idx = i; }
                }
                (void)min_fz_idx; (void)min_fw_idx;  /* Used in IPM_LOG when enabled */
                IPM_LOG("min fz=%.6e at i=%d (z=%.6e, dz=%.6e)\n",
                        min_fz, min_fz_idx, z[min_fz_idx], dz[min_fz_idx]);
                IPM_LOG("min fw=%.6e at i=%d (w=%.6e, dw=%.6e)\n",
                        min_fw, min_fw_idx, w[min_fw_idx], dw[min_fw_idx]);
            }
            /* sinv is pre-allocated, no free needed */
        }
#if FN_TIMING
        fn_time_corrector += ctools_timer_seconds() - t_phase;
        t_phase = ctools_timer_seconds();
#endif

        /* ====================================================================
         * UPDATE VARIABLES
         * ==================================================================== */

        if (iter < 5 || iter % 50 == 0) {
            IPM_LOG("Before update y_d: [");
            for (j = 0; j < K; j++) IPM_LOG("%.6f ", y_d[j]);
            IPM_LOG("]\n");
            IPM_LOG("Update: y_d += %.6f * dy\n", fd);
        }

        /* One step length for all variables keeps the products z*x and w*s
         * closer together than the longest step for each side */
        if (restart) fp = fd = fmin(fp, fd);

        /* Update dual coefficients: y_d += fd*dy (small loop, K elements) */
        for (j = 0; j < K; j++) {
            y_d[j] += fd * dy[j];
        }

        if (iter < 5 || iter % 50 == 0) {
            IPM_LOG("After update y_d: [");
            for (j = 0; j < K; j++) IPM_LOG("%.6f ", y_d[j]);
            IPM_LOG("]\n");
        }

        /* SIMD-optimized update: update all primal/dual variables and compute gap */
        gap = update_variables(x_p, s, z, w, dx, ds, dz, dw, fp, fd, N);
#if FN_TIMING
        fn_time_update += ctools_timer_seconds() - t_phase;
#endif

    } /* End main loop */
    free(ridge);
#if CQREG_FUSED
    free(fuse.partial);
#endif

    ipm->time_iterate = ctools_timer_seconds() - rt_phase_start;
    rt_phase_start = ctools_timer_seconds();

    /* ========================================================================
     * FINALIZE: beta = -y_d (the return value is negative of dual variable)
     * ======================================================================== */

    IPM_LOG("\n=== Final ===\n");
    IPM_LOG("Iterations: %d\n", iter);
    IPM_LOG("Final gap: %.6e\n", gap);
    IPM_LOG("Final y_d: [");
    for (j = 0; j < K; j++) IPM_LOG("%.6f ", y_d[j]);
    IPM_LOG("]\n");

    for (j = 0; j < K; j++) {
        beta[j] = -y_d[j];
    }

    IPM_LOG("Final beta (=-y_d): [");
    for (j = 0; j < K; j++) IPM_LOG("%.6f ", beta[j]);
    IPM_LOG("]\n");

    /* Store results in ipm state */
    ipm->iterations = iter;
    ipm->converged = isfinite(gap) && gap >= 0.0 && gap < ipm_tol;
    for (j = 0; j < K; j++) {
        if (!isfinite(beta[j])) ipm->converged = 0;
    }
    if (!ipm->converged) {
        if (ipm->config.verbose) ctools_error("cqreg", "solver gap %.17g (required < %.17g), iteration %d", gap, ipm_tol, iter);
        ipm_debug_close();
        return -(iter > 0 ? iter : 1);
    }

    /*
     * For auxiliary solves (sparsity estimation), we only need beta.
     * Skip the expensive crossover and residual computation.
     */
    if (ipm->config.skip_crossover) {
        memcpy(ipm->beta, beta, K * sizeof(ST_double));
        ipm->time_crossover = 0.0;
        IPM_LOG("skip_crossover: returning beta only\n");
        ipm_debug_close();
#if FN_TIMING
        fn_timing_report(N, K, ipm->config.verbose);
#endif
        return iter > 0 ? iter : 1;
    }

crossover_from_beta:
    /* Compute residuals from IPM solution */
    blas_dgemv(0, N, K, 1.0, X, N, beta, 0.0, ipm->r_primal);
    for (i = 0; i < N; i++) {
        ipm->r_primal[i] = Y[i] - ipm->r_primal[i];
    }

    /*
     * Crossover: Convert IPM interior-point solution to exact LP vertex.
     *
     * The IPM gives an approximate solution in the interior of the optimal
     * face. The exact LP vertex has K observations with residual = 0 (the
     * "basis"). We first try the observations with the smallest absolute
     * residuals; if they are dependent (ties) or give a worse objective, a
     * purification step finds a basis. A solution is accepted only if the QR
     * objective does not increase; its basis is recorded in ipm->basis.
     */
    {
        /* Compute IPM objective value: sum_i rho_tau(r_i) */
        ST_double obj_ipm = 0.0;
        for (i = 0; i < N; i++) {
            ST_double ri = ipm->r_primal[i];
            obj_ipm += (ri >= 0) ? tau * ri : (tau - 1.0) * ri;
        }
        /* Accept only if objective is no worse (within small tolerance) */
        ST_double obj_tol = fabs(obj_ipm) * 1e-8 + 1e-10;

        /* Find K observations with smallest |residual| using partial selection */
        ST_int *idx = (ST_int *)malloc((size_t)N * sizeof(ST_int));
        ST_double *ar = (ST_double *)malloc((size_t)N * sizeof(ST_double));
        ST_double *Ab = (ST_double *)malloc((size_t)K * (K + 1) * sizeof(ST_double));
        ST_double *beta_cross = (ST_double *)malloc((size_t)K * sizeof(ST_double));

        /* Without the crossover the coefficients could be another optimum and
         * e(nonunique) unknown, which must not pass for a result */
        if (idx == NULL || ar == NULL || Ab == NULL || beta_cross == NULL) {
            free(idx); free(ar); free(Ab); free(beta_cross);
            ipm->no_memory = 1;
            ipm->converged = 0;
            ipm_debug_close();
            return -1;
        }
        {
            for (i = 0; i < N; i++) {
                idx[i] = i;
                ar[i] = fabs(ipm->r_primal[i]);
            }

            /* Partial sort: find K smallest */
            for (ST_int k_sel = 0; k_sel < K; k_sel++) {
                ST_int mi = k_sel;
                for (i = k_sel + 1; i < N; i++) {
                    if (ar[i] < ar[mi]) mi = i;
                }
                if (mi != k_sel) {
                    ST_double td = ar[k_sel]; ar[k_sel] = ar[mi]; ar[mi] = td;
                    ST_int ti = idx[k_sel]; idx[k_sel] = idx[mi]; idx[mi] = ti;
                }
            }

            int accepted = 0;
            if (cqreg_basis_solve(Y, X, N, K, idx, Ab, beta_cross) == 0) {
                ST_double obj_cross = cqreg_fn_objective(Y, X, N, K, tau, beta_cross);
                if (obj_cross <= obj_ipm + obj_tol) {
                    IPM_LOG("Crossover: accepted (obj %.6e -> %.6e)\n", obj_ipm, obj_cross);
                    accepted = 1;
                } else {
                    IPM_LOG("Crossover: rejected (obj %.6e -> %.6e)\n", obj_ipm, obj_cross);
                }
            }

            /* Tied data: purify from the interior solution. The FN workspace
             * (fn_r, fn_tmp, fn_Xq, fn_q) is free once the iterations end. */
            if (!accepted) {
                memcpy(ipm->fn_r, ipm->r_primal, (size_t)N * sizeof(ST_double));
                if (cqreg_purify_basis(X, N, K, tau, ipm->fn_r, ipm->fn_tmp,
                                       ipm->fn_Xq, ipm->fn_q, idx) == 0 &&
                    cqreg_basis_solve(Y, X, N, K, idx, Ab, beta_cross) == 0) {
                    ST_double obj_cross = cqreg_fn_objective(Y, X, N, K, tau, beta_cross);
                    if (obj_cross <= obj_ipm + obj_tol) {
                        IPM_LOG("Purification: accepted (obj %.6e -> %.6e)\n", obj_ipm, obj_cross);
                        accepted = 1;
                    }
                }
            }

            if (accepted) {
                memcpy(beta, beta_cross, K * sizeof(ST_double));
                if (ipm->basis != NULL) {
                    memcpy(ipm->basis, idx, (size_t)K * sizeof(ST_int));
                    ipm->basis_ok = 1;
                }
            }
        }
        free(idx); free(ar); free(Ab); free(beta_cross);
    }

    IPM_LOG("Final beta: [");
    for (j = 0; j < K; j++) IPM_LOG("%.6f ", beta[j]);
    IPM_LOG("]\n");
    ipm_debug_close();

    /* Recompute residuals with final beta */
    blas_dgemv(0, N, K, 1.0, X, N, beta, 0.0, ipm->r_primal);
    for (i = 0; i < N; i++) {
        ipm->r_primal[i] = Y[i] - ipm->r_primal[i];  /* r = Y - X*beta */
        if (ipm->r_primal[i] >= 0) {
            ipm->u[i] = ipm->r_primal[i];
            ipm->v[i] = 0.0;
        } else {
            ipm->u[i] = 0.0;
            ipm->v[i] = -ipm->r_primal[i];
        }
    }
    memcpy(ipm->beta, beta, K * sizeof(ST_double));
    ipm->time_crossover = ctools_timer_seconds() - rt_phase_start;

#if FN_TIMING
    fn_timing_report(N, K, ipm->config.verbose);
#endif

    /* No cleanup needed - all arrays are pre-allocated in IPM state */
    return iter > 0 ? iter : 1;
}

/*
 * Up to four attempts, each with the requested iteration limit and tolerance:
 * the plain iteration, the same with QR, a restart, and the restart with QR if
 * its normal equations broke down.
 *
 * The plain start puts every observation on the boundary (one of z and w is
 * exactly 0). That costs little near the median, but at a tail quantile the
 * first steps can end at the boundary, and the iteration then creeps for
 * hundreds of iterations with 20,000 rows. The restart begins inside the
 * feasible region: both slacks get IPM_RESTART_SHIFT (z - w is still the
 * residual; the response is in units of its spread). Its second-order terms are
 * complete, and it takes one, slightly shorter step for all variables. On 20,000
 * to 199,000 rows with normal, t(2), Pareto(1.5), lognormal and discrete errors
 * at quantiles .001 to .999 it needed at most about 110 iterations, and with
 * Cauchy errors 173. Separate step lengths needed up to half as many again.
 *
 * The restart comes last because the plain iteration needs fewer iterations
 * near the median and its results stay as they are wherever it converges.
 * test_cqreg_native and tests/stata/commands/cqreg/errors_and_convergence.do
 * have tail quantiles that only the restart solves.
 */
ST_int cqreg_fn_solve(cqreg_ipm_state *ipm, const ST_double *Y,
    const ST_double *X, ST_double tau, ST_double *beta)
{
    ST_int result = cqreg_fn_solve_core(ipm, Y, X, tau, beta, 0, 0);
#define CQREG_RETRY (!ipm->converged && !ipm->no_memory && !ctools_cancel_requested())
    if (CQREG_RETRY)
        result = cqreg_fn_solve_core(ipm, Y, X, tau, beta, 1, 0);
    if (CQREG_RETRY)
        result = cqreg_fn_solve_core(ipm, Y, X, tau, beta, 0, 1);
    if (CQREG_RETRY && ipm->iterations < ipm->config.maxiter)
        result = cqreg_fn_solve_core(ipm, Y, X, tau, beta, 1, 1);
#undef CQREG_RETRY
    return result;
}
