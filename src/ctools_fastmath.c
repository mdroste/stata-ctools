/*
    ctools_fastmath.c
    Fast-mode elementary functions for the expression evaluator (see
    ctools_fastmath.h). The kernels are written once, in
    ctools_fastmath_kernels.inc, for vectors of FM_L doubles, and included
    for 2 lanes everywhere and for 4 lanes with AVX2 on x86 (chosen at run
    time). Constants and the exp table come from ctools_fastmath_tables.inc
    (tools/generation/generate_fastmath_tables.py).

    The log, atan and atan2 kernels follow fdlibm (e_log.c, s_atan.c,
    e_atan2.c):

      Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
      Developed at SunPro, a Sun Microsystems, Inc. business.
      Permission to use, copy, modify, and distribute this software is
      freely granted, provided that this notice is preserved.

    The exp kernel follows the design of ARM's optimized-routines (a table
    of 2^(i/128) with tails); its table is recomputed by the generator.

    License: MIT (fdlibm parts as above)
*/

#include "ctools_fastmath.h"
#include "ctools_expr.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "ctools_fastmath_tables.inc"

#if defined(__x86_64__) || defined(_M_X64)
#define FM_X86 1
#else
#define FM_X86 0
#endif

#define FM_L 2
#define FM_ATTR
#include "ctools_fastmath_kernels.inc"
#undef FM_L
#undef FM_ATTR

#if FM_X86
#define FM_L 4
#define FM_ATTR __attribute__((target("avx2")))
#include "ctools_fastmath_kernels.inc"
#undef FM_L
#undef FM_ATTR

/* 1 for AVX2. Read once; the race between first callers is benign (every
 * caller computes the same value). */
static int fm_avx2(void)
{
    static int state = -1;
    int s = __atomic_load_n(&state, __ATOMIC_RELAXED);
    if (s < 0)
    {
        const char *isa = getenv("CTOOLS_FASTMATH_ISA");
        if (isa && !strcmp(isa, "sse2"))
            s = 0;
        else if (isa && !strcmp(isa, "avx2"))
            s = 1;
        else
        {
            __builtin_cpu_init(); /* idempotent; needed before constructors */
            s = __builtin_cpu_supports("avx2") ? 1 : 0;
        }
        __atomic_store_n(&state, s, __ATOMIC_RELAXED);
    }
    return s;
}
#define FM_CALL(name, ...) (fm_avx2() ? name##_4(__VA_ARGS__) : name##_2(__VA_ARGS__))
#else
#define FM_CALL(name, ...) name##_2(__VA_ARGS__)
#endif

int ctools_fm_lanes(void)
{
#if FM_X86
    return fm_avx2() ? 4 : 2;
#else
    return 2;
#endif
}

void ctools_fm_exp_n(double *out, const double *a, int n, double m)
{
    if (FM_CALL(fm_exp_arr, out, a, n, m))
        for (int i = 0; i < n; i++)
            if (a[i] >= -709 && a[i] < -708)
                out[i] = ce_exp(a[i], m);
}

void ctools_fm_ln_n(double *out, const double *a, int n, double m)
{
    FM_CALL(fm_ln_arr, out, a, n, m, 1.0);
}

void ctools_fm_log10_n(double *out, const double *a, int n, double m)
{
    FM_CALL(fm_ln_arr, out, a, n, m, CE_LN10);
}

void ctools_fm_logit_n(double *out, const double *a, int n, double m)
{
    FM_CALL(fm_logit_arr, out, a, n, m);
}

void ctools_fm_invlogit_n(double *out, const double *a, int n, double m)
{
    if (FM_CALL(fm_invlogit_arr, out, a, n, m))
        for (int i = 0; i < n; i++)
            if (a[i] < m && fabs(a[i]) > 708 && fabs(a[i]) <= 709)
                out[i] = ce_invlogit(a[i], m);
}

static int fm_trig_far(double x, double m)
{
    return x < m && fabs(x) > FM_TRIG_MAX && fabs(x) <= 1e18;
}

void ctools_fm_sin_n(double *out, const double *a, int n, double m)
{
    if (FM_CALL(fm_sin_arr, out, a, n, m))
        for (int i = 0; i < n; i++)
            if (fm_trig_far(a[i], m))
                out[i] = ce_sin(a[i], m);
}

void ctools_fm_cos_n(double *out, const double *a, int n, double m)
{
    if (FM_CALL(fm_cos_arr, out, a, n, m))
        for (int i = 0; i < n; i++)
            if (fm_trig_far(a[i], m))
                out[i] = ce_cos(a[i], m);
}

void ctools_fm_atan_n(double *out, const double *a, int n, double m)
{
    FM_CALL(fm_atan_arr, out, a, n, m);
}

void ctools_fm_atan2_n(double *out, const double *y, const double *x, int n, double m)
{
    if (FM_CALL(fm_atan2_arr, out, y, x, n, m))
        for (int i = 0; i < n; i++)
            if (y[i] == 0 && x[i] == 0)
                out[i] = ce_atan2(y[i], x[i], m);
}

static int fm_hyp_far(double x, double m) { return x < m && x >= -709 && fabs(x) > FM_HYP_MAX; }

void ctools_fm_sinh_n(double *out, const double *a, int n, double m)
{
    if (FM_CALL(fm_sinh_arr, out, a, n, m))
        for (int i = 0; i < n; i++)
            if (fm_hyp_far(a[i], m))
                out[i] = ce_sinh(a[i], m);
}

void ctools_fm_cosh_n(double *out, const double *a, int n, double m)
{
    if (FM_CALL(fm_cosh_arr, out, a, n, m))
        for (int i = 0; i < n; i++)
            if (fm_hyp_far(a[i], m))
                out[i] = ce_cosh(a[i], m);
}

void ctools_fm_expm1_n(double *out, const double *a, int n, double m)
{
    if (FM_CALL(fm_expm1_arr, out, a, n, m))
        for (int i = 0; i < n; i++)
            if (a[i] < m && fabs(a[i]) > FM_HYP_MAX)
                out[i] = ce_expm1(a[i], m);
}

void ctools_fm_ln1p_n(double *out, const double *a, int n, double m)
{
    FM_CALL(fm_ln1p_arr, out, a, n, m, 1.0);
}

void ctools_fm_ln1m_n(double *out, const double *a, int n, double m)
{
    FM_CALL(fm_ln1p_arr, out, a, n, m, -1.0);
}
