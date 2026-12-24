/*
    ctools_fastmath.h
    ctools' own elementary functions for cgenerate's default (fast) mode

    The expression evaluator (ctools_expr.h) computes exp(), ln(), sin()
    and the other C-library functions of the generate grammar here unless
    the statement asks for exact mode. Each kernel is within 2 ulp of the
    correctly rounded result (about 4.4e-16 relative; logit() of the log of
    the rounded quotient p/(1-p), as in Stata), has no data-dependent
    branches and works on 2 values at a time (NEON or SSE2), or 4 with AVX2
    on x86 CPUs that have it. No step uses fused multiply-add, so every
    platform and lane width computes the same bits. Values outside a
    kernel's fast range (subnormal exp results, |x| > 1.5e6 in sin and cos,
    atan2(0, 0), |x| > 708 in expm1, sinh and cosh) take the exact path.

    Each array function applies Stata's semantics as the matching ce_*
    function does (missing values, domains, the -709/709 bounds of exp and
    finite results at or above missing), so the two modes differ only in the
    last bits of in-domain values. out must not overlap the inputs.

    Powers other than integers up to 64, exp(y * ln x) in Stata, and invcloglog(x) = 1 -
    exp(-exp(x)) magnify a last-bit difference of ln or exp (by |y ln x|,
    and by about exp(-x) for negative x), so the evaluator keeps them exact
    in both modes, as it does the random-number functions.

    Environment: CTOOLS_FASTMATH_ISA=sse2 or avx2 forces the lane width on
    x86 (validation only; "avx2" on a CPU without AVX2 faults).

    License: MIT. The atan reduction, the log formula and their polynomial
    coefficients come from fdlibm (docs/licenses/THIRD_PARTY_NOTICES).
*/

#ifndef CTOOLS_FASTMATH_H
#define CTOOLS_FASTMATH_H

/* m is the system missing value (SV_missval). */
void ctools_fm_exp_n(double *out, const double *a, int n, double m);
void ctools_fm_ln_n(double *out, const double *a, int n, double m);
void ctools_fm_log10_n(double *out, const double *a, int n, double m);
void ctools_fm_logit_n(double *out, const double *a, int n, double m);
void ctools_fm_invlogit_n(double *out, const double *a, int n, double m);
void ctools_fm_sin_n(double *out, const double *a, int n, double m);
void ctools_fm_cos_n(double *out, const double *a, int n, double m);
void ctools_fm_atan_n(double *out, const double *a, int n, double m);
void ctools_fm_atan2_n(double *out, const double *y, const double *x, int n, double m);
void ctools_fm_sinh_n(double *out, const double *a, int n, double m);
void ctools_fm_cosh_n(double *out, const double *a, int n, double m);
void ctools_fm_expm1_n(double *out, const double *a, int n, double m);
void ctools_fm_ln1p_n(double *out, const double *a, int n, double m);
void ctools_fm_ln1m_n(double *out, const double *a, int n, double m);
/* The lane width in use: 2, or 4 on x86 with AVX2. */
int ctools_fm_lanes(void);

#endif /* CTOOLS_FASTMATH_H */
