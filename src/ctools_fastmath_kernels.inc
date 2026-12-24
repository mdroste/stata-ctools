/* Fast math kernels and array loops for FM_L lanes, included by
   ctools_fastmath.c once per lane width with FM_L (2 or 4) and FM_ATTR (empty,
   or the AVX2 target attribute) defined. Every lane width computes the same
   operations in the same order, so the results are identical bits.
   With FM_KERNELS_ONLY defined (binary/binary_kernels.c) the array loops are
   left out and the short names (vd, SEL, SP, ...) stay defined for the
   includer's own kernels, until ctools_fastmath_undef.inc. */

#define FM_CAT2(a, b) a##b
#define FM_CAT(a, b) FM_CAT2(a, b)
#define FM_N(name) FM_CAT(FM_CAT(name, _), FM_L)

typedef double FM_N(fm_vd) __attribute__((vector_size(8 * FM_L)));
typedef int64_t FM_N(fm_vl) __attribute__((vector_size(8 * FM_L)));
typedef uint64_t FM_N(fm_vu) __attribute__((vector_size(8 * FM_L)));
#define vd FM_N(fm_vd)
#define vl FM_N(fm_vl)
#define vu FM_N(fm_vu)
#define FMI static inline __attribute__((always_inline)) FM_ATTR
#define SEL FM_N(fm_sel)
#define SP FM_N(fm_sp)
#define ANY FM_N(fm_any)

FMI vd SEL(vl m, vd a, vd b) { return (vd)(((vl)a & m) | ((vl)b & ~m)); }
FMI vd SP(double x)
{
    vd v;
    for (int j = 0; j < FM_L; j++)
        v[j] = x;
    return v;
}
FMI int ANY(vl m)
{
    int64_t r = 0;
    for (int j = 0; j < FM_L; j++)
        r |= m[j];
    return r != 0;
}
FMI vd FM_N(fm_abs)(vd x) { return (vd)((vu)x & 0x7fffffffffffffffULL); }
FMI vd FM_N(fm_signof)(vd r, vd x) { return (vd)((vu)r | ((vu)x & 0x8000000000000000ULL)); }

/* exp(x) for -708 <= x <= 709: 2^(i/128) from the table times a degree-5
 * polynomial in |r| <= ln2/256 (ARM's optimized-routines design). */
FMI vd FM_N(fm_exp)(vd x)
{
    vd kd = x * fm_exp_invln2n + 0x1.8p52;
    vu ki = (vu)kd;
    kd = kd - 0x1.8p52;
    vd r = x + kd * fm_exp_negln2hin;
    r = r + kd * fm_exp_negln2lon;
    vu idx = (ki & (FM_EXP_N - 1)) * 2, top = ki << 45, tb, sb;
    for (int j = 0; j < FM_L; j++)
    {
        tb[j] = fm_exp_tab[idx[j]];
        sb[j] = fm_exp_tab[idx[j] + 1];
    }
    vd tail = (vd)tb, scale = (vd)(sb + top);
    vd r2 = r * r;
    vd tmp = tail + r + r2 * (0.5 + r * (1.0 / 6)) + r2 * r2 * ((1.0 / 24) + r * (1.0 / 120));
    return scale + scale * tmp;
}

/* ln(x) for finite x > 0, subnormals included: fdlibm's e_log.c without
 * branches (x = 2^k (1 + f), s = f / (2 + f), both of its final formulas
 * computed and one selected by the mantissa, as fdlibm does). */
FMI vd FM_N(fm_ln)(vd x)
{
    const double ln2_hi = 6.93147180369123816490e-01, ln2_lo = 1.90821492927058770002e-10,
                 Lg1 = 6.666666666666735130e-01, Lg2 = 3.999999999940941908e-01,
                 Lg3 = 2.857142874366239149e-01, Lg4 = 2.222219843214978396e-01,
                 Lg5 = 1.818357216161805012e-01, Lg6 = 1.531383769920937332e-01,
                 Lg7 = 1.479819860511658591e-01;
    vl sub = x < 0x1p-1022;
    x = SEL(sub, x * 0x1p54, x);
    vu ix = (vu)x;
    vu tmp = ix - 0x3fe6a09e667f3bcdULL;
    vl k = (vl)tmp >> 52;
    vd zz = (vd)(ix - (tmp & 0xfff0000000000000ULL));
    vd dk = (vd)((vu)k + 0x4338000000000000ULL) - 0x1.8p52;
    dk = dk - (vd)((vu)SP(54.0) & (vu)sub);
    vd f = zz - 1.0;
    vd s = f / (2.0 + f);
    vd z = s * s, w = z * z;
    vd t1 = w * (Lg2 + w * (Lg4 + w * Lg6));
    vd t2 = z * (Lg1 + w * (Lg3 + w * (Lg5 + w * Lg7)));
    vd R = t2 + t1;
    vd hfsq = 0.5 * f * f;
    vd a = dk * ln2_hi - ((hfsq - (s * (hfsq + R) + dk * ln2_lo)) - f);
    vd b = dk * ln2_hi - ((s * (f - R) - dk * ln2_lo) - f);
    /* fdlibm: mantissa high word in [0x6147a, 0x6b851] takes the first */
    vd m1 = (vd)((ix & 0x000fffff00000000ULL) | 0x3ff0000000000000ULL);
    vl big = (m1 >= 0x1.6147ap+0) & (m1 <= 0x1.6b851p+0);
    return SEL(big, a, b);
}

/* sin(r + rr) for |r| <= pi/2 (+ a little) and a tail rr: the Taylor
 * series to degree 21, and rr times cos(r). */
FMI vd FM_N(fm_sinpoly)(vd r, vd rr)
{
    vd r2 = r * r;
    vd p = SP(1.0 / 51090942171709440000.0);
    p = -1.0 / 121645100408832000.0 + r2 * p;
    p = 1.0 / 355687428096000.0 + r2 * p;
    p = -1.0 / 1307674368000.0 + r2 * p;
    p = 1.0 / 6227020800.0 + r2 * p;
    p = -1.0 / 39916800.0 + r2 * p;
    p = 1.0 / 362880.0 + r2 * p;
    p = -1.0 / 5040.0 + r2 * p;
    p = 1.0 / 120.0 + r2 * p;
    p = -1.0 / 6.0 + r2 * p;
    vd c = 1.0 - r2 * (0.5 - r2 * (1.0 / 24));
    return r + (r * (r2 * p) + rr * c);
}

/* a - q (h1 + h2 + h3 + h4) as y0 + y1, for q * h1 .. q * h3 exact: each
 * subtraction is a TwoSum, so the result keeps about 100 bits. */
FMI vd FM_N(fm_reduce)(vd a, vd q, double h1, double h2, double h3, double h4, vd *y1)
{
    vd b = -(q * h1);
    vd r = a + b, bb = r - a;
    vd e = (a - (r - bb)) + (b - bb);
    b = -(q * h2);
    vd s = r + b;
    bb = s - r;
    e = e + ((r - (s - bb)) + (b - bb));
    b = -(q * h3);
    r = s + b;
    bb = r - s;
    e = e + ((s - (r - bb)) + (b - bb));
    e = e - q * h4;
    vd y0 = r + e;
    *y1 = (r - y0) + e;
    return y0;
}

/* sin(x) for |x| <= 1.5e6: x = k pi + r, sin(x) = (-1)^k sin(r). */
FMI vd FM_N(fm_sin)(vd x)
{
    vd kd = x * fm_invpi + 0x1.8p52;
    vu ki = (vu)kd;
    kd = kd - 0x1.8p52;
    vd y1, y0 = FM_N(fm_reduce)(x, kd, fm_pi1, fm_pi2, fm_pi3, fm_pi4, &y1);
    vd y = FM_N(fm_sinpoly)(y0, y1);
    return SEL(x == 0.0, x, (vd)((vu)y ^ (ki << 63))); /* sin(-0) is -0 */
}

/* cos(x) for |x| <= 1.5e6: x = (k + 1/2) pi + r, cos(x) = (-1)^(k+1) sin(r). */
FMI vd FM_N(fm_cos)(vd x)
{
    vd kd = (x * fm_invpi - 0.5) + 0x1.8p52;
    vu ki = (vu)kd;
    kd = kd - 0x1.8p52;
    vd q = 2.0 * kd + 1.0;
    vd y1, y0 = FM_N(fm_reduce)(x, q, fm_pio2_1, fm_pio2_2, fm_pio2_3, fm_pio2_4, &y1);
    vd y = FM_N(fm_sinpoly)(y0, y1);
    return (vd)((vu)y ^ ((ki + 1) << 63));
}

/* atan(ax) for ax >= 0: fdlibm's s_atan.c, its interval selection done
 * with selects (one division for every interval). */
FMI vd FM_N(fm_atanp)(vd ax)
{
    const double aT0 = 3.33333333333329318027e-01, aT1 = -1.99999999998764832476e-01,
                 aT2 = 1.42857142725034663711e-01, aT3 = -1.11111104054623557880e-01,
                 aT4 = 9.09088713343650656196e-02, aT5 = -7.69187620504482999495e-02,
                 aT6 = 6.66107313738753120669e-02, aT7 = -5.83357013379057348645e-02,
                 aT8 = 4.97687799461593236017e-02, aT9 = -3.65315727442169155270e-02,
                 aT10 = 1.62858201153657823623e-02;
    vl c0 = ax < 0.4375, c1 = ax < 0.6875, c2 = ax < 1.1875, c3 = ax < 2.4375;
    vd one = SP(1.0), zero = SP(0.0);
    vd num = SEL(c0, ax, SEL(c1, 2.0 * ax - 1.0, SEL(c2, ax - 1.0, SEL(c3, ax - 1.5, -one))));
    vd den = SEL(c0, one, SEL(c1, 2.0 + ax, SEL(c2, ax + 1.0, SEL(c3, 1.0 + 1.5 * ax, ax))));
    vd hi = SEL(c0, zero,
                SEL(c1, SP(fm_atanhi_05),
                    SEL(c2, SP(fm_atanhi_1), SEL(c3, SP(fm_atanhi_15), SP(fm_pio2_hi)))));
    vd lo = SEL(c0, zero,
                SEL(c1, SP(fm_atanlo_05),
                    SEL(c2, SP(fm_atanlo_1), SEL(c3, SP(fm_atanlo_15), SP(fm_pio2_lo)))));
    vd t = num / den;
    vd z = t * t, w = z * z;
    vd s1 = z * (aT0 + w * (aT2 + w * (aT4 + w * (aT6 + w * (aT8 + w * aT10)))));
    vd s2 = w * (aT1 + w * (aT3 + w * (aT5 + w * (aT7 + w * aT9))));
    return hi - ((t * (s1 + s2) - lo) - t);
}
FMI vd FM_N(fm_atan)(vd x) { return FM_N(fm_signof)(FM_N(fm_atanp)(FM_N(fm_abs)(x)), x); }
/* atan2 for (y, x) other than (0, 0): atan(|y/x|), reflected for x < 0
 * (fdlibm's e_atan2.c general case), with the sign of y. */
FMI vd FM_N(fm_atan2)(vd y, vd x)
{
    vd z = FM_N(fm_atanp)(FM_N(fm_abs)(y / x));
    vd r = SEL(x < 0.0, fm_pi_hi - (z - fm_pi_lo), z);
    return FM_N(fm_signof)(r, y);
}

/* expm1(x) for |x| <= 708: x = k ln2 + r, |r| <= ln2/2, the Taylor series
 * to degree 14; 2^k (1 + p) - 1 as (2^k - 1) + 2^k p. */
FMI vd FM_N(fm_expm1)(vd x)
{
    vd kd = x * fm_invln2 + 0x1.8p52;
    vu ki = (vu)kd;
    kd = kd - 0x1.8p52;
    vd hi = x - kd * fm_ln2hi;
    vd r = hi - kd * fm_ln2lo;
    vd P = SP(1.0 / 87178291200.0);
    P = 1.0 / 6227020800.0 + r * P;
    P = 1.0 / 479001600.0 + r * P;
    P = 1.0 / 39916800.0 + r * P;
    P = 1.0 / 3628800.0 + r * P;
    P = 1.0 / 362880.0 + r * P;
    P = 1.0 / 40320.0 + r * P;
    P = 1.0 / 5040.0 + r * P;
    P = 1.0 / 720.0 + r * P;
    P = 1.0 / 120.0 + r * P;
    P = 1.0 / 24.0 + r * P;
    P = 1.0 / 6.0 + r * P;
    vd r2 = r * r;
    vd p = r + (r2 * 0.5 + r2 * r * P);
    vd t = (vd)((ki - 0x4338000000000000ULL + 1023) << 52);
    vd big = (t - 1.0) + t * p;
    return SEL(x == 0.0, x, SEL(kd == 0.0, p, big)); /* expm1(-0) is -0 */
}

/* ln1p(x) for x > -1: ln(1 + x) plus the rounding error of 1 + x over 1 + x. */
FMI vd FM_N(fm_ln1p)(vd x)
{
    vd u = 1.0 + x;
    vd c = SEL(u >= 2.0, 1.0 - (u - x), x - (u - 1.0));
    return SEL(x == 0.0, x, FM_N(fm_ln)(u) + c / u); /* ln1p(-0) is -0 */
}

/* sinh and cosh for |x| <= 708: their Taylor series below 1 (to degrees
 * 19 and 18), (e - 1/e) / 2 and (e + 1/e) / 2 with e = exp(|x|) above. */
FMI vd FM_N(fm_sinh)(vd x)
{
    vd ax = FM_N(fm_abs)(x);
    vd z = ax * ax;
    vd p = SP(1.0 / 121645100408832000.0);
    p = 1.0 / 355687428096000.0 + z * p;
    p = 1.0 / 1307674368000.0 + z * p;
    p = 1.0 / 6227020800.0 + z * p;
    p = 1.0 / 39916800.0 + z * p;
    p = 1.0 / 362880.0 + z * p;
    p = 1.0 / 5040.0 + z * p;
    p = 1.0 / 120.0 + z * p;
    p = 1.0 / 6.0 + z * p;
    vd series = ax + ax * (z * p);
    vl low = ax < 1.0;
    vd e = FM_N(fm_exp)(SEL(low, SP(1.0), ax));
    return FM_N(fm_signof)(SEL(low, series, 0.5 * e - 0.5 / e), x);
}
FMI vd FM_N(fm_cosh)(vd x)
{
    vd ax = FM_N(fm_abs)(x);
    vd z = ax * ax;
    vd p = SP(1.0 / 6402373705728000.0);
    p = 1.0 / 20922789888000.0 + z * p;
    p = 1.0 / 87178291200.0 + z * p;
    p = 1.0 / 479001600.0 + z * p;
    p = 1.0 / 3628800.0 + z * p;
    p = 1.0 / 40320.0 + z * p;
    p = 1.0 / 720.0 + z * p;
    p = 1.0 / 24.0 + z * p;
    p = 0.5 + z * p;
    vl low = ax < 1.0;
    vd e = FM_N(fm_exp)(SEL(low, SP(1.0), ax));
    return SEL(low, 1.0 + z * p, 0.5 * e + 0.5 / e);
}

/* exp(x^2) erfc(x) for finite x >= 0: a polynomial in
 * t = (x - 3) / (x + 3) over 1 + 2x, its powers taken in pairs. */
#define FM_P2(k) (fm_erfcx_p[k] + t * fm_erfcx_p[(k) + 1])
#define FM_P4(k) (FM_P2(k) + t2 * FM_P2((k) + 2))
#define FM_P8(k) (FM_P4(k) + t4 * FM_P4((k) + 4))
FMI vd FM_N(fm_erfcx)(vd x)
{
    vd t = (x - FM_ERFCX_C) / (x + FM_ERFCX_C);
    vd t2 = t * t, t4 = t2 * t2, t8 = t4 * t4;
    vd p = FM_P8(0) + t8 * (FM_P8(8) + t8 * (FM_P8(16) + t8 * fm_erfcx_p[24]));
    return p / (1.0 + 2.0 * x);
}
#undef FM_P2
#undef FM_P4
#undef FM_P8

#ifndef FM_KERNELS_ONLY
/* ---- array loops: Stata's semantics, as the ce_* functions; each returns
 * nonzero when some value needs the exact path (the caller finishes it). */

/* Run the statements (...) with x loaded from src for every FM_L values;
 * they set v, stored to dst. The last partial group pads with 1. */
#define FM_MAP1(n, src, dst, ...)                                                                  \
    do                                                                                             \
    {                                                                                              \
        int i_ = 0;                                                                                \
        for (; i_ + FM_L <= (n); i_ += FM_L)                                                       \
        {                                                                                          \
            vd x, v;                                                                               \
            memcpy(&x, (src) + i_, sizeof x);                                                      \
            __VA_ARGS__;                                                                           \
            memcpy((dst) + i_, &v, sizeof v);                                                      \
        }                                                                                          \
        if (i_ < (n))                                                                              \
        {                                                                                          \
            double t_[FM_L];                                                                       \
            int k_ = (n) - i_;                                                                     \
            for (int j_ = 0; j_ < FM_L; j_++)                                                      \
                t_[j_] = j_ < k_ ? (src)[i_ + j_] : 1.0;                                           \
            vd x, v;                                                                               \
            memcpy(&x, t_, sizeof x);                                                              \
            __VA_ARGS__;                                                                           \
            memcpy(t_, &v, sizeof v);                                                              \
            for (int j_ = 0; j_ < k_; j_++)                                                        \
                (dst)[i_ + j_] = t_[j_];                                                           \
        }                                                                                          \
    } while (0)

static FM_ATTR int FM_N(fm_exp_arr)(double *out, const double *a, int n, double m)
{
    int fix = 0;
    FM_MAP1(n, a, out, {
        vl lo = x < -709.0, hi = x > 709.0, sub = x < -708.0;
        fix |= ANY(sub & ~lo);
        v = FM_N(fm_exp)(SEL(sub, SP(-708.0), SEL(hi, SP(709.0), x)));
        v = SEL(lo, SP(0.0), SEL(hi, SP(m), v));
    });
    return fix;
}
/* ln, or log10 = ln / ln(10) with div = CE_LN10 (Stata divides). */
static FM_ATTR int FM_N(fm_ln_arr)(double *out, const double *a, int n, double m, double div)
{
    FM_MAP1(n, a, out, {
        vl miss = (x <= 0.0) | (x >= m);
        v = SEL(miss, SP(m), FM_N(fm_ln)(SEL(miss, SP(1.0), x)) / div);
    });
    return 0;
}
static FM_ATTR int FM_N(fm_logit_arr)(double *out, const double *a, int n, double m)
{
    FM_MAP1(n, a, out, {
        vl miss = (x <= 0.0) | (x >= 1.0);
        vd p = SEL(miss, SP(0.5), x);
        v = SEL(miss, SP(m), FM_N(fm_ln)(p / (1.0 - p)));
    });
    return 0;
}
/* invlogit: e = exp(-|x|) (0 below -709), 1 / (1 + e) or e / (1 + e). */
static FM_ATTR int FM_N(fm_invlogit_arr)(double *out, const double *a, int n, double m)
{
    int fix = 0;
    FM_MAP1(n, a, out, {
        vl miss = x >= m;
        vd t = -FM_N(fm_abs)(SEL(miss, SP(0.0), x));
        vl lo = t < -709.0, sub = t < -708.0;
        fix |= ANY(sub & ~lo);
        vd e = SEL(lo, SP(0.0), FM_N(fm_exp)(SEL(sub, SP(-708.0), t)));
        vd r = SEL(x >= 0.0, 1.0 / (1.0 + e), e / (1.0 + e));
        v = SEL(miss, SP(m), r);
    });
    return fix;
}
#define FM_TRIG_MAX 1.5e6
static FM_ATTR int FM_N(fm_sin_arr)(double *out, const double *a, int n, double m)
{
    int fix = 0;
    FM_MAP1(n, a, out, {
        vl miss = (x >= m) | (x > 1e18) | (x < -1e18);
        vl outside = (x > FM_TRIG_MAX) | (x < -FM_TRIG_MAX);
        fix |= ANY(outside & ~miss);
        v = SEL(miss, SP(m), FM_N(fm_sin)(SEL(outside, SP(0.0), x)));
    });
    return fix;
}
static FM_ATTR int FM_N(fm_cos_arr)(double *out, const double *a, int n, double m)
{
    int fix = 0;
    FM_MAP1(n, a, out, {
        vl miss = (x >= m) | (x > 1e18) | (x < -1e18);
        vl outside = (x > FM_TRIG_MAX) | (x < -FM_TRIG_MAX);
        fix |= ANY(outside & ~miss);
        v = SEL(miss, SP(m), FM_N(fm_cos)(SEL(outside, SP(0.0), x)));
    });
    return fix;
}
static FM_ATTR int FM_N(fm_atan_arr)(double *out, const double *a, int n, double m)
{
    FM_MAP1(n, a, out, { v = SEL(x >= m, SP(m), FM_N(fm_atan)(x)); });
    return 0;
}
static FM_ATTR int FM_N(fm_atan2_arr)(double *out, const double *y, const double *xs, int n,
                                      double m)
{
    int fix = 0;
    for (int i = 0; i < n; i += FM_L)
    {
        vd yy, xx, v;
        int k = n - i < FM_L ? n - i : FM_L;
        double ty[FM_L], tx[FM_L];
        if (k == FM_L)
        {
            memcpy(&yy, y + i, sizeof yy);
            memcpy(&xx, xs + i, sizeof xx);
        }
        else
        {
            for (int j = 0; j < FM_L; j++)
            {
                ty[j] = j < k ? y[i + j] : 1.0;
                tx[j] = j < k ? xs[i + j] : 1.0;
            }
            memcpy(&yy, ty, sizeof yy);
            memcpy(&xx, tx, sizeof xx);
        }
        vl miss = (yy >= m) | (xx >= m), zero = (yy == 0.0) & (xx == 0.0);
        fix |= ANY(zero & ~miss);
        v = SEL(miss | zero, SP(m), FM_N(fm_atan2)(yy, SEL(zero, SP(1.0), xx)));
        if (k == FM_L)
            memcpy(out + i, &v, sizeof v);
        else
        {
            memcpy(ty, &v, sizeof v);
            for (int j = 0; j < k; j++)
                out[i + j] = ty[j];
        }
    }
    return fix;
}
#define FM_HYP_MAX 708.0
static FM_ATTR int FM_N(fm_sinh_arr)(double *out, const double *a, int n, double m)
{
    int fix = 0;
    FM_MAP1(n, a, out, {
        vl miss = (x >= m) | (x < -709.0);
        vl outside = (x > FM_HYP_MAX) | (x < -FM_HYP_MAX);
        fix |= ANY(outside & ~miss);
        v = SEL(miss, SP(m), FM_N(fm_sinh)(SEL(outside, SP(0.0), x)));
    });
    return fix;
}
static FM_ATTR int FM_N(fm_cosh_arr)(double *out, const double *a, int n, double m)
{
    int fix = 0;
    FM_MAP1(n, a, out, {
        vl miss = (x >= m) | (x < -709.0);
        vl outside = (x > FM_HYP_MAX) | (x < -FM_HYP_MAX);
        fix |= ANY(outside & ~miss);
        v = SEL(miss, SP(m), FM_N(fm_cosh)(SEL(outside, SP(0.0), x)));
    });
    return fix;
}
static FM_ATTR int FM_N(fm_expm1_arr)(double *out, const double *a, int n, double m)
{
    int fix = 0;
    FM_MAP1(n, a, out, {
        vl miss = x >= m;
        vl outside = (x > FM_HYP_MAX) | (x < -FM_HYP_MAX);
        fix |= ANY(outside & ~miss);
        v = SEL(miss, SP(m), FM_N(fm_expm1)(SEL(outside, SP(0.0), x)));
    });
    return fix;
}
/* ln1p(x), or ln1m(x) = ln1p(-x) with sign = -1 (missing from x >= 1). */
static FM_ATTR int FM_N(fm_ln1p_arr)(double *out, const double *a, int n, double m, double sign)
{
    FM_MAP1(n, a, out, {
        vd u = sign * x;
        vl miss = (u <= -1.0) | (x >= m);
        v = SEL(miss, SP(m), FM_N(fm_ln1p)(SEL(miss, SP(0.0), u)));
    });
    return 0;
}
#undef FM_MAP1
#include "ctools_fastmath_undef.inc"
#endif /* FM_KERNELS_ONLY */
