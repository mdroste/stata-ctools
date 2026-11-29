/*
 * csql_stata_fn.c - Stata's date and distribution functions in SQL.
 *
 * Dates (exact integer arithmetic, Stata's rules):
 *   mdy(m, d, y) -> DATE           ym(y, m), yq(y, q), yh(y, h), yw(y, w) -> INTEGER
 *   dofm, dofq, dofh, dofw (period) -> DATE
 *   mofd, qofd, hofd, wofd (DATE, or a Stata day number) -> INTEGER
 * A week is Stata's: week 1 starts on 1 January, and week 52 runs to 31
 * December. Out-of-range arguments give NULL, as Stata gives missing.
 *
 * Distributions (DOUBLE): normal, normalden, invnormal, ttail, invttail,
 * chi2, chi2tail, invchi2, invchi2tail, F, Ftail, invF, invFtail, with
 * Stata's argument order. They are computed here (incomplete gamma and beta
 * functions; inverses by safeguarded Newton steps), not taken from Stata, so
 * they agree with Stata's to about 13 or more significant digits rather
 * than to the last bit.
 */
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "csql/csql_internal.h"

/* ------------------------------------------------------------ dates */

void csql_civil_from_days(int64_t z, int64_t *y, unsigned *m, unsigned *d)
{
    z += 719468;
    int64_t era = (z >= 0 ? z : z - 146096) / 146097;
    unsigned doe = (unsigned)(z - era * 146097);
    unsigned yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    int64_t yy = (int64_t)yoe + era * 400;
    unsigned doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    unsigned mp = (5 * doy + 2) / 153;
    *d = doy - (153 * mp + 2) / 5 + 1;
    *m = mp < 10 ? mp + 3 : mp - 9;
    *y = yy + (*m <= 2);
}

int64_t csql_days_from_civil(int64_t y, unsigned m, unsigned d)
{
    y -= m <= 2;
    int64_t era = (y >= 0 ? y : y - 399) / 400;
    unsigned yoe = (unsigned)(y - era * 400);
    unsigned doy = (153 * (m > 2 ? m - 3 : m + 9) + 2) / 5 + d - 1;
    unsigned doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    return era * 146097 + (int64_t)doe - 719468;
}

/* Stata day number (days since 1960-01-01) of y-m-d; -1 on error flag */
static int64_t sday(int64_t y, unsigned m, unsigned d)
{
    return csql_days_from_civil(y, m, d) + CSQL_DAYS_1960_1970;
}

static int64_t floordiv(int64_t a, int64_t b)
{
    int64_t q = a / b;
    return (a % b != 0 && ((a < 0) != (b < 0))) ? q - 1 : q;
}

int64_t csql_period_of_day(int64_t day, char p)
{
    int64_t y;
    unsigned m, d;
    csql_civil_from_days(day - CSQL_DAYS_1960_1970, &y, &m, &d);
    switch (p) {
    case 'm': return 12 * (y - 1960) + (m - 1);
    case 'q': return 4 * (y - 1960) + (m - 1) / 3;
    case 'h': return 2 * (y - 1960) + (m - 1) / 6;
    case 'w': {
        int64_t w = (day - sday(y, 1, 1)) / 7;
        return 52 * (y - 1960) + (w > 51 ? 51 : w);
    }
    default: return day;
    }
}

int64_t csql_day_of_period(int64_t per, char p)
{
    switch (p) {
    case 'm': return sday(1960 + floordiv(per, 12), (unsigned)(per - 12 * floordiv(per, 12)) + 1, 1);
    case 'q': return sday(1960 + floordiv(per, 4), 3 * (unsigned)(per - 4 * floordiv(per, 4)) + 1, 1);
    case 'h': return sday(1960 + floordiv(per, 2), 6 * (unsigned)(per - 2 * floordiv(per, 2)) + 1, 1);
    case 'w': {
        int64_t y = 1960 + floordiv(per, 52);
        return sday(y, 1, 1) + 7 * (per - 52 * floordiv(per, 52));
    }
    default: return per;
    }
}

char csql_period_format(const char *f)
{
    if (!f || f[0] != '%') return 0;
    f++;
    if (*f == '-') f++;
    if (f[0] != 't') return 0;
    if (f[1] == 'm' || f[1] == 'q' || f[1] == 'h' || f[1] == 'w') return f[1];
    return 0;
}

/* ------------------------------------------------------------ distributions */

static const double SQRT2PI = 2.50662827463100050242;

static double normal_cdf(double z)
{
    return 0.5 * erfc(-z / 1.41421356237309504880);
}

static double normal_den(double z)
{
    return exp(-0.5 * z * z) / SQRT2PI;
}

static double inv_normal(double p)
{
    static const double a[6] = {-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
                                1.383577518672690e+02,  -3.066479806614716e+01, 2.506628277459239e+00};
    static const double b[5] = {-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
                                6.680131188771972e+01,  -1.328068155288572e+01};
    static const double c[6] = {-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
                                -2.549732539343734e+00, 4.374664141464968e+00,  2.938163982698783e+00};
    static const double e[4] = {7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
                                3.754408661907416e+00};
    if (!(p > 0.0 && p < 1.0)) return NAN;
    /* the lower half, for precision; the upper by symmetry */
    if (p > 0.5) return -inv_normal(1.0 - p);
    double x, q, r;
    if (p < 0.02425) {
        q = sqrt(-2.0 * log(p));
        x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
            ((((e[0] * q + e[1]) * q + e[2]) * q + e[3]) * q + 1.0);
    } else {
        q = p - 0.5;
        r = q * q;
        x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q /
            (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0);
    }
    /* two Halley steps on normal(x) = p */
    for (int k = 0; k < 2; k++) {
        double err = normal_cdf(x) - p;
        double density = normal_den(x);
        if (density == 0) break;
        double u = err / density;
        x = x - u / (1.0 + 0.5 * x * u);
    }
    return x;
}

/* Regularized incomplete gamma: P(a, x) (lower) and Q(a, x) (upper). */
static void gamma_pq(double a, double x, double *P, double *Q)
{
    if (x <= 0) {
        *P = 0, *Q = 1;
        return;
    }
    double lpre = -x + a * log(x) - lgamma(a);
    if (x < a + 1) {
        double ap = a, del = 1.0 / a, sum = del;
        for (int n = 1; n < 5000; n++) {
            ap += 1;
            del *= x / ap;
            sum += del;
            if (fabs(del) < fabs(sum) * 1e-17) break;
        }
        *P = sum * exp(lpre);
        *Q = 1.0 - *P;
    } else {
        double tiny = 1e-300, b = x + 1 - a, c = 1 / tiny, d = 1 / b, h = d;
        for (int i = 1; i < 5000; i++) {
            double an = -i * (i - a);
            b += 2;
            d = an * d + b;
            if (fabs(d) < tiny) d = tiny;
            c = b + an / c;
            if (fabs(c) < tiny) c = tiny;
            d = 1 / d;
            double del = d * c;
            h *= del;
            if (fabs(del - 1) < 1e-17) break;
        }
        *Q = exp(lpre) * h;
        *P = 1.0 - *Q;
    }
}

/* Continued fraction of the incomplete beta function. */
static double betacf(double a, double b, double x)
{
    double tiny = 1e-300, qab = a + b, qap = a + 1, qam = a - 1, c = 1, d = 1 - qab * x / qap;
    if (fabs(d) < tiny) d = tiny;
    d = 1 / d;
    double h = d;
    for (int m = 1; m < 5000; m++) {
        int m2 = 2 * m;
        double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1 + aa * d;
        if (fabs(d) < tiny) d = tiny;
        c = 1 + aa / c;
        if (fabs(c) < tiny) c = tiny;
        d = 1 / d;
        h *= d * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1 + aa * d;
        if (fabs(d) < tiny) d = tiny;
        c = 1 + aa / c;
        if (fabs(c) < tiny) c = tiny;
        d = 1 / d;
        double del = d * c;
        h *= del;
        if (fabs(del - 1) < 1e-17) break;
    }
    return h;
}

/* I_x(a, b) and its complement 1 - I_x(a, b) = I_y(b, a), with y = 1 - x
 * given (computed by the caller without cancellation). */
static void ibeta(double a, double b, double x, double y, double *lo, double *hi)
{
    if (x <= 0) {
        *lo = 0, *hi = 1;
        return;
    }
    if (y <= 0) {
        *lo = 1, *hi = 0;
        return;
    }
    double lbt = lgamma(a + b) - lgamma(a) - lgamma(b) + a * log(x) + b * log(y);
    if (x < (a + 1) / (a + b + 2)) {
        *lo = exp(lbt) * betacf(a, b, x) / a;
        *hi = 1 - *lo;
    } else {
        *hi = exp(lbt) * betacf(b, a, y) / b;
        *lo = 1 - *hi;
    }
}

static double t_tail(double df, double t)
{
    double t2 = t * t, lo, hi;
    ibeta(df / 2, 0.5, df / (df + t2), t2 / (df + t2), &lo, &hi);
    /* lo = P(|T| > |t|) */
    return t >= 0 ? 0.5 * lo : 1 - 0.5 * lo;
}

static double t_den(double df, double t)
{
    return exp(lgamma((df + 1) / 2) - lgamma(df / 2) - 0.5 * log(df * 3.14159265358979323846) -
               (df + 1) / 2 * log1p(t * t / df));
}

static double chi2_den(double df, double x)
{
    if (x <= 0) return 0;
    double k = df / 2;
    return exp((k - 1) * log(x) - x / 2 - k * log(2.0) - lgamma(k));
}

static void f_lohi(double d1, double d2, double f, double *lo, double *hi)
{
    double u = d1 * f, s = u + d2;
    ibeta(d1 / 2, d2 / 2, u / s, d2 / s, lo, hi);
}

static double f_den(double d1, double d2, double f)
{
    if (f <= 0) return 0;
    return exp(0.5 * (d1 * log(d1) + d2 * log(d2)) + (d1 / 2 - 1) * log(f) - (d1 + d2) / 2 * log(d2 + d1 * f) -
               (lgamma(d1 / 2) + lgamma(d2 / 2) - lgamma((d1 + d2) / 2)));
}

/* Solve tail(x) = p (upper == 1) or cdf(x) = p over (lo, hi): Newton steps
 * on the logarithm, kept inside a shrinking bracket. dist(x, &cdf, &tail),
 * den(x) the density. */
typedef void (*dist_fn)(const double *par, double x, double *cdf, double *tail);
typedef double (*den_fn)(const double *par, double x);

static double solve(const double *par, dist_fn dist, den_fn den, double p, int upper, double x, double lo,
                    double hi)
{
    double lp = log(p);
    for (int it = 0; it < 200; it++) {
        double cdf, tail;
        dist(par, x, &cdf, &tail);
        double v = upper ? tail : cdf;
        if (v == p) return x;
        /* v decreases in x for a tail, increases for a cdf */
        if ((v > p) == (upper != 0)) lo = x;
        else hi = x;
        double g = log(v) - lp, dg = (upper ? -den(par, x) : den(par, x)) / v;
        double nx = dg != 0 && isfinite(g) ? x - g / dg : NAN;
        if (!(nx > lo && nx < hi)) {
            if (isfinite(lo) && isfinite(hi)) nx = 0.5 * (lo + hi);
            else if (isfinite(lo)) nx = lo + fmax(1.0, fabs(lo));
            else if (isfinite(hi)) nx = hi - fmax(1.0, fabs(hi));
            else nx = x;
        }
        if (fabs(nx - x) <= 1e-15 * fabs(x) + 1e-300) return nx;
        x = nx;
    }
    return x;
}

static void t_dist(const double *par, double x, double *cdf, double *tail)
{
    *tail = t_tail(par[0], x);
    *cdf = 1 - *tail;
    if (x < 0) {
        double t2 = x * x, lo, hi;
        ibeta(par[0] / 2, 0.5, par[0] / (par[0] + t2), t2 / (par[0] + t2), &lo, &hi);
        *cdf = 0.5 * lo;
    }
}
static double t_dens(const double *par, double x) { return t_den(par[0], x); }

static void chi2_dist(const double *par, double x, double *cdf, double *tail)
{
    gamma_pq(par[0] / 2, x / 2, cdf, tail);
}
static double chi2_dens(const double *par, double x) { return chi2_den(par[0], x); }

static void f_dist(const double *par, double x, double *cdf, double *tail)
{
    f_lohi(par[0], par[1], x, cdf, tail);
}
static double f_dens(const double *par, double x) { return f_den(par[0], par[1], x); }

static double inv_t_tail(double df, double p)
{
    double par[1] = {df};
    if (p == 0.5) return 0;
    double x0 = -inv_normal(p);
    if (!isfinite(x0)) return NAN;
    return solve(par, t_dist, t_dens, p <= 0.5 ? p : 1 - p, p <= 0.5, x0, -INFINITY, INFINITY);
}

static double wilson_hilferty(double df, double z)
{
    double h = 2 / (9 * df), v = 1 - h + z * sqrt(h);
    return v > 0 ? df * v * v * v : df * 1e-3;
}

static double inv_chi2(double df, double p, int upper)
{
    double par[1] = {df};
    double z = upper ? -inv_normal(p) : inv_normal(p);
    double x0 = wilson_hilferty(df, z);
    /* the smaller probability, for precision */
    if (p > 0.5) return solve(par, chi2_dist, chi2_dens, 1 - p, !upper, x0, 0, INFINITY);
    return solve(par, chi2_dist, chi2_dens, p, upper, x0, 0, INFINITY);
}

static double inv_f(double d1, double d2, double p, int upper)
{
    double par[2] = {d1, d2};
    double x0 = 1.0;
    if (p > 0.5) return solve(par, f_dist, f_dens, 1 - p, !upper, x0, 0, INFINITY);
    return solve(par, f_dist, f_dens, p, upper, x0, 0, INFINITY);
}

/* ------------------------------------------------------------ SQL */

typedef enum
{
    F_NORMAL = 1, F_NORMALDEN, F_INVNORMAL, F_TTAIL, F_INVTTAIL, F_CHI2, F_CHI2TAIL, F_INVCHI2, F_INVCHI2TAIL,
    F_F, F_FTAIL, F_INVF, F_INVFTAIL,
    F_MDY, F_YM, F_YQ, F_YH, F_YW, F_DOFM, F_DOFQ, F_DOFH, F_DOFW, F_MOFD, F_QOFD, F_HOFD, F_WOFD
} fn_id;

typedef struct
{
    const char *name;
    fn_id id;
    int nargs;
} fn_def;

static const fn_def fns[] = {
    {"normal", F_NORMAL, 1},       {"normalden", F_NORMALDEN, 1}, {"invnormal", F_INVNORMAL, 1},
    {"ttail", F_TTAIL, 2},         {"invttail", F_INVTTAIL, 2},   {"chi2", F_CHI2, 2},
    {"chi2tail", F_CHI2TAIL, 2},   {"invchi2", F_INVCHI2, 2},     {"invchi2tail", F_INVCHI2TAIL, 2},
    {"F", F_F, 3},                 {"Ftail", F_FTAIL, 3},         {"invF", F_INVF, 3},
    {"invFtail", F_INVFTAIL, 3},   {"mdy", F_MDY, 3},             {"ym", F_YM, 2},
    {"yq", F_YQ, 2},               {"yh", F_YH, 2},               {"yw", F_YW, 2},
    {"dofm", F_DOFM, 1},           {"dofq", F_DOFQ, 1},           {"dofh", F_DOFH, 1},
    {"dofw", F_DOFW, 1},           {"mofd", F_MOFD, 1},           {"qofd", F_QOFD, 1},
    {"hofd", F_HOFD, 1},           {"wofd", F_WOFD, 1}};

/* the function's value; isnan for missing (NULL). Arguments as doubles; a
 * DATE argument as its Stata day number. */
static double fn_eval(fn_id id, const double *a)
{
    switch (id) {
    case F_NORMAL: return normal_cdf(a[0]);
    case F_NORMALDEN: return normal_den(a[0]);
    case F_INVNORMAL: return inv_normal(a[0]);
    case F_TTAIL: return a[0] > 0 ? t_tail(a[0], a[1]) : NAN;
    case F_INVTTAIL: return a[0] > 0 && a[1] > 0 && a[1] < 1 ? inv_t_tail(a[0], a[1]) : NAN;
    case F_CHI2:
    case F_CHI2TAIL: {
        if (!(a[0] > 0)) return NAN;
        double P, Q;
        gamma_pq(a[0] / 2, a[1] / 2, &P, &Q);
        return id == F_CHI2 ? P : Q;
    }
    case F_INVCHI2: return a[0] > 0 && a[1] > 0 && a[1] < 1 ? inv_chi2(a[0], a[1], 0) : NAN;
    case F_INVCHI2TAIL: return a[0] > 0 && a[1] > 0 && a[1] < 1 ? inv_chi2(a[0], a[1], 1) : NAN;
    case F_F:
    case F_FTAIL: {
        if (!(a[0] > 0 && a[1] > 0)) return NAN;
        if (a[2] <= 0) return id == F_F ? 0 : 1;
        double lo, hi;
        f_lohi(a[0], a[1], a[2], &lo, &hi);
        return id == F_F ? lo : hi;
    }
    case F_INVF: return a[0] > 0 && a[1] > 0 && a[2] > 0 && a[2] < 1 ? inv_f(a[0], a[1], a[2], 0) : NAN;
    case F_INVFTAIL: return a[0] > 0 && a[1] > 0 && a[2] > 0 && a[2] < 1 ? inv_f(a[0], a[1], a[2], 1) : NAN;
    default: break;
    }
    /* dates: whole numbers only */
    for (int k = 0; k < 3; k++)
        if (a[k] != floor(a[k]) || fabs(a[k]) > 1e9) return NAN;
    switch (id) {
    case F_MDY: {
        int64_t m = (int64_t)a[0], d = (int64_t)a[1], y = (int64_t)a[2];
        if (m < 1 || m > 12 || d < 1 || y < -9999 || y > 9999) return NAN;
        int64_t day = sday(y, (unsigned)m, (unsigned)d);
        int64_t yy;
        unsigned mm, dd;
        csql_civil_from_days(day - CSQL_DAYS_1960_1970, &yy, &mm, &dd);
        if (yy != y || (int64_t)mm != m || (int64_t)dd != d) return NAN; /* 30 February */
        return (double)day;
    }
    case F_YM: return a[1] >= 1 && a[1] <= 12 ? 12 * (a[0] - 1960) + a[1] - 1 : NAN;
    case F_YQ: return a[1] >= 1 && a[1] <= 4 ? 4 * (a[0] - 1960) + a[1] - 1 : NAN;
    case F_YH: return a[1] >= 1 && a[1] <= 2 ? 2 * (a[0] - 1960) + a[1] - 1 : NAN;
    case F_YW: return a[1] >= 1 && a[1] <= 52 ? 52 * (a[0] - 1960) + a[1] - 1 : NAN;
    case F_DOFM: return (double)csql_day_of_period((int64_t)a[0], 'm');
    case F_DOFQ: return (double)csql_day_of_period((int64_t)a[0], 'q');
    case F_DOFH: return (double)csql_day_of_period((int64_t)a[0], 'h');
    case F_DOFW: return (double)csql_day_of_period((int64_t)a[0], 'w');
    case F_MOFD: return (double)csql_period_of_day((int64_t)a[0], 'm');
    case F_QOFD: return (double)csql_period_of_day((int64_t)a[0], 'q');
    case F_HOFD: return (double)csql_period_of_day((int64_t)a[0], 'h');
    case F_WOFD: return (double)csql_period_of_day((int64_t)a[0], 'w');
    default: return NAN;
    }
}

static int returns_date(fn_id id)
{
    return id == F_MDY || id == F_DOFM || id == F_DOFQ || id == F_DOFH || id == F_DOFW;
}

static int returns_int(fn_id id)
{
    return id >= F_YM && id <= F_YW ? 1 : id >= F_MOFD && id <= F_WOFD;
}

/* extra info: the fn_def; one overload per argument kind (date_arg: the
 * argument is a DATE). */
typedef struct
{
    const fn_def *def;
    int date_arg;
} fn_info;

static void fn_scalar(duckdb_function_info info, duckdb_data_chunk input, duckdb_vector output)
{
    const fn_info *fi = DK(scalar_function_get_extra_info) ? DK(scalar_function_get_extra_info)(info) : NULL;
    if (!fi) return;
    idx_t n = DK(data_chunk_get_size)(input);
    int na = fi->def->nargs;
    const void *in[3] = {NULL, NULL, NULL};
    const uint64_t *valid[3] = {NULL, NULL, NULL};
    for (int k = 0; k < na; k++) {
        duckdb_vector v = DK(data_chunk_get_vector)(input, (idx_t)k);
        in[k] = DK(vector_get_data)(v);
        valid[k] = DK(vector_get_validity)(v);
    }
    DK(vector_ensure_validity_writable)(output);
    uint64_t *ov = DK(vector_get_validity)(output);
    void *out = DK(vector_get_data)(output);
    fn_id id = fi->def->id;
    for (idx_t i = 0; i < n; i++) {
        double a[3] = {0, 0, 0};
        int null = 0;
        for (int k = 0; k < na; k++) {
            if (valid[k] && !((valid[k][i >> 6] >> (i & 63)) & 1)) null = 1;
            else if (fi->date_arg) {
                int32_t days = ((const duckdb_date *)in[k])[i].days;
                if (days == INT32_MAX || days == -INT32_MAX) null = 1;
                a[k] = (double)days + CSQL_DAYS_1960_1970;
            } else
                a[k] = ((const double *)in[k])[i];
        }
        double r = null ? NAN : fn_eval(id, a);
        if (!isfinite(r) && !(id == F_INVNORMAL && isinf(r))) null = 1;
        if (returns_date(id) && !null && !(r - CSQL_DAYS_1960_1970 > -2147483647.0 && r - CSQL_DAYS_1960_1970 < 2147483647.0))
            null = 1;
        if (returns_int(id) && !null && !(r > -2147483647.0 && r < 2147483647.0)) null = 1;
        if (null) {
            DK(validity_set_row_invalid)(ov, i);
            continue;
        }
        if (returns_date(id)) ((duckdb_date *)out)[i].days = (int32_t)(r - CSQL_DAYS_1960_1970);
        else if (returns_int(id)) ((int32_t *)out)[i] = (int32_t)r;
        else ((double *)out)[i] = r;
    }
}

static duckdb_scalar_function make_fn(const fn_def *d, int date_arg)
{
    duckdb_scalar_function f = DK(create_scalar_function)();
    if (!f) return NULL;
    duckdb_logical_type arg = DK(create_logical_type)(date_arg ? DUCKDB_TYPE_DATE : DUCKDB_TYPE_DOUBLE);
    duckdb_logical_type ret = DK(create_logical_type)(returns_date(d->id)  ? DUCKDB_TYPE_DATE
                                                      : returns_int(d->id) ? DUCKDB_TYPE_INTEGER
                                                                           : DUCKDB_TYPE_DOUBLE);
    DK(scalar_function_set_name)(f, d->name);
    for (int k = 0; k < d->nargs; k++) DK(scalar_function_add_parameter)(f, arg);
    DK(scalar_function_set_return_type)(f, ret);
    fn_info *fi = malloc(sizeof(*fi));
    if (fi) {
        fi->def = d;
        fi->date_arg = date_arg;
        DK(scalar_function_set_extra_info)(f, fi, free);
    }
    DK(scalar_function_set_function)(f, fn_scalar);
    DK(destroy_logical_type)(&arg);
    DK(destroy_logical_type)(&ret);
    return f;
}

int csql_stata_fn_register(csql_ctx *ctx)
{
    if (!DK(create_scalar_function_set) || !DK(add_scalar_function_to_set) || !DK(register_scalar_function_set) ||
        !DK(create_scalar_function) || !DK(scalar_function_set_function) || !DK(scalar_function_set_extra_info) ||
        !DK(scalar_function_get_extra_info))
        return 0; /* an older DuckDB: no Stata functions */
    int failed = 0;
    for (size_t i = 0; i < sizeof(fns) / sizeof(fns[0]); i++) {
        const fn_def *d = &fns[i];
        duckdb_scalar_function_set set = DK(create_scalar_function_set)(d->name);
        if (!set) return 920;
        int nover = d->id >= F_MOFD && d->id <= F_WOFD ? 2 : 1;
        for (int o = 0; o < nover; o++) {
            duckdb_scalar_function f = make_fn(d, o == 1);
            if (!f) continue;
            DK(add_scalar_function_to_set)(set, f);
            DK(destroy_scalar_function)(&f);
        }
        /* a name DuckDB has already is left to DuckDB */
        if (DK(register_scalar_function_set)(ctx->con, set) != DuckDBSuccess) failed++;
        DK(destroy_scalar_function_set)(&set);
    }
    (void)failed;
    return 0;
}
