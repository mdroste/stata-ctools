/*
 * cqreg_sparsity.c
 *
 * Sparsity estimation for quantile regression variance computation.
 * Part of the ctools suite.
 */

#include "cqreg_sparsity.h"
#include "cqreg_linalg.h"
#include <math.h>
#include <float.h>
#include <stdlib.h>
#include <string.h>
#include "../ctools_runtime.h"
#include "../ctools_select.h"

#ifdef _OPENMP
#include <omp.h>
#endif

/* Mathematical constants */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifndef M_SQRT2
#define M_SQRT2 1.41421356237309504880
#endif

#ifndef M_SQRT_2PI
#define M_SQRT_2PI 2.50662827463100050242
#endif

/* Default alpha for bandwidth selection */
#define CQREG_BW_ALPHA 0.05

/* ============================================================================
 * Statistical Functions
 * ============================================================================ */

static ST_double cqreg_dnorm(ST_double x)
{
    return exp(-0.5 * x * x) / M_SQRT_2PI;
}

/*
 * Standard normal quantile function using rational approximation.
 * Accurate to about 1e-9.
 */
static ST_double cqreg_qnorm(ST_double p)
{
    /* Coefficients for rational approximation */
    static const ST_double a[] = {
        -3.969683028665376e+01,
         2.209460984245205e+02,
        -2.759285104469687e+02,
         1.383577518672690e+02,
        -3.066479806614716e+01,
         2.506628277459239e+00
    };
    static const ST_double b[] = {
        -5.447609879822406e+01,
         1.615858368580409e+02,
        -1.556989798598866e+02,
         6.680131188771972e+01,
        -1.328068155288572e+01
    };
    static const ST_double c[] = {
        -7.784894002430293e-03,
        -3.223964580411365e-01,
        -2.400758277161838e+00,
        -2.549732539343734e+00,
         4.374664141464968e+00,
         2.938163982698783e+00
    };
    static const ST_double d[] = {
         7.784695709041462e-03,
         3.224671290700398e-01,
         2.445134137142996e+00,
         3.754408661907416e+00
    };

    static const ST_double p_low  = 0.02425;
    static const ST_double p_high = 1.0 - p_low;

    ST_double q, r;

    if (p <= 0.0) return -1e308;  /* Approximate -INFINITY (avoids -ffast-math issues) */
    if (p >= 1.0) return 1e308;   /* Approximate INFINITY */

    if (p < p_low) {
        /* Rational approximation for lower region */
        q = sqrt(-2.0 * log(p));
        return (((((c[0]*q + c[1])*q + c[2])*q + c[3])*q + c[4])*q + c[5]) /
               ((((d[0]*q + d[1])*q + d[2])*q + d[3])*q + 1.0);
    }
    else if (p <= p_high) {
        /* Rational approximation for central region */
        q = p - 0.5;
        r = q * q;
        return (((((a[0]*r + a[1])*r + a[2])*r + a[3])*r + a[4])*r + a[5]) * q /
               (((((b[0]*r + b[1])*r + b[2])*r + b[3])*r + b[4])*r + 1.0);
    }
    else {
        /* Rational approximation for upper region */
        q = sqrt(-2.0 * log(1.0 - p));
        return -(((((c[0]*q + c[1])*q + c[2])*q + c[3])*q + c[4])*q + c[5]) /
                ((((d[0]*q + d[1])*q + d[2])*q + d[3])*q + 1.0);
    }
}

/* ============================================================================
 * Kernel Functions
 * ============================================================================ */

/* The kernels of qreg's vce(, kernel()) method, as in _qreg_kernel
 * (qreg.ado), evaluated at u = r/kbwidth; Stata's epanechnikov kernel has
 * support |u| < sqrt(5). */
static ST_double cqreg_kernel_weight(cqreg_kernel_type kernel, ST_double u)
{
    ST_double au = fabs(u);

    switch (kernel) {
        case CQREG_KERNEL_EPAN2:
            return (au < 1.0) ? 0.75 * (1.0 - u * u) : 0.0;
        case CQREG_KERNEL_BIWEIGHT:
            return (au < 1.0) ? (15.0 / 16.0) * ((1.0 - u * u) * (1.0 - u * u)) : 0.0;
        case CQREG_KERNEL_COSINE:
            return (au < 0.5) ? 1.0 + cos(2.0 * M_PI * u) : 0.0;
        case CQREG_KERNEL_GAUSSIAN:
            return cqreg_dnorm(u);
        case CQREG_KERNEL_PARZEN:
            if (au <= 0.5) return 4.0 / 3.0 - 8.0 * (u * u) + 8.0 * (au * au * au);
            return (au <= 1.0) ? (8.0 / 3.0) * ((1.0 - au) * (1.0 - au) * (1.0 - au)) : 0.0;
        case CQREG_KERNEL_RECTANGLE:
            return (au < 1.0) ? 0.5 : 0.0;
        case CQREG_KERNEL_TRIANGLE:
            return (au < 1.0) ? 1.0 - au : 0.0;
        case CQREG_KERNEL_EPANECHNIKOV:
        default:
            return (au < sqrt(5.0)) ? 0.75 * (1.0 - 0.2 * (u * u)) / sqrt(5.0) : 0.0;
    }
}

/* ============================================================================
 * Bandwidth Selection
 * ============================================================================ */

static ST_double cqreg_bandwidth_hsheather(ST_int N, ST_double q, ST_double alpha)
{
    /*
     * Hall-Sheather (1988) optimal bandwidth for quantile regression.
     *
     * Formula (R's quantreg uses the same one):
     * h = n^{-1/3} * z_{1-alpha/2}^{2/3} * ((1.5 * phi(z_q)^2) / (2*z_q^2 + 1))^{1/3}
     *
     * where:
     *   z_q = Phi^{-1}(q)     - quantile of standard normal at q
     *   phi(z_q) = N(z_q; 0,1) - standard normal density at z_q
     *   z_{1-alpha/2}         - critical value for confidence level (default alpha=0.05)
     *
     * Reference: Hall, P. and Sheather, S.J. (1988), JRSS(B), 50, 381-391.
     */
    ST_double z_alpha = cqreg_qnorm(1.0 - alpha / 2.0);
    ST_double z_q = cqreg_qnorm(q);
    ST_double phi_zq = cqreg_dnorm(z_q);

    ST_double numer = 1.5 * phi_zq * phi_zq;
    ST_double denom = 2.0 * z_q * z_q + 1.0;  /* NOTE: uses z_q, not z_alpha! */

    ST_double h = pow(z_alpha, 2.0/3.0) * pow(numer / denom, 1.0/3.0) * pow((ST_double)N, -1.0/3.0);

    return h;
}

static ST_double cqreg_bandwidth_bofinger(ST_int N, ST_double q)
{
    /*
     * Bofinger (1975) bandwidth:
     * h = (9/2 * phi(z_q)^4 * (2*z_q^2 + 1)^2 / n)^{1/5}
     */
    ST_double z_q = cqreg_qnorm(q);
    ST_double phi_zq = cqreg_dnorm(z_q);

    ST_double phi4 = pow(phi_zq, 4);
    ST_double term = 2.0 * z_q * z_q + 1.0;

    ST_double h = pow(4.5 * phi4 / (term * term) / (ST_double)N, 0.2);

    return h;
}

static ST_double cqreg_bandwidth_chamberlain(ST_int N, ST_double q, ST_double alpha)
{
    /*
     * Chamberlain (1994) bandwidth:
     * h = z_{1-alpha/2} * sqrt(q*(1-q) / n) / phi(z_q)
     */
    ST_double z_alpha = cqreg_qnorm(1.0 - alpha / 2.0);
    ST_double z_q = cqreg_qnorm(q);
    ST_double phi_zq = cqreg_dnorm(z_q);

    if (phi_zq < 1e-10) {
        phi_zq = 1e-10;  /* Prevent division by zero for extreme quantiles */
    }

    ST_double h = z_alpha * sqrt(q * (1.0 - q) / (ST_double)N);

    return h;
}

ST_double cqreg_compute_bandwidth(ST_int N, ST_double q, cqreg_bw_method method)
{
    switch (method) {
        case CQREG_BW_HSHEATHER:
            return cqreg_bandwidth_hsheather(N, q, CQREG_BW_ALPHA);
        case CQREG_BW_BOFINGER:
            return cqreg_bandwidth_bofinger(N, q);
        case CQREG_BW_CHAMBERLAIN:
            return cqreg_bandwidth_chamberlain(N, q, CQREG_BW_ALPHA);
        default:
            return cqreg_bandwidth_hsheather(N, q, CQREG_BW_ALPHA);
    }
}

/* ============================================================================
 * Stata Percentiles
 * ============================================================================ */

static int compare_st_int(const void *a, const void *b)
{
    ST_int ia = *(const ST_int *)a;
    ST_int ib = *(const ST_int *)b;
    return (ia > ib) - (ia < ib);
}

/*
 * Percentile by Stata's default definition (_pctile; summarize, detail):
 * with P = n*pct/100, x_(floor(P)+1) if P is not an integer, and the average
 * (x_(P) + x_(P+1))/2 if it is. The residual method has already copied
 * the nonbasis rows into work. Kernel estimation needs the original order.
 */
static ST_double cqreg_stata_pctile(const ST_double *values, ST_double *work,
                                    ST_int n, ST_double pct)
{
    ST_double P = (ST_double)n * pct / 100.0;
    ST_double fl = floor(P);

    if (!(fl >= 0.0)) fl = 0.0;
    const size_t upper = fl >= n ? (size_t)n - 1 : (size_t)fl;
    const int average = P == fl && fl >= 1 && fl < n;
    const size_t ranks[2] = {upper - average, upper};
    const size_t count = 1 + average;
    ST_double selected[2];
    if (values == work) {
        ctools_multiselect_double(work, 0, n, ranks, count);
        for (size_t j = 0; j < count; j++) selected[j] = work[ranks[j]];
    } else {
        cqreg_select_copy(values, n, 1, work, ranks, count, selected);
    }
    return average ? (selected[0] + selected[1]) / 2.0 : selected[0];
}

/* ============================================================================
 * Main Sparsity Estimation
 * ============================================================================ */

/* Bandwidth for n observations, rescaling the bandwidth Stata computed for
 * sp->bw_n observations (full_bandwidth) to keep Stata's invnormal() values:
 * h is proportional to n^(-1/3) (Hall-Sheather), n^(-1/5) (Bofinger) or
 * n^(-1/2) (Chamberlain). */
static ST_double cqreg_rescaled_bandwidth(const cqreg_sparsity_state *sp, ST_double n)
{
    if (sp->full_bandwidth > 0.0) {
        ST_double power = (sp->bw_method == CQREG_BW_BOFINGER) ? 0.2 :
                          (sp->bw_method == CQREG_BW_CHAMBERLAIN) ? 0.5 : 1.0 / 3.0;
        ST_double full_n = (sp->bw_n > 0.0) ? sp->bw_n : (ST_double)sp->N;
        return sp->full_bandwidth * pow(full_n / n, power);
    }
    return cqreg_compute_bandwidth((ST_int)n, sp->quantile, sp->bw_method);
}

/*
 * The residual method of a weighted fit (qreg's GetVCE). With frequency
 * weights each basis observation loses one copy (and drops out when none is
 * left) and the bandwidth uses the remaining sum of weights; with iweights
 * (and pweights) the basis observations are dropped and the bandwidth uses
 * the number of remaining observations. The percentiles are weighted.
 */
static ST_double cqreg_estimate_sparsity_weighted(cqreg_sparsity_state *sp,
                                                  const ST_double *residuals)
{
    ST_int N = sp->N;
    ST_double q = sp->quantile;
    ST_double *w_adj = (ST_double *)malloc((size_t)N * sizeof(ST_double));
    ST_double *r_use = (ST_double *)malloc((size_t)N * sizeof(ST_double));
    unsigned char *in_basis = (unsigned char *)calloc((size_t)N, 1);
    if (w_adj == NULL || r_use == NULL || in_basis == NULL) {
        free(w_adj); free(r_use); free(in_basis);
        ctools_error("cqreg", "memory allocation failed");
        sp->status = 920;
        return sp->sparsity;
    }
    for (ST_int j = 0; j < sp->n_basis; j++) {
        if (sp->basis[j] >= 0 && sp->basis[j] < N) in_basis[sp->basis[j]] = 1;
    }

    ST_int n_use = 0;
    ST_double n_bw = 0.0;
    for (ST_int i = 0; i < N; i++) {
        ST_double w = sp->weights[i];
        if (in_basis[i]) {
            if (!sp->fweights) continue;
            w -= 1.0;
            if (!(w > 0.0)) continue;
        }
        r_use[n_use] = residuals[i];
        w_adj[n_use] = w;
        n_use++;
        n_bw += sp->fweights ? w : 1.0;
    }
    free(in_basis);

    if (n_use == 0) {
        free(w_adj); free(r_use);
        ctools_error("cqreg", "no observations remain after dropping residuals "
                     "associated with the linear programming basis");
        sp->status = 2000;
        return sp->sparsity;
    }

    ST_double h_prob = cqreg_rescaled_bandwidth(sp, n_bw);
    sp->bandwidth = h_prob;
    if (q - h_prob < 0.0 || q + h_prob > 1.0) {
        free(w_adj); free(r_use);
        ctools_error("cqreg", "VCE computation failed; try a different bandwidth or bsqreg");
        sp->status = 498;
        return sp->sparsity;
    }

    ST_double pct[2] = { 100.0 * (q - h_prob), 100.0 * (q + h_prob) };
    ST_double x[2];
    ST_int rc = cqreg_weighted_pctiles(r_use, w_adj, n_use, pct, 2, x);
    free(w_adj); free(r_use);
    if (rc) {
        ctools_error("cqreg", "memory allocation failed");
        sp->status = 920;
        return sp->sparsity;
    }

    sp->sparsity = (x[1] - x[0]) / (2.0 * h_prob);
    if (!(sp->sparsity >= DBL_EPSILON)) {
        ctools_error("cqreg", "sparsity estimate of %g is too small; computation "
                     "of coefficient standard errors cannot be completed", sp->sparsity);
        sp->status = 498;
    }
    return sp->sparsity;
}

ST_double cqreg_estimate_sparsity(cqreg_sparsity_state *sp,
                                  const ST_double *residuals)
{
    if (sp == NULL || residuals == NULL) {
        return 0.0;
    }

    ST_int N = sp->N;
    ST_double q = sp->quantile;

    /*
     * Stata's qreg vce(iid, residual) method (GetVCE in qreg.ado):
     * 1. Drop exactly the K observations of the linear programming basis
     *    (r(basis)); other zero residuals, common with tied or discrete
     *    data, are kept
     * 2. Compute bandwidth using N_adj = N - K
     * 3. sparsity = (F^{-1}(q+h) - F^{-1}(q-h)) / (2h), where F^{-1} is
     *    Stata's percentile (_pctile) of the remaining residuals
     *
     * OPTIMIZATION: Use quickselect O(N) instead of full sort O(N log N)
     * since we only need order statistics at q-h and q+h.
     */
    sp->status = 0;
    sp->sparsity = 0.0;

    if (sp->weights != NULL) return cqreg_estimate_sparsity_weighted(sp, residuals);

    ST_int *drop = NULL;
    ST_int n_drop = (sp->basis != NULL && sp->n_basis > 0) ? sp->n_basis : 0;
    if (n_drop > 0) {
        drop = (ST_int *)malloc((size_t)n_drop * sizeof(ST_int));
        if (drop == NULL) {
            ctools_error("cqreg", "memory allocation failed");
            sp->status = 920;
            return sp->sparsity;
        }
        memcpy(drop, sp->basis, (size_t)n_drop * sizeof(ST_int));
        qsort(drop, (size_t)n_drop, sizeof(ST_int), compare_st_int);
    }

    /* Copy the residuals of the non-basis observations */
    ST_int N_adj = 0, next = 0;
    for (ST_int i = 0; i < N; i++) {
        while (next < n_drop && drop[next] < i) next++;
        if (next < n_drop && drop[next] == i) continue;
        sp->sorted_resid[N_adj++] = residuals[i];
    }
    free(drop);

    /* qreg: an estimate from zero non-basis residuals is an error */
    if (N_adj == 0) {
        ctools_error("cqreg", "no observations remain after dropping residuals "
                     "associated with the linear programming basis");
        sp->status = 2000;
        return sp->sparsity;
    }

    /* Bandwidth for N_adj observations (in probability units, 0-1 scale).
     * h is proportional to n^(-1/3) (Hall-Sheather), n^(-1/5) (Bofinger)
     * or n^(-1/2) (Chamberlain), so the bandwidth that Stata computed for
     * all N observations is rescaled, keeping Stata's invnormal() values. */
    ST_double h_prob = cqreg_rescaled_bandwidth(sp, (ST_double)N_adj);
    sp->bandwidth = h_prob;

    /* Compute bounds of the bandwidth region */
    ST_double q_lo = q - h_prob;
    ST_double q_hi = q + h_prob;

    /* qreg stops when tau -/+ h leaves [0, 1]: restricting the interval
     * would understate the standard errors. */
    if (q_lo < 0.0 || q_hi > 1.0) {
        ctools_error("cqreg", "VCE computation failed; try a different bandwidth or bsqreg");
        sp->status = 498;
        return sp->sparsity;
    }

    ST_double *work = sp->sorted_resid;
    ST_double x_lo = cqreg_stata_pctile(work, work, N_adj, 100.0 * q_lo);
    ST_double x_hi = cqreg_stata_pctile(work, work, N_adj, 100.0 * q_hi);

    /* Difference quotient sparsity */
    ST_double dq = 2.0 * h_prob;
    sp->sparsity = (x_hi - x_lo) / dq;

    /* qreg: a sparsity below machine epsilon cannot give standard errors */
    if (!(sp->sparsity >= DBL_EPSILON)) {
        ctools_error("cqreg", "sparsity estimate of %g is too small; computation "
                     "of coefficient standard errors cannot be completed", sp->sparsity);
        sp->status = 498;
    }

    return sp->sparsity;
}

/* ============================================================================
 * Kernel Density Method
 * ============================================================================ */

/*
 * The kernel method of a weighted fit (qreg's VCE_kernel and _qreg_kernel):
 * the weighted mean and standard deviation (denominator W - 1, as summarize
 * with fweights or iweights), the weighted interquartile range, and the iid
 * sparsity kband / (sum w_i kval_i / W). The caller has checked kfactor.
 */
static ST_double cqreg_estimate_kernel_sparsity_weighted(cqreg_sparsity_state *sp,
                                                         const ST_double *residuals,
                                                         ST_double *kval)
{
    ST_int N = sp->N;
    const ST_double *w = sp->weights;
    ST_int i;

    ST_double W = 0.0, sum = 0.0, comp = 0.0;
    for (i = 0; i < N; i++) {
        W += w[i];
        ST_double yk = w[i] * residuals[i] - comp;
        ST_double t = sum + yk;
        comp = (t - sum) - yk;
        sum = t;
    }
    ST_double mean = sum / W;
    sum = 0.0; comp = 0.0;
    for (i = 0; i < N; i++) {
        ST_double dev = residuals[i] - mean;
        ST_double yk = w[i] * dev * dev - comp;
        ST_double t = sum + yk;
        comp = (t - sum) - yk;
        sum = t;
    }
    /* Missing in Stata when W <= 1; the comparison below then takes the
     * interquartile range, as qreg's cond(sd < sr, sd, sr) */
    ST_double sd = (W > 1.0) ? sqrt(sum / (W - 1.0)) : NAN;

    ST_double pct[2] = { 25.0, 75.0 }, x[2];
    if (cqreg_weighted_pctiles(residuals, w, N, pct, 2, x) != 0) {
        ctools_error("cqreg", "memory allocation failed");
        sp->status = 920;
        return sp->sparsity;
    }
    ST_double sr = (x[1] - x[0]) / 1.34;

    ST_double kband = ((sd < sr) ? sd : sr) * sp->kfactor;
    sp->kbwidth = kband;
    if (!(kband > 0.0) || !isfinite(kband)) {
        ctools_error("cqreg", "kernel bandwidth of %g is not positive; computation "
                     "of coefficient standard errors cannot be completed", kband);
        sp->status = 498;
        return sp->sparsity;
    }

    sum = 0.0; comp = 0.0;
    for (i = 0; i < N; i++) {
        kval[i] = cqreg_kernel_weight(sp->kernel, residuals[i] / kband);
        ST_double yk = w[i] * kval[i] - comp;
        ST_double t = sum + yk;
        comp = (t - sum) - yk;
        sum = t;
    }
    sp->sparsity = kband / (sum / W);
    return sp->sparsity;
}

ST_double cqreg_estimate_kernel_sparsity(cqreg_sparsity_state *sp,
                                         const ST_double *residuals,
                                         ST_double *kval)
{
    if (sp == NULL || residuals == NULL || kval == NULL) {
        return 0.0;
    }

    ST_int N = sp->N;
    ST_int i;

    /*
     * qreg's vce(, kernel()) method (VCE_kernel, KernelBWidth and
     * _qreg_kernel in qreg.ado), on the residuals of all N observations:
     * 1. sd and interquartile range as from summarize, detail
     * 2. kband = min(sd, IQR/1.34) * (invnormal(q+h) - invnormal(q-h)),
     *    where kfactor holds the difference of the normal quantiles
     * 3. kval_i = K(r_i/kband); the iid sparsity is kband / mean(kval)
     * Sums are compensated (Kahan) to track Stata's accurate sums.
     */
    sp->status = 0;
    sp->sparsity = 0.0;
    sp->kbwidth = 0.0;

    if (!(sp->kfactor > 0.0) || !isfinite(sp->kfactor) || N < 2) {
        ctools_error("cqreg", "VCE computation failed; try a different bandwidth or bsqreg");
        sp->status = 498;
        return sp->sparsity;
    }

    if (sp->weights != NULL) return cqreg_estimate_kernel_sparsity_weighted(sp, residuals, kval);

    /* Mean and standard deviation (denominator N-1) */
    ST_double sum = 0.0, comp = 0.0;
    for (i = 0; i < N; i++) {
        ST_double yk = residuals[i] - comp;
        ST_double t = sum + yk;
        comp = (t - sum) - yk;
        sum = t;
    }
    ST_double mean = sum / (ST_double)N;
    sum = 0.0; comp = 0.0;
    for (i = 0; i < N; i++) {
        ST_double dev = residuals[i] - mean;
        ST_double yk = dev * dev - comp;
        ST_double t = sum + yk;
        comp = (t - sum) - yk;
        sum = t;
    }
    ST_double sd = sqrt(sum / (ST_double)(N - 1));

    /* Interquartile range by Stata's percentile definition */
    ST_double p25 = cqreg_stata_pctile(residuals, sp->sorted_resid, N, 25.0);
    ST_double p75 = cqreg_stata_pctile(residuals, sp->sorted_resid, N, 75.0);
    ST_double sr = (p75 - p25) / 1.34;

    ST_double kband = ((sd < sr) ? sd : sr) * sp->kfactor;
    sp->kbwidth = kband;

    /* A zero bandwidth (e.g. more than half the residuals tied at zero)
     * leaves the kernel weights undefined */
    if (!(kband > 0.0) || !isfinite(kband)) {
        ctools_error("cqreg", "kernel bandwidth of %g is not positive; computation "
                     "of coefficient standard errors cannot be completed", kband);
        sp->status = 498;
        return sp->sparsity;
    }

    sum = 0.0; comp = 0.0;
    for (i = 0; i < N; i++) {
        kval[i] = cqreg_kernel_weight(sp->kernel, residuals[i] / kband);
        ST_double yk = kval[i] - comp;
        ST_double t = sum + yk;
        comp = (t - sum) - yk;
        sum = t;
    }

    /* Infinite when no residual has positive kernel weight; the iid VCE
     * then fails, while the robust Hessian is simply singular (as in qreg) */
    sp->sparsity = kband / (sum / (ST_double)N);
    return sp->sparsity;
}
