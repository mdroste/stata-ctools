/* Rolling least squares with a constant. All indices are zero-based in
 * (group, key, original row) order. Only complete rows enter the fit. */
#include "crangestat_internal.h"
#include "ctools_ols.h"
#include "ctools_invsym.h"
#include <limits.h>

typedef struct
{
    size_t k;           /* number of coefficients, including the constant */
    double *const *src; /* y, predictors */
    const uint32_t *classes;
    double **out;
    const crangestat_config *cfg;
} reg_data;

/* Each worker owns one cross-product matrix for [y, X, 1], one copy of
 * X'X, the inverse, coefficients and sweep flags. */
typedef struct
{
    dd_real *cross; /* upper triangle, with stride k + 1 */
    double *xx, *inv, *b;
    ST_int *swept;
} reg_work;

static inline int reg_complete(const reg_data *d, size_t row)
{
    for (size_t j = 0; j < d->k; ++j)
        if (d->src[j][row] >= SV_missval)
            return 0;
    return 1;
}

static inline int reg_excluded(const reg_data *d, size_t row, size_t i)
{
    return d->classes ? d->classes[row] == d->classes[i] : d->cfg->exclude_self && row == i;
}

/* Match quadcross: round each product to double, accumulate in extended
 * precision. If a departing outlier dominated a column, rebuild the new
 * window from its own rows instead of trusting a cancelled difference. */
static int reg_change(const reg_data *d, dd_real *cross, size_t row, int add)
{
    if (!reg_complete(d, row))
        return 1;
    const size_t k = d->k;
    for (size_t j = 0; j < k; ++j)
    {
        dd_real *a = cross + j * (k + 1);
        const double x = add ? d->src[j][row] : -d->src[j][row];
        const double old = a[j].hi;
        for (size_t t = j; t < k; ++t)
            a[t] = dd_add_d(a[t], x * d->src[t][row]);
        a[k] = dd_add_d(a[k], x);
        if (!add)
        {
            /* Several successive departures can lower the scale as much
             * as one large outlier. Use the unused lower triangle to keep
             * the largest diagonal since the last rebuild. */
            double *peak = &cross[k * (k + 1) + j].hi;
            *peak = fmax(*peak, old);
            if (a[j].hi < sqrt(DBL_EPSILON) * *peak || !isfinite(a[j].hi))
                return 0;
        }
    }
    cross[k * (k + 2)].hi += add ? 1 : -1;
    return 1;
}

/* The common case only changes a few rows at either end. Arbitrary bounds
 * can move either endpoint in either direction. A new exclusion class or
 * disjoint windows start a fresh sum. */
static void reg_move(const reg_data *d, dd_real *cross, size_t a, size_t b, size_t lo, size_t hi,
                     size_t i)
{
    if (a < hi && lo < b && a < b && lo < hi && (!d->classes || d->classes[i - 1] == d->classes[i]))
    {
        if (!d->classes && d->cfg->exclude_self && i - 1 >= a && i - 1 < b && i - 1 >= lo &&
            i - 1 < hi)
            reg_change(d, cross, i - 1, 1);
        for (size_t j = a; j < lo; ++j)
            if (!reg_excluded(d, j, i - 1) && !reg_change(d, cross, j, 0))
                goto rebuild;
        for (size_t j = hi; j < b; ++j)
            if (!reg_excluded(d, j, i - 1) && !reg_change(d, cross, j, 0))
                goto rebuild;
        for (size_t j = lo; j < a; ++j)
            if (!reg_excluded(d, j, i))
                reg_change(d, cross, j, 1);
        for (size_t j = b; j < hi; ++j)
            if (!reg_excluded(d, j, i))
                reg_change(d, cross, j, 1);
        if (!d->classes && d->cfg->exclude_self && i >= a && i < b && i >= lo && i < hi &&
            !reg_change(d, cross, i, 0))
            goto rebuild;
        return;
    }

rebuild:
    memset(cross, 0, (d->k + 1) * (d->k + 1) * sizeof(*cross));
    for (size_t j = lo; j < hi; ++j)
        if (!reg_excluded(d, j, i))
            reg_change(d, cross, j, 1);
}

/* A second pass avoids cancellation for a small residual sum of squares
 * or little variation about a large mean. Match Mata's quadsum for RSS,
 * ordinary sum for TSS and explained sum of squares. */
static void reg_residuals(const reg_data *d, const double *b, size_t i, size_t lo, size_t hi,
                          double mean, double *rss, double *tss, double *mss)
{
    dd_real ss = {0};
    *tss = *mss = 0;
    for (size_t r = lo; r < hi; ++r)
    {
        if (reg_excluded(d, r, i) || !reg_complete(d, r))
            continue;
        double fit = 0;
        for (size_t j = 1; j < d->k; ++j)
            fit += d->src[j][r] * b[j - 1];
        fit += b[d->k - 1];
        const double y = d->src[0][r], e = y - fit;
        ss = dd_add_d(ss, e * e);
        *tss += (y - mean) * (y - mean);
        *mss += (fit - mean) * (fit - mean);
    }
    *rss = ss.hi;
}

static crangestat_multi_status reg_fit(const reg_data *d, reg_work *w, size_t i, size_t lo,
                                      size_t hi)
{
    const size_t k = d->k;
    const dd_real *cross = w->cross;
    const double n = cross[k * (k + 2)].hi;
    if (n == 0)
        return CRS_MULTI_EMPTY;
    d->out[0][i] = n;
    if (n <= k)
        return CRS_MULTI_EMPTY;

    /* Use uncentred X'X with the constant last. Centering or rescaling
     * before the sweep would change invsym's test for omitted columns. */
    for (size_t j = 0; j < k; ++j)
    {
        for (size_t t = j; t < k; ++t)
        {
            const double v = cross[(j + 1) * (k + 1) + t + 1].hi;
            if (!isfinite(v) || fabs(v) >= SV_missval)
                return CRS_MULTI_REPAIR;
            w->xx[j * k + t] = w->xx[t * k + j] = v;
        }
    }
    memset(w->swept, 0, k * sizeof(*w->swept));
    if (ctools_invsym_sweep_work(w->xx, (ST_int)k, w->inv, w->inv, w->swept, 0, 1) < (ST_int)k)
        return CRS_MULTI_EMPTY;

    for (size_t j = 0; j < k; ++j)
    {
        double beta = 0;
        for (size_t t = 0; t < k; ++t)
            beta += w->inv[j * k + t] * cross[t + 1].hi;
        if (!isfinite(beta) || fabs(beta) >= SV_missval)
            return CRS_MULTI_REPAIR;
        w->b[j] = beta;
    }

    /* Evaluate the three quadratic forms separately: rangestat uses
     * fitted MSS/TSS for R², and squared residuals for standard errors. */
    const double yy = cross[0].hi, mean = cross[k].hi / n;
    double xy = 0, fit2 = 0, fit_sum = 0, scale = fabs(yy);
    for (size_t j = 0; j < k; ++j)
    {
        const double b = w->b[j];
        xy += b * cross[j + 1].hi;
        fit_sum += b * w->xx[j * k + k - 1];
        scale += b * b * w->xx[j * k + j];
        double xb = 0;
        for (size_t t = 0; t < k; ++t)
            xb += w->xx[j * k + t] * w->b[t];
        fit2 += b * xb;
    }
    double rss = yy - 2 * xy + fit2;
    double tss = yy - mean * cross[k].hi;
    double mss = fit2 - 2 * mean * fit_sum + mean * cross[k].hi;
    if (!isfinite(scale) || scale >= SV_missval)
        return CRS_MULTI_REPAIR;
    /* If a difference would lose a quarter of the significand or more,
     * compute the sums from residuals instead. Also square row by row
     * when the average squared deviation is subnormal, to match Mata's
     * underflow before summation. */
    const double floor_ss = fmax(n * DBL_MIN, k * scale * sqrt(sqrt(DBL_EPSILON)));
    if (fmin(rss, tss) <= floor_ss || mss < 0)
        reg_residuals(d, w->b, i, lo, hi, mean, &rss, &tss, &mss);
    if (!isfinite(rss) || !isfinite(tss) || !isfinite(mss))
        return CRS_MULTI_REPAIR;
    const double s2 = rss / (n - k);
    for (size_t j = 0; j < k; ++j)
    {
        const double v = s2 * w->inv[j * k + j];
        if (!(v >= 0 && v < SV_missval))
            return CRS_MULTI_REPAIR;
    }
    if (tss > 0)
    {
        const double r2 = mss / tss;
        d->out[1][i] = crangestat_stata_value(STAT_MEAN, r2);
        d->out[2][i] = crangestat_stata_value(STAT_MEAN, 1 - (1 - r2) * (n - 1) / (n - k));
    }
    for (size_t j = 0; j < k; ++j)
    {
        d->out[3 + j][i] = w->b[j];
        d->out[3 + k + j][i] = sqrt(s2 * w->inv[j * k + j]);
    }
    return CRS_MULTI_OK;
}

static crangestat_multi_status reg_group(const reg_data *d, reg_work *w, const double *key,
                                        const double *lows, const double *highs, size_t start,
                                        size_t end)
{
    const crangestat_config *cfg = d->cfg;
    crangestat_multi_status status = CRS_MULTI_EMPTY;
    while (end > start && key[end - 1] >= SV_missval)
        --end;
    size_t a = start, b = start;
    for (size_t i = start; i < end; ++i)
    {
        size_t lo = a, hi = b;
        const double low =
            lows ? lows[i]
                 : crangestat_interval_bound(key[i], cfg->interval_low, cfg->low_is_missing, 0);
        const double high =
            highs ? highs[i]
                  : crangestat_interval_bound(key[i], cfg->interval_high, cfg->high_is_missing, 1);
        crangestat_window_near(key, start, end, low, high, &lo, &hi);
        if (i > start && a == lo && b == hi &&
            (d->classes ? d->classes[i - 1] == d->classes[i] : !cfg->exclude_self))
        {
            for (size_t j = 0; j < 3 + 2 * d->k; ++j)
                d->out[j][i] = d->out[j][i - 1];
            continue;
        }
        reg_move(d, w->cross, a, b, lo, hi, i);
        a = lo;
        b = hi;
        const crangestat_multi_status row = reg_fit(d, w, i, lo, hi);
        if (row == CRS_MULTI_REPAIR)
            d->out[0][i] = -1;
        if (row > status)
            status = row;
    }
    return status;
}

crangestat_multi_status crangestat_reg(const double *key, double *const *src, size_t k,
                                       const group_info *groups, size_t ngroups,
                                       const crangestat_config *cfg, const double *lows,
                                       const double *highs, const uint32_t *classes, int threads,
                                       double **results)
{
    const reg_data d = {k, src, classes, results, cfg};
    /* An undersized panel cannot produce coefficients. Avoid allocating
     * a quadratic workspace when every window must be count-only. */
    size_t first = 0;
    while (first < ngroups && groups[first].count <= k)
        ++first;
    if (first == ngroups)
        return CRS_MULTI_EMPTY;
    const size_t cell_bytes = sizeof(dd_real) + 2 * sizeof(double) + sizeof(ST_int);
    if (k > INT_MAX || k + 1 > SIZE_MAX / cell_bytes / (k + 1))
        return CRS_MULTI_NOMEM;
    threads = ctools_workspace_threads(threads, ngroups, cell_bytes * (k + 1) * (k + 1));
    int status = CRS_MULTI_EMPTY;
#ifndef _OPENMP
    (void)threads;
#else
#pragma omp parallel num_threads(threads) if (threads > 1 && ngroups > 1) reduction(max : status)
#endif
    {
        reg_work w;
        w.cross = malloc((k + 1) * (k + 1) * sizeof(dd_real));
        w.xx = malloc((2 * k + 1) * k * sizeof(double));
        w.swept = malloc(k * sizeof(*w.swept));
        const int ready = w.cross && w.xx && w.swept;
        if (ready)
        {
            w.inv = w.xx + k * k;
            w.b = w.inv + k * k;
        }
        else
            status = CRS_MULTI_NOMEM;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (size_t g = 0; g < ngroups; ++g)
            if (ready)
            {
                const int rc = reg_group(&d, &w, key, lows, highs, groups[g].start,
                                         groups[g].start + groups[g].count);
                if (rc > status)
                    status = rc;
            }
        free(w.swept);
        free(w.xx);
        free(w.cross);
    }
    return (crangestat_multi_status)status;
}
