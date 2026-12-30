/*
    crangestat_general.c

    Windows with excludeby() classes or weights, and the order statistics
    shared with ordinary unweighted windows.

    excludeby(varlist)
        Every row of the window whose excludeby() values equal the current
        row's is left out, the current row with them. Rows compare as by()
        groups them: exact strings, and each missing code equal only to
        itself. Left-out rows are treated as excludeself treats the current
        row: they stay in the window with missing values. So obs counts them,
        missing counts them as missing, and first or last is missing when the
        endpoint row is left out. With a variable that is unique, the results
        are excludeself's.

    weights
        collapse's formulas, with W the sum of the weights of the values and
        n their number:
            count       n; W with fweights, iweights and pweights
            sum         sum(w x); with aweights sum(w x) n / W
            mean        sum(w x) / W
            sd          sqrt of the variance
            variance    sum(w (x - mean)^2) / (W - 1); with aweights
                        sum(w (x - mean)^2) (n / W) / (n - 1)
            skewness, kurtosis
                        weighted moments, m_k = sum(w (x - mean)^k) / W
            median, p1-p99, iqr
                        the first value whose cumulative weight exceeds
                        W p / 100, or the mean of it and the next value when
                        a cumulative weight equals W p / 100, including
                        _pctile's relative near-boundary rule
        A row whose weight is missing or zero joins no window: its values
        count as missing for every statistic (the caller masks them). It
        still gets results of its own.

    Rows are visited in an order that puts rows with the same window and the
    same left-out rows next to each other (within a by-group: by excludeby()
    class, then key; key order without excludeby()), and a row whose window
    and left-out rows are those of the row before copies its results.

    Sums come from prefix sums over the by-group, less the left-out rows'
    terms, as the default path subtracts the current row. When the
    difference loses more than half the digits it is recomputed directly
    from the window's kept rows with a compensated sum or two-pass moments.
*/

#include "crangestat_internal.h"
#include "ctools_cancel.h"

#include <stdint.h>

/* Weighted prefix sums of one source over a by-group (positive weights) */
typedef struct
{
    double *pw;   /* sum of the weights of [0, i) */
    double *pwx;  /* sum of w (x - origin) */
    double *pwx2; /* sum of w (x - origin)^2 */
    size_t *pc;   /* number of values */
    double origin;
} crs_wprefix;

/* Range structures of the sources over one by-group */
typedef struct
{
    prefix_arrays *prefix; /* [nsource], unweighted */
    crs_wprefix *wprefix;  /* [nsource], weighted */
    sparse_table *sparse;  /* [nsource] */
    int sparse_ok;         /* the sparse tables hold the current group */
} crs_tables;

/* The left-out rows of the current row's window, ascending */
typedef struct
{
    const perm_idx_t *pos;
    size_t k;
    perm_idx_t self;
    size_t row; /* row requesting this window */
} crs_excl;

typedef struct
{
    const crangestat_general_job *job;
    const double *w;   /* weights, or NULL */
    int negative;      /* a weight is negative (iweights) */
    unsigned char *needs_prefix, *needs_sparse, *needs_values;
    int any_prefix, any_sparse, any_values;
    perm_idx_t *sec;   /* processing order with excludeby(), or NULL */
    uint32_t *blk;     /* class block of each position of sec */
    size_t *blk_start; /* first position of each block in sec; [nblocks + 1] */
    size_t max_group;
    unsigned char *wide; /* per by-group: windows wide enough for min/max sparse tables */
    size_t sparse_max;   /* rows of the largest such group */
} crs_ctx;

/* End of kept segment j: the next left-out row, or the window's end */
static inline size_t crs_seg_end(const crs_excl *ex, size_t j, size_t hi)
{
    return j < ex->k ? (size_t)ex->pos[j] : hi;
}

/* The kept rows of [lo, hi) are the segments [a, b) visited by
 *     for (size_t j = 0, a = lo; j <= ex->k; a = crs_seg_end(ex, j, hi) + 1, j++)
 *         for (size_t p = a, b = crs_seg_end(ex, j, hi); p < b; p++) */
#define CRS_FOR_KEPT(ex, lo, hi, p)                                                     \
    for (size_t crs_j_ = 0, crs_a_ = (lo); crs_j_ <= (ex)->k;                           \
         crs_a_ = crs_seg_end((ex), crs_j_, (hi)) + 1, crs_j_++)                        \
        for (size_t p = crs_a_, crs_b_ = crs_seg_end((ex), crs_j_, (hi)); p < crs_b_; p++)

static inline int crs_valid(double x)
{
    return x < SV_missval;
}

static int crs_pct_of(stat_type type)
{
    switch (type)
    {
    case STAT_MEDIAN:
        return 50;
    case STAT_P1:
        return 1;
    case STAT_P5:
        return 5;
    case STAT_P10:
        return 10;
    case STAT_P25:
        return 25;
    case STAT_P75:
        return 75;
    case STAT_P90:
        return 90;
    case STAT_P95:
        return 95;
    case STAT_P99:
        return 99;
    default:
        return 0;
    }
}

static int crs_uses_sums(stat_type type)
{
    switch (type)
    {
    case STAT_COUNT:
    case STAT_SUM:
    case STAT_MEAN:
    case STAT_SD:
    case STAT_VARIANCE:
    case STAT_MISSING:
    case STAT_RAWCOUNT:
        return 1;
    default:
        return 0;
    }
}

/* ---------------------------------------------------------------------------
   excludeby() classes and the processing order
   --------------------------------------------------------------------------- */

int crangestat_class_ids(stata_data *data, const int *keys, size_t nkeys, uint32_t *cid,
                         size_t *nclasses)
{
    size_t n = data->nobs;
    *nclasses = 0;
    if (n == 0)
        return 0;

    /* Integer IDs can index the class counts directly, with gaps, if
     * the counts occupy no more space than one slot per observation.
     * Fractional values and Stata missing codes use the full key order. */
    if (nkeys == 1 && data->vars[keys[0]].type == STATA_TYPE_DOUBLE)
    {
        const double *x = data->vars[keys[0]].data.dbl;
        double low = DBL_MAX, high = -DBL_MAX;
        int invalid = 0;
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) reduction(min:low) reduction(max:high) reduction(|:invalid) if (n >= 2 * MIN_OBS_PER_THREAD)
        #endif
        for (size_t i = 0; i < n; i++)
        {
            invalid |= !(fabs(x[i]) <= 0x1p53 && trunc(x[i]) == x[i]);
            if (x[i] < low) low = x[i];
            if (x[i] > high) high = x[i];
        }
        if (!invalid && high - low < n)
        {
            *nclasses = (size_t)(high - low) + 1;
            for (size_t i = 0; i < n; i++)
                cid[i] = (uint32_t)(x[i] - low);
            return 0;
        }
    }

    for (size_t i = 0; i < n; i++)
        data->sort_order[i] = (perm_idx_t)i;
    if (ctools_order_stable(data, keys, nkeys) != STATA_OK)
        return 920;
    size_t *starts = (size_t *)malloc((n + 1) * sizeof(size_t));
    if (!starts)
        return 920;
    size_t nrun = ctools_group_starts_parallel(data, data->sort_order, keys, nkeys, starts);
    for (size_t r = 0; r < nrun; r++)
        for (size_t p = starts[r]; p < starts[r + 1]; p++)
            cid[data->sort_order[p]] = (uint32_t)r;
    for (size_t i = 0; i < n; i++)
        data->sort_order[i] = (perm_idx_t)i;
    free(starts);
    *nclasses = nrun;
    return 0;
}

/* Stable count by exclusion class within a contiguous range of rows. */
static void crs_sort_classes(const uint32_t *cid, size_t nclasses, size_t start, size_t end,
                             size_t *next, perm_idx_t *order)
{
    memset(next, 0, (nclasses + 1) * sizeof(*next));
    next[0] = start;
    for (size_t i = start; i < end; i++)
        next[cid[i] + 1]++;
    for (size_t k = 1; k <= nclasses; k++)
        next[k] += next[k - 1];
    for (size_t i = start; i < end; i++)
        order[next[cid[i]]++] = (perm_idx_t)i;
}

/* Positions ordered by (by-group, class, position). */
static int crs_build_order(crs_ctx *c, size_t nclasses)
{
    const crangestat_general_job *job = c->job;
    size_t n = job->nobs;
    c->sec = malloc(n * sizeof(*c->sec));
    c->blk = malloc(n * sizeof(*c->blk));
    if (!c->sec || !c->blk)
        return 920;
    size_t *next = malloc((nclasses + 1) * sizeof(*next));
    if (!next)
        return 920;

    /* Counting inside each group saves a second sort. Only do this if
     * clearing the counters across all groups is at most one pass over n. */
    if (nclasses <= n / job->ngroups)
    {
        for (size_t g = 0; g < job->ngroups; g++)
        {
            size_t start = job->groups[g].start;
            crs_sort_classes(job->cid, nclasses, start, start + job->groups[g].count,
                             next, c->sec);
        }
    }
    else
    {
        perm_idx_t *byclass = malloc(n * sizeof(*byclass));
        size_t *at = malloc(job->ngroups * sizeof(*at));
        if (!byclass || !at)
        {
            free(byclass);
            free(at);
            free(next);
            return 920;
        }
        crs_sort_classes(job->cid, nclasses, 0, n, next, byclass);
        /* Use blk for the group ID until the final order is known. */
        for (size_t g = 0; g < job->ngroups; g++)
        {
            at[g] = job->groups[g].start;
            for (size_t i = at[g]; i < at[g] + job->groups[g].count; i++)
                c->blk[i] = (uint32_t)g;
        }
        for (size_t q = 0; q < n; q++)
        {
            perm_idx_t i = byclass[q];
            c->sec[at[c->blk[i]]++] = i;
        }
        free(at);
        free(byclass);
    }
    free(next);

    size_t nblocks = 0;
    for (size_t g = 0; g < job->ngroups; g++)
    {
        size_t start = job->groups[g].start;
        for (size_t r = start; r < start + job->groups[g].count; r++)
        {
            if (r == start || job->cid[c->sec[r]] != job->cid[c->sec[r - 1]])
                nblocks++;
            c->blk[r] = (uint32_t)(nblocks - 1);
        }
    }
    c->blk_start = malloc((nblocks + 1) * sizeof(*c->blk_start));
    if (!c->blk_start)
        return 920;
    for (size_t r = 0; r < n; r++)
        if (r == 0 || c->blk[r] != c->blk[r - 1])
            c->blk_start[c->blk[r]] = r;
    c->blk_start[nblocks] = n;
    return 0;
}

/* First index q of the ascending positions pos[lo, hi) with pos[q] >= v */
static inline size_t crs_lower_pos(const perm_idx_t *pos, size_t lo, size_t hi, size_t v)
{
    while (lo < hi)
    {
        size_t mid = lo + (hi - lo) / 2;
        if ((size_t)pos[mid] < v)
            lo = mid + 1;
        else
            hi = mid;
    }
    return lo;
}

/* ---------------------------------------------------------------------------
   Sums
   --------------------------------------------------------------------------- */

static void crs_build_wprefix(const double *x, const double *w, size_t start, size_t count,
                              crs_wprefix *wp)
{
    wp->origin = 0.0;
    for (size_t i = 0; i < count; i++)
    {
        if (crs_valid(x[start + i]))
        {
            wp->origin = x[start + i];
            break;
        }
    }
    double sw = 0.0, swx = 0.0, swx2 = 0.0;
    size_t cnt = 0;
    wp->pw[0] = wp->pwx[0] = wp->pwx2[0] = 0.0;
    wp->pc[0] = 0;
    for (size_t i = 0; i < count; i++)
    {
        double v = x[start + i];
        if (crs_valid(v))
        {
            double wi = w[start + i], wd = wi * (v - wp->origin);
            sw += wi;
            swx += wd;
            swx2 += wd * (v - wp->origin);
            cnt++;
        }
        wp->pw[i + 1] = sw;
        wp->pwx[i + 1] = swx;
        wp->pwx2[i + 1] = swx2;
        wp->pc[i + 1] = cnt;
    }
}

/* Number of values among the kept rows */
static size_t crs_count_direct(const double *x, size_t lo, size_t hi, const crs_excl *ex)
{
    size_t n = 0;
    CRS_FOR_KEPT(ex, lo, hi, p)
    n += crs_valid(x[p]);
    return n;
}

/* Neumaier sum of the kept values (times their weights) */
static double crs_sum_direct(const double *x, const double *w, size_t lo, size_t hi,
                             const crs_excl *ex)
{
    double sum = 0.0, correction = 0.0;
    CRS_FOR_KEPT(ex, lo, hi, p)
    {
        if (!crs_valid(x[p]))
            continue;
        double v = w ? w[p] * x[p] : x[p], next = sum + v;
        correction += fabs(sum) >= fabs(v) ? (sum - next) + v : (v - next) + sum;
        sum = next;
    }
    return sum + correction;
}

/* Neumaier sum of the kept rows' weights */
static double crs_weight_direct(const double *x, const double *w, size_t lo, size_t hi,
                                const crs_excl *ex)
{
    double sum = 0.0, correction = 0.0;
    CRS_FOR_KEPT(ex, lo, hi, p)
    {
        if (!crs_valid(x[p]))
            continue;
        double v = w[p], next = sum + v;
        correction += fabs(sum) >= fabs(v) ? (sum - next) + v : (v - next) + sum;
        sum = next;
    }
    return sum + correction;
}

/* Mean of the kept values: compensated sums, retried with power-of-two
 * scaling only when the unscaled sum overflows (as the default path) */
static double crs_mean_direct(const double *x, const double *w, size_t lo, size_t hi,
                              const crs_excl *ex)
{
    double sum = 0.0, correction = 0.0, largest = 0.0;
    size_t n = 0;
    CRS_FOR_KEPT(ex, lo, hi, p)
    {
        if (!crs_valid(x[p]))
            continue;
        double v = w ? w[p] * x[p] : x[p], next = sum + v;
        correction += fabs(sum) >= fabs(v) ? (sum - next) + v : (v - next) + sum;
        sum = next;
        largest = fmax(largest, fabs(x[p]));
        n++;
    }
    if (!n)
        return SV_missval;
    double W = w ? crs_weight_direct(x, w, lo, hi, ex) : (double)n;
    double total = sum + correction;
    if (isfinite(total))
        return total / W;

    int exponent;
    frexp(largest, &exponent);
    sum = correction = 0.0;
    CRS_FOR_KEPT(ex, lo, hi, p)
    {
        if (!crs_valid(x[p]))
            continue;
        double s = scalbn(x[p], -exponent);
        double v = w ? w[p] * s : s, next = sum + v;
        correction += fabs(sum) >= fabs(v) ? (sum - next) + v : (v - next) + sum;
        sum = next;
    }
    return scalbn((sum + correction) / W, exponent);
}

/* The variance's divisor applied to a sum of (weighted) squared deviations */
static double crs_variance_finish(long double ss, double n, double W, crangestat_wtype t)
{
    long double df, v;
    if (t == CRS_W_NONE)
    {
        df = (long double)n - 1;
        v = ss;
    }
    else if (t == CRS_W_AWEIGHT)
    {
        /* aweights are scaled to sum to n */
        df = (long double)n - 1;
        v = ss * ((long double)n / (long double)W);
    }
    else
    {
        df = (long double)W - 1;
        v = ss;
    }
    if (!(df > 0))
        return SV_missval;
    return (double)(v / df);
}

/* Two-pass variance of the kept values in long double, from the first kept
 * value as origin (crangestat_stable_window_variance with left-out rows and
 * weights) */
static double crs_variance_direct(const double *x, const double *w, size_t lo, size_t hi,
                                  const crs_excl *ex, crangestat_wtype t)
{
    size_t n = 0;
    long double origin = 0, sum = 0, W = 0;
    CRS_FOR_KEPT(ex, lo, hi, p)
    {
        if (!crs_valid(x[p]))
            continue;
        if (n == 0)
            origin = x[p];
        long double wi = w ? (long double)w[p] : 1;
        sum += wi * ((long double)x[p] - origin);
        W += wi;
        n++;
    }
    if (n == 0 || (t == CRS_W_NONE && n < 2))
        return SV_missval;
    long double mean = sum / W, ss = 0, correction = 0;
    CRS_FOR_KEPT(ex, lo, hi, p)
    {
        if (!crs_valid(x[p]))
            continue;
        long double wi = w ? (long double)w[p] : 1;
        long double d = ((long double)x[p] - origin) - mean;
        ss += wi * d * d;
        correction += wi * d;
    }
    return crs_variance_finish(ss - correction * correction / W, (double)n, (double)W, t);
}

/* count, sum, mean, sd, variance, missing and the hidden raw count of
 * source v over the kept rows of [lo, hi) */
static double crs_sum_stat(const crs_ctx *c, const crs_tables *tb, int v, stat_type type,
                           size_t gs, size_t lo, size_t hi, const crs_excl *ex, int o1)
{
    const crangestat_general_job *job = c->job;
    const double *x = job->source[v];
    const double *w = c->w;
    const crangestat_wtype t = job->wtype;
    const double eps = sqrt(DBL_EPSILON);

    if (!w)
    {
        /* Unweighted: the default path's prefix arithmetic, less the
         * left-out rows' terms */
        double sum = 0.0, sum2 = 0.0, exabs = 0.0, exsq = 0.0;
        size_t n;
        const prefix_arrays *pa = (o1 && c->needs_prefix[v]) ? &tb->prefix[v] : NULL;
        if (pa)
        {
            crangestat_query_prefix_sums(pa, gs, lo, hi, &sum, &sum2, &n);
            for (size_t j = 0; j < ex->k; j++)
            {
                double val = x[ex->pos[j]];
                if (crs_valid(val))
                {
                    val -= pa->origin;
                    sum -= val;
                    sum2 -= val * val;
                    n -= 1;
                    exabs += fabs(val);
                    exsq += val * val;
                }
            }
        }
        else
        {
            n = crs_count_direct(x, lo, hi, ex);
        }

        if (type == STAT_MISSING)
            return (double)(hi - lo - n);
        if (n == 0)
            return (type == STAT_COUNT || type == STAT_SUM || type == STAT_RAWCOUNT) ? 0.0
                                                                                      : SV_missval;
        if (type == STAT_COUNT || type == STAT_RAWCOUNT)
            return (double)n;
        if (!pa)
        {
            if (type == STAT_SUM)
                return crs_sum_direct(x, NULL, lo, hi, ex);
            if (type == STAT_MEAN)
                return crs_mean_direct(x, NULL, lo, hi, ex);
            double var = crs_variance_direct(x, NULL, lo, hi, ex, t);
            return type == STAT_SD && var < SV_missval ? sqrt(var) : var;
        }
        size_t a = lo - gs, b = hi - gs;
        if (type == STAT_SUM || type == STAT_MEAN)
        {
            double total = sum + (double)n * pa->origin;
            double scale = fabs(pa->prefix_sum[b]) + fabs(pa->prefix_sum[a]) +
                           fabs((double)n * pa->origin) + exabs;
            if (crangestat_unstable_total(total, scale, pa->prefix_sum2[a], pa->prefix_sum2[b],
                                         (double)pa->prefix_count[a], (double)pa->prefix_count[b]))
                return type == STAT_MEAN ? crs_mean_direct(x, NULL, lo, hi, ex)
                                         : crs_sum_direct(x, NULL, lo, hi, ex);
            return type == STAT_MEAN ? total / (double)n : total;
        }
        /* sd, variance */
        if (n < 2)
            return SV_missval;
        double mean = sum / (double)n;
        double ss = sum2 - sum * mean;
        double scale = fabs(pa->prefix_sum2[b]) + fabs(pa->prefix_sum2[a]) + fabs(sum * mean) + exsq;
        double var = ss / (double)(n - 1);
        if (!isfinite(var) || ss <= eps * scale)
            var = crs_variance_direct(x, NULL, lo, hi, ex, t);
        return type == STAT_SD && var < SV_missval ? sqrt(var) : var;
    }

    /* Weighted */
    const crs_wprefix *wp = (o1 && !c->negative && c->needs_prefix[v]) ? &tb->wprefix[v] : NULL;
    double W = 0.0, S1 = 0.0, S2 = 0.0, exW = 0.0, ex1 = 0.0, ex2 = 0.0;
    size_t n;
    size_t a = lo - gs, b = hi - gs;
    if (wp)
    {
        W = wp->pw[b] - wp->pw[a];
        S1 = wp->pwx[b] - wp->pwx[a];
        S2 = wp->pwx2[b] - wp->pwx2[a];
        n = wp->pc[b] - wp->pc[a];
        for (size_t j = 0; j < ex->k; j++)
        {
            size_t e = ex->pos[j];
            if (!crs_valid(x[e]))
                continue;
            double d = x[e] - wp->origin, wd = w[e] * d;
            W -= w[e];
            S1 -= wd;
            S2 -= wd * d;
            n -= 1;
            exW += w[e];
            ex1 += fabs(wd);
            ex2 += wd * d;
        }
        /* the weights cancel: sum them directly */
        if (n > 0 && !(W > eps * (wp->pw[b] + wp->pw[a] + exW)))
            wp = NULL;
    }
    else
    {
        n = crs_count_direct(x, lo, hi, ex);
    }

    if (type == STAT_MISSING)
        return (double)(hi - lo - n);
    if (type == STAT_RAWCOUNT)
        return (double)n;
    if (n == 0)
        return (type == STAT_COUNT || type == STAT_SUM) ? 0.0 : SV_missval;
    if (!wp)
        W = crs_weight_direct(x, w, lo, hi, ex);
    if (type == STAT_COUNT)
        return t == CRS_W_AWEIGHT ? (double)n : W;
    if (!wp)
    {
        if (type == STAT_SUM)
        {
            double total = crs_sum_direct(x, w, lo, hi, ex);
            return t == CRS_W_AWEIGHT ? total * (double)n / W : total;
        }
        if (type == STAT_MEAN)
            return crs_mean_direct(x, w, lo, hi, ex);
        double var = crs_variance_direct(x, w, lo, hi, ex, t);
        return type == STAT_SD && var < SV_missval ? sqrt(var) : var;
    }
    if (type == STAT_SUM || type == STAT_MEAN)
    {
        double total = S1 + W * wp->origin;
        double scale = fabs(wp->pwx[b]) + fabs(wp->pwx[a]) + fabs(W * wp->origin) + ex1;
        if (crangestat_unstable_total(total, scale, wp->pwx2[a], wp->pwx2[b],
                                     wp->pw[a], wp->pw[b]))
        {
            if (type == STAT_MEAN)
                return crs_mean_direct(x, w, lo, hi, ex);
            total = crs_sum_direct(x, w, lo, hi, ex);
        }
        if (type == STAT_MEAN)
            return total / W;
        return t == CRS_W_AWEIGHT ? total * (double)n / W : total;
    }
    /* sd, variance */
    double mean = S1 / W;
    double ss = S2 - S1 * mean;
    double scale = fabs(wp->pwx2[b]) + fabs(wp->pwx2[a]) + fabs(S1 * mean) + ex2;
    double var;
    if (!isfinite(ss) || ss <= eps * scale)
        var = crs_variance_direct(x, w, lo, hi, ex, t);
    else
        var = crs_variance_finish(ss, (double)n, W, t);
    return type == STAT_SD && var < SV_missval ? sqrt(var) : var;
}

/* ---------------------------------------------------------------------------
   Other statistics
   --------------------------------------------------------------------------- */

static double crs_minmax(const crs_ctx *c, const crs_tables *tb, int v, stat_type type,
                         size_t gs, size_t lo, size_t hi, const crs_excl *ex, int o1)
{
    const double *x = c->job->source[v];
    const int want_min = type == STAT_MIN;
    double best = want_min ? DBL_MAX : -DBL_MAX;
    int found = 0;
    if (o1 && c->needs_sparse[v] && tb->sparse_ok)
    {
        const sparse_table *st = &tb->sparse[v];
        for (size_t j = 0, a = lo; j <= ex->k; a = crs_seg_end(ex, j, hi) + 1, j++)
        {
            size_t b = crs_seg_end(ex, j, hi);
            if (a >= b)
                continue;
            if (want_min)
            {
                double r = crangestat_query_range_min(st, a - gs, b - gs);
                if (r < DBL_MAX - 1.0 && (!found || r < best))
                {
                    best = r;
                    found = 1;
                }
            }
            else
            {
                double r = crangestat_query_range_max(st, a - gs, b - gs);
                if (r > -DBL_MAX + 1.0 && (!found || r > best))
                {
                    best = r;
                    found = 1;
                }
            }
        }
        return found ? best : SV_missval;
    }
    CRS_FOR_KEPT(ex, lo, hi, p)
    {
        double val = x[p];
        if (!crs_valid(val))
            continue;
        if (!found || (want_min ? val < best : val > best))
            best = val;
        found = 1;
    }
    return found ? best : SV_missval;
}

static double crs_endpoint(const crs_ctx *c, int v, stat_type type, size_t lo, size_t hi,
                           const crs_excl *ex)
{
    const double *x = c->job->source[v];
    switch (type)
    {
    case STAT_FIRST:
        return ex->k && ex->pos[0] == lo ? SV_missval : x[lo];
    case STAT_LAST:
        return ex->k && ex->pos[ex->k - 1] == hi - 1 ? SV_missval : x[hi - 1];
    case STAT_FIRSTNM:
        CRS_FOR_KEPT(ex, lo, hi, p)
        {
            if (crs_valid(x[p]))
                return x[p];
        }
        return SV_missval;
    case STAT_LASTNM:
    {
        /* segments from the last one back */
        for (size_t j = ex->k + 1; j-- > 0;)
        {
            size_t a = j == 0 ? lo : (size_t)ex->pos[j - 1] + 1;
            size_t b = crs_seg_end(ex, j, hi);
            for (size_t p = b; p > a; p--)
                if (crs_valid(x[p - 1]))
                    return x[p - 1];
        }
        return SV_missval;
    }
    default:
        return SV_missval;
    }
}

static double crs_moment_ratio(const crs_ctx *c, int v, stat_type type, size_t lo, size_t hi,
                               const crs_excl *ex)
{
    const double *x = c->job->source[v];
    const double *w = c->w;
    size_t n = crs_count_direct(x, lo, hi, ex);
    if (n < 2)
        return SV_missval;
    double mean = crs_mean_direct(x, w, lo, hi, ex);
    double W = w ? crs_weight_direct(x, w, lo, hi, ex) : (double)n;
    double m2 = 0.0, m3 = 0.0;
    CRS_FOR_KEPT(ex, lo, hi, p)
    {
        if (!crs_valid(x[p]))
            continue;
        double d = x[p] - mean, d2 = d * d, wi = w ? w[p] : 1.0;
        m2 += wi * d2;
        m3 += type == STAT_SKEWNESS ? wi * d2 * d : wi * d2 * d2;
    }
    m2 /= W;
    m3 /= W;
    if (!(m2 > 0.0))
        return SV_missval;
    if (type == STAT_SKEWNESS)
    {
        double sd = sqrt(m2);
        return m3 / (sd * sd * sd);
    }
    return m3 / (m2 * m2);
}

/* Percentile pct of the n sorted pairs of a with total weight W. A total of
 * zero or less (iweights) is collapse's rescaled case, with the runs of
 * equal values already turned around when W < 0 (see ccollapse). */
static double crs_weighted_percentile(const crs_pair *a, size_t n, double W, int negative,
                                      int pct)
{
    if (negative && !(W > 0.0))
    {
        if (W == 0.0)
            return SV_missval;
        const double m = (double)n;
        double total = 0.0;
        for (size_t i = 0; i < n; i++)
            total += a[i].w * m / W;
        const double G = total * (double)pct / 100.0;
        double cumulative = 0.0;
        size_t i = 0;
        for (; i < n; i++)
        {
            cumulative += a[i].w * m / W;
            if (cumulative >= G - 1e-6)
                break;
        }
        if (i == n)
            i = n - 1;
        return fabs(cumulative - G) <= 1e-6 && i + 1 < n ? (a[i].x + a[i + 1].x) / 2.0 : a[i].x;
    }
    double P = W * (double)pct / 100.0;
    size_t i = 0;
    double cumulative = a[0].w, previous = 0.0;
    if (negative)
    {
        /* Retain the signed-weight extension; _pctile accepts only positive
         * weights, so its near-boundary rule does not define this case. */
        const double tolerance = 1e-12 * fabs(W);
        while (i + 1 < n && cumulative < P - tolerance)
            cumulative += a[++i].w;
        return fabs(cumulative - P) <= tolerance && i + 1 < n
                   ? (a[i].x + a[i + 1].x) / 2.0 : a[i].x;
    }
    /* _pctile compares both sides of the crossing with 1e-7 of the total.
     * If tiny weights put BOTH sides within tolerance, select the crossing
     * value; do not arbitrarily average one of the adjacent pairs. */
    while (i + 1 < n && cumulative < P)
    {
        previous = cumulative;
        cumulative += a[++i].w;
    }
    const double tolerance = 1e-7 * W;
    const int near = cumulative - P < tolerance, near_previous = P - previous < tolerance;
    if (i + 1 < n && (cumulative == P || (near && !near_previous)))
        return (a[i].x + a[i + 1].x) / 2.0;
    if (i && near_previous && !near)
        return (a[i - 1].x + a[i].x) / 2.0;
    return a[i].x;
}

static int crs_compare_values(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* Insert or erase one retained observation. Identical pairs are interchangeable.
 * For weights, keep exactly the ordering used by ctools_wpair_sort so addition
 * and the near-boundary tests still operate on the same sequence. */
static void crs_order_change(crs_order *sc, const double *w, size_t i, int add)
{
    const double x = sc->source[i];
    if (!crs_valid(x))
        return;
    size_t l = 0, r = sc->n;
    if (w)
    {
        crs_pair *a = sc->pairs, item = {x, w[i]};
        while (l < r)
        {
            size_t mid = l + (r - l) / 2;
            if (ctools_wpair_before(&a[mid], &item))
                l = mid + 1;
            else
                r = mid;
        }
        if (add)
        {
            memmove(a + l + 1, a + l, (sc->n - l) * sizeof(*a));
            a[l] = item;
        }
        else
            memmove(a + l, a + l + 1, (sc->n - l - 1) * sizeof(*a));
    }
    else
    {
        double *a = sc->values;
        l = crangestat_lower_bound(a, 0, sc->n, x);
        if (add)
        {
            memmove(a + l + 1, a + l, (sc->n - l) * sizeof(*a));
            a[l] = x;
        }
        else
            memmove(a + l, a + l + 1, (sc->n - l - 1) * sizeof(*a));
    }
    if (add)
        ++sc->n;
    else
        --sc->n;
}

static inline int crs_order_kept(size_t i, size_t row, int exclude_self, const uint32_t *cid)
{
    return cid ? cid[i] != cid[row] : !exclude_self || i != row;
}

/* Retain the intersection. The old and new rows can change membership
 * inside it only with excludeself. Remove departures before adding arrivals
 * so the workspace never exceeds the group size. */
static void crs_order_slide(crs_order *sc, const double *w, size_t lo, size_t hi,
                            size_t row, int exclude_self, const uint32_t *cid)
{
    /* A one-row slide replaces one value. Move only the span between
     * the two ranks, leaving the suffix in place. The outgoing value
     * is present, so the inclusive value interval is never empty. */
    if (!w && !cid && !exclude_self && lo == sc->lo + 1 && hi == sc->hi + 1)
    {
        double old = sc->source[sc->lo], incoming = sc->source[sc->hi];
        if (crs_valid(old) && crs_valid(incoming))
        {
            double *a = sc->values;
            size_t l, r;
            if (old < incoming)
            {
                crangestat_var_window(a, 0, sc->n, old, incoming, &l, &r);
                memmove(a + l, a + l + 1, (r - l - 1) * sizeof(*a));
                a[r - 1] = incoming;
            }
            else if (old > incoming)
            {
                crangestat_var_window(a, 0, sc->n, incoming, old, &l, &r);
                memmove(a + l + 1, a + l, (r - l - 1) * sizeof(*a));
                a[l] = incoming;
            }
            return;
        }
    }
    for (size_t i = sc->lo; i < lo; ++i)
        if (crs_order_kept(i, sc->row, exclude_self, cid))
            crs_order_change(sc, w, i, 0);
    for (size_t i = hi; i < sc->hi; ++i)
        if (crs_order_kept(i, sc->row, exclude_self, cid))
            crs_order_change(sc, w, i, 0);
    if (!cid && exclude_self)
    {
        size_t left = lo > sc->lo ? lo : sc->lo;
        size_t right = hi < sc->hi ? hi : sc->hi;
        if (row >= left && row < right)
            crs_order_change(sc, w, row, 0);
        if (sc->row >= left && sc->row < right)
            crs_order_change(sc, w, sc->row, 1);
    }
    for (size_t i = lo; i < sc->lo; ++i)
        if (crs_order_kept(i, row, exclude_self, cid))
            crs_order_change(sc, w, i, 1);
    for (size_t i = sc->hi; i < hi; ++i)
        if (crs_order_kept(i, row, exclude_self, cid))
            crs_order_change(sc, w, i, 1);
}

static void crs_order_prepare(crs_order *sc, const double *x, const double *w, size_t lo,
                              size_t hi, size_t row, int exclude_self, const uint32_t *cid,
                              const crs_excl *ex)
{
    if (sc->source == x && sc->row == row)
        return;

    /* Each change shifts part of the array. Cap that work at 16 edge
     * changes, enough for the 10 in benchmarks/crangestat.do's densepeers
     * (40,000 rows, one thread, about 0.015 s vs 0.033 s rebuilding).
     * For isolated unweighted windows use selection until a second nearby
     * query gives a reason to sort. */
    size_t left = lo > sc->lo ? lo - sc->lo : sc->lo - lo;
    size_t right = hi > sc->hi ? hi - sc->hi : sc->hi - hi;
    int nearby = sc->source == x && lo < sc->hi && sc->lo < hi &&
                 left + right <= 16 && (!cid || cid[row] == cid[sc->row]);
    if (nearby && sc->sorted)
        crs_order_slide(sc, w, lo, hi, row, exclude_self, cid);
    else
    {
        size_t n = 0;
        if (w)
        {
            /* For distant windows the exclusion list already identifies
             * the retained spans. Avoid looking up each row's class. */
            CRS_FOR_KEPT(ex, lo, hi, i)
            {
                if (crs_valid(x[i]))
                    sc->pairs[n++] = (crs_pair){x[i], w[i]};
            }
            ctools_wpair_sort(sc->pairs, sc->pairs + sc->capacity, n);
        }
        else
        {
            CRS_FOR_KEPT(ex, lo, hi, i)
            {
                if (crs_valid(x[i]))
                    sc->values[n++] = x[i];
            }
            /* Start a sort only if at least half the new span survives
             * the change. With 25-row groups and ties of 16, sorting
             * short-lived windows cost 5.2 ms vs 3.3 ms for selection
             * (benchmarks/crangestat.do groups, shortties, 1 thread). */
            sc->sorted = nearby && left + right <= (hi - lo) / 2;
            if (sc->sorted)
                qsort(sc->values, n, sizeof(double), crs_compare_values);
        }
        sc->n = n;
    }
    sc->source = x;
    sc->lo = lo;
    sc->hi = hi;
    sc->row = row;
    if (w)
    {
        const size_t n = sc->n;
        double W = 0.0;
        int negative = 0;
        for (size_t i = 0; i < n; i++)
        {
            W += sc->pairs[i].w;
            negative |= sc->pairs[i].w < 0;
        }
        if (negative && W < 0.0)
        {
            /* each run of equal values, ascending by weight, turned around */
            for (size_t a = 0; a < n;)
            {
                size_t b = a + 1;
                while (b < n && sc->pairs[b].x == sc->pairs[a].x)
                    b++;
                for (size_t i = a, j = b - 1; i < j; i++, j--)
                {
                    crs_pair t = sc->pairs[i];
                    sc->pairs[i] = sc->pairs[j];
                    sc->pairs[j] = t;
                }
                a = b;
            }
        }
        sc->total = W;
        sc->negative = negative;
        sc->sorted = !negative;
    }
}

static double crs_percentile(crs_order *sc, int pct)
{
    size_t n = sc->n;
    if (!n)
        return SV_missval;
    if (sc->pairs)
        return crs_weighted_percentile(sc->pairs, n, sc->total, sc->negative, pct);
    if (!sc->sorted)
        return crangestat_compute_percentile(sc->values, n, (double)pct);

    size_t np = n * (size_t)pct, k = np / 100;
    return np % 100 ? sc->values[k] : (sc->values[k - 1] + sc->values[k]) / 2.0;
}

static double crs_order_stat(stat_type type, const double *x, const double *w, size_t lo,
                             size_t hi, const crs_excl *ex, int exclude_self, const uint32_t *cid,
                             crs_order *sc)
{
    if (hi <= lo)
        return SV_missval;
    crs_order_prepare(sc, x, w, lo, hi, ex->row, exclude_self, cid, ex);
    if (type == STAT_IQR)
    {
        double p25 = crs_percentile(sc, 25);
        double p75 = crs_percentile(sc, 75);
        if (p25 >= SV_missval || p75 >= SV_missval)
            return SV_missval;
        return p75 - p25;
    }
    return crs_percentile(sc, crs_pct_of(type));
}

double crangestat_order_stat(stat_type type, const double *x, size_t lo, size_t hi,
                             size_t row, int exclude_self, crs_order *sc)
{
    crs_excl ex = {.row = row};
    if (exclude_self && row >= lo && row < hi)
    {
        ex.self = (perm_idx_t)row;
        ex.pos = &ex.self;
        ex.k = 1;
    }
    return crs_order_stat(type, x, NULL, lo, hi, &ex, exclude_self, NULL, sc);
}

static double crs_value(const crs_ctx *c, const crs_tables *tb, crs_order *sc,
                        const stat_spec *spec, size_t gs, size_t lo, size_t hi,
                        const crs_excl *ex, int o1)
{
    int v = spec->source_var_idx;
    stat_type type = spec->type;
    if (hi <= lo)
        return SV_missval;
    if (type == STAT_OBS)
        return (double)(hi - lo);
    if (crs_uses_sums(type))
        return crs_sum_stat(c, tb, v, type, gs, lo, hi, ex, o1);
    switch (type)
    {
    case STAT_MIN:
    case STAT_MAX:
        return crs_minmax(c, tb, v, type, gs, lo, hi, ex, o1);
    case STAT_FIRST:
    case STAT_LAST:
    case STAT_FIRSTNM:
    case STAT_LASTNM:
        return crs_endpoint(c, v, type, lo, hi, ex);
    case STAT_SKEWNESS:
    case STAT_KURTOSIS:
        return crs_moment_ratio(c, v, type, lo, hi, ex);
    default:
        return crs_order_stat(type, c->job->source[v], c->w, lo, hi, ex,
                              c->job->config->exclude_self, c->job->cid, sc);
    }
}

/* ---------------------------------------------------------------------------
   Rows
   --------------------------------------------------------------------------- */

static void crs_build_tables(const crs_ctx *c, crs_tables *tb, size_t g, size_t gs, size_t count)
{
    const crangestat_general_job *job = c->job;
    /* min/max scan narrow windows (crangestat_windows_wide) */
    tb->sparse_ok = c->wide && c->wide[g];
    for (size_t v = 0; v < job->nsource; v++)
    {
        if (c->needs_prefix[v])
        {
            if (!c->w)
            {
                tb->prefix[v].nobs = count;
                crangestat_build_prefix_arrays(job->source[v], gs, count, &tb->prefix[v]);
            }
            else if (!c->negative)
            {
                crs_build_wprefix(job->source[v], c->w, gs, count, &tb->wprefix[v]);
            }
        }
        if (c->needs_sparse[v] && tb->sparse_ok)
            crangestat_rebuild_sparse_table(&tb->sparse[v], job->source[v], gs, count,
                                            SV_missval);
    }
}

/* Processing positions [r0, r1) of the by-group whose rows with a key are
 * [gs, ge). Returns 1 when Break was pressed. */
static int crs_rows(const crs_ctx *c, const crs_tables *tb, crs_order *sc, size_t gs,
                    size_t ge, int o1, size_t r0, size_t r1)
{
    const crangestat_general_job *job = c->job;
    const crangestat_config *cfg = job->config;
    const double *key = job->key;
    sc->source = NULL;
    size_t prev = SIZE_MAX, prev_lo = gs, prev_hi = gs;
    uint32_t prev_blk = 0;
    for (size_t r = r0; r < r1; r++)
    {
        if (((r - r0) & 1023) == 1023 && ctools_cancel_requested())
            return 1;
        size_t i = c->sec ? (size_t)c->sec[r] : r;
        double key_val = key[i];
        if (key_val >= SV_missval)
            continue;

        size_t lo = prev_lo, hi = prev_hi;
        double low = cfg->var_bounds ? job->source[cfg->low_src][i]
                     : crangestat_interval_bound(key_val, cfg->interval_low, cfg->low_is_missing, 0);
        double high = cfg->var_bounds ? job->source[cfg->high_src][i]
                      : crangestat_interval_bound(key_val, cfg->interval_high, cfg->high_is_missing, 1);
        crangestat_window_near(key, gs, ge, low, high, &lo, &hi);

        /* A repeated window in this class also has the same exclusions. */
        uint32_t blk = c->sec ? c->blk[r] : 0;
        if (prev != SIZE_MAX && lo == prev_lo && hi == prev_hi &&
            (c->sec ? blk == prev_blk : !cfg->exclude_self))
        {
            for (size_t s = 0; s < job->nstats; s++)
                job->result[s][i] = job->result[s][prev];
            continue;
        }

        crs_excl ex;
        ex.row = i;
        ex.pos = NULL;
        ex.k = 0;
        if (c->sec)
        {
            /* the rows of this class in the by-group are a block of sec, in
             * ascending positions; those in the window are left out */
            size_t bs = c->blk_start[blk], be = c->blk_start[blk + 1];
            size_t c0 = crs_lower_pos(c->sec, bs, be, lo);
            size_t c1 = crs_lower_pos(c->sec, c0, be, hi);
            ex.pos = c->sec + c0;
            ex.k = c1 - c0;
        }
        else if (cfg->exclude_self && i >= lo && i < hi)
        {
            ex.self = (perm_idx_t)i;
            ex.pos = &ex.self;
            ex.k = 1;
        }

        for (size_t s = 0; s < job->nstats; s++)
            job->result[s][i] = crs_value(c, tb, sc, &job->specs[s], gs, lo, hi, &ex, o1);
        prev = i;
        prev_lo = lo;
        prev_hi = hi;
        prev_blk = blk;
    }
    return 0;
}

/* ---------------------------------------------------------------------------
   Entry point
   --------------------------------------------------------------------------- */

static void crs_free_tables(crs_tables *tb, size_t nsource)
{
    if (!tb)
        return;
    for (size_t v = 0; v < nsource; v++)
    {
        if (tb->prefix)
        {
            free(tb->prefix[v].prefix_sum);
            free(tb->prefix[v].prefix_sum2);
            free(tb->prefix[v].prefix_count);
        }
        if (tb->wprefix)
        {
            free(tb->wprefix[v].pw);
            free(tb->wprefix[v].pwx);
            free(tb->wprefix[v].pwx2);
            free(tb->wprefix[v].pc);
        }
        if (tb->sparse)
            crangestat_free_sparse_table(&tb->sparse[v]);
    }
    free(tb->prefix);
    free(tb->wprefix);
    free(tb->sparse);
    memset(tb, 0, sizeof(*tb));
}

/* Range structures for by-groups of up to max_group rows */
static int crs_alloc_tables(const crs_ctx *c, crs_tables *tb)
{
    size_t nsource = c->job->nsource, m = c->max_group;
    memset(tb, 0, sizeof(*tb));
    tb->prefix = (prefix_arrays *)calloc(nsource, sizeof(prefix_arrays));
    tb->wprefix = (crs_wprefix *)calloc(nsource, sizeof(crs_wprefix));
    tb->sparse = (sparse_table *)calloc(nsource, sizeof(sparse_table));
    if (!tb->prefix || !tb->wprefix || !tb->sparse)
        return 920;
    for (size_t v = 0; v < nsource; v++)
    {
        if (c->needs_prefix[v] && !c->w)
        {
            prefix_arrays *pa = &tb->prefix[v];
            pa->prefix_sum = (double *)malloc((m + 1) * sizeof(double));
            pa->prefix_sum2 = (double *)malloc((m + 1) * sizeof(double));
            pa->prefix_count = (size_t *)malloc((m + 1) * sizeof(size_t));
            pa->nobs = m;
            if (!pa->prefix_sum || !pa->prefix_sum2 || !pa->prefix_count)
                return 920;
        }
        if (c->needs_prefix[v] && c->w && !c->negative)
        {
            crs_wprefix *wp = &tb->wprefix[v];
            wp->pw = (double *)malloc((m + 1) * sizeof(double));
            wp->pwx = (double *)malloc((m + 1) * sizeof(double));
            wp->pwx2 = (double *)malloc((m + 1) * sizeof(double));
            wp->pc = (size_t *)malloc((m + 1) * sizeof(size_t));
            if (!wp->pw || !wp->pwx || !wp->pwx2 || !wp->pc)
                return 920;
        }
        if (c->needs_sparse[v] && crangestat_alloc_sparse_table(&tb->sparse[v], c->sparse_max) != 0)
            return 920;
    }
    return 0;
}

/* The rows of by-group g with a key are [start, end): missing keys sort last */
static size_t crs_group_end(const crangestat_general_job *job, size_t g)
{
    size_t start = job->groups[g].start, end = start + job->groups[g].count;
    while (end > start && job->key[end - 1] >= SV_missval)
        end--;
    return end;
}

int crangestat_compute_general(const crangestat_general_job *job)
{
    const size_t nsource = job->nsource;
    const size_t nobs = job->nobs;
    const crangestat_config *cfg = job->config;
    int rc = 0;
    crs_ctx c;
    memset(&c, 0, sizeof(c));
    c.job = job;

    /* A row without a usable weight joins no window: its values become
     * missing (the weights and the bounds stay as they are) */
    if (job->weight_src >= 0)
    {
        double *w = job->source[job->weight_src];
        c.w = w;
        int negative = 0, fractional = 0;
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(job->threads) reduction(|:negative, fractional) if (nobs > 100000)
        #endif
        for (size_t i = 0; i < nobs; i++)
        {
            double wi = w[i];
            if (crs_valid(wi) && wi != 0.0)
            {
                /* rows of the sample (with a key) are checked as collapse
                 * checks them */
                if (job->key[i] < SV_missval)
                {
                    negative |= wi < 0.0;
                    fractional |= wi != trunc(wi);
                }
                continue;
            }
            for (size_t v = 0; v < nsource; v++)
            {
                if ((int)v == job->weight_src ||
                    (cfg->var_bounds && ((int)v == cfg->low_src || (int)v == cfg->high_src)))
                    continue;
                job->source[v][i] = SV_missval;
            }
        }
        /* collapse's errors, noninteger fweights first */
        if (job->wtype == CRS_W_FWEIGHT && fractional)
        {
            SF_error("may not use noninteger frequency weights\n");
            return 401;
        }
        if (job->wtype != CRS_W_IWEIGHT && negative)
        {
            SF_error("negative weights encountered\n");
            return 402;
        }
        c.negative = negative;
    }

    c.needs_prefix = (unsigned char *)calloc(nsource ? nsource : 1, 1);
    c.needs_sparse = (unsigned char *)calloc(nsource ? nsource : 1, 1);
    c.needs_values = (unsigned char *)calloc(nsource ? nsource : 1, 1);
    if (!c.needs_prefix || !c.needs_sparse || !c.needs_values)
    {
        rc = 920;
        goto done;
    }
    for (size_t g = 0; g < job->ngroups; g++)
    {
        size_t count = crs_group_end(job, g) - job->groups[g].start;
        if (count > c.max_group)
            c.max_group = count;
    }
    /* One representative suffices for a whole group, including weighted
     * percentiles. Leave-one-out queries still depend on the current row. */
    const int whole = !job->cid && !cfg->exclude_self && !cfg->var_bounds &&
                      cfg->low_is_missing && cfg->high_is_missing;
    /* Prefix sums and sparse tables pay off from groups of 64 rows */
    int tables = c.max_group >= CRANGESTAT_PREFIX_SUM_THRESHOLD;
    for (size_t s = 0; s < job->nstats; s++)
    {
        int v = job->specs[s].source_var_idx;
        stat_type type = job->specs[s].type;
        if (crs_uses_sums(type) && tables)
            c.needs_prefix[v] = 1, c.any_prefix = 1;
        else if ((type == STAT_MIN || type == STAT_MAX) && tables && !whole)
            c.needs_sparse[v] = 1, c.any_sparse = 1;
        else if (type == STAT_IQR || crs_pct_of(type))
            c.needs_values[v] = 1, c.any_values = 1;
    }

    /* min/max: sparse tables only for the groups whose windows are wide
     * enough to pay for them, sized for the largest of those */
    if (c.any_sparse)
    {
        c.wide = (unsigned char *)calloc(job->ngroups ? job->ngroups : 1, 1);
        if (!c.wide)
        {
            rc = 920;
            goto done;
        }
        for (size_t g = 0; g < job->ngroups; g++)
        {
            size_t gs = job->groups[g].start, ge = crs_group_end(job, g);
            c.wide[g] = (unsigned char)crangestat_windows_wide(
                job->key, gs, ge, cfg, cfg->var_bounds ? job->source[cfg->low_src] : NULL,
                cfg->var_bounds ? job->source[cfg->high_src] : NULL);
            if (c.wide[g] && ge - gs > c.sparse_max)
                c.sparse_max = ge - gs;
        }
        if (!c.sparse_max)
        {
            for (size_t v = 0; v < nsource; v++)
                c.needs_sparse[v] = 0;
            c.any_sparse = 0;
        }
    }

    if (job->cid && (rc = crs_build_order(&c, job->nclasses)) != 0)
        goto done;

    {
        size_t ngroups = job->ngroups;
        size_t avg = ngroups ? nobs / ngroups : 0;
        /* threads take whole groups unless a group is a large share of
         * the rows (as in crangestat_main) */
        int cross = ngroups >= CRANGESTAT_PARALLEL_GROUPS_MIN &&
                    (avg < CRANGESTAT_SMALL_GROUP_THRESHOLD ||
                     c.max_group < CRANGESTAT_PARALLEL_THRESHOLD ||
                     c.max_group * 4 * (size_t)(job->threads > 0 ? job->threads : 1) <= nobs);
        size_t scratch_bytes = c.any_values ? c.max_group * (c.w ? 2 * sizeof(crs_pair)
                                                                 : sizeof(double))
                                            : 0;
        size_t table_bytes = 0;
        if (tables)
        {
            for (size_t v = 0; v < nsource; v++)
            {
                if (c.needs_prefix[v])
                    table_bytes += (c.max_group + 1) * 4 * sizeof(double);
                if (c.needs_sparse[v])
                    table_bytes += crangestat_sparse_bytes(c.sparse_max);
            }
        }
        int threads = ctools_workspace_threads(job->threads, cross ? ngroups : c.max_group,
                                               scratch_bytes + (cross ? table_bytes : 0));
        if (threads < 1 || (whole && !cross))
            threads = 1;
        int ntables = cross ? threads : 1;

        crs_order *scratch = (crs_order *)calloc((size_t)threads, sizeof(crs_order));
        crs_tables *tb = (crs_tables *)calloc((size_t)ntables, sizeof(crs_tables));
        if (!scratch || !tb)
        {
            free(scratch);
            free(tb);
            rc = 920;
            goto done;
        }
        for (int t = 0; t < threads && !rc; t++)
        {
            scratch[t].capacity = c.max_group;
            if (c.any_values && !c.w)
            {
                scratch[t].values = (double *)malloc((c.max_group ? c.max_group : 1) * sizeof(double));
                if (!scratch[t].values)
                    rc = 920;
            }
            if (c.any_values && c.w)
            {
                scratch[t].pairs =
                    (crs_pair *)malloc((c.max_group ? 2 * c.max_group : 1) * sizeof(crs_pair));
                if (!scratch[t].pairs)
                    rc = 920;
            }
        }
        for (int t = 0; t < ntables && !rc && tables; t++)
            rc = crs_alloc_tables(&c, &tb[t]);

        atomic_int stop = 0;
        if (!rc && cross)
        {
            #ifdef _OPENMP
            size_t batch = crs_group_batch(c.max_group);
            #pragma omp parallel for schedule(dynamic, batch) num_threads(threads)
            #endif
            for (size_t g = 0; g < ngroups; g++)
            {
                if (atomic_load_explicit(&stop, memory_order_relaxed))
                    continue;
                #ifdef _OPENMP
                int tid = omp_get_thread_num();
                #else
                int tid = 0;
                #endif
                size_t gs = job->groups[g].start;
                size_t ge = crs_group_end(job, g);
                if (ge == gs)
                    continue;
                int o1 = tables && ge - gs >= CRANGESTAT_PREFIX_SUM_THRESHOLD;
                if (o1)
                    crs_build_tables(&c, &tb[tid], g, gs, ge - gs);
                if (crs_rows(&c, &tb[tid], &scratch[tid], gs, ge, o1, gs,
                             gs + job->groups[g].count) ||
                    ((g & 255) == 0 && ctools_cancel_requested()))
                    atomic_store_explicit(&stop, 1, memory_order_relaxed);
            }
        }
        else if (!rc)
        {
            for (size_t g = 0; g < ngroups && !atomic_load(&stop); g++)
            {
                size_t gs = job->groups[g].start;
                size_t ge = crs_group_end(job, g);
                if (ge == gs)
                    continue;
                int o1 = tables && ge - gs >= CRANGESTAT_PREFIX_SUM_THRESHOLD;
                if (o1)
                    crs_build_tables(&c, &tb[0], g, gs, ge - gs);
                size_t r0 = gs, r1 = gs + job->groups[g].count;
                /* Reuse stays local to crs_rows. Keep a whole group in
                 * one chunk so even a large sample is sorted only once. */
                size_t chunk = whole ? r1 - r0 : CRS_CHUNK;
                size_t nchunks = (r1 - r0 + chunk - 1) / chunk;
                #ifdef _OPENMP
                #pragma omp parallel for schedule(dynamic, 1) num_threads(threads) if (r1 - r0 > CRANGESTAT_PARALLEL_THRESHOLD)
                #endif
                for (size_t k = 0; k < nchunks; k++)
                {
                    if (atomic_load_explicit(&stop, memory_order_relaxed))
                        continue;
                    #ifdef _OPENMP
                    int tid = omp_get_thread_num();
                    #else
                    int tid = 0;
                    #endif
                    size_t a = r0 + k * chunk;
                    size_t b = a + chunk < r1 ? a + chunk : r1;
                    if (crs_rows(&c, &tb[0], &scratch[tid], gs, ge, o1, a, b))
                        atomic_store_explicit(&stop, 1, memory_order_relaxed);
                }
                if (ctools_cancel_requested())
                    atomic_store(&stop, 1);
            }
        }
        if (!rc && atomic_load(&stop))
            rc = 1;

        for (int t = 0; t < threads; t++)
        {
            free(scratch[t].values);
            free(scratch[t].pairs);
        }
        free(scratch);
        for (int t = 0; t < ntables; t++)
            crs_free_tables(&tb[t], nsource);
        free(tb);
    }

done:
    free(c.needs_prefix);
    free(c.needs_sparse);
    free(c.needs_values);
    free(c.wide);
    free(c.sec);
    free(c.blk);
    free(c.blk_start);
    return rc;
}
