/*
 * ccollapse_quantile.c
 *
 * Percentiles (p1 ... p99, median) and the interquartile range.
 *
 * The unweighted definition agrees with summarize, detail and _pctile.
 * With the nonmissing values in ascending order, W their total
 * weight (their number when unweighted) and P = W p / 100, percentile p is
 * the first value whose cumulative weight exceeds P, or the mean of that
 * value and the next one when a cumulative weight equals P. Weighted
 * near-boundary rules follow collapse (see below). iqr is p75 - p25.
 *
 * Groups are independent: threads take groups, gather a group's nonmissing
 * values into a buffer of their own and select from it. Unweighted values
 * need no sort, only the order statistics the percentiles ask for
 * (quickselect, narrowed from one requested rank to the next). Weighted
 * values are sorted with their weights, equal values by weight as collapse
 * orders them (the order sets the running total when weights are negative
 * or too small to change it).
 *
 * A group of a million rows or more would keep one thread busy while the
 * others wait, so it is worked on with all of them. Unweighted: order
 * statistics of a sample of the group bracket each requested percentile
 * between two values, one parallel pass counts the values in and between
 * the brackets (their total is the number of values, which fixes the
 * ranks), a second collects the few inside, and the order statistics are
 * selected from those. The result is the exact order statistic; a bracket
 * that misses its rank (a sample that happens to misrepresent the group)
 * sends the group to the ordinary path. Weighted: the pairs are sorted by a
 * parallel stable merge sort, which orders them exactly as the one-thread
 * sort does.
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "ccollapse_internal.h"
#include "ctools_cancel.h"
#include "ctools_config.h"
#include "ctools_select.h"

typedef struct
{
    double x, w;
} cc_pair;

/* The percentile targets of one source */
typedef struct
{
    size_t source;
    int pct[99];      /* distinct percentiles, ascending */
    int npct;
    double value[99]; /* scratch: the value of pct[k] in the current group */
} cc_quantile_source;

static int cc_pct_slot(const cc_quantile_source *qs, int pct)
{
    for (int k = 0; k < qs->npct; k++)
        if (qs->pct[k] == pct)
            return k;
    return -1;
}

static void cc_pct_add(cc_quantile_source *qs, int pct)
{
    int k = 0;
    while (k < qs->npct && qs->pct[k] < pct)
        k++;
    if (k < qs->npct && qs->pct[k] == pct)
        return;
    memmove(&qs->pct[k + 1], &qs->pct[k], (size_t)(qs->npct - k) * sizeof(qs->pct[0]));
    qs->pct[k] = pct;
    qs->npct++;
}

/* Put the order statistics of a[lo, hi) at ranks[0 .. nranks) (ascending,
 * distinct, within [lo, hi)) in place, with smaller values before and larger
 * values after each of them */
static void cc_multiselect(double *a, size_t lo, size_t hi, const size_t *ranks, size_t nranks)
{
    while (nranks > 0 && hi - lo > 1)
    {
        size_t mid = nranks / 2, k = ranks[mid];
        ctools_quickselect_double(a + lo, hi - lo, k - lo);
        /* recurse into the side with fewer ranks, continue with the other */
        size_t nleft = mid, nright = nranks - mid - 1;
        if (nleft <= nright)
        {
            cc_multiselect(a, lo, k, ranks, nleft);
            lo = k + 1;
            ranks += mid + 1;
            nranks = nright;
        }
        else
        {
            cc_multiselect(a, k + 1, hi, ranks + mid + 1, nright);
            hi = k;
            nranks = nleft;
        }
    }
}

/* Unweighted percentiles of the n values in a (reordered) */
static void cc_percentiles(double *a, size_t n, cc_quantile_source *qs)
{
    size_t ranks[2 * 99];
    size_t nranks = 0;
    for (int k = 0; k < qs->npct; k++)
    {
        double P = (double)n * (double)qs->pct[k] / 100.0;
        size_t i = (size_t)floor(P);
        if (P == (double)i && i > 0 && (nranks == 0 || ranks[nranks - 1] != i - 1))
            ranks[nranks++] = i - 1;
        if (i < n && (nranks == 0 || ranks[nranks - 1] != i))
            ranks[nranks++] = i;
    }
    cc_multiselect(a, 0, n, ranks, nranks);
    for (int k = 0; k < qs->npct; k++)
    {
        double P = (double)n * (double)qs->pct[k] / 100.0;
        size_t i = (size_t)floor(P);
        if (i >= n)
            qs->value[k] = a[n - 1];
        else if (P == (double)i && i > 0)
            qs->value[k] = (a[i - 1] + a[i]) / 2.0;
        else
            qs->value[k] = a[i];
    }
}

/* collapse's order of the pairs: by value, and equal values by weight */
static inline int cc_pair_before(const cc_pair *a, const cc_pair *b)
{
    return a->x < b->x || (a->x == b->x && a->w < b->w);
}

/* Stable merge sort of pairs by value, then weight, from sorted runs of
 * width `width` in a; tmp holds n pairs */
static void cc_merge_runs(cc_pair *a, cc_pair *tmp, size_t n, size_t width)
{
    cc_pair *src = a, *dst = tmp;
    for (; width < n; width *= 2)
    {
        for (size_t lo = 0; lo < n; lo += 2 * width)
        {
            size_t mid = lo + width < n ? lo + width : n;
            size_t hi = lo + 2 * width < n ? lo + 2 * width : n;
            size_t l = lo, r = mid, out = lo;
            while (l < mid && r < hi)
                dst[out++] = cc_pair_before(&src[r], &src[l]) ? src[r++] : src[l++];
            while (l < mid)
                dst[out++] = src[l++];
            while (r < hi)
                dst[out++] = src[r++];
        }
        cc_pair *swap = src;
        src = dst;
        dst = swap;
    }
    if (src != a)
        memcpy(a, src, n * sizeof(*a));
}

/* Stable merge sort of pairs by value, then weight; tmp holds n pairs.
 * Blocks small enough for a core's cache are sorted to the end first, so
 * only the merges of whole blocks pass through memory. (Every stable sort by
 * this order gives the same sequence.) */
static void cc_sort_pairs(cc_pair *a, cc_pair *tmp, size_t n)
{
    enum { CC_RUN = 16, CC_CACHE_BLOCK = 16384 };
    for (size_t lo = 0; lo < n; lo += CC_RUN)
    {
        size_t hi = lo + CC_RUN < n ? lo + CC_RUN : n;
        for (size_t i = lo + 1; i < hi; i++)
        {
            cc_pair key = a[i];
            size_t j = i;
            while (j > lo && cc_pair_before(&key, &a[j - 1]))
            {
                a[j] = a[j - 1];
                j--;
            }
            a[j] = key;
        }
    }
    if (n <= CC_CACHE_BLOCK)
    {
        cc_merge_runs(a, tmp, n, CC_RUN);
        return;
    }
    for (size_t lo = 0; lo < n; lo += CC_CACHE_BLOCK)
    {
        size_t len = lo + CC_CACHE_BLOCK < n ? CC_CACHE_BLOCK : n - lo;
        cc_merge_runs(a + lo, tmp + lo, len, CC_RUN);
    }
    cc_merge_runs(a, tmp, n, CC_CACHE_BLOCK);
}

/*
    Weighted percentiles of the n pairs in a (sorted here). The running
    total reaches P = W p / 100 at the first pair whose cumulative weight is
    P or more. When it equals P, the percentile is the mean of that value and
    the next. Weights too small to change the total can leave it at P over
    several pairs; collapse then averages the last of them with the next
    when every weight is positive, and the first of them when a weight is
    negative (iweights).

    A total of zero or less (iweights only) is collapse's rescaled case:
    W = 0 gives missing (w * n / W is missing in Stata), and with W negative
    each weight becomes w * n / W, as in collapse's ado implementation
    (collapse_16's remakew), which turns the running total around. Equal
    values are then taken in the order of their rescaled weights (by
    descending weight), percentile p is the first value whose rescaled
    running total reaches G = (rescaled total) p / 100 to within 1e-6, and
    the mean of it and the next value when that total is within 1e-6 of G.
    This reproduced collapse in every such cell probed (32,000 cells, exact
    and inexact weights). W is the total in ascending order.
*/
static void cc_weighted_percentiles_rescaled(cc_pair *a, size_t n, double W,
                                             cc_quantile_source *qs)
{
    const double missval = SV_missval;
    if (W == 0.0)
    {
        for (int k = 0; k < qs->npct; k++)
            qs->value[k] = missval;
        return;
    }
    if (W < 0.0)
    {
        /* each run of equal values, ascending by weight, turned around */
        for (size_t lo = 0; lo < n;)
        {
            size_t hi = lo + 1;
            while (hi < n && a[hi].x == a[lo].x)
                hi++;
            for (size_t i = lo, j = hi - 1; i < j; i++, j--)
            {
                cc_pair t = a[i];
                a[i] = a[j];
                a[j] = t;
            }
            lo = hi;
        }
    }
    const double m = (double)n;
    double total = 0.0;
    for (size_t i = 0; i < n; i++)
        total += a[i].w * m / W;
    for (int k = 0; k < qs->npct; k++)
    {
        const double G = total * (double)qs->pct[k] / 100.0;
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
        qs->value[k] = fabs(cumulative - G) <= 1e-6 && i + 1 < n ? (a[i].x + a[i + 1].x) / 2.0
                                                                 : a[i].x;
    }
}

/* Weighted percentiles of the n pairs in a, sorted by cc_sort_pairs' order */
static void cc_weighted_percentiles_sorted(cc_pair *a, size_t n, cc_quantile_source *qs)
{
    double W = 0.0;
    int negative = 0;
    for (size_t i = 0; i < n; i++)
    {
        W += a[i].w;
        negative |= a[i].w < 0;
    }
    if (negative && !(W > 0.0))
    {
        cc_weighted_percentiles_rescaled(a, n, W, qs);
        return;
    }
    size_t i = 0;
    double cumulative = a[0].w, previous = 0.0;
    for (int k = 0; k < qs->npct; k++)
    {
        double P = W * (double)qs->pct[k] / 100.0;
        while (i + 1 < n && cumulative < P)
        {
            previous = cumulative;
            cumulative += a[++i].w;
        }
        if (cumulative == P && !negative)
            while (i + 1 < n && cumulative + a[i + 1].w == P)
            {
                previous = cumulative;
                cumulative += a[++i].w;
            }
        if (cumulative == P && i + 1 < n)
            qs->value[k] = (a[i].x + a[i + 1].x) / 2.0;
        else if (!negative && i && P > previous && P - previous <= 1e-6)
            /* collapse's positive-weight rule is asymmetric: only a target
             * just ABOVE a cumulative total uses the preceding pair. The
             * tolerance is absolute in the original weights, not W-relative
             * (_pctile) or normalized to the group size (gstats winsor). */
            qs->value[k] = (a[i - 1].x + a[i].x) / 2.0;
        else
            qs->value[k] = a[i].x;
    }
}

static void cc_weighted_percentiles(cc_pair *a, cc_pair *tmp, size_t n, cc_quantile_source *qs)
{
    cc_sort_pairs(a, tmp, n);
    cc_weighted_percentiles_sorted(a, n, qs);
}

/* ===========================================================================
   Large weighted groups: a parallel stable sort
   ===========================================================================

   A stable sort's result is fixed by its order, so the sorted pairs, and
   with them the running totals and the percentiles, are those of
   cc_sort_pairs on one thread. Each thread sorts a share; runs are then
   merged pairwise, every merge cut into pieces at merge-path splits. */

/* The number of pairs of L among the first k of the stable merge of L and R
 * (L first among equals) */
static size_t cc_merge_split(const cc_pair *L, size_t nl, const cc_pair *R, size_t nr, size_t k)
{
    size_t lo = k > nr ? k - nr : 0, hi = k < nl ? k : nl;
    while (lo < hi)
    {
        size_t i = lo + (hi - lo) / 2, j = k - i;
        /* L[i] goes before R[j - 1]: the first k hold more of L */
        if (j > 0 && !cc_pair_before(&R[j - 1], &L[i]))
            lo = i + 1;
        else
            hi = i;
    }
    return lo;
}

static void cc_merge_pairs(const cc_pair *L, size_t nl, const cc_pair *R, size_t nr, cc_pair *dst)
{
    size_t l = 0, r = 0, out = 0;
    while (l < nl && r < nr)
        dst[out++] = cc_pair_before(&R[r], &L[l]) ? R[r++] : L[l++];
    while (l < nl)
        dst[out++] = L[l++];
    while (r < nr)
        dst[out++] = R[r++];
}

/* Sort a[0, n) as cc_sort_pairs does, with team threads; tmp holds n pairs.
 * Returns 0 when memory ran out (a is then unchanged in content). */
static int cc_sort_pairs_parallel(cc_pair *a, cc_pair *tmp, size_t n, int team)
{
    size_t *bounds = malloc(((size_t)team + 1) * sizeof(*bounds));
    if (!bounds)
        return 0;
    for (int t = 0; t <= team; t++)
        bounds[t] = n * (size_t)t / (size_t)team;

    #pragma omp parallel for schedule(static, 1) num_threads(team)
    for (int t = 0; t < team; t++)
        cc_sort_pairs(a + bounds[t], tmp + bounds[t], bounds[t + 1] - bounds[t]);

    cc_pair *src = a, *dst = tmp;
    size_t nruns = (size_t)team;
    while (nruns > 1)
    {
        const size_t npairs = nruns / 2;
        const size_t pieces = (size_t)team / npairs > 1 ? (size_t)team / npairs : 1;
        const long items = (long)(npairs * pieces);
        #pragma omp parallel for schedule(static, 1) num_threads(team)
        for (long item = 0; item < items; item++)
        {
            size_t p = (size_t)item / pieces, q = (size_t)item % pieces;
            size_t l0 = bounds[2 * p], m0 = bounds[2 * p + 1], r1 = bounds[2 * p + 2];
            const cc_pair *L = src + l0, *R = src + m0;
            size_t nl = m0 - l0, nr = r1 - m0, len = nl + nr;
            size_t k0 = len * q / pieces, k1 = len * (q + 1) / pieces;
            size_t i0 = cc_merge_split(L, nl, R, nr, k0), i1 = cc_merge_split(L, nl, R, nr, k1);
            cc_merge_pairs(L + i0, i1 - i0, R + (k0 - i0), (k1 - i1) - (k0 - i0), dst + l0 + k0);
        }
        /* an odd last run moves over as it is */
        if (nruns & 1)
            memcpy(dst + bounds[nruns - 1], src + bounds[nruns - 1],
                   (n - bounds[nruns - 1]) * sizeof(*dst));
        for (size_t r = 0; r < (nruns + 1) / 2; r++)
            bounds[r] = bounds[2 * r];
        nruns = (nruns + 1) / 2;
        bounds[nruns] = n;
        cc_pair *swap = src;
        src = dst;
        dst = swap;
    }
    if (src != a)
    {
        #pragma omp parallel for schedule(static) num_threads(team)
        for (int t = 0; t < team; t++)
        {
            size_t from = n * (size_t)t / (size_t)team, to = n * (size_t)(t + 1) / (size_t)team;
            memcpy(a + from, src + from, (to - from) * sizeof(*a));
        }
    }
    free(bounds);
    return 1;
}

static void cc_assign(const cc_job *job, const cc_quantile_source *qs, size_t g, size_t n,
                      double missval);

/*
    Weighted percentiles of the large group at positions [lo, hi), with team
    threads: the nonmissing pairs are gathered in parallel (in row order) and
    sorted in parallel. buffer holds 2 (hi - lo) pairs.
*/
static int cc_weighted_large(const cc_job *job, cc_quantile_source *qs, size_t g, cc_pair *buffer,
                             int team, double missval)
{
    const cc_groups *groups = job->groups;
    const perm_idx_t *perm = groups->perm;
    const double *w = job->weight;
    const double *x = job->data->vars[job->nby + qs->source].data.dbl;
    const size_t lo = groups->starts[g], hi = groups->starts[g + 1], len = hi - lo;
    size_t *count = calloc((size_t)team + 1, sizeof(*count));
    if (!count)
        return 0;

    #pragma omp parallel for schedule(static, 1) num_threads(team)
    for (int t = 0; t < team; t++)
    {
        size_t from = lo + len * (size_t)t / (size_t)team, to = lo + len * (size_t)(t + 1) / (size_t)team;
        size_t c = 0;
        for (size_t p = from; p < to; p++)
            c += x[perm ? perm[p] : p] < missval;
        count[t + 1] = c;
    }
    for (int t = 0; t < team; t++)
        count[t + 1] += count[t];
    const size_t n = count[team];

    #pragma omp parallel for schedule(static, 1) num_threads(team)
    for (int t = 0; t < team; t++)
    {
        size_t from = lo + len * (size_t)t / (size_t)team, to = lo + len * (size_t)(t + 1) / (size_t)team;
        cc_pair *out = buffer + count[t];
        for (size_t p = from; p < to; p++)
        {
            size_t row = perm ? perm[p] : p;
            double v = x[row];
            if (v < missval)
            {
                out->x = v;
                out->w = w[row];
                out++;
            }
        }
    }
    free(count);
    if (n)
    {
        if (!cc_sort_pairs_parallel(buffer, buffer + len, n, team))
            return 0;
        cc_weighted_percentiles_sorted(buffer, n, qs);
    }
    cc_assign(job, qs, g, n, missval);
    return 1;
}

/* The targets of qs in group g, from qs->value; n nonmissing values */
static void cc_assign(const cc_job *job, const cc_quantile_source *qs, size_t g, size_t n,
                      double missval)
{
    for (size_t t = 0; t < job->ntargets; t++)
    {
        const cc_target *target = &job->targets[t];
        if ((size_t)target->source != qs->source)
            continue;
        if (target->stat == CC_STAT_PCTILE)
            job->values[t][g] = n ? qs->value[cc_pct_slot(qs, target->pct)] : missval;
        else if (target->stat == CC_STAT_IQR)
        {
            /* a missing quartile (rescaled iweights) makes the range missing */
            double hi = qs->value[cc_pct_slot(qs, 75)], lo = qs->value[cc_pct_slot(qs, 25)];
            job->values[t][g] =
                n && hi < missval && lo < missval ? cc_storable(hi - lo, missval) : missval;
        }
    }
}

/* One source in one group, on the calling thread. buffer holds the group's
 * values, or twice its pairs when weighted: the second half, half pairs
 * away, is the sorter's scratch. */
static void cc_group_quantiles(const cc_job *job, cc_quantile_source *qs, size_t g,
                               void *buffer, size_t half, double missval)
{
    const cc_groups *groups = job->groups;
    const perm_idx_t *perm = groups->perm;
    const double *w = job->weight;
    const double *x = job->data->vars[job->nby + qs->source].data.dbl;
    size_t lo = groups->starts[g], hi = groups->starts[g + 1], n = 0;
    if (!w)
    {
        double *values = buffer;
        if (perm)
        {
            for (size_t p = lo; p < hi; p++)
            {
                double v = x[perm[p]];
                if (v < missval)
                    values[n++] = v;
            }
        }
        else
        {
            for (size_t p = lo; p < hi; p++)
            {
                double v = x[p];
                if (v < missval)
                    values[n++] = v;
            }
        }
        if (n)
            cc_percentiles(values, n, qs);
    }
    else
    {
        cc_pair *pairs = buffer;
        for (size_t p = lo; p < hi; p++)
        {
            size_t row = perm ? perm[p] : p;
            double v = x[row];
            if (v < missval)
            {
                pairs[n].x = v;
                pairs[n].w = w[row];
                n++;
            }
        }
        if (n)
            cc_weighted_percentiles(pairs, pairs + half, n, qs);
    }
    cc_assign(job, qs, g, n, missval);
}

/* ===========================================================================
   Large groups: selection with every thread
   =========================================================================== */

#define CC_LARGE_GROUP ((size_t)1 << 20)
#define CC_SAMPLE_SIZE ((size_t)1 << 16)

/* Up to this many intervals the region is found by counting comparisons */
#define CC_COUNTED_INTERVALS 8

/* The region of v among nint ascending, disjoint intervals [a[k], b[k]]:
 * 2k + 1 inside interval k, 2k in the gap below it, 2 nint above them all.
 * Because b[k - 1] < a[k] <= b[k], the region is the number of a[k] <= v
 * plus the number of b[k] < v: counted without branches for a few
 * intervals (a binary search mispredicts on about every value), found by
 * binary search for many. */
static inline size_t cc_region(double v, const double *a, const double *b, size_t nint)
{
    if (nint <= CC_COUNTED_INTERVALS)
    {
        size_t r = 0;
        for (size_t k = 0; k < nint; k++)
            r += (size_t)(a[k] <= v) + (size_t)(b[k] < v);
        return r;
    }
    size_t lo = 0, hi = nint;
    while (lo < hi)
    {
        size_t mid = lo + (hi - lo) / 2;
        if (v > b[mid])
            lo = mid + 1;
        else
            hi = mid;
    }
    return lo < nint && v >= a[lo] ? 2 * lo + 1 : 2 * lo;
}

/* The passes of the sampled selection over team shares of positions
 * [lo, lo + len) */
typedef struct
{
    const double *x;
    const perm_idx_t *perm;
    size_t lo, len;
    int team;
    double missval;
    const double *a, *b;
    size_t nint;
    size_t *counts; /* [team][nregions] */
    size_t nregions;
    double *inside;
} cc_shares;

static void cc_share_range(const cc_shares *s, int t, size_t *from, size_t *to)
{
    *from = s->lo + s->len * (size_t)t / (size_t)s->team;
    *to = s->lo + s->len * (size_t)(t + 1) / (size_t)s->team;
}

/* Share t counts its values by region */
static void cc_share_count(const cc_shares *s, int t)
{
    size_t from, to;
    cc_share_range(s, t, &from, &to);
    size_t *mine = s->counts + (size_t)t * s->nregions;
    const double *x = s->x, *a = s->a, *b = s->b;
    const double missval = s->missval;
    const size_t nint = s->nint;
    if (s->perm)
    {
        for (size_t p = from; p < to; p++)
        {
            double v = x[s->perm[p]];
            if (v < missval)
                mine[cc_region(v, a, b, nint)]++;
        }
    }
    else
    {
        for (size_t p = from; p < to; p++)
        {
            double v = x[p];
            if (v < missval)
                mine[cc_region(v, a, b, nint)]++;
        }
    }
}

/* Share t writes its values inside the intervals from its offsets */
static void cc_share_collect(const cc_shares *s, int t)
{
    size_t from, to;
    cc_share_range(s, t, &from, &to);
    size_t *mine = s->counts + (size_t)t * s->nregions;
    const double *x = s->x, *a = s->a, *b = s->b;
    const double missval = s->missval;
    const size_t nint = s->nint;
    double *inside = s->inside;
    for (size_t p = from; p < to; p++)
    {
        double v = x[s->perm ? s->perm[p] : p];
        if (v < missval)
        {
            size_t region = cc_region(v, a, b, nint);
            if (region & 1)
                inside[mine[region]++] = v;
        }
    }
}

/*
    Unweighted percentiles of the large group at positions [lo, hi), with
    team shares: run by a parallel region of team threads, or, with tasks,
    as tasks of the enclosing team. Returns 1 with qs->value set and *n_out
    the number of nonmissing values, 0 when the group must take the ordinary
    path, -1 when memory ran out.
*/
static int cc_percentiles_sampled(const double *x, const perm_idx_t *perm, size_t lo, size_t hi,
                                  double missval, cc_quantile_source *qs, int team, int tasks,
                                  size_t *n_out)
{
    enum { CC_MAX_RANKS = 2 * 99 };
    size_t ranks[CC_MAX_RANKS], nranks = 0;
    double rank_value[CC_MAX_RANKS];
    double a[CC_MAX_RANKS], b[CC_MAX_RANKS];
    size_t of_interval[CC_MAX_RANKS];
    size_t below_interval[CC_MAX_RANKS], inside_start[CC_MAX_RANKS + 1];
    size_t sample_rank[2 * CC_MAX_RANKS];
    const size_t len = hi - lo;
    const size_t nregions = 2 * CC_MAX_RANKS + 1;
    double *sample = NULL, *inside = NULL;
    size_t *counts = NULL;
    int result = 0;
    *n_out = 0;

    sample = malloc(CC_SAMPLE_SIZE * sizeof(*sample));
    counts = calloc((size_t)team * nregions, sizeof(*counts));
    if (!sample || !counts)
    {
        result = -1;
        goto done;
    }
    /* Evenly spaced rows: representative of ordered and of shuffled data */
    size_t stride = len / CC_SAMPLE_SIZE, ns = 0;
    for (size_t j = 0; j < CC_SAMPLE_SIZE; j++)
    {
        size_t p = lo + j * stride + stride / 2;
        double v = x[perm ? perm[p] : p];
        if (v < missval)
            sample[ns++] = v;
    }
    if (ns < CC_SAMPLE_SIZE / 2)
        goto done;

    /* A bracket of sample values around each percentile, four standard
     * errors of its place in the sample wide (it holds both ranks a
     * percentile can need); overlapping brackets become one interval. Only
     * the sample's order statistics at the bracket ends are needed, so they
     * are selected rather than the sample sorted. */
    const size_t margin = 2 * (size_t)sqrt((double)ns) + 16;
    size_t nsr = 0;
    for (int k = 0; k < qs->npct; k++)
    {
        size_t at = (size_t)((double)qs->pct[k] / 100.0 * (double)ns);
        if (at > margin)
            sample_rank[nsr++] = at - margin;
        if (at + margin < ns)
            sample_rank[nsr++] = at + margin;
    }
    /* the ranks of neighbouring percentiles interleave: sort, drop repeats */
    for (size_t i = 1; i < nsr; i++)
    {
        size_t key = sample_rank[i], j = i;
        while (j > 0 && sample_rank[j - 1] > key)
        {
            sample_rank[j] = sample_rank[j - 1];
            j--;
        }
        sample_rank[j] = key;
    }
    size_t distinct = 0;
    for (size_t i = 0; i < nsr; i++)
        if (distinct == 0 || sample_rank[distinct - 1] != sample_rank[i])
            sample_rank[distinct++] = sample_rank[i];
    cc_multiselect(sample, 0, ns, sample_rank, distinct);
    size_t nint = 0;
    for (int k = 0; k < qs->npct; k++)
    {
        size_t at = (size_t)((double)qs->pct[k] / 100.0 * (double)ns);
        double below = at > margin ? sample[at - margin] : -HUGE_VAL;
        double above = at + margin < ns ? sample[at + margin] : HUGE_VAL;
        if (nint && below <= b[nint - 1])
        {
            if (above > b[nint - 1])
                b[nint - 1] = above;
        }
        else
        {
            a[nint] = below;
            b[nint] = above;
            nint++;
        }
    }

    /* Pass 1: every share of the rows counts its values by region */
    cc_shares pass = {x, perm, lo, len, team, missval, a, b, nint, counts, nregions, NULL};
    if (tasks)
    {
        #pragma omp taskloop grainsize(1)
        for (int t = 0; t < team; t++)
            cc_share_count(&pass, t);
    }
    else
    {
        #pragma omp parallel for schedule(static, 1) num_threads(team)
        for (int t = 0; t < team; t++)
            cc_share_count(&pass, t);
    }
    /* The values below each interval, the values inside it, and where each
     * share writes its part of them */
    size_t running = 0, kept = 0;
    for (size_t region = 0; region < 2 * nint + 1; region++)
    {
        size_t total = 0;
        for (int t = 0; t < team; t++)
        {
            size_t count = counts[(size_t)t * nregions + region];
            if (region & 1)
                counts[(size_t)t * nregions + region] = kept + total;
            total += count;
        }
        if (region & 1)
        {
            below_interval[region / 2] = running;
            inside_start[region / 2] = kept;
            kept += total;
        }
        running += total;
    }
    inside_start[nint] = kept;

    /* Every value fell in a region: their total is the number of values */
    const size_t n = running;
    *n_out = n;
    if (n < CC_LARGE_GROUP / 2)
        goto done;
    for (int k = 0; k < qs->npct; k++)
    {
        double P = (double)n * (double)qs->pct[k] / 100.0;
        size_t i = (size_t)floor(P);
        if (P == (double)i && i > 0 && (nranks == 0 || ranks[nranks - 1] != i - 1))
            ranks[nranks++] = i - 1;
        if (i < n && (nranks == 0 || ranks[nranks - 1] != i))
            ranks[nranks++] = i;
    }
    /* the interval that holds each rank (both ascending) */
    for (size_t r = 0, k = 0; r < nranks; r++)
    {
        while (k < nint && ranks[r] >= below_interval[k] + (inside_start[k + 1] - inside_start[k]))
            k++;
        if (k == nint || ranks[r] < below_interval[k])
            goto done; /* the bracket missed its rank */
        of_interval[r] = k;
    }
    inside = malloc((kept ? kept : 1) * sizeof(*inside));
    if (!inside)
    {
        result = -1;
        goto done;
    }
    /* Pass 2: collect the values inside the intervals */
    pass.inside = inside;
    if (tasks)
    {
        #pragma omp taskloop grainsize(1)
        for (int t = 0; t < team; t++)
            cc_share_collect(&pass, t);
    }
    else
    {
        #pragma omp parallel for schedule(static, 1) num_threads(team)
        for (int t = 0; t < team; t++)
            cc_share_collect(&pass, t);
    }
    for (size_t r = 0; r < nranks;)
    {
        size_t k = of_interval[r], first = r, local[CC_MAX_RANKS];
        while (r < nranks && of_interval[r] == k)
        {
            local[r - first] = inside_start[k] + (ranks[r] - below_interval[k]);
            r++;
        }
        cc_multiselect(inside, inside_start[k], inside_start[k + 1], local, r - first);
        for (size_t q = first; q < r; q++)
            rank_value[q] = inside[local[q - first]];
    }
    for (int k = 0; k < qs->npct; k++)
    {
        double P = (double)n * (double)qs->pct[k] / 100.0;
        size_t i = (size_t)floor(P);
        size_t want = i < n ? i : n - 1, at = 0;
        while (at + 1 < nranks && ranks[at] < want)
            at++;
        if (i < n && P == (double)i && i > 0)
            qs->value[k] = (rank_value[at - 1] + rank_value[at]) / 2.0;
        else
            qs->value[k] = rank_value[at];
    }
    result = 1;

done:
    free(sample);
    free(counts);
    free(inside);
    return result;
}

/* ===========================================================================
   Entry points
   =========================================================================== */

/* The sources that have percentile targets, with their percentiles; *nqs of
 * them, in an array of nsources (NULL when memory ran out) */
static cc_quantile_source *cc_quantile_sources(const cc_job *job, size_t *nqs)
{
    cc_quantile_source *proto = calloc(job->nsources ? job->nsources : 1, sizeof(*proto));
    if (!proto)
        return NULL;
    size_t count = 0;
    for (size_t s = 0; s < job->nsources; s++)
    {
        cc_quantile_source *qs = &proto[count];
        qs->source = s;
        qs->npct = 0;
        for (size_t t = 0; t < job->ntargets; t++)
        {
            const cc_target *target = &job->targets[t];
            if ((size_t)target->source != s)
                continue;
            if (target->stat == CC_STAT_PCTILE)
                cc_pct_add(qs, target->pct);
            else if (target->stat == CC_STAT_IQR)
            {
                cc_pct_add(qs, 25);
                cc_pct_add(qs, 75);
            }
        }
        if (qs->npct)
            count++;
    }
    *nqs = count;
    return proto;
}

stata_retcode cc_compute_overlapped(const cc_job *job, int *done)
{
    const cc_groups *groups = job->groups;
    const double missval = SV_missval;
    *done = 0;
    /* one large unweighted group, and threads that the sources leave idle */
    if (groups->ngroups != 1 || !groups->contiguous || !groups->starts || job->weight ||
        job->threads <= 1 || groups->nobs < CC_LARGE_GROUP ||
        (size_t)job->threads <= job->nsources)
        return STATA_OK;
    size_t nqs = 0;
    cc_quantile_source *proto = cc_quantile_sources(job, &nqs);
    if (!proto)
        return STATA_ERR_MEMORY;
    if (nqs == 0)
    {
        free(proto);
        return STATA_OK;
    }
    *done = 1;

    int failure = STATA_OK;
    const size_t nobs = groups->nobs;
    #pragma omp parallel num_threads(job->threads)
    #pragma omp single
    {
        /* the percentile tasks first: their passes are the work the idle
         * threads take while the sources' sums run */
        for (size_t q = 0; q < nqs; q++)
        {
            #pragma omp task firstprivate(q)
            {
                cc_quantile_source *qs = &proto[q];
                const double *x = job->data->vars[job->nby + qs->source].data.dbl;
                size_t n = 0;
                int rc = ctools_cancel_requested()
                             ? -2
                             : cc_percentiles_sampled(x, NULL, 0, nobs, missval, qs, job->threads,
                                                      1, &n);
                if (rc > 0)
                    cc_assign(job, qs, 0, n, missval);
                else if (rc == 0)
                {
                    void *buffer = malloc(nobs * sizeof(double));
                    if (buffer)
                    {
                        cc_group_quantiles(job, qs, 0, buffer, nobs, missval);
                        free(buffer);
                    }
                    else
                        rc = -1;
                }
                if (rc < 0)
                {
                    #pragma omp atomic write
                    failure = rc == -2 ? (int)STATA_ERR_CANCELLED : (int)STATA_ERR_MEMORY;
                }
            }
        }
        for (size_t s = 0; s < job->nsources; s++)
        {
            #pragma omp task firstprivate(s)
            {
                stata_retcode rc = ctools_cancel_requested() ? STATA_ERR_CANCELLED
                                                             : cc_compute_source(job, s);
                if (rc != STATA_OK)
                {
                    #pragma omp atomic write
                    failure = (int)rc;
                }
            }
        }
    }
    free(proto);
    return (stata_retcode)failure;
}

stata_retcode cc_compute_quantiles(const cc_job *job)
{
    const cc_groups *groups = job->groups;
    const size_t ngroups = groups->ngroups;
    const size_t *starts = groups->starts;
    const perm_idx_t *perm = groups->perm;
    const double *w = job->weight;
    const double missval = SV_missval;

    size_t nq = 0;
    for (size_t t = 0; t < job->ntargets; t++)
        nq += cc_stat_is_quantile(job->targets[t].stat);
    if (!nq)
        return STATA_OK;
    if (!starts || (!perm && !groups->contiguous))
        return STATA_ERR_INVALID_INPUT;

    size_t nqs = 0;
    cc_quantile_source *proto = cc_quantile_sources(job, &nqs);
    if (!proto)
        return STATA_ERR_MEMORY;

    const size_t per_value = w ? 2 * sizeof(cc_pair) : sizeof(double);
    int failure = STATA_OK;

    /* Large groups first, each with every thread: unweighted values by
     * sampled selection, weighted ones by a parallel sort */
    const int large = job->threads > 1;
    size_t largest = 0;
    for (size_t g = 0; g < ngroups && failure == STATA_OK; g++)
    {
        size_t rows = starts[g + 1] - starts[g];
        if (!large || rows < CC_LARGE_GROUP)
        {
            if (rows > largest)
                largest = rows;
            continue;
        }
        if (ctools_cancel_requested())
        {
            failure = (int)STATA_ERR_CANCELLED;
            break;
        }
        void *buffer = NULL;
        for (size_t q = 0; q < nqs && failure == STATA_OK; q++)
        {
            cc_quantile_source *qs = &proto[q];
            if (w)
            {
                if (!buffer)
                    buffer = malloc(rows * per_value);
                if (!buffer || !cc_weighted_large(job, qs, g, buffer, job->threads, missval))
                    failure = (int)STATA_ERR_MEMORY;
                continue;
            }
            const double *x = job->data->vars[job->nby + qs->source].data.dbl;
            size_t n = 0;
            int done = cc_percentiles_sampled(x, perm, starts[g], starts[g + 1], missval, qs,
                                              job->threads, 0, &n);
            if (done > 0)
                cc_assign(job, qs, g, n, missval);
            else if (done < 0)
                failure = (int)STATA_ERR_MEMORY;
            else
            {
                if (!buffer)
                    buffer = malloc(rows * per_value);
                if (!buffer)
                    failure = (int)STATA_ERR_MEMORY;
                else
                    cc_group_quantiles(job, qs, g, buffer, rows, missval);
            }
        }
        free(buffer);
    }
    if (failure != STATA_OK)
    {
        free(proto);
        return (stata_retcode)failure;
    }

    if (largest == 0)
        largest = 1;
    if (largest > SIZE_MAX / per_value)
    {
        free(proto);
        return STATA_ERR_MEMORY;
    }
    int team = ctools_workspace_threads(job->threads, ngroups, largest * per_value);
    size_t chunk = ngroups / ((size_t)team * 16);
    if (chunk < 1)
        chunk = 1;
    if (chunk > 256)
        chunk = 256;

    #pragma omp parallel num_threads(team) if (team > 1)
    {
        /* each thread: its own value buffer and its own copy of the lists */
        void *buffer = malloc(largest * per_value);
        cc_quantile_source *mine = malloc((nqs ? nqs : 1) * sizeof(*mine));
        if (!buffer || !mine)
        {
            #pragma omp atomic write
            failure = (int)STATA_ERR_MEMORY;
        }
        else
            memcpy(mine, proto, nqs * sizeof(*mine));

        #pragma omp for schedule(dynamic, chunk)
        for (size_t g = 0; g < ngroups; g++)
        {
            int seen;
            #pragma omp atomic read
            seen = failure;
            if (seen != STATA_OK)
                continue;
            if (large && starts[g + 1] - starts[g] >= CC_LARGE_GROUP)
                continue; /* done above */
            if ((g & 1023) == 0 && ctools_cancel_requested())
            {
                #pragma omp atomic write
                failure = (int)STATA_ERR_CANCELLED;
                continue;
            }
            for (size_t q = 0; q < nqs; q++)
                cc_group_quantiles(job, &mine[q], g, buffer, largest, missval);
        }
        free(buffer);
        free(mine);
    }
    free(proto);
    return (stata_retcode)failure;
}
