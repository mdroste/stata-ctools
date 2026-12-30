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
 * Large groups can keep one thread busy while the others wait, so the
 * general path shares them across threads. Unweighted: order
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
#include "ctools_sort_weighted.h"

typedef ctools_wpair cc_pair;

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

/* ===========================================================================
   Selection by bins
   ===========================================================================

   Quickselect mispredicts about every second comparison, 9 to 22 ns for each
   value of a group. Counting the values in equal bins between the least and
   the greatest has no such branch: the bin is a nondecreasing function of
   the value (a subtraction, a product and a truncation), so the bin that
   holds a wanted rank is known from the counts, and only the values of those
   bins are collected and looked at. The result is the exact order statistic.
   One thread, ns per value for one and for five percentiles: groups of 200
   values 2.3 and 4.2 (quickselect 10.1 and 21.7), of 10,000 values 1.5 and
   1.6 (9.0 and 17.8). Data so skewed that a wanted bin keeps most of the
   values are cut again (large groups) or left to quickselect (small ones). */

enum
{
    CC_BINS_LEAST = 32,
    CC_BINS_MOST = 1024,
    CC_BINS_SMALL = 24,    /* fewer values are sorted by insertion */
    CC_BINS_AGAIN = 256,   /* a bin of more values is cut into bins again */
    CC_BINS_DEPTH = 3
};

static void cc_insertion_sort(double *a, size_t n)
{
    for (size_t i = 1; i < n; i++)
    {
        const double v = a[i];
        size_t j = i;
        for (; j > 0 && a[j - 1] > v; j--)
            a[j] = a[j - 1];
        a[j] = v;
    }
}

/* out[r] = the order statistic ranks[r] (ascending, distinct) of the n values
 * in a. a and tmp, of n places each, are both used up. */
static void cc_rank_values(double *a, size_t n, double *tmp, const size_t *ranks, size_t nranks,
                           double *out, int depth)
{
    if (!nranks)
        return;
    if (n <= CC_BINS_SMALL)
    {
        cc_insertion_sort(a, n);
        for (size_t r = 0; r < nranks; r++)
            out[r] = a[ranks[r]];
        return;
    }
    double lo = a[0], hi = a[0];
    int ascending = 1;
    for (size_t i = 1; i < n; i++)
    {
        lo = a[i] < lo ? a[i] : lo;
        hi = a[i] > hi ? a[i] : hi;
        ascending &= a[i - 1] <= a[i];
    }
    if (ascending)
    {
        for (size_t r = 0; r < nranks; r++)
            out[r] = a[ranks[r]];
        return;
    }
    size_t bins = CC_BINS_LEAST;
    while (bins < CC_BINS_MOST && bins * 8 < n)
        bins *= 2;
    const double range = hi - lo, scale = (double)bins * (1.0 - 1e-12) / range;
    if (depth >= CC_BINS_DEPTH || !(range < HUGE_VAL) || !(scale < HUGE_VAL))
    {
        ctools_multiselect_double(a, 0, n, ranks, nranks);
        for (size_t r = 0; r < nranks; r++)
            out[r] = a[ranks[r]];
        return;
    }
    uint32_t count[CC_BINS_MOST], place[CC_BINS_MOST], step[CC_BINS_MOST];
    memset(count, 0, bins * sizeof(*count));
    memset(step, 0, bins * sizeof(*step));
    for (size_t i = 0; i < n; i++)
        count[(uint32_t)((a[i] - lo) * scale)]++;

    /* The bin of each rank, and where the values of these bins go; those of
     * the others all go to the place after the last, over each other */
    uint32_t of[2 * 99], below[2 * 99];
    size_t before = 0, r = 0, kept = 0;
    for (size_t b = 0; b < bins && r < nranks; b++)
    {
        const size_t after = before + count[b];
        if (ranks[r] < after)
        {
            step[b] = 1;
            place[b] = (uint32_t)kept;
            kept += count[b];
            for (; r < nranks && ranks[r] < after; r++)
            {
                of[r] = (uint32_t)b;
                below[r] = (uint32_t)before;
            }
        }
        before = after;
    }
    for (size_t b = 0; b < bins; b++)
        if (!step[b])
            place[b] = (uint32_t)kept;
    for (size_t i = 0; i < n; i++)
    {
        const uint32_t b = (uint32_t)((a[i] - lo) * scale);
        tmp[place[b]] = a[i];
        place[b] += step[b];
    }
    for (r = 0; r < nranks;)
    {
        const uint32_t b = of[r];
        const size_t m = count[b], first = r;
        double *values = tmp + (place[b] - m);
        size_t local[2 * 99];
        for (; r < nranks && of[r] == b; r++)
            local[r - first] = ranks[r] - below[r];
        if (m <= CC_BINS_SMALL)
            cc_insertion_sort(values, m);
        else if (m <= CC_BINS_AGAIN || (2 * m > n && n < 1000))
            ctools_multiselect_double(values, 0, m, local, r - first);
        else
        {
            cc_rank_values(values, m, a, local, r - first, out + first, depth + 1);
            continue;
        }
        for (size_t q = first; q < r; q++)
            out[q] = values[local[q - first]];
    }
}

/* Unweighted percentiles of the n values in a; a and tmp, of n places each,
 * are used up */
static void cc_percentiles(double *a, size_t n, double *tmp, cc_quantile_source *qs)
{
    size_t ranks[2 * 99], nranks = 0;
    double value[2 * 99];
    for (int k = 0; k < qs->npct; k++)
    {
        double P = (double)n * (double)qs->pct[k] / 100.0;
        size_t i = (size_t)floor(P);
        if (P == (double)i && i > 0 && (nranks == 0 || ranks[nranks - 1] != i - 1))
            ranks[nranks++] = i - 1;
        if (i < n && (nranks == 0 || ranks[nranks - 1] != i))
            ranks[nranks++] = i;
    }
    int bins = n < UINT32_MAX;
    if (bins)
        cc_rank_values(a, n, tmp, ranks, nranks, value, 0);
    else
    {
        ctools_multiselect_double(a, 0, n, ranks, nranks);
        for (size_t r = 0; r < nranks; r++)
            value[r] = a[ranks[r]];
    }
    size_t at = 0;
    for (int k = 0; k < qs->npct; k++)
    {
        double P = (double)n * (double)qs->pct[k] / 100.0;
        size_t i = (size_t)floor(P), want = i < n ? i : n - 1;
        while (at + 1 < nranks && ranks[at] < want)
            at++;
        if (i < n && P == (double)i && i > 0)
            qs->value[k] = (value[at - 1] + value[at]) / 2.0;
        else
            qs->value[k] = value[at];
    }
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

/* Weighted percentiles of the n pairs in a, sorted by ctools_wpair_sort' order */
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

/* Both buffers have room for n pairs. Return the one holding the result.
 * Distribute by value first, then sort within bins. The bin number is
 * nondecreasing in x, so even ties at bin boundaries stay together. The
 * stable scatter and stable (x, w) sort give exactly the same sequence of
 * weights for the running total as one full merge sort. */
static cc_pair *cc_sort_pairs(cc_pair *a, cc_pair *tmp, size_t n)
{
    /* Aim for four pairs per bin, keeping small groups on the shared sort.
     * At 200 observations per group, the weighted quartiles in
     * benchmarks/ccollapse.do took 4.2 ms per million rows versus 5.6 ms. */
    if (n < 4 * CC_BINS_LEAST)
    {
        ctools_wpair_sort(a, tmp, n);
        return a;
    }
    double lo = a[0].x, hi = lo;
    for (size_t i = 1; i < n; i++)
    {
        lo = a[i].x < lo ? a[i].x : lo;
        hi = a[i].x > hi ? a[i].x : hi;
    }
    size_t bins = CC_BINS_LEAST;
    while (bins < CC_BINS_MOST && bins * 4 < n)
        bins *= 2;
    /* Leave space above the largest index for rounding at the upper end. */
    const double range = hi - lo;
    const double scale = range > 0.0 ? (double)(bins - 1) / range : 0.0;
    if (!(scale > 0.0 && isfinite(scale)))
    {
        ctools_wpair_sort(a, tmp, n);
        return a;
    }
    uint32_t pos[CC_BINS_MOST];
    memset(pos, 0, bins * sizeof(*pos));
    for (size_t i = 0; i < n; i++)
        pos[(uint32_t)((a[i].x - lo) * scale)]++;
    uint32_t sum = 0;
    for (size_t b = 0; b < bins; b++)
    {
        uint32_t count = pos[b];
        pos[b] = sum;
        sum += count;
    }
    for (size_t i = 0; i < n; i++)
        tmp[pos[(uint32_t)((a[i].x - lo) * scale)]++] = a[i];
    /* After the scatter pos[b] is the exclusive end of bin b. */
    size_t start = 0;
    for (size_t b = 0; b < bins; b++)
    {
        if (pos[b] - start > 1)
            ctools_wpair_sort(tmp + start, a + start, pos[b] - start);
        start = pos[b];
    }
    return tmp;
}

static void cc_weighted_percentiles(cc_pair *a, cc_pair *tmp, size_t n, cc_quantile_source *qs)
{
    cc_weighted_percentiles_sorted(cc_sort_pairs(a, tmp, n), n, qs);
}

/* ===========================================================================
   Large weighted groups: a parallel stable sort
   ===========================================================================

   A stable sort's result is fixed by its order, so the sorted pairs, and
   with them the running totals and the percentiles, are those of
   ctools_wpair_sort on one thread. Each thread sorts a share; runs are then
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
        if (j > 0 && !ctools_wpair_before(&R[j - 1], &L[i]))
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
        dst[out++] = ctools_wpair_before(&R[r], &L[l]) ? R[r++] : L[l++];
    while (l < nl)
        dst[out++] = L[l++];
    while (r < nr)
        dst[out++] = R[r++];
}

/* Sort a[0, n) as ctools_wpair_sort does, with team threads; tmp holds n pairs.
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
    {
        const size_t lo = bounds[t], len = bounds[t + 1] - lo;
        cc_pair *sorted = cc_sort_pairs(a + lo, tmp + lo, len);
        if (sorted != a + lo)
            memcpy(a + lo, sorted, len * sizeof(*a));
    }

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

/* One source in one group, on the calling thread. buffer holds twice the
 * group's values, or its pairs when weighted: the second half, half places
 * away, is scratch. */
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
            cc_percentiles(values, n, values + half, qs);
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
/* Sorting pairs pays for parallel work earlier than unweighted selection.
 * At 200,000 rows the pooled quartiles in benchmarks/ccollapse.do took
 * about 2.3 ms with parallel sorting versus 14 ms with a serial merge sort. */
#define CC_LARGE_WEIGHTED_GROUP ((size_t)1 << 17)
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
    ctools_multiselect_double(sample, 0, ns, sample_rank, distinct);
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
        ctools_multiselect_double(inside, inside_start[k], inside_start[k + 1], local, r - first);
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

/* The percentiles that the targets of one source ask for */
static void cc_source_percentiles(const cc_stream_spec *spec, size_t source, cc_quantile_source *qs)
{
    qs->source = source;
    qs->npct = 0;
    for (size_t t = 0; t < spec->ntargets; t++)
    {
        if ((size_t)spec->targets[t].source != source)
            continue;
        if (spec->targets[t].stat == CC_STAT_PCTILE)
            cc_pct_add(qs, spec->targets[t].pct);
        else if (spec->targets[t].stat == CC_STAT_IQR)
        {
            cc_pct_add(qs, 25);
            cc_pct_add(qs, 75);
        }
    }
}

/*
    The percentiles and iqr of one source in the groups of one part
    (ccollapse_stream.c), on the calling thread: the part's nonmissing values
    are gathered by group into a buffer that fits a core's cache, in the
    order of the observations, and each group's are selected from there.
    rows: the part's rows. Groups map to values as in cc_part_source().
*/
stata_retcode cc_part_quantiles(const cc_stream_spec *spec, const cc_parts_view *view, size_t part,
                                size_t source, size_t groups, size_t at, const uint32_t *to,
                                size_t rows, double *const *values)
{
    cc_quantile_source qs;
    cc_source_percentiles(spec, source, &qs);
    if (!qs.npct)
        return STATA_OK;
    cc_job job;
    memset(&job, 0, sizeof(job));
    job.targets = spec->targets;
    job.ntargets = spec->ntargets;
    job.values = (double **)(uintptr_t)values;
    const double missval = SV_missval;
    const double *x = view->val[source], *w = view->w;
    const uint32_t *code = view->code;
    const size_t each = w ? 2 * sizeof(cc_pair) : 2 * sizeof(double);
    uint32_t *starts = calloc(groups + 2, sizeof(*starts));
    void *buffer = malloc((rows ? rows : 1) * each);
    if (!starts || !buffer)
    {
        free(starts);
        free(buffer);
        return STATA_ERR_MEMORY;
    }
    /* starts[g + 1] is the next place of group g while the values move in,
     * and the start of group g + 1 afterwards */
    uint32_t *next = starts + 1;
    /* A single group starts at zero regardless of how many values are
     * missing. Gathering it already counts its nonmissing values. */
    if (groups > 1)
    {
        for (size_t c = 0; c < view->nchunks; c++)
        {
            const uint16_t *off = view->off + c * (view->np + 1);
            const size_t base = c * view->chunk;
            for (size_t i = base + off[part], hi = base + off[part + 1]; i < hi; i++)
                next[code[i] + 1] += x[i] < missval;
        }
        for (size_t g = 0; g < groups; g++)
            next[g + 1] += next[g];
    }
    double *plain = buffer;
    cc_pair *pairs = buffer;
    for (size_t c = 0; c < view->nchunks; c++)
    {
        const uint16_t *off = view->off + c * (view->np + 1);
        for (size_t i = c * view->chunk + off[part], hi = c * view->chunk + off[part + 1]; i < hi; i++)
        {
            const double v = x[i];
            if (!(v < missval))
                continue;
            const uint32_t place = next[groups == 1 ? 0 : code[i]]++;
            if (w)
            {
                pairs[place].x = v;
                pairs[place].w = w[i];
            }
            else
                plain[place] = v;
        }
    }
    for (size_t g = 0; g < groups; g++)
    {
        const size_t lo = starts[g], n = starts[g + 1] - lo;
        if (to && to[g] == CC_NONE)
            continue; /* a cell without rows */
        if (n && w)
            cc_weighted_percentiles(pairs + lo, pairs + rows + lo, n, &qs);
        else if (n)
            cc_percentiles(plain + lo, n, plain + rows + lo, &qs);
        cc_assign(&job, &qs, to ? to[g] : at + g, n, missval);
    }
    free(starts);
    free(buffer);
    return STATA_OK;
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
                    void *buffer = malloc(2 * nobs * sizeof(double));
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

    const size_t per_value = w ? 2 * sizeof(cc_pair) : 2 * sizeof(double);
    int failure = STATA_OK;

    /* Large groups first, each with every thread: unweighted values by
     * sampled selection, weighted ones by a parallel sort */
    const int large = job->threads > 1;
    /* When there are enough groups, sort them concurrently instead of
     * synchronizing the whole team for every medium-sized group. */
    const size_t large_min = w && ngroups < (size_t)job->threads
                                 ? CC_LARGE_WEIGHTED_GROUP
                                 : CC_LARGE_GROUP;
    size_t largest = 0;
    for (size_t g = 0; g < ngroups && failure == STATA_OK; g++)
    {
        size_t rows = starts[g + 1] - starts[g];
        if (!large || rows < large_min)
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
            if (large && starts[g + 1] - starts[g] >= large_min)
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
