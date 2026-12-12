#include "crangestat_internal.h"

/* Central sums for complete pairs. Keep the means relative to the first
 * pair so a large level does not swallow the small updates to either mean. */
typedef struct
{
    size_t n;
    double x0, y0, mx, my, xx, yy, xy;
} pair_moments;

/* Compensate both means and the signed cross-product. Only the
 * accumulator being built needs the three corrections, never the
 * snapshots on the stack. */
typedef struct
{
    double mx, my, xy;
} pair_correction;

static inline void pair_add(double *sum, double *lost, double x)
{
    const double step = x - *lost;
    const double next = *sum + step;
    *lost = (next - *sum) - step;
    *sum = next;
}

static inline void pair_push(pair_moments *m, pair_correction *c, double x, double y)
{
    if (x >= SV_missval || y >= SV_missval)
        return;
    if (!m->n)
    {
        m->n = 1;
        m->x0 = x;
        m->y0 = y;
        return;
    }
    const double dx = (x - m->x0) - m->mx, dy = (y - m->y0) - m->my;
    const double inv = 1.0 / (double)(m->n + 1), w = m->n * inv;
    pair_add(&m->mx, &c->mx, dx * inv);
    pair_add(&m->my, &c->my, dy * inv);
    m->xx += dx * (w * dx);
    m->yy += dy * (w * dy);
    pair_add(&m->xy, &c->xy, dx * (w * dy));
    m->n++;
}

/* Combine disjoint intervals without subtracting two nearly equal sums.
 * Keep the new mean relative to the left interval's first complete pair. */
static inline pair_moments pair_join(pair_moments a, const pair_moments *b)
{
    if (!a.n)
        return *b;
    if (!b->n)
        return a;
    const double dx = (b->x0 - a.x0) + (b->mx - a.mx);
    const double dy = (b->y0 - a.y0) + (b->my - a.my);
    const double w = (double)a.n * (double)b->n / (double)(a.n + b->n);
    a.xx += b->xx + dx * (w * dx);
    a.yy += b->yy + dy * (w * dy);
    a.xy += b->xy + dx * (w * dy);
    a.n += b->n;
    a.mx += dx * ((double)b->n / a.n);
    a.my += dy * ((double)b->n / a.n);
    return a;
}

static inline crangestat_multi_status pair_result(pair_moments a, int corr, double *count,
                                                 double *value)
{
    const size_t n = a.n;
    if (!n)
        return CRS_MULTI_EMPTY;
    if (n == 1)
    {
        *count = 1;
        return CRS_MULTI_OK;
    }
    const double xx = a.xx, yy = a.yy, xy = a.xy;

    /* A negative count requests a reference calculation for just this
     * row. Replace it once the numerical checks pass. */
    *count = -1;
    /* Mata rounds each absolute mean before centering. Retain that
     * behavior when such rounding can affect the central sums, or when
     * squared deviations approach the limits of double arithmetic. */
    if (!isfinite(xx) || !isfinite(yy) || !isfinite(xy) ||
        (xx && (xx < DBL_MIN || xx <= DBL_EPSILON * n * a.x0 * a.x0)) ||
        (yy && (yy < DBL_MIN || yy <= DBL_EPSILON * n * a.y0 * a.y0)))
        return CRS_MULTI_REPAIR;
    /* By Cauchy-Schwarz, the absolute centered products sum to at most
     * sqrt(xx)*sqrt(yy). Allow n units of roundoff for Mata's summation
     * at seven significant digits of agreement, and guard against losing
     * half the mantissa to cancellation even in short windows. */
    const double guard = fmax(sqrt(DBL_EPSILON), n * (0.5 * DBL_EPSILON / 1e-7));
    if (xx && yy && fabs(xy) <= guard * sqrt(xx) * sqrt(yy))
        return CRS_MULTI_REPAIR;
    *count = (double)n;
    if (!corr)
        *value = xy / (double)(n - 1);
    else if (xx && yy)
    {
        const double rho = (xy / sqrt(xx)) / sqrt(yy);
        *value = fmax(-1.0, fmin(1.0, rho));
    }
    return CRS_MULTI_OK;
}

/* The queue below covers monotone windows. For arbitrary bounds, store a
 * balanced tree of disjoint block moments and scan only the two partial
 * blocks. A query takes logarithmic time even for alternating narrow and
 * panel-wide windows. All positions refer to the sorted data. */
#define CRS_PAIR_BLOCK 16

typedef struct
{
    const double *x, *y;
    const uint32_t *classes;
    uint32_t skip;
    size_t start, blocks;
    pair_moments *nodes;
} pair_tree;

static inline pair_moments pair_scan(const pair_tree *t, size_t lo, size_t hi)
{
    pair_moments m = {0};
    pair_correction c = {0};
    for (size_t j = lo; j < hi; j++)
        if (!t->classes || t->classes[j] != t->skip)
            pair_push(&m, &c, t->x[j], t->y[j]);
    return m;
}

static void pair_build(pair_tree *t)
{
    for (size_t i = 0; i < t->blocks; i++)
    {
        size_t lo = t->start + i * CRS_PAIR_BLOCK;
        t->nodes[t->blocks + i] = pair_scan(t, lo, lo + CRS_PAIR_BLOCK);
    }
    for (size_t i = t->blocks; i > 1;)
    {
        i--;
        t->nodes[i] = pair_join(t->nodes[2 * i], &t->nodes[2 * i + 1]);
    }
}

static pair_moments pair_range(const pair_tree *t, size_t lo, size_t hi)
{
    size_t left = (lo - t->start + (CRS_PAIR_BLOCK - 1)) / CRS_PAIR_BLOCK;
    size_t right = (hi - t->start) / CRS_PAIR_BLOCK;
    if (left >= right)
        return pair_scan(t, lo, hi);
    pair_moments a = pair_scan(t, lo, t->start + left * CRS_PAIR_BLOCK);
    pair_moments b = pair_scan(t, t->start + right * CRS_PAIR_BLOCK, hi);
    left += t->blocks;
    right += t->blocks;
    while (left < right)
    {
        if (left & 1)
            a = pair_join(a, &t->nodes[left++]);
        if (right & 1)
            b = pair_join(t->nodes[--right], &b);
        left /= 2;
        right /= 2;
    }
    return pair_join(a, &b);
}

typedef struct
{
    uint32_t id;
    perm_idx_t row;
} pair_class;

static int pair_class_compare(const void *a, const void *b)
{
    const pair_class *x = a, *y = b;
    if (x->id != y->id)
        return x->id < y->id ? -1 : 1;
    return (x->row > y->row) - (x->row < y->row);
}

/* Leave out a sparse class by querying the gaps between its sorted rows. */
static pair_moments pair_gaps(const pair_tree *t, size_t lo, size_t hi, const pair_class *order,
                              size_t first, size_t last, size_t *splits)
{
    size_t top = last;
    while (first < top)
    {
        size_t mid = first + (top - first) / 2;
        if (order[mid].row < lo)
            first = mid + 1;
        else
            top = mid;
    }
    pair_moments m = {0};
    for (size_t k = first; k < last && order[k].row < hi; k++)
    {
        size_t j = order[k].row;
        if (lo < j)
        {
            pair_moments part = pair_range(t, lo, j);
            m = pair_join(m, &part);
        }
        lo = j + 1;
        (*splits)++;
    }
    pair_moments tail = pair_range(t, lo, hi);
    return pair_join(m, &tail);
}

static crangestat_multi_status pair_indexed(const double *key, const double *x, const double *y,
                                           size_t start, size_t end, size_t from,
                                           const crangestat_config *cfg, const double *lows,
                                           const double *highs, const uint32_t *classes, int corr,
                                           double *counts, double *values)
{
    const size_t n = end - start;
    pair_tree t = {x, y, NULL, 0, start, n / CRS_PAIR_BLOCK, NULL};
    pair_class *order = NULL;
    if (classes)
    {
        size_t other = start + 1;
        while (other < end && classes[other] == classes[start])
            other++;
        if (other == end)
            return CRS_MULTI_EMPTY;
        order = malloc(n * sizeof(*order));
        if (!order)
            return CRS_MULTI_NOMEM;
        for (size_t j = 0; j < n; j++)
            order[j] = (pair_class){classes[start + j], (perm_idx_t)(start + j)};
        qsort(order, n, sizeof(*order), pair_class_compare);
    }
    if (t.blocks)
    {
        t.nodes = malloc(2 * t.blocks * sizeof(*t.nodes));
        if (!t.nodes)
        {
            free(order);
            return CRS_MULTI_NOMEM;
        }
    }
    pair_build(&t);
    crangestat_multi_status status = CRS_MULTI_EMPTY;
    for (size_t first = from - start, last; first < n; first = last)
    {
        last = n;
        if (order)
        {
            last = first + 1;
            while (last < n && order[last].id == order[first].id)
                last++;
        }
        if (t.classes)
        {
            t.classes = NULL;
            pair_build(&t);
        }
        size_t splits = 0, prev_lo = 0, prev_hi = 0, prev = 0;
        for (size_t k = first; k < last; k++)
        {
            const size_t i = order ? order[k].row : start + k;
            double low =
                lows ? lows[i]
                     : crangestat_interval_bound(key[i], cfg->interval_low, cfg->low_is_missing, 0);
            double high = highs ? highs[i]
                                : crangestat_interval_bound(key[i], cfg->interval_high,
                                                            cfg->high_is_missing, 1);
            size_t lo, hi;
            crangestat_var_window(key, start, end, low, high, &lo, &hi);
            if (lo == hi)
                continue;
            /* Equal intervals keep the same rows within a class. A self
             * exclusion depends on the current row. */
            if (order || !cfg->exclude_self)
            {
                if (lo == prev_lo && hi == prev_hi)
                {
                    counts[i] = counts[prev];
                    values[i] = values[prev];
                    continue;
                }
                prev_lo = lo;
                prev_hi = hi;
                prev = i;
            }
            /* Splitting a window adds two partial blocks to scan, about
             * one block on average. After a group's worth of block scans
             * build a tree without this class in a single pass. */
            if (order && splits > t.blocks && !t.classes)
            {
                t.classes = classes;
                t.skip = order[first].id;
                pair_build(&t);
            }
            pair_moments m;
            if (order && !t.classes)
                m = pair_gaps(&t, lo, hi, order, first, last, &splits);
            else if (!order && cfg->exclude_self && i >= lo && i < hi)
            {
                pair_moments tail = pair_range(&t, i + 1, hi);
                m = pair_join(pair_range(&t, lo, i), &tail);
            }
            else
                m = pair_range(&t, lo, hi);
            crangestat_multi_status row = pair_result(m, corr, counts + i, values + i);
            if (row > status)
                status = row;
        }
    }
    free(t.nodes);
    free(order);
    return status;
}

/* A queue with two stacks avoids subtracting a departing outlier from
 * the variance of the rows that remain. For the current [lo, hi) window
 * the left stack holds suffixes ending at pivot, and right summarizes
 * [pivot, hi). When lo passes pivot, transfer the surviving right rows
 * to the left in reverse order. Every row is pushed at most twice.
 * Scratch grows with the largest transfer, never with the panel count. */
static crangestat_multi_status pair_group(const double *key, const double *x, const double *y,
                                         size_t start, size_t end, const crangestat_config *cfg,
                                         const double *lows, const double *highs,
                                         const uint32_t *classes, int corr, double *counts,
                                         double *values)
{
    pair_moments small[32], *left = small, right = {0};
    pair_correction right_c = {0};
    size_t capacity = sizeof(small) / sizeof(*small);
    size_t lo = start, hi = start, pivot = start;
    crangestat_multi_status status = CRS_MULTI_EMPTY;
    while (end > start && key[end - 1] >= SV_missval)
        end--;
    size_t i = start;
    for (; !classes && i < end; i++)
    {
        const double low =
            !lows ? crangestat_interval_bound(key[i], cfg->interval_low, cfg->low_is_missing, 0)
                  : (lows[i] >= SV_missval ? -DBL_MAX : lows[i]);
        const double high =
            !highs ? crangestat_interval_bound(key[i], cfg->interval_high, cfg->high_is_missing, 1)
                   : (highs[i] >= SV_missval ? DBL_MAX : highs[i]);
        /* Variable bounds or overflow can make either endpoint retreat.
         * Trailing windows on distinct keys can skip self at the upper
         * endpoint. Use the tree when self splits a window in two. */
        if ((lo > start && key[lo - 1] >= low) || (hi > start && key[hi - 1] > high))
            break;
        while (lo < end && key[lo] < low)
            lo++;
        size_t limit = end;
        if (cfg->exclude_self && i >= lo && key[i] <= high)
        {
            if (hi <= i && (i + 1 == end || key[i + 1] > high))
                limit = i;
            else
                break;
        }
        if (lo > pivot)
        {
            if (hi < lo)
                hi = lo;
            size_t size = hi - lo;
            if (size > capacity)
            {
                if (left != small)
                    free(left);
                capacity = size > 2 * capacity ? size : 2 * capacity;
                left = malloc(capacity * sizeof(*left));
                if (!left)
                    return CRS_MULTI_NOMEM;
            }
            pair_moments suffix = {0};
            pair_correction suffix_c = {0};
            for (size_t k = 0; k < size; k++)
            {
                size_t j = hi - 1 - k;
                pair_push(&suffix, &suffix_c, x[j], y[j]);
                left[k] = suffix;
            }
            pivot = hi;
            right = (pair_moments){0};
            right_c = (pair_correction){0};
        }
        while (hi < limit && key[hi] <= high)
        {
            pair_push(&right, &right_c, x[hi], y[hi]);
            hi++;
        }
        const pair_moments empty = {0};
        const pair_moments *tail = pivot > lo ? &left[pivot - lo - 1] : &empty;
        crangestat_multi_status row =
            pair_result(pair_join(*tail, &right), corr, counts + i, values + i);
        if (row > status)
            status = row;
    }
    if (left != small)
        free(left);
    if (i < end)
    {
        crangestat_multi_status rest =
            pair_indexed(key, x, y, start, end, i, cfg, lows, highs, classes, corr, counts, values);
        if (rest > status)
            status = rest;
    }
    return status;
}

crangestat_multi_status crangestat_pairs(const double *key, const double *x, const double *y,
                                         const group_info *groups, size_t ngroups,
                                         const crangestat_config *cfg, const double *lows,
                                         const double *highs, const uint32_t *classes, int corr,
                                         int threads, double *counts, double *values)
{
    int status = CRS_MULTI_EMPTY;
#ifdef _OPENMP
#pragma omp parallel for schedule(guided) num_threads(threads) if (threads > 1 && ngroups > 1) reduction(max: status)
#endif
    for (size_t g = 0; g < ngroups; g++)
    {
        const size_t start = groups[g].start;
        const int rc = pair_group(key, x, y, start, start + groups[g].count, cfg,
                                  lows, highs, classes, corr, counts, values);
        if (rc > status)
            status = rc;
    }
    return (crangestat_multi_status)status;
}

size_t crangestat_lower_bound(const double *key, size_t start, size_t end, double target)
{
    while (start < end)
    {
        size_t mid = start + (end - start) / 2;
        if (key[mid] < target)
        {
            start = mid + 1;
        }
        else
        {
            end = mid;
        }
    }
    return start;
}

size_t crangestat_upper_bound(const double *key, size_t start, size_t end, double target)
{
    while (start < end)
    {
        size_t mid = start + (end - start) / 2;
        if (key[mid] <= target)
        {
            start = mid + 1;
        }
        else
        {
            end = mid;
        }
    }
    return start;
}

/* A sparse table costs about log2(rows) passes over the group to build and
 * answers a window in a few reads; a scan costs a pass over the window. The
 * scan wins until windows are a few dozen rows wide. Both give the same
 * minimum and maximum. */
int crangestat_windows_wide(const double *key, size_t start, size_t end,
                            const crangestat_config *cfg, const double *lows,
                            const double *highs)
{
    const size_t n = end > start ? end - start : 0;
    if (n < CRANGESTAT_SPARSE_MIN_WINDOW)
        return 0;
    const size_t samples = n < 64 ? n : 64;
    size_t total = 0;
    for (size_t k = 0; k < samples; k++)
    {
        const size_t i = start + (k * (n - 1)) / (samples - 1);
        size_t lo, hi;
        if (cfg->var_bounds)
        {
            crangestat_var_window(key, start, end, lows[i], highs[i], &lo, &hi);
        }
        else
        {
            double low = crangestat_interval_bound(key[i], cfg->interval_low, cfg->low_is_missing, 0);
            double high = crangestat_interval_bound(key[i], cfg->interval_high, cfg->high_is_missing, 1);
            lo = crangestat_lower_bound(key, start, end, low);
            hi = crangestat_upper_bound(key, start, end, high);
            if (hi < lo)
                hi = lo;
        }
        total += hi - lo;
    }
    return total >= (size_t)CRANGESTAT_SPARSE_MIN_WINDOW * samples;
}

/* Stata's _pctile rule (also summarize, detail; collapse; egen pctile):
 * with h = n*p/100, the percentile is the mean of x(h) and x(h+1) when h is an
 * integer, and x(ceil(h)) otherwise (1-based order statistics). pctl is one of
 * the integer percentiles 1..99, so n*p is exact in integer arithmetic. */
double crangestat_compute_percentile(double *work, size_t n, double pctl)
{
    if (n == 0)
        return SV_missval;
    if (n == 1)
        return work[0];

    size_t np = n * (size_t)pctl;
    size_t k = np / 100; /* 0-based index of x(ceil(h)); x(h+1) when h is an integer */
    if (k >= n)
        k = n - 1;
    if (np % 100 != 0 || k == 0)
        return ctools_quickselect_double(work, n, k);

    /* h = k is an integer: x(h) is sorted[k-1], x(h+1) is sorted[k] */
    double lower = ctools_quickselect_double(work, n, k - 1);
    /* work[k..n-1] >= lower after the select; its min is sorted[k] */
    double upper = DBL_MAX;
    for (size_t i = k; i < n; i++)
    {
        if (work[i] < upper)
            upper = work[i];
    }
    return (lower + upper) / 2;
}

void crangestat_build_prefix_arrays(const double *data, size_t start, size_t count,
                                    prefix_arrays *pa)
{
    const double miss = SV_missval;
    pa->origin = 0.0;
    for (size_t i = 0; i < count; i++)
    {
        if (data[start + i] < miss)
        {
            pa->origin = data[start + i];
            break;
        }
    }

    /* prefix[0] = 0 (empty prefix) */
    pa->prefix_sum[0] = 0.0;
    pa->prefix_sum2[0] = 0.0;
    pa->prefix_count[0] = 0;

    /*
     * OPTIMIZATION: Parallel prefix sum using work-efficient parallel scan
     *
     * For large groups, we parallelize the prefix sum computation:
     * 1. Divide into chunks, compute local sums per chunk (parallel)
     * 2. Compute prefix of chunk totals (sequential, but small)
     * 3. Add chunk prefix to each element (parallel)
     *
     * The chunks are a fixed number of logical work items shared out with
     * "omp for", never one chunk per thread id: this function also runs inside
     * the cross-group parallel loop (where a nested region has one thread), and
     * a runtime may supply a smaller team than requested. Fixed chunking also
     * makes the sums independent of the thread count.
     *
     * For small groups, sequential is faster due to less overhead.
     */
    enum
    {
        PREFIX_CHUNKS = 64
    };
    size_t parallel_threshold = 10000;

    if (count >= parallel_threshold)
    {
        size_t chunk_size = (count + PREFIX_CHUNKS - 1) / PREFIX_CHUNKS;

        /* Per-chunk totals */
        double chunk_sum[PREFIX_CHUNKS];
        double chunk_sum2[PREFIX_CHUNKS];
        size_t chunk_count[PREFIX_CHUNKS];

/* Phase 1: Compute local prefix sums within each chunk (parallel) */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (!omp_in_parallel())
#endif
        for (int c = 0; c < PREFIX_CHUNKS; c++)
        {
            size_t my_start = (size_t)c * chunk_size;
            size_t my_end = my_start + chunk_size;
            if (my_start > count)
                my_start = count;
            if (my_end > count)
                my_end = count;

            double local_sum = 0.0, local_sum2 = 0.0;
            size_t local_count = 0;

            for (size_t i = my_start; i < my_end; i++)
            {
                double val = data[start + i];
                size_t idx = i + 1;

                if (val < miss)
                {
                    val -= pa->origin;
                    local_sum += val;
                    local_sum2 += val * val;
                    local_count++;
                }

                pa->prefix_sum[idx] = local_sum;
                pa->prefix_sum2[idx] = local_sum2;
                pa->prefix_count[idx] = local_count;
            }

            chunk_sum[c] = local_sum;
            chunk_sum2[c] = local_sum2;
            chunk_count[c] = local_count;
        }

        /* Phase 2: Compute prefix of chunk totals (sequential) */
        double prefix_chunk_sum = 0.0, prefix_chunk_sum2 = 0.0;
        size_t prefix_chunk_count = 0;

        for (int c = 0; c < PREFIX_CHUNKS; c++)
        {
            double old_sum = chunk_sum[c];
            double old_sum2 = chunk_sum2[c];
            size_t old_count = chunk_count[c];

            chunk_sum[c] = prefix_chunk_sum;
            chunk_sum2[c] = prefix_chunk_sum2;
            chunk_count[c] = prefix_chunk_count;

            prefix_chunk_sum += old_sum;
            prefix_chunk_sum2 += old_sum2;
            prefix_chunk_count += old_count;
        }

/* Phase 3: Add chunk prefix to each element (parallel);
 * chunk 0 is already correct */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (!omp_in_parallel())
#endif
        for (int c = 1; c < PREFIX_CHUNKS; c++)
        {
            size_t my_start = (size_t)c * chunk_size;
            size_t my_end = my_start + chunk_size;
            if (my_start > count)
                my_start = count;
            if (my_end > count)
                my_end = count;

            double add_sum = chunk_sum[c];
            double add_sum2 = chunk_sum2[c];
            size_t add_count = chunk_count[c];

            for (size_t i = my_start; i < my_end; i++)
            {
                size_t idx = i + 1;
                pa->prefix_sum[idx] += add_sum;
                pa->prefix_sum2[idx] += add_sum2;
                pa->prefix_count[idx] += add_count;
            }
        }
    }
    else
    {
        /* Sequential prefix sum for small groups */
        double sum = 0.0, sum2 = 0.0;
        size_t cnt = 0;

        for (size_t i = 0; i < count; i++)
        {
            double val = data[start + i];
            size_t idx = i + 1;

            if (val < miss)
            {
                val -= pa->origin;
                sum += val;
                sum2 += val * val;
                cnt++;
            }

            pa->prefix_sum[idx] = sum;
            pa->prefix_sum2[idx] = sum2;
            pa->prefix_count[idx] = cnt;
        }
    }
}

void crangestat_query_prefix_sums(const prefix_arrays *pa, size_t g_start, size_t win_start,
                                  size_t win_end, double *out_sum, double *out_sum2,
                                  size_t *out_count)
{
    size_t a = win_start - g_start; /* Convert to group-relative indices */
    size_t b = win_end - g_start;

    *out_sum = pa->prefix_sum[b] - pa->prefix_sum[a];
    *out_sum2 = pa->prefix_sum2[b] - pa->prefix_sum2[a];
    *out_count = pa->prefix_count[b] - pa->prefix_count[a];
}

int crangestat_build_sparse_table(const double *data, size_t start, size_t count, sparse_table *st,
                                  const double miss)
{
    memset(st, 0, sizeof(*st));
    if (count == 0)
        return 0;

    /* Compute max_log = floor(log2(count)) */
    int max_log = 0;
    size_t temp = count;
    while (temp > 1)
    {
        temp >>= 1;
        max_log++;
    }
    if (max_log >= CRANGESTAT_SPARSE_TABLE_LOG)
    {
        max_log = CRANGESTAT_SPARSE_TABLE_LOG - 1;
    }
    st->max_log = max_log;
    st->nobs = count;

    /* Allocate log table */
    st->log_table = (int *)malloc((count + 1) * sizeof(int));
    if (!st->log_table)
        return -1;

    st->log_table[0] = 0;
    st->log_table[1] = 0;
    for (size_t i = 2; i <= count; i++)
    {
        st->log_table[i] = st->log_table[i / 2] + 1;
    }

    /* Allocate pointer arrays for sparse tables */
    int nlevels = max_log + 1;
    st->sparse_min = (double **)malloc(nlevels * sizeof(double *));
    st->sparse_max = (double **)malloc(nlevels * sizeof(double *));
    if (!st->sparse_min || !st->sparse_max)
    {
        free(st->log_table);
        if (st->sparse_min)
            free(st->sparse_min);
        if (st->sparse_max)
            free(st->sparse_max);
        memset(st, 0, sizeof(*st));
        return -1;
    }

    /* Single contiguous allocation for all sparse table data:
     * 2 * nlevels * count doubles (min and max for each level) */
    double *block = (double *)malloc(2 * (size_t)nlevels * count * sizeof(double));
    if (!block)
    {
        free(st->sparse_min);
        free(st->sparse_max);
        free(st->log_table);
        memset(st, 0, sizeof(*st));
        return -1;
    }

    for (int j = 0; j < nlevels; j++)
    {
        st->sparse_min[j] = block + (size_t)j * count;
        st->sparse_max[j] = block + (size_t)(nlevels + j) * count;
    }

    /* Initialize level 0: individual elements */
    for (size_t i = 0; i < count; i++)
    {
        double val = data[start + i];
        if (val >= miss)
        {
            /* Missing values: use sentinel values */
            st->sparse_min[0][i] = DBL_MAX;
            st->sparse_max[0][i] = -DBL_MAX;
        }
        else
        {
            st->sparse_min[0][i] = val;
            st->sparse_max[0][i] = val;
        }
    }

    /* Build higher levels */
    for (int j = 1; j <= max_log; j++)
    {
        size_t range_size = (size_t)1 << j;
        size_t half_range = (size_t)1 << (j - 1);
        size_t limit = (range_size <= count) ? count - range_size + 1 : 0;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (count > 10000)
#endif
        for (size_t i = 0; i < limit; i++)
        {
            double min1 = st->sparse_min[j - 1][i];
            double min2 = st->sparse_min[j - 1][i + half_range];
            double max1 = st->sparse_max[j - 1][i];
            double max2 = st->sparse_max[j - 1][i + half_range];

            st->sparse_min[j][i] = (min1 < min2) ? min1 : min2;
            st->sparse_max[j][i] = (max1 > max2) ? max1 : max2;
        }
    }

    return 0;
}

double crangestat_query_range_min(const sparse_table *st, size_t l, size_t r)
{
    if (l >= r)
        return DBL_MAX;
    int k = st->log_table[r - l];
    if (k > st->max_log)
        k = st->max_log;
    size_t range = (size_t)1 << k;
    const double *level = st->sparse_min[k];

    double min1 = level[l];
    for (size_t p = l + range; p + range < r; p += range)
    {
        if (level[p] < min1)
            min1 = level[p];
    }
    double min2 = level[r - range];

    return (min1 < min2) ? min1 : min2;
}

double crangestat_query_range_max(const sparse_table *st, size_t l, size_t r)
{
    if (l >= r)
        return -DBL_MAX;
    int k = st->log_table[r - l];
    if (k > st->max_log)
        k = st->max_log;
    size_t range = (size_t)1 << k;
    const double *level = st->sparse_max[k];

    double max1 = level[l];
    for (size_t p = l + range; p + range < r; p += range)
    {
        if (level[p] > max1)
            max1 = level[p];
    }
    double max2 = level[r - range];

    return (max1 > max2) ? max1 : max2;
}

void crangestat_free_sparse_table(sparse_table *st)
{
    if (st->sparse_min)
    {
        /* All level data is in a single contiguous block starting at sparse_min[0] */
        free(st->sparse_min[0]);
        free(st->sparse_min);
    }
    if (st->sparse_max)
    {
        /* sparse_max pointers point into the same block; just free the pointer array */
        free(st->sparse_max);
    }
    if (st->log_table)
        free(st->log_table);
    memset(st, 0, sizeof(*st));
}

int crangestat_alloc_sparse_table(sparse_table *st, size_t max_count)
{
    if (max_count == 0)
        return 0;

    /* Compute max_log for the largest possible group */
    int max_log = 0;
    size_t temp = max_count;
    while (temp > 1)
    {
        temp >>= 1;
        max_log++;
    }
    if (max_log >= CRANGESTAT_SPARSE_TABLE_LOG)
        max_log = CRANGESTAT_SPARSE_TABLE_LOG - 1;

    st->max_log = max_log;
    st->nobs = max_count;

    /* Allocate log table for [0, max_count] */
    st->log_table = (int *)malloc((max_count + 1) * sizeof(int));
    if (!st->log_table)
        return -1;

    /* Pre-fill log table */
    st->log_table[0] = 0;
    if (max_count >= 1)
        st->log_table[1] = 0;
    for (size_t i = 2; i <= max_count; i++)
    {
        st->log_table[i] = st->log_table[i / 2] + 1;
    }

    /* Allocate pointer arrays */
    int nlevels = max_log + 1;
    st->sparse_min = (double **)malloc(nlevels * sizeof(double *));
    st->sparse_max = (double **)malloc(nlevels * sizeof(double *));
    if (!st->sparse_min || !st->sparse_max)
    {
        free(st->log_table);
        if (st->sparse_min)
            free(st->sparse_min);
        if (st->sparse_max)
            free(st->sparse_max);
        st->log_table = NULL;
        st->sparse_min = NULL;
        st->sparse_max = NULL;
        return -1;
    }

    /* Single contiguous allocation: stride = max_count per level */
    double *block = (double *)malloc(2 * (size_t)nlevels * max_count * sizeof(double));
    if (!block)
    {
        free(st->sparse_min);
        free(st->sparse_max);
        free(st->log_table);
        st->sparse_min = NULL;
        st->sparse_max = NULL;
        st->log_table = NULL;
        return -1;
    }

    for (int j = 0; j < nlevels; j++)
    {
        st->sparse_min[j] = block + (size_t)j * max_count;
        st->sparse_max[j] = block + (size_t)(nlevels + j) * max_count;
    }

    return 0;
}

void crangestat_rebuild_sparse_table(sparse_table *st, const double *data, size_t start,
                                     size_t count, double miss)
{
    if (count == 0)
    {
        st->nobs = 0;
        return;
    }

    /* Recompute max_log for this group's count */
    int max_log = 0;
    size_t temp = count;
    while (temp > 1)
    {
        temp >>= 1;
        max_log++;
    }
    if (max_log >= CRANGESTAT_SPARSE_TABLE_LOG)
        max_log = CRANGESTAT_SPARSE_TABLE_LOG - 1;

    st->max_log = max_log;
    st->nobs = count;

    /* Rebuild log table for [0, count] */
    st->log_table[0] = 0;
    if (count >= 1)
        st->log_table[1] = 0;
    for (size_t i = 2; i <= count; i++)
    {
        st->log_table[i] = st->log_table[i / 2] + 1;
    }

    /* Initialize level 0 */
    for (size_t i = 0; i < count; i++)
    {
        double val = data[start + i];
        if (val >= miss)
        {
            st->sparse_min[0][i] = DBL_MAX;
            st->sparse_max[0][i] = -DBL_MAX;
        }
        else
        {
            st->sparse_min[0][i] = val;
            st->sparse_max[0][i] = val;
        }
    }

    /* Build higher levels */
    for (int j = 1; j <= max_log; j++)
    {
        size_t range_size = (size_t)1 << j;
        size_t half_range = (size_t)1 << (j - 1);
        size_t limit = (range_size <= count) ? count - range_size + 1 : 0;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (count > 10000)
#endif
        for (size_t i = 0; i < limit; i++)
        {
            double min1 = st->sparse_min[j - 1][i];
            double min2 = st->sparse_min[j - 1][i + half_range];
            double max1 = st->sparse_max[j - 1][i];
            double max2 = st->sparse_max[j - 1][i + half_range];

            st->sparse_min[j][i] = (min1 < min2) ? min1 : min2;
            st->sparse_max[j][i] = (max1 > max2) ? max1 : max2;
        }
    }
}

int crangestat_stat_needs_work_array(stat_type type)
{
    switch (type)
    {
    case STAT_MEDIAN:
    case STAT_IQR:
    case STAT_P1:
    case STAT_P5:
    case STAT_P10:
    case STAT_P25:
    case STAT_P75:
    case STAT_P90:
    case STAT_P95:
    case STAT_P99:
        return 1;
    default:
        return 0;
    }
}

int crangestat_stat_uses_prefix_sums(stat_type type)
{
    switch (type)
    {
    case STAT_COUNT:
    case STAT_SUM:
    case STAT_MEAN:
    case STAT_SD:
    case STAT_VARIANCE:
    case STAT_OBS:
    case STAT_MISSING:
        return 1;
    default:
        return 0;
    }
}

int crangestat_stat_uses_sparse_table(stat_type type)
{
    switch (type)
    {
    case STAT_MIN:
    case STAT_MAX:
        return 1;
    default:
        return 0;
    }
}

double crangestat_stable_window_variance(const double *data, size_t start, size_t end, size_t self,
                                         int exclude_self)
{
    size_t n = 0;
    long double origin = 0, sum = 0;
    for (size_t i = start; i < end; i++)
    {
        if ((exclude_self && i == self) || !(data[i] < SV_missval))
            continue;
        if (n == 0)
            origin = data[i];
        sum += (long double)data[i] - origin;
        n++;
    }
    if (n < 2)
        return SV_missval;
    long double mean = sum / n, ss = 0, correction = 0;
    for (size_t i = start; i < end; i++)
    {
        if ((exclude_self && i == self) || !(data[i] < SV_missval))
            continue;
        long double d = ((long double)data[i] - origin) - mean;
        ss += d * d;
        correction += d;
    }
    return (double)((ss - correction * correction / n) / (n - 1));
}

/* Compensate before dividing: averaging a rounded sum can lose the entire
 * mean. Skip self while accumulating instead of subtracting it afterward.
 * Retry with power-of-two scaling only if the unscaled sum overflows. */
static double stable_window_mean(const double *data, size_t start, size_t end,
                                 size_t self, int exclude_self)
{
    double sum = 0.0, correction = 0.0, largest = 0.0;
    size_t n = 0;
    for (size_t i = start; i < end; i++)
    {
        if ((exclude_self && i == self) || !(data[i] < SV_missval))
            continue;
        double x = data[i], next = sum + x;
        correction += fabs(sum) >= fabs(x) ? (sum - next) + x : (x - next) + sum;
        sum = next;
        largest = fmax(largest, fabs(x));
        n++;
    }
    if (!n)
        return SV_missval;
    double total = sum + correction;
    if (isfinite(total))
        return total / (double)n;

    int exponent;
    frexp(largest, &exponent);
    sum = correction = 0.0;
    for (size_t i = start; i < end; i++)
    {
        if ((exclude_self && i == self) || !(data[i] < SV_missval))
            continue;
        double x = scalbn(data[i], -exponent), next = sum + x;
        correction += fabs(sum) >= fabs(x) ? (sum - next) + x : (x - next) + sum;
        sum = next;
    }
    return scalbn((sum + correction) / (double)n, exponent);
}

double crangestat_compute_stat_with_prefix(stat_type type, const prefix_arrays *pa,
                                           const double *data, size_t g_start, size_t win_start,
                                           size_t win_end, size_t self_idx, int exclude_self)
{
    double sum, sum2;
    size_t n;

    /* A window without rows (including an inverted interval, low > high)
     * gives missing for every statistic, as in rangestat */
    if (win_end <= win_start)
        return SV_missval;

    /* Query prefix sums - O(1) */
    crangestat_query_prefix_sums(pa, g_start, win_start, win_end, &sum, &sum2, &n);

    /* Handle excludeself by subtracting self contribution */
    if (exclude_self && self_idx >= win_start && self_idx < win_end)
    {
        double self_val = data[self_idx];
        if (self_val < SV_missval)
        {
            self_val -= pa->origin;
            sum -= self_val;
            sum2 -= self_val * self_val;
            n -= 1;
        }
    }

    /* rangestat's obs counts every row of the window; missing counts the rows
     * without a value, the self row included under excludeself. */
    if (type == STAT_OBS)
        return (double)(win_end - win_start);
    if (type == STAT_MISSING)
        return (double)(win_end - win_start - n);

    if (n == 0)
    {
        /* rangestat: a window with rows but no nonmissing value has count 0
         * and sum 0; only a window without rows leaves them missing. */
        if (win_end > win_start && (type == STAT_COUNT || type == STAT_SUM))
            return 0.0;
        return SV_missval;
    }

    if (type == STAT_SUM || type == STAT_MEAN) {
        double total = sum + (double)n * pa->origin;
        double scale = fabs(pa->prefix_sum[win_end-g_start]) +
                       fabs(pa->prefix_sum[win_start-g_start]) + fabs((double)n*pa->origin);
        if (type == STAT_MEAN) {
            /* A prefix can itself cancel even when its final total is small.
             * Cauchy-Schwarz bounds its absolute sum from the squared sum. */
            size_t a = win_start-g_start, b = win_end-g_start;
            scale += sqrt(pa->prefix_sum2[b]) * sqrt((double)pa->prefix_count[b]) +
                     sqrt(pa->prefix_sum2[a]) * sqrt((double)pa->prefix_count[a]);
            /* Squared deviations may underflow on very small scales. */
            if (pa->prefix_sum2[b] == 0.0 && fabs(total) < sqrt(DBL_MIN))
                return stable_window_mean(data, win_start, win_end, self_idx, exclude_self);
        }
        if (!isfinite(total) || fabs(total) <= sqrt(DBL_EPSILON)*scale) {
            if (type == STAT_MEAN)
                return stable_window_mean(data, win_start, win_end, self_idx, exclude_self);
            /* Local Neumaier sum avoids both prefix subtraction and the
             * cancellation from adding back a distant group origin. */
            double local=0.0, correction=0.0;
            for (size_t i=win_start;i<win_end;i++) {
                if ((exclude_self && i==self_idx) || data[i]>=SV_missval) continue;
                double x=data[i], next=local+x;
                correction += fabs(local)>=fabs(x) ? (local-next)+x : (x-next)+local;
                local=next;
            }
            total=local+correction;
        }
        return type==STAT_MEAN ? total/(double)n : total;
    }
    switch (type)
    {
    case STAT_COUNT:
        return (double)n;

    case STAT_SUM:
        return sum + (double)n * pa->origin;

    case STAT_MEAN:
        return pa->origin + sum / (double)n;

    case STAT_SD:
    case STAT_VARIANCE:
    {
        if (n < 2)
            return SV_missval;
        double mean = sum / (double)n;
        double ss = sum2 - sum * mean;
        double scale = fabs(pa->prefix_sum2[win_end - g_start]) +
                       fabs(pa->prefix_sum2[win_start - g_start]) + fabs(sum * mean);
        double var = ss / (double)(n - 1);
        /* Fall back before cancellation consumes half the mantissa. */
        if (!isfinite(var) || ss <= sqrt(DBL_EPSILON) * scale)
            var =
                crangestat_stable_window_variance(data, win_start, win_end, self_idx, exclude_self);
        return (type == STAT_SD) ? sqrt(var) : var;
    }

    default:
        return SV_missval;
    }
}

double crangestat_compute_minmax_with_sparse(stat_type type, const sparse_table *st,
                                             const double *data, size_t g_start, size_t win_start,
                                             size_t win_end, size_t self_idx, int exclude_self)
{
    if (win_start >= win_end)
        return SV_missval;

    /* Convert to group-relative indices */
    size_t l = win_start - g_start;
    size_t r = win_end - g_start;

    double result;
    if (type == STAT_MIN)
    {
        result = crangestat_query_range_min(st, l, r);
        if (result >= DBL_MAX - 1.0)
            return SV_missval; /* All missing */
    }
    else
    {
        result = crangestat_query_range_max(st, l, r);
        if (result <= -DBL_MAX + 1.0)
            return SV_missval; /* All missing */
    }

    /* Handle excludeself */
    if (exclude_self && self_idx >= win_start && self_idx < win_end)
    {
        double self_val = data[self_idx];
        if (self_val < SV_missval)
        {
            if ((type == STAT_MIN && self_val == result) ||
                (type == STAT_MAX && self_val == result))
            {
                /*
                    Self equals the min/max - need to find second-best.
                    Query left and right of self separately.
                */
                size_t self_rel = self_idx - g_start;
                double left_result, right_result;

                if (type == STAT_MIN)
                {
                    left_result =
                        (self_rel > l) ? crangestat_query_range_min(st, l, self_rel) : DBL_MAX;
                    right_result = (self_rel + 1 < r)
                                       ? crangestat_query_range_min(st, self_rel + 1, r)
                                       : DBL_MAX;
                    result = (left_result < right_result) ? left_result : right_result;
                    if (result >= DBL_MAX - 1.0)
                        return SV_missval;
                }
                else
                {
                    left_result =
                        (self_rel > l) ? crangestat_query_range_max(st, l, self_rel) : -DBL_MAX;
                    right_result = (self_rel + 1 < r)
                                       ? crangestat_query_range_max(st, self_rel + 1, r)
                                       : -DBL_MAX;
                    result = (left_result > right_result) ? left_result : right_result;
                    if (result <= -DBL_MAX + 1.0)
                        return SV_missval;
                }
            }
        }
    }

    return result;
}

void crangestat_simd_sum_minmax(const double *data, size_t start, size_t end, double *out_sum,
                                double *out_sum2, double *out_min, double *out_max, size_t *out_n)
{
    const double miss = SV_missval;
    double sum = 0.0, sum2 = 0.0;
    double minval = DBL_MAX, maxval = -DBL_MAX;
    size_t n = 0;
    size_t i = start;

#if CTOOLS_HAS_AVX2
    /* AVX2: process 4 doubles at a time */
    if (end - start >= 8)
    {
        __m256d vsum = _mm256_setzero_pd();
        __m256d vsum2 = _mm256_setzero_pd();
        __m256d vmin = _mm256_set1_pd(DBL_MAX);
        __m256d vmax = _mm256_set1_pd(-DBL_MAX);
        __m256d vmiss = _mm256_set1_pd(miss);

        for (; i + 4 <= end; i += 4)
        {
            __m256d v = _mm256_loadu_pd(&data[i]);
            __m256d mask = ctools_valid_mask_avx2(v, vmiss);

            /* Masked operations */
            __m256d v_masked = _mm256_and_pd(v, mask);
            vsum = _mm256_add_pd(vsum, v_masked);
            vsum2 = _mm256_add_pd(vsum2, _mm256_mul_pd(v_masked, v_masked));

            /* Min/max with mask */
            __m256d vmin_cand = _mm256_blendv_pd(vmin, v, mask);
            __m256d vmax_cand = _mm256_blendv_pd(vmax, v, mask);
            vmin = _mm256_min_pd(vmin, vmin_cand);
            vmax = _mm256_max_pd(vmax, vmax_cand);

            /* Count non-missing */
            n += (size_t)ctools_count_valid_avx2(mask);
        }

        /* Horizontal reduction */
        sum = ctools_hsum_avx2(vsum);
        sum2 = ctools_hsum_avx2(vsum2);
        minval = ctools_hmin_avx2(vmin);
        maxval = ctools_hmax_avx2(vmax);
    }
#elif CTOOLS_HAS_NEON
    /* NEON: process 2 doubles at a time */
    if (end - start >= 4)
    {
        float64x2_t vsum = vdupq_n_f64(0.0);
        float64x2_t vsum2 = vdupq_n_f64(0.0);
        float64x2_t vmin = vdupq_n_f64(DBL_MAX);
        float64x2_t vmax = vdupq_n_f64(-DBL_MAX);
        float64x2_t vmiss = vdupq_n_f64(miss);

        for (; i + 2 <= end; i += 2)
        {
            float64x2_t v = vld1q_f64(&data[i]);
            uint64x2_t mask = ctools_valid_mask_neon(v, vmiss);

            /* Count non-missing */
            n += ctools_count_valid_neon(mask);

            /* Masked operations using bit select */
            float64x2_t zero = vdupq_n_f64(0.0);
            float64x2_t v_masked = vbslq_f64(mask, v, zero);
            vsum = vaddq_f64(vsum, v_masked);
            vsum2 = vaddq_f64(vsum2, vmulq_f64(v_masked, v_masked));

            /* Min/max */
            float64x2_t vmin_cand = vbslq_f64(mask, v, vmin);
            float64x2_t vmax_cand = vbslq_f64(mask, v, vmax);
            vmin = vminq_f64(vmin, vmin_cand);
            vmax = vmaxq_f64(vmax, vmax_cand);
        }

        /* Horizontal reduction */
        sum = ctools_hsum_neon(vsum);
        sum2 = ctools_hsum_neon(vsum2);
        minval = ctools_hmin_neon(vmin);
        maxval = ctools_hmax_neon(vmax);
    }
#endif

    /* Scalar tail */
    for (; i < end; i++)
    {
        double val = data[i];
        if (val < miss)
        {
            sum += val;
            sum2 += val * val;
            if (val < minval)
                minval = val;
            if (val > maxval)
                maxval = val;
            n++;
        }
    }

    *out_sum = sum;
    *out_sum2 = sum2;
    *out_min = minval;
    *out_max = maxval;
    *out_n = n;
}

double crangestat_compute_window_stat_simple(stat_type type, const double *data, size_t win_start,
                                             size_t win_end, size_t self_idx, int exclude_self)
{
    /* Window without rows (or inverted interval): missing, as in rangestat */
    if (win_end <= win_start)
        return SV_missval;
    if (type == STAT_OBS)
        return (double)(win_end - win_start);
    if (type == STAT_MISSING)
    {
        size_t present = 0;
        for (size_t i = win_start; i < win_end; i++)
        {
            if (!(exclude_self && i == self_idx) && data[i] < SV_missval)
                present++;
        }
        return (double)(win_end - win_start - present);
    }
    if (type == STAT_MEAN)
        return stable_window_mean(data, win_start, win_end, self_idx, exclude_self);
    /* rangestat's first/last retain endpoint missing values. excludeself
     * replaces the self row with ordinary missing; it does not remove it. */
    if (type == STAT_FIRST || type == STAT_LAST)
    {
        size_t endpoint = type == STAT_FIRST ? win_start : win_end - 1;
        return exclude_self && endpoint == self_idx ? SV_missval : data[endpoint];
    }
    if (type == STAT_SD || type == STAT_VARIANCE)
    {
        double var =
            crangestat_stable_window_variance(data, win_start, win_end, self_idx, exclude_self);
        return type == STAT_SD && var < SV_missval ? sqrt(var) : var;
    }
    const double miss = SV_missval;
    size_t n = 0;
    double sum = 0.0, sum2 = 0.0;
    double minval = DBL_MAX, maxval = -DBL_MAX;
    double first_val = miss, last_val = miss;

    /* Omit self before summation: adding a large excluded value and then
     * subtracting it can erase the entire sum of the retained rows. */
    int self_in_window = exclude_self && self_idx >= win_start && self_idx < win_end;
    if ((win_end - win_start) >= 8)
    {
        if (self_in_window) {
            double right_sum, right_sum2, right_min, right_max;
            size_t right_n;
            crangestat_simd_sum_minmax(data, win_start, self_idx,
                                      &sum, &sum2, &minval, &maxval, &n);
            crangestat_simd_sum_minmax(data, self_idx + 1, win_end,
                                      &right_sum, &right_sum2, &right_min, &right_max, &right_n);
            sum += right_sum;
            sum2 += right_sum2;
            minval = fmin(minval, right_min);
            maxval = fmax(maxval, right_max);
            n += right_n;
        } else {
            crangestat_simd_sum_minmax(data, win_start, win_end, &sum, &sum2, &minval, &maxval, &n);
        }

        /* Find first and last non-missing (still need sequential scan) */
        if (type == STAT_FIRST || type == STAT_FIRSTNM || type == STAT_LAST || type == STAT_LASTNM)
        {
            for (size_t i = win_start; i < win_end; i++)
            {
                if (exclude_self && i == self_idx)
                    continue;
                if (data[i] < miss)
                {
                    first_val = data[i];
                    break;
                }
            }
            for (size_t i = win_end; i > win_start; i--)
            {
                if (exclude_self && (i - 1) == self_idx)
                    continue;
                if (data[i - 1] < miss)
                {
                    last_val = data[i - 1];
                    break;
                }
            }
        }
    }
    else
    {
        /* Scalar path for small windows */
        for (size_t i = win_start; i < win_end; i++)
        {
            if (exclude_self && i == self_idx)
                continue;
            double val = data[i];
            if (val < miss)
            {
                if (n == 0)
                    first_val = val;
                last_val = val;
                sum += val;
                sum2 += val * val;
                if (val < minval)
                    minval = val;
                if (val > maxval)
                    maxval = val;
                n++;
            }
        }
    }

    if (n == 0)
    {
        /* rangestat: count and sum are 0 for a window whose rows are all
         * missing, and missing only when the window has no rows. */
        if (win_end > win_start && (type == STAT_COUNT || type == STAT_SUM))
            return 0.0;
        return SV_missval;
    }

    switch (type)
    {
    case STAT_COUNT:
        return (double)n;

    case STAT_SUM:
        return sum;

    case STAT_MEAN:
        return sum / (double)n;

    case STAT_MIN:
        return minval;

    case STAT_MAX:
        return maxval;

    case STAT_SD:
    case STAT_VARIANCE:
    {
        if (n < 2)
            return SV_missval;
        double mean = sum / (double)n;
        double var = (sum2 - sum * mean) / (double)(n - 1);
        if (var < 0.0)
            var = 0.0;
        return (type == STAT_SD) ? sqrt(var) : var;
    }

    case STAT_FIRST:
    case STAT_FIRSTNM:
        return first_val;

    case STAT_LAST:
    case STAT_LASTNM:
        return last_val;

    case STAT_SKEWNESS:
    {
        /* rangestat uses standardized population moments, which are defined
         * for two distinct values (no small-sample bias correction). */
        if (n < 2)
            return SV_missval;
        double mean = stable_window_mean(data, win_start, win_end, self_idx, exclude_self);
        /* Need second pass for higher moments */
        double m2 = 0.0, m3 = 0.0;
        for (size_t i = win_start; i < win_end; i++)
        {
            if (exclude_self && i == self_idx)
                continue;
            double val = data[i];
            if (val < miss)
            {
                double d = val - mean;
                m2 += d * d;
                m3 += d * d * d;
            }
        }
        m2 /= (double)n;
        m3 /= (double)n;
        if (m2 <= 0.0)
            return SV_missval;
        double sd = sqrt(m2);
        return m3 / (sd * sd * sd);
    }

    case STAT_KURTOSIS:
    {
        if (n < 2)
            return SV_missval;
        double mean = stable_window_mean(data, win_start, win_end, self_idx, exclude_self);
        /* Need second pass for higher moments */
        double m2 = 0.0, m4 = 0.0;
        for (size_t i = win_start; i < win_end; i++)
        {
            if (exclude_self && i == self_idx)
                continue;
            double val = data[i];
            if (val < miss)
            {
                double d = val - mean;
                double d2 = d * d;
                m2 += d2;
                m4 += d2 * d2;
            }
        }
        m2 /= (double)n;
        m4 /= (double)n;
        if (m2 <= 0.0)
            return SV_missval;
        return m4 / (m2 * m2);
    }

    default:
        return SV_missval;
    }
}

double crangestat_compute_window_stat_complex(stat_type type, const double *data, size_t win_start,
                                              size_t win_end, size_t self_idx, int exclude_self,
                                              double *work)
{
    const double miss = SV_missval;

    /* Extract non-missing values into work array */
    size_t n = 0;
    for (size_t i = win_start; i < win_end; i++)
    {
        if (exclude_self && i == self_idx)
            continue;
        double val = data[i];
        if (val < miss)
        {
            work[n++] = val;
        }
    }

    if (n == 0)
        return SV_missval;

    switch (type)
    {
    case STAT_MEDIAN:
        return crangestat_compute_percentile(work, n, 50.0);

    case STAT_IQR:
    {
        double p25 = crangestat_compute_percentile(work, n, 25.0);
        double p75 = crangestat_compute_percentile(work, n, 75.0);
        if (p25 >= miss || p75 >= miss)
            return SV_missval;
        return p75 - p25;
    }

    case STAT_P1:
        return crangestat_compute_percentile(work, n, 1.0);
    case STAT_P5:
        return crangestat_compute_percentile(work, n, 5.0);
    case STAT_P10:
        return crangestat_compute_percentile(work, n, 10.0);
    case STAT_P25:
        return crangestat_compute_percentile(work, n, 25.0);
    case STAT_P75:
        return crangestat_compute_percentile(work, n, 75.0);
    case STAT_P90:
        return crangestat_compute_percentile(work, n, 90.0);
    case STAT_P95:
        return crangestat_compute_percentile(work, n, 95.0);
    case STAT_P99:
        return crangestat_compute_percentile(work, n, 99.0);

    default:
        return SV_missval;
    }
}
