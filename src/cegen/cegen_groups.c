/*
    cegen_groups.c
    By-groups of the loaded sample

    The groups are Stata's by-groups: runs of equal key values, each missing
    code its own group, strings compared by their bytes. Their representation
    depends on the keys and the requested result:

    - data already in key order (the usual panel layout): one parallel pass
      over neighbouring rows, no permutation at all;
    - numeric keys in any order: the shared parallel remap of the HDFE
      commands numbers the groups without sorting (dense integer codes by a
      direct table, anything else by hash partitions), and one stable
      counting pass turns the numbers into runs when a function needs them;
    - repeated string or mixed keys can use ordered ranks directly or form
      stable runs with the same counting pass;
    - the remaining unordered keys use the stable sorts of csort.

    In every case the rows of a group come in observation order, so sums
    accumulate in the same order on every run and for any thread count.

    License: MIT
*/

#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "ctools_alloc.h"
#include "ctools_config.h"
#include "ctools_order.h"
#include "ctools_group.h"
#include "hdfe/hdfe_remap.h"
#include "cegen_internal.h"

int cegen_threads_for(size_t n)
{
    const size_t useful = n / 8192;
    return useful < 2 ? 1 : ctools_workspace_threads(ctools_get_openmp_threads(), useful, 0);
}

int cegen_rows_sorted(const stata_data *data, const int *keys, size_t nkeys)
{
    const size_t n = data->nobs;
    if (n < 2 || !nkeys)
        return 1;
    int unsorted = 0;
    /* One numeric key is the common case and vectorizes as a plain scan */
    if (nkeys == 1 && data->vars[keys[0]].type == STATA_TYPE_DOUBLE)
    {
        const double *x = data->vars[keys[0]].data.dbl;
#pragma omp parallel for schedule(static) reduction(| : unsorted) num_threads(cegen_threads_for(n))
        for (size_t i = 1; i < n; i++)
            unsorted |= (x[i - 1] > x[i]);
        return !unsorted;
    }
    /* Blocks let a worker stop comparing once any block has found disorder */
    const size_t block = 8192, nblocks = (n - 1 + block - 1) / block;
#pragma omp parallel for schedule(dynamic, 4) reduction(| : unsorted) num_threads(cegen_threads_for(n))
    for (size_t b = 0; b < nblocks; b++)
    {
        if (unsorted)
            continue;
        const size_t first = 1 + b * block, stop = first + block < n ? first + block : n;
        for (size_t i = first; i < stop; i++)
        {
            if (ctools_compare_rows(data, i - 1, keys, data, i, keys, nkeys) > 0)
            {
                unsorted = 1;
                break;
            }
        }
    }
    return !unsorted;
}

void cegen_groups_free(cegen_groups *groups)
{
    if (!groups)
        return;
    free(groups->starts);
    free(groups->owned_order);
    free(groups->ids);
    free(groups->rank);
    free(groups->first);
    memset(groups, 0, sizeof(*groups));
}

/*
    Number the groups of numeric keys without sorting: ids[row] in
    1 .. *ngroups. One key is one remap; further keys are folded in one at a
    time, the pair (group so far, level of the next key) being remapped as
    one exact integer. Returns STATA_ERR_UNSUPPORTED_TYPE when that integer
    would not be exact (the caller sorts instead).
*/
static stata_retcode groups_number(const stata_data *data, size_t first_key, size_t nkeys,
                                   ST_int **ids_out, size_t *ngroups)
{
    const size_t n = data->nobs;
    const ST_int rows = (ST_int)n;
    ST_int *ids = (ST_int *)ctools_safe_malloc2(n, sizeof(ST_int));
    ST_int *next = NULL;
    double *pair = NULL;
    ST_int levels = 0;
    stata_retcode rc = STATA_OK;

    if (!ids)
        return STATA_ERR_MEMORY;
    if (hdfe_remap_levels(data->vars[first_key].data.dbl, rows, ids, &levels) != 0)
        rc = STATA_ERR_MEMORY;
    for (size_t k = 1; k < nkeys && rc == STATA_OK; k++)
    {
        ST_int levels_k = 0;
        if (!next)
        {
            next = (ST_int *)ctools_safe_malloc2(n, sizeof(ST_int));
            pair = (double *)ctools_safe_malloc2(n, sizeof(double));
            if (!next || !pair)
            {
                rc = STATA_ERR_MEMORY;
                break;
            }
        }
        if (hdfe_remap_levels(data->vars[first_key + k].data.dbl, rows, next, &levels_k) != 0)
        {
            rc = STATA_ERR_MEMORY;
            break;
        }
        if ((double)levels * (double)levels_k > 0x1p53)
        {
            rc = STATA_ERR_UNSUPPORTED_TYPE;
            break;
        }
        const double width = (double)levels_k;
#pragma omp parallel for schedule(static) num_threads(cegen_threads_for(n))
        for (size_t i = 0; i < n; i++)
            pair[i] = (double)(ids[i] - 1) * width + (double)(next[i] - 1);
        if (hdfe_remap_levels(pair, rows, ids, &levels) != 0)
            rc = STATA_ERR_MEMORY;
    }
    free(next);
    free(pair);
    if (rc != STATA_OK)
    {
        free(ids);
        return rc;
    }
    *ids_out = ids;
    *ngroups = (size_t)levels;
    return STATA_OK;
}

/* Numeric remapping returns one-based IDs. The string grouper returns
 * zero-based lexicographic ranks. Both can feed the same stable scatter. */
static inline size_t row_group(const cegen_groups *groups, size_t row)
{
    return groups->rank ? (size_t)groups->rank[row] : (size_t)groups->ids[row] - 1;
}

/*
    The same stable counting sort with threads: each takes a contiguous range
    of rows, counts its rows of every group, and writes them after the rows
    of the same group held by the threads before it, in row order. The
    result is the serial sort's. Needs a count per thread and group, so it is
    used only when those counts are small next to the rows. Returns 0 when
    it did not run (the caller sorts serially).
*/
static int groups_runs_parallel(const cegen_groups *groups, size_t n, size_t ngroups, size_t *starts,
                                perm_idx_t *order, size_t *max_count_out)
{
#ifndef _OPENMP
    (void)groups;
    (void)n;
    (void)ngroups;
    (void)starts;
    (void)order;
    (void)max_count_out;
    return 0;
#else
    int threads = cegen_threads_for(n);
    if (threads < 2 || ngroups * (size_t)threads > n / 4)
        return 0;
    size_t *count = (size_t *)ctools_safe_calloc2((size_t)threads * ngroups, sizeof(size_t));
    if (!count)
        return 0;
#pragma omp parallel num_threads(threads)
    {
        /* the rows are shared by the team OpenMP gives, at most threads */
        const size_t team = (size_t)omp_get_num_threads();
        const size_t t = (size_t)omp_get_thread_num();
        const size_t base = n / team, extra = n % team;
        const size_t lo = t * base + (t < extra ? t : extra);
        const size_t hi = lo + base + (t < extra);
        size_t *mine = count + t * ngroups;
        for (size_t i = lo; i < hi; i++)
            mine[row_group(groups, i)]++;
#pragma omp barrier
#pragma omp single
        {
            /* group g of thread t starts after group g of the threads before */
            size_t total = 0, max_count = 0;
            for (size_t g = 0; g < ngroups; g++)
            {
                starts[g] = total;
                size_t group_rows = 0;
                for (size_t s = 0; s < team; s++)
                {
                    size_t c = count[s * ngroups + g];
                    count[s * ngroups + g] = total + group_rows;
                    group_rows += c;
                }
                if (group_rows > max_count)
                    max_count = group_rows;
                total += group_rows;
            }
            starts[ngroups] = total;
            *max_count_out = max_count;
        }
        for (size_t i = lo; i < hi; i++)
            order[mine[row_group(groups, i)]++] = (perm_idx_t)i;
    }
    free(count);
    return 1;
#endif
}

/* Runs from group numbers: a stable counting sort of the rows */
static stata_retcode groups_runs_from_ids(size_t n, cegen_groups *groups)
{
    const size_t ngroups = groups->ngroups;
    size_t *starts = (size_t *)ctools_safe_calloc2(ngroups + 1, sizeof(size_t));
    perm_idx_t *order = (perm_idx_t *)ctools_safe_malloc2(n ? n : 1, sizeof(perm_idx_t));
    if (!starts || !order)
    {
        free(starts);
        free(order);
        return STATA_ERR_MEMORY;
    }
    size_t parallel_max = 0;
    if (groups_runs_parallel(groups, n, ngroups, starts, order, &parallel_max))
    {
        groups->starts = starts;
        groups->owned_order = order;
        groups->order = order;
        groups->max_count = parallel_max;
        return STATA_OK;
    }
    size_t *cursor = (size_t *)ctools_safe_malloc2(ngroups ? ngroups : 1, sizeof(size_t));
    if (!cursor)
    {
        free(starts);
        free(order);
        return STATA_ERR_MEMORY;
    }
    for (size_t i = 0; i < n; i++)
        starts[row_group(groups, i) + 1]++;
    size_t max_count = 0;
    for (size_t g = 0; g < ngroups; g++)
    {
        if (starts[g + 1] > max_count)
            max_count = starts[g + 1];
        starts[g + 1] += starts[g];
        cursor[g] = starts[g];
    }
    /* rows in ascending order within each group */
    for (size_t i = 0; i < n; i++)
        order[cursor[row_group(groups, i)]++] = (perm_idx_t)i;
    free(cursor);
    groups->starts = starts;
    groups->owned_order = order;
    groups->order = order;
    groups->max_count = max_count;
    return STATA_OK;
}

stata_retcode cegen_groups_build(stata_data *data, size_t first_key, size_t nkeys, int flags,
                                 cegen_groups *groups)
{
    const size_t n = data->nobs;
    memset(groups, 0, sizeof(*groups));

    if (!nkeys || n == 0)
    {
        groups->starts = (size_t *)malloc(2 * sizeof(size_t));
        if (!groups->starts)
            return STATA_ERR_MEMORY;
        groups->ngroups = n ? 1 : 0;
        groups->starts[0] = 0;
        groups->starts[1] = n;
        groups->max_count = n;
        return STATA_OK;
    }

    int *keys = (int *)malloc(nkeys * sizeof(int));
    if (!keys)
        return STATA_ERR_MEMORY;
    for (size_t k = 0; k < nkeys; k++)
        keys[k] = (int)(first_key + k);

    stata_retcode rc = STATA_OK;
    const perm_idx_t *order = NULL;
    const int sorted = cegen_rows_sorted(data, keys, nkeys);
    if (!sorted && !(flags & CEGEN_GROUPS_KEY_ORDER))
    {
        /* Numeric keys: number the groups instead of sorting the rows */
        int numeric = 1;
        for (size_t k = 0; k < nkeys; k++)
            numeric &= data->vars[first_key + k].type == STATA_TYPE_DOUBLE;
        if (numeric)
        {
            rc = groups_number(data, first_key, nkeys, &groups->ids, &groups->ngroups);
            const size_t team = (size_t)cegen_threads_for(n);
            const int parallel_moments = (flags & CEGEN_GROUPS_MOMENTS) && team >= 4 &&
                groups->ngroups >= team && groups->ngroups * team <= n / 4;
            if (rc == STATA_OK && ((flags & CEGEN_GROUPS_RUNS) || parallel_moments))
                rc = groups_runs_from_ids(n, groups);
            if (rc != STATA_ERR_UNSUPPORTED_TYPE)
            {
                free(keys);
                if (rc != STATA_OK)
                    cegen_groups_free(groups);
                return rc;
            }
            rc = STATA_OK; /* too many key combinations to number: sort */
        }
        else
        {
            /* benchmarks/profiles.do has 1,000 string pairs at 25M rows.
             * Ranking the pairs takes about 0.07 s versus 1.59 s to group
             * by sorting all rows on Apple Silicon. */
            stata_data view = *data;
            view.vars += first_key;
            view.nvars = nkeys;
            rc = ctools_group_try_rank(&view, nkeys, cegen_threads_for(n), &groups->rank,
                                       &groups->first, &groups->ngroups);
            if (rc != STATA_OK || groups->rank)
            {
                /* Statistics on string by-groups formerly consumed runs in
                 * stable key order. Keep their accumulation and tie order. */
                if (rc == STATA_OK && ((flags & CEGEN_GROUPS_RUNS) || !(flags & CEGEN_GROUPS_RANKS)))
                {
                    rc = groups_runs_from_ids(n, groups);
                    free(groups->rank);
                    free(groups->first);
                    groups->rank = NULL;
                    groups->first = NULL;
                }
                free(keys);
                return rc;
            }
        }
    }
    if (!sorted)
    {
        rc = ctools_data_ensure_sort_order(data);
        if (rc == STATA_OK)
        {
            /* The sorter takes one-based columns, the run detector zero-based. */
            for (size_t k = 0; k < nkeys; k++)
                keys[k]++;
            rc = ctools_sort_dispatch(data, keys, nkeys, SORT_ALG_AUTO);
            for (size_t k = 0; k < nkeys; k++)
                keys[k]--;
        }
        if (rc != STATA_OK)
        {
            free(keys);
            return rc;
        }
        order = data->sort_order;
    }
    size_t *starts = ctools_safe_malloc2(n + 1, sizeof(*starts));
    if (!starts)
    {
        free(keys);
        return STATA_ERR_MEMORY;
    }
    size_t ngroups = ctools_group_starts_parallel(data, order, keys, nkeys, starts);
    size_t max_count = 0;
    for (size_t g = 0; g < ngroups; g++)
    {
        size_t count = starts[g + 1] - starts[g];
        if (count > max_count)
            max_count = count;
    }
    size_t *trimmed = (size_t *)realloc(starts, (ngroups + 1) * sizeof(size_t));
    groups->starts = trimmed ? trimmed : starts;
    groups->ngroups = ngroups;
    groups->order = order;
    groups->max_count = max_count;
    free(keys);
    return STATA_OK;
}

size_t cegen_groups_chunks(const cegen_groups *groups, size_t max_chunks, size_t *cuts)
{
    const size_t ngroups = groups->ngroups;
    if (!ngroups || !max_chunks)
    {
        cuts[0] = 0;
        return 0;
    }
    const size_t n = groups->starts[ngroups];
    size_t want = max_chunks < ngroups ? max_chunks : ngroups;
    size_t nchunks = 0;
    cuts[0] = 0;
    for (size_t c = 1; c < want; c++)
    {
        /* the first group that starts at or after row c * n / want */
        const size_t target = (size_t)(((unsigned long long)n * c) / want);
        size_t lo = cuts[nchunks] + 1, hi = ngroups;
        while (lo < hi)
        {
            size_t mid = lo + (hi - lo) / 2;
            if (groups->starts[mid] < target)
                lo = mid + 1;
            else
                hi = mid;
        }
        if (lo >= ngroups)
            break;
        cuts[++nchunks] = lo;
    }
    cuts[++nchunks] = ngroups;
    return nchunks;
}
