/*
 * ctools_sort_weighted.h
 * Values sorted together with their weights
 *
 * A stable merge sort of (value, weight) pairs for weighted percentiles
 * (ccollapse, csummarize). Values must not be NaN. The callers share nothing
 * else: each has the percentile rule of the command it replaces.
 */
#ifndef CTOOLS_SORT_WEIGHTED_H
#define CTOOLS_SORT_WEIGHTED_H

#include <stddef.h>
#include <string.h>

typedef struct
{
    double x, w;
} ctools_wpair;

/* The order of the pairs: by value, and equal values by weight (collapse's) */
static inline int ctools_wpair_before(const ctools_wpair *a, const ctools_wpair *b)
{
    return a->x < b->x || (a->x == b->x && a->w < b->w);
}

/* Stable merge sort of pairs by value, then weight, from sorted runs of
 * width `width` in a; tmp holds n pairs */
static inline void ctools_wpair_merge_runs(ctools_wpair *a, ctools_wpair *tmp, size_t n,
                                           size_t width)
{
    ctools_wpair *src = a, *dst = tmp;
    for (; width < n; width *= 2)
    {
        for (size_t lo = 0; lo < n; lo += 2 * width)
        {
            size_t mid = lo + width < n ? lo + width : n;
            size_t hi = lo + 2 * width < n ? lo + 2 * width : n;
            size_t l = lo, r = mid, out = lo;
            while (l < mid && r < hi)
                dst[out++] = ctools_wpair_before(&src[r], &src[l]) ? src[r++] : src[l++];
            while (l < mid)
                dst[out++] = src[l++];
            while (r < hi)
                dst[out++] = src[r++];
        }
        ctools_wpair *swap = src;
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
static inline void ctools_wpair_sort(ctools_wpair *a, ctools_wpair *tmp, size_t n)
{
    enum { WPAIR_RUN = 16, WPAIR_CACHE_BLOCK = 16384 };
    for (size_t lo = 0; lo < n; lo += WPAIR_RUN)
    {
        size_t hi = lo + WPAIR_RUN < n ? lo + WPAIR_RUN : n;
        for (size_t i = lo + 1; i < hi; i++)
        {
            ctools_wpair key = a[i];
            size_t j = i;
            while (j > lo && ctools_wpair_before(&key, &a[j - 1]))
            {
                a[j] = a[j - 1];
                j--;
            }
            a[j] = key;
        }
    }
    if (n <= WPAIR_CACHE_BLOCK)
    {
        ctools_wpair_merge_runs(a, tmp, n, WPAIR_RUN);
        return;
    }
    for (size_t lo = 0; lo < n; lo += WPAIR_CACHE_BLOCK)
    {
        size_t len = lo + WPAIR_CACHE_BLOCK < n ? WPAIR_CACHE_BLOCK : n - lo;
        ctools_wpair_merge_runs(a + lo, tmp + lo, len, WPAIR_RUN);
    }
    ctools_wpair_merge_runs(a, tmp, n, WPAIR_CACHE_BLOCK);
}

#endif /* CTOOLS_SORT_WEIGHTED_H */
