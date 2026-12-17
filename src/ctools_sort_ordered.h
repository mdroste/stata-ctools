/*
    ctools_sort_ordered.h
    Is a key list already in order? The screen shared by csort and the sort
    dispatcher (ctools_sort_dispatch, for SORT_ALG_AUTO).

    Every numeric comparison uses the engines' sortable keys: -0 and +0 are
    equal, and Stata's missing codes . < .a < ... < .z keep their order.
    Strings compare by unsigned stored bytes, a NULL string as empty. Rows
    with equal keys are in order, so a stable sort would leave them where
    they are.

    The screen rejects ordinary shuffled data within its first 1,024 pairs,
    before any worker wakes. Appended observations often hold the only
    inversion, so the last 64 pairs are checked next. Only then is the middle
    scanned, shared across the configured team with at least
    MIN_OBS_PER_THREAD pairs per worker. Prefix, tail and middle cover every
    adjacent pair exactly once.

    The functions are static: each includer compiles its own copy, so native
    harnesses that include one module's source need no other module.
*/
#ifndef CTOOLS_SORT_ORDERED_H
#define CTOOLS_SORT_ORDERED_H

#include <stddef.h>
#include <stdint.h>
#include <string.h>
#include "ctools_data.h"
#include "ctools_config.h"
#include "ctools_convert.h"

/* Rows [start, end) of an order: 1 when order[i] == i throughout. A NULL
   order has nothing to check. */
static inline int ctools_sort_order_range_is_identity(const perm_idx_t *order, size_t start,
                                                      size_t end)
{
    if (order == NULL) return 1;
    for (size_t i = start; i < end; i++) {
        if (order[i] != (perm_idx_t)i) return 0;
    }
    return 1;
}

/* sort_vars holds one-based columns of data. Compare adjacent pairs whose
   right row lies in [start, end); start must be at least one. */
static inline int ctools_sort_key_range_is_ordered(const stata_data *data, const int *sort_vars,
                                                   size_t nsort, size_t start, size_t end)
{
    for (size_t i = start; i < end; i++) {
        for (size_t k = 0; k < nsort; k++) {
            const stata_variable *var = &data->vars[sort_vars[k] - 1];
            int cmp;
            if (var->type == STATA_TYPE_DOUBLE) {
                uint64_t left = ctools_double_to_sortable(var->data.dbl[i - 1]);
                uint64_t right = ctools_double_to_sortable(var->data.dbl[i]);
                cmp = (left > right) - (left < right);
            } else {
                const char *left = var->data.str[i - 1];
                const char *right = var->data.str[i];
                cmp = strcmp(left ? left : "", right ? right : "");
            }
            if (cmp > 0) return 0;
            if (cmp < 0) break;
        }
    }
    return 1;
}

/* Pairs whose right row lies in [start, end), and, with a non-NULL order,
   the order entries of those rows (and of row start - 1). */
static inline int ctools_sort_range_is_ordered(const stata_data *data, const int *sort_vars,
                                               size_t nsort, const perm_idx_t *order,
                                               size_t start, size_t end)
{
    return ctools_sort_order_range_is_identity(order, start - 1, end) &&
           ctools_sort_key_range_is_ordered(data, sort_vars, nsort, start, end);
}

/*
    1 when the rows of data are already in key order. With a non-NULL order,
    also 1 only when order is the identity permutation: an engine given that
    order and these keys would return it unchanged. sort_vars holds one-based
    columns; every key must be loaded (no NULL column).
*/
static inline int ctools_sort_keys_are_ordered(const stata_data *data, const int *sort_vars,
                                               size_t nsort, const perm_idx_t *order)
{
    const size_t nobs = data->nobs;
    if (nobs < 2) return ctools_sort_order_range_is_identity(order, 0, nobs);
    const size_t prefix_end = nobs < 1025 ? nobs : 1025;
    if (!ctools_sort_range_is_ordered(data, sort_vars, nsort, order, 1, prefix_end)) return 0;
    if (prefix_end == nobs) return 1;

    const size_t tail_start = nobs - prefix_end > 64 ? nobs - 64 : prefix_end;
    if (!ctools_sort_range_is_ordered(data, sort_vars, nsort, order, tail_start, nobs)) return 0;
    if (tail_start == prefix_end) return 1;

#ifdef _OPENMP
    const size_t remaining = tail_start - prefix_end;
    int threads = ctools_get_max_threads();
    if (remaining / MIN_OBS_PER_THREAD < (size_t)threads)
        threads = (int)(remaining / MIN_OBS_PER_THREAD);
    if (threads > 1) {
        int ordered = 1;
        #pragma omp parallel num_threads(threads) reduction(&:ordered)
        {
            const size_t team = (size_t)omp_get_num_threads();
            const size_t tid = (size_t)omp_get_thread_num();
            const size_t base = remaining / team, extra = remaining % team;
            const size_t start = prefix_end + tid * base + (tid < extra ? tid : extra);
            const size_t end = start + base + (tid < extra);
            /* Partition pair indices, rather than row ranges: the first pair
               of each worker still compares against its preceding row. */
            ordered &= ctools_sort_range_is_ordered(data, sort_vars, nsort, order, start, end);
        }
        return ordered;
    }
#endif
    return ctools_sort_range_is_ordered(data, sort_vars, nsort, order, prefix_end, tail_start);
}

#endif /* CTOOLS_SORT_ORDERED_H */
