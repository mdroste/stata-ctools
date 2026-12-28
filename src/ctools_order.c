#include <stdlib.h>
#include <string.h>
#include "ctools_order.h"
#include "ctools_order_numeric.h"
#include "ctools_config.h"

int ctools_compare_rows(const stata_data *a, size_t i, const int *ak,
                       const stata_data *b, size_t j, const int *bk, size_t nk)
{
    for (size_t k = 0; k < nk; k++) {
        const stata_variable *x = a->vars + ak[k], *y = b->vars + bk[k];
        int c;
        if (x->type == STATA_TYPE_STRING) c = strcmp(x->data.str[i], y->data.str[j]);
        else {
            double u = x->data.dbl[i], v = y->data.dbl[j];
            c = (u > v) - (u < v);
        }
        if (c) return c;
    }
    return 0;
}

size_t ctools_group_starts(const stata_data *d, const perm_idx_t *order,
                           const int *keys, size_t nkeys, size_t *starts)
{
    size_t n = d->nobs, ngroups = 0;
    for (size_t i = 0; i < n; i++) {
        if (i == 0 || ctools_compare_rows(d, order ? order[i - 1] : i - 1, keys,
                                          d, order ? order[i] : i, keys, nkeys))
            starts[ngroups++] = i;
    }
    starts[ngroups] = n;
    return ngroups;
}

size_t ctools_group_starts_parallel(const stata_data *d, const perm_idx_t *order,
                                  const int *keys, size_t nkeys, size_t *starts)
{
    size_t n = d->nobs;
    int threads = ctools_get_max_threads();
    if (n < 32768 || threads <= 1)
        return ctools_group_starts(d, order, keys, nkeys, starts);

    unsigned char *boundary = malloc(n);
    if (!boundary)
        return ctools_group_starts(d, order, keys, nkeys, starts);

    /* Each comparison reads the preceding row, including at worker boundaries.
     * No host callbacks or shared writes occur in this loop. */
    #pragma omp parallel for schedule(static) num_threads(threads)
    for (size_t i = 0; i < n; i++)
    {
        boundary[i] = i == 0 || ctools_compare_rows(d, order ? order[i - 1] : i - 1,
                                                   keys, d, order ? order[i] : i,
                                                   keys, nkeys) != 0;
    }
    size_t ngroups = 0;
    for (size_t i = 0; i < n; i++)
        if (boundary[i]) starts[ngroups++] = i;
    starts[ngroups] = n;
    free(boundary);
    return ngroups;
}


/* Locate a diagonal in a stable merge. Equal keys from the left run precede
 * keys from the right run. This lets the final, largest merge use every worker. */
static size_t merge_left(const stata_data *d, const int *keys, size_t nk,
                         const perm_idx_t *a, size_t na, const perm_idx_t *b,
                         size_t nb, size_t diagonal)
{
    size_t lo = diagonal > nb ? diagonal - nb : 0;
    size_t hi = diagonal < na ? diagonal : na;
    while (lo < hi) {
        size_t i = lo + (hi-lo)/2, j = diagonal-i;
        if (j && i < na && ctools_compare_rows(d, a[i], keys, d, b[j-1], keys, nk) <= 0)
            lo = i+1;
        else hi = i;
    }
    return lo;
}

stata_retcode ctools_order_stable(stata_data *d, const int *keys, size_t nk)
{
    size_t n = d->nobs;
    if (n < 2 || !nk) return STATA_OK;
    /* Sorted inputs are common for panel data and require no scratch space. */
    size_t i = 1;
    for (; i < n; i++)
        if (ctools_compare_rows(d, d->sort_order[i-1], keys, d, d->sort_order[i], keys, nk) > 0) break;
    if (i == n) return STATA_OK;
    perm_idx_t *tmp = malloc(n * sizeof(*tmp));
    if (!tmp) return STATA_ERR_MEMORY;
    int numeric = n >= CTOOLS_NUMERIC_ORDER_MIN;
    for (size_t k = 0; k < nk; k++)
        if (d->vars[keys[k]].type != STATA_TYPE_DOUBLE) numeric = 0;
    if (numeric) {
        stata_retcode rc = ctools_numeric_order(d, keys, nk, tmp);
        free(tmp);
        return rc;
    }
    perm_idx_t *src = d->sort_order, *dst = tmp;
    for (size_t width = 1; width < n; width *= 2) {
        size_t stride = width * 2, tile = stride < 8192 ? stride : 8192;
        #pragma omp parallel for schedule(static) num_threads(ctools_get_max_threads()) if(n > 32768)
        for (size_t start = 0; start < n; start += tile) {
            size_t base = start / stride * stride;
            size_t mid = base + width < n ? base + width : n;
            size_t end = base + stride < n ? base + stride : n;
            size_t stop = start + tile < end ? start + tile : end;
            size_t l = base + merge_left(d, keys, nk, src+base, mid-base, src+mid, end-mid, start-base);
            size_t r = mid + start - base - (l-base), out = start;
            while (out < stop && l < mid && r < end) {
                if (ctools_compare_rows(d, src[l], keys, d, src[r], keys, nk) <= 0)
                    dst[out++] = src[l++];
                else dst[out++] = src[r++];
            }
            while (out < stop && l < mid) dst[out++] = src[l++];
            while (out < stop && r < end) dst[out++] = src[r++];
        }
        perm_idx_t *swap = src; src = dst; dst = swap;
    }
    if (src != d->sort_order) memcpy(d->sort_order, src, n * sizeof(*src));
    free(tmp);
    return STATA_OK;
}
