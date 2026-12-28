#ifndef CTOOLS_ORDER_NUMERIC_H
#define CTOOLS_ORDER_NUMERIC_H

#include <stdlib.h>
#include <string.h>
#include "ctools_types.h"
#include "ctools_config.h"

/* Same dispatch threshold for borrowed columns and the data sorter. */
#define CTOOLS_NUMERIC_ORDER_MIN 32768

static inline stata_retcode ctools_numeric_order(stata_data *d, const int *keys, size_t nk,
                                  perm_idx_t *tmp)
{
    size_t n = d->nobs;
    int nt = ctools_get_openmp_threads();
    if ((size_t)nt > (n + 16383) / 16384) nt = (int)((n + 16383) / 16384);
    uint64_t *bits = malloc(n * sizeof(*bits));
    size_t *hist = malloc((size_t)nt * 256 * sizeof(*hist));
    if (!bits || !hist) { free(bits); free(hist); return STATA_ERR_MEMORY; }
    perm_idx_t *src = d->sort_order, *dst = tmp;
    /* LSD over both columns and bytes gives a stable lexicographic order. */
    for (size_t k = nk; k-- > 0;) {
        const double *x = d->vars[keys[k]].data.dbl;
        uint64_t first = ctools_double_to_sortable(x[0]), varying = 0;
        #pragma omp parallel for num_threads(nt) reduction(|:varying)
        for (size_t i = 0; i < n; i++) {
            bits[i] = ctools_double_to_sortable(x[i]);
            varying |= bits[i] ^ first;
        }
        for (unsigned shift = 0; shift < 64; shift += 8) {
            if (!((varying >> shift) & 255)) continue;
            #pragma omp parallel num_threads(nt)
            {
                int tid = 0, team = 1;
                #ifdef _OPENMP
                tid = omp_get_thread_num(); team = omp_get_num_threads();
                #endif
                size_t begin = n * (size_t)tid / team, end = n * (size_t)(tid+1) / team;
                size_t *h = hist + (size_t)tid * 256;
                memset(h, 0, 256 * sizeof(*h));
                for (size_t i = begin; i < end; i++) h[(bits[src[i]] >> shift) & 255]++;
                #pragma omp barrier
                #pragma omp single
                {
                    size_t offset = 0;
                    for (size_t b = 0; b < 256; b++) {
                        for (int t = 0; t < team; t++) {
                            size_t *v = hist + (size_t)t * 256 + b, count = *v;
                            *v = offset; offset += count;
                        }
                    }
                }
                for (size_t i = begin; i < end; i++) {
                    perm_idx_t row = src[i];
                    dst[h[(bits[row] >> shift) & 255]++] = row;
                }
            }
            perm_idx_t *swap = src; src = dst; dst = swap;
        }
    }
    if (src != d->sort_order) memcpy(d->sort_order, src, n * sizeof(*src));
    free(bits); free(hist);
    return STATA_OK;
}

/* Borrow one column and return owned row indices. The caller can keep
 * its small-sample and low-memory fallback when no order is returned. */
static inline perm_idx_t *ctools_numeric_indices(const double *values, size_t n)
{
    if (n < CTOOLS_NUMERIC_ORDER_MIN || n > SIZE_MAX / sizeof(uint64_t))
        return NULL;
    perm_idx_t *order = malloc(n * sizeof(*order));
    if (!order) return NULL;
    int sorted = 1;
    order[0] = 0;
    for (size_t i = 1; i < n; i++) {
        order[i] = (perm_idx_t)i;
        if (values[i] < values[i-1]) sorted = 0;
    }
    if (sorted) return order;

    stata_variable column = {0};
    column.type = STATA_TYPE_DOUBLE;
    column.data.dbl = (double *)values;
    stata_data d = {0};
    d.nobs = n;
    d.nvars = 1;
    d.vars = &column;
    d.sort_order = order;
    int key = 0;
    perm_idx_t *tmp = malloc(n * sizeof(*tmp));
    if (!tmp || ctools_numeric_order(&d, &key, 1, tmp) != STATA_OK) {
        free(order);
        order = NULL;
    }
    free(tmp);
    return order;
}

#endif
