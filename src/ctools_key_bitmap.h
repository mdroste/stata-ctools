#ifndef CTOOLS_KEY_BITMAP_H
#define CTOOLS_KEY_BITMAP_H

#include <math.h>
#include "ctools_alloc.h"
#include "ctools_config.h"
#include "ctools_data.h"

typedef enum { CTOOLS_BITMAP_COUNT, CTOOLS_BITMAP_TAG, CTOOLS_BITMAP_GROUP } ctools_bitmap_op;

/* Count, tag or number one or two dense integer columns in observation order.
 * Missing, fractional and out-of-range keys request general grouping
 * (STATA_ERR_UNSUPPORTED_TYPE). Allocation failures propagate separately. */
static inline stata_retcode ctools_key_bitmap(const stata_data *data, size_t nk, int team,
                                              ctools_bitmap_op op, double *out, size_t *distinct)
{
    const size_t n = data->nobs;
    if (!n || !nk || nk > 2)
        return STATA_ERR_UNSUPPORTED_TYPE;
    double base[2] = {0, 0};
    size_t cells = 1, width = 1;
    for (size_t k = 0; k < nk; k++)
    {
        if (data->vars[k].type != STATA_TYPE_DOUBLE)
            return STATA_ERR_UNSUPPORTED_TYPE;
        const double *x = data->vars[k].data.dbl;
        if (x[0] != trunc(x[0]))
            return STATA_ERR_UNSUPPORTED_TYPE;
        int invalid = 0;
        double lo = x[0], hi = x[0];
#pragma omp parallel for schedule(static) num_threads(team) if (team > 1) \
    reduction(min : lo) reduction(max : hi) reduction(| : invalid)
        for (size_t i = 0; i < n; i++)
        {
            const double v = x[i];
            invalid |= v != trunc(v);
            if (v < lo) lo = v;
            if (v > hi) hi = v;
        }
        /* Differences between these integers are exactly representable.
         * Bound the product before converting to a cell number. */
        if (invalid || lo < INT32_MIN || hi > INT32_MAX || hi - lo >= (double)(n / cells))
            return STATA_ERR_UNSUPPORTED_TYPE;
        base[k] = lo;
        width = (size_t)(hi - lo) + 1;
        cells *= width;
    }

    const size_t words = (cells + 63) / 64;
    /* Keep frequently modified words on different cache lines. */
    const size_t stride = words < CACHE_LINE_SIZE / sizeof(uint64_t)
                              ? CACHE_LINE_SIZE / sizeof(uint64_t) : words;
    const int group = op == CTOOLS_BITMAP_GROUP;
    const int tag = op == CTOOLS_BITMAP_TAG;
    const size_t maps = (size_t)team + group;
    if (stride > CTOOLS_WORKSPACE_BUDGET / sizeof(uint64_t) / maps)
        return STATA_ERR_UNSUPPORTED_TYPE;
    uint64_t *bits = ctools_safe_calloc2(stride * maps, sizeof(*bits));
    if (!bits)
        return STATA_ERR_MEMORY;
    const double *x = data->vars[0].data.dbl;
    const double *y = nk == 2 ? data->vars[1].data.dbl : NULL;
    size_t count = 0;
    /* Each partition owns its bitmap. For tag(), replace it with the
     * union of earlier partitions before scanning its rows a second time.
     * Only the first occurrence in the whole sample then sees a clear bit. */
    const int prefix = tag && team > 1;
    uint64_t *before = bits + (size_t)team * stride;
    for (int pass = 0; pass <= (prefix || group); pass++)
    {
#pragma omp parallel for schedule(static) num_threads(team) if (team > 1)
        for (int t = 0; t < team; t++)
        {
            uint64_t *mine = bits + (size_t)t * stride;
            const size_t start = n * (size_t)t / team, end = n * (size_t)(t + 1) / team;
            for (size_t i = start; i < end; i++)
            {
                size_t cell = (size_t)(x[i] - base[0]);
                if (y)
                    cell = cell * width + (size_t)(y[i] - base[1]);
                uint64_t mask = UINT64_C(1) << (cell % 64);
                if (group && pass)
                {
                    /* Cells are in lexicographic order. Count the occupied
                     * cells preceding this one, including earlier words. */
                    const size_t j = cell / 64;
                    out[i] = (double)(before[j] + __builtin_popcountll(bits[j] & (mask - 1)) + 1);
                    continue;
                }
                uint64_t *word = &mine[cell / 64];
                if (tag && pass == prefix)
                    out[i] = (*word & mask) == 0;
                *word |= mask;
            }
        }
        if (pass)
            break;
#pragma omp parallel for schedule(static) num_threads(team) if (team > 1) reduction(+ : count)
        for (size_t j = 0; j < words; j++)
        {
            uint64_t seen = 0;
            for (int t = 0; t < team; t++)
            {
                uint64_t *word = &bits[(size_t)t * stride + j];
                uint64_t next = seen | *word;
                if (prefix)
                    *word = seen;
                seen = next;
            }
            if (group)
                bits[j] = seen;
            else
                count += (size_t)__builtin_popcountll(seen);
        }
        if (group)
            for (size_t j = 0; j < words; j++)
            {
                before[j] = count;
                count += (size_t)__builtin_popcountll(bits[j]);
            }
    }
    free(bits);
    *distinct = count;
    return STATA_OK;
}
#endif
