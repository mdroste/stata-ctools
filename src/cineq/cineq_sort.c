/*
 * cineq_sort.c
 *
 * Each segment's keys in ascending order, stably, with an optional 32-bit
 * payload (the row each value came from).
 *
 * Keys are monotone images of doubles (ci_key). A segment is sorted by an
 * LSD radix sort over the bytes in which its keys differ: the OR and AND of
 * the keys show which bytes are constant, and those passes are skipped
 * (incomes rounded to whole units leave the low mantissa bytes zero, so a
 * typical income column needs four or five passes, not eight). Segments of
 * up to 32 keys use insertion.
 *
 * Many segments are sorted in parallel, one segment per worker. A segment
 * too large for that (no by(), or a few large groups) is split first: a
 * parallel stable scatter on the 16 bits below the keys' common prefix into
 * buckets of about equal size, which the workers then sort on their own.
 * Every path yields the unique stable order, so the result does not depend
 * on the number of threads.
 */

#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "cineq_internal.h"
#include "ctools_cancel.h"

#define CI_INSERTION_MAX 32
#define CI_BIG_MIN ((size_t)1 << 20)
#define CI_MSD_BITS 16
#define CI_MSD_BUCKETS ((size_t)1 << CI_MSD_BITS)

static void ci_insertion(uint64_t *k, uint32_t *ix, size_t n)
{
    for (size_t i = 1; i < n; i++)
    {
        uint64_t key = k[i];
        uint32_t v = ix ? ix[i] : 0;
        size_t j = i;
        while (j > 0 && k[j - 1] > key)
        {
            k[j] = k[j - 1];
            if (ix)
                ix[j] = ix[j - 1];
            j--;
        }
        k[j] = key;
        if (ix)
            ix[j] = v;
    }
}

/* Stable LSD radix sort of k[0..n) (and ix) over the bytes set in diff.
 * tk/tix are scratch of n elements. The result is in k/ix. */
static void ci_lsd_diff(uint64_t *k, uint32_t *ix, size_t n, uint64_t *tk, uint32_t *tix,
                        uint64_t diff)
{
    uint64_t *src = k, *dst = tk;
    uint32_t *si = ix, *di = tix;
    size_t counts[256];
    for (int byte = 0; byte < 8; byte++)
    {
        const int shift = 8 * byte;
        if (!((diff >> shift) & 0xFF))
            continue;
        memset(counts, 0, sizeof(counts));
        for (size_t i = 0; i < n; i++)
            counts[(src[i] >> shift) & 0xFF]++;
        size_t at = 0;
        for (int b = 0; b < 256; b++)
        {
            size_t c = counts[b];
            counts[b] = at;
            at += c;
        }
        if (ix)
        {
            for (size_t i = 0; i < n; i++)
            {
                size_t d = counts[(src[i] >> shift) & 0xFF]++;
                dst[d] = src[i];
                di[d] = si[i];
            }
        }
        else
        {
            for (size_t i = 0; i < n; i++)
                dst[counts[(src[i] >> shift) & 0xFF]++] = src[i];
        }
        uint64_t *t = src;
        src = dst;
        dst = t;
        uint32_t *u = si;
        si = di;
        di = u;
    }
    if (src != k)
    {
        memcpy(k, src, n * sizeof(*k));
        if (ix)
            memcpy(ix, si, n * sizeof(*ix));
    }
}

static void ci_sort_small(uint64_t *k, uint32_t *ix, size_t n, uint64_t *tk, uint32_t *tix)
{
    if (n <= 1)
        return;
    if (n <= CI_INSERTION_MAX)
    {
        ci_insertion(k, ix, n);
        return;
    }
    uint64_t o = 0, a = ~UINT64_C(0);
    for (size_t i = 0; i < n; i++)
    {
        o |= k[i];
        a &= k[i];
    }
    if (o == a)
        return;
    ci_lsd_diff(k, ix, n, tk, tix, o ^ a);
}

/*
    One large segment with a team: a stable scatter into buckets of about
    equal size on the 16 bits below the common prefix, then each bucket on
    its own. The result is in k/ix.
*/
static stata_retcode ci_sort_big(uint64_t *k, uint32_t *ix, size_t n, uint64_t *tk,
                                 uint32_t *tix, int threads)
{
    uint64_t o = 0, a = ~UINT64_C(0);
    #pragma omp parallel for schedule(static) num_threads(threads) reduction(|: o) reduction(&: a)
    for (size_t i = 0; i < n; i++)
    {
        o |= k[i];
        a &= k[i];
    }
    uint64_t diff = o ^ a;
    if (!diff)
        return STATA_OK;
    int hb = 63;
    while (!((diff >> hb) & 1))
        hb--;
    const int shift = hb >= CI_MSD_BITS - 1 ? hb - (CI_MSD_BITS - 1) : 0;

    const int team = threads;
    uint32_t *hist = calloc((size_t)team * CI_MSD_BUCKETS, sizeof(*hist));
    uint16_t *super = malloc(CI_MSD_BUCKETS * sizeof(*super));
    if (!hist || !super)
    {
        free(hist);
        free(super);
        return STATA_ERR_MEMORY;
    }

    #pragma omp parallel for schedule(static, 1) num_threads(team)
    for (int t = 0; t < team; t++)
    {
        uint32_t *h = hist + (size_t)t * CI_MSD_BUCKETS;
        size_t lo = n * (size_t)t / (size_t)team, hi = n * (size_t)(t + 1) / (size_t)team;
        for (size_t i = lo; i < hi; i++)
            h[(k[i] >> shift) & (CI_MSD_BUCKETS - 1)]++;
    }

    /* Buckets merge into super-buckets of about n / (8 team) keys, cut only
     * between buckets, at most 65535 of them */
    size_t target = n / ((size_t)team * 8) + 1, nsuper = 0, run = 0;
    for (size_t b = 0; b < CI_MSD_BUCKETS; b++)
    {
        size_t total = 0;
        for (int t = 0; t < team; t++)
            total += hist[(size_t)t * CI_MSD_BUCKETS + b];
        if (run >= target && total && nsuper < 65534)
        {
            nsuper++;
            run = 0;
        }
        super[b] = (uint16_t)nsuper;
        run += total;
    }
    nsuper++;

    size_t *offsets = calloc((size_t)team * nsuper, sizeof(*offsets));
    size_t *sstart = malloc((nsuper + 1) * sizeof(*sstart));
    if (!offsets || !sstart)
    {
        free(offsets);
        free(sstart);
        free(hist);
        free(super);
        return STATA_ERR_MEMORY;
    }
    for (size_t b = 0; b < CI_MSD_BUCKETS; b++)
        for (int t = 0; t < team; t++)
            offsets[(size_t)t * nsuper + super[b]] += hist[(size_t)t * CI_MSD_BUCKETS + b];
    size_t at = 0;
    for (size_t s = 0; s < nsuper; s++)
    {
        sstart[s] = at;
        for (int t = 0; t < team; t++)
        {
            size_t c = offsets[(size_t)t * nsuper + s];
            offsets[(size_t)t * nsuper + s] = at;
            at += c;
        }
    }
    sstart[nsuper] = n;
    free(hist);

    #pragma omp parallel for schedule(static, 1) num_threads(team)
    for (int t = 0; t < team; t++)
    {
        size_t *off = offsets + (size_t)t * nsuper;
        size_t lo = n * (size_t)t / (size_t)team, hi = n * (size_t)(t + 1) / (size_t)team;
        for (size_t i = lo; i < hi; i++)
        {
            size_t d = off[super[(k[i] >> shift) & (CI_MSD_BUCKETS - 1)]]++;
            tk[d] = k[i];
            if (ix)
                tix[d] = ix[i];
        }
    }
    free(offsets);
    free(super);
    if (ctools_cancel_requested())
    {
        free(sstart);
        return STATA_ERR_CANCELLED;
    }

    /* Each super-bucket in tk, with k as its scratch; then back to k */
    #pragma omp parallel for schedule(dynamic, 1) num_threads(team)
    for (size_t s = 0; s < nsuper; s++)
    {
        size_t lo = sstart[s], len = sstart[s + 1] - lo;
        ci_sort_small(tk + lo, ix ? tix + lo : NULL, len, k + lo, ix ? ix + lo : NULL);
    }
    free(sstart);
    #pragma omp parallel for schedule(static) num_threads(team)
    for (size_t i = 0; i < n; i++)
    {
        k[i] = tk[i];
        if (ix)
            ix[i] = tix[i];
    }
    return STATA_OK;
}

stata_retcode ci_sort_segments(uint64_t *keys, uint32_t *idx, const size_t *starts,
                               size_t nsegments, uint64_t *scratch_keys, uint32_t *scratch_idx,
                               int threads)
{
    if (threads < 1)
        threads = 1;
    const size_t total = starts[nsegments];
    /* A segment is sorted by the whole team when it is large and the other
     * segments could not keep the team busy */
    size_t big = threads > 1 ? total / (2 * (size_t)threads) : (size_t)-1;
    if (big < CI_BIG_MIN)
        big = CI_BIG_MIN;
    size_t nsmall = 0;
    for (size_t s = 0; s < nsegments; s++)
    {
        size_t lo = starts[s], len = starts[s + 1] - lo;
        if (threads > 1 && len >= big)
        {
            stata_retcode rc = ci_sort_big(keys + lo, idx ? idx + lo : NULL, len,
                                           scratch_keys + lo, idx ? scratch_idx + lo : NULL,
                                           threads);
            if (rc != STATA_OK)
                return rc;
        }
        else
            nsmall++;
    }
    if (!nsmall)
        return STATA_OK;
    int team = threads;
    if ((size_t)team > nsmall)
        team = (int)nsmall;
    #pragma omp parallel for schedule(dynamic, 16) num_threads(team) if (team > 1 && total >= 65536)
    for (size_t s = 0; s < nsegments; s++)
    {
        size_t lo = starts[s], len = starts[s + 1] - lo;
        if (threads > 1 && len >= big)
            continue;
        ci_sort_small(keys + lo, idx ? idx + lo : NULL, len, scratch_keys + lo,
                      idx ? scratch_idx + lo : NULL);
    }
    return ctools_cancel_requested() ? STATA_ERR_CANCELLED : STATA_OK;
}
