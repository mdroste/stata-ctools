/*
    cegen_xtile.c
    xtile(): categories of a source by its quantiles within by-groups, and
    the percentiles of pctile() with altdef or weights()

    egenmore's xtile() (_gxtile.ado 2.1) runs _pctile over the nonmissing
    values of each group and then numbers each observation: 1 when x <= r1,
    k + 1 when x > rk. For cut points in ascending order that is

        category = 1 + #{k : r_k < x}

    which is also what Stata's xtile command assigns (it skips the numbers of
    repeated cut points the same way). With cutpoints(), the cut points are
    the nonmissing values of a variable over the whole dataset, as xtile
    takes them.

    _pctile's rules, checked against Stata 19.5 on 26,000 cases:

    - percentiles(p): h = (n*p)/100; x[m] and x[m+1] averaged when h is an
      integer m of at least 1 (to within |n*p - 100m| < 1e-15 * n*p),
      x[floor(h) + 1] otherwise, x[n] past the end. nquantiles(q) is the
      same rule on the exact fraction n*i/q.
    - altdef: h = ((n+1)*p)/100 (((n+1)*i)/q), j = floor(h), f = h - j;
      x[1] when j < 1, x[n] when j >= n, else (1-f)*x[j] + f*x[j+1].
    - aweights: the observations whose weight is positive, sorted by value;
      W their total, P = (W*p)/100 ((W*i)/q), C_j the running weight and j
      the first position with C_j >= P. With t = 1e-7*W: C_j == P, or C_j
      alone within t of P, averages x[j] and x[j+1]; C_(j-1) alone within t
      of P averages x[j-1] and x[j]; otherwise x[j]. (The summarize rule,
      see cineq_stats.c.) No positive weight gives missing cut points, so
      every observation of the group is in category 1.

    egenmore leaves the weights out of the sample: an observation with a
    missing or zero weight still gets its category. A negative weight among
    the nonmissing values stops the command, as _pctile does.

    Groups are independent: threads take runs of groups, gather a group's
    nonmissing values and select only the order statistics the cut points
    need. Weighted groups are sorted by a stable radix sort of the values
    (ties in data order, as the running weights need). One large group (no
    by-variables) is selected and sorted in parallel. When nquantiles() has
    many more cut points than a group has values, the repeated cut points are
    kept as runs, so a group costs O(n) instead of O(nquantiles).

    License: MIT
*/

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "ctools_alloc.h"
#include "ctools_config.h"
#include "ctools_convert.h"
#include "ctools_select.h"
#include "cegen_internal.h"

/* ---------------------------------------------------------------------------
   The cut points of one group
   --------------------------------------------------------------------------- */

typedef enum
{
    PICK_ONE = 0, /* x[a] */
    PICK_MEAN,    /* (x[a] + x[b]) / 2 */
    PICK_LINEAR   /* (1 - f) x[a] + f x[b] */
} pick_kind;

typedef struct
{
    pick_kind kind;
    size_t a, b; /* zero-based order statistics */
    double f;
} pick;

/* Order statistics needed for an unweighted percentile k (0 <= k < K) of n
 * values: the percentile's list value, or the fraction (k+1)/nq */
static pick pick_unweighted(const cegen_job *job, size_t n, size_t k)
{
    pick r = {PICK_ONE, n - 1, n - 1, 0.0};
    if (job->altdef)
    {
        double h;
        if (job->nlist)
            h = ((double)(n + 1) * job->list[k]) / 100.0;
        else
            h = (double)((long long)(n + 1) * (long long)(k + 1)) / (double)job->nq;
        const double j = floor(h);
        if (j < 1.0)
        {
            r.a = r.b = 0;
            return r;
        }
        if (j >= (double)n)
            return r;
        r.kind = PICK_LINEAR;
        r.a = (size_t)j - 1;
        r.b = (size_t)j;
        r.f = h - j;
        return r;
    }
    size_t j;
    int whole;
    if (job->nlist)
    {
        /* _pctile takes h as the integer m when |n*p - 100m| < 1e-15 * n*p
         * (fitted on 6,600 cases near integers; h == floor(h) misses some) */
        const double np = (double)n * job->list[k];
        const double h = np / 100.0;
        const double m = floor(h + 0.5);
        whole = m >= 1.0 && fabs(np - 100.0 * m) < 1e-15 * np;
        const double fj = whole ? m : floor(h);
        if (fj >= (double)n)
            return r;
        j = (size_t)fj;
    }
    else
    {
        const long long np = (long long)n * (long long)(k + 1);
        j = (size_t)(np / job->nq);
        whole = np % job->nq == 0;
        if (j >= n)
            return r;
    }
    if (whole && j >= 1)
    {
        r.kind = PICK_MEAN;
        r.a = j - 1;
        r.b = j;
    }
    else
        r.a = r.b = j;
    return r;
}

static double pick_value(const pick *p, const double *x)
{
    switch (p->kind)
    {
    case PICK_MEAN:
        return (x[p->a] + x[p->b]) / 2.0;
    case PICK_LINEAR:
        return (1.0 - p->f) * x[p->a] + p->f * x[p->b];
    default:
        return x[p->a];
    }
}

static void insertion_sort(double *a, size_t n)
{
    for (size_t i = 1; i < n; i++)
    {
        const double v = a[i];
        size_t j = i;
        while (j > 0 && a[j - 1] > v)
        {
            a[j] = a[j - 1];
            j--;
        }
        a[j] = v;
    }
}

/* Put the order statistics ranks[0..nr) (ascending, distinct, all within
 * [lo, hi)) of a in place: afterwards a[r] is the r-th smallest for each */
static void multiselect(double *a, size_t lo, size_t hi, const size_t *ranks, size_t nr)
{
    while (nr && hi > lo)
    {
        if (hi - lo <= 24)
        {
            insertion_sort(a + lo, hi - lo);
            return;
        }
        const size_t mid = nr / 2, r = ranks[mid];
        (void)ctools_quickselect_double(a + lo, hi - lo, r - lo);
        multiselect(a, lo, r, ranks, mid);
        lo = r + 1;
        ranks += mid + 1;
        nr -= mid + 1;
    }
}

/* ---------------------------------------------------------------------------
   Stable LSD radix sort of 64-bit keys with a 32-bit payload: 11-bit
   digits, passes whose digit is the same for every key skipped. Equal keys
   keep their order, so sorting (value key, position) gives the order of a
   comparison sort on (value, position).
   --------------------------------------------------------------------------- */

#define XT_RADIX_BITS 11
#define XT_RADIX_SIZE (1u << XT_RADIX_BITS)
#define XT_RADIX_PASSES 6
#define XT_RADIX_PAR_MIN ((size_t)1 << 16)

static void key_insertion(uint64_t *k, uint32_t *ix, size_t n)
{
    for (size_t i = 1; i < n; i++)
    {
        const uint64_t kv = k[i];
        const uint32_t iv = ix[i];
        size_t j = i;
        while (j > 0 && k[j - 1] > kv)
        {
            k[j] = k[j - 1];
            ix[j] = ix[j - 1];
            j--;
        }
        k[j] = kv;
        ix[j] = iv;
    }
}

static inline unsigned digit_of(uint64_t key, int pass)
{
    return (unsigned)((key >> (pass * XT_RADIX_BITS)) & (XT_RADIX_SIZE - 1));
}

/* Serial sort of k/ix (n entries) with buffers tk/tix of the same size */
static void radix_sort_serial(uint64_t *k, uint32_t *ix, size_t n, uint64_t *tk, uint32_t *tix,
                              size_t *count /* XT_RADIX_PASSES * XT_RADIX_SIZE */)
{
    if (n <= 48)
    {
        key_insertion(k, ix, n);
        return;
    }
    memset(count, 0, (size_t)XT_RADIX_PASSES * XT_RADIX_SIZE * sizeof(size_t));
    for (size_t i = 0; i < n; i++)
    {
        const uint64_t key = k[i];
        for (int p = 0; p < XT_RADIX_PASSES; p++)
            count[(size_t)p * XT_RADIX_SIZE + digit_of(key, p)]++;
    }
    uint64_t *sk = k, *dk = tk;
    uint32_t *si = ix, *di = tix;
    for (int p = 0; p < XT_RADIX_PASSES; p++)
    {
        size_t *c = count + (size_t)p * XT_RADIX_SIZE;
        if (c[digit_of(sk[0], p)] == n)
            continue;
        size_t sum = 0;
        for (unsigned b = 0; b < XT_RADIX_SIZE; b++)
        {
            const size_t v = c[b];
            c[b] = sum;
            sum += v;
        }
        for (size_t i = 0; i < n; i++)
        {
            const size_t at = c[digit_of(sk[i], p)]++;
            dk[at] = sk[i];
            di[at] = si[i];
        }
        uint64_t *swk = sk;
        sk = dk;
        dk = swk;
        uint32_t *swi = si;
        si = di;
        di = swi;
    }
    if (sk != k)
    {
        memcpy(k, sk, n * sizeof(uint64_t));
        memcpy(ix, si, n * sizeof(uint32_t));
    }
}

/* Parallel sort: per pass, thread t counts its slice and scatters it after
 * the slices of the threads before it, which keeps the sort stable */
static int radix_sort_parallel(uint64_t *k, uint32_t *ix, size_t n, uint64_t *tk, uint32_t *tix,
                               int threads)
{
    size_t *count = (size_t *)calloc((size_t)threads * XT_RADIX_SIZE, sizeof(size_t));
    size_t *global = (size_t *)calloc((size_t)XT_RADIX_PASSES * XT_RADIX_SIZE, sizeof(size_t));
    if (!count || !global)
    {
        free(count);
        free(global);
        return 0;
    }
    const size_t chunk = (n + (size_t)threads - 1) / (size_t)threads;

    /* every digit's global histogram in one pass, to skip constant digits */
    size_t *all = (size_t *)calloc((size_t)threads * XT_RADIX_PASSES * XT_RADIX_SIZE, sizeof(size_t));
    if (!all)
    {
        free(count);
        free(global);
        return 0;
    }
#pragma omp parallel for schedule(static, 1) num_threads(threads)
    for (int t = 0; t < threads; t++)
    {
        size_t *c = all + (size_t)t * XT_RADIX_PASSES * XT_RADIX_SIZE;
        const size_t lo = (size_t)t * chunk, hi = lo + chunk < n ? lo + chunk : n;
        for (size_t i = lo; i < hi; i++)
        {
            const uint64_t key = k[i];
            for (int p = 0; p < XT_RADIX_PASSES; p++)
                c[(size_t)p * XT_RADIX_SIZE + digit_of(key, p)]++;
        }
    }
    for (int t = 0; t < threads; t++)
        for (size_t b = 0; b < (size_t)XT_RADIX_PASSES * XT_RADIX_SIZE; b++)
            global[b] += all[(size_t)t * XT_RADIX_PASSES * XT_RADIX_SIZE + b];
    free(all);

    uint64_t *sk = k, *dk = tk;
    uint32_t *si = ix, *di = tix;
    for (int p = 0; p < XT_RADIX_PASSES; p++)
    {
        if (global[(size_t)p * XT_RADIX_SIZE + digit_of(sk[0], p)] == n)
            continue;
#pragma omp parallel for schedule(static, 1) num_threads(threads)
        for (int t = 0; t < threads; t++)
        {
            size_t *c = count + (size_t)t * XT_RADIX_SIZE;
            memset(c, 0, XT_RADIX_SIZE * sizeof(size_t));
            const size_t lo = (size_t)t * chunk, hi = lo + chunk < n ? lo + chunk : n;
            for (size_t i = lo; i < hi; i++)
                c[digit_of(sk[i], p)]++;
        }
        size_t sum = 0;
        for (unsigned b = 0; b < XT_RADIX_SIZE; b++)
            for (int t = 0; t < threads; t++)
            {
                size_t *c = count + (size_t)t * XT_RADIX_SIZE + b;
                const size_t v = *c;
                *c = sum;
                sum += v;
            }
#pragma omp parallel for schedule(static, 1) num_threads(threads)
        for (int t = 0; t < threads; t++)
        {
            size_t *c = count + (size_t)t * XT_RADIX_SIZE;
            const size_t lo = (size_t)t * chunk, hi = lo + chunk < n ? lo + chunk : n;
            for (size_t i = lo; i < hi; i++)
            {
                const size_t at = c[digit_of(sk[i], p)]++;
                dk[at] = sk[i];
                di[at] = si[i];
            }
        }
        uint64_t *swk = sk;
        sk = dk;
        dk = swk;
        uint32_t *swi = si;
        si = di;
        di = swi;
    }
    if (sk != k)
    {
        memcpy(k, sk, n * sizeof(uint64_t));
        memcpy(ix, si, n * sizeof(uint32_t));
    }
    free(count);
    free(global);
    return 1;
}

/* ---------------------------------------------------------------------------
   Per-thread scratch
   --------------------------------------------------------------------------- */

typedef struct
{
    double *values; /* the group's nonmissing values (then reordered) */
    double *wvals;  /* weighted: the weights of values[] */
    uint64_t *keys, *tkeys;
    uint32_t *ix, *tix;
    size_t *radix_count;
    size_t *ranks;
    pick *picks;
    double *cuts;
    size_t *runlen; /* runs: cut points before each run */
    size_t cap, kcap;
} xt_scratch;

static int scratch_values(xt_scratch *s, size_t count, int weighted)
{
    if (weighted && !s->radix_count)
    {
        s->radix_count = (size_t *)malloc((size_t)XT_RADIX_PASSES * XT_RADIX_SIZE * sizeof(size_t));
        if (!s->radix_count)
            return 0;
    }
    if (count <= s->cap)
        return 1;
    /* the first size as asked (one large group), doubling afterwards */
    size_t cap = s->cap ? s->cap : (count > 256 ? count : 256);
    while (cap < count)
        cap *= 2;
    double *v = (double *)realloc(s->values, cap * sizeof(double));
    if (!v)
        return 0;
    s->values = v;
    if (weighted)
    {
        double *w = (double *)realloc(s->wvals, cap * sizeof(double));
        if (!w)
            return 0;
        s->wvals = w;
        uint64_t *k1 = (uint64_t *)realloc(s->keys, cap * sizeof(uint64_t));
        if (!k1)
            return 0;
        s->keys = k1;
        uint64_t *k2 = (uint64_t *)realloc(s->tkeys, cap * sizeof(uint64_t));
        if (!k2)
            return 0;
        s->tkeys = k2;
        uint32_t *i1 = (uint32_t *)realloc(s->ix, cap * sizeof(uint32_t));
        if (!i1)
            return 0;
        s->ix = i1;
        uint32_t *i2 = (uint32_t *)realloc(s->tix, cap * sizeof(uint32_t));
        if (!i2)
            return 0;
        s->tix = i2;
    }
    s->cap = cap;
    return 1;
}

static int scratch_cuts(xt_scratch *s, size_t k)
{
    if (k <= s->kcap)
        return 1;
    size_t *ranks = (size_t *)realloc(s->ranks, 2 * k * sizeof(size_t));
    if (ranks)
        s->ranks = ranks;
    pick *picks = (pick *)realloc(s->picks, k * sizeof(pick));
    if (picks)
        s->picks = picks;
    double *cuts = (double *)realloc(s->cuts, k * sizeof(double));
    if (cuts)
        s->cuts = cuts;
    size_t *runlen = (size_t *)realloc(s->runlen, (k + 1) * sizeof(size_t));
    if (runlen)
        s->runlen = runlen;
    if (!ranks || !picks || !cuts || !runlen)
        return 0;
    s->kcap = k;
    return 1;
}

static void scratch_free(xt_scratch *s)
{
    free(s->values);
    free(s->wvals);
    free(s->keys);
    free(s->tkeys);
    free(s->ix);
    free(s->tix);
    free(s->radix_count);
    free(s->ranks);
    free(s->picks);
    free(s->cuts);
    free(s->runlen);
    memset(s, 0, sizeof(*s));
}

/* ---------------------------------------------------------------------------
   Selection of order statistics
   --------------------------------------------------------------------------- */

#define SELECT_PAR_MIN ((size_t)1 << 18)
#define SELECT_BITS 14
#define SELECT_SIZE ((size_t)1 << SELECT_BITS)

/* The values of the order statistics ranks[0..nr) (ascending, distinct) of
 * a[0..n) into out[0..nr), in parallel: one histogram of the leading bits
 * of the values' sort keys finds the bucket of each rank, the buckets
 * holding a rank are copied out and selected within. The order statistics
 * are values, so this gives what multiselect gives. 0 when it does not
 * apply (memory, or one bucket holding most values); a is then unchanged. */
static int select_parallel(const double *a, size_t n, const size_t *ranks, size_t nr,
                           double *out, int threads)
{
    if (n < SELECT_PAR_MIN || threads < 2 || !nr)
        return 0;
    const size_t chunk = (n + (size_t)threads - 1) / (size_t)threads;
    uint64_t kmin = UINT64_MAX, kmax = 0;
#pragma omp parallel for schedule(static) num_threads(threads) reduction(min : kmin) \
    reduction(max : kmax)
    for (size_t i = 0; i < n; i++)
    {
        const uint64_t key = ctools_double_to_sortable(a[i]);
        if (key < kmin)
            kmin = key;
        if (key > kmax)
            kmax = key;
    }
    const uint64_t span = kmax - kmin;
    int shift = 0;
    while (shift < 64 && (span >> shift) >= SELECT_SIZE)
        shift++;

    size_t *count = (size_t *)calloc((size_t)threads * SELECT_SIZE, sizeof(size_t));
    int *target = (int *)malloc(SELECT_SIZE * sizeof(int));
    if (!count || !target)
    {
        free(count);
        free(target);
        return 0;
    }
#pragma omp parallel for schedule(static, 1) num_threads(threads)
    for (int t = 0; t < threads; t++)
    {
        size_t *c = count + (size_t)t * SELECT_SIZE;
        const size_t lo = (size_t)t * chunk, hi = lo + chunk < n ? lo + chunk : n;
        for (size_t i = lo; i < hi; i++)
            c[(ctools_double_to_sortable(a[i]) - kmin) >> shift]++;
    }
    /* the target buckets (those holding a rank): where they go in buf, the
     * values below them, and their first rank */
    size_t *tfirst = (size_t *)malloc((nr + 1) * sizeof(size_t));
    size_t *tstart = (size_t *)malloc((nr + 1) * sizeof(size_t));
    size_t *tbelow = (size_t *)malloc(nr * sizeof(size_t));
    if (!tfirst || !tstart || !tbelow)
    {
        free(count);
        free(target);
        free(tfirst);
        free(tstart);
        free(tbelow);
        return 0;
    }
    for (size_t b = 0; b < SELECT_SIZE; b++)
        target[b] = -1;
    size_t ntarget = 0, total = 0, cum = 0, r = 0, largest = 0;
    for (size_t b = 0; b < SELECT_SIZE && r < nr; b++)
    {
        size_t cb = 0;
        for (int t = 0; t < threads; t++)
            cb += count[(size_t)t * SELECT_SIZE + b];
        if (r < nr && ranks[r] < cum + cb)
        {
            target[b] = (int)ntarget;
            tstart[ntarget] = total;
            tbelow[ntarget] = cum;
            tfirst[ntarget] = r;
            total += cb;
            if (cb > largest)
                largest = cb;
            while (r < nr && ranks[r] < cum + cb)
                r++;
            ntarget++;
        }
        cum += cb;
    }
    tstart[ntarget] = total;
    tfirst[ntarget] = r;
    double *buf = NULL;
    size_t *offs = NULL;
    int ok = r == nr && largest <= n / 2;
    if (ok)
    {
        buf = (double *)malloc((total ? total : 1) * sizeof(double));
        offs = (size_t *)malloc((size_t)threads * (ntarget ? ntarget : 1) * sizeof(size_t));
        ok = buf && offs;
    }
    if (ok)
    {
        /* thread t writes its share of target bucket g after threads < t */
        for (size_t g = 0; g < ntarget; g++)
            offs[g] = tstart[g];
        for (size_t b = 0; b < SELECT_SIZE; b++)
        {
            if (target[b] < 0)
                continue;
            const size_t g = (size_t)target[b];
            size_t at = tstart[g];
            for (int t = 0; t < threads; t++)
            {
                offs[(size_t)t * ntarget + g] = at;
                at += count[(size_t)t * SELECT_SIZE + b];
            }
        }
#pragma omp parallel for schedule(static, 1) num_threads(threads)
        for (int t = 0; t < threads; t++)
        {
            size_t *o = offs + (size_t)t * ntarget;
            const size_t lo = (size_t)t * chunk, hi = lo + chunk < n ? lo + chunk : n;
            for (size_t i = lo; i < hi; i++)
            {
                const int g = target[(ctools_double_to_sortable(a[i]) - kmin) >> shift];
                if (g >= 0)
                    buf[o[g]++] = a[i];
            }
        }
        /* select within each target bucket */
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
        for (size_t g = 0; g < ntarget; g++)
        {
            const size_t first = tfirst[g], last = tfirst[g + 1];
            size_t local[64];
            size_t *lr = last - first <= 64 ? local : (size_t *)malloc((last - first) * sizeof(size_t));
            if (!lr)
            {
                /* finish this bucket by sorting it */
                double *seg = buf + tstart[g];
                const size_t m = tstart[g + 1] - tstart[g];
                for (size_t q = first; q < last; q++)
                    out[q] = ctools_quickselect_double(seg, m, ranks[q] - tbelow[g]);
                continue;
            }
            for (size_t q = first; q < last; q++)
                lr[q - first] = ranks[q] - tbelow[g];
            double *seg = buf + tstart[g];
            multiselect(seg, 0, tstart[g + 1] - tstart[g], lr, last - first);
            for (size_t q = first; q < last; q++)
                out[q] = seg[lr[q - first]];
            if (lr != local)
                free(lr);
        }
    }
    free(buf);
    free(offs);
    free(count);
    free(target);
    free(tfirst);
    free(tstart);
    free(tbelow);
    return ok;
}

/* Shared by xtile's unweighted percentiles and cut's own quantile formula.
 * Only the requested entries are promised: parallel selection copies values
 * back to their ranks without partitioning the other entries of work. */
void cegen_select_ranks(double *work, size_t n, const size_t *ranks, size_t nr, int threads)
{
    if (!nr || !n)
        return;
    double *sel = threads > 1 && n >= SELECT_PAR_MIN
                      ? (double *)ctools_safe_malloc2(nr, sizeof(double)) : NULL;
    if (sel && select_parallel(work, n, ranks, nr, sel, threads))
    {
        for (size_t q = 0; q < nr; q++)
            work[ranks[q]] = sel[q];
    }
    else
        multiselect(work, 0, n, ranks, nr);
    free(sel);
}

/* The K unweighted cut points of the n values in work (reordered) */
static void cuts_unweighted(const cegen_job *job, double *work, size_t n, size_t K,
                            xt_scratch *s, int threads)
{
    size_t nr = 0;
    for (size_t k = 0; k < K; k++)
    {
        s->picks[k] = pick_unweighted(job, n, k);
        /* the picks ascend with k, so the ranks do too */
        const size_t a = s->picks[k].a, b = s->picks[k].b;
        if (!nr || s->ranks[nr - 1] < a)
            s->ranks[nr++] = a;
        if (b != a && s->ranks[nr - 1] < b)
            s->ranks[nr++] = b;
    }
    cegen_select_ranks(work, n, s->ranks, nr, threads);
    for (size_t k = 0; k < K; k++)
        s->cuts[k] = pick_value(&s->picks[k], work);
}

/* ---------------------------------------------------------------------------
   nquantiles() with many more cut points than values: the cut points as
   runs of equal picks. For n values, k + 1 = 1 .. K, j = floor(n(k+1)/q):
   the cut point is the mean of x[j-1], x[j] (zero-based) when n(k+1) is a
   multiple of q (the first k of its j), x[j] otherwise. At most 2n runs.
   --------------------------------------------------------------------------- */

static int runs_apply(const cegen_job *job, size_t n, size_t K)
{
    return !job->altdef && !job->nlist && !job->weighted && n > 0 && K > 2 * n + 2;
}

/* The runs into s->picks / s->runlen (cut points before each run), their
 * values into s->cuts; returns the number of runs (s needs 2n + 1) */
static size_t runs_build(const cegen_job *job, double *work, size_t n, size_t K, xt_scratch *s)
{
    const long long q = job->nq, nn = (long long)n;
    size_t m = 0, before = 0;
    for (long long j = 0; j < nn; j++)
    {
        /* k + 1 in [lo, hi]: floor(n(k+1)/q) == j */
        long long lo = (j * q + nn - 1) / nn;
        long long hi = ((j + 1) * q + nn - 1) / nn - 1;
        if (lo < 1)
            lo = 1;
        if (hi > (long long)K)
            hi = (long long)K;
        if (lo > hi)
            continue;
        if (j >= 1 && (j * q) % nn == 0)
        {
            /* lo == j*q/n: n(k+1) == j*q, the mean */
            pick p = {PICK_MEAN, (size_t)j - 1, (size_t)j, 0.0};
            s->picks[m] = p;
            s->runlen[m] = before;
            before += 1;
            m++;
            lo++;
        }
        if (lo <= hi)
        {
            pick p = {PICK_ONE, (size_t)j, (size_t)j, 0.0};
            s->picks[m] = p;
            s->runlen[m] = before;
            before += (size_t)(hi - lo + 1);
            m++;
        }
    }
    s->runlen[m] = before;
    size_t nr = 0;
    for (size_t r = 0; r < m; r++)
    {
        const size_t a = s->picks[r].a, b = s->picks[r].b;
        if (!nr || s->ranks[nr - 1] < a)
            s->ranks[nr++] = a;
        if (b != a && s->ranks[nr - 1] < b)
            s->ranks[nr++] = b;
    }
    multiselect(work, 0, n, s->ranks, nr);
    for (size_t r = 0; r < m; r++)
        s->cuts[r] = pick_value(&s->picks[r], work);
    return m;
}

/* ---------------------------------------------------------------------------
   Weighted cut points
   --------------------------------------------------------------------------- */

static int triple_cmp(const void *pa, const void *pb)
{
    const double *a = (const double *)pa, *b = (const double *)pb;
    if (a[0] < b[0])
        return -1;
    if (a[0] > b[0])
        return 1;
    return (a[2] > b[2]) - (a[2] < b[2]);
}

/* The K weighted cut points of the n values/weights (positive weights
 * only, in data order); sorted here by value, ties in data order */
static int cuts_weighted(const cegen_job *job, xt_scratch *s, size_t n, size_t K, int threads)
{
    const double miss = SV_missval;
    double *cuts = s->cuts;
    if (!n)
    {
        for (size_t k = 0; k < K; k++)
            cuts[k] = miss;
        return 1;
    }
    const double *xv = s->values, *wv = s->wvals;
    const uint32_t *ord = NULL;
    double *triples = NULL;
    if (n <= (size_t)UINT32_MAX)
    {
        for (size_t i = 0; i < n; i++)
        {
            s->keys[i] = ctools_double_to_sortable(xv[i]);
            s->ix[i] = (uint32_t)i;
        }
        if (!(threads > 1 && n >= XT_RADIX_PAR_MIN &&
              radix_sort_parallel(s->keys, s->ix, n, s->tkeys, s->tix, threads)))
            radix_sort_serial(s->keys, s->ix, n, s->tkeys, s->tix, s->radix_count);
        ord = s->ix;
    }
    else
    {
        /* beyond 32-bit positions: a comparison sort on (value, position) */
        triples = (double *)ctools_safe_malloc2(n, 3 * sizeof(double));
        if (!triples)
            return 0;
        for (size_t i = 0; i < n; i++)
        {
            triples[3 * i] = xv[i];
            triples[3 * i + 1] = wv[i];
            triples[3 * i + 2] = (double)i;
        }
        qsort(triples, n, 3 * sizeof(double), triple_cmp);
    }
#define XAT(r) (ord ? xv[ord[r]] : triples[3 * (r)])
#define WAT(r) (ord ? wv[ord[r]] : triples[3 * (r) + 1])
    double W = 0.0;
    for (size_t i = 0; i < n; i++)
        W += WAT(i);
    const double tol = 1e-7 * W;
    size_t j = 0;
    double C = WAT(0), Cprev = 0.0;
    for (size_t k = 0; k < K; k++)
    {
        const double P = job->nlist ? (W * job->list[k]) / 100.0
                                    : (W * (double)(k + 1)) / (double)job->nq;
        while (C < P && j + 1 < n)
        {
            Cprev = C;
            j++;
            C += WAT(j);
        }
        const double xj = XAT(j);
        const int near_j = C - P < tol, near_prev = P - Cprev < tol;
        if (j + 1 < n && (C == P || (near_j && !near_prev)))
            cuts[k] = (xj + XAT(j + 1)) / 2.0;
        else if (j > 0 && near_prev && !near_j)
            cuts[k] = (XAT(j - 1) + xj) / 2.0;
        else
            cuts[k] = xj;
    }
#undef XAT
#undef WAT
    free(triples);
    return 1;
}

/* 1 when c[0..K) never decreases (missing values sort last) */
static int cuts_ascend(const double *c, size_t K)
{
    for (size_t k = 1; k < K; k++)
        if (c[k] < c[k - 1])
            return 0;
    return 1;
}

/* The category of x: 1 + #{k : c_k < x} for ascending cut points, and
 * egenmore's 1 + max{k : x > c_k} otherwise */
static inline double category(double x, const double *c, size_t K, int ascend)
{
    if (ascend)
    {
        size_t lo = 0, hi = K;
        while (lo < hi)
        {
            const size_t mid = lo + (hi - lo) / 2;
            if (c[mid] < x)
                lo = mid + 1;
            else
                hi = mid;
        }
        return (double)(lo + 1);
    }
    size_t last = 0;
    for (size_t k = 0; k < K; k++)
        if (x > c[k])
            last = k + 1;
    return (double)(last + 1);
}

/* The same over runs: m ascending run values c, before[r] cut points
 * before run r (before[m] = K) */
static inline double category_runs(double x, const double *c, const size_t *before, size_t m)
{
    size_t lo = 0, hi = m;
    while (lo < hi)
    {
        const size_t mid = lo + (hi - lo) / 2;
        if (c[mid] < x)
            lo = mid + 1;
        else
            hi = mid;
    }
    return (double)(before[lo] + 1);
}

/* ---------------------------------------------------------------------------
   One group: rows at positions first .. first+count-1 of order
   --------------------------------------------------------------------------- */

typedef struct
{
    const cegen_job *job;
    const double *x;
    const double *w;        /* weights, or NULL */
    size_t K;               /* cut points per group */
    int pctile;             /* pctile(): the cut point is the result */
    int negative;           /* set when a negative weight is met */
} xt_plan;

/* How the cut points of a group came out */
typedef struct
{
    const double *c;      /* ascending values (runs), or the K cut points */
    const size_t *before; /* runs: cut points before each run; NULL otherwise */
    size_t m;             /* runs, or K */
    int ascend;
} xt_cuts;

#define ROW(j) (order ? (size_t)order[first + (j)] : first + (j))

/* Gather the group's nonmissing values (and positive weights) into s;
 * returns the count, or (size_t)-1 when out of memory */
static size_t group_gather(xt_plan *plan, const perm_idx_t *order, size_t first, size_t count,
                           xt_scratch *s, int threads)
{
    const double miss = SV_missval;
    const double *x = plan->x, *w = plan->w;
    if (!scratch_values(s, count, w != NULL))
        return (size_t)-1;
    size_t n = 0;
    if (w)
    {
        for (size_t j = 0; j < count; j++)
        {
            const size_t i = ROW(j);
            if (!(x[i] < miss) || !(w[i] < miss))
                continue;
            if (w[i] < 0.0)
            {
                plan->negative = 1;
                continue;
            }
            if (w[i] == 0.0)
                continue;
            s->values[n] = x[i];
            s->wvals[n] = w[i];
            n++;
        }
        return n;
    }
    if (!order && threads > 1 && count >= SELECT_PAR_MIN)
    {
        /* one large group: count each slice, then copy in parallel */
        const size_t chunk = (count + (size_t)threads - 1) / (size_t)threads;
        size_t *at = (size_t *)calloc((size_t)threads + 1, sizeof(size_t));
        if (at)
        {
#pragma omp parallel for schedule(static, 1) num_threads(threads)
            for (int t = 0; t < threads; t++)
            {
                const size_t lo = first + (size_t)t * chunk;
                const size_t hi = lo + chunk < first + count ? lo + chunk : first + count;
                size_t c = 0;
                for (size_t i = lo; i < hi; i++)
                    c += x[i] < miss;
                at[t + 1] = c;
            }
            for (int t = 0; t < threads; t++)
                at[t + 1] += at[t];
#pragma omp parallel for schedule(static, 1) num_threads(threads)
            for (int t = 0; t < threads; t++)
            {
                const size_t lo = first + (size_t)t * chunk;
                const size_t hi = lo + chunk < first + count ? lo + chunk : first + count;
                size_t o = at[t];
                /* write only values: a slice's end is the next one's start */
                for (size_t i = lo; i < hi; i++)
                    if (x[i] < miss)
                        s->values[o++] = x[i];
            }
            n = at[threads];
            free(at);
            return n;
        }
    }
    for (size_t j = 0; j < count; j++)
    {
        const double v = x[ROW(j)];
        s->values[n] = v;
        n += v < miss;
    }
    return n;
}

/* The cut points of the group; 0 when out of memory */
static int group_cuts(xt_plan *plan, const perm_idx_t *order, size_t first, size_t count,
                      xt_scratch *s, int threads, xt_cuts *out)
{
    const double miss = SV_missval;
    const size_t K = plan->K;
    const size_t n = group_gather(plan, order, first, count, s, threads);
    if (n == (size_t)-1)
        return 0;
    if (!plan->pctile && runs_apply(plan->job, n, K))
    {
        if (!scratch_cuts(s, 2 * n + 1))
            return 0;
        const size_t m = runs_build(plan->job, s->values, n, K, s);
        if (cuts_ascend(s->cuts, m))
        {
            out->c = s->cuts;
            out->before = s->runlen;
            out->m = m;
            out->ascend = 1;
            return 1;
        }
        /* not ascending (a mean that overflowed): every cut point */
    }
    if (!scratch_cuts(s, K))
        return 0;
    if (plan->w)
    {
        if (!cuts_weighted(plan->job, s, n, K, threads))
            return 0;
    }
    else if (n)
        cuts_unweighted(plan->job, s->values, n, K, s, threads);
    else
        for (size_t k = 0; k < K; k++)
            s->cuts[k] = miss;
    out->c = s->cuts;
    out->before = NULL;
    out->m = K;
    out->ascend = cuts_ascend(s->cuts, K);
    return 1;
}

static inline double cut_category(double x, const xt_cuts *c)
{
    return c->before ? category_runs(x, c->c, c->before, c->m)
                     : category(x, c->c, c->m, c->ascend);
}

static int group_eval(xt_plan *plan, const perm_idx_t *order, size_t first, size_t count,
                      double *out, xt_scratch *s)
{
    const double miss = SV_missval;
    const double *x = plan->x;
    xt_cuts cuts;
    if (!group_cuts(plan, order, first, count, s, 1, &cuts))
        return 0;
    if (plan->pctile)
    {
        /* pctile(): one value for the group, missing without values */
        for (size_t j = 0; j < count; j++)
            out[ROW(j)] = cuts.c[0];
        return 1;
    }
    for (size_t j = 0; j < count; j++)
    {
        const size_t i = ROW(j);
        out[i] = x[i] < miss ? cut_category(x[i], &cuts) : miss;
    }
    return 1;
}

#undef ROW

static void fill_value(double *out, size_t n, double value)
{
#pragma omp parallel for schedule(static) num_threads(cegen_threads_for(n))
    for (size_t i = 0; i < n; i++)
        out[i] = value;
}

/* ---------------------------------------------------------------------------
   cutpoints(): the nonmissing values of a variable, over all observations
   --------------------------------------------------------------------------- */

static int double_cmp(const void *pa, const void *pb)
{
    const double a = *(const double *)pa, b = *(const double *)pb;
    return (a > b) - (a < b);
}

static stata_retcode read_cutpoints(int var, double **cuts_out, size_t *ncuts_out)
{
    const size_t nobs = (size_t)SF_nobs();
    double *c = (double *)ctools_safe_malloc2(nobs ? nobs : 1, sizeof(double));
    if (!c)
        return STATA_ERR_MEMORY;
    size_t m = 0;
    for (size_t i = 0; i < nobs; i++)
    {
        double v;
        if (SF_vdata(var, (ST_int)(i + 1), &v))
        {
            free(c);
            return STATA_ERR_STATA_READ;
        }
        if (!SF_is_missing(v))
            c[m++] = v;
    }
    qsort(c, m, sizeof(double), double_cmp);
    *cuts_out = c;
    *ncuts_out = m;
    return STATA_OK;
}

static stata_retcode all_missing_result(cegen_result *result, size_t n)
{
    result->num = (double *)ctools_safe_aligned_alloc2(CACHE_LINE_SIZE, n ? n : 1, sizeof(double));
    if (!result->num)
        return STATA_ERR_MEMORY;
    for (size_t i = 0; i < n; i++)
        result->num[i] = SV_missval;
    return STATA_OK;
}

/* ---------------------------------------------------------------------------
   Entry point
   --------------------------------------------------------------------------- */

stata_retcode cegen_xtile_run(const cegen_job *job, stata_data *data, cegen_result *result,
                              cegen_report *report)
{
    const size_t n = data->nobs;
    const int pctile = job->fn == CEGEN_FN_PCTILE;
    const size_t want_src = 1 + (job->weighted ? 1 : 0);
    if (job->nsrc != want_src)
        return STATA_ERR_INVALID_INPUT;
    for (size_t j = 0; j < job->nsrc; j++)
        if (data->vars[j].type != STATA_TYPE_DOUBLE)
            return STATA_ERR_UNSUPPORTED_TYPE;

    /* pctile(): one cut point, the percentile p() */
    cegen_job one;
    if (pctile)
    {
        one = *job;
        one.list = (double *)&job->p;
        one.nlist = 1;
        job = &one;
    }

    xt_plan plan;
    memset(&plan, 0, sizeof(plan));
    plan.job = job;
    plan.x = data->vars[0].data.dbl;
    plan.w = job->weighted ? data->vars[1].data.dbl : NULL;
    plan.pctile = pctile;
    plan.K = pctile ? 1 : job->nlist ? job->nlist : (size_t)(job->nq - 1);
    if (!pctile && !job->cutvar && !job->nlist && job->nq < 2)
        return STATA_ERR_INVALID_INPUT;

    if (job->cutvar)
    {
        /* xtile: no nonmissing value in the sample stops it before the cut
         * points are read ("no observations") */
        const double miss = SV_missval;
        const double *x = plan.x;
        size_t any = 0;
        for (size_t i = 0; i < n && !any; i++)
            any = x[i] < miss;
        if (!any)
        {
            report->all_missing = 2;
            return all_missing_result(result, n);
        }
        double *fixed = NULL;
        size_t m = 0;
        stata_retcode rc = read_cutpoints(job->cutvar, &fixed, &m);
        if (rc != STATA_OK)
            return rc;
        if (!m)
        {
            /* xtile: cutpoints() all missing */
            free(fixed);
            report->all_missing = 1;
            return all_missing_result(result, n);
        }
        result->num =
            (double *)ctools_safe_aligned_alloc2(CACHE_LINE_SIZE, n ? n : 1, sizeof(double));
        if (!result->num)
        {
            free(fixed);
            return STATA_ERR_MEMORY;
        }
        double *out = result->num;
        /* cutpoints() do not depend on the group: every row at once */
#pragma omp parallel for schedule(static) num_threads(cegen_threads_for(n))
        for (size_t i = 0; i < n; i++)
            out[i] = x[i] < miss ? category(x[i], fixed, m, 1) : miss;
        free(fixed);
        report->ngroups = n ? 1 : 0;
        if (job->nby && job->verbose)
        {
            /* the number of groups, for the timing breakdown only */
            cegen_groups groups;
            rc = cegen_groups_build(data, job->nsrc, job->nby, 0, &groups);
            report->ngroups = groups.ngroups;
            cegen_groups_free(&groups);
            return rc;
        }
        return STATA_OK;
    }

    result->num = (double *)ctools_safe_aligned_alloc2(CACHE_LINE_SIZE, n ? n : 1, sizeof(double));
    if (!result->num)
        return STATA_ERR_MEMORY;
    double *out = result->num;

    if (!job->nby)
    {
        /* One group: gathering, selection and sorting in parallel when it
         * is large, the categories in parallel */
        report->ngroups = n ? 1 : 0;
        xt_scratch s;
        memset(&s, 0, sizeof(s));
        xt_cuts cuts;
        int ok = group_cuts(&plan, NULL, 0, n, &s, cegen_threads_for(n), &cuts);
        if (ok)
        {
            const double miss = SV_missval;
            const double *x = plan.x;
            if (pctile)
                fill_value(out, n, cuts.c[0]);
            else
            {
#pragma omp parallel for schedule(static) num_threads(cegen_threads_for(n))
                for (size_t i = 0; i < n; i++)
                    out[i] = x[i] < miss ? cut_category(x[i], &cuts) : miss;
            }
        }
        scratch_free(&s);
        report->bad_groups = (size_t)plan.negative;
        return ok ? STATA_OK : STATA_ERR_MEMORY;
    }

    cegen_groups groups;
    stata_retcode rc = cegen_groups_build(data, job->nsrc, job->nby, CEGEN_GROUPS_RUNS, &groups);
    if (rc != STATA_OK)
    {
        cegen_groups_free(&groups);
        return rc;
    }
    report->ngroups = groups.ngroups;

    int threads = cegen_threads_for(n);
    if ((size_t)threads > groups.ngroups)
        threads = groups.ngroups ? (int)groups.ngroups : 1;
    {
        /* each thread holds about 64 bytes per cut point (runs: per value of
         * its largest group): keep many cut points within 1 GB */
        double need = (double)plan.K;
        if (!pctile && !job->altdef && !job->nlist && !job->weighted &&
            need > 2.0 * (double)groups.max_count + 2.0)
            need = 2.0 * (double)groups.max_count + 2.0;
        const double per_thread = 64.0 * need;
        const double budget = 1024.0 * 1024.0 * 1024.0;
        if (per_thread * threads > budget)
        {
            const double fit = floor(budget / per_thread);
            threads = fit >= 1.0 ? (fit < threads ? (int)fit : threads) : 1;
        }
    }
    const size_t max_chunks = (size_t)threads * 8;
    size_t *cuts = (size_t *)malloc((max_chunks + 1) * sizeof(size_t));
    if (!cuts)
    {
        cegen_groups_free(&groups);
        return STATA_ERR_MEMORY;
    }
    const size_t nchunks = cegen_groups_chunks(&groups, max_chunks, cuts);
    int failed = 0, negative = 0;

#pragma omp parallel num_threads(threads) if (threads > 1) reduction(| : negative)
    {
        xt_scratch s;
        memset(&s, 0, sizeof(s));
        xt_plan local = plan;
#pragma omp for schedule(dynamic, 1)
        for (size_t c = 0; c < nchunks; c++)
        {
            int stop;
#pragma omp atomic read
            stop = failed;
            if (stop)
                continue;
            for (size_t g = cuts[c]; g < cuts[c + 1]; g++)
            {
                const size_t first = groups.starts[g];
                const size_t count = groups.starts[g + 1] - first;
                if (!group_eval(&local, groups.order, first, count, out, &s))
                {
#pragma omp atomic write
                    failed = 1;
                    break;
                }
            }
        }
        negative |= local.negative;
        scratch_free(&s);
    }
    free(cuts);
    cegen_groups_free(&groups);
    report->bad_groups = (size_t)negative;
    return failed ? STATA_ERR_MEMORY : STATA_OK;
}
