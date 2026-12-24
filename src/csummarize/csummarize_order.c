/*
 * csummarize_order.c
 *
 * The percentiles and the smallest and largest values of summarize, detail.
 *
 * Percentile p of n values in ascending order, without weights: with
 * P = n p / 100, the mean of values P and P + 1 when P is an integer and
 * value floor(P) + 1 otherwise. With weights, W their total: the first value
 * whose cumulative weight reaches P = W p / 100, averaged with the next
 * value when that cumulative weight equals P. "Reaches" and "equals" are to
 * within 1e-7 W, for aweights and fweights alike (found by moving the weights
 * of two values until summarize's percentile changed; numerics.do repeats
 * it).
 *
 * No sort is needed for that. A sample of the values gives up to 127
 * splitters, most of them close to where the percentiles should be. One
 * parallel pass finds each value's bucket (strictly between two splitters, or
 * equal to one) and counts the buckets; the counts say which bucket holds
 * each rank, whatever the sample was like. A second pass collects only the
 * buckets wanted, a few percent of the values, and the ranks are selected from
 * those. A bucket of values equal to a splitter needs no collecting, so tied
 * data are no slower. A poor sample costs time, never a wrong value.
 *
 * The steps of one column are a chain of OpenMP tasks: the task that
 * finishes a step last starts the next, so columns do not wait for one
 * another, and the caller's other tasks (the serial third and fourth
 * moments) run beside them.
 */

#include "csummarize_internal.h"
#include "ctools_select.h"
#include "ctools_sort_weighted.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Tree levels, splitters, and bucket numbers: 2j for values between
 * splitters j - 1 and j, 2j + 1 for values equal to splitter j */
#define CS_LEVELS 7
#define CS_SPLITTERS 127
#define CS_MISSING_ID 255
#define CS_IDS 256
/* Splitters on each side of a percentile's place in the sample. They are
 * 0.7 standard errors of that place apart, so they span +-4.2. */
#define CS_SIDE 6

static const int cs_pct[CS_PERCENTILES] = {1, 5, 10, 25, 50, 75, 90, 95, 99};

/* A rank wanted (zero-based among the nonmissing values) and its value */
typedef struct
{
    size_t rank;
    double value;
} cs_rank;

#define CS_MAX_RANKS (3 * CS_PERCENTILES + 2 * CS_EXTREMES)

typedef struct
{
    size_t size, base;   /* values, and values before the bucket */
    double weight;       /* total weight before the bucket */
    size_t offset;       /* where they are collected */
    int first, last;     /* ranks[first..last) lie here */
} cs_bucket;

typedef struct
{
    cs_view view;
    cs_order_result *out;
    int *error;
    int ntasks, failed;
    int left; /* tasks of the current step still running (atomic) */
    int64_t tree[CS_SPLITTERS + 1]; /* splitters' keys, tree[1] the root */
    int64_t keys[CS_SPLITTERS];     /* the same in order, padded */
    double splitter[CS_SPLITTERS];
    int nsplitters;
    unsigned char *id;  /* bucket of every kept row */
    uint32_t *count;    /* ntasks x CS_IDS */
    double *weight;     /* the same, with weights */
    size_t cum[CS_IDS]; /* values before each bucket */
    double cumw[CS_IDS + 1];
    cs_rank rank[CS_MAX_RANKS];
    int nranks;
    int slot[CS_IDS]; /* 1 + the bucket collected, or 0 */
    cs_bucket bucket[CS_MAX_RANKS + CS_PERCENTILES];
    int nbuckets;
    double *value; /* collected values, buckets one after another */
    ctools_wpair *pair;
    size_t *place; /* ntasks x nbuckets: where a task writes next */
    /* weighted percentiles: the bucket of the crossing; its value when the
     * bucket is one value; the next value's rank when the average is due */
    int cross[CS_PERCENTILES];
    double at[CS_PERCENTILES];
    int next[CS_PERCENTILES];
} cs_order;

/* Doubles as integers in the same order (-0 is made +0 first) */
static CTOOLS_INLINE int64_t cs_key(double x)
{
    int64_t bits;
    x += 0.0;
    memcpy(&bits, &x, sizeof(bits));
    return bits ^ (int64_t)((uint64_t)(bits >> 63) >> 1);
}

static int cs_compare(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static void cs_order_free(cs_order *o)
{
    free(o->id);
    free(o->count);
    free(o->weight);
    free(o->value);
    free(o->pair);
    free(o->place);
    free(o);
}

/* ---- ranks and percentiles from ranks ------------------------------------ */

static int cs_rank_compare(const void *a, const void *b)
{
    size_t x = ((const cs_rank *)a)->rank, y = ((const cs_rank *)b)->rank;
    return (x > y) - (x < y);
}

/* The ranks of the percentiles without weights, and of the extremes */
static int cs_ranks(int64_t n, int weighted, cs_rank *r)
{
    int k = 0;
    size_t count = (size_t)n;
    for (int p = 0; !weighted && p < CS_PERCENTILES; p++)
    {
        double P = (double)n * cs_pct[p] / 100.0;
        size_t i = (size_t)floor(P);
        if (P == (double)i && i > 0)
            r[k++].rank = i - 1;
        r[k++].rank = i < count ? i : count - 1;
    }
    for (size_t j = 0; j < CS_EXTREMES && j < count; j++)
    {
        r[k++].rank = j;
        r[k++].rank = count - 1 - j;
    }
    return k;
}

static void cs_rank_sort(cs_rank *r, int *n)
{
    int k = 0;
    qsort(r, (size_t)*n, sizeof(*r), cs_rank_compare);
    for (int j = 0; j < *n; j++)
        if (!k || r[j].rank != r[k - 1].rank)
            r[k++] = r[j];
    *n = k;
}

static double cs_rank_value(const cs_rank *r, int n, size_t rank)
{
    int lo = 0, hi = n - 1;
    while (lo < hi)
    {
        int mid = (lo + hi) / 2;
        if (r[mid].rank < rank)
            lo = mid + 1;
        else
            hi = mid;
    }
    return r[lo].value;
}

static void cs_from_ranks(int64_t n, int weighted, const cs_rank *r, int nranks,
                          cs_order_result *out)
{
    size_t count = (size_t)n;
    for (int p = 0; !weighted && p < CS_PERCENTILES; p++)
    {
        double P = (double)n * cs_pct[p] / 100.0;
        size_t i = (size_t)floor(P);
        double v = cs_rank_value(r, nranks, i < count ? i : count - 1);
        if (P == (double)i && i > 0)
            v = (cs_rank_value(r, nranks, i - 1) + v) / 2.0;
        out->pct[p] = v;
    }
    for (size_t j = 0; j < CS_EXTREMES; j++)
    {
        out->low[j] = j < count ? cs_rank_value(r, nranks, j) : SV_missval;
        out->high[CS_EXTREMES - 1 - j] =
            j < count ? cs_rank_value(r, nranks, count - 1 - j) : SV_missval;
    }
}

/* In pairs sorted by value, whose first follows a total weight of before,
 * the first at which the cumulative weight reaches P; *equal says whether it
 * equals P. The last pair when none does (rounding). */
static size_t cs_crossing(const ctools_wpair *a, size_t n, double before, double P, double tol,
                          int *equal)
{
    double sum = before;
    size_t i = 0;
    for (;; i++)
    {
        sum += a[i].w;
        if (sum >= P - tol || i + 1 == n)
            break;
    }
    *equal = sum >= P - tol && sum <= P + tol;
    return i;
}

/* ---- one worker ---------------------------------------------------------- */

int cs_order_serial(const cs_view *v, cs_order_result *out)
{
    const double miss = SV_missval;
    const size_t n = (size_t)v->n;
    size_t k = 0;
    if (!v->w)
    {
        double *a = malloc((n + 1) * sizeof(*a));
        if (!a)
            return 920;
        for (int c = 0; c < v->nchunks; c++)
        {
            const double *x = v->x + (size_t)c * v->chunk_rows;
            for (int i = 0; i < v->kept[c]; i++)
            {
                a[k] = x[i];
                k += x[i] < miss; /* never past n */
            }
        }
        cs_rank r[CS_MAX_RANKS];
        size_t ranks[CS_MAX_RANKS];
        int nranks = cs_ranks(v->n, 0, r);
        cs_rank_sort(r, &nranks);
        for (int j = 0; j < nranks; j++)
            ranks[j] = r[j].rank;
        ctools_multiselect_double(a, 0, n, ranks, (size_t)nranks);
        for (int j = 0; j < nranks; j++)
            r[j].value = a[r[j].rank];
        cs_from_ranks(v->n, 0, r, nranks, out);
        free(a);
        return 0;
    }
    ctools_wpair *a = malloc(2 * n * sizeof(*a));
    if (!a)
        return 920;
    for (int c = 0; c < v->nchunks; c++)
    {
        const double *x = v->x + (size_t)c * v->chunk_rows;
        const double *w = v->w + (size_t)c * v->chunk_rows;
        for (int i = 0; i < v->kept[c]; i++)
            if (x[i] < miss)
                a[k++] = (ctools_wpair){x[i], w[i]};
    }
    ctools_wpair_sort(a, a + n, n);
    for (int p = 0; p < CS_PERCENTILES; p++)
    {
        int equal;
        size_t i = cs_crossing(a, n, 0.0, v->W * cs_pct[p] / 100.0, 1e-7 * v->W, &equal);
        out->pct[p] = equal && i + 1 < n ? (a[i].x + a[i + 1].x) / 2.0 : a[i].x;
    }
    for (size_t j = 0; j < CS_EXTREMES; j++)
    {
        out->low[j] = j < n ? a[j].x : miss;
        out->high[CS_EXTREMES - 1 - j] = j < n ? a[n - 1 - j].x : miss;
    }
    free(a);
    return 0;
}

/* ---- the task chain ------------------------------------------------------ */

static void cs_order_finish(cs_order *o)
{
    if (o->failed)
    {
#pragma omp atomic write
        *o->error = 920;
    }
    cs_order_free(o);
}

/* 1 for the task that ends a step */
static int cs_order_last(cs_order *o)
{
    int left;
#pragma omp atomic capture seq_cst
    left = --o->left;
    return left == 0;
}

static void cs_order_fail(cs_order *o)
{
#pragma omp atomic write
    o->failed = 1;
}

static void cs_task_chunks(const cs_order *o, int task, int *first, int *last)
{
    *first = (int)((int64_t)o->view.nchunks * task / o->ntasks);
    *last = (int)((int64_t)o->view.nchunks * (task + 1) / o->ntasks);
}

/* Step 4: the wanted ranks (and crossings) of one collected bucket */
static void cs_order_select(cs_order *o, int b)
{
    const cs_bucket *k = &o->bucket[b];
    if (!o->view.w)
    {
        double *a = o->value + k->offset;
        size_t ranks[CS_MAX_RANKS] = {0};
        for (int j = k->first; j < k->last; j++)
            ranks[j - k->first] = o->rank[j].rank - k->base;
        ctools_multiselect_double(a, 0, k->size, ranks, (size_t)(k->last - k->first));
        for (int j = k->first; j < k->last; j++)
            o->rank[j].value = a[o->rank[j].rank - k->base];
        return;
    }
    ctools_wpair *a = o->pair + k->offset;
    ctools_wpair *tmp = malloc(k->size * sizeof(*tmp));
    if (!tmp)
    {
        cs_order_fail(o);
        return;
    }
    ctools_wpair_sort(a, tmp, k->size);
    free(tmp);
    for (int j = k->first; j < k->last; j++)
        o->rank[j].value = a[o->rank[j].rank - k->base].x;
    for (int p = 0; p < CS_PERCENTILES; p++)
        if (o->cross[p] == b)
        {
            int equal;
            size_t i = cs_crossing(a, k->size, k->weight, o->view.W * cs_pct[p] / 100.0,
                                   1e-7 * o->view.W, &equal);
            o->at[p] = a[i].x;
            /* the last value of the bucket is averaged with the first of the
             * next one (its rank is already wanted) */
            if (equal && i + 1 < k->size)
                o->at[p] = (a[i].x + a[i + 1].x) / 2.0;
            if (!equal || i + 1 < k->size)
                o->next[p] = 0;
        }
}

static void cs_order_values(cs_order *o)
{
    if (!o->failed)
    {
        cs_from_ranks(o->view.n, o->view.w != NULL, o->rank, o->nranks, o->out);
        for (int p = 0; o->view.w && p < CS_PERCENTILES; p++)
            o->out->pct[p] =
                o->next[p]
                    ? (o->at[p] + cs_rank_value(o->rank, o->nranks, (size_t)(o->next[p] - 1))) / 2.0
                    : o->at[p];
    }
    cs_order_finish(o);
}

static void cs_order_select_task(cs_order *o, int b)
{
    cs_order_select(o, b);
    if (cs_order_last(o))
        cs_order_values(o);
}

/* Step 3: copy the wanted buckets out */
static void cs_order_collect(cs_order *o, int task)
{
    int first, last;
    size_t *place = o->place + (size_t)task * o->nbuckets;
    cs_task_chunks(o, task, &first, &last);
    for (int c = first; c < last; c++)
    {
        const size_t base = (size_t)c * o->view.chunk_rows;
        const double *x = o->view.x + base, *w = o->view.w ? o->view.w + base : NULL;
        const unsigned char *id = o->id + base;
        for (int i = 0; i < o->view.kept[c]; i++)
        {
            int s = o->slot[id[i]];
            if (!s)
                continue;
            size_t at = place[s - 1]++;
            if (w)
                o->pair[at] = (ctools_wpair){x[i], w[i]};
            else
                o->value[at] = x[i];
        }
    }
}

static void cs_order_collect_task(cs_order *o, int task)
{
    cs_order_collect(o, task);
    if (!cs_order_last(o))
        return;
    o->left = o->nbuckets;
    const int n = o->nbuckets; /* o is gone once the last one has run */
    for (int b = 0; b < n; b++)
    {
#pragma omp task firstprivate(o, b)
        cs_order_select_task(o, b);
    }
}

static int cs_order_want(cs_order *o, int id, const size_t *size)
{
    if (!o->slot[id])
    {
        cs_bucket *k = &o->bucket[o->nbuckets++];
        k->size = size[id];
        k->base = o->cum[id];
        k->weight = o->cumw[id];
        k->first = k->last = 0;
        o->slot[id] = o->nbuckets;
    }
    return o->slot[id] - 1;
}

/* After step 2: which bucket holds each rank and each crossing */
static void cs_order_plan(cs_order *o)
{
    size_t size[CS_IDS] = {0}, seen = 0, total = 0;
    const double tol = 1e-7 * o->view.W;
    int weighted = o->view.w != NULL;
    double sum = 0.0;
    for (int id = 0; id < CS_MISSING_ID; id++)
    {
        o->cum[id] = seen;
        o->cumw[id] = sum;
        for (int t = 0; t < o->ntasks; t++)
        {
            size[id] += o->count[(size_t)t * CS_IDS + id];
            if (weighted)
                sum += o->weight[(size_t)t * CS_IDS + id];
        }
        seen += size[id];
        o->cumw[id + 1] = sum;
    }
    o->nranks = cs_ranks(o->view.n, weighted, o->rank);
    for (int p = 0; weighted && p < CS_PERCENTILES; p++)
    {
        const double P = o->view.W * cs_pct[p] / 100.0;
        int id = 0, final = 0;
        for (int j = 0; j < CS_MISSING_ID; j++)
            if (size[j])
                final = j;
        while (id < final && !(size[id] && o->cumw[id + 1] >= P - tol))
            id++;
        o->next[p] = 0;
        if (o->cumw[id + 1] <= P + tol && id < final)
        {
            /* the crossing may be the bucket's last value */
            o->next[p] = (int)(o->cum[id] + size[id]) + 1;
            o->rank[o->nranks++].rank = o->cum[id] + size[id];
        }
        if (id & 1)
        {
            o->cross[p] = -1;
            o->at[p] = o->splitter[id >> 1];
        }
        else
            o->cross[p] = cs_order_want(o, id, size);
    }
    cs_rank_sort(o->rank, &o->nranks);
    for (int j = 0, id = 0; j < o->nranks; j++)
    {
        while (o->rank[j].rank >= o->cum[id] + size[id])
            id++;
        if (id & 1)
            o->rank[j].value = o->splitter[id >> 1];
        else
        {
            cs_bucket *k = &o->bucket[cs_order_want(o, id, size)];
            if (k->last == k->first)
                k->first = j;
            k->last = j + 1;
        }
    }
    for (int b = 0; b < o->nbuckets; b++)
    {
        o->bucket[b].offset = total;
        total += o->bucket[b].size;
    }
    if (!o->nbuckets)
        return;
    o->place = malloc((size_t)o->ntasks * o->nbuckets * sizeof(*o->place));
    if (weighted)
        o->pair = malloc(total * sizeof(*o->pair));
    else
        o->value = malloc(total * sizeof(*o->value));
    if (!o->place || !(weighted ? (void *)o->pair : (void *)o->value))
    {
        o->failed = 1;
        return;
    }
    for (int id = 0; id < CS_IDS; id++)
        if (o->slot[id])
        {
            int b = o->slot[id] - 1;
            size_t at = o->bucket[b].offset;
            for (int t = 0; t < o->ntasks; t++)
            {
                o->place[(size_t)t * o->nbuckets + b] = at;
                at += o->count[(size_t)t * CS_IDS + id];
            }
        }
}

/* Step 2: every value's bucket. Descending the tree takes no branch: the
 * comparison is added to the position. Eight values go down together, so
 * their comparisons overlap. */
static void cs_order_classify(cs_order *o, int task)
{
    enum { AHEAD = 8 };
    const double miss = SV_missval;
    int first, last;
    uint32_t count[4][CS_IDS]; /* four tables: equal neighbours do not wait */
    double *weight = o->view.w ? o->weight + (size_t)task * CS_IDS : NULL;
    memset(count, 0, sizeof(count));
    cs_task_chunks(o, task, &first, &last);
    for (int c = first; c < last; c++)
    {
        const size_t base = (size_t)c * o->view.chunk_rows;
        const double *x = o->view.x + base;
        unsigned char *id = o->id + base;
        const int n = o->view.kept[c];
        int i = 0;
        for (; i + AHEAD <= n; i += AHEAD)
        {
            int64_t key[AHEAD];
            size_t k[AHEAD];
            for (int j = 0; j < AHEAD; j++)
            {
                key[j] = cs_key(x[i + j]);
                k[j] = 1;
            }
            for (int level = 0; level < CS_LEVELS; level++)
                for (int j = 0; j < AHEAD; j++)
                    k[j] = 2 * k[j] + (key[j] > o->tree[k[j]]);
            for (int j = 0; j < AHEAD; j++)
            {
                size_t leaf = k[j] - (CS_SPLITTERS + 1);
                size_t same = leaf < CS_SPLITTERS ? leaf : CS_SPLITTERS - 1;
                size_t b = 2 * leaf + (o->keys[same] == key[j]);
                b = x[i + j] < miss ? b : CS_MISSING_ID;
                id[i + j] = (unsigned char)b;
                count[j & 3][b]++;
            }
        }
        for (; i < n; i++)
        {
            int64_t key = cs_key(x[i]);
            size_t k = 1;
            for (int level = 0; level < CS_LEVELS; level++)
                k = 2 * k + (key > o->tree[k]);
            size_t leaf = k - (CS_SPLITTERS + 1);
            size_t same = leaf < CS_SPLITTERS ? leaf : CS_SPLITTERS - 1;
            size_t b = 2 * leaf + (o->keys[same] == key);
            b = x[i] < miss ? b : CS_MISSING_ID;
            id[i] = (unsigned char)b;
            count[0][b]++;
        }
        if (weight)
        {
            const double *w = o->view.w + base;
            for (i = 0; i < n; i++)
                weight[id[i]] += w[i];
        }
    }
    uint32_t *total = o->count + (size_t)task * CS_IDS;
    for (int b = 0; b < CS_IDS; b++)
        total[b] = count[0][b] + count[1][b] + count[2][b] + count[3][b];
}

static void cs_order_classify_task(cs_order *o, int task)
{
    cs_order_classify(o, task);
    if (!cs_order_last(o))
        return;
    cs_order_plan(o);
    if (o->failed || !o->nbuckets)
    {
        cs_order_values(o);
        return;
    }
    const int n = o->ntasks;
    o->left = n;
    for (int t = 0; t < n; t++)
    {
#pragma omp task firstprivate(o, t)
        cs_order_collect_task(o, t);
    }
}

/* Step 1: splitters from a sample. Its positions are spread evenly, moved
 * within their strata by a fixed generator, so periodic data do not fool it
 * and results never change from run to run. */
static int cs_order_split(cs_order *o)
{
    const cs_view *v = &o->view;
    const double miss = SV_missval;
    size_t rows = 0;
    for (int c = 0; c < v->nchunks; c++)
        rows += (size_t)v->kept[c];
    const size_t m = v->n >= 4000000 ? 8192 : v->n >= 500000 ? 4096 : v->n >= 100000 ? 2048 : 1024;
    double *s = malloc(m * sizeof(*s));
    if (!s)
        return 920;
    size_t k = 0, before = 0;
    uint64_t state = UINT64_C(0x9e3779b97f4a7c15);
    int c = 0;
    for (size_t j = 0; j < m; j++)
    {
        state = state * UINT64_C(6364136223846793005) + UINT64_C(1442695040888963407);
        double u = ((double)j + (double)(state >> 11) * 0x1p-53) / (double)m;
        size_t row = (size_t)(u * (double)rows);
        if (row >= rows)
            row = rows - 1;
        while (row >= before + (size_t)v->kept[c])
            before += (size_t)v->kept[c++];
        double x = v->x[(size_t)c * v->chunk_rows + (row - before)];
        if (x < miss)
            s[k++] = x;
    }
    qsort(s, k, sizeof(*s), cs_compare);
    /* places in the sample: around each percentile, and next to the ends */
    size_t at[CS_SPLITTERS];
    int n = 0;
    if (k)
    {
        at[n++] = 0;
        at[n++] = k > 2 ? 2 : k - 1;
        at[n++] = k > 3 ? k - 3 : 0;
        at[n++] = k - 1;
        for (int p = 0; p < CS_PERCENTILES; p++)
        {
            double q = cs_pct[p] / 100.0, step = 0.7 * sqrt((double)k * q * (1 - q));
            if (step < 1)
                step = 1;
            for (int j = -CS_SIDE; j <= CS_SIDE; j++)
            {
                double place = q * (double)k + j * step;
                if (place >= 0 && place <= (double)(k - 1))
                    at[n++] = (size_t)place;
            }
        }
    }
    double *splitter = o->splitter;
    for (int j = 0; j < n; j++)
        splitter[j] = s[at[j]];
    free(s);
    qsort(splitter, (size_t)n, sizeof(*splitter), cs_compare);
    int distinct = 0;
    for (int j = 0; j < n; j++)
        if (!distinct || splitter[j] != splitter[distinct - 1])
            splitter[distinct++] = splitter[j];
    o->nsplitters = distinct;
    for (int j = 0; j < CS_SPLITTERS; j++)
        o->keys[j] = j < distinct ? cs_key(splitter[j]) : INT64_MAX;
    /* node i of level d (from 0) is splitter (2 i + 1) 2^(6 - d) - 1 */
    for (int d = 0; d < CS_LEVELS; d++)
        for (int i = 0; i < 1 << d; i++)
            o->tree[(1 << d) + i] = o->keys[((2 * i + 1) << (CS_LEVELS - 1 - d)) - 1];
    return 0;
}

static void cs_order_start(cs_order *o)
{
    if (cs_order_split(o))
    {
        o->failed = 1;
        cs_order_finish(o);
        return;
    }
    const int n = o->ntasks;
    o->left = n;
    for (int t = 0; t < n; t++)
    {
#pragma omp task firstprivate(o, t)
        cs_order_classify_task(o, t);
    }
}

void cs_order_spawn(const cs_view *view, cs_order_result *out, int team, int *error)
{
    cs_order *o = calloc(1, sizeof(*o));
    if (o)
    {
        o->view = *view;
        o->out = out;
        o->error = error;
        o->ntasks = 4 * team < view->nchunks ? 4 * team : view->nchunks;
        o->id = malloc((size_t)view->nchunks * view->chunk_rows);
        o->count = malloc((size_t)o->ntasks * CS_IDS * sizeof(*o->count));
        if (view->w)
            o->weight = calloc((size_t)o->ntasks * CS_IDS, sizeof(*o->weight));
    }
    if (!o || !o->id || !o->count || (view->w && !o->weight))
    {
        if (o)
            cs_order_free(o);
#pragma omp atomic write
        *error = 920;
        return;
    }
#pragma omp task firstprivate(o)
    cs_order_start(o);
}
