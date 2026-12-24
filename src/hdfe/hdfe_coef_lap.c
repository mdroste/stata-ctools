/*
 * hdfe_coef_lap.c
 *
 * Approximate Cholesky factorization of a graph Laplacian, the
 * preconditioner of the coefficient-space projection for two effects whose
 * graph is poorly connected (hdfe_coef.h)
 * Part of the ctools Stata plugin suite
 *
 * Kyng and Sachdeva, "Approximate Gaussian elimination for Laplacians"
 * (FOCS 2016), in the edge-by-edge form of Laplacians.jl by Daniel Spielman
 * and others (https://github.com/danspielman/Laplacians.jl). The elimination,
 * the layout of the factor and the bucket queue are adapted from that package's
 * approxChol.jl, under the MIT license; docs/licenses/THIRD_PARTY_NOTICES has
 * the notice. Vertices are eliminated in order of (approximate) degree.
 * Eliminating a vertex with neighbors j1..jm exactly would connect every
 * pair of them; here neighbor jt is instead joined to one later neighbor,
 * drawn in proportion to its weight, with the weight that keeps the
 * expected Laplacian equal to the exact Schur complement. The factor
 * therefore has about as many entries as the graph has edges. A vertex with
 * one or two neighbors is eliminated exactly, so trees and chains, the
 * graphs on which conjugate gradients is slowest, are solved outright.
 *
 * The draws come from generators with fixed seeds held in the call, so the
 * factor is the same on every run and thread count.
 *
 * Parts. Eliminating a vertex touches its neighbors only, and the edges it
 * samples join two of them. So when the vertices are split into parts, the
 * vertices all of whose neighbors lie in their own part (the interior ones)
 * can be eliminated in every part at once: no part reads or writes what
 * another does. What is left, the vertices with a neighbor in another part
 * and the edges among them, is a smaller graph that is factored in turn
 * afterwards (the same algorithm with the interior vertices ordered first).
 * A solve runs the parts' columns side by side as well, around the columns
 * of what was left. The parts, their generators and the order within each
 * come from the graph alone, never from the threads. A graph is split when
 * at most HCL_BOUNDARY_MOST of its vertices have a neighbor in another part;
 * otherwise (a graph crossed at random has no parts to speak of) it is
 * factored in turn, as a graph of few vertices is.
 *
 * The parts are ranges of the vertices' numbers when those split the graph,
 * which costs nothing to find out: levels numbered in the order of the data
 * often keep neighbors close. Numbers that say nothing about who is
 * connected to whom (identifiers in sorted order) leave nearly every edge
 * across; the parts are then grown from the graph, one after the other,
 * each taking the vertices best connected to what it already has
 * (hcl_grow), and are ranges of the order in which the vertices were taken.
 */

#include "hdfe_coef_internal.h"

/* Vertices of a part: 2^HCL_PART_SHIFT consecutive numbers, or consecutive
 * places of the order that the parts were grown in. Smaller parts
 * leave more vertices on a boundary, larger ones leave a team less to
 * share: with parts of 256, 512, 1,024, 2,048 and 4,096 the firms of twenty
 * workers at 10M rows (488,187 vertices) take 38, 39, 31, 31 and 33
 * iterations and solve fastest at the last two, and graphs of 50,000
 * vertices take 21 to 23 and 26 to 30 at every size
 * (benchmarks/benchmark_hdfe_coef.c: akmsmall, akmhard and akmchain, method
 * lap, 12 threads) */
#define HCL_PART_SHIFT 11
/* Fewer parts than this: the graph is factored in turn */
#define HCL_PART_MIN 4
/* The share of vertices with a neighbor in another part beyond which a
 * graph is factored in turn */
#define HCL_BOUNDARY_MOST 0.5
/* Chunks of the edge list that are dealt to the parts side by side */
#define HCL_EDGE_CHUNKS 64
#define HCL_EDGE_CHUNK_MIN 32768
/* A part adds its entries to the count that the limit is held against
 * every so many */
#define HCL_REPORT_ENTRIES 4096
/* An entry of a factor made in turn costs 35 to 140 ns to make and 2.4 to
 * 3.2 ns per solve of three columns; one of a factor made by parts 8 to 14
 * ns and 0.8 ns with 12 threads (the same benchmark at 10M rows). Whether a
 * graph has parts is known only here, so the limit of
 * hdfe_lap_factor_limited() is stated for a factor made by parts, and one
 * made in turn may hold this fraction of it.
 *
 * A graph too small for parts (fewer than HCL_PART_MIN) with at most
 * HCL_TURN_SPARSE merged edges a vertex, firms that few workers leave, may
 * hold the larger share. It stays in the cache while it is factored: 51 to
 * 56 ns an entry and 0.5 ns per entry and column of a solve, a third of the
 * limit by the costs. And on these graphs the callers' forecast of the
 * iterations a factor saves, which sets the limit, runs low: 77 to 153
 * forecast at the fourteenth iteration, 224 to 724 taken, and a factor
 * refused costs 46 more plain iterations before it is asked for again
 * (akmhard with BENCH_FIRMS=100 and BENCH_SCRAMBLE=2 at 500,000 rows, four
 * columns: 43 iterations and 0.009 s with the larger share, 86 and 0.013 s
 * without). Denser small graphs cost 74 to 250 ns an entry and converge in
 * 5 to 41 plain iterations (rr, akmrand, akmreg at 2M rows). A larger graph
 * that is factored in turn is one whose grown parts did not split it: it
 * is crossed, its forecast holds, and with the larger share it takes
 * factors that do not pay (20,000 firms with 7 merged edges each, forecast
 * 94 to 120 and 160 taken: a factor of 243,403 entries takes 15.8 ms to
 * make and 0.5 ms an iteration, the plain iterations it replaces 19 ms).
 * Both keep the quarter. */
#define HCL_TURN_SHARE 0.25
#define HCL_TURN_SHARE_SMALL 0.5
#define HCL_TURN_SPARSE 8
/* The fewest entries per edge of its merged graph that a factor has been
 * seen to hold (1.22 to 1.92 for graphs of firms, 4.5 for a sparse graph
 * crossed at random; it is never below one): a graph with more edges than
 * its limit allows at this rate is not started in turn */
#define HCL_FILL_LEAST 1.2
/* An edge costs a factorization 50 to 140 ns, some sixteen of the units
 * that HDFE_COEF_PARALLEL_MIN counts: a team pays from about 6,000 edges */
#define HCL_EDGE_WORK 16

/* Parts grown from the graph (hcl_grow): a vertex next to the part being
 * grown waits in the bucket of the share of its neighbors that are in it */
#define HCL_GROW_BUCKETS 9
/* The growth is given up once 1 / HCL_GROW_JUDGE of the vertices are placed
 * with more than HCL_BOUNDARY_MOST of them next to another part */
#define HCL_GROW_JUDGE 8
#if HCL_PART_SHIFT > 16
#error "hcl_grow_neighbors() keeps a vertex's number within its range in 16 bits"
#endif

/* The columns of the vertices eliminated one after the other by one thread */
typedef struct
{
    ST_int ncol;     /* eliminated vertices, in order */
    ST_int nzero;    /* vertices held at zero: the last of each component */
    ST_int *col;     /* ncol: the vertex eliminated at each step */
    ST_int *zero;    /* nzero */
    size_t *colptr;  /* ncol + 1: its entries in rowval/fval */
    ST_double *dinv; /* ncol: 1 / pivot */
    ST_int *rowval;  /* neighbor of each entry */
    ST_double *fval; /* fraction of the vertex's remaining weight on it */
    size_t nnz, cap;
} hcl_block;

struct hdfe_lap
{
    ST_int n;
    int nparts;      /* parts whose interior vertices were eliminated side by side; 0: none */
    hcl_block *part; /* nparts; col, zero, colptr and dinv point into the arrays below */
    hcl_block rest;  /* the vertices eliminated in turn: all, or those the parts left */
    ST_int *pcol, *pzero;
    size_t *pcolptr;
    ST_double *pdinv;
    size_t nnz; /* entries of all blocks */
#ifdef HDFE_COEF_TRACE
    double trace_solve_s, trace_seg[3];
    long trace_solves;
#endif
};

void hdfe_lap_free(hdfe_lap *L)
{
    if (!L)
        return;
#ifdef HDFE_COEF_TRACE
    fprintf(stderr, "  trace %8.4f  lap solves: %ld calls, %.3f ms each\n", L->trace_solve_s,
            L->trace_solves, L->trace_solves ? 1e3 * L->trace_solve_s / (double)L->trace_solves : 0.0);
    if (L->trace_solves)
        fprintf(stderr, "  trace           lap solve parts forward %.3f ms, rest %.3f ms, parts backward %.3f ms\n",
                1e3 * L->trace_seg[0] / (double)L->trace_solves, 1e3 * L->trace_seg[1] / (double)L->trace_solves,
                1e3 * L->trace_seg[2] / (double)L->trace_solves);
#endif
    if (L->part)
    {
        for (int p = 0; p < L->nparts; p++)
        {
            free(L->part[p].rowval);
            free(L->part[p].fval);
        }
    }
    free(L->part);
    free(L->pcol);
    free(L->pzero);
    free(L->pcolptr);
    free(L->pdinv);
    free(L->rest.col);
    free(L->rest.zero);
    free(L->rest.colptr);
    free(L->rest.dinv);
    free(L->rest.rowval);
    free(L->rest.fval);
    free(L);
}

/* xorshift64: uniform on [0, 1) */
static inline ST_double hcl_uniform(uint64_t *state)
{
    uint64_t x = *state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    return (ST_double)(x >> 11) * (1.0 / 9007199254740992.0);
}

/* The leaves of a vertex in order: by row and then entry, or by weight and
 * then row. Both orders are total where they are used (a leaf has an entry
 * of its own; the rows are distinct once parallel edges are merged), so the
 * result does not depend on the method. Insertion for short lists; longer
 * ones are first split around the median of three until every piece is
 * short, the larger piece waiting each time. The comparisons are compiled
 * into the loops, where the library's qsort calls a function for every
 * pair: 20,000 firms with 141,144 merged edges are factored in 15.6 ms
 * instead of 17.3, and 3,000 counties with 56,160, whose columns are longer,
 * in 16.7 instead of 21.4 (p_yoc of benchmarks/benchmark_hdfe_coef.c at
 * 2,000,000 rows with BENCH_FIRMS=100 BENCH_SCRAMBLE=2, built with
 * -DHDFE_COEF_TRACE). */
#define HCL_SORT_SHORT 24
#define HCL_ROW_LESS(x, y) ((x).row != (y).row ? (x).row < (y).row : (x).entry < (y).entry)
#define HCL_WEIGHT_LESS(x, y) ((x).val != (y).val ? (x).val < (y).val : (x).row < (y).row)
#define HCL_SORT_DEFINE(NAME, LESS)                                                             \
    static void NAME(hdfe_lap_leaf *RESTRICT c, ST_int len)                                     \
    {                                                                                           \
        hdfe_lap_leaf t;                                                                        \
        if (len > HCL_SORT_SHORT)                                                               \
        {                                                                                       \
            /* the piece in hand halves at least each time one waits */                         \
            ST_int los[32], his[32];                                                            \
            int top = 0;                                                                        \
            ST_int lo = 0, hi = len - 1;                                                        \
            for (;;)                                                                            \
            {                                                                                   \
                if (hi - lo < HCL_SORT_SHORT)                                                   \
                {                                                                               \
                    if (!top)                                                                   \
                        break;                                                                  \
                    top--;                                                                      \
                    lo = los[top];                                                              \
                    hi = his[top];                                                              \
                    continue;                                                                   \
                }                                                                               \
                const ST_int mid = lo + (hi - lo) / 2;                                          \
                if (LESS(c[mid], c[lo]))                                                        \
                    t = c[mid], c[mid] = c[lo], c[lo] = t;                                      \
                if (LESS(c[hi], c[lo]))                                                         \
                    t = c[hi], c[hi] = c[lo], c[lo] = t;                                        \
                if (LESS(c[hi], c[mid]))                                                        \
                    t = c[hi], c[hi] = c[mid], c[mid] = t;                                      \
                /* c[lo] and c[hi] stay and stop the two scans */                               \
                const hdfe_lap_leaf pivot = c[mid];                                             \
                ST_int i = lo, j = hi;                                                          \
                for (;;)                                                                        \
                {                                                                               \
                    do                                                                          \
                        i++;                                                                    \
                    while (LESS(c[i], pivot));                                                  \
                    do                                                                          \
                        j--;                                                                    \
                    while (LESS(pivot, c[j]));                                                  \
                    if (i >= j)                                                                 \
                        break;                                                                  \
                    t = c[i], c[i] = c[j], c[j] = t;                                            \
                }                                                                               \
                /* lo..j is at most the pivot and j+1..hi at least */                           \
                if (j - lo < hi - j - 1)                                                        \
                {                                                                               \
                    los[top] = j + 1;                                                           \
                    his[top++] = hi;                                                            \
                    hi = j;                                                                     \
                }                                                                               \
                else                                                                            \
                {                                                                               \
                    los[top] = lo;                                                              \
                    his[top++] = j;                                                             \
                    lo = j + 1;                                                                 \
                }                                                                               \
            }                                                                                   \
        }                                                                                       \
        for (ST_int i = 1; i < len; i++)                                                        \
        {                                                                                       \
            t = c[i];                                                                           \
            ST_int j = i - 1;                                                                   \
            while (j >= 0 && LESS(t, c[j]))                                                     \
            {                                                                                   \
                c[j + 1] = c[j];                                                                \
                j--;                                                                            \
            }                                                                                   \
            c[j + 1] = t;                                                                       \
        }                                                                                       \
    }
HCL_SORT_DEFINE(hcl_sort_rows, HCL_ROW_LESS)
HCL_SORT_DEFINE(hcl_sort_weights, HCL_WEIGHT_LESS)

static inline void hcl_sort(hdfe_lap_leaf *c, ST_int len, int by_weight)
{
    if (by_weight)
        hcl_sort_weights(c, len);
    else
        hcl_sort_rows(c, len);
}

/* First leaf after `from` whose cumulative weight reaches a uniform draw on
 * the weight that follows `from` */
static inline ST_int hcl_draw_later(const ST_double *cum, ST_int from, ST_int len, uint64_t *state)
{
    const ST_double r = hcl_uniform(state) * (cum[len - 1] - cum[from]) + cum[from];
    ST_int lo = from + 1, hi = len - 1;
    while (lo < hi)
    {
        const ST_int mid = lo + (hi - lo) / 2;
        if (cum[mid] >= r)
            hi = mid;
        else
            lo = mid + 1;
    }
    return lo;
}

ST_int hdfe_lap_sample_star(hdfe_lap_leaf *cs, ST_double *cum, ST_int len, uint64_t *state,
                            ST_int *eu, ST_int *ev, ST_double *ew)
{
    hcl_sort(cs, len, 1);
    ST_double total = 0.0;
    for (ST_int x = 0; x < len; x++)
    {
        total += cs[x].val;
        cum[x] = total;
    }
    ST_double wdeg = total, scale = 1.0;
    ST_int ne = 0;
    for (ST_int at = 0; at < len - 1; at++)
    {
        const ST_double f = cs[at].val * scale / wdeg;
        const ST_int other = hcl_draw_later(cum, at, len, state);
        eu[ne] = cs[at].row;
        ev[ne] = cs[other].row;
        ew[ne] = f * (1.0 - f) * wdeg;
        ne++;
        scale *= 1.0 - f;
        wdeg *= (1.0 - f) * (1.0 - f);
    }
    return ne;
}

/* A step of the generator is linear in the bits of its state, so any number
 * of steps is too: col[b] is the state that follows the one with bit b
 * alone, and what follows any state is the sum (exclusive or) over its bits */
static inline uint64_t hcl_skip_apply(const uint64_t *col, uint64_t x)
{
    uint64_t r = 0;
    for (int b = 0; b < 64; b++)
        r ^= col[b] & (0 - ((x >> b) & 1));
    return r;
}

void hdfe_lap_skip_states(uint64_t first, const long long *draws, ST_int n, uint64_t *state)
{
    /* pw[j]: 2^j steps, built as far as the longest chunk needs */
    uint64_t pw[63][64];
    int have = 0;
    uint64_t x = first;
    for (ST_int c = 0; c < n; c++)
    {
        state[c] = x;
        const uint64_t k = draws[c] > 0 ? (uint64_t)draws[c] : 0;
        for (int j = 0; j < 63 && (k >> j) != 0; j++)
        {
            for (; have <= j; have++)
            {
                for (int b = 0; b < 64; b++)
                {
                    if (have == 0)
                    {
                        uint64_t one = UINT64_C(1) << b;
                        (void)hcl_uniform(&one);
                        pw[0][b] = one;
                    }
                    else
                        pw[have][b] = hcl_skip_apply(pw[have - 1], pw[have - 1][b]);
                }
            }
            if ((k >> j) & 1)
                x = hcl_skip_apply(pw[j], x);
        }
    }
}

/* Bucket queue on the vertex degrees (Laplacians.jl's ApproxCholPQ): degrees
 * above n share buckets, which keeps the order approximate and the queue
 * linear in size. */
typedef struct
{
    ST_int *prev, *next, *key, *lists;
    ST_int nlists, minlist, n;
} hcl_queue;

static inline ST_int hcl_bucket(ST_int key, ST_int n)
{
    return key <= n ? key : n + key / n;
}

static void hcl_move(hcl_queue *q, ST_int i, ST_int newkey, ST_int oldlist, ST_int newlist)
{
    const ST_int prev = q->prev[i], next = q->next[i];
    if (next >= 0)
        q->prev[next] = prev;
    if (prev >= 0)
        q->next[prev] = next;
    else
        q->lists[oldlist] = next;
    const ST_int head = q->lists[newlist];
    if (head >= 0)
        q->prev[head] = i;
    q->lists[newlist] = i;
    q->prev[i] = -1;
    q->next[i] = head;
    q->key[i] = newkey;
}

static inline void hcl_increase(hcl_queue *q, ST_int i)
{
    const ST_int oldlist = hcl_bucket(q->key[i], q->n), newlist = hcl_bucket(q->key[i] + 1, q->n);
    if (newlist != oldlist)
        hcl_move(q, i, q->key[i] + 1, oldlist, newlist);
    else
        q->key[i]++;
}

static inline void hcl_decrease(hcl_queue *q, ST_int i)
{
    const ST_int oldlist = hcl_bucket(q->key[i], q->n), newlist = hcl_bucket(q->key[i] - 1, q->n);
    if (newlist != oldlist)
    {
        hcl_move(q, i, q->key[i] - 1, oldlist, newlist);
        if (newlist < q->minlist)
            q->minlist = newlist;
    }
    else
        q->key[i]--;
}

static inline ST_int hcl_pop(hcl_queue *q)
{
    while (q->minlist < q->nlists && q->lists[q->minlist] < 0)
        q->minlist++;
    if (q->minlist >= q->nlists)
        return -1;
    const ST_int i = q->lists[q->minlist];
    const ST_int next = q->next[i];
    q->lists[q->minlist] = next;
    if (next >= 0)
        q->prev[next] = -1;
    return i;
}

/* The lists of q, by the degrees in q->key, of the vertices 0..n-1 that
 * skip (NULL: none) does not mark, in turn */
static void hcl_queue_fill(hcl_queue *q, ST_int n, const unsigned char *skip)
{
    q->minlist = 0;
    for (ST_int l = 0; l < q->nlists; l++)
        q->lists[l] = -1;
    for (ST_int v = 0; v < n; v++)
    {
        if (skip && skip[v])
            continue;
        const ST_int l = hcl_bucket(q->key[v], q->n);
        const ST_int first = q->lists[l];
        q->prev[v] = -1;
        q->next[v] = first;
        if (first >= 0)
            q->prev[first] = v;
        q->lists[l] = v;
    }
}

static int hcl_push(hcl_block *B, ST_int row, ST_double f)
{
    if (B->nnz == B->cap)
    {
        const size_t cap = B->cap ? 2 * B->cap : 1024;
        ST_int *rowval = (ST_int *)malloc(cap * sizeof(ST_int));
        ST_double *fval = (ST_double *)malloc(cap * sizeof(ST_double));
        if (!rowval || !fval)
        {
            free(rowval);
            free(fval);
            return -1;
        }
        if (B->nnz)
        {
            memcpy(rowval, B->rowval, B->nnz * sizeof(ST_int));
            memcpy(fval, B->fval, B->nnz * sizeof(ST_double));
        }
        free(B->rowval);
        free(B->fval);
        B->rowval = rowval;
        B->fval = fval;
        B->cap = cap;
    }
    B->rowval[B->nnz] = row;
    B->fval[B->nnz] = f;
    B->nnz++;
    return 0;
}

/* Parallel edges added up, self loops and nonpositive weights dropped, in
 * place. Returns the new number of edges, or -1 when memory runs out. */
static ST_int hcl_merge_edges(ST_int n, ST_int m, ST_int *eu, ST_int *ev, ST_double *ew)
{
    const size_t mm = (size_t)(m > 0 ? m : 1);
    ST_int *ptr = (ST_int *)calloc((size_t)n + 2, sizeof(ST_int));
    ST_int *tv = (ST_int *)malloc(mm * sizeof(ST_int));
    ST_double *tw = (ST_double *)malloc(mm * sizeof(ST_double));
    ST_int *stamp = (ST_int *)malloc(((size_t)n + 1) * sizeof(ST_int));
    ST_int *slot = (ST_int *)malloc(((size_t)n + 1) * sizeof(ST_int));
    ST_int out = -1;
    if (!ptr || !tv || !tw || !stamp || !slot)
        goto done;
    /* edges grouped by their smaller endpoint, in input order */
    for (ST_int e = 0; e < m; e++)
        ptr[(eu[e] < ev[e] ? eu[e] : ev[e]) + 2]++;
    for (ST_int v = 0; v < n; v++)
        ptr[v + 2] += ptr[v + 1];
    for (ST_int e = 0; e < m; e++)
    {
        const ST_int a = eu[e] < ev[e] ? eu[e] : ev[e], b = eu[e] < ev[e] ? ev[e] : eu[e];
        const ST_int at = ptr[a + 1]++;
        tv[at] = b;
        tw[at] = ew[e];
    }
    for (ST_int v = 0; v < n; v++)
        stamp[v] = -1;
    out = 0;
    for (ST_int a = 0; a < n; a++)
    {
        for (ST_int at = ptr[a]; at < ptr[a + 1]; at++)
        {
            const ST_int b = tv[at];
            if (b == a || !(tw[at] > 0.0))
                continue;
            if (stamp[b] == a)
                ew[slot[b]] += tw[at];
            else
            {
                stamp[b] = a;
                slot[b] = out;
                eu[out] = a;
                ev[out] = b;
                ew[out] = tw[at];
                out++;
            }
        }
    }
done:
    free(ptr);
    free(tv);
    free(tw);
    free(stamp);
    free(slot);
    return out;
}

/* Every edge is two entries, one in the list of each endpoint, each holding
 * the other endpoint, the weight and its twin. An entry whose weight is zero
 * is dead. */
typedef struct
{
    ST_int *row, *next, *twin, *head;
    ST_double *val;
} hcl_lists;

/* The lists of the m merged edges on the vertices 0..n-1, and every vertex's
 * number of entries in key */
static void hcl_lists_fill(const hcl_lists *G, ST_int n, ST_int m, const ST_int *eu,
                           const ST_int *ev, const ST_double *ew, ST_int *key)
{
    ST_int *row = G->row, *next = G->next, *twin = G->twin, *head = G->head;
    ST_double *val = G->val;
    for (ST_int v = 0; v < n; v++)
    {
        head[v] = -1;
        key[v] = 0;
    }
    for (ST_int e = 0; e < m; e++)
    {
        const ST_int u = eu[e], v = ev[e], a = 2 * e, b = 2 * e + 1;
        row[a] = v;
        val[a] = ew[e];
        next[a] = head[u];
        head[u] = a;
        twin[a] = b;
        row[b] = u;
        val[b] = ew[e];
        next[b] = head[v];
        head[v] = b;
        twin[b] = a;
        key[u]++;
        key[v]++;
    }
}

/* The leaves of the star being eliminated; grows */
typedef struct
{
    hdfe_lap_leaf *cs;
    ST_double *cum;
    ST_int cap;
} hcl_star;

/* Twice the room, the first len leaves kept. Returns -1 without memory. */
static int hcl_star_grow(hcl_star *S, ST_int len)
{
    const ST_int grown = 2 * S->cap;
    hdfe_lap_leaf *cs2 = (hdfe_lap_leaf *)malloc((size_t)grown * sizeof(*cs2));
    ST_double *cum2 = (ST_double *)malloc((size_t)grown * sizeof(ST_double));
    if (!cs2 || !cum2)
    {
        free(cs2);
        free(cum2);
        return -1;
    }
    if (len > 0)
        memcpy(cs2, S->cs, (size_t)len * sizeof(*cs2));
    free(S->cs);
    free(S->cum);
    S->cs = cs2;
    S->cum = cum2;
    S->cap = grown;
    return 0;
}

/* What the parts share while they are factored side by side. Every member
 * is read and written atomically. */
typedef struct
{
    size_t max_entries; /* 0: no limit */
    size_t total;       /* entries the parts reported */
    int stop;           /* set with any of the three below */
    int nomem, over, cancelled;
} hcl_shared;

enum
{
    HCL_OK = 0,
    HCL_NOMEM,
    HCL_OVER,
    HCL_CANCELLED,
    HCL_STOPPED /* another part gave the reason */
};

static inline int hcl_stopped(hcl_shared *H)
{
    int stop;
#pragma omp atomic read
    stop = H->stop;
    return stop;
}

static void hcl_stop(hcl_shared *H, int why)
{
    if (why == HCL_NOMEM)
    {
#pragma omp atomic write
        H->nomem = 1;
    }
    else if (why == HCL_OVER)
    {
#pragma omp atomic write
        H->over = 1;
    }
    else if (why == HCL_CANCELLED)
    {
#pragma omp atomic write
        H->cancelled = 1;
    }
#pragma omp atomic write
    H->stop = 1;
}

/* Adds a part's new entries to the shared count; nonzero when the limit is
 * passed. The entries of a factor do not depend on the threads, so neither
 * does whether their count passes the limit: only how soon that is noticed. */
static int hcl_report(hcl_shared *H, size_t entries)
{
    size_t total;
#pragma omp atomic update
    H->total += entries;
#pragma omp atomic read
    total = H->total;
    return H->max_entries && total > H->max_entries;
}

/*
 * Eliminates the vertices in the queue in order of degree: their columns go
 * to B, with vbase added to every vertex's number here. parts: the vertices
 * that bnd marks are not in the queue and are left with the edges that the
 * elimination puts among them; the limit is H's and a stop of another part
 * is seen. Otherwise max_entries (0: none) is the block's own limit.
 * Returns HCL_OK or the reason it stopped for.
 */
HDFE_COEF_KERNEL int hcl_eliminate(const hcl_lists *G, hcl_queue *q, hcl_star *S, hcl_block *B,
                                   uint64_t *state, const ST_int vbase, const int parts,
                                   const unsigned char *bnd, hcl_shared *H,
                                   const size_t max_entries)
{
    ST_int *RESTRICT row = G->row, *RESTRICT next = G->next, *RESTRICT twin = G->twin;
    ST_int *RESTRICT head = G->head;
    ST_double *RESTRICT val = G->val;
    ST_int ncol = 0, nzero = 0;
    size_t reported = 0;
    for (ST_int step = 0;; step++)
    {
        /* up to seconds long: Break gives NULL, as no memory does (callers
         * tell the two apart by ctools_cancel_requested()) */
        if ((step & 1023) == 1023 && ctools_cancel_requested())
            return HCL_CANCELLED;
        if (parts && (step & 63) == 63)
        {
            if (hcl_stopped(H))
                return HCL_STOPPED;
            if (B->nnz - reported >= HCL_REPORT_ENTRIES)
            {
                const int over = hcl_report(H, B->nnz - reported);
                reported = B->nnz;
                if (over)
                    return HCL_OVER;
            }
        }
        const ST_int i = hcl_pop(q);
        if (i < 0)
            break;
        /* live entries of vertex i */
        ST_int len = 0;
        for (ST_int e = head[i]; e >= 0; e = next[e])
        {
            if (!(val[e] > 0.0))
                continue;
            if (len == S->cap && hcl_star_grow(S, len))
                return HCL_NOMEM;
            S->cs[len].entry = e;
            S->cs[len].row = row[e];
            S->cs[len].val = val[e];
            len++;
        }
        if (len == 0)
        {
            /* the last vertex of its component: no pivot, held at zero */
            B->zero[nzero++] = vbase + i;
            continue;
        }
        hdfe_lap_leaf *RESTRICT cs = S->cs;
        ST_double *RESTRICT cum = S->cum;

        /* parallel edges merge; the twin of each absorbed entry dies */
        hcl_sort(cs, len, 0);
        ST_int last = -1, current = -1;
        for (ST_int x = 0; x < len; x++)
        {
            if (cs[x].row != current)
            {
                current = cs[x].row;
                cs[++last] = cs[x];
            }
            else
            {
                cs[last].val += cs[x].val;
                val[twin[cs[x].entry]] = 0.0;
                if (!parts || !bnd[current])
                    hcl_decrease(q, current);
            }
        }
        len = last + 1;
        hcl_sort(cs, len, 1);

        B->col[ncol] = vbase + i;
        B->colptr[ncol] = B->nnz;
        ST_double total = 0.0;
        for (ST_int x = 0; x < len; x++)
        {
            total += cs[x].val;
            cum[x] = total;
        }
        ST_double wdeg = total, scale = 1.0;
        for (ST_int at = 0; at < len - 1; at++)
        {
            const ST_int e = cs[at].entry, j = cs[at].row, back = twin[e];
            const ST_double f = cs[at].val * scale / wdeg;
            const ST_int k = cs[hcl_draw_later(cum, at, len, state)].row;
            if (!parts || !bnd[k])
                hcl_increase(q, k);
            const ST_double fill = f * (1.0 - f) * wdeg;
            /* j's entry for i now names k; i's entry moves to k's list and names j */
            row[back] = k;
            val[back] = fill;
            twin[back] = e;
            next[e] = head[k];
            head[k] = e;
            twin[e] = back;
            val[e] = fill;
            row[e] = j;
            scale *= 1.0 - f;
            wdeg *= (1.0 - f) * (1.0 - f);
            if (hcl_push(B, vbase + j, f))
                return HCL_NOMEM;
        }
        {
            const ST_int e = cs[len - 1].entry, j = cs[len - 1].row;
            if (!parts || !bnd[j])
                hcl_decrease(q, j);
            val[twin[e]] = 0.0;
            if (hcl_push(B, vbase + j, 1.0))
                return HCL_NOMEM;
            const ST_double d = cs[len - 1].val * scale;
            if (d > 0.0)
                B->dinv[ncol] = 1.0 / d;
            else
            {
                B->dinv[ncol] = 0.0;
                B->zero[nzero++] = vbase + i;
            }
        }
        ncol++;
        if (!parts && max_entries && B->nnz > max_entries)
            return HCL_OVER;
    }
    B->ncol = ncol;
    B->nzero = nzero;
    B->colptr[ncol] = B->nnz;
    if (parts && hcl_report(H, B->nnz - reported))
        return HCL_OVER;
    return HCL_OK;
}

/* The seed of the vertices eliminated in turn, and what a part's own is
 * derived with */
#define HCL_SEED UINT64_C(0x9E3779B97F4A7C15)
#define HCL_SEED_PART UINT64_C(0xD1B54A32D192ED03)

/* Whether the factor in turn of a merged graph of m edges is bound to pass
 * max_entries: every edge is eliminated once and leaves an entry, and the
 * edges that the eliminations add leave more */
static inline int hcl_edges_over(long long m, size_t max_entries)
{
    return HCL_FILL_LEAST * (double)m > (double)max_entries;
}

/*
 * The factor, into B, of the graph with the m edges (eu, ev, ew; rewritten)
 * on the vertices 0..n-1, eliminated in turn. limited: B may hold
 * max_entries entries at most (so 0 allows none). whole: the graph is one
 * that has no parts, max_entries is the limit of a factor made by parts, of
 * which this one may hold its share (HCL_TURN_SHARE), and a merged graph
 * with too many edges for that (hcl_edges_over) is not started. Returns
 * HCL_OK or the reason; B's arrays are the caller's to free either way.
 */
static int hcl_factor_serial(ST_int n, ST_int m, ST_int *eu, ST_int *ev, ST_double *ew,
                             int limited, size_t max_entries, int whole, hcl_block *B)
{
    HDFE_TRACE_T0();
    const ST_int m_in = m;
    m = hcl_merge_edges(n, m, eu, ev, ew);
    if (m < 0)
        return HCL_NOMEM;
    HDFE_TRACE("lap merge n=%d edges %d -> %d", (int)n, (int)m_in, (int)m);
    (void)m_in;
    if (limited && whole)
    {
        const ST_int psize = (ST_int)1 << HCL_PART_SHIFT;
        const int small = ((long long)n + psize - 1) / psize < HCL_PART_MIN &&
                          (long long)m <= (long long)HCL_TURN_SPARSE * n;
        max_entries = (size_t)((small ? HCL_TURN_SHARE_SMALL : HCL_TURN_SHARE) * (double)max_entries);
        if (hcl_edges_over(m, max_entries))
            return HCL_OVER;
    }
    if (limited && m > 0 && !max_entries)
        return HCL_OVER;

    const size_t entries = (size_t)2 * (size_t)(m > 0 ? m : 1);
    hcl_lists G;
    hcl_queue q;
    hcl_star S;
    memset(&q, 0, sizeof(q));
    G.row = (ST_int *)malloc(entries * sizeof(ST_int));
    G.next = (ST_int *)malloc(entries * sizeof(ST_int));
    G.twin = (ST_int *)malloc(entries * sizeof(ST_int));
    G.val = (ST_double *)malloc(entries * sizeof(ST_double));
    G.head = (ST_int *)malloc((size_t)n * sizeof(ST_int));
    q.n = n;
    q.nlists = n + 2 + (ST_int)(((long long)2 * m) / n);
    q.prev = (ST_int *)malloc((size_t)n * sizeof(ST_int));
    q.next = (ST_int *)malloc((size_t)n * sizeof(ST_int));
    q.key = (ST_int *)malloc((size_t)n * sizeof(ST_int));
    q.lists = (ST_int *)malloc((size_t)q.nlists * sizeof(ST_int));
    S.cap = 64;
    S.cs = (hdfe_lap_leaf *)malloc((size_t)S.cap * sizeof(*S.cs));
    S.cum = (ST_double *)malloc((size_t)S.cap * sizeof(ST_double));
    B->col = (ST_int *)malloc((size_t)n * sizeof(ST_int));
    B->zero = (ST_int *)malloc((size_t)n * sizeof(ST_int));
    B->colptr = (size_t *)malloc(((size_t)n + 1) * sizeof(size_t));
    B->dinv = (ST_double *)malloc((size_t)n * sizeof(ST_double));
    int rc = HCL_NOMEM;
    if (G.row && G.next && G.twin && G.val && G.head && q.prev && q.next && q.key && q.lists &&
        S.cs && S.cum && B->col && B->zero && B->colptr && B->dinv)
    {
        hcl_lists_fill(&G, n, m, eu, ev, ew, q.key);
        hcl_queue_fill(&q, n, NULL);
        uint64_t state = HCL_SEED;
        rc = hcl_eliminate(&G, &q, &S, B, &state, 0, 0, NULL, NULL, limited ? max_entries : 0);
        HDFE_TRACE("lap factor in turn: %d columns, %zu entries (rc %d)", (int)B->ncol, B->nnz, rc);
    }
    free(G.row);
    free(G.next);
    free(G.twin);
    free(G.val);
    free(G.head);
    free(q.prev);
    free(q.next);
    free(q.key);
    free(q.lists);
    free(S.cs);
    free(S.cum);
    return rc;
}

/* ------------------------------------------------------------------------
 * Parts
 * ---------------------------------------------------------------------- */

/* An edge across as a part holds it: its own endpoint by its number within
 * the part, the other one by its number in the graph */
typedef struct
{
    ST_int u, v;
    ST_double w;
} hcl_cut;

/* What the factorization by parts allocates beside the columns */
typedef struct
{
    ST_int *cnt;                 /* chunks x parts x 2: edges inside a part and across */
    ST_int *iu, *iv;             /* edges inside the parts, part after part */
    ST_double *iw;
    hcl_cut *cut;                /* edges across, twice: in the part of each endpoint */
    ST_int *ibase, *cbase;       /* P + 1: where each part's start */
    ST_int *mi, *cm, *cown, *nb; /* P: merged edges inside, across, across with the smaller
                                  * endpoint here; vertices with an edge across */
    unsigned char *bnd;          /* n: has an edge across */
    ST_int *brank;               /* n: its number among those of its part */
    ST_int *bbase;               /* P + 1: where each part's start among all of them */
    ST_int *bglob;               /* the vertex of each */
    ST_int *row, *next, *twin, *head, *qprev, *qnext, *key, *lists;
    ST_double *val;
    ST_int *lbase;               /* P + 1: each part's bucket lists */
    ST_int *ru, *rv;             /* the edges the parts leave, part after part */
    ST_double *rw;
    ST_int *rbase, *nr;          /* P + 1: where each part's go; P: how many it left */
} hcl_parts_work;

static void hcl_parts_work_free(hcl_parts_work *W)
{
    free(W->cnt);
    free(W->iu);
    free(W->iv);
    free(W->iw);
    free(W->cut);
    free(W->ibase);
    free(W->cbase);
    free(W->mi);
    free(W->cm);
    free(W->cown);
    free(W->nb);
    free(W->bnd);
    free(W->brank);
    free(W->bbase);
    free(W->bglob);
    free(W->row);
    free(W->next);
    free(W->twin);
    free(W->head);
    free(W->qprev);
    free(W->qnext);
    free(W->key);
    free(W->lists);
    free(W->val);
    free(W->lbase);
    free(W->ru);
    free(W->rv);
    free(W->rw);
    free(W->rbase);
    free(W->nr);
}

/* Whether a loop over the parts or the edges may open a team */
static inline int hcl_team(size_t work)
{
#ifdef _OPENMP
    return work > HDFE_COEF_PARALLEL_MIN && omp_get_level() == 0 && omp_get_max_threads() > 1;
#else
    (void)work;
    return 0;
#endif
}

/* ------------------------------------------------------------------------
 * Parts grown from the graph
 * ---------------------------------------------------------------------- */

/* A vertex while the parts are grown */
typedef struct
{
    ST_int start; /* its neighbors, in the list of them all */
    ST_int deg;   /* how many */
    ST_int cnt;   /* without a place: those in the part being grown; with one:
                   * those not in its part */
    ST_int place; /* its number in the new order; -1: none yet */
} hcl_grow_vertex;

/* A vertex waiting in a bucket, and what is below it in the bucket's stack */
typedef struct
{
    ST_int vertex, below;
} hcl_grow_wait;

/* The len numbers of a, each kept once (in the order of their first places,
 * or sorted); returns how many are left. scratch: room for `room` numbers,
 * len at least. n: every number is below it. */
static ST_int hcl_grow_unique(ST_int *a, ST_int len, ST_int *scratch, ST_int room, ST_int n)
{
    ST_int kept = 1;
    if (len <= 8)
    {
        for (ST_int i = 1; i < len; i++)
        {
            const ST_int x = a[i];
            ST_int j = 0;
            while (j < kept && a[j] != x)
                j++;
            if (j == kept)
                a[kept++] = x;
        }
        return len < 1 ? len : kept;
    }
    int bits = 4;
    while (((ST_int)1 << bits) < 2 * (long long)len && bits < 30)
        bits++;
    if (((long long)1 << bits) <= room && ((long long)1 << bits) >= 2 * (long long)len)
    {
        /* a table at most half full of the numbers seen (the stars of a
         * block's rows repeat every pair: lists of 77 and 141 numbers of
         * which 6 and 22 differ, benchmarks/benchmark_hdfe_coef.c designs
         * akmchain and wfyr); a third of the time of sorting them */
        const uint32_t mask = ((uint32_t)1 << bits) - 1;
        memset(scratch, 0xFF, ((size_t)1 << bits) * sizeof(ST_int));
        kept = 0;
        for (ST_int i = 0; i < len; i++)
        {
            const ST_int x = a[i];
            uint32_t h = ((uint32_t)x * UINT32_C(2654435761)) >> (32 - bits);
            while (scratch[h] >= 0 && scratch[h] != x)
                h = (h + 1) & mask;
            if (scratch[h] < 0)
            {
                scratch[h] = x;
                a[kept++] = x;
            }
        }
        return kept;
    }
    /* a list that takes most of its range's room (a hub's): sorted by
     * counting, eleven bits of the numbers at a time */
    ST_int count[2048];
    ST_int *from = a, *to = scratch;
    for (int shift = 0; shift < 31 && ((n - 1) >> shift) != 0; shift += 11)
    {
        memset(count, 0, sizeof(count));
        for (ST_int i = 0; i < len; i++)
            count[(from[i] >> shift) & 2047]++;
        ST_int at = 0;
        for (int d = 0; d < 2048; d++)
        {
            const ST_int k = count[d];
            count[d] = at;
            at += k;
        }
        for (ST_int i = 0; i < len; i++)
            to[count[(from[i] >> shift) & 2047]++] = from[i];
        ST_int *t = from;
        from = to;
        to = t;
    }
    if (from != a)
        memcpy(a, from, (size_t)len * sizeof(ST_int));
    for (ST_int i = 1; i < len; i++)
    {
        if (a[i] != a[kept - 1])
            a[kept++] = a[i];
    }
    return kept;
}

/* The bucket of a vertex with cnt of its deg neighbors in the part */
static inline int hcl_grow_bucket(ST_int cnt, ST_int deg)
{
    /* a division of 32 bits costs a third of one of 64 on many processors */
    if (deg < ((ST_int)1 << 27))
        return (int)((uint32_t)(HCL_GROW_BUCKETS - 1) * (uint32_t)cnt / (uint32_t)deg);
    return (int)(((long long)(HCL_GROW_BUCKETS - 1) * cnt) / deg);
}

/*
 * Every vertex's distinct neighbors: V[v].start and V[v].deg, the lists
 * themselves in adj (room for 2 m); *neighbors is the sum of the deg.
 * The ends of the edges are dealt to ranges of 2^HCL_PART_SHIFT vertices,
 * chunk of the edge list after chunk (as hcl_factor_parts() deals its
 * edges), and every range then puts what it got in order of its vertices
 * and drops the neighbors that repeat: three passes that a team shares, the
 * same lists whatever the threads. Returns HCL_OK or HCL_NOMEM.
 */
static int hcl_grow_neighbors(ST_int n, ST_int m, const ST_int *eu, const ST_int *ev,
                              hcl_grow_vertex *V, ST_int *adj, long long *neighbors, int team)
{
    const int shift = HCL_PART_SHIFT;
    const ST_int psize = (ST_int)1 << shift, pmask = psize - 1;
    const int P = (int)(((long long)n + psize - 1) >> shift);
    int nchunk = (int)(m / HCL_EDGE_CHUNK_MIN);
    nchunk = nchunk < 1 ? 1 : nchunk > HCL_EDGE_CHUNKS ? HCL_EDGE_CHUNKS : nchunk;
    int rc = HCL_NOMEM;
    long long total = 0;
    (void)team;
    ST_int *cnt = (ST_int *)calloc((size_t)nchunk * (size_t)P, sizeof(ST_int));
    ST_int *base = (ST_int *)malloc(((size_t)P + 1) * sizeof(ST_int));
    unsigned short *own = (unsigned short *)malloc((size_t)2 * (size_t)m * sizeof(unsigned short));
    ST_int *other = (ST_int *)malloc((size_t)2 * (size_t)m * sizeof(ST_int));
    if (!cnt || !base || !own || !other)
        goto done;
#pragma omp parallel for schedule(dynamic, 1) if (team)
    for (int c = 0; c < nchunk; c++)
    {
        ST_int *RESTRICT cc = cnt + (size_t)c * (size_t)P;
        const ST_int e0 = (ST_int)((long long)m * c / nchunk);
        const ST_int e1 = (ST_int)((long long)m * (c + 1) / nchunk);
        for (ST_int e = e0; e < e1; e++)
        {
            const ST_int u = eu[e], v = ev[e];
            if (u == v)
                continue;
            cc[u >> shift]++;
            cc[v >> shift]++;
        }
    }
    {
        ST_int at = 0;
        for (int p = 0; p < P; p++)
        {
            base[p] = at;
            for (int c = 0; c < nchunk; c++)
            {
                const ST_int k = cnt[(size_t)c * (size_t)P + (size_t)p];
                cnt[(size_t)c * (size_t)P + (size_t)p] = at;
                at += k;
            }
        }
        base[P] = at;
    }
#pragma omp parallel for schedule(dynamic, 1) if (team)
    for (int c = 0; c < nchunk; c++)
    {
        ST_int *RESTRICT cc = cnt + (size_t)c * (size_t)P;
        const ST_int e0 = (ST_int)((long long)m * c / nchunk);
        const ST_int e1 = (ST_int)((long long)m * (c + 1) / nchunk);
        for (ST_int e = e0; e < e1; e++)
        {
            const ST_int u = eu[e], v = ev[e];
            if (u == v)
                continue;
            const ST_int a = cc[u >> shift]++, b = cc[v >> shift]++;
            own[a] = (unsigned short)(u & pmask);
            other[a] = v;
            own[b] = (unsigned short)(v & pmask);
            other[b] = u;
        }
    }
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : total) if (team)
    for (int p = 0; p < P; p++)
    {
        const ST_int first = (ST_int)p << shift, np = n - first < psize ? n - first : psize;
        const ST_int b0 = base[p], b1 = base[p + 1];
        ST_int at[((ST_int)1 << HCL_PART_SHIFT) + 1];
        for (ST_int v = 0; v <= np; v++)
            at[v] = 0;
        for (ST_int x = b0; x < b1; x++)
            at[own[x] + 1]++;
        for (ST_int v = 0; v < np; v++)
            at[v + 1] += at[v];
        for (ST_int v = 0; v < np; v++)
            V[first + v].start = b0 + at[v];
        for (ST_int x = b0; x < b1; x++)
            adj[b0 + at[own[x]]++] = other[x];
        /* at[v] is now where v's list ends */
        for (ST_int v = 0; v < np; v++)
        {
            hcl_grow_vertex *T = &V[first + v];
            /* what was dealt to the range has been copied: free room */
            T->deg = hcl_grow_unique(adj + T->start, b0 + at[v] - T->start, other + b0, b1 - b0,
                                     n);
            T->cnt = 0;
            T->place = -1;
            total += T->deg;
        }
    }
    *neighbors = total;
    rc = HCL_OK;
done:
    free(cnt);
    free(base);
    free(own);
    free(other);
    return rc;
}

/*
 * An order of the vertices whose ranges of 2^HCL_PART_SHIFT are parts with
 * few neighbors elsewhere, for a graph whose own numbers say nothing about
 * who is connected to whom (identifiers in sorted order). A part grows from
 * the first vertex without one by taking, again and again, the vertex next
 * to it with the largest share of its neighbors inside (the latest to reach
 * that share among equals), until it is full; a vertex all of whose
 * neighbors are in its part costs the factorization by parts nothing.
 * Parallel edges count once and weights are not read.
 *
 * A vertex next to the part waits in the stack of its share's bucket. It is
 * pushed again when its share reaches a higher bucket and never taken out:
 * what a pop finds is checked against the vertex's share now, which only
 * grows while the part does. Every part fills the stacks' array from its
 * start, so that stays in the cache.
 *
 * Returns HCL_OK with *order set (order[place] = vertex; the caller frees
 * it) and the edges renumbered by place when at most HCL_BOUNDARY_MOST of
 * the vertices have a neighbor in another part; HCL_OK with *order NULL and
 * the edges as they were when the graph has too few vertices for parts or
 * does not split (the growth stops early once that shows); or the reason it
 * stopped for, HCL_OVER when the graph has more edges than a factor within
 * max_entries allows (0: no limit). The order depends on the graph alone:
 * the neighbors are listed by a team, the same lists whatever the threads,
 * and one thread grows the parts.
 *
 * Growing takes 50 to 80 ns a vertex and listing the neighbors 3 ns an edge
 * with 12 threads: 27 ms and 3 ms for 488,187 vertices and 1.17 million
 * edges, where factoring by parts instead of in turn saves 200 ms and 4.7
 * of the 6.4 ms of every solve of three columns
 * (benchmarks/benchmark_hdfe_coef.c with BENCH_SCRAMBLE=1: akmsmall at 10M
 * rows, method lap, 12 threads; 6 ms for the 50,000 vertices of akmhard,
 * saving 21 ms and 0.6 of 1.0 ms a solve). The vertices on a boundary are
 * 6.5% and 11.6% there, against 10.9% and 18.9% for the ranges of the same
 * designs numbered in the order of the data. A graph that does not split
 * (the same benchmark: akmreg, school, wfyr, 77% to 98% on a boundary after
 * an eighth of the vertices) is given up at that point, 4 ms into 50,000
 * vertices and half a million edges. The smallest graphs with parts gain
 * with a team and lose a little without: 10,000 vertices in 5 parts (akmhard
 * at 2M rows, four columns) take 0.0216 s instead of 0.0240 s with 12
 * threads and 0.0540 s instead of 0.0523 s with one.
 */
static int hcl_grow(ST_int n, ST_int m, ST_int *eu, ST_int *ev, size_t max_entries,
                    ST_int **order_out)
{
    *order_out = NULL;
    const ST_int psize = (ST_int)1 << HCL_PART_SHIFT;
    if (((long long)n + psize - 1) / psize < HCL_PART_MIN || m < 1)
        return HCL_OK;
    HDFE_TRACE_T0();
    const int team = hcl_team((size_t)m * HCL_EDGE_WORK);
    int rc = HCL_NOMEM;
    hcl_grow_wait *wait = NULL;
    long long neighbors = 0;
    ST_int *adj = (ST_int *)malloc((size_t)2 * (size_t)m * sizeof(ST_int));
    ST_int *order = (ST_int *)malloc((size_t)n * sizeof(ST_int));
    hcl_grow_vertex *V = (hcl_grow_vertex *)malloc((size_t)n * sizeof(hcl_grow_vertex));
    if (!adj || !order || !V)
        goto done;
    rc = hcl_grow_neighbors(n, m, eu, ev, V, adj, &neighbors, team);
    if (rc != HCL_OK)
        goto done;
    rc = HCL_NOMEM;
    HDFE_TRACE("lap grow: %lld neighbors of %d vertices, %d edges%s", neighbors, (int)n, (int)m,
               team ? "" : " (one thread)");
    /* a graph of more distinct edges than half the limit is not factored by
     * parts (hcl_factor_parts) and, its limit being lower, not in turn
     * either: the neighbors count them, which saves the growing */
    if (max_entries && (size_t)(neighbors / 2) > max_entries / 2)
    {
        rc = HCL_OVER;
        goto done;
    }
    /* a part pushes once per neighbor of its vertices at most */
    wait = (hcl_grow_wait *)malloc((size_t)(neighbors > 0 ? neighbors : 1) * sizeof(*wait));
    if (!wait)
        goto done;
    {
        ST_int top[HCL_GROW_BUCKETS];
        for (int b = 0; b < HCL_GROW_BUCKETS; b++)
            top[b] = -1;
        /* inside: placed vertices with every neighbor in their own part */
        ST_int placed = 0, first = 0, cursor = 0, nwait = 0, inside = 0;
        const ST_int judge = n / HCL_GROW_JUDGE;
        while (placed < n)
        {
            ST_int v = -1;
            for (int b = HCL_GROW_BUCKETS - 1; b >= 0 && v < 0; b--)
            {
                while (top[b] >= 0)
                {
                    const hcl_grow_wait t = wait[top[b]];
                    top[b] = t.below;
                    const hcl_grow_vertex *T = &V[t.vertex];
                    if (T->place < 0 && hcl_grow_bucket(T->cnt, T->deg) == b)
                    {
                        v = t.vertex;
                        break;
                    }
                }
            }
            if (v < 0)
            {
                while (V[cursor].place >= 0)
                    cursor++;
                v = cursor;
            }
            hcl_grow_vertex *T = &V[v];
            const ST_int *nb = adj + T->start;
            const ST_int deg = T->deg;
            T->place = placed;
            order[placed++] = v;
            const int full = placed - first == psize || placed == n;
            /* its neighbors: those of its part have one neighbor fewer
             * elsewhere, the others wait for the part unless it is full */
            ST_int mine = 0;
            for (ST_int a = 0; a < deg; a++)
            {
                const ST_int w = nb[a];
                hcl_grow_vertex *W = &V[w];
                if (W->place >= 0)
                {
                    if (W->place >= first)
                    {
                        mine++;
                        inside += --W->cnt == 0;
                    }
                    continue;
                }
                if (full)
                    continue;
                const int was = W->cnt ? hcl_grow_bucket(W->cnt, W->deg) : -1;
                W->cnt++;
                const int b = hcl_grow_bucket(W->cnt, W->deg);
                if (b != was)
                {
                    wait[nwait].vertex = w;
                    wait[nwait].below = top[b];
                    top[b] = nwait++;
                }
            }
            T->cnt = deg - mine;
            inside += T->cnt == 0;
            if (!full)
                continue;
            /* the part is full: the vertices next to it wait for another */
            for (ST_int x = 0; x < nwait; x++)
            {
                hcl_grow_vertex *W = &V[wait[x].vertex];
                if (W->place < 0)
                    W->cnt = 0;
            }
            nwait = 0;
            for (int b = 0; b < HCL_GROW_BUCKETS; b++)
                top[b] = -1;
            first = placed;
            if (ctools_cancel_requested())
            {
                rc = HCL_CANCELLED;
                goto done;
            }
            if (placed >= judge && placed < n &&
                (double)(placed - inside) > HCL_BOUNDARY_MOST * (double)placed)
            {
                HDFE_TRACE("lap grow: given up, %d of %d placed vertices on a boundary",
                           (int)(placed - inside), (int)placed);
                rc = HCL_OK;
                goto done;
            }
        }
        HDFE_TRACE("lap grow: %d of %d vertices on a boundary", (int)(n - inside), (int)n);
        if ((double)(n - inside) > HCL_BOUNDARY_MOST * (double)n)
        {
            rc = HCL_OK;
            goto done;
        }
    }
#pragma omp parallel for schedule(static) if (team)
    for (ST_int e = 0; e < m; e++)
    {
        eu[e] = V[eu[e]].place;
        ev[e] = V[ev[e]].place;
    }
    *order_out = order;
    order = NULL;
    rc = HCL_OK;
done:
    free(adj);
    free(order);
    free(V);
    free(wait);
    return rc;
}

/* The edges across of one part (mc of them, in input order) put in order of
 * their own endpoint and then of the other, parallel ones added up in input
 * order; marks the vertices that have one. first: the number in the graph of
 * the part's first vertex. Returns how many are left, *own of them with the
 * smaller endpoint here, or -1 without memory. */
static ST_int hcl_cut_merge(hcl_cut *cut, ST_int mc, ST_int np, ST_int first, hcl_star *S,
                            unsigned char *bnd, ST_int *own)
{
    *own = 0;
    if (mc == 0)
        return 0;
    ST_int *ptr = (ST_int *)calloc((size_t)np + 2, sizeof(ST_int));
    hcl_cut *tmp = (hcl_cut *)malloc((size_t)mc * sizeof(hcl_cut));
    ST_int out = -1;
    if (!ptr || !tmp)
        goto done;
    for (ST_int e = 0; e < mc; e++)
        ptr[cut[e].u + 2]++;
    for (ST_int v = 0; v < np; v++)
        ptr[v + 2] += ptr[v + 1];
    for (ST_int e = 0; e < mc; e++)
        tmp[ptr[cut[e].u + 1]++] = cut[e];
    ST_int kept = 0;
    for (ST_int u = 0; u < np; u++)
    {
        const ST_int len = ptr[u + 1] - ptr[u];
        if (len == 0)
            continue;
        bnd[u] = 1;
        while (len > S->cap)
        {
            if (hcl_star_grow(S, 0))
                goto done;
        }
        const hcl_cut *g = tmp + ptr[u];
        for (ST_int x = 0; x < len; x++)
        {
            S->cs[x].entry = x;
            S->cs[x].row = g[x].v;
            S->cs[x].val = g[x].w;
        }
        hcl_sort(S->cs, len, 0);
        for (ST_int x = 0; x < len; x++)
        {
            if (x > 0 && S->cs[x].row == S->cs[x - 1].row)
                cut[kept - 1].w += S->cs[x].val;
            else
            {
                cut[kept].u = u;
                cut[kept].v = S->cs[x].row;
                cut[kept].w = S->cs[x].val;
                *own += first + u < S->cs[x].row;
                kept++;
            }
        }
    }
    out = kept;
done:
    free(ptr);
    free(tmp);
    return out;
}

/* One part's turn in the second loop of hcl_factor_parts(): its interior
 * vertices eliminated into its block, and the edges that leaves among its
 * other vertices, with the part's own edges across, written to the list of
 * the graph that is left (numbered by W->bbase and W->brank). Returns HCL_OK
 * or the reason it stopped for. */
static int hcl_part_factor(hdfe_lap *L, hcl_parts_work *W, hcl_shared *H, hcl_star *S, int p,
                           ST_int n)
{
    const int shift = HCL_PART_SHIFT;
    const ST_int psize = (ST_int)1 << shift;
    const ST_int first = (ST_int)p << shift, np = n - first < psize ? n - first : psize;
    const ST_int mi = W->mi[p], nbp = W->nb[p], bb = W->bbase[p];
    const unsigned char *bnd = W->bnd + first;
    const ST_int *brank = W->brank + first;
    hcl_block *B = &L->part[p];
    B->col = L->pcol + first;
    B->zero = L->pzero + first;
    B->colptr = L->pcolptr + first + p;
    B->dinv = L->pdinv + first;
    B->colptr[0] = 0;
    ST_int *ru = W->ru + W->rbase[p], *rv = W->rv + W->rbase[p];
    ST_double *rw = W->rw + W->rbase[p];
    ST_int nr = 0;
    if (mi > 0)
    {
        /* the part's lists, its vertices and entries numbered from zero */
        const size_t eoff = (size_t)2 * (size_t)W->ibase[p];
        hcl_lists G;
        hcl_queue q;
        G.row = W->row + eoff;
        G.next = W->next + eoff;
        G.twin = W->twin + eoff;
        G.val = W->val + eoff;
        G.head = W->head + first;
        q.prev = W->qprev + first;
        q.next = W->qnext + first;
        q.key = W->key + first;
        q.lists = W->lists + W->lbase[p];
        q.n = np;
        q.nlists = W->lbase[p + 1] - W->lbase[p];
        hcl_lists_fill(&G, np, mi, W->iu + W->ibase[p], W->iv + W->ibase[p], W->iw + W->ibase[p],
                       q.key);
        hcl_queue_fill(&q, np, bnd);
        /* firms' factors end with 1.2 to 1.8 entries per edge */
        B->cap = (size_t)2 * (size_t)mi + 16;
        B->rowval = (ST_int *)malloc(B->cap * sizeof(ST_int));
        B->fval = (ST_double *)malloc(B->cap * sizeof(ST_double));
        if (!B->rowval || !B->fval)
            return HCL_NOMEM;
        uint64_t state = HCL_SEED ^ ((uint64_t)(p + 1) * HCL_SEED_PART);
        if (!state)
            state = HCL_SEED;
        const int why = hcl_eliminate(&G, &q, S, B, &state, first, 1, bnd, H, 0);
        if (why != HCL_OK)
            return why;
        /* the edges left, each from its smaller endpoint, parallel ones
         * added up */
        for (ST_int u = 0; u < np && nbp > 0; u++)
        {
            if (!bnd[u])
                continue;
            ST_int len = 0;
            for (ST_int e = G.head[u]; e >= 0; e = G.next[e])
            {
                if (!(G.val[e] > 0.0) || G.row[e] < u)
                    continue;
                if (len == S->cap && hcl_star_grow(S, len))
                    return HCL_NOMEM;
                S->cs[len].entry = e;
                S->cs[len].row = G.row[e];
                S->cs[len].val = G.val[e];
                len++;
            }
            hcl_sort(S->cs, len, 0);
            for (ST_int x = 0; x < len; x++)
            {
                if (x > 0 && S->cs[x].row == S->cs[x - 1].row)
                    rw[nr - 1] += S->cs[x].val;
                else
                {
                    ru[nr] = bb + brank[u];
                    rv[nr] = bb + brank[S->cs[x].row];
                    rw[nr] = S->cs[x].val;
                    nr++;
                }
            }
        }
    }
    else
    {
        /* no edge inside: its interior vertices have no edge at all */
        ST_int nzero = 0;
        for (ST_int v = 0; v < np; v++)
        {
            if (!bnd[v])
                B->zero[nzero++] = first + v;
        }
        B->nzero = nzero;
    }
    for (ST_int v = 0; v < np; v++)
    {
        if (bnd[v])
            W->bglob[bb + brank[v]] = first + v;
    }
    const hcl_cut *cut = W->cut + W->cbase[p];
    for (ST_int x = 0; x < W->cm[p]; x++)
    {
        const ST_int v = cut[x].v;
        if (first + cut[x].u > v)
            continue;
        ru[nr] = bb + brank[cut[x].u];
        rv[nr] = W->bbase[v >> shift] + W->brank[v];
        rw[nr] = cut[x].w;
        nr++;
    }
    W->nr[p] = nr;
    return HCL_OK;
}

/*
 * The factor by parts of the graph with the m edges (eu, ev, ew; read only)
 * on the vertices 0..n-1. Returns HCL_OK with *made set and the factor in L,
 * HCL_OK with *made clear when the graph does not split (it is to be
 * factored in turn), or the reason it stopped for. L is the caller's to
 * free either way. order: NULL, or the order of hcl_grow() that the edges
 * are numbered by (order[place] = vertex): the parts are ranges of that
 * order, and the factor is handed back in the vertices' own numbers.
 */
static int hcl_factor_parts(hdfe_lap *L, ST_int n, ST_int m, const ST_int *eu, const ST_int *ev,
                            const ST_double *ew, const ST_int *order, size_t max_entries,
                            int *made)
{
    *made = 0;
    const int shift = HCL_PART_SHIFT;
    const ST_int psize = (ST_int)1 << shift, pmask = psize - 1;
    const int P = (int)(((long long)n + psize - 1) >> shift);
    if (P < HCL_PART_MIN || m < 1)
        return HCL_OK;
    HDFE_TRACE_T0();
    int nchunk = (int)(m / HCL_EDGE_CHUNK_MIN);
    nchunk = nchunk < 1 ? 1 : nchunk > HCL_EDGE_CHUNKS ? HCL_EDGE_CHUNKS : nchunk;
    const int team = hcl_team((size_t)m * HCL_EDGE_WORK);
    hcl_parts_work W;
    memset(&W, 0, sizeof(W));
    hcl_shared H;
    memset(&H, 0, sizeof(H));
    H.max_entries = max_entries;
    int rc = HCL_NOMEM;

    /* every chunk's edges by part: inside it, or across (counted in both) */
    W.cnt = (ST_int *)calloc((size_t)nchunk * (size_t)P * 2, sizeof(ST_int));
    W.ibase = (ST_int *)malloc(((size_t)P + 1) * sizeof(ST_int));
    W.cbase = (ST_int *)malloc(((size_t)P + 1) * sizeof(ST_int));
    if (!W.cnt || !W.ibase || !W.cbase)
        goto done;
#pragma omp parallel for schedule(static) if (team)
    for (int c = 0; c < nchunk; c++)
    {
        ST_int *RESTRICT cc = W.cnt + (size_t)c * (size_t)P * 2;
        const ST_int e0 = (ST_int)((long long)m * c / nchunk);
        const ST_int e1 = (ST_int)((long long)m * (c + 1) / nchunk);
        for (ST_int e = e0; e < e1; e++)
        {
            const ST_int u = eu[e], v = ev[e];
            if (u == v || !(ew[e] > 0.0))
                continue;
            const ST_int pu = u >> shift, pv = v >> shift;
            if (pu == pv)
                cc[2 * pu]++;
            else
            {
                cc[2 * pu + 1]++;
                cc[2 * pv + 1]++;
            }
        }
    }
    /* counts to places: each part's edges in the order of the chunks */
    long long inside = 0, across = 0;
    for (int p = 0; p < P; p++)
    {
        W.ibase[p] = (ST_int)inside;
        W.cbase[p] = (ST_int)across;
        for (int c = 0; c < nchunk; c++)
        {
            ST_int *cc = W.cnt + ((size_t)c * (size_t)P + (size_t)p) * 2;
            const ST_int ni = cc[0], nc = cc[1];
            cc[0] = (ST_int)inside;
            cc[1] = (ST_int)across;
            inside += ni;
            across += nc;
        }
    }
    W.ibase[P] = (ST_int)inside;
    W.cbase[P] = (ST_int)across;
    /* an edge across gives two vertices a neighbor elsewhere, at most: with
     * more of them than half the vertices, hardly any vertex has none (for
     * grown parts the vertices were counted) */
    if (!order && across / 2 > (long long)(n / 2))
    {
        HDFE_TRACE("lap parts: %d parts, %lld edges inside, %lld across: in turn", P, inside,
                   across / 2);
        rc = HCL_OK;
        goto done;
    }
    {
        const size_t mi = (size_t)(inside > 0 ? inside : 1), mc = (size_t)(across > 0 ? across : 1);
        W.iu = (ST_int *)malloc(mi * sizeof(ST_int));
        W.iv = (ST_int *)malloc(mi * sizeof(ST_int));
        W.iw = (ST_double *)malloc(mi * sizeof(ST_double));
        W.cut = (hcl_cut *)malloc(mc * sizeof(hcl_cut));
        W.mi = (ST_int *)calloc((size_t)P, sizeof(ST_int));
        W.cm = (ST_int *)calloc((size_t)P, sizeof(ST_int));
        W.cown = (ST_int *)calloc((size_t)P, sizeof(ST_int));
        W.nb = (ST_int *)calloc((size_t)P, sizeof(ST_int));
        W.bnd = (unsigned char *)calloc((size_t)n, 1);
        W.brank = (ST_int *)malloc((size_t)n * sizeof(ST_int));
        W.bbase = (ST_int *)malloc(((size_t)P + 1) * sizeof(ST_int));
        if (!W.iu || !W.iv || !W.iw || !W.cut || !W.mi || !W.cm || !W.cown || !W.nb || !W.bnd ||
            !W.brank || !W.bbase)
            goto done;
    }
#pragma omp parallel for schedule(static) if (team)
    for (int c = 0; c < nchunk; c++)
    {
        ST_int *RESTRICT cc = W.cnt + (size_t)c * (size_t)P * 2;
        const ST_int e0 = (ST_int)((long long)m * c / nchunk);
        const ST_int e1 = (ST_int)((long long)m * (c + 1) / nchunk);
        for (ST_int e = e0; e < e1; e++)
        {
            const ST_int u = eu[e], v = ev[e];
            const ST_double w = ew[e];
            if (u == v || !(w > 0.0))
                continue;
            const ST_int pu = u >> shift, pv = v >> shift;
            if (pu == pv)
            {
                const ST_int at = cc[2 * pu]++;
                W.iu[at] = u & pmask;
                W.iv[at] = v & pmask;
                W.iw[at] = w;
            }
            else
            {
                const ST_int a = cc[2 * pu + 1]++, b = cc[2 * pv + 1]++;
                W.cut[a].u = u & pmask;
                W.cut[a].v = v;
                W.cut[a].w = w;
                W.cut[b].u = v & pmask;
                W.cut[b].v = u;
                W.cut[b].w = w;
            }
        }
    }
    HDFE_TRACE("lap parts: %d parts, %lld edges inside, %lld across, dealt", P, inside, across / 2);

    /* each part: parallel edges added up, the vertices with an edge across */
#pragma omp parallel if (team)
    {
        hcl_star S;
        S.cap = 64;
        S.cs = (hdfe_lap_leaf *)malloc((size_t)S.cap * sizeof(*S.cs));
        S.cum = (ST_double *)malloc((size_t)S.cap * sizeof(ST_double));
        if (!S.cs || !S.cum)
            hcl_stop(&H, HCL_NOMEM);
#pragma omp for schedule(dynamic, 1)
        for (int p = 0; p < P; p++)
        {
            if (hcl_stopped(&H))
                continue;
            const ST_int first = (ST_int)p << shift, np = n - first < psize ? n - first : psize;
            const ST_int i0 = W.ibase[p], c0 = W.cbase[p];
            const ST_int mi = hcl_merge_edges(np, W.ibase[p + 1] - i0, W.iu + i0, W.iv + i0, W.iw + i0);
            const ST_int cm = hcl_cut_merge(W.cut + c0, W.cbase[p + 1] - c0, np, first, &S,
                                            W.bnd + first, &W.cown[p]);
            if (mi < 0 || cm < 0)
            {
                hcl_stop(&H, HCL_NOMEM);
                continue;
            }
            W.mi[p] = mi;
            W.cm[p] = cm;
            ST_int nb = 0;
            for (ST_int v = 0; v < np; v++)
                W.brank[first + v] = W.bnd[first + v] ? nb++ : -1;
            W.nb[p] = nb;
        }
        free(S.cs);
        free(S.cum);
    }
    if (hcl_stopped(&H))
        goto done;
    if (ctools_cancel_requested())
    {
        rc = HCL_CANCELLED;
        goto done;
    }
    long long nbound = 0, merged_in = 0, merged_own = 0;
    for (int p = 0; p < P; p++)
    {
        nbound += W.nb[p];
        merged_in += W.mi[p];
        merged_own += W.cown[p];
    }
    HDFE_TRACE("lap parts: merged, %lld edges inside, %lld across, %lld of %d vertices on a boundary",
               merged_in, merged_own, nbound, (int)n);
    if ((double)nbound > HCL_BOUNDARY_MOST * (double)n)
    {
        rc = HCL_OK;
        goto done;
    }
    /* from here on the factor is made by parts or not at all: a merged graph
     * of more than max_entries / 2 edges is not started */
    if (max_entries && (size_t)(merged_in + merged_own) > max_entries / 2)
    {
        rc = HCL_OVER;
        goto done;
    }

    L->part = (hcl_block *)calloc((size_t)P, sizeof(hcl_block));
    L->pcol = (ST_int *)malloc((size_t)n * sizeof(ST_int));
    L->pzero = (ST_int *)malloc((size_t)n * sizeof(ST_int));
    L->pcolptr = (size_t *)malloc(((size_t)n + (size_t)P) * sizeof(size_t));
    L->pdinv = (ST_double *)malloc((size_t)n * sizeof(ST_double));
    W.lbase = (ST_int *)malloc(((size_t)P + 1) * sizeof(ST_int));
    W.rbase = (ST_int *)malloc(((size_t)P + 1) * sizeof(ST_int));
    W.nr = (ST_int *)calloc((size_t)P, sizeof(ST_int));
    if (!L->part || !L->pcol || !L->pzero || !L->pcolptr || !L->pdinv || !W.lbase || !W.rbase ||
        !W.nr)
        goto done;
    L->nparts = P;
    {
        /* a part leaves at most the edges it had inside, and those across
         * that are its own */
        long long left = 0, nlists = 0;
        for (int p = 0; p < P; p++)
        {
            const ST_int first = (ST_int)p << shift, np = n - first < psize ? n - first : psize;
            W.bbase[p] = p ? W.bbase[p - 1] + W.nb[p - 1] : 0;
            W.lbase[p] = (ST_int)nlists;
            nlists += np + 2 + (ST_int)(((long long)2 * W.mi[p]) / np);
            W.rbase[p] = (ST_int)left;
            left += (long long)W.mi[p] + W.cown[p];
        }
        W.bbase[P] = (ST_int)nbound;
        W.lbase[P] = (ST_int)nlists;
        W.rbase[P] = (ST_int)left;
        /* a part's entries start at twice the unmerged edges of the parts
         * before it: room for its merged ones */
        const size_t entries = (size_t)2 * (size_t)(inside > 0 ? inside : 1);
        const size_t ml = (size_t)(left > 0 ? left : 1);
        W.row = (ST_int *)malloc(entries * sizeof(ST_int));
        W.next = (ST_int *)malloc(entries * sizeof(ST_int));
        W.twin = (ST_int *)malloc(entries * sizeof(ST_int));
        W.val = (ST_double *)malloc(entries * sizeof(ST_double));
        W.head = (ST_int *)malloc((size_t)n * sizeof(ST_int));
        W.qprev = (ST_int *)malloc((size_t)n * sizeof(ST_int));
        W.qnext = (ST_int *)malloc((size_t)n * sizeof(ST_int));
        W.key = (ST_int *)malloc((size_t)n * sizeof(ST_int));
        W.lists = (ST_int *)malloc((size_t)nlists * sizeof(ST_int));
        W.bglob = (ST_int *)malloc((size_t)(nbound > 0 ? nbound : 1) * sizeof(ST_int));
        W.ru = (ST_int *)malloc(ml * sizeof(ST_int));
        W.rv = (ST_int *)malloc(ml * sizeof(ST_int));
        W.rw = (ST_double *)malloc(ml * sizeof(ST_double));
        if (!W.row || !W.next || !W.twin || !W.val || !W.head || !W.qprev || !W.qnext || !W.key ||
            !W.lists || !W.bglob || !W.ru || !W.rv || !W.rw)
            goto done;
    }

#pragma omp parallel if (team)
    {
        hcl_star S;
        S.cap = 64;
        S.cs = (hdfe_lap_leaf *)malloc((size_t)S.cap * sizeof(*S.cs));
        S.cum = (ST_double *)malloc((size_t)S.cap * sizeof(ST_double));
        if (!S.cs || !S.cum)
            hcl_stop(&H, HCL_NOMEM);
#pragma omp for schedule(dynamic, 1)
        for (int p = 0; p < P; p++)
        {
            if (hcl_stopped(&H))
                continue;
            const int why = hcl_part_factor(L, &W, &H, &S, p, n);
            if (why != HCL_OK && why != HCL_STOPPED)
                hcl_stop(&H, why);
        }
        free(S.cs);
        free(S.cum);
    }
    if (hcl_stopped(&H))
        goto done;
    if (ctools_cancel_requested())
    {
        rc = HCL_CANCELLED;
        goto done;
    }
    {
        /* what the parts left, as one graph on the vertices with an edge
         * across, factored in turn */
        size_t entries = 0;
        ST_int ncol = 0, mr = 0;
        for (int p = 0; p < P; p++)
        {
            entries += L->part[p].nnz;
            ncol += L->part[p].ncol;
            if (W.rbase[p] != mr && W.nr[p] > 0)
            {
                memmove(W.ru + mr, W.ru + W.rbase[p], (size_t)W.nr[p] * sizeof(ST_int));
                memmove(W.rv + mr, W.rv + W.rbase[p], (size_t)W.nr[p] * sizeof(ST_int));
                memmove(W.rw + mr, W.rw + W.rbase[p], (size_t)W.nr[p] * sizeof(ST_double));
            }
            mr += W.nr[p];
        }
        HDFE_TRACE("lap parts: %d columns, %zu entries; left %d vertices, %d edges", (int)ncol,
                   entries, (int)nbound, (int)mr);
        (void)ncol;
        if (max_entries && entries > max_entries)
        {
            rc = HCL_OVER;
            goto done;
        }
        L->nnz = entries;
        if (order)
        {
            /* the columns are in the grown order: back to the vertices' own
             * numbers, which is where a solve finds their values. A part's
             * vertices then lie anywhere among the others; no two parts
             * share one, so the parts still run side by side. */
#pragma omp parallel for schedule(dynamic, 1) if (team)
            for (int p = 0; p < P; p++)
            {
                hcl_block *B = &L->part[p];
                for (ST_int c = 0; c < B->ncol; c++)
                    B->col[c] = order[B->col[c]];
                for (ST_int z = 0; z < B->nzero; z++)
                    B->zero[z] = order[B->zero[z]];
                for (size_t x = 0; x < B->nnz; x++)
                    B->rowval[x] = order[B->rowval[x]];
            }
            for (ST_int b = 0; b < (ST_int)nbound; b++)
                W.bglob[b] = order[W.bglob[b]];
        }
        if (nbound > 0)
        {
            rc = hcl_factor_serial((ST_int)nbound, mr, W.ru, W.rv, W.rw, max_entries != 0,
                                   max_entries - entries, 0, &L->rest);
            if (rc != HCL_OK)
                goto done;
            hcl_block *R = &L->rest;
            for (ST_int c = 0; c < R->ncol; c++)
                R->col[c] = W.bglob[R->col[c]];
            for (ST_int z = 0; z < R->nzero; z++)
                R->zero[z] = W.bglob[R->zero[z]];
            for (size_t x = 0; x < R->nnz; x++)
                R->rowval[x] = W.bglob[R->rowval[x]];
            L->nnz += R->nnz;
        }
        HDFE_TRACE("lap parts: the rest, %d columns, %zu entries", (int)L->rest.ncol, L->rest.nnz);
        *made = 1;
        rc = HCL_OK;
    }

done:
    /* the reason a part stopped for: no memory before Break before the limit */
    if (hcl_stopped(&H))
        rc = H.nomem ? HCL_NOMEM : H.cancelled ? HCL_CANCELLED : H.over ? HCL_OVER : HCL_NOMEM;
    hcl_parts_work_free(&W);
    return rc;
}

hdfe_lap *hdfe_lap_factor_limited(ST_int n, ST_int m, ST_int *eu, ST_int *ev, ST_double *ew,
                                  size_t max_entries, int *over)
{
    if (over)
        *over = 0;
    if (n < 1 || m < 0)
        return NULL;
    hdfe_lap *L = (hdfe_lap *)calloc(1, sizeof(*L));
    if (!L)
        return NULL;
    L->n = n;
    int made = 0;
    int rc = hcl_factor_parts(L, n, m, eu, ev, ew, NULL, max_entries, &made);
    if (rc == HCL_OK && !made)
    {
        /* no parts among the vertices as they are numbered: in an order
         * grown from the graph, if that has some */
        ST_int *order = NULL;
        rc = hcl_grow(n, m, eu, ev, max_entries, &order);
        if (rc == HCL_OK && order)
        {
            rc = hcl_factor_parts(L, n, m, eu, ev, ew, order, max_entries, &made);
            if (rc == HCL_OK && !made)
            {
                for (ST_int e = 0; e < m; e++)
                {
                    eu[e] = order[eu[e]];
                    ev[e] = order[ev[e]];
                }
            }
        }
        free(order);
    }
    if (rc == HCL_OK && !made)
    {
        rc = hcl_factor_serial(n, m, eu, ev, ew, max_entries != 0, max_entries, 1, &L->rest);
        L->nnz = L->rest.nnz;
    }
    if (rc != HCL_OK)
    {
        if (rc == HCL_OVER && over)
            *over = 1;
        hdfe_lap_free(L);
        return NULL;
    }
    return L;
}

/* ------------------------------------------------------------------------
 * Solves
 * ---------------------------------------------------------------------- */

/* The columns of B in turn: every vertex's value spread over its neighbors,
 * then divided by its pivot */
HDFE_COEF_KERNEL void hcl_forward_kernel(const hcl_block *B, ST_double *y, const int K)
{
    const ST_int ncol = B->ncol;
    const ST_int *RESTRICT rowval = B->rowval;
    const ST_double *RESTRICT fval = B->fval;
    ST_double yi[HDFE_COEF_KMAX];
    for (ST_int c = 0; c < ncol; c++)
    {
        const size_t j0 = B->colptr[c], j1 = B->colptr[c + 1] - 1;
        ST_double *pi = y + (size_t)B->col[c] * K;
        for (int k = 0; k < K; k++)
            yi[k] = pi[k];
        for (size_t jj = j0; jj < j1; jj++)
        {
            ST_double *pj = y + (size_t)rowval[jj] * K;
            const ST_double f = fval[jj];
            for (int k = 0; k < K; k++)
            {
                pj[k] += f * yi[k];
                yi[k] *= 1.0 - f;
            }
        }
        ST_double *pl = y + (size_t)rowval[j1] * K;
        const ST_double inv = B->dinv[c];
        for (int k = 0; k < K; k++)
        {
            pl[k] += yi[k];
            pi[k] = yi[k] * inv;
        }
    }
    /* the vertex left over in each component stays at zero */
    for (ST_int z = 0; z < B->nzero; z++)
    {
        ST_double *pv = y + (size_t)B->zero[z] * K;
        for (int k = 0; k < K; k++)
            pv[k] = 0.0;
    }
}

/* The columns of B from the last to the first: every vertex's value from
 * those of its neighbors */
HDFE_COEF_KERNEL void hcl_backward_kernel(const hcl_block *B, ST_double *y, const int K)
{
    const ST_int *RESTRICT rowval = B->rowval;
    const ST_double *RESTRICT fval = B->fval;
    ST_double yi[HDFE_COEF_KMAX];
    for (ST_int c = B->ncol - 1; c >= 0; c--)
    {
        const size_t j0 = B->colptr[c], j1 = B->colptr[c + 1] - 1;
        ST_double *pi = y + (size_t)B->col[c] * K;
        const ST_double *pl = y + (size_t)rowval[j1] * K;
        for (int k = 0; k < K; k++)
            yi[k] = pi[k] + pl[k];
        for (size_t jj = j1; jj > j0; jj--)
        {
            const ST_double *pj = y + (size_t)rowval[jj - 1] * K;
            const ST_double f = fval[jj - 1];
            for (int k = 0; k < K; k++)
                yi[k] = (1.0 - f) * yi[k] + f * pj[k];
        }
        for (int k = 0; k < K; k++)
            pi[k] = yi[k];
    }
}

static void hcl_forward(const hcl_block *B, ST_double *y, int K)
{
    HDFE_COEF_K_DISPATCH(K, hcl_forward_kernel(B, y, KK))
}

static void hcl_backward(const hcl_block *B, ST_double *y, int K)
{
    HDFE_COEF_K_DISPATCH(K, hcl_backward_kernel(B, y, KK))
}

size_t hdfe_lap_entries(const hdfe_lap *L)
{
    return L ? L->nnz : 0;
}

int hdfe_lap_parts(const hdfe_lap *L)
{
    return L ? L->nparts : 0;
}

void hdfe_lap_solve(const hdfe_lap *L, ST_double *y, int K)
{
#ifdef HDFE_COEF_TRACE
    const double trace_t0 = hdfe_coef_trace_now();
#endif
    const int P = L->nparts;
    if (P == 0)
    {
        hcl_forward(&L->rest, y, K);
        hcl_backward(&L->rest, y, K);
    }
    else
    {
        /* A part's columns read and write its own vertices only, so the
         * parts run side by side, before the columns of what they left on
         * the way forward and after them on the way back. Every value is
         * computed by one thread in the order of its part's columns,
         * whatever the threads. */
        const int team = hcl_team((size_t)L->nnz * (size_t)K);
#ifdef HDFE_COEF_TRACE
        const double tr0 = hdfe_coef_trace_now();
#endif
#pragma omp parallel for schedule(dynamic, 1) if (team)
        for (int p = 0; p < P; p++)
            hcl_forward(&L->part[p], y, K);
#ifdef HDFE_COEF_TRACE
        const double tr1 = hdfe_coef_trace_now();
#endif
        hcl_forward(&L->rest, y, K);
        hcl_backward(&L->rest, y, K);
#ifdef HDFE_COEF_TRACE
        const double tr2 = hdfe_coef_trace_now();
#endif
#pragma omp parallel for schedule(dynamic, 1) if (team)
        for (int p = 0; p < P; p++)
            hcl_backward(&L->part[p], y, K);
#ifdef HDFE_COEF_TRACE
        ((hdfe_lap *)L)->trace_seg[0] += tr1 - tr0;
        ((hdfe_lap *)L)->trace_seg[1] += tr2 - tr1;
        ((hdfe_lap *)L)->trace_seg[2] += hdfe_coef_trace_now() - tr2;
#endif
    }
#ifdef HDFE_COEF_TRACE
    ((hdfe_lap *)L)->trace_solve_s += hdfe_coef_trace_now() - trace_t0;
    ((hdfe_lap *)L)->trace_solves++;
#endif
}
