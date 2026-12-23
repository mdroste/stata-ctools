/* generate in C (see cgenerate_impl.h). Observations are one-based SPI rows;
 * variables are one-based plugin varlist positions. Every observation of
 * the new variable is written, because the ado creates it without filling
 * it.
 *
 * Work is split into segments of whole tiles that one worker processes in
 * order, handed out dynamically (performance and efficiency cores finish
 * their share together). sum() needs its terms added in observation order:
 * with by-groups the segments start at group boundaries and one pass adds
 * them as it goes; without, a first parallel pass reads the terms, a serial
 * pass adds them up and the main pass uses the sums. Random-number calls
 * continue Stata's mt64 stream (ctools_stata_rng.h) in a serial pass before
 * the others, observation by observation in Stata's order; the main pass
 * reads the draws. */
#include "cgenerate_impl.h"
#include "ctools_config.h"
#include "ctools_expr.h"
#include "ctools_parse.h"
#include "ctools_fastmath.h"
#include "ctools_runtime.h"
#include "ctools_stata_rng.h"
#include "ctools_transport_internal.h"
#include <ctype.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define CG_TEXT 16384
#define CG_MAXBY 64
/* Rows per segment: 32 tiles. Rows per worker: below this a worker costs
 * more to start than it saves (benchmarks/cgenerate.do). */
#define CG_SEGMENT (32 * CE_TILE)
#define CG_MIN_ROWS 8192

static int cg_thread(void)
{
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

typedef struct
{
    int first, last; /* one-based rows */
} cg_segment;

typedef struct
{
    ce_scratch scr, fscr; /* the expression's values, the if condition's */
    int rows[CE_TILE], gstart[CE_TILE], gsize[CE_TILE];
    double sumv[CE_MAX_SUMS][CE_TILE];
    double *sump[CE_MAX_SUMS];
} cg_worker;

typedef struct
{
    ce_parser p, q;
    ce_node pnodes[CE_MAX_NODES], qnodes[CE_MAX_NODES];
    unsigned char pneed[CE_MAX_NODES], qneed[CE_MAX_NODES], sneed[CE_MAX_NODES];
    int root, filter;
    /* shared[k]: the filter's node that has read the variable of expression
     * node share[k] already; nshare of them (cg_share_reads) */
    int share[CE_MAX_NODES], shared[CE_MAX_NODES], nshare;
    int nobs, in1, in2;
    /* by-groups: zero-based first row of each group, ngroups + 1 entries */
    int *gfirst, ngroups, grouped;
    int nby, bypos[CG_MAXBY];
    /* sum() without by-groups: terms, then running sums, by row */
    double *sums[CE_MAX_SUMS];
    unsigned char *active;
    int fused; /* sum() with by-groups: one pass over group-aligned segments */
    cg_segment *segments;
    int nsegments;
    int *strw;
    char *expr, *cond; /* the parsed text: string literals point into it */
    int workers, strings;
    int store_width; /* str#: bytes kept per value; 0 for automatic width */
    /* Random-number calls, of the expression or (rand_filter) of the if
     * condition, never both: the value each drew by row, the generator, and
     * the nodes their arguments need. */
    double *draws[CE_MAX_RANDS];
    unsigned char rneed[CE_MAX_NODES];
    ctools_mt64 rng;
    int rand_filter;
    double t_groups, t_rand, t_sums, t_main;
} cg_plan;

static void cg_plan_free(cg_plan *g)
{
    if (!g)
        return;
    free(g->gfirst);
    for (int k = 0; k < CE_MAX_SUMS; k++)
        free(g->sums[k]);
    for (int k = 0; k < CE_MAX_RANDS; k++)
        free(g->draws[k]);
    free(g->active);
    free(g->segments);
    free(g->strw);
    free(g->expr);
    free(g->cond);
    free(g);
}

/* ---- values kept between eval and store --------------------------------- */

static struct
{
    int kind; /* 0 none, 1 numeric, 2 string */
    int nobs;
    double *num;
    int nsegments;
    cg_segment *segments;
    char **sdata;
    uint32_t **soff; /* rows + 1 offsets per segment */
} cg_kept;

void cgenerate_cleanup_state(void)
{
    free(cg_kept.num);
    for (int b = 0; b < cg_kept.nsegments; b++)
    {
        if (cg_kept.sdata)
            free(cg_kept.sdata[b]);
        if (cg_kept.soff)
            free(cg_kept.soff[b]);
    }
    free(cg_kept.sdata);
    free(cg_kept.soff);
    free(cg_kept.segments);
    memset(&cg_kept, 0, sizeof(cg_kept));
}

/* ---- setup -------------------------------------------------------------- */

static int cg_local(const char *name, char *buffer, int size)
{
    buffer[0] = 0;
    if (SF_macro_use((char *)name, buffer, size - 1))
        return 198;
    buffer[size - 1] = 0;
    return 0;
}

static int cg_local_int(const char *name, int fallback)
{
    char text[64];
    if (cg_local(name, text, sizeof(text)) || !text[0])
        return fallback;
    return atoi(text);
}

/* By-groups. Stata has checked that the data are sorted by the keys, so a
 * group starts where any key differs from the row above: exact numeric
 * equality (each missing code its own value) and byte equality of strings,
 * as ctools_group_ranges(). Workers compare their rows in parallel; the
 * starts are then joined in order. */
typedef struct
{
    int *at;
    int n, cap;
} cg_starts;

typedef char cg_keytext[CE_STR_MAX + 1];

/* Read row's keys into cur/scur; returns whether they differ from prev/sprev. */
static int cg_read_keys(const cg_plan *g, int row, const double *prev, cg_keytext *sprev,
                        double *cur, cg_keytext *scur, int *rc)
{
    int differs = 0;
    for (int k = 0; k < g->nby; k++)
    {
        int v = g->bypos[k];
        if (scur && SF_var_is_string(v))
        {
            if ((*rc = SF_sdata(v, row, scur[k])))
                return 0;
            differs |= sprev && strcmp(scur[k], sprev[k]) != 0;
        }
        else
        {
            if ((*rc = SF_vdata(v, row, &cur[k])))
                return 0;
            differs |= prev && cur[k] != prev[k];
        }
    }
    return differs;
}

static ST_retcode cg_groups(cg_plan *g)
{
    const int nobs = g->nobs;
    const int nchunks = (nobs + CG_SEGMENT - 1) / CG_SEGMENT;
    cg_starts *found = (cg_starts *)calloc((size_t)(nchunks ? nchunks : 1), sizeof(cg_starts));
    if (!found)
        return 920;
    int strings = 0;
    for (int k = 0; k < g->nby; k++)
        strings |= SF_var_is_string(g->bypos[k]) != 0;
    int error = 0;
#pragma omp parallel num_threads(g->workers) reduction(max : error)
    {
        /* (a reduction(max) copy starts at INT_MIN, not 0: keep own flags) */
        double keys[2][CG_MAXBY];
        cg_keytext *text[2] = {NULL, NULL};
        int nomemory = 0;
        if (strings)
        {
            text[0] = (cg_keytext *)malloc((size_t)g->nby * sizeof(cg_keytext));
            text[1] = (cg_keytext *)malloc((size_t)g->nby * sizeof(cg_keytext));
            nomemory = !text[0] || !text[1];
        }
#pragma omp for schedule(dynamic, 1)
        for (int c = 0; c < nchunks; c++)
        {
            if (nomemory)
            {
                error = 920;
                continue;
            }
            int first = 1 + c * CG_SEGMENT;
            int last = first + CG_SEGMENT - 1 < nobs ? first + CG_SEGMENT - 1 : nobs;
            cg_starts *s = &found[c];
            int rc = 0, prev = 0;
            /* The row above the chunk, or nothing before row 1. */
            int have = first > 1;
            if (have)
                cg_read_keys(g, first - 1, NULL, NULL, keys[prev], text[prev], &rc);
            for (int row = first; row <= last && !rc; row++)
            {
                int cur = !prev;
                int differs = cg_read_keys(g, row, have ? keys[prev] : NULL,
                                           have ? text[prev] : NULL, keys[cur], text[cur], &rc);
                if (rc)
                    break;
                if (!have || differs)
                {
                    if (s->n == s->cap)
                    {
                        int cap = s->cap ? 2 * s->cap : 64;
                        int *grown = (int *)realloc(s->at, (size_t)cap * sizeof(int));
                        if (!grown)
                        {
                            rc = 920;
                            break;
                        }
                        s->at = grown;
                        s->cap = cap;
                    }
                    s->at[s->n++] = row - 1;
                }
                have = 1;
                prev = cur;
            }
            if (rc > error)
                error = rc;
        }
        free(text[0]);
        free(text[1]);
    }
    long long total = 0;
    for (int c = 0; c < nchunks; c++)
        total += found[c].n;
    if (!error && !(g->gfirst = (int *)malloc((size_t)(total + 1) * sizeof(int))))
        error = 920;
    if (!error)
    {
        int n = 0;
        for (int c = 0; c < nchunks; c++)
        {
            if (found[c].n)
                memcpy(g->gfirst + n, found[c].at, (size_t)found[c].n * sizeof(int));
            n += found[c].n;
        }
        g->gfirst[n] = nobs;
        g->ngroups = n;
        g->grouped = 1;
    }
    for (int c = 0; c < nchunks; c++)
        free(found[c].at);
    free(found);
    return error;
}

/* Segments: CG_SEGMENT rows, or whole groups of about that many rows when a
 * running sum must not cross a segment. */
static ST_retcode cg_make_segments(cg_plan *g)
{
    const int nobs = g->nobs;
    int cap = nobs / CG_SEGMENT + 2;
    g->segments = (cg_segment *)malloc((size_t)cap * sizeof(cg_segment));
    if (!g->segments)
        return 920;
    int n = 0;
    if (!g->fused)
    {
        for (int first = 1; first <= nobs; first += CG_SEGMENT)
        {
            int last = first + CG_SEGMENT - 1 < nobs ? first + CG_SEGMENT - 1 : nobs;
            g->segments[n++] = (cg_segment){first, last};
        }
    }
    else
    {
        int k = 0; /* group index */
        while (k < g->ngroups)
        {
            int start = g->gfirst[k], end = start;
            while (k < g->ngroups && end - start < CG_SEGMENT)
                end = g->gfirst[++k];
            if (n == cap)
            {
                cap *= 2;
                cg_segment *grown =
                    (cg_segment *)realloc(g->segments, (size_t)cap * sizeof(cg_segment));
                if (!grown)
                    return 920;
                g->segments = grown;
            }
            g->segments[n++] = (cg_segment){start + 1, end};
        }
    }
    g->nsegments = n;
    return 0;
}

/* ---- one tile ----------------------------------------------------------- */

/* Each selected row's group (first row and size); rows are ascending. */
static void cg_tile_groups(const cg_plan *g, cg_worker *w, int n)
{
    if (!g->grouped || !n)
        return;
    int r0 = w->rows[0] - 1, lo = 0, hi = g->ngroups - 1;
    while (lo < hi) /* the last group whose first row is at most r0 */
    {
        int mid = (lo + hi + 1) / 2;
        if (g->gfirst[mid] <= r0)
            lo = mid;
        else
            hi = mid - 1;
    }
    int k = lo;
    for (int i = 0; i < n; i++)
    {
        int r = w->rows[i] - 1;
        while (g->gfirst[k + 1] <= r)
            k++;
        w->gstart[i] = g->gfirst[k];
        w->gsize[i] = g->gfirst[k + 1] - g->gfirst[k];
    }
}

/* The selected rows of [start, start + count), compacted in w->rows with
 * their groups. */
static int cg_select(const cg_plan *g, cg_worker *w, ce_rows *r, int start, int count, int *nactive)
{
    int lo = start > g->in1 ? start : g->in1;
    int hi = start + count - 1 < g->in2 ? start + count - 1 : g->in2;
    int n = 0;
    *nactive = 0;
    if (lo > hi)
        return 0;
    if (g->active)
    {
        for (int row = lo; row <= hi; row++)
            if (g->active[row - 1])
                w->rows[n++] = row;
        cg_tile_groups(g, w, n);
        *nactive = n;
        return 0;
    }
    n = hi - lo + 1;
    for (int i = 0; i < n; i++)
        w->rows[i] = lo + i;
    cg_tile_groups(g, w, n);
    if (g->filter >= 0)
    {
        r->count = n;
        int rc = ce_eval_tile(&g->q, g->qneed, r, &w->fscr);
        if (rc)
            return rc;
        /* No branch on the condition: which rows it selects is often
         * unpredictable. Every position up to i is written before k passes
         * it, so the rows are compacted in place. */
        const double *keep = ce_slot(&w->fscr, g->filter);
        int k = 0;
        if (g->grouped)
            for (int i = 0; i < n; i++)
            {
                w->rows[k] = w->rows[i];
                w->gstart[k] = w->gstart[i];
                w->gsize[k] = w->gsize[i];
                k += keep[i] != 0;
            }
        else
            for (int i = 0; i < n; i++)
            {
                w->rows[k] = lo + i;
                k += keep[i] != 0;
            }
        n = k;
        /* Variables the condition has read, for the expression. */
        for (int v = 0; v < g->nshare; v++)
        {
            const double *from = ce_slot(&w->fscr, g->shared[v]);
            double *to = ce_slot(&w->scr, g->share[v]);
            for (int i = 0; i < n; i++)
                to[i] = from[w->rows[i] - lo];
        }
    }
    *nactive = n;
    return 0;
}

/* The sum() terms of the n selected rows, in w->sumv. */
static int cg_sum_terms(const cg_plan *g, cg_worker *w, ce_rows *r, int n)
{
    if (!g->p.nsum || !n)
        return 0;
    r->count = n;
    int rc = ce_eval_tile(&g->p, g->sneed, r, &w->scr);
    for (int k = 0; !rc && k < g->p.nsum; k++)
        memcpy(w->sumv[k], ce_slot(&w->scr, g->p.nodes[g->p.sums[k]].a),
               (size_t)n * sizeof(double));
    return rc;
}

/* Running sums over the rows of [start, start + count), every row in order:
 * a group starts at zero, missing terms add zero, unselected rows add
 * nothing. Turns the terms in w->sumv into the sums. */
static void cg_accumulate(const cg_plan *g, cg_worker *w, double *acc, int start, int count, int n,
                          int *group)
{
    const double missing = SV_missval;
    int i = 0;
    for (int row = start; row < start + count; row++)
    {
        while (*group < g->ngroups && g->gfirst[*group] < row - 1)
            (*group)++;
        if (*group < g->ngroups && g->gfirst[*group] == row - 1)
            for (int k = 0; k < g->p.nsum; k++)
                acc[k] = 0;
        if (i < n && w->rows[i] == row)
        {
            for (int k = 0; k < g->p.nsum; k++)
            {
                double v = w->sumv[k][i];
                acc[k] += v >= missing ? 0 : v;
                w->sumv[k][i] = ce_finite(acc[k], missing);
            }
            i++;
        }
    }
}

/* ---- passes ------------------------------------------------------------- */

static int cg_workers_init(cg_plan *g, cg_worker **out)
{
    int nodes = g->p.count > g->q.count ? g->p.count : g->q.count;
    cg_worker *w = (cg_worker *)calloc((size_t)g->workers, sizeof(cg_worker));
    if (!w)
        return 920;
    for (int k = 0; k < g->workers; k++)
    {
        if (ce_scratch_init(&w[k].scr, nodes, g->strings) ||
            (g->filter >= 0 && ce_scratch_init(&w[k].fscr, g->q.count, g->strings)))
        {
            for (; k >= 0; k--)
            {
                ce_scratch_free(&w[k].scr);
                ce_scratch_free(&w[k].fscr);
            }
            free(w);
            return 920;
        }
        for (int s = 0; s < CE_MAX_SUMS; s++)
            w[k].sump[s] = w[k].sumv[s];
    }
    *out = w;
    return 0;
}

static void cg_workers_free(cg_plan *g, cg_worker *w)
{
    if (!w)
        return;
    for (int k = 0; k < g->workers; k++)
    {
        ce_scratch_free(&w[k].scr);
        ce_scratch_free(&w[k].fscr);
    }
    free(w);
}

/* sum() without by-groups: the selection and each term in parallel, then
 * the running sums in observation order. */
static ST_retcode cg_sum_prepass(cg_plan *g, cg_worker *workers)
{
    const int nobs = g->nobs, nsum = g->p.nsum;
    /* (the draw pass may have marked the selection already) */
    unsigned char *active = g->active;
    if (!active && !(active = (unsigned char *)calloc((size_t)(nobs ? nobs : 1), 1)))
        return 920;
    g->active = NULL;
    for (int k = 0; k < nsum; k++)
        if (!(g->sums[k] = (double *)malloc((size_t)(nobs ? nobs : 1) * sizeof(double))))
        {
            free(active);
            return 920;
        }
    int error = 0;
#pragma omp parallel num_threads(g->workers) reduction(max : error)
    {
        cg_worker *w = &workers[cg_thread()];
        ce_rows r = {w->rows, 0, nobs, NULL, NULL, w->sump, g->draws};
#pragma omp for schedule(dynamic, 1)
        for (int s = 0; s < g->nsegments; s++)
        {
            for (int start = g->segments[s].first; start <= g->segments[s].last; start += CE_TILE)
            {
                int count = g->segments[s].last - start + 1;
                if (count > CE_TILE)
                    count = CE_TILE;
                int n = 0, rc;
                ce_arena_rewind(&w->scr);
                ce_arena_rewind(&w->fscr);
                if ((rc = cg_select(g, w, &r, start, count, &n)) ||
                    (rc = cg_sum_terms(g, w, &r, n)))
                {
                    error = rc;
                    break;
                }
                for (int i = 0; i < n; i++)
                {
                    active[w->rows[i] - 1] = 1;
                    for (int k = 0; k < nsum; k++)
                        g->sums[k][w->rows[i] - 1] = w->sumv[k][i];
                }
            }
        }
    }
    g->active = active;
    if (error)
        return error;
    const double missing = SV_missval;
    for (int k = 0; k < nsum; k++)
    {
        double acc = 0, *v = g->sums[k];
        for (int i = 0; i < nobs; i++)
            if (active[i])
            {
                acc += v[i] >= missing ? 0 : v[i];
                v[i] = ce_finite(acc, missing);
            }
    }
    return 0;
}

/* Random draws in Stata's order: observation by observation, the calls of
 * one observation in turn, and only where Stata evaluates them: the rows
 * the expression is evaluated for (in and if), or, for calls in the if
 * condition, every row of in, the condition being evaluated before the
 * expression. Serial, as each draw continues the stream; the arguments are
 * evaluated a tile at a time first (they hold no draws). With an if
 * condition the selection is kept for the later passes. */
static ST_retcode cg_draws(cg_plan *g, cg_worker *w)
{
    const ce_parser *rp = g->rand_filter ? &g->q : &g->p;
    ce_parser exact = *rp; /* the arguments, in exact mode */
    exact.fast = 0;
    const double missing = SV_missval;
    unsigned char *active = NULL;
    int has_args = 0, rc = 0;
    for (int k = 0; k < rp->nrand; k++)
        has_args |= rp->nodes[rp->rands[k]].d > 0;
    /* One call with constant arguments draws a tile at once. */
    const ce_node *one = rp->nrand == 1 ? &rp->nodes[rp->rands[0]] : NULL;
    if (one && ((one->d > 0 && rp->nodes[one->a].op != CE_CONST) ||
                (one->d > 1 && rp->nodes[one->b].op != CE_CONST)))
        one = NULL;
    const double one_a = one && one->d > 0 ? rp->nodes[one->a].value : 0;
    const double one_b = one && one->d > 1 ? rp->nodes[one->b].value : 0;
    if (!g->rand_filter && g->filter >= 0 &&
        !(active = (unsigned char *)calloc((size_t)(g->nobs ? g->nobs : 1), 1)))
        return 920;
    ce_rows r = {w->rows,
                 0,
                 g->nobs,
                 g->grouped ? w->gstart : NULL,
                 g->grouped ? w->gsize : NULL,
                 w->sump,
                 g->draws};
    for (int start = g->in1; start <= g->in2 && !rc; start += CE_TILE)
    {
        int count = g->in2 - start + 1 < CE_TILE ? g->in2 - start + 1 : CE_TILE, n = 0;
        ce_arena_rewind(&w->scr);
        ce_arena_rewind(&w->fscr);
        if (g->rand_filter)
        {
            for (int row = start; row < start + count; row++)
                w->rows[n++] = row;
            cg_tile_groups(g, w, n);
        }
        else if ((rc = cg_select(g, w, &r, start, count, &n)))
            break;
        if (!n)
            continue;
        if (active)
            for (int i = 0; i < n; i++)
                active[w->rows[i] - 1] = 1;
        if (one)
        {
            double value[CE_TILE];
            ctools_srng_fill(&g->rng, one->c, one_a, one_b, missing, value, n);
            for (int i = 0; i < n; i++)
                g->draws[0][w->rows[i] - 1] = value[i];
            continue;
        }
        r.count = n;
        if (has_args && (rc = ce_eval_tile(&exact, g->rneed, &r, &w->scr)))
            break;
        for (int i = 0; i < n; i++)
            for (int k = 0; k < rp->nrand; k++)
            {
                const ce_node *call = &rp->nodes[rp->rands[k]];
                double a = call->d > 0 ? ce_slot(&w->scr, call->a)[i] : 0;
                double b = call->d > 1 ? ce_slot(&w->scr, call->b)[i] : 0;
                g->draws[k][w->rows[i] - 1] = ctools_srng_draw(&g->rng, call->c, a, b, missing);
            }
    }
    if (rc)
        free(active);
    else
        g->active = active;
    return rc;
}

/* Output of the main pass: the new variable (fill), or kept numbers or
 * strings (eval). */
enum
{
    CG_FILL,
    CG_KEEP_NUM,
    CG_KEEP_STR
};

/* Append a string and its terminator, so that store can hand Stata the
 * kept bytes without copying them again. */
static int cg_append(char **data, size_t *used, size_t *cap, const char *s, size_t len)
{
    if (*used + len + 1 > *cap)
    {
        size_t want = *cap ? *cap * 2 : 65536;
        while (want < *used + len + 1)
            want *= 2;
        char *grown = (char *)realloc(*data, want);
        if (!grown)
            return 920;
        *data = grown;
        *cap = want;
    }
    char *to = *data + *used;
    if (len > 16)
        memcpy(to, s, len);
    else
        for (size_t i = 0; i < len; i++)
            to[i] = s[i];
    to[len] = 0;
    *used += len + 1;
    return 0;
}

static ST_retcode cg_main(cg_plan *g, cg_worker *workers, int mode, long long *nmiss, int *width,
                          int *too_long)
{
    const int nobs = g->nobs;
    const double missing = SV_missval;
    long long misses = 0;
    int error = 0, widest = 0, long_value = 0;
    if (mode == CG_KEEP_STR)
    {
        int n = g->nsegments ? g->nsegments : 1;
        cg_kept.sdata = (char **)calloc((size_t)n, sizeof(char *));
        cg_kept.soff = (uint32_t **)calloc((size_t)n, sizeof(uint32_t *));
        cg_kept.segments = (cg_segment *)malloc((size_t)n * sizeof(cg_segment));
        if (!cg_kept.sdata || !cg_kept.soff || !cg_kept.segments)
            return 920;
        if (g->nsegments)
            memcpy(cg_kept.segments, g->segments, (size_t)g->nsegments * sizeof(cg_segment));
        cg_kept.nsegments = g->nsegments;
    }
#pragma omp parallel num_threads(g->workers) reduction(+ : misses)                                \
    reduction(max : error, widest, long_value)
    {
        cg_worker *w = &workers[cg_thread()];
        ce_rows r = {w->rows,
                     0,
                     nobs,
                     g->grouped ? w->gstart : NULL,
                     g->grouped ? w->gsize : NULL,
                     w->sump,
                     g->draws};
#pragma omp for schedule(dynamic, 1)
        for (int s = 0; s < g->nsegments; s++)
        {
            const int first = g->segments[s].first, last = g->segments[s].last;
            double acc[CE_MAX_SUMS] = {0};
            int group = 0;
            uint32_t *off = NULL;
            char *data = NULL;
            size_t used = 0, cap = 0;
            int rc = 0;
            if (g->fused)
            {
                /* The segment's first group (segments start at one). */
                int lo = 0, hi = g->ngroups - 1;
                while (lo < hi)
                {
                    int mid = (lo + hi) / 2;
                    if (g->gfirst[mid] < first - 1)
                        lo = mid + 1;
                    else
                        hi = mid;
                }
                group = lo;
            }
            if (mode == CG_KEEP_STR)
            {
                off = (uint32_t *)malloc(((size_t)(last - first + 1) + 1) * sizeof(uint32_t));
                if (!off)
                    rc = 920;
                else
                    off[0] = 0;
            }
            for (int start = first; start <= last && !rc; start += CE_TILE)
            {
                int count = last - start + 1 < CE_TILE ? last - start + 1 : CE_TILE;
                int n = 0;
                ce_arena_rewind(&w->scr);
                ce_arena_rewind(&w->fscr);
                if ((rc = cg_select(g, w, &r, start, count, &n)))
                    break;
                if (g->fused)
                {
                    if ((rc = cg_sum_terms(g, w, &r, n)))
                        break;
                    cg_accumulate(g, w, acc, start, count, n, &group);
                }
                else if (g->p.nsum)
                    for (int k = 0; k < g->p.nsum; k++)
                        for (int i = 0; i < n; i++)
                            w->sumv[k][i] = g->sums[k][w->rows[i] - 1];
                if (n)
                {
                    r.count = n;
                    if ((rc = ce_eval_tile(&g->p, g->pneed, &r, &w->scr)))
                        break;
                }
                if (mode != CG_KEEP_STR)
                {
                    /* every row of the tile: missing where not selected */
                    const double *values = ce_slot(&w->scr, g->root);
                    double all[CE_TILE];
                    int blank = 0;
                    if (n < count)
                    {
                        for (int i = 0; i < count; i++)
                            all[i] = missing;
                        for (int i = 0; i < n; i++)
                            all[w->rows[i] - start] = values[i];
                        values = all;
                    }
                    for (int i = 0; i < count; i++)
                        blank += values[i] >= missing;
                    misses += blank;
                    if (mode == CG_KEEP_NUM)
                        memcpy(cg_kept.num + start - 1, values, (size_t)count * sizeof(double));
                    else
                        for (int i = 0; i < count && !rc; i++)
                            rc = SF_vstore(1, start + i, values[i]);
                }
                else
                {
                    int k = 0;
                    const ce_str *values = n ? ce_sslot(&w->scr, g->root) : NULL;
                    for (int row = start; row < start + count && !rc; row++)
                    {
                        ce_str v = {"", 0};
                        if (k < n && w->rows[k] == row)
                            v = values[k++];
                        if (g->store_width && v.len > g->store_width)
                            v.len = g->store_width;
                        long_value |= v.len > CE_STR_MAX;
                        if (v.len > widest)
                            widest = v.len;
                        misses += v.len == 0;
                        rc = cg_append(&data, &used, &cap, v.s, (size_t)v.len);
                        off[row - first + 1] = (uint32_t)used;
                    }
                }
            }
            if (mode == CG_KEEP_STR)
            {
                cg_kept.sdata[s] = data;
                cg_kept.soff[s] = off;
            }
            if (rc > error)
                error = rc;
        }
    }
    *nmiss = misses;
    *width = widest;
    *too_long = long_value;
    return error;
}

/* ---- plan --------------------------------------------------------------- */

/* Numeric variables both the if condition and the expression name: the
 * condition has read them for every row of the tile, so cg_select passes the
 * selected rows' values on instead of reading them again. */
static void cg_share_reads(cg_plan *g)
{
    if (g->filter < 0 || g->active || g->p.nsum || g->p.nrand || g->q.nrand)
        return;
    for (int a = 0; a < g->p.count; a++)
        for (int b = 0; g->pneed[a] && g->p.nodes[a].op == CE_VAR && b < g->q.count; b++)
            if (g->qneed[b] && g->q.nodes[b].op == CE_VAR && g->q.nodes[b].a == g->p.nodes[a].a)
            {
                g->share[g->nshare] = a;
                g->shared[g->nshare++] = b;
                g->pneed[a] = 0;
            }
}

/* keep: values kept for store (eval); probe: parse only (the caller
 * reports the result's kind), so no random state, groups or buffers. */
static ST_retcode cg_plan_build(cg_plan **out, int keep, int probe)
{
    *out = NULL;
    cg_plan *g = (cg_plan *)calloc(1, sizeof(cg_plan));
    char *vars = (char *)malloc(CG_TEXT), *scalars = (char *)malloc(CG_TEXT);
    char *literals = (char *)malloc(CG_TEXT);
    char bypos[512], type[32];
    int rc = 0;
    if (!g || !vars || !scalars || !literals || !(g->expr = (char *)malloc(CG_TEXT)) ||
        !(g->cond = (char *)malloc(CG_TEXT)))
        rc = 920;
    if (!rc &&
        (cg_local("___cg_expr", g->expr, CG_TEXT) || cg_local("___cg_if", g->cond, CG_TEXT) ||
         cg_local("___cg_vars", vars, CG_TEXT) || cg_local("___cg_scalars", scalars, CG_TEXT) ||
         cg_local("___cg_literals", literals, CG_TEXT) ||
         cg_local("___cg_bypos", bypos, sizeof(bypos)) ||
         cg_local("___cg_type", type, sizeof(type))))
        rc = -1;
    if (!rc)
    {
        g->nobs = SF_nobs();
        g->in1 = cg_local_int("___cg_in1", 1);
        g->in2 = cg_local_int("___cg_in2", g->nobs);
        if (g->in1 < 1)
            g->in1 = 1;
        if (g->in2 > g->nobs)
            g->in2 = g->nobs;
        g->strw = ctools_io_ctools_read_strw_from_stata((size_t)SF_nvars());
        ce_parser_init(&g->p, g->pnodes, CE_MAX_NODES, CE_GRAMMAR_GENERATE, vars, scalars,
                       g->strw);
        ce_parser_init(&g->q, g->qnodes, CE_MAX_NODES, CE_GRAMMAR_GENERATE, vars, scalars,
                       g->strw);
        g->p.literals = g->q.literals = literals;
        /* __cg_exact 1: the C library functions as Stata calls them */
        g->p.fast = g->q.fast = !cg_local_int("___cg_exact", 0);
        g->root = ce_parse(&g->p, g->expr);
        g->filter = -1;
        const char *c = g->cond;
        while (isspace((unsigned char)*c))
            c++;
        if (*c)
            g->filter = ce_parse(&g->q, c);
        int is_str_type = !strncmp(type, "str", 3);
        int is_auto = !strcmp(type, "auto");
        if (g->root < 0 || (*c && (g->filter < 0 || g->q.nodes[g->filter].is_str)) ||
            g->q.nsum > 0)
            rc = -1; /* outside the grammar */
        else if (g->p.nodes[g->root].is_str ? !(is_str_type || is_auto)
                                            : (is_str_type || (!keep && is_auto)))
            rc = -1; /* type mismatch: Stata reports it */
        else if (is_str_type && strcmp(type, "str"))
            g->store_width = atoi(type + 3);
        /* With random draws the if condition is exact, as are the calls'
         * arguments (cg_draws): which rows draw, and how, follow Stata. */
        if (g->p.nrand || g->q.nrand)
            g->q.fast = 0;
        if (!rc && !probe && (g->p.nrand || g->q.nrand))
        {
            /* Draws in both the condition and the expression interleave
             * by row: Stata's. So does a state that is not mt64's. */
            char *state = (char *)malloc(CTOOLS_RNGSTATE_LEN + 64);
            if (!state)
                rc = 920;
            else if ((g->p.nrand && g->q.nrand) ||
                     cg_local("___cg_rngstate", state, CTOOLS_RNGSTATE_LEN + 64) ||
                     ctools_mt64_parse(&g->rng, state))
                rc = -1;
            free(state);
            g->rand_filter = g->q.nrand > 0;
        }
        for (const char *s = bypos; !rc && *s;)
        {
            while (*s == ' ')
                s++;
            if (!*s)
                break;
            if (g->nby == CG_MAXBY)
                rc = -1;
            else
                g->bypos[g->nby++] = atoi(s);
            while (*s && *s != ' ')
                s++;
        }
    }
    free(vars);
    free(scalars);
    free(literals);
    if (rc)
    {
        cg_plan_free(g);
        return rc;
    }
    /* parsing is over */
    g->p.vars = g->q.vars = g->p.scalars = g->q.scalars = g->p.literals = g->q.literals = NULL;
    if (probe)
    {
        *out = g;
        return 0;
    }
    g->strings = g->p.has_strings || g->q.has_strings;
    ce_mark_needed(&g->p, g->root, g->pneed, 1);
    if (g->filter >= 0)
        ce_mark_needed(&g->q, g->filter, g->qneed, 1);
    cg_share_reads(g);
    for (int k = 0; k < g->p.nsum; k++)
        ce_mark_needed(&g->p, g->p.nodes[g->p.sums[k]].a, g->sneed, 0);
    const ce_parser *rp = g->rand_filter ? &g->q : &g->p;
    for (int k = 0; k < rp->nrand; k++)
    {
        const ce_node *call = &rp->nodes[rp->rands[k]];
        if (call->d > 0)
            ce_mark_needed(rp, call->a, g->rneed, 0);
        if (call->d > 1)
            ce_mark_needed(rp, call->b, g->rneed, 0);
        if (!(g->draws[k] = (double *)malloc((size_t)(g->nobs ? g->nobs : 1) * sizeof(double))))
        {
            cg_plan_free(g);
            return -1; /* nothing written yet: generate needs no buffer */
        }
    }
    int workers = ctools_get_openmp_threads();
    int useful = g->nobs / CG_MIN_ROWS;
    if (workers > useful)
        workers = useful;
    if (workers < 1)
        workers = 1;
    if (workers > CTOOLS_MAX_THREADS)
        workers = CTOOLS_MAX_THREADS;
    g->workers = workers;
    double t0 = ctools_timer_seconds();
    if (g->nby && (g->p.uses_rows || g->q.uses_rows) && g->nobs && (rc = cg_groups(g)))
    {
        cg_plan_free(g);
        return rc;
    }
    g->fused = g->grouped && g->p.nsum > 0;
    if ((rc = cg_make_segments(g)))
    {
        cg_plan_free(g);
        return rc;
    }
    g->t_groups = ctools_timer_seconds() - t0;
    *out = g;
    return 0;
}

static int cg_save_number(const char *name, double value)
{
    char text[64];
    snprintf(text, sizeof(text), "%.17g", value);
    return SF_macro_save((char *)name, text);
}

static ST_retcode cg_run(int keep, int fault)
{
    cg_plan *g = NULL;
    cg_worker *workers = NULL;
    int rc = cg_plan_build(&g, keep, 0);
    if (rc < 0)
        return 0; /* refused before any write: __cg_done stays 0 */
    if (rc)
        return rc;
    if ((rc = cg_workers_init(g, &workers)))
    {
        cg_plan_free(g);
        return rc;
    }
    const int nrand = g->rand_filter ? g->q.nrand : g->p.nrand;
    double t0 = ctools_timer_seconds();
    if (nrand && (rc = cg_draws(g, &workers[0])))
        goto done;
    g->t_rand = ctools_timer_seconds() - t0;
    t0 = ctools_timer_seconds();
    if (g->p.nsum && !g->fused && (rc = cg_sum_prepass(g, workers)))
        goto done;
    g->t_sums = ctools_timer_seconds() - t0;
    t0 = ctools_timer_seconds();
    long long nmiss = 0;
    int is_str = g->p.nodes[g->root].is_str, width = 0, too_long = 0;
    if (keep)
    {
        cgenerate_cleanup_state();
        cg_kept.nobs = g->nobs;
        cg_kept.kind = is_str ? 2 : 1;
        if (!is_str &&
            !(cg_kept.num = (double *)malloc((size_t)(g->nobs ? g->nobs : 1) * sizeof(double))))
            rc = 920;
    }
    if (!rc)
        rc = cg_main(g, workers, !keep ? CG_FILL : is_str ? CG_KEEP_STR : CG_KEEP_NUM, &nmiss,
                     &width, &too_long);
    if (!rc && fault)
        rc = 459; /* validation hook: fail after every row was written */
    if (rc || too_long)
    {
        /* a too-long string result needs a strL: generate's, not ours */
        cgenerate_cleanup_state();
        goto done;
    }
    g->t_main = ctools_timer_seconds() - t0;
    char text[32];
    snprintf(text, sizeof(text), "%lld", nmiss);
    if ((rc = SF_macro_save("___cg_nmiss", text)) ||
        (rc = cg_save_number("___cg_t_groups", g->t_groups)) ||
        (rc = cg_save_number("___cg_t_rand", g->t_rand)) ||
        (rc = cg_save_number("___cg_t_sums", g->t_sums)) ||
        (rc = cg_save_number("___cg_t_main", g->t_main)) ||
        (rc = cg_save_number("___cg_threads", g->workers)) ||
        (rc = cg_save_number("___cg_lanes", ctools_fm_lanes())))
        goto done;
    if (nrand)
    {
        /* the state after the last draw, for set rngstate once the new
         * variable is in place */
        char state[CTOOLS_RNGSTATE_LEN + 1];
        ctools_mt64_format(&g->rng, state);
        if ((rc = SF_macro_save("___cg_rngstate", state)))
            goto done;
    }
    if (keep)
    {
        snprintf(text, sizeof(text), "%d", width);
        if ((rc = SF_macro_save("___cg_kind", is_str ? "str" : "num")) ||
            (rc = SF_macro_save("___cg_width", text)))
            goto done;
    }
    rc = SF_macro_save("___cg_done", "1");
done:
    if (rc && keep)
        cgenerate_cleanup_state();
    cg_workers_free(g, workers);
    cg_plan_free(g);
    return rc;
}

static ST_retcode cg_store(int fault)
{
    char type[32];
    if (!cg_kept.kind || cg_kept.nobs != SF_nobs() || cg_local("___cg_type", type, sizeof(type)))
        return 198;
    const int nobs = cg_kept.nobs;
    int workers = ctools_get_openmp_threads(), useful = nobs / CG_MIN_ROWS;
    if (workers > useful)
        workers = useful;
    if (workers < 1)
        workers = 1;
    int error = 0;
    double t0 = ctools_timer_seconds();
    if (cg_kept.kind == 1)
    {
        const double *num = cg_kept.num;
        const int chunks = (nobs + CG_SEGMENT - 1) / CG_SEGMENT;
#pragma omp parallel for num_threads(workers) schedule(dynamic, 1) reduction(max : error)
        for (int c = 0; c < chunks; c++)
        {
            int last = (c + 1) * CG_SEGMENT < nobs ? (c + 1) * CG_SEGMENT : nobs;
            for (int row = c * CG_SEGMENT + 1; row <= last; row++)
            {
                int rc = SF_vstore(1, row, num[row - 1]);
                if (rc)
                {
                    error = rc;
                    break;
                }
            }
        }
    }
    else
    {
        int width = !strncmp(type, "str", 3) ? atoi(type + 3) : 0;
        if (width < 1 || width > CE_STR_MAX)
            return 198;
#pragma omp parallel num_threads(workers) reduction(max : error)
        {
#pragma omp for schedule(dynamic, 1)
            for (int s = 0; s < cg_kept.nsegments; s++)
            {
                const int first = cg_kept.segments[s].first, last = cg_kept.segments[s].last;
                char *data = cg_kept.sdata[s];
                const uint32_t *off = cg_kept.soff[s];
                for (int row = first; row <= last; row++)
                {
                    /* each value ends in its terminator; cut a longer one
                     * in place (it is stored once) */
                    char *value = data + off[row - first];
                    if (off[row - first + 1] - off[row - first] - 1 > (uint32_t)width)
                        value[width] = 0;
                    int rc = SF_sstore(1, row, value);
                    if (rc)
                    {
                        error = rc;
                        break;
                    }
                }
            }
        }
    }
    double elapsed = ctools_timer_seconds() - t0;
    cgenerate_cleanup_state();
    if (!error && fault)
        error = 459; /* validation hook: fail after every row was written */
    if (error)
        return error;
    int rc = cg_save_number("___cg_t_store", elapsed);
    return rc ? rc : SF_macro_save("___cg_done", "1");
}

ST_retcode cgenerate_main(const char *args)
{
    char op[16] = {0};
    if (args)
        sscanf(args, "%15s", op);
    /* "fault": the validation hook CTOOLS_cgenerate_fault of cgenerate.ado */
    int fault = ctools_parse_bool_option(args, "fault");
    if (!strcmp(op, "fill"))
        return cg_run(0, fault);
    if (!strcmp(op, "eval"))
        return cg_run(1, 0);
    if (!strcmp(op, "store"))
        return cg_store(fault);
    if (!strcmp(op, "probe"))
    {
        /* __cg_kind: num or str, or nothing when the statement is not for
         * the plugin; nothing is drawn, kept or written */
        cg_plan *g = NULL;
        int rc = cg_plan_build(&g, 1, 1);
        if (rc > 0)
            return rc;
        rc = g ? SF_macro_save("___cg_kind", g->p.nodes[g->root].is_str ? "str" : "num") : 0;
        cg_plan_free(g);
        return rc;
    }
    if (!strcmp(op, "discard"))
    {
        cgenerate_cleanup_state();
        return 0;
    }
    return 198;
}
