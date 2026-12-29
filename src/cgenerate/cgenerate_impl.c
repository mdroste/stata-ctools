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
 * reads the draws.
 *
 * verbose: a pass loads, evaluates and stores tile by tile, so no wall
 * clock separates the three. Each worker laps its own clock between them
 * (ce_lap), and cg_share divides the pass's wall time in proportion to the
 * workers' totals. Without verbose no clock is read. */
#include "cgenerate_impl.h"
#include "ctools_bygroups.h"
#include "creplace/creplace_impl.h"
#include "ctools_config.h"
#include "ctools_expr.h"
#include "ctools_parse.h"
#include "ctools_fastmath.h"
#include "ctools_release.h"
#include "ctools_runtime.h"
#include "ctools_stata_rng.h"
#include "ctools_transport_internal.h"
#include <ctype.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define CG_TEXT 16384
#define CG_MAXBY CTOOLS_BYGROUPS_MAX
#define CG_PARTS 8 /* parts of an if condition evaluated one after the other */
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
    int nterms;      /* selected rows packed at first - first_row */
} cg_segment;

typedef struct
{
    ce_scratch scr, fscr; /* the expression's values, the if condition's */
    ce_clock clock;       /* verbose: shared by the two scratches */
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
    /* The condition a & b & c by parts (cg_split_condition): a part reads its
     * variables only for the rows the parts before it selected. negate: rows
     * where the part is 0. carry: variables read so far that a later part or
     * the expression needs. */
    int nparts, part[CG_PARTS], negate[CG_PARTS], ncarry[CG_PARTS];
    short carry[CG_PARTS][CE_MAX_NODES];
    unsigned char partneed[CG_PARTS][CE_MAX_NODES];
    int nobs, in1, in2;
    /* by-groups: zero-based first row of each group, ngroups + 1 entries */
    int *gfirst, ngroups, grouped;
    int nby, bypos[CG_MAXBY];
    /* sum() without by-groups: terms, then sums, in selection order per segment */
    double *sums[CE_MAX_SUMS];
    unsigned char *active; /* saved selection, indexed from first_row */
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
    int timed;                    /* verbose */
    double t_groups, t[CE_TIMES]; /* wall seconds: by-groups, each kind of work */
    int aligned;                  /* segments must not cut a group */
    int segment;                  /* rows per segment */
    int first_row, last_row;      /* rows the segments cover */
    unsigned char pconst[CE_MAX_NODES], qconst[CE_MAX_NODES]; /* cg_split_constants */
} cg_plan;

static double cg_now(int timed) { return timed ? ctools_timer_seconds() : 0; }

/* A worker's clock starts with its share of a parallel region. */
static void cg_clock_start(const cg_plan *g, cg_worker *w)
{
    if (g->timed)
        w->clock.last = ctools_timer_seconds();
}

/* Divide the wall seconds of one pass over the kinds of work its workers
 * did, and clear their clocks. */
static void cg_share(cg_plan *g, cg_worker *workers, double wall)
{
    double spent[CE_TIMES] = {0}, all = 0;
    if (!g->timed)
        return;
    for (int w = 0; w < g->workers; w++)
        for (int k = 0; k < CE_TIMES; k++)
        {
            spent[k] += workers[w].clock.spent[k];
            all += workers[w].clock.spent[k];
            workers[w].clock.spent[k] = 0;
        }
    for (int k = 0; k < CE_TIMES && all > 0; k++)
        g->t[k] += wall * spent[k] / all;
}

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

/* By-groups (ctools_bygroups.h). */
static ST_retcode cg_groups(cg_plan *g)
{
    int rc = ctools_bygroups(g->bypos, g->nby, g->nobs, g->workers, &g->gfirst, &g->ngroups);
    if (!rc)
        g->grouped = 1;
    return rc;
}

/* Segments: CG_SEGMENT rows, or whole groups of about that many rows when a
 * running sum must not cross a segment. */
static ST_retcode cg_make_segments(cg_plan *g)
{
    const int nobs = g->last_row, size = g->segment;
    int cap = nobs / size + 2;
    g->segments = (cg_segment *)malloc((size_t)cap * sizeof(cg_segment));
    if (!g->segments)
        return 920;
    int n = 0;
    if (!g->aligned)
    {
        for (long long first = g->first_row; first <= nobs; first += size)
        {
            int last = nobs - first >= size ? (int)first + size - 1 : nobs;
            g->segments[n++] = (cg_segment){(int)first, last, 0};
        }
    }
    else
    {
        int k = 0; /* group index */
        while (k < g->ngroups)
        {
            int start = g->gfirst[k], end = start;
            while (k < g->ngroups && end - start < size)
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
            g->segments[n++] = (cg_segment){start + 1, end, 0};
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
        {
            w->rows[n] = row;
            n += g->active[row - g->first_row];
        }
        cg_tile_groups(g, w, n);
        *nactive = n;
        return 0;
    }
    n = hi - lo + 1;
    for (int i = 0; i < n; i++)
        w->rows[i] = lo + i;
    cg_tile_groups(g, w, n);
    for (int c = 0; g->filter >= 0 && c < g->nparts && n; c++)
    {
        int at[CE_TILE], k = 0;
        r->count = n;
        int rc = ce_eval_tile(&g->q, g->partneed[c], r, &w->fscr);
        if (rc)
            return rc;
        /* No branch on the condition: which rows it selects is often
         * unpredictable. */
        const double *keep = ce_slot(&w->fscr, g->part[c]);
        const int negate = g->negate[c];
        if (!g->grouped && !g->ncarry[c])
        {
            /* Only the row numbers survive this part. Compact in place. */
            for (int i = 0; i < n; i++)
            {
                w->rows[k] = w->rows[i];
                k += (keep[i] != 0) != negate;
            }
            n = k;
            continue;
        }
        for (int i = 0; i < n; i++)
        {
            at[k] = i;
            k += (keep[i] != 0) != negate;
        }
        if (k < n)
        {
            for (int i = 0; i < k; i++)
                w->rows[i] = w->rows[at[i]];
            for (int i = 0; g->grouped && i < k; i++)
            {
                w->gstart[i] = w->gstart[at[i]];
                w->gsize[i] = w->gsize[at[i]];
            }
            for (int v = 0; v < g->ncarry[c]; v++)
            {
                const int node = g->carry[c][v];
                if (g->q.nodes[node].op == CE_SVAR)
                {
                    /* (the bytes stay in the condition's arena until the next tile) */
                    ce_str *text = ce_sslot(&w->fscr, node);
                    for (int i = 0; i < k; i++)
                        text[i] = text[at[i]];
                }
                else
                {
                    double *value = ce_slot(&w->fscr, node);
                    for (int i = 0; i < k; i++)
                        value[i] = value[at[i]];
                }
            }
        }
        n = k;
    }
    /* Variables the condition has read, for the expression. */
    for (int v = 0; v < g->nshare; v++)
        if (g->p.nodes[g->share[v]].op == CE_SVAR)
            memcpy(ce_sslot(&w->scr, g->share[v]), ce_sslot(&w->fscr, g->shared[v]),
                   (size_t)n * sizeof(ce_str));
        else
            memcpy(ce_slot(&w->scr, g->share[v]), ce_slot(&w->fscr, g->shared[v]),
                   (size_t)n * sizeof(double));
    ce_lap(w->scr.clock, CE_TIME_EVAL);
    *nactive = n;
    return 0;
}

/* With by-groups, the sum terms and final expression use the same tile.
 * Accumulation updates sumv, leaving each term's input variables in their
 * scratch slots. Ungrouped sums have a separate pass and must reread them. */
static void cg_plan_sums(cg_plan *g)
{
    g->fused = g->grouped && g->p.nsum > 0;
    if (g->fused)
        for (int a = 0; a < g->p.count; a++)
            if (g->sneed[a] && g->p.nodes[a].op == CE_VAR)
                g->pneed[a] = 0;
}

/* cursor is the previous selected row's group start for grouped sums, or
 * the offset into the segment's packed sums otherwise. Empty tiles leave
 * it alone. The prepass and the store pass may use different tile sizes. */
static int cg_tile_sums(const cg_plan *g, cg_worker *w, ce_rows *r, double *acc, int *cursor)
{
    if (!g->fused)
    {
        for (int k = 0; k < g->p.nsum; k++)
            w->sump[k] = g->sums[k] + *cursor;
        *cursor += r->count;
        return 0;
    }
    int rc = ce_eval_tile(&g->p, g->sneed, r, &w->scr);
    if (rc)
        return rc;
    const double missing = SV_missval;
    for (int k = 0; k < g->p.nsum; k++)
    {
        const double *term = ce_slot(&w->scr, g->p.nodes[g->p.sums[k]].a);
        double total = acc[k];
        int previous = *cursor;
        for (int i = 0; i < r->count; i++)
        {
            if (w->gstart[i] != previous)
                total = 0;
            previous = w->gstart[i];
            total += term[i] >= missing ? 0 : term[i];
            w->sumv[k][i] = ce_finite(total, missing);
        }
        acc[k] = total;
    }
    *cursor = w->gstart[r->count - 1];
    ce_lap(w->scr.clock, CE_TIME_SUM);
    return 0;
}

/* ---- passes ------------------------------------------------------------- */

static int cg_workers_init(cg_plan *g, cg_worker **out)
{
    int nodes = g->p.count > g->q.count ? g->p.count : g->q.count;
    cg_worker *w = (cg_worker *)malloc((size_t)g->workers * sizeof(cg_worker));
    if (!w)
        return 920;
    for (int k = 0; k < g->workers; k++)
    {
        memset(&w[k].scr, 0, sizeof(w[k].scr));
        memset(&w[k].fscr, 0, sizeof(w[k].fscr));
        memset(&w[k].clock, 0, sizeof(w[k].clock));
    }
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
        if (g->timed)
        {
            w[k].clock.now = ctools_timer_seconds;
            w[k].scr.clock = w[k].fscr.clock = &w[k].clock;
        }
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

/* Pack the inputs to an ordered pass. Each worker selects rows and saves
 * the requested slots in observation order within its own segment. For a
 * fixed-argument draw we only need the selection and the segment counts. */
static ST_retcode cg_pack(cg_plan *g, cg_worker *workers, const ce_parser *p,
                          const unsigned char *need, int nslots, const int *slots, double **values,
                          int phase)
{
    const int nrows = g->last_row - g->first_row + 1;
    double t0 = cg_now(g->timed);
    /* Without an if, the in bounds suffice. A preceding draw pass may
     * already have saved the selection for cg_select. */
    unsigned char *active = NULL;
    if (g->filter >= 0 && !g->active &&
        !(active = (unsigned char *)calloc((size_t)(nrows > 0 ? nrows : 1), 1)))
        return 920;
    int error = 0;
#pragma omp parallel num_threads(g->workers) reduction(max : error)
    {
        cg_worker *w = &workers[cg_thread()];
        ce_rows r = {
            w->rows, 0,       g->nobs, g->grouped ? w->gstart : NULL, g->grouped ? w->gsize : NULL,
            w->sump, g->draws};
        cg_clock_start(g, w);
#pragma omp for schedule(dynamic, 1)
        for (int s = 0; s < g->nsegments; s++)
        {
            int offset = g->segments[s].first - g->first_row;
            for (int start = g->segments[s].first; start <= g->segments[s].last; start += CE_TILE)
            {
                int count = g->segments[s].last - start + 1;
                if (count > CE_TILE)
                    count = CE_TILE;
                int n = 0, rc;
                ce_arena_rewind(&w->scr);
                ce_arena_rewind(&w->fscr);
                rc = cg_select(g, w, &r, start, count, &n);
                r.count = n;
                if (rc || (n && nslots && (rc = ce_eval_tile(p, need, &r, &w->scr))))
                {
                    error = rc;
                    break;
                }
                if (active)
                    for (int i = 0; i < n; i++)
                        active[w->rows[i] - g->first_row] = 1;
                for (int k = 0; k < nslots; k++)
                    memcpy(values[k] + offset, ce_slot(&w->scr, slots[k]),
                           (size_t)n * sizeof(double));
                offset += n;
                ce_lap(w->scr.clock, phase);
            }
            g->segments[s].nterms = offset - (g->segments[s].first - g->first_row);
        }
    }
    if (active)
        g->active = active;
    cg_share(g, workers, cg_now(g->timed) - t0);
    return error;
}

/* sum() without by-groups: the selection and each term in parallel, then
 * the running sums in observation order. */
static ST_retcode cg_sum_prepass(cg_plan *g, cg_worker *workers)
{
    const int nsum = g->p.nsum, nrows = g->last_row - g->first_row + 1;
    int slots[CE_MAX_SUMS];
    for (int k = 0; k < nsum; k++)
    {
        slots[k] = g->p.nodes[g->p.sums[k]].a;
        if (!(g->sums[k] = (double *)malloc((size_t)(nrows > 0 ? nrows : 1) * sizeof(double))))
            return 920;
    }
    int rc = cg_pack(g, workers, &g->p, g->sneed, nsum, slots, g->sums, CE_TIME_SUM);
    if (rc)
        return rc;
    double t1 = cg_now(g->timed);
    const double missing = SV_missval;
    for (int k = 0; k < nsum; k++)
    {
        double acc = 0;
        for (int s = 0; s < g->nsegments; s++)
        {
            double *v = g->sums[k] + (g->segments[s].first - g->first_row);
            for (int i = 0; i < g->segments[s].nterms; i++)
            {
                acc += v[i] >= missing ? 0 : v[i];
                v[i] = ce_finite(acc, missing);
            }
        }
    }
    g->t[CE_TIME_SUM] += cg_now(g->timed) - t1;
    return 0;
}

/* One call in the expression. Do all SPI reads on workers, then let one
 * thread consume the stream in order, including rejections and calls that
 * consume no words. Only two varying arguments need a second buffer. */
static ST_retcode cg_packed_draws(cg_plan *g, cg_worker *workers, const ce_parser *exact,
                                  const ce_node *call)
{
    const double missing = SV_missval;
    const int vary_a = call->d > 0 && exact->nodes[call->a].op != CE_CONST;
    const int vary_b = call->d > 1 && exact->nodes[call->b].op != CE_CONST;
    const double a = call->d > 0 ? exact->nodes[call->a].value : 0;
    const double b = call->d > 1 ? exact->nodes[call->b].value : 0;
    const int slots[] = {vary_a ? call->a : call->b, call->b};
    double *args[] = {g->draws[0], NULL};
    const int nargs = vary_a + vary_b;
    if (nargs == 2 && !(args[1] = (double *)malloc((size_t)g->nobs * sizeof(double))))
        return -1; /* still safe to draw one tile at a time */
    int rc = cg_pack(g, workers, exact, g->rneed, nargs, slots, args, CE_TIME_DRAW);
    if (rc)
    {
        free(args[1]);
        return rc;
    }
    double t0 = cg_now(g->timed);
    for (int s = 0; s < g->nsegments; s++)
    {
        const int start = g->segments[s].first - 1, n = g->segments[s].nterms;
        if (!nargs)
            ctools_srng_fill(&g->rng, call->c, a, b, missing, args[0] + start, n);
        else
            for (int i = start; i < start + n; i++)
                args[0][i] = ctools_srng_draw(&g->rng, call->c, vary_a ? args[0][i] : a,
                                              vary_b ? args[vary_a][i] : b, missing);
    }
    free(args[1]);
    /* Expand backwards so each destination is at or above its source.
     * The expression evaluator indexes draws by absolute row, even inside
     * sum() and when an if condition leaves gaps in the tile. */
    if (g->active || g->in1 != 1 || g->in2 != g->nobs)
    {
        double *v = g->draws[0];
#pragma omp parallel for num_threads(g->workers) schedule(dynamic, 1)
        for (int s = 0; s < g->nsegments; s++)
        {
            const int start = g->segments[s].first - 1;
            int src = start + g->segments[s].nterms;
            if (src == g->segments[s].last)
                continue;
            for (int i = g->segments[s].last - 1; i >= start; i--)
                if (g->active ? g->active[i] : (i >= g->in1 - 1 && i < g->in2))
                    v[i] = v[--src];
        }
    }
    g->t[CE_TIME_DRAW] += cg_now(g->timed) - t0;
    return 0;
}

/* Only selected rows draw in the expression. A draw in the condition
 * runs for every row of in. Multiple calls interleave in Stata's order
 * within each observation, so those stay on the calling thread. */
static ST_retcode cg_draws(cg_plan *g, cg_worker *workers)
{
    const ce_parser *rp = g->rand_filter ? &g->q : &g->p;
    ce_parser exact = *rp; /* the arguments, in exact mode */
    exact.fast = 0;
    const double missing = SV_missval;
    unsigned char *active = NULL;
    int has_args = 0, rc = 0;
    double t0 = cg_now(g->timed);
    for (int k = 0; k < rp->nrand; k++)
        has_args |= rp->nodes[rp->rands[k]].d > 0;
    /* One call with constant arguments draws a tile at once. */
    const ce_node *one = rp->nrand == 1 ? &rp->nodes[rp->rands[0]] : NULL;
    if (one && ((one->d > 0 && rp->nodes[one->a].op != CE_CONST) ||
                (one->d > 1 && rp->nodes[one->b].op != CE_CONST)))
        one = NULL;
    const double one_a = one && one->d > 0 ? rp->nodes[one->a].value : 0;
    const double one_b = one && one->d > 1 ? rp->nodes[one->b].value : 0;
    /* One call with fixed arguments draws for every row of in unless an
     * if condition restricts the expression. No row list or scatter. */
    if (one && (g->filter < 0 || g->rand_filter))
    {
        if (g->in1 <= g->in2)
        {
            const int n = g->in2 - g->in1 + 1;
            const int useful = n / CG_MIN_ROWS;
            int workers = g->workers < useful ? g->workers : useful;
            ctools_srng_fill_parallel(&g->rng, one->c, one_a, one_b, missing,
                                      g->draws[0] + (g->in1 - 1), n, workers > 1 ? workers : 1);
        }
        g->t[CE_TIME_DRAW] += cg_now(g->timed) - t0;
        return 0;
    }
    if (!g->rand_filter && rp->nrand == 1 && g->workers > 1 &&
        g->in2 - g->in1 + 1 >= 2 * CG_MIN_ROWS)
    {
        rc = cg_packed_draws(g, workers, &exact, &rp->nodes[rp->rands[0]]);
        if (rc != -1)
            return rc;
        rc = 0;
    }
    if (!g->rand_filter && g->filter >= 0 &&
        !(active = (unsigned char *)calloc((size_t)(g->nobs ? g->nobs : 1), 1)))
        return 920;
    cg_worker *w = &workers[0];
    ce_rows r = {w->rows,
                 0,
                 g->nobs,
                 g->grouped ? w->gstart : NULL,
                 g->grouped ? w->gsize : NULL,
                 w->sump,
                 g->draws};
    cg_clock_start(g, w);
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
            ce_lap(w->scr.clock, CE_TIME_DRAW);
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
        ce_lap(w->scr.clock, CE_TIME_DRAW);
    }
    cg_share(g, w, cg_now(g->timed) - t0);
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
        cg_clock_start(g, w);
#pragma omp for schedule(dynamic, 1)
        for (int s = 0; s < g->nsegments; s++)
        {
            const int first = g->segments[s].first, last = g->segments[s].last;
            double acc[CE_MAX_SUMS] = {0};
            int cursor = g->fused ? -1 : first - 1;
            uint32_t *off = NULL;
            char *data = NULL;
            size_t used = 0, cap = 0;
            int rc = 0;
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
                if (n)
                {
                    r.count = n;
                    if (g->p.nsum && (rc = cg_tile_sums(g, w, &r, acc, &cursor)))
                        break;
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
                ce_lap(w->scr.clock, mode == CG_FILL ? CE_TIME_STORE : CE_TIME_EVAL);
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

/* Variables both the if condition and the expression name: the
 * condition has read them for every row of the tile, so cg_select passes the
 * selected rows' values on instead of reading them again. */
static void cg_share_reads(cg_plan *g)
{
    if (g->filter < 0 || g->active || g->p.nsum || g->p.nrand || g->q.nrand)
        return;
    for (int a = 0; a < g->p.count; a++)
        for (int b = 0; g->pneed[a] && b < g->q.count &&
                        (g->p.nodes[a].op == CE_VAR || g->p.nodes[a].op == CE_SVAR);
             b++)
            if (g->qneed[b] && g->q.nodes[b].op == g->p.nodes[a].op &&
                g->q.nodes[b].a == g->p.nodes[a].a)
            {
                g->share[g->nshare] = a;
                g->shared[g->nshare++] = b;
                g->pneed[a] = 0;
            }
}

/* 1 when the if condition and the random-number calls' arguments, which are
 * evaluated in exact mode, use only functions that mode has here. */
static int cg_draws_exact(cg_plan *g)
{
    unsigned char need[CE_MAX_NODES] = {0};
    const ce_parser *rp = g->q.nrand ? &g->q : &g->p;
    ce_mark_needed(&g->q, g->filter, need, 1);
    if (!ce_exact_available(&g->q, need))
        return 0;
    memset(need, 0, sizeof(need));
    for (int k = 0; k < rp->nrand; k++)
    {
        const ce_node *call = &rp->nodes[rp->rands[k]];
        if (call->d > 0)
            ce_mark_needed(rp, call->a, need, 0);
        if (call->d > 1)
            ce_mark_needed(rp, call->b, need, 0);
    }
    return ce_exact_available(rp, need);
}

static void cg_add_parts(cg_plan *g, int node, int negate, int strings)
{
    const ce_node *n = &g->q.nodes[node];
    if (n->op == CE_NOT)
        cg_add_parts(g, n->a, !negate, strings);
    else if (n->op == (negate ? CE_OR : CE_AND))
    {
        cg_add_parts(g, n->a, negate, strings);
        cg_add_parts(g, n->b, negate, strings);
    }
    else
    {
        unsigned char need[CE_MAX_NODES] = {0};
        int text = 0;
        ce_mark_needed(&g->q, node, need, 1);
        for (int k = 0; k < g->q.count; k++)
            text |= need[k] && (g->q.nodes[k].op == CE_SVAR || g->q.nodes[k].op == CE_SLAG);
        if (text != strings)
            return;
        if (g->nparts < CG_PARTS)
        {
            g->part[g->nparts] = node;
            g->negate[g->nparts] = negate;
        }
        g->nparts++;
    }
}

/* a & b (and !(a | b), as in !missing(x, y)) selects the rows where every
 * part does, so the parts can be evaluated in turn, those that read strings
 * last. More than CG_PARTS: the condition whole. Constants are left out of
 * the masks when the caller has filled their slots (qneed without them). */
static void cg_split_condition(cg_plan *g)
{
    unsigned char seen[CE_MAX_NODES] = {0};
    if (g->filter < 0)
        return;
    g->nparts = 0;
    cg_add_parts(g, g->filter, 0, 0);
    cg_add_parts(g, g->filter, 0, 1);
    if (g->nparts > CG_PARTS || g->q.nrand)
    {
        g->nparts = 1;
        g->part[0] = g->filter;
        g->negate[0] = 0;
    }
    for (int c = 0; c < g->nparts; c++)
    {
        ce_mark_needed(&g->q, g->part[c], g->partneed[c], 1);
        for (int k = 0; k < g->q.count; k++)
        {
            /* variables of an earlier part are carried, other nodes computed again */
            const int variable = g->q.nodes[k].op == CE_VAR || g->q.nodes[k].op == CE_SVAR;
            if (!g->qneed[k] && !variable)
            {
                const int op = g->q.nodes[k].op;
                if (op == CE_CONST || op == CE_SCONST)
                    g->partneed[c][k] = 0;
            }
            if (variable && g->partneed[c][k])
            {
                if (seen[k])
                    g->partneed[c][k] = 0;
                seen[k] = 1;
            }
        }
    }
    /* what later parts or the expression need of what has been read */
    memset(seen, 0, sizeof(seen));
    for (int c = 0; c < g->nparts; c++)
    {
        for (int k = 0; k < g->q.count; k++)
            seen[k] |= g->partneed[c][k] && (g->q.nodes[k].op == CE_VAR || g->q.nodes[k].op == CE_SVAR);
        g->ncarry[c] = 0;
        for (int k = 0; k < g->q.count; k++)
        {
            int later = 0;
            for (int v = 0; v < g->nshare; v++)
                later |= g->shared[v] == k;
            for (int d = c + 1; d < g->nparts && !later; d++)
            {
                unsigned char need[CE_MAX_NODES] = {0};
                ce_mark_needed(&g->q, g->part[d], need, 1);
                later = need[k];
            }
            if (seen[k] && later)
                g->carry[c][g->ncarry[c]++] = (short)k;
        }
    }
}

/* keep: values kept for store (eval); probe: parse only (the caller
 * reports the result's kind), so no random state, groups or buffers. */
static ST_retcode cg_plan_build(cg_plan **out, int keep, int probe, int timed)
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
        g->timed = timed;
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
        {
            g->q.fast = 0;
            if (!rc && !cg_draws_exact(g))
                rc = -1; /* a function Stata's executable does not import */
        }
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
    cg_split_condition(g);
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
    double t0 = cg_now(g->timed);
    if (g->nby && (g->p.uses_rows || g->q.uses_rows) && g->nobs && (rc = cg_groups(g)))
    {
        cg_plan_free(g);
        return rc;
    }
    g->t_groups = cg_now(g->timed) - t0;
    cg_plan_sums(g);
    g->aligned = g->fused;
    g->segment = CG_SEGMENT;
    /* With less than two segments per worker, shorten numeric segments
     * to balance the last few tiles. At 100k rows and 12 workers this
     * saved 5-9% for arithmetic, integer and float (benchmarks/cgenerate.do,
     * route c). At 200k the gains were small and grouped sums lost time. */
    if (workers > 1 && !g->strings && g->nobs / workers < 2 * CG_SEGMENT)
        g->segment = CG_SEGMENT / 4;
    g->first_row = 1;
    g->last_row = g->nobs;
    if ((rc = cg_make_segments(g)))
    {
        cg_plan_free(g);
        return rc;
    }
    *out = g;
    return 0;
}

static int cg_save_number(const char *name, double value)
{
    char text[64];
    snprintf(text, sizeof(text), "%.17g", value);
    return SF_macro_save((char *)name, text);
}

/* The step times verbose shows. A step the statement does not have is left
 * out; setup is the rest of the call: the plan, the buffers and freeing
 * them. */
typedef struct
{
    int timed, grouped, nrand, nsum, workers;
    double start, groups, t[CE_TIMES];
} cg_times;

static int cg_save_times(const cg_times *v)
{
    double setup = ctools_timer_seconds() - v->start - v->groups;
    for (int k = 0; k < CE_TIMES; k++)
        setup -= v->t[k];
    int rc = cg_save_number("___cg_t_setup", setup > 0 ? setup : 0);
    if (!rc && v->grouped)
        rc = cg_save_number("___cg_t_groups", v->groups);
    if (!rc && v->nrand)
        rc = cg_save_number("___cg_t_rand", v->t[CE_TIME_DRAW]);
    if (!rc && v->nsum)
        rc = cg_save_number("___cg_t_sums", v->t[CE_TIME_SUM]);
    if (!rc)
        rc = cg_save_number("___cg_t_load", v->t[CE_TIME_LOAD]);
    if (!rc)
        rc = cg_save_number("___cg_t_eval", v->t[CE_TIME_EVAL]);
    if (!rc)
        rc = cg_save_number("___cg_t_store", v->t[CE_TIME_STORE]);
    if (!rc)
        rc = cg_save_number("___cg_threads", v->workers);
    return rc ? rc : cg_save_number("___cg_lanes", ctools_fm_lanes());
}

/* A full-column arithmetic assignment can store each result while the
 * source row is still hot. Use the same recognizer and scalar semantics as
 * creplace, but a newly allocated destination has no old values to read.
 * Keep the tile evaluator for verbose so it can time the three phases. */
static cr_stream cg_stream_plan(const cg_plan *g, int keep)
{
    if (!keep && !g->timed && g->filter < 0 && g->in1 <= g->in2 &&
        !g->strings && !g->p.nsum && !g->p.nrand)
        return creplace_stream_plan(&g->p, g->root, 0);
    return (cr_stream){-1, 0, 0, 0, 0};
}

static int cg_stream_fill(const cg_plan *g, cr_stream stream, long long *nmiss)
{
    long long misses = 0;
    int error = 0;
#pragma omp parallel for num_threads(g->workers) schedule(dynamic, 1) reduction(+ : misses) \
    reduction(max : error)
    for (int s = 0; s < g->nsegments; s++)
    {
        /* A new variable is uninitialized. Fill the parts outside in
         * without reading either source or evaluating the expression. */
        const cr_stream blank = {CE_CONST, 0, SV_missval, 0, 0};
        const int first = g->segments[s].first, last = g->segments[s].last;
        const int lo = first > g->in1 ? first : g->in1;
        const int hi = last < g->in2 ? last : g->in2;
        int rc = 0;
        if (lo > hi)
            rc = cgenerate_stream(blank, first, last, &misses);
        else
        {
            if (lo > first)
                rc = cgenerate_stream(blank, first, lo - 1, &misses);
            if (!rc)
                rc = cgenerate_stream(stream, lo, hi, &misses);
            if (!rc && hi < last)
                rc = cgenerate_stream(blank, hi + 1, last, &misses);
        }
        if (rc > error)
            error = rc;
    }
    *nmiss = misses;
    return error;
}

/* Whole numeric columns need no selection, group cursors, scatter or
 * staging buffer. A standalone random call already has its final values.
 * Other expressions still use the shared tile evaluator, including the
 * caller's choice of exact or fast math. */
static int cg_numeric_fill(const cg_plan *g, cg_worker *workers, long long *nmiss)
{
    const double missing = SV_missval;
    const ST_IIID store = (_stata_)->safestore;
    const double *draws = g->p.nodes[g->root].op == CE_RAND ? g->draws[0] : NULL;
    long long misses = 0;
    int error = 0;
#pragma omp parallel for num_threads(g->workers) schedule(dynamic, 1) reduction(+ : misses) \
    reduction(max : error)
    for (int s = 0; s < g->nsegments; s++)
    {
        cg_worker *w = &workers[cg_thread()];
        ce_rows r = {w->rows, 0, g->nobs, NULL, NULL, NULL, g->draws};
        const int first = g->segments[s].first, length = g->segments[s].last - first + 1;
        int rc = 0;
        for (int j = 0; j < length && !rc; j += CE_TILE)
        {
            const int count = length - j < CE_TILE ? length - j : CE_TILE;
            const double *v;
            if (draws)
                v = draws + (first - 1 + j);
            else
            {
                r.count = count;
                for (int i = 0; i < count; i++)
                    w->rows[i] = first + j + i;
                if ((rc = ce_eval_tile(&g->p, g->pneed, &r, &w->scr)))
                    break;
                v = ce_slot(&w->scr, g->root);
            }
            for (int i = 0; i < count; i++)
            {
                misses += v[i] >= missing;
                if ((rc = store(1, first + j + i, v[i])))
                    break;
            }
        }
        if (rc > error)
            error = rc;
    }
    *nmiss = misses;
    return error;
}

static ST_retcode cg_run(int keep, int fault, int timed)
{
    cg_plan *g = NULL;
    cg_worker *workers = NULL;
    cg_times times = {0};
    times.start = cg_now(timed);
    int rc = cg_plan_build(&g, keep, 0, timed);
    if (rc < 0)
        return 0; /* refused before any write: __cg_done stays 0 */
    if (rc)
        return rc;
    cr_stream stream = cg_stream_plan(g, keep);
    if (stream.op < 0 && (rc = cg_workers_init(g, &workers)))
    {
        cg_plan_free(g);
        return rc;
    }
    const int nrand = g->rand_filter ? g->q.nrand : g->p.nrand;
    if (nrand && (rc = cg_draws(g, workers)))
        goto done;
    if (g->p.nsum && !g->fused && (rc = cg_sum_prepass(g, workers)))
        goto done;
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
    double t0 = cg_now(g->timed);
    if (stream.op >= 0)
        rc = cg_stream_fill(g, stream, &nmiss);
    else if (!keep && !g->timed && g->filter < 0 && !g->strings && !g->grouped &&
             !g->p.nsum && g->in1 == 1 && g->in2 == g->nobs)
        rc = cg_numeric_fill(g, workers, &nmiss);
    else if (!rc)
        rc = cg_main(g, workers, !keep ? CG_FILL : is_str ? CG_KEEP_STR : CG_KEEP_NUM, &nmiss,
                     &width, &too_long);
    cg_share(g, workers, cg_now(g->timed) - t0);
    if (!rc && fault)
        rc = 459; /* validation hook: fail after every row was written */
    if (rc || too_long)
    {
        /* a too-long string result needs a strL: generate's, not ours */
        cgenerate_cleanup_state();
        goto done;
    }
    char text[32];
    snprintf(text, sizeof(text), "%lld", nmiss);
    if ((rc = SF_macro_save("___cg_nmiss", text)))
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
    times.timed = timed;
    times.grouped = g->grouped;
    times.nrand = nrand;
    times.nsum = g->p.nsum;
    times.workers = g->workers;
    times.groups = g->t_groups;
    memcpy(times.t, g->t, sizeof(times.t));
done:
    cg_workers_free(g, workers);
    cg_plan_free(g);
    if (!rc && times.timed)
        rc = cg_save_times(&times);
    if (rc && keep)
        cgenerate_cleanup_state();
    return rc;
}

static ST_retcode cg_store(int fault, int timed)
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
    double t0 = cg_now(timed);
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
    double t1 = cg_now(timed);
    cgenerate_cleanup_state();
    if (!error && fault)
        error = 459; /* validation hook: fail after every row was written */
    if (error)
        return error;
    int rc = SF_macro_save("___cg_done", "1");
    if (!rc && timed)
        rc = cg_save_number("___cg_t_store", t1 - t0);
    if (!rc && timed)
        rc = cg_save_number("___cg_t_free", ctools_timer_seconds() - t1);
    return rc;
}

/* ---- replace in place (creplace) ----------------------------------------
 * The target is plugin variable 1. Tiles are selected and evaluated as for a
 * new variable; the target's old value is one more variable of the
 * expression, so it is read once however often the statement names it. Only
 * values that change are stored, which is also the count replace prints.
 *
 * A result that does not fit the target's storage type makes Stata promote
 * the variable. Where the parse cannot rule that out, integer targets keep
 * an undo log (rows and old values, by segment) and string targets measure
 * the results first. A misfit leaves the values intact so the ado can
 * let Stata widen the target or run the entire statement.
 *
 * A statement that subscripts its own target sees the values it has replaced
 * already. Fixed copies and simple series can resolve these dependencies
 * before writing. Other self-references run in order within pieces that do
 * not depend on each other: by-groups, or, for lags in a statement with an if
 * condition, the rows after a run of unselected rows as long as the longest
 * lag. The rows before that run in each segment follow afterwards, in
 * order, once the segments above are final. */
enum { CG_BYTE, CG_INT, CG_LONG, CG_FLOAT, CG_DOUBLE, CG_STR };

typedef struct
{
    int kind, width;      /* CG_BYTE..., str# width */
    double lo, hi;        /* integer types: the values they hold */
    int old;              /* the expression's node that reads the target */
    int fits;             /* every result fits the storage type */
    int self, lag;        /* the expression subscripts the target; its longest lag */
    int self_if;          /* so does the condition */
    int pure;             /* the expression is target[_n - lag] */
    int measure;          /* find the longest string only */
    int *urow, *ucount;   /* undo log: rows, and entries by segment */
    double *uval;
    double *series;       /* ordered self-reference results, packed by segment */
    int *until;           /* self without groups: rows left for the serial pass end here */
    atomic_int misfit;    /* stop independent workers after the first misfit */
    int block;            /* rows read, computed and stored at a time */
    cr_stream stream;     /* op >= 0: one loop does the statement (creplace_impl.h) */
    int source_slot, old_slot; /* shared reads for a conditional stream, or -1 */
} cg_target;

static CTOOLS_INLINE int cg_is_code(double v)
{
    uint64_t b;
    memcpy(&b, &v, sizeof(b));
    return (b - UINT64_C(0x7fe0000000000000) <= UINT64_C(0x00001a0000000000)) &
           !(b & UINT64_C(0x000000ffffffffff));
}

static CTOOLS_INLINE int cg_fits_integer(const cg_target *t, double v)
{
    return ((v >= t->lo) & (v <= t->hi) & (v == trunc(v))) | cg_is_code(v);
}

/* Store the changed ones of n numeric results. */
static int cg_put_numbers(cg_target *t, const int *rows, int n, const double *v, const double *old,
                          int segment, int base, long long *changes, long long *to_missing)
{
    const double missing = SV_missval;
    double f[CE_TILE];
    int at[CE_TILE], k = 0, rc;
    if (t->kind == CG_FLOAT)
    {
        int odd = 0;
        for (int i = 0; i < n; i++)
        {
            double a = fabs(v[i]);
            int plain = (a >= 0x1p-126) & (a <= 0x1.fffffep+126);
            double r = (double)(float)v[i];
            f[i] = plain ? r : v[i];
            odd |= !(plain | (v[i] == 0) | cg_is_code(v[i]));
        }
        v = f;
        if (odd) /* Stata converts the rare ones: store and read back */
        {
            for (int i = 0; i < n; i++)
            {
                double value = v[i];
                if (value == old[i])
                    continue;
                if ((rc = SF_vstore(1, rows[i], value)) || (rc = SF_vdata(1, rows[i], &value)))
                    return rc;
                *changes += value != old[i];
                *to_missing += value != old[i] && value >= missing;
            }
            return 0;
        }
    }
    else if (t->kind != CG_DOUBLE && !t->fits)
    {
        int bad = 0;
        for (int i = 0; i < n; i++)
            bad |= !cg_fits_integer(t, v[i]);
        if (bad)
        {
            t->misfit = 1;
            return 0;
        }
    }
    for (int i = 0; i < n; i++)
    {
        at[k] = i;
        k += v[i] != old[i];
    }
    if (t->urow)
    {
        int *urow = t->urow + base + t->ucount[segment];
        double *uval = t->uval + base + t->ucount[segment];
        for (int j = 0; j < k; j++)
        {
            urow[j] = rows[at[j]];
            uval[j] = old[at[j]];
        }
        t->ucount[segment] += k;
    }
    int misses = 0;
    for (int j = 0; j < k; j++)
    {
        double value = v[at[j]];
        misses += value >= missing;
        if ((rc = SF_vstore(1, rows[at[j]], value)))
            return rc;
    }
    *changes += k;
    *to_missing += misses;
    return 0;
}

static CTOOLS_INLINE int cg_same(ce_str a, ce_str b)
{
    if (a.len != b.len)
        return 0;
    if (a.len > 16)
        return !memcmp(a.s, b.s, (size_t)a.len);
    int differ = 0;
    for (int i = 0; i < a.len; i++)
        differ |= a.s[i] ^ b.s[i];
    return !differ;
}

static int cg_put_strings(cg_target *t, const int *rows, int n, const ce_str *v, const ce_str *old,
                          long long *changes)
{
    char buffer[CE_STR_MAX + 1];
    const char *ready = NULL;
    int ready_len = 0, longest = 0, rc;
    if (!t->fits || t->measure)
    {
        for (int i = 0; i < n; i++)
            longest = v[i].len > longest ? v[i].len : longest;
        if (longest > t->width)
            t->misfit = 1;
        if (t->measure || t->misfit)
            return 0;
    }
    for (int i = 0; i < n; i++)
    {
        if (cg_same(v[i], old[i]))
            continue;
        if (v[i].s != ready || v[i].len != ready_len) /* (a constant: once per tile) */
        {
            memcpy(buffer, v[i].s, (size_t)v[i].len);
            buffer[v[i].len] = 0;
            ready = v[i].s;
            ready_len = v[i].len;
        }
        if ((rc = SF_sstore(1, rows[i], buffer)))
            return rc;
        (*changes)++;
    }
    return 0;
}

/* One row of a statement that subscripts its target: evaluated from what the
 * data hold now, then stored. */
static int cg_self_row(cg_plan *g, cg_target *t, cg_worker *w, ce_rows *one, int i, int segment,
                       int base, long long *changes, long long *to_missing)
{
    const int row = w->rows[i];
    int rc, start = g->grouped ? w->gstart[i] : 0, size = g->grouped ? w->gsize[i] : g->nobs;
    if (t->pure && t->kind != CG_STR)
    {
        double v = SV_missval, old;
        if (row - t->lag > start && (rc = SF_vdata(1, row - t->lag, &v)))
            return rc;
        if ((rc = SF_vdata(1, row, &old)))
            return rc;
        return cg_put_numbers(t, &row, 1, &v, &old, segment, base, changes, to_missing);
    }
    one->rows = &row;
    one->count = 1;
    one->gstart = g->grouped ? &start : NULL;
    one->gsize = g->grouped ? &size : NULL;
    ce_arena_rewind(&w->scr);
    if ((rc = ce_eval_tile(&g->p, g->pneed, one, &w->scr)))
        return rc;
    if (t->kind == CG_STR)
        return cg_put_strings(t, &row, 1, ce_sslot(&w->scr, g->root), ce_sslot(&w->scr, t->old),
                              changes);
    return cg_put_numbers(t, &row, 1, ce_slot(&w->scr, g->root), ce_slot(&w->scr, t->old), segment,
                          base, changes, to_missing);
}

/* Rows first..last of such a statement, in order. */
static int cg_self_rows(cg_plan *g, cg_target *t, cg_worker *w, int s, int first, int last,
                        long long *changes, long long *to_missing)
{
    ce_rows r = {w->rows, 0, g->nobs, g->grouped ? w->gstart : NULL, g->grouped ? w->gsize : NULL,
                 w->sump, g->draws};
    ce_rows one = r;
    const int base = g->segments[s].first - g->first_row;
    int rc = 0;
    /* where the condition subscripts the target, it too is evaluated row by row */
    const int step = t->self_if ? 1 : CE_TILE;
    for (int start = first; start <= last && !rc && !t->misfit; start += step)
    {
        int count = last - start + 1 < step ? last - start + 1 : step, n = 0;
        ce_arena_rewind(&w->fscr);
        if ((rc = cg_select(g, w, &r, start, count, &n)))
            break;
        for (int i = 0; i < n && !rc; i++)
            rc = cg_self_row(g, t, w, &one, i, s, base, changes, to_missing);
    }
    return rc;
}

/* Without by-groups: the end of the first run of lag unselected rows in each
 * segment (its last row when there is none). Their values are final, so
 * the rows after the run depend on nothing above it. *left: the rows up to
 * there, which must wait for the segments above. Writes nothing. */
static ST_retcode cg_self_anchors(cg_plan *g, cg_worker *workers, cg_target *t, long long *left)
{
    long long waiting = 0;
    int error = 0;
#pragma omp parallel for num_threads(g->workers) schedule(dynamic, 1) reduction(+ : waiting)          \
    reduction(max : error)
    for (int s = 1; s < g->nsegments; s++)
    {
        cg_worker *w = &workers[cg_thread()];
        ce_rows r = {w->rows, 0, g->nobs, NULL, NULL, w->sump, g->draws};
        const int first = g->segments[s].first, last = g->segments[s].last;
        int run = 0, row = first, rc = 0;
        for (int start = first; start <= last && run < t->lag && !rc; start += CE_TILE)
        {
            int count = last - start + 1 < CE_TILE ? last - start + 1 : CE_TILE, n = 0, i = 0;
            ce_arena_rewind(&w->fscr);
            if ((rc = cg_select(g, w, &r, start, count, &n)))
                break;
            for (row = start; row < start + count && run < t->lag; row++)
                if (i < n && w->rows[i] == row)
                    i++, run = 0;
                else
                    run++;
        }
        t->until[s] = row - 1;
        waiting += row - first;
        if (rc > error)
            error = rc;
    }
    *left = waiting;
    return error;
}

/* Constants fill their slots once per worker, not once per block. */
static void cg_split_constants(const ce_parser *p, unsigned char *need, unsigned char *constant)
{
    for (int k = 0; k < p->count; k++)
        if (need[k] && (p->nodes[k].op == CE_CONST || p->nodes[k].op == CE_SCONST))
        {
            constant[k] = 1;
            need[k] = 0;
        }
}

static int cg_fill_constants(cg_plan *g, cg_worker *w)
{
    ce_rows all = {w->rows, CE_TILE, g->nobs, NULL, NULL, NULL, NULL};
    int rc = ce_eval_tile(&g->p, g->pconst, &all, &w->scr);
    return !rc && g->filter >= 0 ? ce_eval_tile(&g->q, g->qconst, &all, &w->fscr) : rc;
}

static ST_retcode cg_replace_pass(cg_plan *g, cg_worker *workers, cg_target *t, long long *changes,
                                  long long *to_missing)
{
    const int serial = t->until != NULL;
    /* When an integer might overflow, start at both ends. A sorted
     * source or an increasing result can otherwise require undoing
     * nearly the entire column (benchmarks/creplace.do, promotion_late).
     * The undo log still belongs to the original segment. */
    const int both_ends = t->urow && !t->self;
    long long changed = 0, misses = 0;
    int error = 0;
#pragma omp parallel for num_threads(g->workers) schedule(dynamic, 1) reduction(+ : changed, misses) \
    reduction(max : error)
    for (int job = 0; job < g->nsegments; job++)
    {
        const int s = !both_ends ? job : (job & 1) ? g->nsegments - 1 - job / 2 : job / 2;
        const int first = g->segments[s].first, last = g->segments[s].last;
        const int base = first - g->first_row;

        double acc[CE_MAX_SUMS] = {0};
        int cursor = g->fused ? -1 : base, rc = 0;
        if (t->misfit)
            continue;
        if (t->stream.op >= 0 && g->filter < 0)
        {
            rc = creplace_stream(t->stream, 1, t->kind == CG_FLOAT, first, last, &changed, &misses);
            if (rc > error)
                error = rc;
            continue;
        }
        cg_worker *w = &workers[cg_thread()];
        ce_rows r = {w->rows, 0, g->nobs, g->grouped ? w->gstart : NULL,
                     g->grouped ? w->gsize : NULL, w->sump, g->draws};
        if (t->self && !t->series)
        {
            rc = cg_self_rows(g, t, w, s, serial && s ? t->until[s] + 1 : first, last, &changed,
                              &misses);
            if (rc > error)
                error = rc;
            continue;
        }
        const int block = t->block;
        for (int start = first; start <= last && !rc && !t->misfit; start += block)
        {
            int count = last - start + 1 < block ? last - start + 1 : block, n = 0;
            if (g->strings)
            {
                ce_arena_rewind(&w->scr);
                ce_arena_rewind(&w->fscr);
            }
            if ((rc = cg_select(g, w, &r, start, count, &n)))
                break;
            if (!n)
                continue;
            if (t->stream.op >= 0)
            {
                const double *source =
                    t->source_slot < 0 ? NULL : ce_slot(&w->scr, t->source_slot);
                const double *old = t->old_slot < 0 ? NULL : ce_slot(&w->scr, t->old_slot);
                rc = creplace_stream_store(t->stream, 1, t->kind == CG_FLOAT, w->rows, n,
                                           source, old, &changed, &misses);
                continue;
            }
            r.count = n;
            if (g->p.nsum && (rc = cg_tile_sums(g, w, &r, acc, &cursor)))
                break;
            if ((rc = ce_eval_tile(&g->p, g->pneed, &r, &w->scr)))
                break;
            if (t->series)
            {
                rc = cg_put_numbers(t, w->rows, n, t->series + cursor, ce_slot(&w->scr, t->old),
                                     s, base, &changed, &misses);
                cursor += n;
                continue;
            }
            rc = t->kind == CG_STR
                     ? cg_put_strings(t, w->rows, n, ce_sslot(&w->scr, g->root),
                                      ce_sslot(&w->scr, t->old), &changed)
                     : cg_put_numbers(t, w->rows, n, ce_slot(&w->scr, g->root),
                                      ce_slot(&w->scr, t->old), s, base, &changed, &misses);
            ce_lap(w->scr.clock, CE_TIME_STORE);
        }
        if (rc > error)
            error = rc;
    }
    if (serial && !error && !t->misfit) /* the rows left at the start of each segment */
        for (int s = 1; s < g->nsegments && !error && !t->misfit; s++)
            error = cg_self_rows(g, t, &workers[0], s, g->segments[s].first, t->until[s], &changed,
                                 &misses);
    *changes = changed;
    *to_missing = misses;
    return error;
}

/* Which of a parser's needed subscripts are the target's; -1 when one is not
 * target[_n - constant] (and need_lag is set). */
static int cg_self_lags(const ce_parser *p, const unsigned char *need, int need_lag, int *lag)
{
    int found = 0;
    for (int k = 0; k < p->count; k++)
    {
        const ce_node *n = &p->nodes[k];
        if (!need[k] || (n->op != CE_LAG && n->op != CE_SLAG) || n->a != 1)
            continue;
        found = 1;
        const ce_node *at = &p->nodes[n->b];
        int c = 0;
        if (at->op == CE_SUB && p->nodes[at->a].op == CE_ROW && p->nodes[at->b].op == CE_CONST &&
            p->nodes[at->b].value >= 1 && p->nodes[at->b].value <= 1000 &&
            p->nodes[at->b].value == floor(p->nodes[at->b].value))
            c = (int)p->nodes[at->b].value;
        else if (need_lag)
            return -1;
        if (c > *lag)
            *lag = c;
    }
    return found;
}

/* A lower bound on _n cuts out a single range. Recognize it before
 * planning self-references so the row before that range is the seed. */
static void cg_row_bound(cg_plan *g)
{
    if (g->nby || g->filter < 0)
        return;
    const ce_node *test = &g->q.nodes[g->filter];
    if ((test->op != CE_GT && test->op != CE_GE) || g->q.nodes[test->a].op != CE_ROW ||
        g->q.nodes[test->b].op != CE_CONST)
        return;
    const double limit = g->q.nodes[test->b].value;
    double first = test->op == CE_GT ? floor(limit) + 1 : ceil(limit);
    if (first > g->in2)
        return;
    if (first > g->in1)
        g->in1 = (int)first;
    g->filter = -1;
}

static int cg_previous_row(const ce_node *p, const ce_node *at)
{
    return at->op == CE_SUB && p[at->a].op == CE_ROW && p[at->b].op == CE_CONST &&
           p[at->b].value == 1;
}

/* A numeric x = x[k] cannot change its own source row. A consecutive
 * x = x[_n-1] propagates the value just before the range, or missing if
 * the range starts at row one. Resolve either before any worker writes.
 * Other conditions on a lag can leave gaps, and by: has a source per group. */
static int cg_fixed_copy(cg_plan *g)
{
    ce_node *root = &g->p.nodes[g->root];
    if (g->nby || root->op != CE_LAG || root->a != 1 || g->in1 > g->in2)
        return 0;
    const ce_node *at = &g->p.nodes[root->b];
    int row;
    if (at->op == CE_N)
        row = g->nobs;
    else if (at->op == CE_CONST)
    {
        double index = trunc(at->value);
        row = index >= 1 && index <= g->nobs ? (int)index : 0;
    }
    else if (g->filter < 0 && cg_previous_row(g->p.nodes, at))
        row = g->in1 - 1;
    else
        return 0;
    double value = SV_missval;
    int rc = row ? SF_vdata(1, row, &value) : 0;
    if (!rc)
        *root = (ce_node){.op = CE_CONST, .value = value};
    return rc;
}

/* A lead reads a row that replace has yet to change. Save those results
 * before any writes. For a recurrence with one lag and a separate operand,
 * only that operand can be evaluated in parallel. Restrict recurrences to
 * double: other targets can round or promote between successive rows. */
static int cg_series_input(const cg_plan *g, const cg_target *t)
{
    const ce_node *p = g->p.nodes, *root = &p[g->root];
    if (g->nby || g->p.nsum || t->kind == CG_STR)
        return -1;
    if (root->op == CE_LAG && root->a == 1)
    {
        const ce_node *at = &p[root->b];
        if (at->op == CE_ADD && p[at->a].op == CE_ROW && p[at->b].op == CE_CONST &&
            p[at->b].value >= 1)
            return g->root;
    }
    if (t->kind != CG_DOUBLE || g->filter >= 0 || root->op < CE_ADD || root->op > CE_DIV)
        return -1;
    int lag = p[root->a].op == CE_LAG && p[root->a].a == 1 ? root->a : root->b;
    if (p[lag].op != CE_LAG || p[lag].a != 1 || !cg_previous_row(p, &p[p[lag].b]))
        return -1;
    for (int k = 0; k < g->p.count; k++)
        if (k != lag && p[k].op == CE_LAG && p[k].a == 1)
            return -1;
    return lag == root->a ? root->b : root->a;
}

static int cg_prepare_series(cg_plan *g, cg_worker *workers, cg_target *t, int input)
{
    const int count = g->last_row - g->first_row + 1;
    if (count <= 0 || !(t->series = (double *)malloc((size_t)count * sizeof(double))))
        return -1;
    unsigned char need[CE_MAX_NODES] = {0};
    ce_mark_needed(&g->p, input, need, 1);
    int rc = cg_pack(g, workers, &g->p, need, 1, &input, &t->series, CE_TIME_EVAL);
    if (rc)
        return rc;
    if (input != g->root)
    {
        const ce_node *root = &g->p.nodes[g->root];
        const double missing = SV_missval;
        double prev = missing;
        if (g->first_row > 1 && (rc = SF_vdata(1, g->first_row - 1, &prev)))
            return rc;
        for (int i = 0; i < count; i++)
        {
            double a = root->a == input ? t->series[i] : prev;
            double b = root->b == input ? t->series[i] : prev;
            switch (root->op)
            {
            case CE_ADD:
                prev = ce_add(a, b, missing);
                break;
            case CE_SUB:
                prev = ce_sub(a, b, missing);
                break;
            case CE_MUL:
                prev = ce_mul(a, b, missing);
                break;
            case CE_DIV:
                prev = ce_div(a, b, missing);
                break;
            }
            t->series[i] = prev;
        }
    }
    /* The store pass only needs the old values for its change counts. */
    memset(g->pneed, 0, sizeof(g->pneed));
    g->pneed[t->old] = 1;
    return 0;
}

/* Rows are read, computed and stored 64 at a time: what 64 rows of a few
 * variables touch fits the first-level cache of every supported CPU (32 KB
 * on many x86 ones), where 256 rows of a statement with a condition need
 * more. */

/* creplace: __cr_done stays 0, and the data as they were, when the statement
 * is not for the plugin. */
ST_retcode cgenerate_replace(const char *type)
{
    static const struct { const char *name; double lo, hi; } types[] = {
        {"byte", -127, 100}, {"int", -32767, 32740}, {"long", -2147483647.0, 2147483620.0},
        {"float", 0, 0}, {"double", 0, 0}};
    cg_plan *g = NULL;
    cg_worker *workers = NULL;
    cg_target t = {0};
    long long changes = 0, to_missing = 0;
    int rc = cg_plan_build(&g, 1, 1, 0); /* parsed, nothing else */
    if (rc)
        return rc < 0 ? 0 : rc;
    const int is_str = g->p.nodes[g->root].is_str;
    t.kind = CG_STR;
    for (int k = 0; k < 5; k++)
        if (!strcmp(type, types[k].name))
        {
            t.kind = k;
            t.lo = types[k].lo;
            t.hi = types[k].hi;
        }
    if (t.kind == CG_STR)
        t.width = !strncmp(type, "str", 3) ? atoi(type + 3) : 0;
    if ((t.kind == CG_STR) != is_str || (is_str && t.width < 1) || g->p.nrand || g->q.nrand ||
        (t.old = ce_variable(&g->p, 1)) < 0)
        goto refuse;
    cg_row_bound(g);
    if ((rc = cg_fixed_copy(g)))
        goto done;
    g->first_row = g->in1;
    g->last_row = g->in2;
    g->strings = g->p.has_strings || g->q.has_strings;
    ce_mark_needed(&g->p, g->root, g->pneed, 1);
    ce_mark_needed(&g->p, t.old, g->pneed, 1);
    if (g->filter >= 0)
        ce_mark_needed(&g->q, g->filter, g->qneed, 1);
    for (int k = 0; k < g->p.nsum; k++)
        ce_mark_needed(&g->p, g->p.nodes[g->p.sums[k]].a, g->sneed, 0);
    /* replace's results to the last bit need the functions Stata calls */
    if (!ce_exact_available(&g->p, g->pneed) || !ce_exact_available(&g->p, g->sneed) ||
        !ce_exact_available(&g->q, g->qneed))
        goto refuse;
    /* Within groups, all self-references can run in observation order. */
    int dummy = 0, own = cg_self_lags(&g->p, g->pneed, !g->nby, &t.lag);
    int own_if = g->filter >= 0 ? cg_self_lags(&g->q, g->qneed, 0, &dummy) : 0;
    int own_sum = g->p.nsum ? cg_self_lags(&g->p, g->sneed, 0, &dummy) : 0;
    int series = own && !own_if ? cg_series_input(g, &t) : -1;
    if (own_sum || ((own || own_if) && g->p.nsum) || (!g->nby && own_if) ||
        (series < 0 && (own < 0 || (!g->nby && own && g->filter < 0))))
        goto refuse;
    t.self = own || own_if;
    t.self_if = own_if;
    const ce_node *root = &g->p.nodes[g->root];
    t.pure = own && t.lag > 0 && (root->op == CE_LAG || root->op == CE_SLAG) && root->a == 1 &&
             g->p.nodes[root->b].op == CE_SUB && g->p.nodes[g->p.nodes[root->b].a].op == CE_ROW &&
             g->p.nodes[g->p.nodes[root->b].b].op == CE_CONST &&
             g->p.nodes[g->p.nodes[root->b].b].value == t.lag;
    t.fits = t.kind == CG_FLOAT || t.kind == CG_DOUBLE || t.pure || series >= 0 ||
             (is_str ? ce_string_bound(&g->p, g->root) <= t.width
                     : ce_whole_within(&g->p, g->root, t.lo, t.hi));
    if (is_str && !t.fits && t.self)
        goto refuse;
    /* Refuse an out-of-range constant or the first misfit of a copy
     * before allocating workers and an undo log. Later misfits still
     * use the normal rollback path. */
    if (!is_str && !t.fits && g->filter < 0 && g->in1 <= g->in2 &&
        (root->op == CE_VAR || root->op == CE_CONST))
    {
        double v = root->value;
        if (root->op == CE_VAR && (rc = SF_vdata(root->a, g->in1, &v)))
            goto done;
        if (!cg_fits_integer(&t, v))
            goto refuse;
    }
    if (!t.self)
        cg_share_reads(g);
    cg_split_constants(&g->p, g->pneed, g->pconst);
    if (g->filter >= 0)
        cg_split_constants(&g->q, g->qneed, g->qconst);
    cg_split_condition(g);
    int useful = (g->last_row - g->first_row + 1) / CG_MIN_ROWS;
    g->workers = ctools_get_openmp_threads();
    g->workers = g->workers > useful ? useful : g->workers;
    g->workers = g->workers > CTOOLS_MAX_THREADS ? CTOOLS_MAX_THREADS : g->workers;
    g->workers = g->workers < 1 ? 1 : g->workers;
    if (g->nby && (g->p.uses_rows || g->q.uses_rows) && (rc = cg_groups(g)))
        goto done;
    t.block = CE_TILE / 4;
    t.stream.op = -1;
    if (!is_str && t.fits && !t.self && !g->p.nsum && !g->grouped)
        t.stream = creplace_stream_plan(&g->p, g->root, 1);
    /* A selection can cache the condition's reads in the tile evaluator.
     * The selected stream has room for just one source and the old value. */
    if (g->filter >= 0 && t.stream.second)
        t.stream.op = -1;
    t.source_slot = t.old_slot = -1;
    for (int i = 0; t.stream.op >= 0 && i < g->nshare; i++)
    {
        int slot = g->share[i];
        if (g->p.nodes[slot].a == t.stream.source)
            t.source_slot = slot;
        if (slot == t.old)
            t.old_slot = slot;
    }
    cg_plan_sums(g);
    g->aligned = g->fused || (g->grouped && t.self);
    /* half of what a new variable takes: the pass is shorter, and the last
     * segments of the slower cores are what the others wait for */
    g->segment = CG_SEGMENT / 2;
    if ((rc = cg_make_segments(g)))
        goto done;
    /* An unconditional stream reads and stores directly. Only the tile
     * evaluator needs scratch storage and prefilled constant slots. */
    if (t.stream.op < 0 || g->filter >= 0)
    {
        if ((rc = cg_workers_init(g, &workers)))
            goto done;
        for (int k = 0; k < g->workers; k++)
            if ((rc = cg_fill_constants(g, &workers[k])))
                goto done;
    }
    if (series >= 0)
    {
        rc = cg_prepare_series(g, workers, &t, series);
        if (rc < 0)
            goto refuse;
        if (rc)
            goto done;
    }
    else if (t.self && !g->grouped)
    {
        long long left = 0;
        if (!(t.until = (int *)calloc((size_t)g->nsegments, sizeof(int))))
            rc = 920;
        if (rc || (rc = cg_self_anchors(g, workers, &t, &left)))
            goto done;
        /* one row after another costs more here than in replace */
        if (left > (g->last_row - g->first_row + 1) / 16)
            goto refuse;
    }
    if (!is_str && !t.fits)
    {
        size_t n = (size_t)(g->last_row - g->first_row + 1);
        t.urow = (int *)malloc(n * sizeof(int));
        t.uval = (double *)malloc(n * sizeof(double));
        t.ucount = (int *)calloc((size_t)g->nsegments, sizeof(int));
        if (!t.urow || !t.uval || !t.ucount)
            goto refuse;
    }
    if (g->p.nsum && !g->fused && (rc = cg_sum_prepass(g, workers)))
        goto done;
    if (is_str && !t.fits)
    {
        t.measure = 1;
        rc = cg_replace_pass(g, workers, &t, &changes, &to_missing);
        t.measure = 0;
        t.fits = 1;
    }
    if (!rc && !t.misfit)
        rc = cg_replace_pass(g, workers, &t, &changes, &to_missing);
    if ((t.misfit || rc) && t.ucount) /* put the old values back */
    {
        int bad = 0;
#pragma omp parallel for num_threads(g->workers) schedule(dynamic, 1) reduction(max : bad)
        for (int s = 0; s < g->nsegments; s++)
        {
            const int base = g->segments[s].first - g->first_row;
            for (int k = 0; k < t.ucount[s]; k++)
                if (SF_vstore(1, t.urow[base + k], t.uval[base + k]))
                    bad = 1;
        }
        if (!rc && bad)
            rc = 459;
    }
    if (rc)
        SF_macro_save("___cr_partial", "1");
    if (!rc && !t.misfit)
    {
        char text[32];
        snprintf(text, sizeof(text), "%lld", changes);
        rc = SF_macro_save("___cr_changes", text);
        snprintf(text, sizeof(text), "%lld", to_missing);
        if (!rc)
            rc = SF_macro_save("___cr_missing", text);
        if (!rc)
            rc = SF_macro_save("___cr_done", "1");
    }
    goto done;
refuse:
    rc = 0;
done:
    ctools_release_later(t.urow); /* large: returned while Stata goes on */
    ctools_release_later(t.uval);
    free(t.ucount);
    free(t.until);
    free(t.series);
    cg_workers_free(g, workers);
    cg_plan_free(g);
    return rc;
}

ST_retcode cgenerate_main(const char *args)
{
    char op[16] = {0};
    if (args)
        sscanf(args, "%15s", op);
    /* "fault": the validation hook CTOOLS_cgenerate_fault of cgenerate.ado */
    int fault = ctools_parse_bool_option(args, "fault");
    int timed = ctools_parse_bool_option(args, "verbose");
    if (!strcmp(op, "fill"))
        return cg_run(0, fault, timed);
    if (!strcmp(op, "eval"))
        return cg_run(1, 0, timed);
    if (!strcmp(op, "store"))
        return cg_store(fault, timed);
    if (!strcmp(op, "probe"))
    {
        /* __cg_kind: num or str, or nothing when the statement is not for
         * the plugin; nothing is drawn, kept or written */
        cg_plan *g = NULL;
        int rc = cg_plan_build(&g, 1, 1, 0);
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
