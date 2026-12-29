/*
    ctsfill_plan.c
    Where tsfill adds observations, and the layout of the filled dataset

    tsfill (tsfill.ado 6.2.1) computes, for each observation in (panel, time)
    order, timedif = time[_n+1] - time within the panel (0 for the panel's
    last observation) and numreps = timedif/delta, then adds numreps - 1
    observations after each one with numreps > 1, at times
    base + delta*(numreps - j), j = 1 .. numreps-1, where base is the
    observation's own time. With full, the last observation of a panel uses
    timedif = (max - time) + delta, and the first adds the lead-in: its timedif
    becomes timedif + (time - min) and base becomes min, after which tsfill
    swaps the original observation back to its own time and gives min to the
    added observation that held it. ctsfill computes the same values with the
    same double arithmetic, in the same order of operations.

    The plan takes the fast route only when every numreps is an integer, every
    added time fits the time variable's storage type, the times of each panel
    come out strictly increasing and, with full, each first observation
    finds exactly one added time equal to its own. Anything else (times off
    the delta grid, a delta that is not positive) is CTSF_FALLBACK: the ado
    runs tsfill itself, whose expand of fractional counts and float roundings
    are not worth reproducing.

    Work is split at panel and worker boundaries: one parallel pass finds the
    panels, checks for repeated and missing times and takes min and max; a
    second counts each panel's added rows; a prefix sum places every panel in
    the output; a third writes the layout.
*/
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "stplugin.h"
#include "ctools_types.h"
#include "ctools_config.h"
#include "ctools_release.h"
#include "ctsfill_internal.h"

#define CTSF_PARALLEL_MIN 100000

typedef struct
{
    const double *panel, *time;
    const perm_idx_t *order;
    size_t n;
    double delta, tmin, tmax;
    int full, ttype;
} ctsf_ctx;

/* group flags */
#define CTSF_BAD 1
#define CTSF_HUGE 2

void ctsf_plan_init(ctsf_plan *plan)
{
    memset(plan, 0, sizeof(*plan));
}

void ctsf_plan_free(ctsf_plan *plan)
{
    free(plan->src);
    free(plan->fill_time);
    free(plan->fill_panel);
    ctsf_plan_init(plan);
}

void ctsf_plan_release(ctsf_plan *plan)
{
    ctools_release_later(plan->src);
    ctools_release_later(plan->fill_time);
    ctools_release_later(plan->fill_panel);
    plan->src = NULL;
    plan->fill_time = plan->fill_panel = NULL;
    ctsf_plan_free(plan);
}

static inline size_t ctsf_row(const ctsf_ctx *c, size_t s)
{
    return c->order ? (size_t)c->order[s] : s;
}

/* Whether the time variable's storage type holds v exactly. Integer types
 * stop short of their missing codes, as Stata's do. */
static int ctsf_fits(double v, int type)
{
    switch (type)
    {
    case CTSF_TYPE_BYTE:
        return v == floor(v) && v >= -127 && v <= 100;
    case CTSF_TYPE_INT:
        return v == floor(v) && v >= -32767 && v <= 32740;
    case CTSF_TYPE_LONG:
        return v == floor(v) && v >= -2147483647.0 && v <= 2147483620.0;
    case CTSF_TYPE_FLOAT:
        return fabs(v) <= 1.70141173319e38 && (double)(float)v == v;
    case CTSF_TYPE_DOUBLE:
        return v < SV_missval && v > -SV_missval;
    default:
        return 0;
    }
}

/* base + delta*k as Stata evaluates it: the product rounded first. The
 * volatile keeps a compiler from fusing the two into one rounding. */
static double ctsf_step(double base, double delta, size_t k)
{
    volatile double product = delta * (double)k;
    return base + product;
}

/* Part of one panel, positions [b, e). Without ft only count added rows.
 * Otherwise write added rows from fill0 and, if requested, the layout from out0. Sets
 * CTSF_BAD or CTSF_HUGE in *flag and returns 0 when the panel cannot take
 * the fast route. */
static size_t ctsf_group(const ctsf_ctx *c, size_t b, size_t e, uint32_t *src, double *ft,
                         double *fp, size_t out0, size_t fill0, int *flag)
{
    const double mv = SV_missval;
    size_t fills = 0, o = out0, f = fill0;
    double last = -INFINITY;
    const double pv = c->panel ? c->panel[ctsf_row(c, b)] : 0;
    const int first = !b || (c->panel && c->panel[ctsf_row(c, b - 1)] != pv);
    const int more = e < c->n && (!c->panel || c->panel[ctsf_row(c, e)] == pv);
#define CTSF_EMIT_ORIG(row, t)                                                                     \
    do                                                                                             \
    {                                                                                              \
        if ((t) < mv)                                                                              \
        {                                                                                          \
            if (!((t) > last))                                                                     \
                goto bad;                                                                          \
            last = (t);                                                                            \
        }                                                                                          \
        if (src) src[o++] = (uint32_t)(row);                                                       \
    } while (0)
#define CTSF_EMIT_FILL(v)                                                                          \
    do                                                                                             \
    {                                                                                              \
        if (!ctsf_fits((v), c->ttype) || !((v) > last))                                            \
            goto bad;                                                                              \
        last = (v);                                                                                \
        ft[f] = (v);                                                                               \
        if (fp)                                                                                    \
            fp[f] = pv;                                                                            \
        if (src) src[o++] = CTSF_FILL_BIT | (uint32_t)f;                                           \
        f++;                                                                                       \
    } while (0)

    for (size_t s = b; s < e; s++)
    {
        const size_t r = ctsf_row(c, s);
        const double t = c->time[r];
        double td, base = t;
        if (s + 1 < e || more)
        {
            const double tn = c->time[ctsf_row(c, s + 1)];
            td = (t < mv && tn < mv) ? tn - t : mv;
        }
        else
            td = c->full ? (c->tmax - t) + c->delta : 0.0;
        const int lead = c->full && first && s == b;
        if (lead)
        {
            /* tsfill's timedif + timevar - r(min): Stata evaluates a + b - c
             * as a + (b - c) (and a - b + c as (a - b) + c, the line above),
             * which differs once the sum rounds, near 2^53 */
            td = td + (t - c->tmin);
            base = c->tmin;
        }
        /* Stata's arithmetic gives missing for a missing operand or a result
         * beyond the double range; tsfill then sets numreps to 0. */
        double nr = (td < mv && td > -mv) ? td / c->delta : 0.0;
        if (!(nr < mv && nr > -mv))
            nr = 0.0;
        if (nr != floor(nr))
        {
            *flag |= CTSF_BAD;
            return 0;
        }
        size_t k = 0;
        if (nr > 1)
        {
            if (nr - 1 > (double)CTSF_MAX_OBS)
            {
                *flag |= CTSF_HUGE;
                return 0;
            }
            k = (size_t)(nr - 1);
        }
        fills += k;
        if (fills > CTSF_MAX_OBS)
        {
            *flag |= CTSF_HUGE;
            return 0;
        }
        if (lead && base != t)
        {
            /* tsfill's swap: the added row at the original time goes to min,
             * the original takes its own time back. Exactly one added time
             * must equal the original's, or the rows written would not be
             * the k counted. */
            size_t matched = 0;
            for (size_t j = 1; j <= k; j++)
                matched += ctsf_step(base, c->delta, j) == t;
            if (matched != 1)
                goto bad;
            if (!ft)
                continue;
            CTSF_EMIT_FILL(base);
            for (size_t j = 1; j <= k; j++)
            {
                double v = ctsf_step(base, c->delta, j);
                if (v == t)
                    CTSF_EMIT_ORIG(r, t);
                else
                    CTSF_EMIT_FILL(v);
            }
        }
        else if (!ft)
            continue;
        else
        {
            CTSF_EMIT_ORIG(r, t);
            for (size_t j = 1; j <= k; j++)
            {
                double v = ctsf_step(base, c->delta, j);
                CTSF_EMIT_FILL(v);
            }
        }
    }
#undef CTSF_EMIT_ORIG
#undef CTSF_EMIT_FILL
    /* The left piece owns the gap across the cut, including the check
     * that rounding never reaches the first observation of the right. */
    if (ft && more && !(last < c->time[ctsf_row(c, e)]))
        goto bad;
    return fills;
bad:
    *flag |= CTSF_BAD;
    return 0;
}

static int ctsf_threads(size_t n)
{
    int threads = ctools_get_max_threads();
    if (threads < 1 || n < CTSF_PARALLEL_MIN)
        threads = 1;
    if (threads > 256)
        threads = 256;
    return threads;
}

/* Contiguous share of [0, n) for one worker of a team. */
static void ctsf_share(size_t n, size_t team, size_t tid, size_t *start, size_t *end)
{
    size_t base = n / team, extra = n % team;
    *start = tid * base + (tid < extra ? tid : extra);
    *end = *start + base + (tid < extra);
}

typedef struct
{
    size_t starts;
    int missing, repeated;
    double tmin, tmax;
} ctsf_chunk;

int ctsf_plan_build(const ctsf_input *in, int want_src, ctsf_plan *plan)
{
    ctsf_plan_init(plan);
    const size_t n = in->nobs;
    plan->in_order = in->order == NULL;
    if (n == 0)
        return 0;
    if (!(in->delta > 0) || !(in->delta < SV_missval))
    {
        plan->status = CTSF_FALLBACK;
        return 0;
    }
    ctsf_ctx c = {in->panel, in->time, in->order, n, in->delta, 0, 0, in->full, in->time_type};
    const double mv = SV_missval;

    /* Pass 1: panels, repeated and missing times, min and max */
    const int threads = ctsf_threads(n);
    ctsf_chunk chunk[256];
    /* The shares are fixed by part, not by the team OpenMP provides, so
     * that the second pass splits the positions the same way. */
#pragma omp parallel for schedule(static, 1) num_threads(threads) if (threads > 1)
    for (int part = 0; part < threads; part++)
    {
        size_t start, end;
        ctsf_share(n, (size_t)threads, (size_t)part, &start, &end);
        ctsf_chunk ch = {0, 0, 0, INFINITY, -INFINITY};
        double prev_t = start ? c.time[ctsf_row(&c, start - 1)] : 0;
        double prev_p = start && c.panel ? c.panel[ctsf_row(&c, start - 1)] : 0;
        for (size_t s = start; s < end; s++)
        {
            const size_t r = ctsf_row(&c, s);
            const double t = c.time[r];
            const double p = c.panel ? c.panel[r] : 0;
            const int new_panel = s == 0 || (c.panel && p != prev_p);
            ch.starts += new_panel;
            if (t < mv)
            {
                if (!new_panel && t == prev_t)
                    ch.repeated = 1;
                if (t < ch.tmin)
                    ch.tmin = t;
                if (t > ch.tmax)
                    ch.tmax = t;
            }
            else
                ch.missing = 1;
            prev_t = t;
            prev_p = p;
        }
        chunk[part] = ch;
    }
    size_t ng = 0;
    int missing = 0, repeated = 0;
    double tmin = INFINITY, tmax = -INFINITY;
    for (int k = 0; k < threads; k++)
    {
        ng += chunk[k].starts;
        missing |= chunk[k].missing;
        repeated |= chunk[k].repeated;
        if (chunk[k].tmin < tmin)
            tmin = chunk[k].tmin;
        if (chunk[k].tmax > tmax)
            tmax = chunk[k].tmax;
    }
    plan->ngroups = ng;
    /* A long series may be the whole dataset. Let every worker own a
     * piece, without counting cuts as panels or applying full at a cut.
     * At 1M rows of benchmarks/profiles.do tsfill_ts, finding the gaps
     * took 1.0 ms across workers vs 3.9 ms with one piece. */
    for (int part = 1; part < threads; part++)
    {
        size_t start, end;
        ctsf_share(n, (size_t)threads, (size_t)part, &start, &end);
        if (!c.panel || c.panel[ctsf_row(&c, start - 1)] == c.panel[ctsf_row(&c, start)])
        {
            chunk[part].starts++;
            ng++;
        }
    }
    /* tsfill checks full's missing times before repeated times */
    if (in->full && missing)
    {
        plan->status = CTSF_ERR_FULL_MISSING;
        return 0;
    }
    if (repeated)
    {
        plan->status = CTSF_ERR_REPEATED;
        return 0;
    }
    c.tmin = tmin;
    c.tmax = tmax;

    size_t *starts = (size_t *)malloc((ng + 1) * sizeof(size_t));
    size_t *fill_off = (size_t *)malloc((ng + 1) * sizeof(size_t));
    if (!starts || !fill_off)
    {
        free(starts);
        free(fill_off);
        plan->status = CTSF_NO_MEMORY;
        return STATA_ERR_MEMORY;
    }
    /* Panel boundaries: each worker writes the starts of its share */
    {
        size_t offset[257];
        offset[0] = 0;
        for (int k = 0; k < threads; k++)
            offset[k + 1] = offset[k] + chunk[k].starts;
#pragma omp parallel for schedule(static, 1) num_threads(threads) if (threads > 1)
        for (int part = 0; part < threads; part++)
        {
            size_t start, end;
            ctsf_share(n, (size_t)threads, (size_t)part, &start, &end);
            size_t w = offset[part];
            double prev_p = start && c.panel ? c.panel[ctsf_row(&c, start - 1)] : 0;
            for (size_t s = start; s < end; s++)
            {
                const double p = c.panel ? c.panel[ctsf_row(&c, s)] : 0;
                if (s == start || (c.panel && p != prev_p))
                    starts[w++] = s;
                prev_p = p;
            }
        }
        starts[ng] = n;
    }

    /* Pass 2: added rows per panel */
    int flag = 0;
    const int batch = ng >= 64 * (size_t)threads ? 64 : 1;
    (void)batch;
#pragma omp parallel for schedule(dynamic, batch) reduction(| : flag) num_threads(threads) if (threads > 1)
    for (size_t g = 0; g < ng; g++)
    {
        int gflag = 0;
        fill_off[g] = ctsf_group(&c, starts[g], starts[g + 1], NULL, NULL, NULL, 0, 0, &gflag);
        flag |= gflag;
    }
    size_t nadd = 0;
    if (!flag)
    {
        for (size_t g = 0; g < ng; g++)
        {
            size_t k = fill_off[g];
            fill_off[g] = nadd;
            nadd += k;
            if (nadd > CTSF_MAX_OBS)
            {
                flag |= CTSF_HUGE;
                break;
            }
        }
        fill_off[ng] = nadd;
    }
    if (!flag && nadd > CTSF_MAX_OBS - n)
        flag |= CTSF_HUGE;
    if (flag)
    {
        free(starts);
        free(fill_off);
        plan->status = (flag & CTSF_HUGE) ? CTSF_TOO_MANY : CTSF_FALLBACK;
        if (flag & CTSF_HUGE)
            plan->nadd = nadd;
        return 0;
    }
    plan->nadd = nadd;
    plan->nout = n + nadd;

    /* Pass 3: the layout. Added rows are needed by both routes; src only by
     * the staged one. */
    if (nadd > 0)
    {
        plan->fill_time = (double *)malloc(nadd * sizeof(double));
        plan->fill_panel = c.panel ? (double *)malloc(nadd * sizeof(double)) : NULL;
        uint32_t *src = want_src ? (uint32_t *)malloc(plan->nout * sizeof(uint32_t)) : NULL;
        if (!plan->fill_time || (c.panel && !plan->fill_panel) || (want_src && !src))
        {
            free(src);
            free(starts);
            free(fill_off);
            ctsf_plan_free(plan);
            plan->status = CTSF_NO_MEMORY;
            return STATA_ERR_MEMORY;
        }
        flag = 0;
#pragma omp parallel for schedule(dynamic, batch) reduction(| : flag) num_threads(threads) if (threads > 1)
        for (size_t g = 0; g < ng; g++)
        {
            int gflag = 0;
            ctsf_group(&c, starts[g], starts[g + 1], src, plan->fill_time, plan->fill_panel,
                       starts[g] + fill_off[g], fill_off[g], &gflag);
            flag |= gflag;
        }
        if (flag)
        {
            free(src);
            free(starts);
            free(fill_off);
            ctsf_plan_free(plan);
            plan->status = CTSF_FALLBACK;
            return 0;
        }
        plan->src = src;
    }
    free(starts);
    free(fill_off);
    plan->status = CTSF_OK;
    return 0;
}
