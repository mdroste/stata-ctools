/*
 * ccollapse_stats.c
 *
 * Every collapse statistic that needs no ordering of the values: mean, sum,
 * rawsum, count, percent, sd, semean, sebinomial, sepoisson, min, max,
 * first, last, firstnm and lastnm.
 *
 * Each statistic is a pass (or two) over a source column that adds row i to
 * the accumulators of group gid[i], or, when the rows are in group order
 * (one group, or data sorted by the by() variables), that sums each group's
 * rows in registers. A group's rows are visited in their order in the
 * dataset and by one thread, so the sums are the sequential sums collapse
 * forms on data sorted by the by() variables, and they do not depend on the
 * number of threads or on the path. Two ways to use the threads keep that:
 *
 *   rows in group order   the rows are cut at group boundaries and every
 *                         thread takes a run of whole groups;
 *   otherwise             every thread takes a source variable.
 *
 * The formulas are collapse's (W: sum of weights, n: nonmissing values):
 *
 *   mean        sum(w x) / W
 *   sum         sum(w x); with aweights sum(w x) n / W
 *   sd          sqrt(sum(w (x - mean)^2) / (W - 1));
 *               with aweights sqrt(sum(w (x - mean)^2) (n / W) / (n - 1))
 *   semean      sd / sqrt(N),  N = n, or W with fweights; collapse forms it
 *               that way when sd of the same variable is also asked for,
 *               and otherwise as sqrt(sum(w (x - mean)^2) / ((W - 1) N))
 *   sebinomial  sqrt(mean (1 - mean) / N), missing unless all values are 0/1
 *   sepoisson   sqrt(int(mean N + .5)) / N, missing if a value is negative
 *   percent     100 W / (W summed over all groups)
 *   count       n, or W with fweights, iweights and pweights
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "ccollapse_internal.h"
#include "ctools_cancel.h"
#include "ctools_config.h"

/* Least rows for which the rows of ordered groups are shared out */
#define CC_STATS_PARALLEL_MIN ((size_t)262144)

/* What the targets of one source ask for */
typedef struct
{
    int any;      /* the source has a target handled here */
    int moments;  /* count and any sums */
    int sum;      /* sum(w x), or sum(x) */
    int weight;   /* sum(w) */
    int rawsum;   /* unweighted sum next to a weighted one */
    int spread;   /* sum(w (x - mean)^2) */
    int binary;   /* all values 0 or 1? */
    int negative; /* any value negative? */
    int min, max;
    int last;     /* last row of each group */
    int firstnm, lastnm;
    int percent;
    int sd;       /* sd itself is a target */
} cc_needs;

/* Per-group accumulators of one source; unused ones stay NULL */
typedef struct
{
    uint32_t *n;         /* nonmissing values */
    double *sw;          /* sum of their weights (weighted only) */
    double *swx;         /* sum(w x), or sum(x) */
    double *rs;          /* sum(x) when swx is weighted */
    double *mean;
    double *b;           /* sum(w (x - mean)^2) */
    int with_sd;         /* sd is a target too: semean is formed from it */
    double *mn;          /* least value, missing values included */
    double *mx;          /* greatest nonmissing value */
    double *mxall;       /* greatest value, missing values included */
    unsigned char *flag; /* bit 0: a value other than 0/1; bit 1: a negative value */
    perm_idx_t *last;
    perm_idx_t *fnm, *lnm;
    double total;        /* W over all groups, for percent */
} cc_acc;

static void cc_acc_free(cc_acc *a)
{
    free(a->n);
    free(a->sw);
    free(a->swx);
    free(a->rs);
    free(a->mean);
    free(a->b);
    free(a->mn);
    free(a->mx);
    free(a->mxall);
    free(a->flag);
    free(a->last);
    free(a->fnm);
    free(a->lnm);
    memset(a, 0, sizeof(*a));
}

/* The streaming path handles row targets separately in cc_part_rows. */
static cc_needs cc_source_needs(const cc_job *job, size_t source, int include_rows)
{
    cc_needs need;
    memset(&need, 0, sizeof(need));
    const int weighted = job->weight != NULL;
    for (size_t t = 0; t < job->ntargets; t++)
    {
        if ((size_t)job->targets[t].source != source ||
            (!include_rows && cc_stat_is_row(job->targets[t].stat)))
            continue;
        switch (job->targets[t].stat)
        {
        case CC_STAT_MEAN:
        case CC_STAT_SUM:
            need.sum = 1;
            break;
        case CC_STAT_COUNT:
            need.moments = 1;
            need.weight = weighted && job->wtype != CC_W_AWEIGHT;
            break;
        case CC_STAT_RAWSUM:
            need.rawsum = 1;
            break;
        case CC_STAT_PERCENT:
            need.moments = need.percent = 1;
            break;
        case CC_STAT_SD:
            need.sd = 1;
            need.sum = need.spread = 1;
            break;
        case CC_STAT_SEMEAN:
            need.sum = need.spread = 1;
            break;
        case CC_STAT_SEBINOMIAL:
            need.sum = need.binary = 1;
            break;
        case CC_STAT_SEPOISSON:
            need.sum = need.negative = 1;
            break;
        case CC_STAT_MIN:
            need.min = 1;
            break;
        case CC_STAT_MAX:
            need.max = 1;
            break;
        case CC_STAT_FIRST:
            break;
        case CC_STAT_LAST:
            need.last = 1;
            break;
        case CC_STAT_FIRSTNM:
            need.firstnm = 1;
            break;
        case CC_STAT_LASTNM:
            need.lastnm = need.last = 1;
            break;
        default:
            continue; /* percentiles: ccollapse_quantile.c */
        }
        need.any = 1;
    }
    /* Weights already selected the sample. A raw sum can use the ordinary
     * unweighted loop unless a second target needs weighted totals. */
    need.weight |= weighted && (need.sum || need.percent);
    need.sum |= need.rawsum;
    need.rawsum &= need.weight;
    need.moments |= need.sum;
    return need;
}

static stata_retcode cc_acc_alloc(cc_acc *a, const cc_needs *need, size_t ngroups)
{
    size_t count = ngroups ? ngroups : 1;
    int ok = 1;
    memset(a, 0, sizeof(*a));
    if (need->moments)
    {
        ok &= (a->n = calloc(count, sizeof(*a->n))) != NULL;
        if (need->sum)
            ok &= (a->swx = calloc(count, sizeof(*a->swx))) != NULL;
        if (need->weight)
            ok &= (a->sw = calloc(count, sizeof(*a->sw))) != NULL;
        if (need->rawsum)
            ok &= (a->rs = calloc(count, sizeof(*a->rs))) != NULL;
    }
    a->with_sd = need->sd;
    if (need->spread)
    {
        ok &= (a->mean = malloc(count * sizeof(*a->mean))) != NULL;
        ok &= (a->b = calloc(count, sizeof(*a->b))) != NULL;
    }
    if (need->binary || need->negative)
        ok &= (a->flag = calloc(count, 1)) != NULL;
    if (need->min)
        ok &= (a->mn = malloc(count * sizeof(*a->mn))) != NULL;
    if (need->max)
    {
        ok &= (a->mx = malloc(count * sizeof(*a->mx))) != NULL;
        ok &= (a->mxall = malloc(count * sizeof(*a->mxall))) != NULL;
    }
    if (need->last)
        ok &= (a->last = malloc(count * sizeof(*a->last))) != NULL;
    if (need->firstnm)
        ok &= (a->fnm = malloc(count * sizeof(*a->fnm))) != NULL;
    if (need->lastnm)
        ok &= (a->lnm = malloc(count * sizeof(*a->lnm))) != NULL;
    if (!ok)
    {
        cc_acc_free(a);
        return STATA_ERR_MEMORY;
    }
    for (size_t g = 0; g < ngroups; g++)
    {
        if (a->mn)
            a->mn[g] = HUGE_VAL;
        if (a->mx)
        {
            a->mx[g] = -HUGE_VAL;
            a->mxall[g] = -HUGE_VAL;
        }
        if (a->fnm)
            a->fnm[g] = CC_NONE;
        if (a->lnm)
            a->lnm[g] = CC_NONE;
    }
    return STATA_OK;
}

/* ===========================================================================
   Passes over rows [lo, hi) of a numeric source
   =========================================================================== */

/* A skipped observation contributes zero. The weights have already been
 * checked, and Stata encodes . through .z as finite doubles. Multiplying
 * the weight by the indicator keeps its load unconditional even on rows
 * with missing x. Each group's additions stay in observation order. */
static void cc_pass_moments(const double *x, const double *w, const uint32_t *gid, size_t lo,
                            size_t hi, double missval, cc_acc *a)
{
    uint32_t *n = a->n;
    double *swx = a->swx, *sw = a->sw, *rs = a->rs;
    if (!swx)
    {
        if (!w)
            for (size_t i = lo; i < hi; i++)
                n[gid[i]] += (uint32_t)(x[i] < missval);
        else
            for (size_t i = lo; i < hi; i++)
            {
                const int good = x[i] < missval;
                n[gid[i]] += (uint32_t)good;
                sw[gid[i]] += w[i] * good;
            }
    }
    else if (!w)
        for (size_t i = lo; i < hi; i++)
        {
            const uint32_t g = gid[i];
            const double v = x[i];
            const int good = v < missval;
            n[g] += (uint32_t)good;
            swx[g] += good ? v : 0.0;
        }
    else
        for (size_t i = lo; i < hi; i++)
        {
            const uint32_t g = gid[i];
            const double v = x[i];
            const int good = v < missval;
            const double wi = w[i] * good;
            n[g] += (uint32_t)good;
            sw[g] += wi;
            swx[g] += wi * (good ? v : 0.0);
            if (rs)
                rs[g] += good ? v : 0.0;
        }
}

static void cc_pass_spread(const double *x, const double *w, const uint32_t *gid, size_t lo,
                           size_t hi, double missval, cc_acc *a)
{
    const double *mean = a->mean;
    double *b = a->b;
    if (!w)
        for (size_t i = lo; i < hi; i++)
        {
            const uint32_t g = gid[i];
            const double d = x[i] - mean[g], dd = d * d;
            b[g] += x[i] < missval ? dd : 0.0;
        }
    else
        for (size_t i = lo; i < hi; i++)
        {
            const uint32_t g = gid[i];
            const double d = x[i] - mean[g], dd = (w[i] * d) * d;
            b[g] += x[i] < missval ? dd : 0.0;
        }
}

static void cc_pass_flags(const double *x, const uint32_t *gid, size_t lo, size_t hi,
                          double missval, cc_acc *a)
{
    unsigned char *flag = a->flag;
    for (size_t i = lo; i < hi; i++)
    {
        double v = x[i];
        const int invalid = (v < missval) & (v != 0.0) & (v != 1.0);
        flag[gid[i]] |= (unsigned char)(invalid | ((v < 0.0) << 1));
    }
}

static void cc_pass_extremes(const double *x, const uint32_t *gid, size_t lo, size_t hi,
                             double missval, cc_acc *a)
{
    double *mn = a->mn, *mx = a->mx, *mxall = a->mxall;
    if (!mx)
    {
        /* missing values sort above every number, so the least value of a
         * group is a number whenever the group has one */
        for (size_t i = lo; i < hi; i++)
        {
            uint32_t g = gid[i];
            if (x[i] < mn[g])
                mn[g] = x[i];
        }
    }
    else
    {
        for (size_t i = lo; i < hi; i++)
        {
            uint32_t g = gid[i];
            double v = x[i];
            if (mn && v < mn[g])
                mn[g] = v;
            /* mxall is consulted only if the group is entirely missing. */
            const double number = v < missval ? v : -HUGE_VAL;
            if (number > mx[g])
                mx[g] = number;
            else if (mx[g] == -HUGE_VAL && v > mxall[g])
                mxall[g] = v;
        }
    }
}

static void cc_pass_rows(const stata_variable *var, const uint32_t *gid, size_t lo, size_t hi,
                         double missval, cc_acc *a)
{
    perm_idx_t *last = a->last, *fnm = a->fnm, *lnm = a->lnm;
    if (last)
    {
        for (size_t i = lo; i < hi; i++)
            last[gid[i]] = (perm_idx_t)i;
    }
    if (!fnm && !lnm)
        return;
    if (var->type == STATA_TYPE_DOUBLE)
    {
        const double *x = var->data.dbl;
        for (size_t i = lo; i < hi; i++)
        {
            if (x[i] < missval)
            {
                uint32_t g = gid[i];
                if (fnm && fnm[g] == CC_NONE)
                    fnm[g] = (perm_idx_t)i;
                if (lnm)
                    lnm[g] = (perm_idx_t)i;
            }
        }
    }
    else
    {
        char **s = var->data.str;
        for (size_t i = lo; i < hi; i++)
        {
            if (s[i] && s[i][0])
            {
                uint32_t g = gid[i];
                if (fnm && fnm[g] == CC_NONE)
                    fnm[g] = (perm_idx_t)i;
                if (lnm)
                    lnm[g] = (perm_idx_t)i;
            }
        }
    }
}

/* ===========================================================================
   Passes over groups [g0, g1) of rows in group order
   ===========================================================================

   The rows of group g are starts[g] .. starts[g + 1]. Each group's
   accumulators live in registers while its rows are read and are stored
   once at its end: the same additions in the same order as the passes
   above, without the chain of stores and reloads through n[g] and swx[g]
   that holds those to one row every 15 or so cycles. */

static void cc_seg_moments(const double *x, const double *w, const size_t *starts, size_t g0,
                           size_t g1, double missval, cc_acc *a)
{
    uint32_t *n = a->n;
    double *swx = a->swx;
    for (size_t g = g0; g < g1; g++)
    {
        const size_t lo = starts[g], hi = starts[g + 1];
        uint32_t c = 0;
        double s = 0.0, sumw = 0.0;
        if (!swx)
        {
            if (!w)
                for (size_t i = lo; i < hi; i++)
                    c += (uint32_t)(x[i] < missval);
            else
                for (size_t i = lo; i < hi; i++)
                {
                    const int good = x[i] < missval;
                    c += (uint32_t)good;
                    sumw += w[i] * good;
                }
        }
        else if (!w)
        {
            for (size_t i = lo; i < hi; i++)
            {
                const int good = x[i] < missval;
                c += (uint32_t)good;
                s += good ? x[i] : 0.0;
            }
        }
        else
        {
            double raw = 0.0;
            for (size_t i = lo; i < hi; i++)
            {
                const int good = x[i] < missval;
                const double wi = w[i] * good;
                const double v = good ? x[i] : 0.0;
                c += (uint32_t)good;
                sumw += wi;
                s += wi * v;
                raw += v;
            }
            if (a->rs)
                a->rs[g] = raw;
        }
        n[g] = c;
        if (a->sw)
            a->sw[g] = sumw;
        if (swx)
            swx[g] = s;
    }
}

static void cc_seg_spread(const double *x, const double *w, const size_t *starts, size_t g0,
                          size_t g1, double missval, cc_acc *a)
{
    for (size_t g = g0; g < g1; g++)
    {
        const double m = a->mean[g];
        double s = 0.0;
        if (!w)
        {
            for (size_t i = starts[g], hi = starts[g + 1]; i < hi; i++)
            {
                const double d = x[i] - m;
                s += x[i] < missval ? d * d : 0.0;
            }
        }
        else
        {
            for (size_t i = starts[g], hi = starts[g + 1]; i < hi; i++)
            {
                const double d = x[i] - m;
                s += x[i] < missval ? (w[i] * d) * d : 0.0;
            }
        }
        a->b[g] = s;
    }
}

static void cc_seg_flags(const double *x, const size_t *starts, size_t g0, size_t g1,
                         double missval, cc_acc *a)
{
    for (size_t g = g0; g < g1; g++)
    {
        unsigned char f = 0;
        for (size_t i = starts[g], hi = starts[g + 1]; i < hi; i++)
        {
            double v = x[i];
            const int invalid = (v < missval) & (v != 0.0) & (v != 1.0);
            f |= (unsigned char)(invalid | ((v < 0.0) << 1));
        }
        a->flag[g] = f;
    }
}

static void cc_seg_extremes(const double *x, const size_t *starts, size_t g0, size_t g1,
                            double missval, cc_acc *a)
{
    for (size_t g = g0; g < g1; g++)
    {
        const size_t lo = starts[g], hi = starts[g + 1];
        double mn = HUGE_VAL;
        if (!a->mx)
        {
            for (size_t i = lo; i < hi; i++)
                if (x[i] < mn)
                    mn = x[i];
        }
        else
        {
            double m = -HUGE_VAL, mall = -HUGE_VAL;
            for (size_t i = lo; i < hi; i++)
            {
                const double v = x[i];
                mn = v < mn ? v : mn;
                const double number = v < missval ? v : -HUGE_VAL;
                m = number > m ? number : m;
                mall = v > mall ? v : mall;
            }
            a->mx[g] = m;
            a->mxall[g] = mall;
        }
        if (a->mn)
            a->mn[g] = mn;
    }
}

/* last: the group's last row; firstnm and lastnm: its first and last row
 * with a value, searched from each end */
static void cc_seg_rows(const stata_variable *var, const size_t *starts, size_t g0, size_t g1,
                        double missval, cc_acc *a)
{
    const int numeric = var->type == STATA_TYPE_DOUBLE;
    const double *x = numeric ? var->data.dbl : NULL;
    char **s = numeric ? NULL : var->data.str;
    for (size_t g = g0; g < g1; g++)
    {
        const size_t lo = starts[g], hi = starts[g + 1];
        if (a->last)
            a->last[g] = (perm_idx_t)(hi - 1);
        if (a->fnm)
        {
            size_t i = lo;
            if (numeric)
                while (i < hi && !(x[i] < missval))
                    i++;
            else
                while (i < hi && !(s[i] && s[i][0]))
                    i++;
            a->fnm[g] = i < hi ? (perm_idx_t)i : CC_NONE;
        }
        if (a->lnm)
        {
            size_t i = hi;
            if (numeric)
                while (i > lo && !(x[i - 1] < missval))
                    i--;
            else
                while (i > lo && !(s[i - 1] && s[i - 1][0]))
                    i--;
            a->lnm[g] = i > lo ? (perm_idx_t)(i - 1) : CC_NONE;
        }
    }
}

/* ===========================================================================
   One source
   =========================================================================== */

/* The work of a source cut into nparts runs of whole groups. With gcut, the
 * rows are in group order and part p is groups gcut[p] .. gcut[p + 1];
 * otherwise part p is rows cut[p] .. cut[p + 1]. nparts == 1 is one piece. */
typedef struct
{
    const size_t *cut;  /* [nparts + 1] rows, or NULL */
    const size_t *gcut; /* [nparts + 1] groups, or NULL */
    int nparts;
} cc_parts;

static inline double cc_group_weight(const cc_acc *a, size_t g)
{
    return a->sw ? a->sw[g] : (double)a->n[g];
}

/* Accumulate everything the targets of source need */
static void cc_accumulate(const cc_job *job, size_t source, const cc_needs *need,
                          const cc_parts *parts, cc_acc *a)
{
    const stata_variable *var = &job->data->vars[job->nby + source];
    const uint32_t *gid = job->groups->gid;
    const double *w = need->weight ? job->weight : NULL;
    const double missval = SV_missval;
    const size_t ngroups = job->groups->ngroups;
    const int numeric = var->type == STATA_TYPE_DOUBLE;
    const double *x = numeric ? var->data.dbl : NULL;

    if (parts->gcut)
    {
        const size_t *starts = job->groups->starts;
        const size_t *gcut = parts->gcut;
        const int nparts = parts->nparts;
        /* a single part runs here: no nested parallel region inside the
         * caller's team of sources */
        if (nparts == 1)
        {
            if (numeric && need->moments)
                cc_seg_moments(x, w, starts, gcut[0], gcut[1], missval, a);
            if (numeric && (need->binary || need->negative))
                cc_seg_flags(x, starts, gcut[0], gcut[1], missval, a);
            if (numeric && (need->min || need->max))
                cc_seg_extremes(x, starts, gcut[0], gcut[1], missval, a);
            if (need->last || need->firstnm || need->lastnm)
                cc_seg_rows(var, starts, gcut[0], gcut[1], missval, a);
            if (numeric && need->spread)
            {
                for (size_t g = gcut[0]; g < gcut[1]; g++)
                    a->mean[g] = a->n[g] ? a->swx[g] / cc_group_weight(a, g) : 0.0;
                cc_seg_spread(x, w, starts, gcut[0], gcut[1], missval, a);
            }
        }
        else
        {
            /* the spread of a group needs only that group's mean */
            #pragma omp parallel for schedule(static, 1) num_threads(nparts)
            for (int p = 0; p < nparts; p++)
            {
                size_t g0 = gcut[p], g1 = gcut[p + 1];
                if (numeric && need->moments)
                    cc_seg_moments(x, w, starts, g0, g1, missval, a);
                if (numeric && (need->binary || need->negative))
                    cc_seg_flags(x, starts, g0, g1, missval, a);
                if (numeric && (need->min || need->max))
                    cc_seg_extremes(x, starts, g0, g1, missval, a);
                if (need->last || need->firstnm || need->lastnm)
                    cc_seg_rows(var, starts, g0, g1, missval, a);
                if (numeric && need->spread)
                {
                    for (size_t g = g0; g < g1; g++)
                        a->mean[g] = a->n[g] ? a->swx[g] / cc_group_weight(a, g) : 0.0;
                    cc_seg_spread(x, w, starts, g0, g1, missval, a);
                }
            }
        }
    }
    else
    {
        /* rows out of group order: every row in one pass, on this thread */
        const size_t lo = parts->cut[0], hi = parts->cut[parts->nparts];
        if (numeric && need->moments)
            cc_pass_moments(x, w, gid, lo, hi, missval, a);
        if (numeric && (need->binary || need->negative))
            cc_pass_flags(x, gid, lo, hi, missval, a);
        if (numeric && (need->min || need->max))
            cc_pass_extremes(x, gid, lo, hi, missval, a);
        if (need->last || need->firstnm || need->lastnm)
            cc_pass_rows(var, gid, lo, hi, missval, a);
        if (numeric && need->spread)
        {
            for (size_t g = 0; g < ngroups; g++)
                a->mean[g] = a->n[g] ? a->swx[g] / cc_group_weight(a, g) : 0.0;
            cc_pass_spread(x, w, gid, lo, hi, missval, a);
        }
    }

    if (numeric && need->percent)
    {
        double total = 0.0;
        if (w && job->groups->contiguous)
        {
            /* the weights of the rows in group order, summed as one sequence */
            for (size_t i = 0; i < job->groups->nobs; i++)
                if (x[i] < missval)
                    total += w[i];
        }
        else
        {
            for (size_t g = 0; g < ngroups; g++)
                total += cc_group_weight(a, g);
        }
        a->total = total;
    }
}

/* The value of one numeric target in group g */
static inline double cc_finish(const cc_job *job, const cc_target *target, const cc_acc *a,
                               const double *x, size_t g, double missval)
{
    const cc_wtype wtype = job->wtype;
    const perm_idx_t *first = job->groups->first;
    double n = a->n ? (double)a->n[g] : 0.0;
    double W = a->n ? cc_group_weight(a, g) : 0.0;
    /* the number of observations a standard error or a count refers to */
    double N = (wtype == CC_W_NONE || wtype == CC_W_AWEIGHT) ? n : W;

    switch (target->stat)
    {
    case CC_STAT_MEAN:
        return n > 0 ? cc_storable(a->swx[g] / W, missval) : missval;
    case CC_STAT_SUM:
        if (n == 0)
            return 0.0;
        return cc_storable(wtype == CC_W_AWEIGHT ? a->swx[g] * n / W : a->swx[g], missval);
    case CC_STAT_RAWSUM:
        if (n == 0)
            return 0.0;
        return cc_storable(a->rs ? a->rs[g] : a->swx[g], missval);
    case CC_STAT_COUNT:
        return cc_storable(N, missval);
    case CC_STAT_PERCENT:
        return cc_storable(W / a->total * 100.0, missval);
    case CC_STAT_SD:
    case CC_STAT_SEMEAN:
    {
        if (n == 0)
            return missval;
        /* aweights are scaled to sum to n */
        double ss = wtype == CC_W_AWEIGHT ? a->b[g] * (n / W) : a->b[g];
        double df = wtype == CC_W_AWEIGHT ? n - 1.0 : W - 1.0;
        if (target->stat == CC_STAT_SD)
            return cc_storable(sqrt(ss / df), missval);
        if (a->with_sd)
            return cc_storable(sqrt(ss / df) / sqrt(N), missval);
        return cc_storable(sqrt(ss / (df * N)), missval);
    }
    case CC_STAT_SEBINOMIAL:
    {
        if (n == 0 || (a->flag[g] & 1))
            return missval;
        double mean = a->swx[g] / W;
        return cc_storable(sqrt(mean * (1.0 - mean) / N), missval);
    }
    case CC_STAT_SEPOISSON:
    {
        if (n == 0 || (a->flag[g] & 2))
            return missval;
        double mean = a->swx[g] / W;
        return cc_storable(sqrt(floor(mean * N + 0.5)) / N, missval);
    }
    case CC_STAT_MIN:
        return a->mn[g];
    case CC_STAT_MAX:
        /* without a number in the group, the greatest of its missing values */
        return a->mx[g] > -HUGE_VAL ? a->mx[g] : a->mxall[g];
    case CC_STAT_FIRST:
        return x[first[g]];
    case CC_STAT_LAST:
        return x[a->last[g]];
    case CC_STAT_FIRSTNM:
        return x[a->fnm[g] != CC_NONE ? a->fnm[g] : first[g]];
    case CC_STAT_LASTNM:
        return x[a->lnm[g] != CC_NONE ? a->lnm[g] : a->last[g]];
    default:
        return missval;
    }
}

/* The row whose string group g takes for a string target */
static inline perm_idx_t cc_finish_row(const cc_job *job, const cc_target *target,
                                       const cc_acc *a, size_t g)
{
    const perm_idx_t *first = job->groups->first;
    switch (target->stat)
    {
    case CC_STAT_LAST:
        return a->last[g];
    case CC_STAT_FIRSTNM:
        return a->fnm[g] != CC_NONE ? a->fnm[g] : first[g];
    case CC_STAT_LASTNM:
        return a->lnm[g] != CC_NONE ? a->lnm[g] : a->last[g];
    default:
        return first[g];
    }
}

static stata_retcode cc_source(const cc_job *job, size_t source, const cc_parts *parts)
{
    cc_needs need = cc_source_needs(job, source, 1);
    if (!need.any)
        return STATA_OK;
    const stata_variable *var = &job->data->vars[job->nby + source];
    const size_t ngroups = job->groups->ngroups;
    const double missval = SV_missval;
    cc_acc a;
    stata_retcode rc = cc_acc_alloc(&a, &need, ngroups);
    if (rc != STATA_OK)
        return rc;

    cc_accumulate(job, source, &need, parts, &a);

    for (size_t t = 0; t < job->ntargets; t++)
    {
        const cc_target *target = &job->targets[t];
        if ((size_t)target->source != source || cc_stat_is_quantile(target->stat))
            continue;
        if (var->type == STATA_TYPE_DOUBLE)
        {
            double *out = job->values[t];
            const double *x = var->data.dbl;
            #pragma omp parallel for schedule(static) num_threads(parts->nparts) \
                if (parts->nparts > 1 && ngroups >= 65536)
            for (size_t g = 0; g < ngroups; g++)
                out[g] = cc_finish(job, target, &a, x, g, missval);
        }
        else
        {
            perm_idx_t *out = job->string_rows[t];
            for (size_t g = 0; g < ngroups; g++)
                out[g] = cc_finish_row(job, target, &a, g);
        }
    }
    cc_acc_free(&a);
    return STATA_OK;
}

/* ===========================================================================
   One source in one part (ccollapse_stream.c)
   =========================================================================== */

int cc_source_passes(const cc_stream_spec *spec, size_t source)
{
    cc_job job;
    memset(&job, 0, sizeof(job));
    job.targets = spec->targets;
    job.ntargets = spec->ntargets;
    for (size_t t = 0; t < spec->ntargets; t++)
        if ((size_t)spec->targets[t].source == source && cc_stat_is_quantile(spec->targets[t].stat))
            return CC_PASSES_PERCENTILE;
    const cc_needs need = cc_source_needs(&job, source, 0);
    return need.moments + need.spread + (need.binary || need.negative) + (need.min || need.max);
}

/* A part's rows, piece by piece: the places [lo, hi) of its rows in chunk c */
#define CC_EACH_PIECE(view, part, c, lo, hi)                                                      \
    for (size_t c = 0, lo, hi; c < (view)->nchunks &&                                             \
                               (lo = c * (view)->chunk +                                          \
                                     (view)->off[c * ((view)->np + 1) + (part)],                  \
                               hi = c * (view)->chunk +                                           \
                                    (view)->off[c * ((view)->np + 1) + (part) + 1], 1);           \
         c++)

/*
    The accumulators of a part that is one group, in registers.

    Missing values are skipped without a branch, which random missing values
    would make unpredictable: a skipped row adds 0.0. That is exact, as a
    running sum that starts at +0 is never -0 (x - x and 0 + -0 are +0).
*/
static void cc_one_moments(const cc_parts_view *view, size_t part, const double *x, const double *w,
                           double missval, cc_acc *a)
{
    uint32_t n = 0;
    double s = 0.0, sumw = 0.0, raw = 0.0;
    if (!w)
        CC_EACH_PIECE(view, part, c, lo, hi)
            for (size_t i = lo; i < hi; i++)
            {
                const double v = x[i];
                const int good = v < missval;
                n += (uint32_t)good;
                s += good ? v : 0.0;
            }
    else
        CC_EACH_PIECE(view, part, c, lo, hi)
            for (size_t i = lo; i < hi; i++)
            {
                const double v = x[i], wv = w[i] * v;
                const int good = v < missval;
                n += (uint32_t)good;
                sumw += good ? w[i] : 0.0;
                s += good ? wv : 0.0;
                raw += good ? v : 0.0;
            }
    a->n[0] = n;
    a->swx[0] = s;
    if (a->sw)
        a->sw[0] = sumw;
    if (a->rs)
        a->rs[0] = raw;
}

static void cc_one_spread(const cc_parts_view *view, size_t part, const double *x, const double *w,
                          double missval, cc_acc *a)
{
    const double m = a->mean[0];
    double b = 0.0;
    if (!w)
        CC_EACH_PIECE(view, part, c, lo, hi)
            for (size_t i = lo; i < hi; i++)
            {
                const double d = x[i] - m, dd = d * d;
                b += x[i] < missval ? dd : 0.0;
            }
    else
        CC_EACH_PIECE(view, part, c, lo, hi)
            for (size_t i = lo; i < hi; i++)
            {
                const double d = x[i] - m, dd = (w[i] * d) * d;
                b += x[i] < missval ? dd : 0.0;
            }
    a->b[0] = b;
}

static void cc_one_extremes(const cc_parts_view *view, size_t part, const double *x,
                            double missval, cc_acc *a)
{
    double mn = HUGE_VAL, mx = -HUGE_VAL, mxall = -HUGE_VAL;
    if (!a->mx)
        CC_EACH_PIECE(view, part, c, lo, hi)
            for (size_t i = lo; i < hi; i++)
                mn = x[i] < mn ? x[i] : mn;
    else
        CC_EACH_PIECE(view, part, c, lo, hi)
            for (size_t i = lo; i < hi; i++)
            {
                const double v = x[i];
                mn = v < mn ? v : mn;
                const double number = v < missval ? v : -HUGE_VAL;
                mx = number > mx ? number : mx;
                mxall = v > mxall ? v : mxall;
            }
    if (a->mn)
        a->mn[0] = mn;
    if (a->mx)
    {
        a->mx[0] = mx;
        a->mxall[0] = mxall;
    }
}

stata_retcode cc_part_source(const cc_stream_spec *spec, const cc_parts_view *view, size_t part,
                             size_t source, size_t groups, size_t at, const uint32_t *to,
                             double *const *values)
{
    cc_groups local;
    memset(&local, 0, sizeof(local));
    local.ngroups = groups;
    cc_job job;
    memset(&job, 0, sizeof(job));
    job.weight = view->w;
    job.wtype = spec->wtype;
    job.groups = &local;
    job.targets = spec->targets;
    job.ntargets = spec->ntargets;
    const cc_needs need = cc_source_needs(&job, source, 0);
    if (!need.any)
        return STATA_OK;
    const double missval = SV_missval;
    const double *x = view->val[source], *w = need.weight ? view->w : NULL;
    const uint32_t *code = view->code;
    cc_acc a;
    stata_retcode rc = cc_acc_alloc(&a, &need, groups);
    if (rc != STATA_OK)
        return rc;
    const int single = groups == 1 && (!need.moments || need.sum);
    if (single)
    {
        if (need.moments)
            cc_one_moments(view, part, x, w, missval, &a);
        if (need.min || need.max)
            cc_one_extremes(view, part, x, missval, &a);
    }
    CC_EACH_PIECE(view, part, c, lo, hi)
    {
        if (lo == hi)
            continue;
        if (need.moments && !single)
            cc_pass_moments(x, w, code, lo, hi, missval, &a);
        if (need.binary || need.negative)
            cc_pass_flags(x, code, lo, hi, missval, &a);
        if ((need.min || need.max) && !single)
            cc_pass_extremes(x, code, lo, hi, missval, &a);
    }
    if (need.spread)
    {
        for (size_t g = 0; g < groups; g++)
            a.mean[g] = a.n[g] ? a.swx[g] / cc_group_weight(&a, g) : 0.0;
        if (single)
            cc_one_spread(view, part, x, w, missval, &a);
        else
            CC_EACH_PIECE(view, part, c, lo, hi)
                cc_pass_spread(x, w, code, lo, hi, missval, &a);
    }
    for (size_t t = 0; t < spec->ntargets; t++)
    {
        const cc_target *target = &spec->targets[t];
        if ((size_t)target->source != source || cc_stat_is_quantile(target->stat) ||
            cc_stat_is_row(target->stat))
            continue;
        double *out = to ? values[t] : values[t] + at;
        const int percent = target->stat == CC_STAT_PERCENT;
        for (size_t g = 0; g < groups; g++)
        {
            const size_t place = to ? to[g] : g;
            if (place != CC_NONE)
                out[place] =
                    percent ? cc_group_weight(&a, g) : cc_finish(&job, target, &a, x, g, missval);
        }
    }
    cc_acc_free(&a);
    return STATA_OK;
}

void cc_finish_percent(const cc_stream_spec *spec, double *const *values, size_t ngroups)
{
    const double missval = SV_missval;
    for (size_t t = 0; t < spec->ntargets; t++)
    {
        if (spec->targets[t].stat != CC_STAT_PERCENT)
            continue;
        double total = 0.0, *v = values[t];
        for (size_t g = 0; g < ngroups; g++)
            total += v[g];
        for (size_t g = 0; g < ngroups; g++)
            v[g] = cc_storable(v[g] / total * 100.0, missval);
    }
}

stata_retcode cc_compute_source(const cc_job *job, size_t source)
{
    const cc_groups *groups = job->groups;
    size_t whole[2] = {0, groups->nobs}, all_groups[2] = {0, groups->ngroups};
    const int in_order = groups->contiguous && groups->starts;
    cc_parts one = {in_order ? NULL : whole, in_order ? all_groups : NULL, 1};
    return cc_source(job, source, &one);
}

stata_retcode cc_compute_stats(const cc_job *job)
{
    const cc_groups *groups = job->groups;
    const size_t nobs = groups->nobs, ngroups = groups->ngroups;
    int threads = job->threads > 0 ? job->threads : 1;
    stata_retcode rc = STATA_OK;

    /* Rows in group order are visited group by group (groups->gid may be
     * NULL); otherwise row by row through gid */
    const int in_order = groups->contiguous && groups->starts;
    size_t whole[2] = {0, nobs}, all_groups[2] = {0, ngroups};
    cc_parts one = {in_order ? NULL : whole, in_order ? all_groups : NULL, 1};

    /* A single ordered source cannot be shared across columns. Sharing
     * runs of groups at 200K rows cuts the sd pass from 0.23 to 0.08 ms
     * (benchmarks/ccollapse.do, sd). */
    const size_t min_rows = job->nsources == 1 ? CC_STATS_PARALLEL_MIN / 2 : CC_STATS_PARALLEL_MIN;
    if (in_order && ngroups > 1 && threads > 1 && nobs >= min_rows)
    {
        size_t *cut = malloc(((size_t)threads + 1) * sizeof(*cut));
        if (!cut)
            return STATA_ERR_MEMORY;
        const size_t *starts = groups->starts;
        int nparts = 0;
        cut[0] = 0;
        for (int t = 1; t < threads; t++)
        {
            /* the group that holds row nobs t / threads */
            size_t row = nobs * (size_t)t / (size_t)threads;
            size_t lo = 0, hi = ngroups;
            while (hi - lo > 1)
            {
                size_t mid = lo + (hi - lo) / 2;
                if (starts[mid] <= row)
                    lo = mid;
                else
                    hi = mid;
            }
            if (lo > cut[nparts])
                cut[++nparts] = lo;
        }
        cut[++nparts] = ngroups;
        cc_parts parts = {NULL, cut, nparts};
        for (size_t s = 0; s < job->nsources && rc == STATA_OK; s++)
        {
            if (ctools_cancel_requested())
                rc = STATA_ERR_CANCELLED;
            else
                rc = cc_source(job, s, &parts);
        }
        free(cut);
        return rc;
    }

    /* Otherwise every thread takes a source */
    int team = (size_t)threads < job->nsources ? threads : (int)job->nsources;
    if (team <= 1 || nobs < CC_STATS_PARALLEL_MIN / 4)
    {
        for (size_t s = 0; s < job->nsources && rc == STATA_OK; s++)
        {
            if (ctools_cancel_requested())
                rc = STATA_ERR_CANCELLED;
            else
                rc = cc_source(job, s, &one);
        }
        return rc;
    }
    int failure = STATA_OK;
    #pragma omp parallel for schedule(dynamic, 1) num_threads(team)
    for (size_t s = 0; s < job->nsources; s++)
    {
        int seen;
        #pragma omp atomic read
        seen = failure;
        if (seen != STATA_OK)
            continue;
        stata_retcode src_rc =
            ctools_cancel_requested() ? STATA_ERR_CANCELLED : cc_source(job, s, &one);
        if (src_rc != STATA_OK)
        {
            #pragma omp atomic write
            failure = (int)src_rc;
        }
    }
    return (stata_retcode)failure;
}
