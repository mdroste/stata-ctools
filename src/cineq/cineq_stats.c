/*
 * cineq_stats.c
 *
 * Every statistic of one segment, from its values in ascending order.
 *
 * Two passes, over blocks of CI_BLOCK values:
 *   1. the total weight W and total income T of each block, so that the
 *      mean m = T / W is known and each block knows the running totals at
 *      its start;
 *   2. the sums that need the mean: the Gini sum, the entropy terms of
 *      every parameter, the second and absolute central moments, the moments
 *      of the logs.
 * Percentiles and Lorenz ordinates come from a search for their targets in
 * the running totals afterwards. Blocks are fixed, whatever the number of
 * threads, and their sums are added in block order with compensation, so
 * a result is the same on any team. A segment of one block is one plain
 * pass of each kind.
 *
 * Definitions (and their sources):
 *   mean, Var, sd     summarize with aweights, as ineqdeco takes them:
 *                     Var = n/(n-1) sum f (x-m)^2, f = w/W, n observations
 *   percentiles       summarize's weighted rule (see ci_percentile)
 *   Gini              ineqdeco: (2/m) sum f py (x-m), py the midpoint rank
 *                     (2 C - w + 1)/(2 W); the constant 1/(2W) adds
 *                     sum f (x-m) = 0 and is left out
 *   GE(a)             ineqdeco: sum f ((x/m)^a - 1) / (a (a-1)), GE(0) =
 *                     sum f log(m/x), GE(1) = sum f (x/m) log(x/m); summed
 *                     as terms of one sign (ci_ge_term)
 *   A(e), Yede(e)     ineqdeco: A = 1 - Yede/m, Yede = (sum f x^(1-e))^(1/(1-e)),
 *                     exp(sum f log x) for e = 1; from the GE sums
 *   W(e)              ineqdeco: sum f x^(1-e)/(1-e), sum f log x for e = 1
 *   shares, Lorenz    pshare/lorenz (Jann): L(p) by linear interpolation of
 *                     the running income over the running weight at p W
 *   S-Gini(nu)        sgini (Van Kerm): 1 - sum_i d_i x_i / m with
 *                     d_i = (1 - F_(i-1))^nu - (1 - F_i)^nu, summed as
 *                     sum d (m - x) / m (the d add up to one); nu = 2 is the
 *                     Gini. Tied values share their d, so ties need no order
 *   quantile groups   sumdist (Jenkins): xtile's groups at the weighted
 *                     percentiles 100 l/n (a value joins the first group l
 *                     whose cut point it does not exceed), each group's share
 *                     of the total, the cumulative shares, GL = mean times
 *                     those, the group's largest value and that over the median
 */

#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "cineq_internal.h"

#define CI_BLOCK ((size_t)16384)

/* ===========================================================================
   The plan
   =========================================================================== */

static int ci_table_add(double *table, int *count, int max, double v)
{
    for (int k = 0; k < *count; k++)
        if (table[k] == v)
            return k;
    if (*count >= max)
        return -1;
    table[*count] = v;
    return (*count)++;
}

/* Sort table ascending and remap: map[old] = new */
static void ci_table_sort(double *table, int count, int *map)
{
    int order[CI_MAX_TARGETS];
    for (int k = 0; k < count; k++)
        order[k] = k;
    for (int i = 1; i < count; i++)
    {
        int v = order[i], j = i;
        while (j > 0 && table[order[j - 1]] > table[v])
        {
            order[j] = order[j - 1];
            j--;
        }
        order[j] = v;
    }
    double sorted[CI_MAX_TARGETS];
    for (int k = 0; k < count; k++)
    {
        sorted[k] = table[order[k]];
        map[order[k]] = k;
    }
    memcpy(table, sorted, (size_t)count * sizeof(*table));
}

int ci_plan_build(ci_plan *plan, const ci_stat *stats, size_t nstats, int nonpositive,
                  double missval)
{
    memset(plan, 0, sizeof(*plan));
    plan->stats = stats;
    plan->nstats = nstats;
    plan->nonpositive = nonpositive;
    plan->missval = missval;
    ci_stat *s = (ci_stat *)stats;
    for (size_t k = 0; k < nstats; k++)
    {
        s[k].ia = s[k].ib = -1;
        switch (s[k].kind)
        {
        case CI_GE:
            s[k].ia = ci_table_add(plan->alpha, &plan->nalpha, CI_MAX_ALPHA, s[k].a);
            if (s[k].ia < 0)
                return 198;
            break;
        case CI_ATK:
        case CI_EDE:
        case CI_WELF:
            s[k].ia = ci_table_add(plan->alpha, &plan->nalpha, CI_MAX_ALPHA, 1.0 - s[k].a);
            if (s[k].ia < 0)
                return 198;
            break;
        case CI_PCT:
            s[k].ia = ci_table_add(plan->pct, &plan->npct, CI_MAX_TARGETS, s[k].a);
            break;
        case CI_PRATIO:
            s[k].ia = ci_table_add(plan->pct, &plan->npct, CI_MAX_TARGETS, s[k].a);
            s[k].ib = ci_table_add(plan->pct, &plan->npct, CI_MAX_TARGETS, s[k].b);
            break;
        case CI_IQR:
            s[k].ia = ci_table_add(plan->pct, &plan->npct, CI_MAX_TARGETS, 25.0);
            s[k].ib = ci_table_add(plan->pct, &plan->npct, CI_MAX_TARGETS, 75.0);
            break;
        case CI_TOP:
            s[k].ia = ci_table_add(plan->lor, &plan->nlor, CI_MAX_TARGETS, (100.0 - s[k].a) / 100.0);
            break;
        case CI_BOTTOM:
        case CI_LORENZ:
        case CI_GLORENZ:
            s[k].ia = ci_table_add(plan->lor, &plan->nlor, CI_MAX_TARGETS, s[k].a / 100.0);
            break;
        case CI_SHARE:
        case CI_SRATIO:
            /* the end points 0 and 100 are L = 0 and L = 1 */
            if (s[k].a > 0.0 && s[k].a < 100.0)
                s[k].ia = ci_table_add(plan->lor, &plan->nlor, CI_MAX_TARGETS, s[k].a / 100.0);
            if (s[k].b > 0.0 && s[k].b < 100.0)
                s[k].ib = ci_table_add(plan->lor, &plan->nlor, CI_MAX_TARGETS, s[k].b / 100.0);
            break;
        case CI_SD:
        case CI_VAR:
        case CI_CV:
            plan->need_m2 = 1;
            break;
        case CI_HOOVER:
        case CI_RMD:
            plan->need_abs = 1;
            break;
        case CI_VLOG:
        case CI_SDLOG:
            plan->need_log = 1;
            break;
        case CI_GINI:
        case CI_WGINI:
            plan->need_gini = 1;
            break;
        case CI_SGINI:
            s[k].ia = ci_table_add(plan->nu, &plan->nnu, CI_MAX_ALPHA, s[k].a);
            if (s[k].ia < 0)
                return 198;
            break;
        case CI_QSH:
        case CI_QCUSH:
        case CI_QGL:
        case CI_QCUT:
        case CI_QREL:
        {
            /* every cut point of the n groups (and the median); looked up by
               value when the groups are formed */
            const int ng = (int)s[k].b;
            for (int l = 1; l < ng; l++)
                if (ci_table_add(plan->pct, &plan->npct, CI_MAX_TARGETS, 100.0 * l / ng) < 0)
                    return 198;
            if (s[k].kind == CI_QREL && ci_table_add(plan->pct, &plan->npct, CI_MAX_TARGETS, 50.0) < 0)
                return 198;
            plan->need_qgroups = 1;
            break;
        }
        default:
            break;
        }
        if ((s[k].kind == CI_PCT || s[k].kind == CI_PRATIO || s[k].kind == CI_IQR ||
             s[k].kind == CI_TOP || s[k].kind == CI_BOTTOM || s[k].kind == CI_LORENZ ||
             s[k].kind == CI_GLORENZ) &&
            s[k].ia < 0)
            return 198;
        if ((s[k].kind == CI_PRATIO || s[k].kind == CI_IQR) && s[k].ib < 0)
            return 198;
        if ((s[k].kind == CI_SHARE || s[k].kind == CI_SRATIO) &&
            ((s[k].a > 0.0 && s[k].a < 100.0 && s[k].ia < 0) ||
             (s[k].b > 0.0 && s[k].b < 100.0 && s[k].ib < 0)))
            return 198;
    }
    int map[CI_MAX_TARGETS];
    if (plan->npct > 1)
    {
        ci_table_sort(plan->pct, plan->npct, map);
        for (size_t k = 0; k < nstats; k++)
            if (s[k].kind == CI_PCT || s[k].kind == CI_PRATIO || s[k].kind == CI_IQR)
            {
                s[k].ia = map[s[k].ia];
                if (s[k].ib >= 0)
                    s[k].ib = map[s[k].ib];
            }
    }
    if (plan->nlor > 1)
    {
        ci_table_sort(plan->lor, plan->nlor, map);
        for (size_t k = 0; k < nstats; k++)
            switch (s[k].kind)
            {
            case CI_TOP:
            case CI_BOTTOM:
            case CI_LORENZ:
            case CI_GLORENZ:
            case CI_SHARE:
            case CI_SRATIO:
                if (s[k].ia >= 0)
                    s[k].ia = map[s[k].ia];
                if (s[k].ib >= 0)
                    s[k].ib = map[s[k].ib];
                break;
            default:
                break;
            }
    }
    plan->need_pass2 = plan->nalpha > 0 || plan->need_m2 || plan->need_abs || plan->need_log ||
                       plan->need_gini || plan->nnu > 0;
    return 0;
}

int ci_pct_find(const ci_plan *plan, double p)
{
    for (int k = 0; k < plan->npct; k++)
        if (plan->pct[k] == p)
            return k;
    return -1;
}

/* ===========================================================================
   One segment
   =========================================================================== */

typedef struct
{
    double W, T;   /* pass 1: the block's totals, plain sums in order */
    double C0, Y0; /* running totals before the block */
    double gini, m2, abs, l1, l2;
    double S[CI_MAX_ALPHA];
    double SG[CI_MAX_ALPHA]; /* S-Gini: sum d (x - m) */
} ci_block;

static void ci_pass1(const double *x, const double *w, size_t lo, size_t hi, ci_block *b)
{
    double W = 0.0, T = 0.0;
    if (w)
    {
        for (size_t i = lo; i < hi; i++)
        {
            W += w[i];
            T += w[i] * x[i];
        }
    }
    else
    {
        for (size_t i = lo; i < hi; i++)
            T += x[i];
        W = (double)(hi - lo);
    }
    b->W = W;
    b->T = T;
}

static void ci_pass2(const ci_plan *plan, const double *x, const double *w, size_t lo,
                     size_t hi, double m, double W, ci_block *b)
{
    const int nnu = plan->nnu;
    double SG[CI_MAX_ALPHA];
    for (int k = 0; k < nnu; k++)
        SG[k] = 0.0;
    const double inv_W = 1.0 / W;
    const int nalpha = plan->nalpha;
    const int need_lr = m != 0.0 && (plan->need_log || nalpha > 0);
    /* Near equality ci_ge_term uses its existing centered series; none of
     * those branches reads lr. Prove that the whole sorted block is inside
     * that range once, rather than evaluating an unused log per observation.
     * Log-dispersion statistics still require the actual logarithms. */
    int series_only = !plan->need_log && m > 0.0;
    if (series_only)
    {
        const double radius = fmax(fabs((x[lo] - m) / m), fabs((x[hi - 1] - m) / m));
        series_only = radius < 1e-4;
        for (int k = 0; k < nalpha && series_only; k++)
            series_only = fabs(plan->alpha[k]) * radius < 1e-4;
    }
    const int need_m2 = plan->need_m2 || (plan->nonpositive && m == 0.0);
    double gini = 0.0, m2 = 0.0, ab = 0.0, l1 = 0.0, l2 = 0.0;
    double S[CI_MAX_ALPHA];
    for (int k = 0; k < nalpha; k++)
        S[k] = 0.0;
    const double C0 = b->C0;
    double c = 0.0;
    for (size_t i = lo; i < hi; i++)
    {
        const double wi = w ? w[i] : 1.0;
        c += wi;
        const double dev = x[i] - m;
        if (plan->need_gini)
            /* Center ranks as well as incomes: their weighted coefficients
             * sum to zero even when the rounded mean leaves sum w*dev != 0. */
            gini += wi * (2.0 * (C0 + c) - wi - W) * dev;
        if (need_m2)
            m2 += wi * dev * dev;
        if (plan->need_abs)
            ab += wi * fabs(dev);
        if (nnu)
        {
            /* the population share above this observation */
            double r = (W - (C0 + c)) * inv_W;
            if (r < 0.0)
                r = 0.0;
            const double f = wi * inv_W;
            for (int k = 0; k < nnu; k++)
                SG[k] += ci_sgini_delta(r, f, plan->nu[k]) * dev;
        }
        if (need_lr)
        {
            const double d = dev / m, r = x[i] / m;
            const double lr = series_only ? 0.0 : ci_log_ratio(x[i], m, d);
            for (int k = 0; k < nalpha; k++)
                S[k] += wi * ci_ge_term(plan->alpha[k], d, r, lr);
            if (plan->need_log)
            {
                l1 += wi * lr;
                l2 += wi * lr * lr;
            }
        }
    }
    b->gini = gini;
    b->m2 = m2;
    b->abs = ab;
    b->l1 = l1;
    b->l2 = l2;
    for (int k = 0; k < nalpha; k++)
        b->S[k] = S[k];
    for (int k = 0; k < nnu; k++)
        b->SG[k] = SG[k];
}

/* Running income before position i (the totals of pass 1, then a plain sum
 * within the block of i); T at the end */
static double ci_income_before(const double *x, const double *w, size_t n, const ci_block *blocks,
                               double T, size_t i)
{
    if (i >= n)
        return T;
    size_t b = i / CI_BLOCK, lo = b * CI_BLOCK;
    double y = 0.0;
    for (size_t p = lo; p < i; p++)
        y += (w ? w[p] : 1.0) * x[p];
    return blocks[b].Y0 + y;
}

/* The first position whose value exceeds c */
static size_t ci_upper(const double *x, size_t n, double c)
{
    size_t lo = 0, hi = n;
    while (lo < hi)
    {
        size_t mid = lo + (hi - lo) / 2;
        if (x[mid] <= c)
            lo = mid + 1;
        else
            hi = mid;
    }
    return lo;
}

/* The end of quantile group l of ng (the groups of xtile over the cut
 * points pv): group l is [end(l - 1), end(l)) */
static size_t ci_qend(const ci_plan *plan, const double *x, size_t n, const double *pv, int l,
                      int ng)
{
    if (l <= 0)
        return 0;
    if (l >= ng)
        return n;
    int at = ci_pct_find(plan, 100.0 * l / ng);
    return at < 0 ? n : ci_upper(x, n, pv[at]);
}

/* A quantile-group statistic of the sorted values, given their percentiles
 * pv, the totals W and T and the running income */
static double ci_qgroup_value(const ci_plan *plan, const ci_stat *s, const double *x,
                              const double *w, size_t n, const ci_block *blocks, const double *pv,
                              double W, double T)
{
    const double mv = plan->missval;
    const int j = (int)s->a, ng = (int)s->b;
    const size_t lo = ci_qend(plan, x, n, pv, j - 1, ng), hi = ci_qend(plan, x, n, pv, j, ng);
    const int shares_ok = T > 0.0 && T < mv;
    switch (s->kind)
    {
    case CI_QSH:
        if (!shares_ok || hi <= lo)
            return mv;
        return (ci_income_before(x, w, n, blocks, T, hi) -
                ci_income_before(x, w, n, blocks, T, lo)) /
               T;
    case CI_QCUSH:
    case CI_QGL:
    {
        if (!shares_ok)
            return mv;
        /* as sumdist adds up the group shares: missing from an empty group on */
        for (int l = 1; l <= j; l++)
            if (ci_qend(plan, x, n, pv, l, ng) <= ci_qend(plan, x, n, pv, l - 1, ng))
                return mv;
        double L = ci_income_before(x, w, n, blocks, T, hi) / T;
        return s->kind == CI_QCUSH ? L : (T / W) * L;
    }
    case CI_QCUT:
    case CI_QREL:
    {
        if (j >= ng || hi <= lo)
            return mv;
        double q = x[hi - 1];
        if (s->kind == CI_QCUT)
            return q;
        int at = ci_pct_find(plan, 50.0);
        return at >= 0 && pv[at] != 0.0 ? q / pv[at] : mv;
    }
    default:
        return mv;
    }
}

/* The first position i of [lo, hi) whose running weight reaches P, with
 * the running weight at i and before it and the running income before it.
 * The running totals are those of pass 2: C0 + (plain sum within the
 * block). Returns hi - 1 when P lies beyond the block. */
typedef struct
{
    size_t j;
    double Cj, Cprev, Yprev;
} ci_hit;

static ci_hit ci_find(const double *x, const double *w, size_t lo, size_t hi, const ci_block *b,
                      double P)
{
    ci_hit h;
    double c = 0.0, y = 0.0;
    h.j = hi - 1;
    h.Cprev = b->C0;
    h.Yprev = b->Y0;
    h.Cj = b->C0;
    for (size_t i = lo; i < hi; i++)
    {
        const double wi = w ? w[i] : 1.0;
        const double cp = b->C0 + c, yp = b->Y0 + y;
        c += wi;
        y += wi * x[i];
        if (b->C0 + c >= P || i + 1 == hi)
        {
            h.j = i;
            h.Cprev = cp;
            h.Yprev = yp;
            h.Cj = b->C0 + c;
            return h;
        }
    }
    return h;
}

/* The block holding target P: the first whose closing running weight
 * reaches it (the last block when none does) */
static size_t ci_block_of(const ci_block *blocks, size_t nb, double P)
{
    size_t lo = 0, hi = nb - 1;
    while (lo < hi)
    {
        size_t mid = lo + (hi - lo) / 2;
        double end = blocks[mid].C0 + blocks[mid].W;
        if (end >= P)
            hi = mid;
        else
            lo = mid + 1;
    }
    return lo;
}

/*
    summarize's weighted percentile (Stata 19.5, found by probing; ineqdeco
    calls summarize with weights even when none are given). With P = W p/100
    and j the first position whose running weight C_j reaches P:
      C_j == P exactly                         -> mean of x_j and x_(j+1)
      only C_j lies within t = 1e-7 W of P     -> mean of x_j and x_(j+1)
      only C_(j-1) lies within t of P          -> mean of x_(j-1) and x_j
      otherwise                                -> x_j
    "Only": when both lie within t (more than 5 million unit weights), the
    tolerance does not apply.
*/
static double ci_percentile(const double *x, size_t n, double W, double P, const ci_hit *h)
{
    const size_t j = h->j;
    const double t = 1e-7 * W;
    if (j + 1 < n && h->Cj == P)
        return (x[j] + x[j + 1]) / 2.0;
    const int near_j = h->Cj - P < t;
    const int near_prev = P - h->Cprev < t;
    if (j + 1 < n && near_j && !near_prev)
        return (x[j] + x[j + 1]) / 2.0;
    if (j > 0 && near_prev && !near_j)
        return (x[j - 1] + x[j]) / 2.0;
    return x[j];
}

/* A rare range repair. Ordinary segments allocate no scaled columns and keep
 * their existing arithmetic. The recursive call has |x| <= 1 and w <= 1;
 * only dimensional outputs are converted back to the caller's units. */
static stata_retcode ci_segment_scaled(const ci_plan *plan, const double *x, const double *w,
                                      size_t n, double *out, ci_moments *mom, int threads)
{
    double xu = fmax(fabs(x[0]), fabs(x[n - 1])), wu = 1.0;
    if (xu == 0.0)
        xu = 1.0;
    if (w)
    {
        wu = 0.0;
        for (size_t i = 0; i < n; i++)
            if (w[i] > wu)
                wu = w[i];
    }
    double *xs = malloc(n * sizeof(*xs)), *ws = w ? malloc(n * sizeof(*ws)) : NULL;
    if (!xs || (w && !ws))
    {
        free(xs);
        free(ws);
        return STATA_ERR_MEMORY;
    }
    for (size_t i = 0; i < n; i++)
    {
        xs[i] = x[i] / xu;
        if (w)
            ws[i] = w[i] / wu;
    }
    ci_moments scaled;
    stata_retcode rc = ci_segment_stats(plan, xs, ws, n, out, &scaled, threads);
    free(xs);
    free(ws);
    if (rc != STATA_OK)
        return rc;
    for (size_t j = 0; j < plan->nstats; j++)
    {
        const ci_stat *s = &plan->stats[j];
        double v = out[j];
        if (!(v < plan->missval))
            continue;
        switch (s->kind)
        {
        case CI_SUMW:
            v *= wu;
            break;
        case CI_TOTAL:
            v = ci_product3(v, xu, wu);
            break;
        case CI_VAR:
            v = (v * xu) * xu;
            break;
        case CI_MEAN: case CI_SD: case CI_MIN: case CI_MAX: case CI_PCT:
        case CI_IQR: case CI_EDE: case CI_WGINI: case CI_GLORENZ:
        case CI_QGL: case CI_QCUT:
            v *= xu;
            break;
        case CI_LGMEAN:
            v += log(xu);
            break;
        case CI_WELF:
            if (s->a == 1.0)
                v += log(xu);
            else if (v != 0.0)
                v = copysign(exp(log(fabs(v)) + (1.0 - s->a) * log(xu)), v);
            break;
        default:
            break;
        }
        out[j] = ci_storable(v, plan->missval);
    }
    if (mom)
    {
        *mom = scaled;
        mom->xunit *= xu;
        mom->wunit *= wu;
    }
    return STATA_OK;
}

stata_retcode ci_segment_stats(const ci_plan *plan, const double *x, const double *w, size_t n,
                               double *out, ci_moments *mom, int threads)
{
    const double mv = plan->missval;
    const size_t nb = (n + CI_BLOCK - 1) / CI_BLOCK;
    ci_block local;
    ci_block *blocks = &local;
    if (nb > 1)
    {
        blocks = malloc(nb * sizeof(*blocks));
        if (!blocks)
            return STATA_ERR_MEMORY;
    }
    int team = threads > 1 && nb > 1 ? threads : 1;
    if ((size_t)team > nb)
        team = (int)nb;

    /* Pass 1 */
    #pragma omp parallel for schedule(static) num_threads(team) if (team > 1)
    for (size_t b = 0; b < nb; b++)
    {
        size_t lo = b * CI_BLOCK, hi = lo + CI_BLOCK < n ? lo + CI_BLOCK : n;
        ci_pass1(x, w, lo, hi, &blocks[b]);
    }
    ci_sum sw = {0, 0}, st = {0, 0};
    double C0 = 0.0, Y0 = 0.0;
    for (size_t b = 0; b < nb; b++)
    {
        blocks[b].C0 = C0;
        blocks[b].Y0 = Y0;
        C0 += blocks[b].W;
        Y0 += blocks[b].T;
        ci_sum_add(&sw, blocks[b].W);
        ci_sum_add(&st, blocks[b].T);
    }
    const double W = ci_sum_value(&sw), T = ci_sum_value(&st);
    if (ci_scale_needed(W, T, x[0], x[n - 1], plan->need_gini))
    {
        if (blocks != &local)
            free(blocks);
        return ci_segment_scaled(plan, x, w, n, out, mom, threads);
    }
    const double m = T / W;
    if (mom)
    {
        *mom = (ci_moments){.W = W, .T = T, .n = (double)n, .xunit = 1.0, .wunit = 1.0};
    }
    const int relative = m > 0.0 && m < mv;
    const int signed_relative = m != 0.0 && isfinite(m) && m < mv;
    const int constant = x[0] == x[n - 1];
    const int all_zero = x[0] == 0.0 && x[n - 1] == 0.0;

    /* Pass 2 */
    ci_sum gini = {0, 0}, m2 = {0, 0}, ab = {0, 0}, l1 = {0, 0}, l2 = {0, 0};
    ci_sum S[CI_MAX_ALPHA], SG[CI_MAX_ALPHA];
    memset(S, 0, sizeof(S));
    memset(SG, 0, sizeof(SG));
    if (plan->need_pass2 && (relative || plan->nonpositive))
    {
        #pragma omp parallel for schedule(static) num_threads(team) if (team > 1)
        for (size_t b = 0; b < nb; b++)
        {
            size_t lo = b * CI_BLOCK, hi = lo + CI_BLOCK < n ? lo + CI_BLOCK : n;
            ci_pass2(plan, x, w, lo, hi, m, W, &blocks[b]);
        }
        for (size_t b = 0; b < nb; b++)
        {
            ci_sum_add(&gini, blocks[b].gini);
            ci_sum_add(&m2, blocks[b].m2);
            ci_sum_add(&ab, blocks[b].abs);
            ci_sum_add(&l1, blocks[b].l1);
            ci_sum_add(&l2, blocks[b].l2);
            for (int k = 0; k < plan->nalpha; k++)
                ci_sum_add(&S[k], blocks[b].S[k]);
            for (int k = 0; k < plan->nnu; k++)
                ci_sum_add(&SG[k], blocks[b].SG[k]);
        }
    }
    else if (plan->need_m2 || plan->need_abs)
    {
        /* the spread needs the mean, not a positive one */
        for (size_t b = 0; b < nb; b++)
        {
            size_t lo = b * CI_BLOCK, hi = lo + CI_BLOCK < n ? lo + CI_BLOCK : n;
            double s2 = 0.0, s1 = 0.0;
            for (size_t i = lo; i < hi; i++)
            {
                const double wi = w ? w[i] : 1.0, dev = x[i] - m;
                s2 += wi * dev * dev;
                s1 += wi * fabs(dev);
            }
            ci_sum_add(&m2, s2);
            ci_sum_add(&ab, s1);
        }
    }

    /* Percentiles and Lorenz ordinates */
    double pv[CI_MAX_TARGETS], lv[CI_MAX_TARGETS], yv[CI_MAX_TARGETS];
    for (int k = 0; k < plan->npct; k++)
    {
        const double P = W * plan->pct[k] / 100.0;
        size_t b = ci_block_of(blocks, nb, P);
        size_t lo = b * CI_BLOCK, hi = lo + CI_BLOCK < n ? lo + CI_BLOCK : n;
        ci_hit h = ci_find(x, w, lo, hi, &blocks[b], P);
        pv[k] = ci_percentile(x, n, W, P, &h);
    }
    for (int k = 0; k < plan->nlor; k++)
    {
        const double P = plan->lor[k] * W;
        size_t b = ci_block_of(blocks, nb, P);
        size_t lo = b * CI_BLOCK, hi = lo + CI_BLOCK < n ? lo + CI_BLOCK : n;
        ci_hit h = ci_find(x, w, lo, hi, &blocks[b], P);
        /* Y(P) = Y_(j-1) + x_j (P - C_(j-1)), capped at the total */
        double Y = h.Cj >= P ? h.Yprev + x[h.j] * (P - h.Cprev) : T;
        yv[k] = Y;
        lv[k] = Y / T;
    }
    /* quantile groups, while the running totals are at hand */
    for (size_t k = 0; plan->need_qgroups && k < plan->nstats; k++)
    {
        const ci_stat *s = &plan->stats[k];
        if (s->kind >= CI_QSH && s->kind <= CI_QREL)
            out[k] = ci_storable(ci_qgroup_value(plan, s, x, w, n, blocks, pv, W, T), mv);
    }
    if (blocks != &local)
        free(blocks);

    /* What the values allow: x > 0 for logs, x >= 0 for fractional powers */
    const double xmin = x[0], xmax = x[n - 1];
    const int has_zero = xmin <= 0.0 && plan->nonpositive;
    const int has_negative = xmin < 0.0 && plan->nonpositive;
    const int shares_ok = T > 0.0 && T < mv;

    double ge[CI_MAX_ALPHA], sfr[CI_MAX_ALPHA];
    for (int k = 0; k < plan->nalpha; k++)
    {
        const double a = plan->alpha[k];
        double s = ci_sum_value(&S[k]) / W; /* sum f (r^a - 1 - a (r - 1)) */
        sfr[k] = s;
        ge[k] = s * ci_ge_scale(a);
        if (!(a == 2.0 ? signed_relative : relative) ||
            (has_negative && a != 2.0) || (has_zero && a <= 0.0))
            ge[k] = sfr[k] = mv;
        if (all_zero && a == 2.0)
            ge[k] = sfr[k] = 0.0;
        else if (constant && ge[k] < mv)
            ge[k] = sfr[k] = 0.0;
    }
    const double G = all_zero || (constant && signed_relative) ? 0.0 :
                     signed_relative ? ci_sum_value(&gini) / (m * W * W) : mv;
    double sg[CI_MAX_ALPHA];
    for (int k = 0; k < plan->nnu; k++)
        sg[k] = relative ? -ci_sum_value(&SG[k]) / m : mv;
    const double M2 = ci_sum_value(&m2) / W, MA = ci_sum_value(&ab) / W;
    if (mom)
    {
        mom->zero_sd = m == 0.0 ? sqrt(M2) : 0.0;
        mom->gini_mean = (ci_sum_value(&gini) / W) / W;
    }

    for (size_t k = 0; k < plan->nstats; k++)
    {
        const ci_stat *s = &plan->stats[k];
        double v = mv;
        switch (s->kind)
        {
        case CI_N:
            v = (double)n;
            break;
        case CI_SUMW:
            v = W;
            break;
        case CI_MEAN:
            v = m;
            break;
        case CI_TOTAL:
            v = T;
            break;
        case CI_MIN:
            v = xmin;
            break;
        case CI_MAX:
            v = xmax;
            break;
        case CI_VAR:
        case CI_SD:
            if (n > 1)
            {
                v = (double)n / (double)(n - 1) * M2;
                if (s->kind == CI_SD)
                    v = sqrt(v);
            }
            break;
        case CI_CV:
            if (relative)
                v = sqrt(M2) / m;
            break;
        case CI_HOOVER:
            if (relative)
                v = MA / (2.0 * m);
            break;
        case CI_RMD:
            if (relative)
                v = MA / m;
            break;
        case CI_PCT:
            v = pv[s->ia];
            break;
        case CI_PRATIO:
            if (pv[s->ib] != 0.0)
                v = pv[s->ia] / pv[s->ib];
            break;
        case CI_IQR:
            v = pv[s->ib] - pv[s->ia];
            break;
        case CI_GINI:
            v = G;
            break;
        case CI_WGINI:
            /* as ineqdec0: mean*(1-Gini) wherever the (signed) Gini is
               defined, a negative mean included; 0 when every value is 0 */
            if ((signed_relative || all_zero) && G < mv)
                v = m * (1.0 - G);
            break;
        case CI_GE:
            v = ge[s->ia];
            break;
        case CI_ATK:
        case CI_EDE:
        case CI_WELF:
        {
            const double a = plan->alpha[s->ia]; /* 1 - e */
            const double sv = sfr[s->ia];
            if (!relative || has_negative)
                break;
            if (has_zero && a <= 0.0)
            {
                /* a zero income: Yede = 0 for e >= 1, W = -infinity */
                if (s->kind == CI_ATK)
                    v = 1.0;
                else if (s->kind == CI_EDE)
                    v = 0.0;
                break;
            }
            if (!(sv < mv))
                break;
            /* sum f r^a = 1 + sv (a != 0); sum f log r = -GE(0) (a = 0) */
            double atk = a == 0.0 ? -expm1(-sv) : -expm1(log1p(sv) / a);
            if (s->kind == CI_ATK)
                v = atk;
            else if (s->kind == CI_EDE)
                v = a == 0.0 ? m * exp(-sv) : m * exp(log1p(sv) / a);
            else
                v = a == 0.0 ? log(m) - sv : pow(m, a) * (1.0 + sv) / a;
            break;
        }
        case CI_VLOG:
        case CI_SDLOG:
            if (relative && !has_zero)
            {
                double e1 = ci_sum_value(&l1) / W, e2 = ci_sum_value(&l2) / W;
                v = e2 - e1 * e1;
                if (v < 0.0)
                    v = 0.0;
                if (s->kind == CI_SDLOG)
                    v = sqrt(v);
            }
            break;
        case CI_LGMEAN:
            if (relative)
                v = log(m);
            break;
        case CI_TOP:
            if (shares_ok)
                v = (T - yv[s->ia]) / T;
            break;
        case CI_BOTTOM:
        case CI_LORENZ:
            if (shares_ok)
                v = lv[s->ia];
            break;
        case CI_GLORENZ:
            if (shares_ok)
                v = yv[s->ia] / W;
            break;
        case CI_SHARE:
            if (shares_ok)
            {
                double lo = s->a <= 0.0 ? 0.0 : s->a >= 100.0 ? T : yv[s->ia];
                double hi = s->b <= 0.0 ? 0.0 : s->b >= 100.0 ? T : yv[s->ib];
                v = (hi - lo) / T;
            }
            break;
        case CI_SRATIO:
            if (shares_ok)
            {
                double top = s->a <= 0.0 ? T : s->a >= 100.0 ? 0.0 : T - yv[s->ia];
                double bottom = s->b <= 0.0 ? 0.0 : s->b >= 100.0 ? T : yv[s->ib];
                if (bottom != 0.0)
                    v = top / bottom;
            }
            break;
        case CI_SGINI:
            v = sg[s->ia];
            break;
        case CI_QSH:
        case CI_QCUSH:
        case CI_QGL:
        case CI_QCUT:
        case CI_QREL:
            continue; /* set above */
        default:
            break;
        }
        out[k] = ci_storable(v, mv);
    }
    return STATA_OK;
}
