/*
 * cineq_boot.c
 *
 * Bootstrap standard errors and confidence intervals, each by() group
 * resampled on its own.
 *
 * A replication draws, within each stratum, as many units as the stratum
 * has, with replacement: observations, or clusters with all their
 * observations. A unit drawn c times enters with weight c w (c alone for
 * frequency weights, whose expanded observations are the units: c is then
 * multinomial over the expanded observations). The values stay in the
 * order the point estimates sorted them, so a replication needs no sort:
 * it is a pass of weighted sums over the group, and a second pass of
 * running sums for the order statistics (Gini, percentiles, shares).
 *
 * The log and the powers of x / m (m the point-estimate mean) are taken
 * once per group; a replication with mean m_b rescales them by m / m_b.
 *
 * Random numbers: xoshiro256** streams seeded from (seed, group,
 * replication, block). Without strata or clusters the n draws of a
 * replication are split among blocks of the group by conditional binomial
 * draws, and each block draws its own (in parallel for a large group);
 * otherwise one stream per replication draws everything. The streams do
 * not depend on the number of threads, nor does any sum (blocks are fixed
 * and added in order), so results are reproducible with seed() on any
 * team. They are not Stata's bootstrap's draws.
 */

#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "cineq_boot.h"
#include "ctools_cancel.h"
#include "ctools_rng.h"

#define CI_BB ((size_t)16384)          /* positions per block */
#define CI_BOOT_BIG ((size_t)262144)    /* a group this large runs each replication with the team */

/* ===========================================================================
   Random numbers
   =========================================================================== */

static inline void ci_rng_for(ctools_rng *rng, uint64_t seed, size_t g, size_t r, size_t b)
{
    uint64_t h = seed;
    h ^= UINT64_C(0x9E3779B97F4A7C15) * (uint64_t)(g + 1);
    h = (h << 23) | (h >> 41);
    h ^= UINT64_C(0xC2B2AE3D27D4EB4F) * (uint64_t)(r + 1);
    h = (h << 29) | (h >> 35);
    h ^= UINT64_C(0x165667B19E3779F9) * (uint64_t)(b + 1);
    ctools_rng_seed(rng, h);
}

/* Uniform on [0, n), n < 2^32: Lemire's multiply-shift, without bias */
static inline uint32_t ci_rand_below(ctools_rng *rng, uint32_t n)
{
    uint64_t m = (ctools_rng_next(rng) >> 32) * (uint64_t)n;
    uint32_t l = (uint32_t)m;
    if (l < n)
    {
        uint32_t t = (uint32_t)(-n) % n;
        while (l < t)
        {
            m = (ctools_rng_next(rng) >> 32) * (uint64_t)n;
            l = (uint32_t)m;
        }
    }
    return (uint32_t)(m >> 32);
}

/* ===========================================================================
   One group
   =========================================================================== */

typedef struct
{
    /* the group */
    size_t g, n, lo;
    const double *x, *w;   /* sorted, n values */
    double m0;
    /* precomputed: lr = log(x/m0) when any log is needed, pw[k] = (x/m0)^alpha_k
     * for the parameters other than 0, 1, 2, -1, 0.5 */
    double *lr;
    double *pw[CI_MAX_ALPHA];
    int need_lr;
    /* units */
    const uint32_t *cluster; /* local cluster of each position, or NULL */
    size_t nunits;           /* positions, or clusters */
    /* strata: units listed by stratum */
    size_t nstrata;
    uint32_t *slist;         /* [nunits] units grouped by stratum */
    size_t *sstart;          /* [nstrata + 1] */
    /* frequency weights of the units (positions) for the multinomial */
    int fweights;
    double *bmass;           /* [nb] sum of fw per block, without strata */
    /* subgroups */
    const uint32_t *sub;     /* local subgroup of each position, or NULL */
    size_t K;
    const uint32_t *fpos;    /* [n] fine order -> position within the group */
    const size_t *fstart;    /* [K + 1] fine segment bounds, relative to the group */
} ci_bgroup;

/* The sums of one block of a replication */
typedef struct
{
    double W, T, nb, L1, L2, M2, R1, gini;
    int has_zero, has_negative;
    double P[CI_MAX_ALPHA];
    double SG[CI_MAX_ALPHA]; /* S-Gini: sum d (x - m) */
    double C0, Y0; /* running totals before the block */
} ci_bsums;

/* What one replication needs to know */
typedef struct
{
    const ci_plan *plan;
    const ci_bgroup *grp;
    const uint32_t *cnt; /* [nunits] */
} ci_brep;

static inline double ci_bw(const ci_brep *rep, size_t i)
{
    const ci_bgroup *grp = rep->grp;
    const uint32_t c = rep->cnt[grp->cluster ? grp->cluster[i] : i];
    if (!c)
        return 0.0;
    if (grp->fweights && !grp->cluster)
        return (double)c;
    return grp->w ? grp->w[i] * (double)c : (double)c;
}

static inline double ci_bcount(const ci_brep *rep, size_t i)
{
    const ci_bgroup *grp = rep->grp;
    return (double)rep->cnt[grp->cluster ? grp->cluster[i] : i];
}

/* Row i's share of a replicate's n (its observation count). With
 * fweights and no clusters the draws are of frequency units, but the point
 * estimate counts rows (Var = n/(n-1) M2, N = rows; help, Weights): the
 * replicate, collapsed back to fweighted rows, counts the rows drawn. */
static inline double ci_bnrow(const ci_brep *rep, size_t i)
{
    const ci_bgroup *grp = rep->grp;
    if (grp->fweights && !grp->cluster)
        return rep->cnt[i] ? 1.0 : 0.0;
    return ci_bcount(rep, i);
}

/* Weighted power of x/m0 for parameter alpha at position i, as summed */
static inline double ci_bpow(const ci_bgroup *grp, const ci_plan *plan, int k, size_t i)
{
    const double a = plan->alpha[k], r = grp->x[i] / grp->m0;
    if (a == 2.0)
        return r * r;
    if (a == -1.0)
        return 1.0 / r;
    if (a == 0.5)
        return sqrt(r);
    if (a == 1.0)
        return r == 0.0 ? 0.0 : r * grp->lr[i];  /* r log r, for GE(1) */
    if (a == 0.0)
        return grp->lr[i];                         /* log r, for GE(0) */
    return grp->pw[k][i];
}

static void ci_bpass_a(const ci_brep *rep, size_t lo, size_t hi, ci_bsums *s, double *subsums,
                       size_t subcols)
{
    const ci_bgroup *grp = rep->grp;
    const ci_plan *plan = rep->plan;
    const int nalpha = plan->nalpha;
    double W = 0, T = 0, cn = 0, L1 = 0, L2 = 0, M2 = 0;
    int has_zero = 0, has_negative = 0;
    double P[CI_MAX_ALPHA];
    for (int k = 0; k < nalpha; k++)
        P[k] = 0;
    for (size_t i = lo; i < hi; i++)
    {
        const double wb = ci_bw(rep, i);
        if (wb == 0.0)
            continue;
        const double xi = grp->x[i];
        has_zero |= xi == 0.0;
        has_negative |= xi < 0.0;
        W += wb;
        T += wb * xi;
        cn += ci_bnrow(rep, i);
        if (plan->need_m2 || plan->need_abs)
        {
            const double d0 = xi - grp->m0;
            M2 += wb * d0 * d0;
        }
        if (plan->need_log)
        {
            const double l = grp->lr[i];
            L1 += wb * l;
            L2 += wb * l * l;
        }
        for (int k = 0; k < nalpha; k++)
            P[k] += wb * ci_bpow(grp, plan, k, i);
        if (subsums)
        {
            double *ss = subsums + (size_t)grp->sub[i] * subcols;
            ss[0] += wb;
            ss[1] += wb * xi;
            /* Domain flags belong to the drawn subgroup, not the original sample. */
            ss[2 + nalpha] += xi == 0.0;
            ss[3 + nalpha] += xi < 0.0;
            for (int k = 0; k < nalpha; k++)
                ss[2 + k] += wb * ci_bpow(grp, plan, k, i);
        }
    }
    s->has_zero = has_zero;
    s->has_negative = has_negative;
    s->W = W;
    s->T = T;
    s->nb = cn;
    s->L1 = L1;
    s->L2 = L2;
    s->M2 = M2;
    for (int k = 0; k < nalpha; k++)
        s->P[k] = P[k];
}

static void ci_bpass_gini(const ci_brep *rep, size_t lo, size_t hi, ci_bsums *s)
{
    const ci_bgroup *grp = rep->grp;
    double c = 0.0, acc = 0.0;
    for (size_t i = lo; i < hi; i++)
    {
        const double wb = ci_bw(rep, i);
        if (wb == 0.0)
            continue;
        c += wb;
        acc += wb * (2.0 * (s->C0 + c) - wb) * grp->x[i];
    }
    s->gini = acc;
}

/* The S-Gini sums of a block: sum d (x - m), d the weight of each drawn
 * observation (cineq_stats.c) */
static void ci_bpass_sgini(const ci_brep *rep, size_t lo, size_t hi, double W, double m,
                           ci_bsums *s)
{
    const ci_bgroup *grp = rep->grp;
    const ci_plan *plan = rep->plan;
    const int nnu = plan->nnu;
    double SG[CI_MAX_ALPHA];
    for (int k = 0; k < nnu; k++)
        SG[k] = 0.0;
    const double inv_W = 1.0 / W;
    double c = 0.0;
    for (size_t i = lo; i < hi; i++)
    {
        const double wb = ci_bw(rep, i);
        if (wb == 0.0)
            continue;
        c += wb;
        double r = (W - (s->C0 + c)) * inv_W;
        if (r < 0.0)
            r = 0.0;
        const double f = wb * inv_W, dev = grp->x[i] - m;
        for (int k = 0; k < nnu; k++)
            SG[k] += ci_sgini_delta(r, f, plan->nu[k]) * dev;
    }
    for (int k = 0; k < nnu; k++)
        s->SG[k] = SG[k];
}

typedef struct
{
    size_t j;
    double Cj, Cprev, Yprev;
} ci_bhit;

/* First position of the block with running weight >= P */
static ci_bhit ci_bfind(const ci_brep *rep, size_t lo, size_t hi, const ci_bsums *s, double P)
{
    const ci_bgroup *grp = rep->grp;
    ci_bhit h = {hi - 1, s->C0 + s->W, s->C0, s->Y0};
    double c = 0.0, y = 0.0, cl = s->C0, yl = s->Y0;
    size_t last = hi;
    for (size_t i = lo; i < hi; i++)
    {
        const double wb = ci_bw(rep, i);
        if (wb == 0.0)
            continue;
        const double cp = s->C0 + c, yp = s->Y0 + y;
        c += wb;
        y += wb * grp->x[i];
        last = i;
        cl = cp;
        yl = yp;
        if (s->C0 + c >= P)
        {
            h.j = i;
            h.Cj = s->C0 + c;
            h.Cprev = cp;
            h.Yprev = yp;
            return h;
        }
    }
    if (last < hi)
    {
        h.j = last;
        h.Cj = s->C0 + c;
        h.Cprev = cl;
        h.Yprev = yl;
    }
    return h;
}

static size_t ci_bblock_of(const ci_bsums *b, size_t nb, double P)
{
    size_t lo = 0, hi = nb - 1;
    while (lo < hi)
    {
        size_t mid = lo + (hi - lo) / 2;
        if (b[mid].C0 + b[mid].W >= P)
            hi = mid;
        else
            lo = mid + 1;
    }
    /* a block with no draw cannot hold a target */
    while (lo + 1 < nb && b[lo].W == 0.0)
        lo++;
    return lo;
}

/* The nearest positions with a draw after and before j */
static size_t ci_bnext(const ci_brep *rep, size_t j)
{
    for (size_t i = j + 1; i < rep->grp->n; i++)
        if (ci_bw(rep, i) > 0.0)
            return i;
    return (size_t)-1;
}

static size_t ci_bprev(const ci_brep *rep, size_t j)
{
    for (size_t i = j; i-- > 0;)
        if (ci_bw(rep, i) > 0.0)
            return i;
    return (size_t)-1;
}

/* summarize's weighted percentile (cineq_stats.c), over the drawn values */
static double ci_bpercentile(const ci_brep *rep, double W, double P, const ci_bhit *h)
{
    const double *x = rep->grp->x;
    const double t = 1e-7 * W;
    const size_t next = ci_bnext(rep, h->j);
    if (next != (size_t)-1 && h->Cj == P)
        return (x[h->j] + x[next]) / 2.0;
    const int near_j = h->Cj - P < t, near_prev = P - h->Cprev < t;
    if (next != (size_t)-1 && near_j && !near_prev)
        return (x[h->j] + x[next]) / 2.0;
    const size_t prev = ci_bprev(rep, h->j);
    if (prev != (size_t)-1 && near_prev && !near_j)
        return (x[prev] + x[h->j]) / 2.0;
    return x[h->j];
}

/* The drawn weight and income before position i (block totals, then a
 * plain sum within the block) */
static void ci_bbefore(const ci_brep *rep, const ci_bsums *blocks, size_t i, double W, double T,
                       double *C, double *Y)
{
    const size_t n = rep->grp->n;
    if (i >= n)
    {
        *C = W;
        *Y = T;
        return;
    }
    size_t b = i / CI_BB, lo = b * CI_BB;
    double c = 0.0, y = 0.0;
    for (size_t p = lo; p < i; p++)
    {
        const double wb = ci_bw(rep, p);
        c += wb;
        y += wb * rep->grp->x[p];
    }
    *C = blocks[b].C0 + c;
    *Y = blocks[b].Y0 + y;
}

/* The end of quantile group l of ng in a replication, over its cut points
 * pv: the first position whose value exceeds the cut (cineq_stats.c) */
static size_t ci_bqend(const ci_plan *plan, const ci_bgroup *grp, const double *pv, int l, int ng)
{
    if (l <= 0)
        return 0;
    if (l >= ng)
        return grp->n;
    int at = ci_pct_find(plan, 100.0 * l / ng);
    if (at < 0)
        return grp->n;
    const double c = pv[at];
    size_t lo = 0, hi = grp->n;
    while (lo < hi)
    {
        size_t mid = lo + (hi - lo) / 2;
        if (grp->x[mid] <= c)
            lo = mid + 1;
        else
            hi = mid;
    }
    return lo;
}

static double ci_bqgroup(const ci_brep *rep, const ci_bsums *blocks, const ci_stat *s,
                         const double *pv, double W, double T)
{
    const ci_plan *plan = rep->plan;
    const ci_bgroup *grp = rep->grp;
    const double mv = plan->missval;
    const int j = (int)s->a, ng = (int)s->b;
    const int shares_ok = T > 0.0 && T < mv;
    double C0, Y0, C1, Y1;
    const size_t lo = ci_bqend(plan, grp, pv, j - 1, ng), hi = ci_bqend(plan, grp, pv, j, ng);
    ci_bbefore(rep, blocks, lo, W, T, &C0, &Y0);
    ci_bbefore(rep, blocks, hi, W, T, &C1, &Y1);
    const int empty = !(C1 > C0);
    switch (s->kind)
    {
    case CI_QSH:
        return shares_ok && !empty ? (Y1 - Y0) / T : mv;
    case CI_QCUSH:
    case CI_QGL:
    {
        if (!shares_ok)
            return mv;
        double Cl = 0.0, Yl = 0.0;
        for (int l = 1; l <= j; l++)
        {
            double Ce, Ye;
            ci_bbefore(rep, blocks, ci_bqend(plan, grp, pv, l, ng), W, T, &Ce, &Ye);
            if (!(Ce > Cl))
                return mv;
            Cl = Ce;
            Yl = Ye;
        }
        (void)Yl;
        double L = Y1 / T;
        return s->kind == CI_QCUSH ? L : (T / W) * L;
    }
    case CI_QCUT:
    case CI_QREL:
    {
        if (j >= ng || empty)
            return mv;
        size_t i = ci_bprev(rep, hi);
        if (i == (size_t)-1 || i < lo)
            return mv;
        double q = grp->x[i];
        if (s->kind == CI_QCUT)
            return q;
        int at = ci_pct_find(plan, 50.0);
        return at >= 0 && pv[at] != 0.0 ? q / pv[at] : mv;
    }
    default:
        return mv;
    }
}

/* The counts of replication r of the group, in cnt[0 .. nunits); kb holds
 * one count per block */
static void ci_bdraw(const ci_bgroup *grp, uint64_t seed, size_t r, uint32_t *cnt, int64_t *kb,
                     int team)
{
    memset(cnt, 0, grp->nunits * sizeof(*cnt));
    if (!grp->cluster && grp->nstrata <= 1)
    {
        /* the positions' draws split among blocks, each block drawing its own */
        const size_t n = grp->n, nb = (n + CI_BB - 1) / CI_BB;
        ctools_rng rng;
        ci_rng_for(&rng, seed, grp->g, r, 0);
        if (grp->fweights)
        {
            double total = 0.0;
            for (size_t b = 0; b < nb; b++)
                total += grp->bmass[b];
            int64_t remaining = (int64_t)total;
            double mass = total;
            for (size_t b = 0; b < nb; b++)
            {
                double f = grp->bmass[b];
                kb[b] = b + 1 == nb || mass <= f ? remaining
                                                 : ctools_rng_binomial(&rng, remaining, f / mass);
                remaining -= kb[b];
                mass -= f;
            }
        }
        else
        {
            int64_t remaining = (int64_t)n;
            size_t left = n;
            for (size_t b = 0; b < nb; b++)
            {
                size_t len = b + 1 == nb ? n - b * CI_BB : CI_BB;
                kb[b] = b + 1 == nb ? remaining
                                    : ctools_rng_binomial(&rng, remaining, (double)len / (double)left);
                remaining -= kb[b];
                left -= len;
            }
        }
        #pragma omp parallel for schedule(dynamic, 4) num_threads(team) if (team > 1)
        for (size_t b = 0; b < nb; b++)
        {
            size_t lo = b * CI_BB, len = b + 1 == nb ? n - lo : CI_BB;
            ctools_rng br;
            ci_rng_for(&br, seed, grp->g, r, b + 1);
            if (grp->fweights)
            {
                /* multinomial over the block's expanded observations */
                int64_t remaining = kb[b];
                double mass = grp->bmass[b];
                for (size_t i = lo; i < lo + len && remaining > 0; i++)
                {
                    double f = grp->w[i];
                    int64_t k = i + 1 == lo + len || mass <= f
                                    ? remaining
                                    : ctools_rng_binomial(&br, remaining, f / mass);
                    cnt[i] = k > (int64_t)UINT32_MAX ? UINT32_MAX : (uint32_t)k;
                    remaining -= k;
                    mass -= f;
                }
            }
            else
            {
                for (int64_t t = 0; t < kb[b]; t++)
                    cnt[lo + ci_rand_below(&br, (uint32_t)len)]++;
            }
        }
        return;
    }
    /* strata, or clusters: one stream draws within each stratum */
    ctools_rng rng;
    ci_rng_for(&rng, seed, grp->g, r, 0);
    for (size_t s = 0; s < grp->nstrata; s++)
    {
        const uint32_t *units = grp->slist + grp->sstart[s];
        const size_t ns = grp->sstart[s + 1] - grp->sstart[s];
        if (!ns)
            continue;
        if (grp->fweights && !grp->cluster)
        {
            double mass = 0.0;
            for (size_t u = 0; u < ns; u++)
                mass += grp->w[units[u]];
            int64_t remaining = (int64_t)mass;
            for (size_t u = 0; u < ns && remaining > 0; u++)
            {
                double f = grp->w[units[u]];
                int64_t k = u + 1 == ns || mass <= f ? remaining
                                                     : ctools_rng_binomial(&rng, remaining, f / mass);
                cnt[units[u]] = k > (int64_t)UINT32_MAX ? UINT32_MAX : (uint32_t)k;
                remaining -= k;
                mass -= f;
            }
        }
        else
        {
            for (size_t t = 0; t < ns; t++)
                cnt[units[ci_rand_below(&rng, (uint32_t)ns)]]++;
        }
    }
}

/* A conservative conditioning check for the cached raw moments. Each block
 * accumulates at most CI_BB terms, then blocks are combined with compensation.
 * Allow for those sums, mean rescaling, and the final subtraction. Recompute
 * when that roundoff estimate would consume the seven-figure accuracy budget.
 * This is a relative-error check, not a clamp of small inequality values. */
static int ci_bunstable(double value, double magnitude, size_t n)
{
    const size_t terms = n < CI_BB ? n : CI_BB;
    const double roundoff = 8.0 * DBL_EPSILON * (double)terms * magnitude;
    return !isfinite(value) || fabs(value) * 1e-8 <= roundoff;
}

/* Rare repair using the centered point-estimate kernels on the same draw
 * counts. Compact only zero-count rows, retaining sorted order and all weight,
 * cluster and stratum resampling semantics. Allocations and extra scans occur
 * only for ill-conditioned moments, nonpositive means or extreme scales. */
static stata_retcode ci_brepair(const ci_brep *rep, size_t ndecomp, double nrep,
                               double *vals, int team)
{
    const ci_bgroup *grp = rep->grp;
    const ci_plan *plan = rep->plan;
    const double mv = plan->missval;
    const size_t n = grp->n, K = grp->K, ns = plan->nstats;
    double *x = malloc(n * sizeof(*x)), *w = malloc(n * sizeof(*w));
    ci_moments *mom = ndecomp ? calloc(K ? K : 1, sizeof(*mom)) : NULL;
    double *sub = ndecomp ? malloc((K ? K : 1) * ns * sizeof(*sub)) : NULL;
    stata_retcode rc = STATA_ERR_MEMORY;
    if (!x || !w || (ndecomp && (!mom || !sub)))
        goto done;
    double wu = 1.0;
    if (grp->w && !(grp->fweights && !grp->cluster))
    {
        double maxw = 0.0;
        for (size_t i = 0; i < n; i++)
            if (grp->w[i] > maxw)
                maxw = grp->w[i];
        if (maxw > DBL_MAX / nrep || maxw < DBL_MIN)
            wu = maxw;
    }
    size_t used = 0;
    for (size_t i = 0; i < n; i++)
    {
        const double wb = wu == 1.0 ? ci_bw(rep, i) :
                          (grp->w[i] / wu) * ci_bcount(rep, i);
        if (wb == 0.0)
            continue;
        x[used] = grp->x[i];
        w[used++] = wb;
    }
    ci_moments total;
    rc = ci_segment_stats(plan, x, w, used, vals, &total, team);
    if (rc != STATA_OK)
        goto done;
    total.wunit *= wu;
    total.n = nrep;
    for (size_t j = 0; j < ns; j++)
    {
        const ci_kind kind = plan->stats[j].kind;
        if (kind == CI_N)
            vals[j] = nrep;
        else if (kind == CI_SUMW || kind == CI_TOTAL)
            vals[j] = vals[j] < mv ? ci_storable(vals[j] * wu, mv) : mv;
        else if (kind == CI_VAR || kind == CI_SD)
        {
            if (nrep <= 1.0)
                vals[j] = mv;
            else if (used == 1)
                vals[j] = 0.0;
            else if (vals[j] < mv)
            {
                const double adjustment = (nrep / (nrep - 1.0)) * ((double)(used - 1) / used);
                vals[j] *= kind == CI_SD ? sqrt(adjustment) : adjustment;
            }
        }
    }
    if (!ndecomp)
        goto done;
    for (size_t k = 0; k < K; k++)
    {
        used = 0;
        for (size_t p = grp->fstart[k]; p < grp->fstart[k + 1]; p++)
        {
            const size_t i = grp->fpos[p];
            const double wb = wu == 1.0 ? ci_bw(rep, i) :
                              (grp->w[i] / wu) * ci_bcount(rep, i);
            if (wb == 0.0)
                continue;
            x[used] = grp->x[i];
            w[used++] = wb;
        }
        if (used)
        {
            rc = ci_segment_stats(plan, x, w, used, sub + k * ns, mom + k, team);
            if (rc != STATA_OK)
                goto done;
            mom[k].wunit *= wu;
        }
        else
        {
            mom[k].xunit = mom[k].wunit = 1.0;
            for (size_t j = 0; j < ns; j++)
                sub[k * ns + j] = mv;
        }
    }
    ci_decomp_input in = {.K = K, .mom = mom, .sub = sub, .whole = vals, .total = total};
    rc = ci_decomp_compute(plan, &in, vals + ns);
done:
    free(x);
    free(w);
    free(mom);
    free(sub);
    return rc;
}

/* Writes replication values for the group's statistics and decomposition
 * columns into vals[0 .. nstats + ndecomp) */
static stata_retcode ci_brep_values(const ci_plan *plan, size_t ndecomp, const ci_bgroup *grp,
                           const uint32_t *cnt, ci_bsums *blocks, size_t nb, double *subsums,
                           size_t subcols, double *subgini, double *vals, int team)
{
    const double mv = plan->missval;
    const size_t n = grp->n;
    ci_brep rep = {plan, grp, cnt};
    const size_t K = grp->K;
    /* A distribution on [a,b], a>0, has GE(2)'s raw excess moment at
     * most (b-a)^2/(4 a^2), and Gini at most (b-a)/(4a). If even this upper
     * bound would fail the conditioning check, every draw needs repair.
     * Bypass the doomed raw-moment/Gini passes, retaining the same counts. */
    int repair_first = !(grp->m0 > 0.0);
    if (!repair_first && grp->x[0] > 0.0 && grp->x[0] != grp->x[n - 1])
    {
        const double range = (grp->x[n - 1] - grp->x[0]) / grp->x[0];
        if (isfinite(range))
        {
            repair_first = plan->need_gini && ci_bunstable(range / 4.0, 2.0, n);
            const double bound = (range / 4.0) * range;
            for (int k = 0; k < plan->nalpha && !repair_first; k++)
                if (plan->alpha[k] == 2.0 && isfinite(bound))
                    repair_first = ci_bunstable(bound, 2.0, n);
        }
    }
    if (repair_first)
    {
        double nrep = 0.0;
        for (size_t i = 0; i < n; i++) nrep += ci_bnrow(&rep, i);
        return ci_brepair(&rep, ndecomp, nrep, vals, team);
    }
    if (subsums)
        memset(subsums, 0, (size_t)nb * K * subcols * sizeof(*subsums));

    #pragma omp parallel for schedule(static) num_threads(team) if (team > 1)
    for (size_t b = 0; b < nb; b++)
    {
        size_t lo = b * CI_BB, hi = lo + CI_BB < n ? lo + CI_BB : n;
        ci_bpass_a(&rep, lo, hi, &blocks[b], subsums ? subsums + b * K * subcols : NULL, subcols);
    }
    ci_sum sW = {0, 0}, sT = {0, 0}, sN = {0, 0}, sL1 = {0, 0}, sL2 = {0, 0}, sM2 = {0, 0};
    ci_sum sP[CI_MAX_ALPHA];
    memset(sP, 0, sizeof(sP));
    double C0 = 0.0, Y0 = 0.0;
    int has_zero = 0, has_negative = 0;
    for (size_t b = 0; b < nb; b++)
    {
        has_zero |= blocks[b].has_zero;
        has_negative |= blocks[b].has_negative;
        blocks[b].C0 = C0;
        blocks[b].Y0 = Y0;
        C0 += blocks[b].W;
        Y0 += blocks[b].T;
        ci_sum_add(&sW, blocks[b].W);
        ci_sum_add(&sT, blocks[b].T);
        ci_sum_add(&sN, blocks[b].nb);
        ci_sum_add(&sL1, blocks[b].L1);
        ci_sum_add(&sL2, blocks[b].L2);
        ci_sum_add(&sM2, blocks[b].M2);
        for (int k = 0; k < plan->nalpha; k++)
            ci_sum_add(&sP[k], blocks[b].P[k]);
    }
    const double W = ci_sum_value(&sW), T = ci_sum_value(&sT), nrep = ci_sum_value(&sN);
    const double m = T / W, rho = grp->m0 / m;
    const int relative = m > 0.0 && m < mv && W > 0.0;
    if (!relative || !(grp->m0 > 0.0) ||
        ci_scale_needed(W, T, grp->x[0], grp->x[n - 1], plan->need_gini))
        return ci_brepair(&rep, ndecomp, nrep, vals, team);
    const int constant = grp->x[0] == grp->x[n - 1];

    double G = mv;
    if (plan->need_gini && relative)
    {
        #pragma omp parallel for schedule(static) num_threads(team) if (team > 1)
        for (size_t b = 0; b < nb; b++)
        {
            size_t lo = b * CI_BB, hi = lo + CI_BB < n ? lo + CI_BB : n;
            ci_bpass_gini(&rep, lo, hi, &blocks[b]);
        }
        ci_sum g = {0, 0};
        for (size_t b = 0; b < nb; b++)
            ci_sum_add(&g, blocks[b].gini);
        G = ci_sum_value(&g) / (T * W) - 1.0;
        if (constant)
            G = 0.0;
        else if (ci_bunstable(G, fabs(G + 1.0) + 1.0, n))
            return ci_brepair(&rep, ndecomp, nrep, vals, team);
    }
    double sg[CI_MAX_ALPHA];
    for (int k = 0; k < plan->nnu; k++)
        sg[k] = mv;
    if (plan->nnu && relative)
    {
        #pragma omp parallel for schedule(static) num_threads(team) if (team > 1)
        for (size_t b = 0; b < nb; b++)
        {
            size_t lo = b * CI_BB, hi = lo + CI_BB < n ? lo + CI_BB : n;
            ci_bpass_sgini(&rep, lo, hi, W, m, &blocks[b]);
        }
        for (int k = 0; k < plan->nnu; k++)
        {
            ci_sum a = {0, 0};
            for (size_t b = 0; b < nb; b++)
                ci_sum_add(&a, blocks[b].SG[k]);
            sg[k] = -ci_sum_value(&a) / m;
        }
    }

    /* entropy sums: s[k] = sum f r^a - 1 (a not 0), GE(0) (a = 0) */
    double ge[CI_MAX_ALPHA], sv[CI_MAX_ALPHA];
    for (int k = 0; k < plan->nalpha; k++)
    {
        const double a = plan->alpha[k], P = ci_sum_value(&sP[k]) / W;
        double s, e;
        if (a == 0.0)
            s = e = -log(rho) - P;
        else if (a == 1.0)
            s = e = rho * P + log(rho);
        else
        {
            s = pow(rho, a) * P - 1.0;
            e = s * ci_ge_scale(a);
        }
        ge[k] = e;
        sv[k] = s;
        if (!relative || (has_negative && a != 2.0) || (has_zero && a <= 0.0))
            ge[k] = sv[k] = mv;
        else if (constant)
            ge[k] = sv[k] = 0.0;
        else if (ci_bunstable(s, (fabs(s) + fabs(P) + fabs(log(rho)) + 1.0) *
                                fmax(1.0, fabs(a)), n))
            return ci_brepair(&rep, ndecomp, nrep, vals, team);
    }

    double pv[CI_MAX_TARGETS], yv[CI_MAX_TARGETS];
    for (int k = 0; k < plan->npct; k++)
    {
        const double P = W * plan->pct[k] / 100.0;
        size_t b = ci_bblock_of(blocks, nb, P);
        size_t lo = b * CI_BB, hi = lo + CI_BB < n ? lo + CI_BB : n;
        ci_bhit h = ci_bfind(&rep, lo, hi, &blocks[b], P);
        pv[k] = ci_bpercentile(&rep, W, P, &h);
    }
    for (int k = 0; k < plan->nlor; k++)
    {
        const double P = plan->lor[k] * W;
        size_t b = ci_bblock_of(blocks, nb, P);
        size_t lo = b * CI_BB, hi = lo + CI_BB < n ? lo + CI_BB : n;
        ci_bhit h = ci_bfind(&rep, lo, hi, &blocks[b], P);
        yv[k] = h.Cj >= P ? h.Yprev + grp->x[h.j] * (P - h.Cprev) : T;
    }
    /* sum w |x - m|: the running totals below the first value >= m */
    double MA = mv;
    if (plan->need_abs && relative)
    {
        size_t lo = 0, hi = n;
        while (lo < hi)
        {
            size_t mid = lo + (hi - lo) / 2;
            if (grp->x[mid] < m)
                lo = mid + 1;
            else
                hi = mid;
        }
        double Cb = 0.0, Yb = 0.0;
        if (lo > 0)
        {
            /* totals through position lo - 1 */
            size_t b = (lo - 1) / CI_BB, blo = b * CI_BB;
            Cb = blocks[b].C0;
            Yb = blocks[b].Y0;
            double c = 0.0, y = 0.0;
            for (size_t i = blo; i < lo; i++)
            {
                const double wb = ci_bw(&rep, i);
                c += wb;
                y += wb * grp->x[i];
            }
            Cb += c;
            Yb += y;
        }
        MA = (T - 2.0 * Yb - m * (W - 2.0 * Cb)) / W;
    }
    const double M2 = ci_sum_value(&sM2) / W - (m - grp->m0) * (m - grp->m0);
    const int shares_ok = T > 0.0 && T < mv;

    for (size_t k = 0; k < plan->nstats; k++)
    {
        const ci_stat *s = &plan->stats[k];
        double v = mv;
        switch (s->kind)
        {
        case CI_N:
            v = nrep;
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
        {
            size_t i = ci_bnext(&rep, (size_t)-1);
            v = i != (size_t)-1 ? grp->x[i] : mv;
            break;
        }
        case CI_MAX:
        {
            size_t i = ci_bprev(&rep, n);
            v = i != (size_t)-1 ? grp->x[i] : mv;
            break;
        }
        case CI_VAR:
        case CI_SD:
            if (nrep > 1.0)
            {
                v = nrep / (nrep - 1.0) * (M2 > 0.0 ? M2 : 0.0);
                if (s->kind == CI_SD)
                    v = sqrt(v);
            }
            break;
        case CI_CV:
            if (relative)
                v = sqrt(M2 > 0.0 ? M2 : 0.0) / m;
            break;
        case CI_HOOVER:
            if (relative && MA < mv)
                v = MA / (2.0 * m);
            break;
        case CI_RMD:
            if (relative && MA < mv)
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
        case CI_SGINI:
            v = sg[s->ia];
            break;
        case CI_QSH:
        case CI_QCUSH:
        case CI_QGL:
        case CI_QCUT:
        case CI_QREL:
            v = ci_bqgroup(&rep, blocks, s, pv, W, T);
            break;
        case CI_WGINI:
            if (relative && G < mv)
                v = m * (1.0 - G);
            break;
        case CI_GE:
            v = ge[s->ia];
            break;
        case CI_ATK:
        case CI_EDE:
        case CI_WELF:
        {
            const double a = plan->alpha[s->ia];
            const double x = sv[s->ia];
            if (!relative || has_negative)
                break;
            if (has_zero && a <= 0.0)
            {
                if (s->kind == CI_ATK)
                    v = 1.0;
                else if (s->kind == CI_EDE)
                    v = 0.0;
                break;
            }
            if (!(x < mv))
                break;
            if (s->kind == CI_ATK)
                v = a == 0.0 ? -expm1(-x) : -expm1(log1p(x) / a);
            else if (s->kind == CI_EDE)
                v = a == 0.0 ? m * exp(-x) : m * exp(log1p(x) / a);
            else
                v = a == 0.0 ? log(m) - x : pow(m, a) * (1.0 + x) / a;
            break;
        }
        case CI_VLOG:
        case CI_SDLOG:
            if (relative && !has_zero && !has_negative)
            {
                double e1 = ci_sum_value(&sL1) / W, e2 = ci_sum_value(&sL2) / W;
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
                v = yv[s->ia] / T;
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
        default:
            break;
        }
        vals[k] = ci_storable(v, mv);
    }

    if (!ndecomp)
        return STATA_OK;
    /* the subgroups: their sums over the blocks, their Gini from the fine
     * order, then the decomposition of the replication */
    ci_moments *mom = malloc((K ? K : 1) * sizeof(*mom));
    double *sub = malloc((K ? K : 1) * plan->nstats * sizeof(*sub));
    if (!mom || !sub)
    {
        free(mom);
        free(sub);
        return STATA_ERR_MEMORY;
    }
    for (size_t k = 0; k < K; k++)
    {
        double *acc = subsums; /* block 0 collects the totals */
        for (size_t b = 1; b < nb; b++)
            for (size_t c = 0; c < subcols; c++)
                acc[k * subcols + c] += subsums[(b * K + k) * subcols + c];
    }
    if (plan->need_gini)
    {
        #pragma omp parallel for schedule(dynamic, 1) num_threads(team) if (team > 1 && K > 1)
        for (size_t k = 0; k < K; k++)
        {
            double c = 0.0, acc = 0.0, T_k = subsums[k * subcols + 1],
                   W_k = subsums[k * subcols];
            for (size_t p = grp->fstart[k]; p < grp->fstart[k + 1]; p++)
            {
                const size_t i = grp->fpos[p];
                const double wb = ci_bw(&rep, i);
                if (wb == 0.0)
                    continue;
                c += wb;
                acc += wb * (2.0 * c - wb) * grp->x[i];
            }
            subgini[k] = W_k > 0.0 && T_k > 0.0 ? acc / (T_k * W_k) - 1.0 : mv;
        }
    }
    for (size_t k = 0; k < K; k++)
    {
        const double *ss = subsums + k * subcols;
        const double Wk = ss[0], Tk = ss[1], mk = Wk > 0.0 ? Tk / Wk : 0.0;
        const double rk = mk > 0.0 ? grp->m0 / mk : 0.0;
        const int has_zero = ss[2 + plan->nalpha] > 0.0;
        const int has_negative = ss[3 + plan->nalpha] > 0.0;
        const int rel_k = Wk > 0.0 && mk > 0.0 && mk < mv;
        if (Wk > 0.0 && (!rel_k || !isfinite(Wk) || !isfinite(Tk)))
            goto repair_subgroups;
        const size_t nk = grp->fstart[k + 1] - grp->fstart[k];
        const int constant_k = nk && grp->x[grp->fpos[grp->fstart[k]]] ==
                                    grp->x[grp->fpos[grp->fstart[k + 1] - 1]];
        if (plan->need_gini && rel_k)
        {
            if (constant_k)
                subgini[k] = 0.0;
            else if (ci_bunstable(subgini[k], fabs(subgini[k] + 1.0) + 1.0, nk))
                goto repair_subgroups;
        }
        mom[k] = (ci_moments){.W = Wk, .T = Tk, .xunit = 1.0, .wunit = 1.0,
                             .gini_mean = plan->need_gini && rel_k ? mk * subgini[k] : 0.0};
        for (size_t j = 0; j < plan->nstats; j++)
        {
            const ci_stat *s = &plan->stats[j];
            double v = mv;
            if (rel_k && (s->kind == CI_GE || s->kind == CI_ATK))
            {
                const double a = plan->alpha[s->ia], P = ss[2 + s->ia] / Wk;
                double x;
                if (a == 0.0)
                    x = -log(rk) - P;
                else if (a == 1.0)
                    x = rk * P + log(rk);
                else
                    x = pow(rk, a) * P - 1.0;
                if (!(has_negative && a != 2.0) && !(has_zero && a <= 0.0))
                {
                    if (constant_k)
                        x = 0.0;
                    else if (ci_bunstable(x, (fabs(x) + fabs(P) + fabs(log(rk)) + 1.0) *
                                            fmax(1.0, fabs(a)), nk))
                        goto repair_subgroups;
                    if (s->kind == CI_GE)
                        v = a == 0.0 || a == 1.0 ? x : x * ci_ge_scale(a);
                    else
                        v = a == 0.0 ? -expm1(-x) : -expm1(log1p(x) / a);
                }
                else if (s->kind == CI_ATK && has_zero && !has_negative && a <= 0.0)
                    v = 1.0;
            }
            else if (rel_k && s->kind == CI_GINI)
                v = subgini[k];
            sub[k * plan->nstats + j] = ci_storable(v, mv);
        }
    }
    ci_decomp_input in;
    in.K = K;
    in.mom = mom;
    in.sub = sub;
    in.whole = vals;
    in.total = (ci_moments){.W = W, .T = T, .n = nrep, .xunit = 1.0, .wunit = 1.0};
    const stata_retcode rc = ci_decomp_compute(plan, &in, vals + plan->nstats);
    free(mom);
    free(sub);
    return rc;
repair_subgroups:
    free(mom);
    free(sub);
    return ci_brepair(&rep, ndecomp, nrep, vals, team);
}

/* Percentile of sorted v[0..n) by _pctile's rule (h = n p / 100) */
static double ci_rep_pctile(const double *v, size_t n, double p)
{
    double h = (double)n * p / 100.0;
    size_t i = (size_t)floor(h);
    if (i >= n)
        return v[n - 1];
    if (h == (double)i && i > 0)
        return (v[i - 1] + v[i]) / 2.0;
    return v[i];
}

static int ci_cmp_double(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* Builds the group's context, runs every replication and summarizes them */
static stata_retcode ci_boot_group(const ci_boot_job *job, size_t g, int team)
{
    const ci_plan *plan = job->plan;
    const double mv = plan->missval;
    const size_t ncol = plan->nstats + job->ndecomp;
    const size_t lo = job->starts[g], n = job->starts[g + 1] - lo;
    const size_t nb = (n + CI_BB - 1) / CI_BB;
    stata_retcode rc = STATA_OK;

    ci_bgroup grp;
    memset(&grp, 0, sizeof(grp));
    grp.g = g;
    grp.n = n;
    grp.lo = lo;
    grp.x = job->x + lo;
    grp.w = job->w ? job->w + lo : NULL;
    grp.m0 = job->mean0[g];
    grp.fweights = job->fweights;
    grp.cluster = job->cluster ? job->cluster + lo : NULL;
    grp.nunits = job->cluster ? job->nclusters[g] : n;
    grp.sub = job->sub ? job->sub + lo : NULL;
    grp.K = job->sub ? job->nsub[g] : 0;

    double *vals = NULL, *subsums = NULL, *subgini = NULL, *col = NULL;
    uint32_t *cnt = NULL;
    int64_t *kb = NULL;
    size_t *fstart = NULL;
    ci_bsums *blocks = NULL;
    size_t subcols = 4 + (size_t)plan->nalpha;

    for (int k = 0; k < plan->nalpha; k++)
    {
        const double a = plan->alpha[k];
        if (a == 0.0 || a == 1.0)
            grp.need_lr = 1;
    }
    grp.need_lr |= plan->need_log;
    if (grp.need_lr)
    {
        /* Every pass that sums logs reads lr. Without a positive group mean
           log(x/m0) is undefined: lr holds NaN, so those statistics, as
           their point estimates, come out missing (NaN never passes the
           v < missval tests) */
        const int defined = grp.m0 > 0.0 && grp.m0 < mv;
        grp.lr = malloc(n * sizeof(double));
        if (!grp.lr)
            goto nomem;
        #pragma omp parallel for schedule(static) num_threads(team) if (team > 1)
        for (size_t i = 0; i < n; i++)
            grp.lr[i] = defined ? log(grp.x[i] / grp.m0) : NAN;
    }
    for (int k = 0; k < plan->nalpha; k++)
    {
        const double a = plan->alpha[k];
        if (a == 0.0 || a == 1.0 || a == 2.0 || a == -1.0 || a == 0.5)
            continue;
        grp.pw[k] = malloc(n * sizeof(double));
        if (!grp.pw[k])
            goto nomem;
        #pragma omp parallel for schedule(static) num_threads(team) if (team > 1)
        for (size_t i = 0; i < n; i++)
            grp.pw[k][i] = pow(grp.x[i] / grp.m0, a);
    }
    /* strata: units listed by stratum */
    if (job->stratum || job->cluster)
    {
        size_t ns = job->stratum ? job->nstrata[g] : 1;
        grp.nstrata = ns;
        grp.slist = malloc((grp.nunits ? grp.nunits : 1) * sizeof(*grp.slist));
        grp.sstart = calloc(ns + 1, sizeof(*grp.sstart));
        uint32_t *ustr = calloc(grp.nunits ? grp.nunits : 1, sizeof(*ustr));
        if (!grp.slist || !grp.sstart || !ustr)
        {
            free(ustr);
            goto nomem;
        }
        /* the stratum of a unit: of its first position */
        unsigned char *seen = grp.cluster ? calloc(grp.nunits ? grp.nunits : 1, 1) : NULL;
        if (grp.cluster && !seen)
        {
            free(ustr);
            goto nomem;
        }
        for (size_t i = 0; i < n; i++)
        {
            size_t u = grp.cluster ? grp.cluster[i] : i;
            uint32_t s = job->stratum ? job->stratum[lo + i] : 0;
            if (seen)
            {
                if (seen[u])
                    continue;
                seen[u] = 1;
            }
            ustr[u] = s;
        }
        free(seen);
        for (size_t u = 0; u < grp.nunits; u++)
            grp.sstart[ustr[u] + 1]++;
        for (size_t s = 0; s < ns; s++)
            grp.sstart[s + 1] += grp.sstart[s];
        size_t *cur = malloc((ns ? ns : 1) * sizeof(*cur));
        if (!cur)
        {
            free(ustr);
            goto nomem;
        }
        memcpy(cur, grp.sstart, ns * sizeof(*cur));
        for (size_t u = 0; u < grp.nunits; u++)
            grp.slist[cur[ustr[u]]++] = (uint32_t)u;
        free(cur);
        free(ustr);
    }
    if (grp.fweights && !grp.cluster && grp.nstrata <= 1)
    {
        grp.bmass = malloc(nb * sizeof(double));
        if (!grp.bmass)
            goto nomem;
        for (size_t b = 0; b < nb; b++)
        {
            size_t blo = b * CI_BB, bhi = blo + CI_BB < n ? blo + CI_BB : n;
            double f = 0.0;
            for (size_t i = blo; i < bhi; i++)
                f += grp.w[i];
            grp.bmass[b] = f;
        }
    }
    cnt = malloc((grp.nunits ? grp.nunits : 1) * sizeof(*cnt));
    blocks = malloc(nb * sizeof(*blocks));
    kb = malloc(nb * sizeof(*kb));
    vals = malloc((size_t)job->reps * ncol * sizeof(*vals));
    if (!cnt || !blocks || !kb || !vals)
        goto nomem;
    if (grp.K)
    {
        subsums = malloc(nb * grp.K * subcols * sizeof(*subsums));
        subgini = malloc(grp.K * sizeof(*subgini));
        fstart = malloc((grp.K + 1) * sizeof(*fstart));
        if (!subsums || !subgini || !fstart)
            goto nomem;
        const size_t f0 = job->cell_fine[g];
        for (size_t k = 0; k <= grp.K; k++)
            fstart[k] = job->fine_starts[f0 + k] - lo;
        grp.fpos = job->fine_pos + lo;
        grp.fstart = fstart;
    }

    for (int r = 0; r < job->reps; r++)
    {
        if (ctools_cancel_requested())
        {
            rc = STATA_ERR_CANCELLED;
            break;
        }
        ci_bdraw(&grp, job->seed, (size_t)r, cnt, kb, team);
        rc = ci_brep_values(plan, job->ndecomp, &grp, cnt, blocks, nb, subsums, subcols, subgini,
                           vals + (size_t)r * ncol, team);
        if (rc != STATA_OK)
            break;
    }

    if (rc == STATA_OK)
    {
        col = malloc((size_t)job->reps * sizeof(*col));
        if (!col)
            goto nomem;
        const double z = job->z;
        for (size_t j = 0; j < ncol; j++)
        {
            size_t nv = 0;
            ci_sum s = {0, 0};
            for (int r = 0; r < job->reps; r++)
            {
                double v = vals[(size_t)r * ncol + j];
                if (v < mv)
                {
                    col[nv++] = v;
                    ci_sum_add(&s, v);
                }
            }
            const size_t at = g * ncol + j;
            const double est = job->estimates[at];
            job->nrep[at] = (double)nv;
            job->se[at] = job->lb[at] = job->ub[at] = mv;
            if (nv < 2 || !(est < mv))
                continue;
            const double mean = ci_sum_value(&s) / (double)nv;
            ci_sum d = {0, 0};
            for (size_t r = 0; r < nv; r++)
                ci_sum_add(&d, (col[r] - mean) * (col[r] - mean));
            const double se = sqrt(ci_sum_value(&d) / (double)(nv - 1));
            job->se[at] = se;
            if (job->pctci)
            {
                qsort(col, nv, sizeof(*col), ci_cmp_double);
                const double tail = (100.0 - job->level) / 2.0;
                job->lb[at] = ci_rep_pctile(col, nv, tail);
                job->ub[at] = ci_rep_pctile(col, nv, 100.0 - tail);
            }
            else
            {
                job->lb[at] = ci_storable(est - z * se, mv);
                job->ub[at] = ci_storable(est + z * se, mv);
            }
        }
    }
    goto done;

nomem:
    rc = STATA_ERR_MEMORY;
done:
    free(col);
    free(vals);
    free(cnt);
    free(kb);
    free(fstart);
    free(blocks);
    free(subsums);
    free(subgini);
    free(grp.lr);
    for (int k = 0; k < CI_MAX_ALPHA; k++)
        free(grp.pw[k]);
    free(grp.slist);
    free(grp.sstart);
    free(grp.bmass);
    return rc;
}

stata_retcode ci_boot_run(const ci_boot_job *job)
{
    const int threads = job->threads > 0 ? job->threads : 1;
    stata_retcode status = STATA_OK;
    /* large groups one after another, each with the team */
    for (size_t g = 0; g < job->G && status == STATA_OK; g++)
    {
        size_t n = job->starts[g + 1] - job->starts[g];
        if (threads > 1 && n >= CI_BOOT_BIG)
            status = ci_boot_group(job, g, threads);
    }
    if (status != STATA_OK)
        return status;
    int failed = 0;
    #pragma omp parallel for schedule(dynamic, 1) num_threads(threads) if (threads > 1 && job->G > 1) \
        reduction(| : failed)
    for (size_t g = 0; g < job->G; g++)
    {
        size_t n = job->starts[g + 1] - job->starts[g];
        if (threads > 1 && n >= CI_BOOT_BIG)
            continue;
        if (failed)
            continue;
        stata_retcode rc = ci_boot_group(job, g, 1);
        if (rc == STATA_ERR_MEMORY)
            failed |= 1;
        else if (rc == STATA_ERR_CANCELLED)
            failed |= 2;
    }
    if (failed & 1)
        return STATA_ERR_MEMORY;
    if (failed & 2)
        return STATA_ERR_CANCELLED;
    return STATA_OK;
}
