/*
 * cineq_internal.h
 *
 * Types shared by the cineq modules:
 *   cineq_impl.c    arguments, the sample, groups, the compute/fetch/store calls
 *   cineq_sort.c    each group's values in ascending order (radix sorts)
 *   cineq_stats.c   every statistic of one sorted group (the point estimates)
 *   cineq_decomp.c  subgroup decompositions within each group
 *   cineq_boot.c    bootstrap replications
 *
 * A "segment" is a run of values in ascending order with their weights: one
 * by() group, or one bygroup() subgroup within a by() group. Every statistic
 * is computed from segments; nothing else is read once the values are
 * sorted.
 */

#ifndef CINEQ_INTERNAL_H
#define CINEQ_INTERNAL_H

#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include "stplugin.h"
#include "ctools_data.h"

#define CINEQ_MODULE "cineq"

/* Statistics. Their parameters are in ci_stat.a and ci_stat.b. */
typedef enum
{
    CI_N = 0, /* observations */
    CI_SUMW,  /* sum of weights */
    CI_MEAN,
    CI_SD,    /* as summarize with aweights: sqrt(n/(n-1) sum f (x-m)^2) */
    CI_VAR,
    CI_MIN,
    CI_MAX,
    CI_TOTAL,   /* sum w x */
    CI_PCT,     /* percentile a, summarize's weighted definition */
    CI_PRATIO,  /* percentile a / percentile b */
    CI_IQR,     /* p75 - p25 */
    CI_GINI,    /* ineqdeco's Gini */
    CI_GE,      /* generalized entropy GE(a) */
    CI_ATK,     /* Atkinson A(a), a = inequality aversion */
    CI_EDE,     /* equally distributed equivalent income Yede(a) */
    CI_WELF,    /* social welfare W(a) */
    CI_WGINI,   /* Sen's welfare index mean * (1 - Gini) */
    CI_CV,      /* coefficient of variation, population sd / mean */
    CI_VLOG,    /* variance of logs (population) */
    CI_SDLOG,   /* standard deviation of logs (population) */
    CI_HOOVER,  /* Hoover (Robin Hood, Schutz) index sum f |x-m| / (2m) */
    CI_RMD,     /* relative mean deviation sum f |x-m| / m */
    CI_LGMEAN,  /* log of the mean */
    CI_TOP,     /* share of the top a percent */
    CI_BOTTOM,  /* share of the bottom a percent */
    CI_LORENZ,  /* Lorenz ordinate L(a/100) */
    CI_GLORENZ, /* generalized Lorenz ordinate mean * L(a/100) */
    CI_SHARE,   /* share of the population between percentiles a and b */
    CI_SRATIO,  /* share above percentile a / share below percentile b */
    CI_SGINI,   /* S-Gini (extended Gini) with parameter nu = a */
    /* sumdist's quantile groups: group j = a of b groups by xtile's rule */
    CI_QSH,     /* the group's share of the total */
    CI_QCUSH,   /* the share of groups 1 .. j */
    CI_QGL,     /* mean * QCUSH, the generalized Lorenz ordinate */
    CI_QCUT,    /* the group's largest value (j < b) */
    CI_QREL,    /* QCUT / median */
    CI_NKINDS
} ci_kind;

typedef struct
{
    ci_kind kind;
    double a, b;
    /* filled by ci_plan_build: indexes into the plan's tables */
    int ia, ib;
} ci_stat;

#define CI_MAX_ALPHA 32
#define CI_MAX_TARGETS 512

/*
    What one pass over a segment has to accumulate for a list of
    statistics: the distinct entropy parameters (GE alphas, and 1 - e for
    the Atkinson family), the distinct percentiles, the distinct Lorenz
    points, and which sums are needed.
*/
typedef struct
{
    const ci_stat *stats;
    size_t nstats;
    int nalpha;
    double alpha[CI_MAX_ALPHA];
    int npct;
    double pct[CI_MAX_TARGETS]; /* ascending, in (0, 100) */
    int nlor;
    double lor[CI_MAX_TARGETS]; /* ascending fractions, in (0, 1) */
    int nnu;
    double nu[CI_MAX_ALPHA];    /* the distinct S-Gini parameters */
    int need_m2, need_abs, need_log, need_gini, need_pass2, need_qgroups;
    int nonpositive;            /* values <= 0 may be present */
    double missval;
} ci_plan;

/* Builds the tables of plan from stats[0 .. nstats). Returns 0 or 198
 * (too many distinct parameters). */
int ci_plan_build(ci_plan *plan, const ci_stat *stats, size_t nstats, int nonpositive,
                  double missval);
/* The index of percentile p in the table of the plan, or -1 */
int ci_pct_find(const ci_plan *plan, double p);

/* The moments a decomposition needs besides the statistics */
typedef struct
{
    double W, T, n;
    /* Normally both units are one. Extreme segments retain scaled moments
     * so a representable mean/share survives an overflowing raw total. */
    double xunit, wunit;
    /* Population SD when the mean is zero, and mean times the signed Gini.
     * Both are in xunit units and remain defined for zero-mean subgroups. */
    double zero_sd, gini_mean;
} ci_moments;

static inline double ci_mom_mean(const ci_moments *m)
{
    return (m->T / m->W) * m->xunit;
}

static inline double ci_mom_weight(const ci_moments *m)
{
    return m->W * m->wunit;
}

static inline double ci_mom_share(const ci_moments *sub, const ci_moments *total)
{
    return (sub->W / total->W) * (sub->wunit / total->wunit);
}

/* Check once per segment/replication, outside the observation loops. The
 * bound covers the raw Gini rank-income products as well as its divisor. */
static inline int ci_scale_needed(double W, double T, double xmin, double xmax, int gini)
{
    if (!(W >= DBL_MIN) || !isfinite(W) || !isfinite(T))
        return 1;
    const double x = fmax(fabs(xmin), fabs(xmax));
    if (x > 0.0 && x * W < DBL_MIN)
        return 1; /* a finite mean must not be lost in tiny weighted totals */
    if (T == 0.0 && x > 0.0 && (x > 1e150 || x < 1e-150))
        return 1; /* the zero-mean subgroup's centered dispersion */
    if (!gini)
        return 0;
    if (W < sqrt(DBL_MIN) || W > sqrt(DBL_MAX / 8.0))
        return 1; /* the rank product forms two weights before multiplying x */
    const double bound = (x * W) * W;
    return x > 0.0 && (!(bound >= DBL_MIN) || bound > DBL_MAX / 8.0);
}

/* Only used when restoring extreme units: avoid an intermediate underflow or
 * overflow even when the product of all three factors is representable. */
static inline double ci_product3(double a, double b, double c)
{
    int ea, eb, ec;
    const double fa = frexp(a, &ea), fb = frexp(b, &eb), fc = frexp(c, &ec);
    return scalbn((fa * fb) * fc, ea + eb + ec);
}

/*
    The statistics of one segment: x[0 .. n) ascending, w[0 .. n) their
    weights (NULL: every weight is one). out[k] receives statistic k of the
    plan (missval where it is not defined); mom, when not NULL, the
    segment's moments. threads > 1 lets the passes over a long segment run
    in parallel; the result does not depend on threads. Returns STATA_OK or
    STATA_ERR_MEMORY.
*/
stata_retcode ci_segment_stats(const ci_plan *plan, const double *x, const double *w, size_t n,
                               double *out, ci_moments *mom, int threads);

/* ---------------------------------------------------------------------------
   Sorting (cineq_sort.c)
   --------------------------------------------------------------------------- */

/* Monotone map of a double to an unsigned key, and back (-0 is taken as +0) */
static inline uint64_t ci_key(double x)
{
    union
    {
        double d;
        uint64_t u;
    } v;
    v.d = x + 0.0;
    return (v.u >> 63) ? ~v.u : (v.u | UINT64_C(0x8000000000000000));
}

static inline double ci_unkey(uint64_t k)
{
    union
    {
        double d;
        uint64_t u;
    } v;
    v.u = (k >> 63) ? (k & UINT64_C(0x7FFFFFFFFFFFFFFF)) : ~k;
    return v.d;
}

/*
    Sorts each segment [starts[s], starts[s+1]) of keys ascending, stably,
    carrying idx along (idx may be NULL). scratch_keys and scratch_idx hold
    as many elements as keys (scratch_idx only when idx is given). Returns
    STATA_OK, STATA_ERR_MEMORY or STATA_ERR_CANCELLED.
*/
stata_retcode ci_sort_segments(uint64_t *keys, uint32_t *idx, const size_t *starts,
                               size_t nsegments, uint64_t *scratch_keys, uint32_t *scratch_idx,
                               int threads);

/* ---------------------------------------------------------------------------
   Decomposition (cineq_decomp.c)
   --------------------------------------------------------------------------- */

/*
    One group split into K subgroups: their sizes and the statistics of
    each subgroup (sub[k * nstats + j]), the statistics of the whole group
    (whole[j]). Writes the decomposition columns of the group to out, in
    the order ci_decomp_columns lists them.
*/
typedef struct
{
    size_t K;
    const ci_moments *mom;  /* [K] */
    const double *sub;      /* [K * nstats] */
    const double *whole;    /* [nstats] */
    ci_moments total;
} ci_decomp_input;

/* The number of decomposition columns for the statistics of plan */
size_t ci_decomp_columns(const ci_plan *plan);
/* STATA_OK, or STATA_ERR_MEMORY with nothing usable in out */
stata_retcode ci_decomp_compute(const ci_plan *plan, const ci_decomp_input *in, double *out);

/* ---------------------------------------------------------------------------
   Shared helpers
   --------------------------------------------------------------------------- */

/* A computed number as Stata stores it: missing when not finite or in the
 * range of the missing values */
static inline double ci_storable(double value, double missval)
{
    return value < missval && value >= -1.7976931348623157e308 ? value : missval;
}

/* Neumaier's compensated sum */
typedef struct
{
    double s, c;
} ci_sum;

static inline void ci_sum_add(ci_sum *acc, double v)
{
    double t = acc->s + v;
    if ((acc->s >= 0 ? acc->s : -acc->s) >= (v >= 0 ? v : -v))
        acc->c += (acc->s - t) + v;
    else
        acc->c += (v - t) + acc->s;
    acc->s = t;
}

static inline double ci_sum_value(const ci_sum *acc)
{
    return acc->s + acc->c;
}

/*
    The entropy term of one observation for parameter alpha, given
    d = x/m - 1 and lr = log(x/m): (r^a - 1 - a (r - 1)), which has the sign
    of a (a - 1) and sums, with weights, to a (a - 1) GE(a) for a not 0 or 1;
    r - 1 - log r for a = 0 and r log r - r + 1 for a = 1 sum to GE(0) and
    GE(1). Subtracting the linear term (whose weighted sum is zero) leaves
    terms of one sign, so the sum has no cancellation. r = 0 (x = 0) is
    allowed for a > 0.
*/
/* Keep log1p's accuracy near equality without rounding a small positive x/m
   to zero by reconstructing it as 1 + (x-m)/m. */
static inline double ci_log_ratio(double x, double m, double d)
{
    if (fabs(d) < 0.5)
        return log1p(d);
    const double r = x / m;
    return r > 0.0 && isfinite(r) ? log(r) : log(x) - log(m);
}

static inline double ci_ge_term(double alpha, double d, double r, double lr)
{
    if (alpha == 2.0)
        return d * d;
    if (alpha == 1.0)
    {
        if (fabs(d) < 1e-4)
            return d * d * (0.5 + d * (-1.0 / 6.0 + d * (1.0 / 12.0 +
                   d * (-1.0 / 20.0 + d / 30.0))));
        return r == 0.0 ? 1.0 : r * lr - d;
    }
    if (alpha == 0.0)
    {
        if (fabs(d) < 1e-4)
            return d * d * (0.5 + d * (-1.0 / 3.0 + d * (0.25 + d * (-0.2 + d / 6.0))));
        return d - lr;
    }
    if (alpha == -1.0)
        return r > 0.0 ? d * d / r : d * d * exp(-lr);
    if (alpha == 0.5)
    {
        /* sqrt(r) - 1 - (r - 1)/2 = -d^2 / (2 (1 + sqrt(r))^2), exactly */
        double s = 1.0 + sqrt(r);
        return -(d * d) / (2.0 * s * s);
    }
    if (r == 0.0 && lr == -INFINITY)
        return alpha - 1.0;
    if (fabs(d) < 1e-4 && fabs(alpha * d) < 1e-4)
    {
        /* The binomial series after removing its constant and linear terms.
         * Terms through d^6 leave relative error below double precision in
         * this range, without subtracting two first-order quantities. */
        double p = 1.0 + (alpha - 5.0) * d / 6.0;
        p = 1.0 + (alpha - 4.0) * d * p / 5.0;
        p = 1.0 + (alpha - 3.0) * d * p / 4.0;
        p = 1.0 + (alpha - 2.0) * d * p / 3.0;
        return (0.5 * alpha * (alpha - 1.0)) * (d * d) * p;
    }
    /* Near one, eliminate the linear term before taking the difference.
     * Both remaining terms scale with alpha - 1. */
    if (fabs(alpha - 1.0) < 0.25 && r > 0.0)
        return r * expm1((alpha - 1.0) * lr) - (alpha - 1.0) * d;
    return expm1(alpha * lr) - alpha * d;
}

/*
    The S-Gini weight of an observation (or a block of tied ones) holding
    population share f, with share r of the population above it:
    (r + f)^nu - r^nu, the difference of the weighting function (1 - F)^nu
    across it. Computed without cancellation: as a sum of positive terms for
    whole nu, and factoring out the larger power otherwise. The weights of a
    distribution add up to one.
*/
static inline double ci_sgini_delta(double r, double f, double nu)
{
    if (f <= 0.0)
        return 0.0;
    if (r <= 0.0)
        return pow(f, nu);
    const double a = r + f;
    if (nu == 2.0)
        return f * (a + r);
    if (nu == floor(nu) && nu >= 1.0 && nu <= 16.0)
    {
        /* a^n - r^n = f (a^(n-1) + a^(n-2) r + ... + r^(n-1)) */
        const int k = (int)nu;
        double s = 0.0, ap = 1.0, rp = 1.0;
        double rpow[16];
        for (int i = 0; i < k; i++)
        {
            rpow[i] = rp;
            rp *= r;
        }
        for (int i = k - 1; i >= 0; i--)
        {
            s += ap * rpow[i];
            ap *= a;
        }
        return f * s;
    }
    return -pow(a, nu) * expm1(-nu * log1p(f / r));
}

/* The scaling that turns the summed terms into GE(alpha) */
static inline double ci_ge_scale(double alpha)
{
    return (alpha == 0.0 || alpha == 1.0) ? 1.0 : 1.0 / (alpha * (alpha - 1.0));
}

#endif /* CINEQ_INTERNAL_H */
