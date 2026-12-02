/*
 * cineq_decomp.c
 *
 * Decomposition of one group's inequality by population subgroups, as
 * ineqdeco computes it, and of the Gini coefficient (an addition).
 *
 * With v_k = W_k / W (population share), lambda_k = m_k / m (relative mean)
 * and theta_k = v_k lambda_k (income share):
 *   GE(a)   within  = sum v_k lambda_k^a GE_k(a)
 *           between = GE(a) of the distribution in which everyone has the
 *                     mean of their subgroup
 *   A(e)    within  = sum v_k lambda_k A_k(e)                 (ineqdeco)
 *           between = 1 - Yede / sum v_k Yede_k               (ineqdeco;
 *                     Blackorby, Donaldson and Auersperg 1981, eq. 17)
 *   Gini    within  = sum v_k theta_k G_k
 *           between = Gini of the subgroup means
 *           overlap = Gini - within - between (Pyatt 1976; Lambert and
 *                     Aronson 1993): zero when the subgroups' ranges do not
 *                     overlap
 */

#include <stdlib.h>
#include <string.h>

#include "cineq_internal.h"

size_t ci_decomp_columns(const ci_plan *plan)
{
    size_t columns = 0;
    for (size_t j = 0; j < plan->nstats; j++)
    {
        ci_kind kind = plan->stats[j].kind;
        if (kind == CI_GE || kind == CI_ATK)
            columns += 2;
        else if (kind == CI_GINI)
            columns += 3;
    }
    return columns;
}

double ci_ge_between(double alpha, const double *v, const double *r, size_t K)
{
    ci_sum s = {0, 0};
    for (size_t k = 0; k < K; k++)
    {
        if (v[k] <= 0.0)
            continue;
        const double d = r[k] - 1.0;
        ci_sum_add(&s, v[k] * ci_ge_term(alpha, d, r[k], log(r[k])));
    }
    return ci_sum_value(&s) * ci_ge_scale(alpha);
}

typedef struct
{
    double m;
    double W;
} ci_mean_weight;

static int ci_cmp_mean(const void *a, const void *b)
{
    double x = ((const ci_mean_weight *)a)->m, y = ((const ci_mean_weight *)b)->m;
    return (x > y) - (x < y);
}

void ci_decomp_compute(const ci_plan *plan, const ci_decomp_input *in, double *out)
{
    const double mv = plan->missval;
    const size_t K = in->K, nstats = plan->nstats;
    const double m = ci_mom_mean(&in->total);
    double vstack[64], rstack[64];
    double *v = K <= 64 ? vstack : malloc(K * sizeof(*v));
    double *r = K <= 64 ? rstack : malloc(K * sizeof(*r));
    ci_mean_weight *mw = NULL;
    const int ok = v && r && isfinite(m) && m < mv;
    if (ok)
    {
        for (size_t k = 0; k < K; k++)
        {
            v[k] = ci_mom_share(&in->mom[k], &in->total);
            r[k] = in->mom[k].W > 0.0 && m != 0.0 ? ci_mom_mean(&in->mom[k]) / m : 1.0;
        }
    }
    size_t at = 0;
    for (size_t j = 0; j < nstats; j++)
    {
        const ci_stat *s = &plan->stats[j];
        if (s->kind != CI_GE && s->kind != CI_ATK && s->kind != CI_GINI)
            continue;
        const size_t ncol = s->kind == CI_GINI ? 3 : 2;
        double within = mv, between = mv, overlap = mv;
        const int signed_index = s->kind == CI_GINI || (s->kind == CI_GE && s->a == 2.0);
        int complete = ok && m != 0.0 && (signed_index || m > 0.0) && in->whole[j] < mv;
        if (ok && m == 0.0 && signed_index && in->whole[j] == 0.0)
            within = between = overlap = 0.0; /* the all-zero convention */
        for (size_t k = 0; k < K && complete; k++)
            if (v[k] > 0.0)
                complete = signed_index && r[k] == 0.0 ?
                    isfinite(s->kind == CI_GINI ? in->mom[k].gini_mean : in->mom[k].zero_sd) :
                    in->sub[k * nstats + j] < mv && (signed_index || r[k] > 0.0);
        if (complete && s->kind == CI_GE)
        {
            const double a = s->a;
            ci_sum acc = {0, 0};
            for (size_t k = 0; k < K; k++)
                if (v[k] > 0.0)
                {
                    if (a == 2.0 && r[k] == 0.0)
                    {
                        const double sd = (in->mom[k].zero_sd * in->mom[k].xunit) / m;
                        ci_sum_add(&acc, (0.5 * v[k] * sd) * sd);
                    }
                    else
                        ci_sum_add(&acc, v[k] * pow(r[k], a) * in->sub[k * nstats + j]);
                }
            within = ci_sum_value(&acc);
            ci_sum bacc = {0, 0};
            for (size_t k = 0; k < K; k++)
                if (v[k] > 0.0)
                {
                    const double mk = ci_mom_mean(&in->mom[k]);
                    /* Subtract before dividing: r-1 loses digits when the
                     * subgroup means are almost equal. */
                    const double d = (mk - m) / m;
                    ci_sum_add(&bacc, v[k] * ci_ge_term(a, d, r[k],
                        a == 2.0 ? 0.0 : ci_log_ratio(mk, m, d)));
                }
            between = ci_sum_value(&bacc) * ci_ge_scale(a);
        }
        else if (complete && s->kind == CI_ATK)
        {
            /* Yede = m (1 - A) */
            ci_sum acc = {0, 0};
            for (size_t k = 0; k < K; k++)
            {
                if (v[k] <= 0.0)
                    continue;
                const double Ak = in->sub[k * nstats + j];
                ci_sum_add(&acc, v[k] * r[k] * Ak);
            }
            within = ci_sum_value(&acc);
            if (within < 1.0)
                between = (in->whole[j] - within) / (1.0 - within);
        }
        else if (complete && s->kind == CI_GINI)
        {
            ci_sum acc = {0, 0};
            for (size_t k = 0; k < K; k++)
                if (v[k] > 0.0)
                {
                    const double contribution = r[k] == 0.0 ?
                        (in->mom[k].gini_mean * in->mom[k].xunit) / m :
                        r[k] * in->sub[k * nstats + j];
                    ci_sum_add(&acc, v[k] * v[k] * contribution);
                }
            within = ci_sum_value(&acc);
            /* the Gini of the subgroup means, by ineqdeco's formula: the
             * subgroups in ascending order of their means, each a tie */
            if (!mw)
                mw = malloc((K ? K : 1) * sizeof(*mw));
            if (mw)
            {
                for (size_t k = 0; k < K; k++)
                {
                    mw[k].m = v[k] > 0.0 ? ci_mom_mean(&in->mom[k]) : m;
                    mw[k].W = v[k];
                }
                qsort(mw, K, sizeof(*mw), ci_cmp_mean);
                ci_sum g = {0, 0};
                double C = 0.0;
                for (size_t k = 0; k < K; k++)
                {
                    C += mw[k].W;
                    const double d = (mw[k].m - m) / m;
                    ci_sum_add(&g, mw[k].W * (2.0 * C - mw[k].W - 1.0) *
                                    (isfinite(d) ? d : mw[k].m / m - 1.0));
                }
                between = ci_sum_value(&g);
                overlap = in->whole[j] - within - between;
            }
        }
        out[at] = ci_storable(within, mv);
        out[at + 1] = ci_storable(between, mv);
        if (ncol == 3)
            out[at + 2] = ci_storable(overlap, mv);
        at += ncol;
    }
    free(mw);
    if (v != vstack)
        free(v);
    if (r != rstack)
        free(r);
}
