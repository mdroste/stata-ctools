/*
 * hdfe_fe_recover.c
 *
 * Fixed-effect coefficients from the fixed-effect component (see
 * hdfe_fe_recover.h). Moved unchanged from creghdfe's store_fixed_effects so
 * that bootstrap replicates can run it without the SPI.
 * Part of the ctools Stata plugin suite
 */

#include "hdfe_fe_recover.h"
#include "../ctools_cancel.h"

/* proj less its (weighted) level means of effect g, which are added to
 * update; level_mean is scratch */
static void project_effect(const HDFE_State *S, ST_int g, ST_double *proj, ST_double *update,
                           ST_double *level_mean)
{
    const ST_int N = S->N;
    const FE_Factor *f = &S->factors[g];
    memset(level_mean, 0, (size_t)f->num_levels * sizeof(*level_mean));
    for (ST_int i = 0; i < N; i++)
    {
        ST_double weight = S->weights ? S->weights[i] : 1.0;
        level_mean[f->levels[i] - 1] += weight * proj[i];
    }
    for (ST_int level = 0; level < f->num_levels; level++)
    {
        ST_double count = S->weights ? f->weighted_counts[level] : f->counts[level];
        level_mean[level] = count > 0 ? level_mean[level] / count : 0;
        update[level] += level_mean[level];
    }
    for (ST_int i = 0; i < N; i++)
        proj[i] -= level_mean[f->levels[i] - 1];
}

typedef struct
{
    const HDFE_State *S;
    ST_double *level_mean;
} sweep_ctx;

static void sweep_effects(void *ctx, ST_double *proj, ST_double **update)
{
    const sweep_ctx *c = ctx;
    const ST_int G = c->S->G;
    for (ST_int g = 0; g < G; g++)
        project_effect(c->S, g, proj, update[g], c->level_mean);
    for (ST_int g = G - 2; g >= 0; g--)
        project_effect(c->S, g, proj, update[g], c->level_mean);
}

ST_retcode hdfe_fe_recover_cg(const HDFE_State *S, hdfe_fe_sweep sweep, void *ctx, ST_double scale,
                              ST_double sum_w, ST_int done, ST_double *error, ST_double **alpha)
{
    /* T v = v - (what the symmetric sweep leaves of v) is self-adjoint and
     * positive definite on the span of the effects, which holds d. Each
     * vector v (r = T error, the direction p, and q = T p) comes with the
     * coefficients that produce it. */
    const ST_int N = S->N, G = S->G;
    const ST_double *w = S->weights;
    ST_retcode rc = 430;
    size_t levels = 0;
    for (ST_int g = 0; g < G; g++)
        levels += (size_t)S->factors[g].num_levels;
    ST_double *vec = malloc((size_t)N * 3 * sizeof(*vec));
    ST_double *coef = calloc((levels > 0 ? levels : 1) * 3, sizeof(*coef));
    ST_double **update = malloc((size_t)G * sizeof(*update));
    if (!vec || !coef || !update)
    {
        free(vec);
        free(coef);
        free(update);
        return 920;
    }
    ST_double *r = vec, *p = vec + N, *q = p + N;
    ST_double *cr = coef, *cp = coef + levels, *cq = cp + levels;
    ST_double rr = 0.0;
    size_t at = 0;
    for (ST_int g = 0; g < G; g++)
    {
        update[g] = cr + at;
        at += (size_t)S->factors[g].num_levels;
    }
    memcpy(r, error, (size_t)N * sizeof(*r));
    sweep(ctx, r, update);
    for (ST_int i = 0; i < N; i++)
    {
        r[i] = error[i] - r[i];
        rr += (w ? w[i] : 1.0) * r[i] * r[i];
    }
    memcpy(p, r, (size_t)N * sizeof(*p));
    memcpy(cp, cr, levels * sizeof(*cp));
    for (ST_int iteration = done; iteration < S->maxiter; iteration++)
    {
        if (ctools_cancel_requested())
        {
            rc = 1;
            break;
        }
        ST_double change = 0.0;
        for (ST_int i = 0; i < N; i++)
            change += (w ? w[i] : 1.0) * fabs(r[i]) / (fabs(error[i]) + scale);
        if (change / sum_w <= S->tolerance)
        {
            rc = 0;
            break;
        }
        memcpy(q, p, (size_t)N * sizeof(*q));
        memset(cq, 0, levels * sizeof(*cq));
        at = 0;
        for (ST_int g = 0; g < G; g++)
        {
            update[g] = cq + at;
            at += (size_t)S->factors[g].num_levels;
        }
        sweep(ctx, q, update);
        ST_double pq = 0.0;
        for (ST_int i = 0; i < N; i++)
        {
            q[i] = p[i] - q[i];
            pq += (w ? w[i] : 1.0) * p[i] * q[i];
        }
        const ST_double step = rr / pq;
        if (!(pq > 0.0) || !isfinite(step))
            break;
        ST_double rr_new = 0.0;
        for (ST_int i = 0; i < N; i++)
        {
            error[i] -= step * p[i];
            r[i] -= step * q[i];
            rr_new += (w ? w[i] : 1.0) * r[i] * r[i];
        }
        at = 0;
        for (ST_int g = 0; g < G; g++)
            for (ST_int level = 0; level < S->factors[g].num_levels; level++)
                alpha[g][level] += step * cp[at++];
        const ST_double beta = rr_new / rr;
        rr = rr_new;
        for (ST_int i = 0; i < N; i++)
            p[i] = r[i] + beta * p[i];
        for (size_t c = 0; c < levels; c++)
        {
            cr[c] -= step * cq[c];
            cp[c] = cr[c] + beta * cp[c];
        }
    }
    free(vec);
    free(coef);
    free(update);
    return rc;
}

ST_retcode hdfe_fe_recover(const HDFE_State *S, ST_double *error, ST_double **alpha)
{
    ST_int N = S->N, G = S->G;
    ST_retcode rc = 0;
    ST_double *proj = malloc((size_t)N * sizeof(*proj));
    ST_double **update = calloc((size_t)G, sizeof(*update));
    ST_double scale = 1.0;
    ST_int max_levels = 1;
    for (ST_int g = 0; g < G; g++)
        if (S->factors[g].num_levels > max_levels)
            max_levels = S->factors[g].num_levels;
    ST_double *level_mean = malloc((size_t)max_levels * sizeof(*level_mean));
    if (!proj || !update || !level_mean)
    {
        rc = 920;
        goto cleanup;
    }
    for (ST_int g = 0; g < G; g++)
    {
        update[g] = calloc((size_t)S->factors[g].num_levels, sizeof(**update));
        if (!update[g])
        {
            rc = 920;
            goto cleanup;
        }
    }
    for (ST_int i = 0; i < N; i++)
    {
        if (fabs(error[i]) > scale)
            scale = fabs(error[i]);
    }
    ST_double sum_w = 0.0;
    for (ST_int i = 0; i < N; i++)
        sum_w += S->weights ? S->weights[i] : 1.0;
    ST_int converged = 0;
    const ST_int first =
        S->maxiter < HDFE_FE_RECOVER_SWITCH(G) ? S->maxiter : HDFE_FE_RECOVER_SWITCH(G);
    for (ST_int iteration = 0; iteration < first; iteration++)
    {
        if (ctools_cancel_requested()) { rc = 1; goto cleanup; }
        /* One forward sweep on the current error: proj = error - the error
         * left after projecting out each effect in turn */
        memcpy(proj, error, (size_t)N * sizeof(*proj));
        for (ST_int g = 0; g < G; g++)
        {
            memset(update[g], 0, (size_t)S->factors[g].num_levels * sizeof(**update));
            project_effect(S, g, proj, update[g], level_mean);
        }
        ST_double num = 0.0, den = 0.0, change = 0.0;
        for (ST_int i = 0; i < N; i++)
        {
            ST_double weight = S->weights ? S->weights[i] : 1.0;
            ST_double step = error[i] - proj[i];
            proj[i] = step;
            num += weight * error[i] * step;
            den += weight * step * step;
            change += weight * fabs(step) / (fabs(error[i]) + scale);
        }
        if (change / sum_w <= S->tolerance)
        {
            converged = 1;
            break;
        }
        /* Steepest-descent step length along the sweep */
        ST_double t = den > 0.0 ? num / den : 1.0;
        if (!isfinite(t))
            t = 1.0;
        for (ST_int i = 0; i < N; i++)
            error[i] -= t * proj[i];
        for (ST_int g = 0; g < G; g++)
        {
            for (ST_int level = 0; level < S->factors[g].num_levels; level++)
                alpha[g][level] += t * update[g][level];
        }
    }
    if (!converged)
        rc = S->maxiter > first
                 ? hdfe_fe_recover_cg(S, sweep_effects, &(sweep_ctx){S, level_mean}, scale, sum_w,
                                      first, error, alpha)
                 : 430;
cleanup:
    for (ST_int g = 0; update && g < G; g++)
        free(update[g]);
    free(update);
    free(proj);
    free(level_mean);
    return rc;
}
