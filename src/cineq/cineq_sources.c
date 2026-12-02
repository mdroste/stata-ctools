/*
 * cineq_sources.c
 *
 * Decomposition of inequality by income source, total income x being the
 * sum of the sources x_k:
 *
 *   Lerman and Yitzhaki (1985), as descogini and sgini's source
 *   decomposition compute it, for the Gini and every S-Gini parameter nu:
 *     G(nu) = sum_k s_k R_k G_k = sum_k s_k C_k
 *   with s_k = m_k / m the source's share of the total, G_k its own
 *   (S-)Gini, C_k its concentration index in the order of total income
 *   (the S-Gini formula with x_k in place of x, sorted by x), R_k = C_k / G_k
 *   the Gini correlation, s_k C_k its contribution, s_k C_k / G its share
 *   of inequality and s_k C_k / G - s_k the elasticity of G to a uniform
 *   percentage change in the source.
 *
 *   Shorrocks (1982), as ineqfac computes it: the natural decomposition of
 *   the variance, cov(x_k, x) / var(x), the source's share of inequality for
 *   any index that decomposes this way.
 *
 * Observations tied in total income share one weight of the S-Gini
 * formula, the difference of (1 - F)^nu across the tie (cineq_internal.h),
 * divided among them by their weights; so ties need no order and a
 * concentration index does not depend on how sort breaks them. The
 * contributions add up to G exactly as the sources add up to x.
 *
 * Each source's own index sorts its values within every group
 * (cineq_sort.c, all groups at once); the sums run over groups and sources
 * in parallel, each in a fixed order, so the results do not depend on the
 * number of threads.
 *
 * Output: for each group, nsrc + 1 rows (the sources, then the total) of
 * CI_SRC_FIXED + CI_SRC_PERNU * nnu columns:
 *   mean, share, Shorrocks share, then for each nu: index G_k(nu),
 *   concentration C_k(nu), Gini correlation, contribution, share of
 *   inequality, elasticity.
 */

#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "cineq_internal.h"
#include "cineq_sources.h"
#include "ctools_cancel.h"

/* The S-Gini weight of each position of a sorted segment, for parameter nu:
 * tied values share the weight of their tie, each by its weight */
static void ci_src_weights(const double *xs, const double *w, size_t n, double W, double nu,
                           double *phi)
{
    const double inv_W = 1.0 / W;
    double C = 0.0;
    size_t i = 0;
    while (i < n)
    {
        size_t j = i;
        double Wb = 0.0;
        while (j < n && xs[j] == xs[i])
        {
            Wb += w ? w[j] : 1.0;
            j++;
        }
        C += Wb;
        double r = (W - C) * inv_W;
        if (r < 0.0)
            r = 0.0;
        const double d = ci_sgini_delta(r, Wb * inv_W, nu) / Wb;
        for (size_t p = i; p < j; p++)
            phi[p] = d * (w ? w[p] : 1.0);
        i = j;
    }
}

/* sum d (m - v) / m over values v in ascending order with weights w: the
 * S-Gini of v */
static double ci_src_own(const double *v, const double *w, size_t n, double W, double m, double nu,
                         double mv)
{
    if (m == 0.0 || !(W > 0.0))
        return mv;
    const double inv_W = 1.0 / W;
    double C = 0.0;
    ci_sum acc = {0, 0};
    for (size_t i = 0; i < n; i++)
    {
        const double wi = w ? w[i] : 1.0;
        C += wi;
        double r = (W - C) * inv_W;
        if (r < 0.0)
            r = 0.0;
        ci_sum_add(&acc, ci_sgini_delta(r, wi * inv_W, nu) * (m - v[i]));
    }
    return ci_sum_value(&acc) / m;
}

static inline double ci_ratio(double a, double b, double mv)
{
    return a < mv && b < mv && b != 0.0 ? a / b : mv;
}

/* Normalize only the affected group. Unrelated by() groups can have very
 * different units, so a single global scale could erase a small group. */
static stata_retcode ci_sources_scaled(const ci_src_input *in, size_t g, double *out)
{
    const size_t lo = in->starts[g], n = in->starts[g + 1] - lo;
    double xu = fmax(fabs(in->xs[lo]), fabs(in->xs[lo + n - 1])), wu = 1.0;
    if (xu == 0.0) xu = 1.0;
    if (in->w)
    {
        wu = 0.0;
        for (size_t i = 0; i < n; i++) if (in->w[lo + i] > wu) wu = in->w[lo + i];
    }
    double *x = malloc(n * sizeof(*x)), *w = in->w ? malloc(n * sizeof(*w)) : NULL;
    uint32_t *idx = malloc(n * sizeof(*idx));
    double **src = calloc(in->nsrc, sizeof(*src));
    stata_retcode rc = STATA_ERR_MEMORY;
    if (!x || (in->w && !w) || !idx || !src) goto done;
    for (size_t k = 0; k < in->nsrc; k++)
    {
        src[k] = malloc(n * sizeof(**src));
        if (!src[k]) goto done;
        for (size_t i = 0; i < n; i++) src[k][i] = in->src[k][in->idx[lo + i]] / xu;
    }
    for (size_t i = 0; i < n; i++)
    {
        x[i] = in->xs[lo + i] / xu;
        if (w) w[i] = in->w[lo + i] / wu;
        idx[i] = (uint32_t)i;
    }
    const size_t starts[] = {0, n};
    ci_src_input scaled = *in;
    scaled.G = 1; scaled.starts = starts; scaled.xs = x; scaled.w = w;
    scaled.idx = idx; scaled.src = (const double *const *)src;
    rc = ci_sources_compute(&scaled, out);
    if (rc == STATA_OK)
    {
        const size_t ncol = CI_SRC_FIXED + CI_SRC_PERNU * (size_t)in->nnu;
        for (size_t k = 0; k <= in->nsrc; k++)
            if (out[k * ncol] < in->missval)
                out[k * ncol] = ci_storable(out[k * ncol] * xu, in->missval);
    }
done:
    if (src) for (size_t k = 0; k < in->nsrc; k++) free(src[k]);
    free(src); free(idx); free(w); free(x);
    return rc;
}

stata_retcode ci_sources_compute(const ci_src_input *in, double *out)
{
    const size_t G = in->G, nsrc = in->nsrc, N = in->starts[G];
    const int nnu = in->nnu;
    const size_t ncol = CI_SRC_FIXED + CI_SRC_PERNU * (size_t)nnu;
    const double mv = in->missval;
    int threads = in->threads > 0 ? in->threads : 1;
    stata_retcode status = STATA_OK;

    double *phi = malloc((N ? N : 1) * (size_t)nnu * sizeof(*phi));
    double *xk = malloc((N ? N : 1) * sizeof(*xk));       /* a source, in total-income order */
    double *wk = in->w ? malloc((N ? N : 1) * sizeof(*wk)) : NULL;
    double *vk = malloc((N ? N : 1) * sizeof(*vk));       /* a source, in its own order */
    uint64_t *keys = malloc((N ? N : 1) * sizeof(*keys));
    uint64_t *skeys = malloc((N ? N : 1) * sizeof(*skeys));
    uint32_t *ix = malloc((N ? N : 1) * sizeof(*ix));
    uint32_t *six = malloc((N ? N : 1) * sizeof(*six));
    double *gW = malloc((G ? G : 1) * 2 * sizeof(*gW)); /* each group's W and m */
    if (!phi || !xk || (in->w && !wk) || !vk || !keys || !skeys || !ix || !six || !gW)
    {
        status = STATA_ERR_MEMORY;
        goto done;
    }

    /* each group's totals and the S-Gini weights in total-income order */
    #pragma omp parallel for schedule(dynamic, 8) num_threads(threads) if (threads > 1 && G > 1)
    for (size_t g = 0; g < G; g++)
    {
        const size_t lo = in->starts[g], n = in->starts[g + 1] - lo;
        const double *x = in->xs + lo, *w = in->w ? in->w + lo : NULL;
        ci_sum sW = {0, 0}, sT = {0, 0};
        for (size_t i = 0; i < n; i++)
        {
            ci_sum_add(&sW, w ? w[i] : 1.0);
            ci_sum_add(&sT, (w ? w[i] : 1.0) * x[i]);
        }
        const double W = ci_sum_value(&sW), T = ci_sum_value(&sT), m = T / W;
        const double xmax = fmax(fabs(x[0]), fabs(x[n - 1]));
        const double variance_bound = (xmax * xmax) * W;
        if (ci_scale_needed(W, T, x[0], x[n - 1], 1) ||
            (xmax > 0.0 && (!(variance_bound >= DBL_MIN) || variance_bound > DBL_MAX / 8.0)))
        {
            gW[2 * g] = NAN; /* repaired after the ordinary groups */
            continue;
        }
        gW[2 * g] = W;
        gW[2 * g + 1] = m;
        for (int q = 0; q < nnu; q++)
            ci_src_weights(x, w, n, W, in->nu[q], phi + (size_t)q * N + lo);
    }
    if (ctools_cancel_requested())
    {
        status = STATA_ERR_CANCELLED;
        goto done;
    }

    /* the total row of each group: x is the sum of its sources */
    #pragma omp parallel for schedule(dynamic, 8) num_threads(threads) if (threads > 1 && G > 1)
    for (size_t g = 0; g < G; g++)
    {
        if (!isfinite(gW[2 * g])) continue;
        const size_t lo = in->starts[g], n = in->starts[g + 1] - lo;
        const double *x = in->xs + lo, *w = in->w ? in->w + lo : NULL;
        const double m = gW[2 * g + 1];
        double *row = out + (g * (nsrc + 1) + nsrc) * ncol;
        row[0] = ci_storable(m, mv);
        row[1] = 1.0;
        row[2] = 1.0;
        for (int q = 0; q < nnu; q++)
        {
            const double *ph = phi + (size_t)q * N + lo;
            ci_sum acc = {0, 0};
            for (size_t i = 0; i < n; i++)
                ci_sum_add(&acc, ph[i] * (m - x[i]));
            const double Gq = m > 0.0 ? ci_sum_value(&acc) / m : mv;
            double *c = row + CI_SRC_FIXED + CI_SRC_PERNU * (size_t)q;
            c[0] = ci_storable(Gq, mv);
            c[1] = c[0];
            c[2] = Gq < mv ? 1.0 : mv;
            c[3] = c[0];
            c[4] = Gq < mv && Gq != 0.0 ? 1.0 : mv;
            c[5] = Gq < mv && Gq != 0.0 ? 0.0 : mv;
        }
        (void)w;
    }

    for (size_t k = 0; k < nsrc && status == STATA_OK; k++)
    {
        const double *src = in->src[k];
        /* the source in total-income order; its own order, by group */
        #pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1 && N >= 100000)
        for (size_t p = 0; p < N; p++)
        {
            const double v = src[in->idx[p]];
            xk[p] = v;
            keys[p] = ci_key(v);
            ix[p] = (uint32_t)p;
        }
        status = ci_sort_segments(keys, ix, in->starts, G, skeys, six, threads);
        if (status != STATA_OK)
            break;
        #pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1 && N >= 100000)
        for (size_t p = 0; p < N; p++)
        {
            vk[p] = ci_unkey(keys[p]);
            if (wk)
                wk[p] = in->w[ix[p]];
        }

        #pragma omp parallel for schedule(dynamic, 8) num_threads(threads) if (threads > 1 && G > 1)
        for (size_t g = 0; g < G; g++)
        {
            if (!isfinite(gW[2 * g])) continue;
            const size_t lo = in->starts[g], n = in->starts[g + 1] - lo;
            const double *x = in->xs + lo, *w = in->w ? in->w + lo : NULL;
            const double *xv = xk + lo;
            const double W = gW[2 * g], m = gW[2 * g + 1];
            ci_sum sk = {0, 0};
            for (size_t i = 0; i < n; i++)
                ci_sum_add(&sk, (w ? w[i] : 1.0) * xv[i]);
            const double mk = ci_sum_value(&sk) / W;
            /* Shorrocks: cov(x_k, x) / var(x) */
            ci_sum cxy = {0, 0}, cxx = {0, 0};
            for (size_t i = 0; i < n; i++)
            {
                const double wi = w ? w[i] : 1.0, dx = x[i] - m;
                ci_sum_add(&cxy, wi * (xv[i] - mk) * dx);
                ci_sum_add(&cxx, wi * dx * dx);
            }
            double *row = out + (g * (nsrc + 1) + k) * ncol;
            const double share = m != 0.0 ? mk / m : mv;
            row[0] = ci_storable(mk, mv);
            row[1] = ci_storable(share, mv);
            row[2] = ci_storable(ci_ratio(ci_sum_value(&cxy), ci_sum_value(&cxx), mv), mv);
            const double *own = vk + lo, *ownw = wk ? wk + lo : NULL;
            const double *total = out + (g * (nsrc + 1) + nsrc) * ncol;
            for (int q = 0; q < nnu; q++)
            {
                const double *ph = phi + (size_t)q * N + lo;
                ci_sum acc = {0, 0};
                for (size_t i = 0; i < n; i++)
                    ci_sum_add(&acc, ph[i] * (mk - xv[i]));
                const double contrib = m > 0.0 ? ci_sum_value(&acc) / m : mv;
                const double Gk = ci_src_own(own, ownw, n, W, mk, in->nu[q], mv);
                const double Ck = contrib < mv && share < mv && share != 0.0 ? contrib / share : mv;
                const double Gtot = total[CI_SRC_FIXED + CI_SRC_PERNU * (size_t)q];
                const double rel = ci_ratio(contrib, Gtot, mv);
                double *c = row + CI_SRC_FIXED + CI_SRC_PERNU * (size_t)q;
                c[0] = ci_storable(Gk, mv);
                c[1] = ci_storable(Ck, mv);
                c[2] = ci_storable(ci_ratio(Ck, Gk, mv), mv);
                c[3] = ci_storable(contrib, mv);
                c[4] = ci_storable(rel, mv);
                c[5] = rel < mv && share < mv ? ci_storable(rel - share, mv) : mv;
            }
        }
        if (ctools_cancel_requested())
            status = STATA_ERR_CANCELLED;
    }
    for (size_t g = 0; g < G && status == STATA_OK; g++)
        if (!isfinite(gW[2 * g]))
            status = ci_sources_scaled(in, g, out + g * (nsrc + 1) * ncol);

done:
    free(phi);
    free(xk);
    free(wk);
    free(vk);
    free(keys);
    free(skeys);
    free(ix);
    free(six);
    free(gW);
    return status;
}

int ci_sources_check(const double *x, const double *const *src, size_t nsrc, size_t n,
                     size_t *bad_row)
{
    int ok = 1;
    size_t first = (size_t)-1;
    #pragma omp parallel for schedule(static) reduction(&& : ok) if (n >= 200000)
    for (size_t i = 0; i < n; i++)
    {
        /* Normalize before summing: the tolerance must not depend on income
           units, and large, offsetting sources must not overflow the check. */
        double unit = fabs(x[i]);
        for (size_t k = 0; k < nsrc; k++)
            if (fabs(src[k][i]) > unit) unit = fabs(src[k][i]);
        if (unit == 0.0) continue;
        ci_sum sum = {0, 0};
        double scale = fabs(x[i]) / unit;
        for (size_t k = 0; k < nsrc; k++)
        {
            const double value = src[k][i] / unit;
            ci_sum_add(&sum, value);
            scale += fabs(value);
        }
        if (fabs(ci_sum_value(&sum) - x[i] / unit) > 1e-6 * scale)
        {
            ok = 0;
            #pragma omp critical(ci_sources_check)
            if (i < first)
                first = i;
        }
    }
    *bad_row = first;
    return ok;
}
