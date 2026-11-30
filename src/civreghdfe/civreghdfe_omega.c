/*
    civreghdfe_omega.c
    Covariance matrix of the IV moment conditions (port of ivreg2's m_omega)

    S sums the moment contributions u_i = e_i (x) z_i of the estimation
    sample with the structure of the requested VCE:
      - homoskedastic:  (E'WE/N) (x) Z'WZ; with a kernel (AC) plus, for each
        lag tau, kw(tau) * (sig_tau (x) ZZ_tau + its transpose), where
        sig_tau = sum w_t w_s e_t e_s'/N and ZZ_tau = sum w_t w_s z_t z_s'
        over the pairs s = t - tau
      - heteroskedastic: sum c_i u_i u_i' (c = w^2 for aw/pw, w for fw); with
        a kernel (HAC) plus kw(tau) * sum w_t w_s (u_t u_s' + u_s u_t')
      - cluster: sum_g h_g h_g', h_g = sum_{i in g} w_i u_i; two-way:
        S(c1) + S(c2) - S(c1 x c2); two-way with a kernel (c1 = panel,
        c2 = time): S(c1) + Driscoll-Kraay(c2) - HAC, the HAC S taking the
        place of the intersection
      - Driscoll-Kraay: h_p summed per time period, sum_p h_p h_p' plus
        kw(tau) * sum_p (h_p h_{p-tau}' + h_{p-tau} h_p')
    Kernel lags are actual time differences (t - s)/tdelta within a panel,
    as ivreg2 pairs t with L(tau).t: a gap or a dropped observation breaks
    the pair and an empty period contributes nothing. Lag windows use lags
    1..bw, spectral windows every lag up to T/tdelta - 1 (T = time span).
    With center (ivreg2's option), the contributions are centered at
    m = sum_i c_i u_i / N (c_i = w_i^2 for aw/pw, w_i for fw): the
    heteroskedastic and kernel sums use w_i (u_i - m), the cluster and
    period sums add w_i u_i - m per observation, as ivreg2's S does; the
    homoskedastic forms are unchanged.
*/

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "civreghdfe_omega.h"
#include "civreghdfe_matrix.h"
#include "civreghdfe_vce.h"
#include "../ctools_config.h"
#include "../ctools_ols.h"
#include "../ctools_hdfe_utils.h"

/* Lags summed by a kernel: bw for lag windows; every lag up to
   T/tdelta - 1 for the spectral windows (Quadratic Spectral, Daniell,
   Tent; m_omega's TAU) */
static ST_int omega_max_lag(ST_int kernel, ST_double bw, ST_int tmax_idx, ST_double tdelta)
{
    if (kernel <= 0) return 0;
    if (CIVREGHDFE_KERNEL_SPECTRAL(kernel)) {
        if (tdelta <= 0.0) tdelta = 1.0;
        ST_double tau = floor((ST_double)tmax_idx - 1.0 + 1.0 / tdelta + 1e-9);
        /* clamped in double: 1/tdelta can push it past INT_MAX */
        return tau > 0.0 ? (tau < 2147483646.0 ? (ST_int)tau : 2147483646) : 0;
    }
    /* the lags up to a real bandwidth */
    return bw >= 1.0 ? (bw < 2147483646.0 ? (ST_int)floor(bw) : 2147483646) : 0;
}

typedef struct { ST_int a, b, i; } omega_key;

static int cmp_key(const void *x, const void *y)
{
    const omega_key *p = (const omega_key *)x, *q = (const omega_key *)y;
    if (p->a != q->a) return p->a < q->a ? -1 : 1;
    if (p->b != q->b) return p->b < q->b ? -1 : 1;
    return (p->i > q->i) - (p->i < q->i);
}

ST_retcode civ_omega_init(civ_omega *om, ST_int kind, ST_int kernel, ST_double bw,
                          ST_int N, ST_double N_eff, const ST_double *w, ST_int wtype,
                          const ST_int *cl1, ST_int ncl1,
                          const ST_int *cl2, ST_int ncl2,
                          const civreghdfe_ts *ts)
{
    memset(om, 0, sizeof(*om));
    om->N = N;
    om->N_eff = N_eff;
    om->w = (w && wtype != 0) ? w : NULL;
    om->wtype = om->w ? wtype : 0;
    om->kind = kind;
    om->kernel = (kind != CIV_OMEGA_CLUSTER) ? kernel : 0;
    om->bw = bw;
    om->cl1 = cl1; om->ncl1 = ncl1;
    om->cl2 = cl2; om->ncl2 = ncl2;
    om->owns = 1;

    if (om->kernel > 0 || kind == CIV_OMEGA_DKRAAY) {
        if (!ts || !ts->tidx) return 198;
        om->tidx = ts->tidx;
        om->tmax_idx = ts->tmax_idx;
        om->tdelta = ts->tdelta;
        om->max_lag = omega_max_lag(om->kernel, bw, ts->tmax_idx, ts->tdelta);
    }

    /* Two-way: intersection clusters by sorting the (c1, c2) pairs (with a
       kernel the HAC S takes their place) */
    if (kind == CIV_OMEGA_TWOWAY && om->kernel <= 0) {
        ST_int g = 0;
        om->cl12 = (ST_int *)ctools_safe_malloc2((size_t)N, sizeof(ST_int));
        /* 1-based ids in ascending (c1, c2) order */
        if (!om->cl12 || ctools_intersect_cluster_ids_sorted(cl1, cl2, N, om->cl12, &g) != 0) {
            civ_omega_free(om);
            return 920;
        }
        for (ST_int i = 0; i < N; i++) om->cl12[i] += 1;
        om->ncl12 = g;
    }

    /* Kernel lags within panels: observations sorted by (panel, time) */
    if (om->kernel > 0 && (kind == CIV_OMEGA_IID || kind == CIV_OMEGA_ROBUST || kind == CIV_OMEGA_TWOWAY)) {
        ST_int P = (ts->panel && ts->num_panels > 0) ? ts->num_panels : 1;
        omega_key *key = (omega_key *)ctools_safe_malloc2((size_t)N, sizeof(omega_key));
        om->order = (ST_int *)ctools_safe_malloc2((size_t)N, sizeof(ST_int));
        om->pstart = (ST_int *)calloc((size_t)P + 1, sizeof(ST_int));
        if (!key || !om->order || !om->pstart) { free(key); civ_omega_free(om); return 920; }
        for (ST_int i = 0; i < N; i++) {
            key[i].a = ts->panel ? ts->panel[i] - 1 : 0;
            key[i].b = ts->tidx[i];
            key[i].i = i;
        }
        qsort(key, (size_t)N, sizeof(omega_key), cmp_key);
        for (ST_int j = 0; j < N; j++) {
            om->order[j] = key[j].i;
            if (key[j].a >= 0 && key[j].a < P) om->pstart[key[j].a + 1]++;
        }
        for (ST_int p = 0; p < P; p++) om->pstart[p + 1] += om->pstart[p];
        om->npanels = P;
        free(key);
    }
    return 0;
}

civ_omega civ_omega_with_kernel(const civ_omega *om, ST_int kernel)
{
    civ_omega c = *om;
    c.owns = 0;
    if (c.kind != CIV_OMEGA_CLUSTER) {
        /* A copy can switch kernels, not add one: the lag structure is built
           by civ_omega_init only when the original has a kernel. */
        if (kernel > 0 && om->kernel <= 0) kernel = 0;
        c.kernel = kernel;
        c.max_lag = omega_max_lag(kernel, c.bw, c.tmax_idx, c.tdelta);
    }
    return c;
}

void civ_omega_free(civ_omega *om)
{
    if (!om || !om->owns) return;
    free(om->cl12); om->cl12 = NULL;
    free(om->order); om->order = NULL;
    free(om->pstart); om->pstart = NULL;
}

/* S += scale * (A (x) B) (trans = 0) or its transpose (trans = 1); A is K x K,
   B is L x L, S is (K*L) x (K*L), all column-major */
static void add_kron(ST_double *S, const ST_double *A, ST_int K, const ST_double *B, ST_int L,
                     ST_double scale, int trans)
{
    ST_int D = K * L;
    for (ST_int k2 = 0; k2 < K; k2++)
        for (ST_int l2 = 0; l2 < L; l2++)
            for (ST_int k1 = 0; k1 < K; k1++)
                for (ST_int l1 = 0; l1 < L; l1++) {
                    ST_double v = trans ? A[k1 * K + k2] * B[l1 * L + l2]
                                        : A[k2 * K + k1] * B[l2 * L + l1];
                    S[(size_t)(k2 * L + l2) * D + (k1 * L + l1)] += scale * v;
                }
}

/* u = e_i (x) z_i (length K*L), less the centering vector mc (NULL = none) */
static inline void moment_row(const ST_double *E, ST_int K, const ST_double *Z, ST_int L,
                              ST_int N, ST_int i, const ST_double *mc, ST_double *u)
{
    for (ST_int k = 0; k < K; k++) {
        ST_double e = E[(size_t)k * N + i];
        for (ST_int l = 0; l < L; l++) u[k * L + l] = e * Z[(size_t)l * N + i];
    }
    if (mc)
        for (ST_int d = 0; d < K * L; d++) u[d] -= mc[d];
}

/* center: m = sum_i c_i u_i / N_eff, c = w^2 (aw/pw), w (fw), 1 */
static ST_retcode omega_center(const civ_omega *om, const ST_double *E, ST_int K,
                               const ST_double *Z, ST_int L, ST_double **mc)
{
    ST_int D = K * L, N = om->N;
    const ST_double *w = om->w;
    *mc = (ST_double *)calloc((size_t)D, sizeof(ST_double));
    if (!*mc) return 920;
    for (ST_int d = 0; d < D; d++) {
        const ST_double *e = E + (size_t)(d / L) * N;
        const ST_double *z = Z + (size_t)(d % L) * N;
        ST_double acc = 0.0;
        for (ST_int i = 0; i < N; i++) {
            ST_double c = 1.0;
            if (w) c = (om->wtype == 2) ? w[i] : w[i] * w[i];
            if (om->mult && w && om->wtype != 2) c /= om->mult[i];
            acc += c * (e[i] * z[i]);
        }
        (*mc)[d] = acc / om->N_eff;
    }
    return 0;
}

/* Iterator over the pairs (now, lag) of observations in the same panel
   whose time indices differ by exactly tau (a two-pointer scan of each
   panel's time-sorted observations) */
typedef struct {
    const civ_omega *om;
    const ST_int *ob;
    ST_int tau, p, m, a, b;
} pair_iter;

static void pair_begin(pair_iter *it, const civ_omega *om, ST_int tau)
{
    it->om = om; it->ob = NULL; it->tau = tau;
    it->p = -1; it->m = 0; it->a = 0; it->b = 0;
}

static int pair_next(pair_iter *it, ST_int *now, ST_int *lagobs)
{
    const civ_omega *om = it->om;
    const ST_int *t = om->tidx;
    for (;;) {
        while (it->b >= it->m) {
            if (++it->p >= om->npanels) return 0;
            it->ob = om->order + om->pstart[it->p];
            it->m = om->pstart[it->p + 1] - om->pstart[it->p];
            it->a = 0; it->b = 1;
            /* skip panels spanning fewer than tau periods */
            if (it->m < 2 || t[it->ob[it->m - 1]] - t[it->ob[0]] < it->tau) it->m = 0;
        }
        ST_int b = it->b++;
        ST_int target = t[it->ob[b]] - it->tau;
        if (target < t[it->ob[0]]) continue;
        while (t[it->ob[it->a]] < target) it->a++;
        if (t[it->ob[it->a]] != target) continue;
        *now = it->ob[b];
        *lagobs = it->ob[it->a];
        return 1;
    }
}

/* Sum over groups of h_g h_g', h_g = sum_{i in g} w_i u_i (1-based ids);
   sign +1 or -1. Used for clusters and Driscoll-Kraay periods (with the
   kernel lags when kernel > 0). */
static ST_retcode omega_groups(const civ_omega *om, const ST_double *E, ST_int K,
                               const ST_double *Z, ST_int L, const ST_int *gid, ST_int G,
                               ST_int use_kernel, ST_double sign, const ST_double *mc,
                               ST_double *S)
{
    ST_int D = K * L, N = om->N;
    /* h is stored by moment: h[d * G + g] is component d of group g's sum */
    ST_double *h = (ST_double *)ctools_safe_calloc3((size_t)G, (size_t)D, sizeof(ST_double));
    if (!h) return 920;

    /* Every component of every group accumulates over the group's
       observations in order. With fewer components than threads and the rows
       grouped (ids never decreasing: every group one run, as in a panel
       sorted by its unit) the threads take stretches of rows that end where a
       run ends instead, each adding every component of its groups. */
    int grouped = 0;
#ifdef _OPENMP
    const int threads = ctools_get_openmp_threads();
    if (gid && !om->mult && !omp_in_parallel() && D < threads &&
        (size_t)N * (size_t)D > 200000) {
        int down = 0;
        ST_int i;
        #pragma omp parallel for schedule(static) reduction(| : down)
        for (i = 1; i < N; i++) down |= gid[i] < gid[i - 1];
        grouped = !down && gid[0] >= 1 && gid[N - 1] <= G;
    }
    if (grouped) {
        #pragma omp parallel num_threads(threads)
        {
            const int team = omp_get_num_threads(), me = omp_get_thread_num();
            ST_int r0 = (ST_int)((long long)N * me / team);
            ST_int r1 = (ST_int)((long long)N * (me + 1) / team);
            while (r0 > 0 && r0 < N && gid[r0] == gid[r0 - 1]) r0++;
            while (r1 > 0 && r1 < N && gid[r1] == gid[r1 - 1]) r1++;
            for (ST_int c = 0; c < D; c++) {
                const ST_double *e = E + (size_t)(c / L) * N;
                const ST_double *z = Z + (size_t)(c % L) * N;
                ST_double *hd = h + (size_t)c * G;
                const ST_double md = mc ? mc[c] : 0.0;
                /* om->mult is NULL here: one copy of each row */
                if (om->w) {
                    for (ST_int i = r0; i < r1; i++) hd[gid[i] - 1] += om->w[i] * (e[i] * z[i]) - md;
                } else {
                    for (ST_int i = r0; i < r1; i++) hd[gid[i] - 1] += e[i] * z[i] - md;
                }
            }
        }
    }
#endif
    ST_int d;
    #pragma omp parallel for schedule(static) if (D > 1 && (size_t)N * (size_t)D > 200000)
    for (d = 0; d < (grouped ? 0 : D); d++) {
        const ST_double *e = E + (size_t)(d / L) * N;
        const ST_double *z = Z + (size_t)(d % L) * N;
        ST_double *hd = h + (size_t)d * G;
        ST_double md = mc ? mc[d] : 0.0;
        for (ST_int i = 0; i < N; i++) {
            ST_int g = gid ? gid[i] - 1 : om->tidx[i];
            if (g < 0 || g >= G) continue;
            ST_double wi = om->w ? om->w[i] : 1.0;
            /* A bootstrap replicate's row stands for mult copies (om->w
               already carries the multiplicity), and each copy is centered */
            ST_double copies = om->mult ? om->mult[i] : 1.0;
            hd[g] += wi * (e[i] * z[i]) - copies * md;
        }
    }

    /* Bootstrap replicates resampling the clusters: each group's count
       (its rows share it); the lag-0 products are divided by it */
    ST_double *gm = NULL;
    if (om->mult && om->mult_groups && gid) {
        gm = (ST_double *)malloc((size_t)G * sizeof(ST_double));
        if (!gm) { free(h); return 920; }
        for (ST_int g = 0; g < G; g++) gm[g] = 1.0;
        for (ST_int i = 0; i < N; i++) {
            ST_int g = gid[i] - 1;
            if (g >= 0 && g < G) gm[g] = om->mult[i];
        }
    }

    ST_int maxlag = use_kernel ? om->max_lag : 0;
    if (maxlag >= G) maxlag = G - 1;
    for (ST_int tau = 0; tau <= maxlag; tau++) {
        ST_double kw = civreghdfe_kernel_weight(om->kernel, tau, om->bw);
        if (kw == 0.0) continue;
        ST_double f = sign * kw;
        /* S[r, c] adds the groups' products in group order; the elements of
           S are independent */
        ST_int e;
        #pragma omp parallel for schedule(static) if (D > 1 && (size_t)G * (size_t)D * (size_t)D > 200000)
        for (e = 0; e < D * D; e++) {
            const ST_int c = e / D, r = e % D;
            const ST_double *hc = h + (size_t)c * G;
            const ST_double *hr = h + (size_t)r * G;
            ST_double acc = S[e];
            if (tau == 0 && gm) {
                for (ST_int g = 0; g < G; g++) acc += f * hr[g] * hc[g] / gm[g];
            } else if (tau == 0) {
                for (ST_int g = 0; g < G; g++) acc += f * hr[g] * hc[g];
            } else {
                for (ST_int g = tau; g < G; g++)
                    acc += f * (hr[g] * hc[g - tau] + hr[g - tau] * hc[g]);
            }
            S[e] = acc;
        }
    }
    free(h);
    free(gm);
    return 0;
}

/* Heteroskedastic S (HC; with a kernel HAC), added to S with the given
   sign: lag 0 = sum c_i u_i u_i', c = w^2 (aw/pw) or w (fw), and for each
   kernel lag kw(tau) * sum w_t w_s (u_t u_s' + u_s u_t') */
static ST_retcode omega_hetero(const civ_omega *om, const ST_double *E, ST_int K,
                               const ST_double *Z, ST_int L, ST_double sign,
                               const ST_double *mc, ST_double *S)
{
    ST_int N = om->N, D = K * L;
    const ST_double *w = om->w;
    size_t DD = (size_t)D * D;
    /* Threads' partial sums are added in thread order, so the last bits
       depend on their number. A bootstrap replicate (om->mult) already runs
       on a worker of the replicate scheduler: it sums serially, so that its
       S does not depend on the scheduling (and opens no nested team). */
    int nt = om->mult ? 1 : ctools_get_openmp_threads();
    if (nt < 1) nt = 1;
    ST_int maxlag = om->kernel > 0 ? om->max_lag : 0;

    ST_double *buf = (ST_double *)ctools_safe_calloc3((size_t)nt, DD + 2 * (size_t)D, sizeof(ST_double));
    if (!buf) return 920;
    size_t per = DD + 2 * (size_t)D;
    #pragma omp parallel num_threads(nt) if (N > 5000 && nt > 1)
    {
        int t = 0;
#ifdef _OPENMP
        t = omp_get_thread_num();
#endif
        ST_double *Sl = buf + (size_t)t * per, *u = Sl + DD;
        #pragma omp for schedule(static)
        for (ST_int i = 0; i < N; i++) {
            ST_double c = 1.0;
            if (w) c = (om->wtype == 2) ? w[i] : w[i] * w[i];
            if (om->mult && w && om->wtype != 2) c /= om->mult[i];
            moment_row(E, K, Z, L, N, i, mc, u);
            for (ST_int b = 0; b < D; b++) {
                ST_double cb = c * u[b];
                ST_double *Sb = Sl + (size_t)b * D;
                for (ST_int a = 0; a < D; a++) Sb[a] += u[a] * cb;
            }
        }
    }

    /* HAC lags: kw(tau) * sum w_t w_s (u_t u_s' + u_s u_t'). Lags go to the
       threads round-robin: a static assignment keeps each thread's partial
       sum, and so the result, the same from run to run. */
    if (maxlag > 0) {
        #pragma omp parallel for schedule(static, 1) num_threads(nt) if (maxlag > 1 && nt > 1)
        for (ST_int tau = 1; tau <= maxlag; tau++) {
            int t = 0;
#ifdef _OPENMP
            t = omp_get_thread_num();
#endif
            ST_double kw = civreghdfe_kernel_weight(om->kernel, tau, om->bw);
            if (kw == 0.0) continue;
            ST_double *Sl = buf + (size_t)t * per, *u = Sl + DD, *v = u + D;
            ST_int now, lagobs;
            pair_iter it;
            pair_begin(&it, om, tau);
            while (pair_next(&it, &now, &lagobs)) {
                ST_double wv = kw * (w ? w[now] * w[lagobs] : 1.0);
                moment_row(E, K, Z, L, N, now, mc, u);
                moment_row(E, K, Z, L, N, lagobs, mc, v);
                for (ST_int b = 0; b < D; b++) {
                    ST_double *Sb = Sl + (size_t)b * D;
                    ST_double vb = wv * v[b], ub = wv * u[b];
                    for (ST_int a = 0; a < D; a++) Sb[a] += u[a] * vb + v[a] * ub;
                }
            }
        }
    }
    for (int t = 0; t < nt; t++) {
        const ST_double *Sl = buf + (size_t)t * per;
        for (size_t j = 0; j < DD; j++) S[j] += sign * Sl[j];
    }
    free(buf);
    return 0;
}

/* Eigen-decomposition of the symmetric n x n A (column-major) by cyclic
   Jacobi sweeps: eigenvalues in ev, eigenvectors in the columns of Q.
   Returns 0, or -1 on allocation failure. */
ST_int civ_sym_eigvec(const ST_double *A, ST_int n, ST_double *ev, ST_double *Q)
{
    ST_double *D = (ST_double *)malloc((size_t)n * n * sizeof(ST_double));
    if (!D) return -1;
    memcpy(D, A, (size_t)n * n * sizeof(ST_double));
    memset(Q, 0, (size_t)n * n * sizeof(ST_double));
    for (ST_int i = 0; i < n; i++) Q[(size_t)i * n + i] = 1.0;
    for (ST_int sweep = 0; sweep < 100; sweep++) {
        ST_double off = 0.0, diag = 0.0;
        for (ST_int j = 0; j < n; j++)
            for (ST_int i = 0; i < n; i++) {
                ST_double a = D[(size_t)j * n + i];
                if (i == j) diag += a * a; else off += a * a;
            }
        if (off <= 1e-30 * diag || off == 0.0) break;
        for (ST_int p = 0; p < n - 1; p++) {
            for (ST_int q = p + 1; q < n; q++) {
                ST_double apq = D[(size_t)q * n + p];
                if (apq == 0.0) continue;
                ST_double app = D[(size_t)p * n + p], aqq = D[(size_t)q * n + q];
                ST_double theta = (aqq - app) / (2.0 * apq);
                ST_double t = (theta >= 0.0 ? 1.0 : -1.0) / (fabs(theta) + sqrt(theta * theta + 1.0));
                ST_double c = 1.0 / sqrt(t * t + 1.0), s = t * c;
                for (ST_int k = 0; k < n; k++) {
                    ST_double dkp = D[(size_t)p * n + k], dkq = D[(size_t)q * n + k];
                    D[(size_t)p * n + k] = c * dkp - s * dkq;
                    D[(size_t)q * n + k] = s * dkp + c * dkq;
                }
                for (ST_int k = 0; k < n; k++) {
                    ST_double dpk = D[(size_t)k * n + p], dqk = D[(size_t)k * n + q];
                    D[(size_t)k * n + p] = c * dpk - s * dqk;
                    D[(size_t)k * n + q] = s * dpk + c * dqk;
                }
                for (ST_int k = 0; k < n; k++) {
                    ST_double vkp = Q[(size_t)p * n + k], vkq = Q[(size_t)q * n + k];
                    Q[(size_t)p * n + k] = c * vkp - s * vkq;
                    Q[(size_t)q * n + k] = s * vkp + c * vkq;
                }
            }
        }
    }
    for (ST_int i = 0; i < n; i++) ev[i] = D[(size_t)i * n + i];
    free(D);
    return 0;
}

/* ivreg2's psd0 / psda: S = Q max(L, 0) Q' or Q |L| Q' (D x D) */
static ST_retcode omega_make_psd(ST_double *S, ST_int D, ST_int psd)
{
    if (D <= 0) return 0;
    ST_double *ev = (ST_double *)malloc((size_t)D * sizeof(ST_double));
    ST_double *Q = (ST_double *)malloc((size_t)D * D * sizeof(ST_double));
    if (!ev || !Q || civ_sym_eigvec(S, D, ev, Q) != 0) { free(ev); free(Q); return 920; }
    for (ST_int k = 0; k < D; k++) {
        if (ev[k] < 0.0) ev[k] = (psd == 2) ? -ev[k] : 0.0;
    }
    for (ST_int j = 0; j < D; j++)
        for (ST_int i = 0; i <= j; i++) {
            ST_double s = 0.0;
            for (ST_int k = 0; k < D; k++) s += Q[(size_t)k * D + i] * ev[k] * Q[(size_t)k * D + j];
            S[(size_t)j * D + i] = s;
            S[(size_t)i * D + j] = s;
        }
    free(ev); free(Q);
    return 0;
}

static ST_retcode omega_build_raw(const civ_omega *om, const ST_double *E, ST_int K,
                                  const ST_double *Z, ST_int L, ST_double *S);

ST_retcode civ_omega_build(const civ_omega *om, const ST_double *E, ST_int K,
                           const ST_double *Z, ST_int L, ST_double *S)
{
    ST_retcode rc = omega_build_raw(om, E, K, Z, L, S);
    if (!rc && om->psd) rc = omega_make_psd(S, K * L, om->psd);
    return rc;
}

static ST_retcode omega_build_raw(const civ_omega *om, const ST_double *E, ST_int K,
                                  const ST_double *Z, ST_int L, ST_double *S)
{
    ST_int N = om->N, D = K * L;
    const ST_double *w = om->w;
    size_t DD = (size_t)D * D;
    memset(S, 0, DD * sizeof(ST_double));

    /* centering applies to every non-homoskedastic form */
    ST_double *mc = NULL;
    if (om->center && om->kind != CIV_OMEGA_IID && omega_center(om, E, K, Z, L, &mc))
        return 920;
    if (om->kind == CIV_OMEGA_CLUSTER) {
        ST_retcode rc = omega_groups(om, E, K, Z, L, om->cl1, om->ncl1, 0, 1.0, mc, S);
        free(mc);
        return rc;
    }
    if (om->kind == CIV_OMEGA_TWOWAY) {
        ST_retcode rc = omega_groups(om, E, K, Z, L, om->cl1, om->ncl1, 0, 1.0, mc, S);
        if (om->kernel > 0) {
            /* ivreg2's two-way clustering on panel and time with a kernel:
               panel clusters + Driscoll-Kraay over the periods - HAC */
            if (!rc) rc = omega_groups(om, E, K, Z, L, NULL, om->tmax_idx + 1, 1, 1.0, mc, S);
            if (!rc) rc = omega_hetero(om, E, K, Z, L, -1.0, mc, S);
        } else {
            if (!rc) rc = omega_groups(om, E, K, Z, L, om->cl2, om->ncl2, 0, 1.0, mc, S);
            if (!rc) rc = omega_groups(om, E, K, Z, L, om->cl12, om->ncl12, 0, -1.0, mc, S);
        }
        free(mc);
        return rc;
    }
    if (om->kind == CIV_OMEGA_DKRAAY) {
        ST_retcode rc = omega_groups(om, E, K, Z, L, NULL, om->tmax_idx + 1, om->kernel > 0, 1.0, mc, S);
        free(mc);
        return rc;
    }

    /* serial in a bootstrap replicate, as in omega_hetero */
    int nt = om->mult ? 1 : ctools_get_openmp_threads();
    if (nt < 1) nt = 1;
    ST_int maxlag = om->kernel > 0 ? om->max_lag : 0;

    if (om->kind == CIV_OMEGA_IID) {
        /* sigma (x) Z'WZ, sigma = E'WE / N */
        ST_double *sig = (ST_double *)calloc((size_t)K * K, sizeof(ST_double));
        ST_double *ZZ = (ST_double *)calloc((size_t)L * L, sizeof(ST_double));
        if (!sig || !ZZ) { free(sig); free(ZZ); return 920; }
        if (w) {
            ctools_matmul_atdb(E, E, w, N, K, K, sig);
            ctools_matmul_atdb(Z, Z, w, N, L, L, ZZ);
        } else {
            ctools_matmul_atb(E, E, N, K, K, sig);
            ctools_matmul_ata(Z, N, L, ZZ);
        }
        for (ST_int j = 0; j < K * K; j++) sig[j] /= om->N_eff;
        add_kron(S, sig, K, ZZ, L, 1.0, 0);
        free(sig); free(ZZ);
        if (maxlag <= 0) return 0;

        /* AC lags: per-lag sig_tau (x) ZZ_tau; one lag per iteration */
        size_t per = DD + (size_t)K * K + (size_t)L * L;
        ST_double *buf = (ST_double *)ctools_safe_calloc3((size_t)nt, per, sizeof(ST_double));
        if (!buf) return 920;
        #pragma omp parallel for schedule(static, 1) num_threads(nt) if (maxlag > 1 && nt > 1)
        for (ST_int tau = 1; tau <= maxlag; tau++) {
            int t = 0;
#ifdef _OPENMP
            t = omp_get_thread_num();
#endif
            ST_double kw = civreghdfe_kernel_weight(om->kernel, tau, om->bw);
            if (kw == 0.0) continue;
            ST_double *Sl = buf + (size_t)t * per;
            ST_double *st = Sl + DD, *zt = st + (size_t)K * K;
            memset(st, 0, ((size_t)K * K + (size_t)L * L) * sizeof(ST_double));
            ST_int npairs = 0, now, lagobs;
            pair_iter it;
            pair_begin(&it, om, tau);
            while (pair_next(&it, &now, &lagobs)) {
                ST_double wv = w ? w[now] * w[lagobs] : 1.0;
                for (ST_int k2 = 0; k2 < K; k2++)
                    for (ST_int k1 = 0; k1 < K; k1++)
                        st[k2 * K + k1] += wv * E[(size_t)k1 * N + now] * E[(size_t)k2 * N + lagobs];
                for (ST_int l2 = 0; l2 < L; l2++)
                    for (ST_int l1 = 0; l1 < L; l1++)
                        zt[l2 * L + l1] += wv * Z[(size_t)l1 * N + now] * Z[(size_t)l2 * N + lagobs];
                npairs++;
            }
            if (npairs == 0) continue;
            for (ST_int j = 0; j < K * K; j++) st[j] /= om->N_eff;
            add_kron(Sl, st, K, zt, L, kw, 0);
            add_kron(Sl, st, K, zt, L, kw, 1);
        }
        for (int t = 0; t < nt; t++) {
            const ST_double *Sl = buf + (size_t)t * per;
            for (size_t j = 0; j < DD; j++) S[j] += Sl[j];
        }
        free(buf);
        return 0;
    }

    ST_retcode rc = omega_hetero(om, E, K, Z, L, 1.0, mc, S);
    free(mc);
    return rc;
}

ST_int civ_sym_inverse(const ST_double *A, ST_int n, ST_double *inv)
{
    if (n <= 0) return 0;
    ST_double *L = (ST_double *)ctools_safe_malloc3((size_t)n, (size_t)n, sizeof(ST_double));
    if (!L) return -1;
    memcpy(L, A, (size_t)n * n * sizeof(ST_double));
    ST_int ok = (ctools_cholesky(L, n) == 0);
    ST_int inv_rc = ok ? ctools_invert_from_cholesky(L, n, inv) : 0;
    /* out of memory is a failure, not a reason to switch to the sweep */
    if (inv_rc == STATA_ERR_MEMORY) { free(L); return -1; }
    ok = ok && inv_rc == 0;
    /* The Cholesky inverse is Stata's invsym result when no column is
       nearly dependent on the others: its variance conditional on all of
       them, 1/inv[j,j], at least 1e-9 of its diagonal and at least 1e-19
       (invsym's tolerances; the conditional variance at any pivot step can
       only be larger). Otherwise use the sweep inverse, which zeroes the
       dependent columns as invsym does. */
    for (ST_int j = 0; j < n && ok; j++) {
        ST_double ijj = inv[(size_t)j * n + j];
        if (!(ijj > 0.0) || 1.0 / ijj < 1e-9 * A[(size_t)j * n + j] || 1.0 / ijj < 1e-19) ok = 0;
    }
    free(L);
    if (!ok) return ctools_invsym(A, n, inv, NULL) == 0 ? 0 : -1;
    return 0;
}

ST_int civ_sym_rank(const ST_double *A, ST_int n, ST_double scale)
{
    if (n <= 0) return 0;
    ST_double *B = (ST_double *)ctools_safe_malloc3((size_t)n, (size_t)n, sizeof(ST_double));
    ST_double *inv = (ST_double *)ctools_safe_malloc3((size_t)n, (size_t)n, sizeof(ST_double));
    ST_int rank = -1;
    if (B && inv) {
        for (size_t j = 0; j < (size_t)n * n; j++) B[j] = scale * A[j];
        if (ctools_invsym(B, n, inv, &rank) != 0) rank = -1;
    }
    free(B); free(inv);
    return rank;
}

ST_int civ_sym_solve(const ST_double *A, ST_int n, const ST_double *b, ST_int nrhs, ST_double *x)
{
    ST_double *inv = (ST_double *)ctools_safe_malloc3((size_t)n, (size_t)n, sizeof(ST_double));
    ST_double *t = (ST_double *)ctools_safe_malloc3((size_t)n, (size_t)(nrhs > 0 ? nrhs : 1), sizeof(ST_double));
    if (!inv || !t || civ_sym_inverse(A, n, inv) != 0) { free(inv); free(t); return -1; }
    for (ST_int c = 0; c < nrhs; c++)
        for (ST_int i = 0; i < n; i++) {
            ST_double s = 0.0;
            for (ST_int j = 0; j < n; j++) s += inv[(size_t)j * n + i] * b[(size_t)c * n + j];
            t[(size_t)c * n + i] = s;
        }
    memcpy(x, t, (size_t)n * nrhs * sizeof(ST_double));
    free(inv); free(t);
    return 0;
}

ST_double civ_auto_bandwidth(const ST_double *e, const ST_double *zsum, ST_int N,
                             const civreghdfe_ts *ts, ST_double tobs, ST_int kernel)
{
    /* Newey and West (1994), with ivreg2's constants: the exponent of the
       lag truncation mstar, the kernel's characteristic exponent q and
       c_gamma (Bartlett 2/9, 1, 1.1447; Parzen 4/25, 2, 2.6614; Quadratic
       Spectral 2/25, 2, 1.3221) */
    ST_double expo = 2.0 / 9.0, q = 1.0, cgamma = 1.1447;
    if (kernel == CIVREGHDFE_KERNEL_PARZEN) { expo = 4.0 / 25.0; q = 2.0; cgamma = 2.6614; }
    else if (kernel == CIVREGHDFE_KERNEL_QS) { expo = 2.0 / 25.0; q = 2.0; cgamma = 1.3221; }
    else if (kernel != CIVREGHDFE_KERNEL_BARTLETT) return -1.0;
    if (!ts || !ts->tidx || N <= 0) return -1.0;
    ST_int mstar = (ST_int)trunc(20.0 * pow(tobs / 100.0, expo));
    if (mstar < 0) mstar = 0;

    /* f_t = e_t * sum of the instruments; observation at each time index
       (a single time series: ivreg2 refuses panel data) */
    ST_int T = ts->tmax_idx + 1;
    ST_int *at = (ST_int *)malloc((size_t)T * sizeof(ST_int));
    ST_double *sig = (ST_double *)calloc((size_t)mstar + 1, sizeof(ST_double));
    if (!at || !sig) { free(at); free(sig); return -1.0; }
    for (ST_int t = 0; t < T; t++) at[t] = -1;
    for (ST_int i = 0; i < N; i++) {
        ST_int t = ts->tidx[i];
        if (t >= 0 && t < T) at[t] = i;
    }
    /* autocovariances of f at lags 0..mstar over the observed pairs, / N */
    for (ST_int j = 0; j <= mstar; j++) {
        ST_double s = 0.0;
        for (ST_int i = 0; i < N; i++) {
            ST_int t = ts->tidx[i] - j;
            if (t < 0) continue;
            ST_int l = at[t];
            if (l < 0) continue;
            s += (e[i] * zsum[i]) * (e[l] * zsum[l]);
        }
        sig[j] = s / (ST_double)N;
    }
    ST_double shatq = 0.0, shat0 = sig[0];
    for (ST_int j = 1; j <= mstar; j++) {
        shatq += 2.0 * sig[j] * pow((ST_double)j, q);
        shat0 += 2.0 * sig[j];
    }
    free(at); free(sig);
    ST_double expon = 1.0 / (2.0 * q + 1.0);
    ST_double ratio = shatq / shat0;
    ST_double gammahat = cgamma * pow(ratio * ratio, expon);
    ST_double m = gammahat * pow(tobs, expon);
    ST_double optlag;
    if (kernel == CIVREGHDFE_KERNEL_QS) optlag = m < mstar ? m : (ST_double)mstar;
    else optlag = trunc(m) < mstar ? trunc(m) : (ST_double)mstar;
    if (!isfinite(optlag)) return -1.0;
    /* ivreg2's bandwidth is the lag plus one, passed on as a string with
       Stata's default %9.0g format (7 significant digits) */
    char buf[64];
    snprintf(buf, sizeof(buf), "%.7g", optlag + 1.0);
    return strtod(buf, NULL);
}
