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

/* 1 if the 1-based ids never decrease along the rows (every cluster is one
   run of rows, as in a panel sorted by its unit) and the runs are enough to
   keep the threads busy, each run being one thread's work */
#define CIV_RUN_CLUSTERS 128
static ST_int omega_ids_in_runs(const ST_int *id, ST_int N, ST_int G)
{
    int down = 0;
    ST_int i;
    if (!id || N < 1 || G < CIV_RUN_CLUSTERS) return 0;
    #pragma omp parallel for schedule(static) reduction(| : down) if (N > 200000)
    for (i = 1; i < N; i++) down |= id[i] < id[i - 1];
    return !down && id[0] >= 1 && id[N - 1] <= G;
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

    if ((kind == CIV_OMEGA_CLUSTER || kind == CIV_OMEGA_TWOWAY) && om->kernel <= 0) {
        om->runs1 = omega_ids_in_runs(cl1, N, ncl1);
        om->runs2 = kind == CIV_OMEGA_TWOWAY && omega_ids_in_runs(cl2, N, ncl2);
    }

    /* Two-way: intersection clusters by sorting the (c1, c2) pairs (with a
       kernel the HAC S takes their place) */
    if (kind == CIV_OMEGA_TWOWAY && om->kernel <= 0) {
        ST_int g = 0;
        om->cl12 = (ST_int *)ctools_safe_malloc2((size_t)N, sizeof(ST_int));
        /* 1-based ids in ascending (c1, c2) order; in (c2, c1) order when only
           c2 is in runs along the rows, whose pairs are then consecutive */
        const int by2 = !om->runs1 && om->runs2;
        if (!om->cl12 || ctools_intersect_cluster_ids_sorted(by2 ? cl2 : cl1, by2 ? cl1 : cl2, N,
                                                             om->cl12, &g) != 0) {
            civ_omega_free(om);
            return 920;
        }
        om->ncl12 = g;
        om->pair1 = (ST_int *)ctools_safe_malloc2((size_t)g, sizeof(ST_int));
        om->pair2 = (ST_int *)ctools_safe_malloc2((size_t)g, sizeof(ST_int));
        if (!om->pair1 || !om->pair2) {
            civ_omega_free(om);
            return 920;
        }
        /* a pair's rows all write the same two values */
        ST_int i;
        #pragma omp parallel for schedule(static) if (N > 200000)
        for (i = 0; i < N; i++) {
            const ST_int pair = om->cl12[i];
            #pragma omp atomic write
            om->pair1[pair] = cl1[i];
            #pragma omp atomic write
            om->pair2[pair] = cl2[i];
            om->cl12[i] = pair + 1;
        }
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
    free(om->pair1); om->pair1 = NULL;
    free(om->pair2); om->pair2 = NULL;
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

/* Rows whose moments are formed together, and the parts of the rows summed
   apart: both fixed, so the sums do not depend on the number of threads */
#define CIV_LAG0_ROWS 512
#define CIV_LAG0_PARTS 64
/* Doubles that the parts' sums may take: fewer parts beyond that */
#define CIV_LAG0_BUDGET ((size_t)1 << 25)

/* s[q] += x'r[q] over n rows for four columns r, four chains a sum */
static inline void lag0_dots(const ST_double *restrict x, const ST_double *const *r, ST_int n,
                             ST_double *s)
{
    const ST_double *restrict r0 = r[0], *restrict r1 = r[1];
    const ST_double *restrict r2 = r[2], *restrict r3 = r[3];
    ST_double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0;
    ST_double b0 = 0.0, b1 = 0.0, b2 = 0.0, b3 = 0.0;
    ST_double c0 = 0.0, c1 = 0.0, c2 = 0.0, c3 = 0.0;
    ST_double d0 = 0.0, d1 = 0.0, d2 = 0.0, d3 = 0.0;
    ST_int i = 0;
    for (; i + 4 <= n; i += 4) {
        const ST_double x0 = x[i], x1 = x[i + 1], x2 = x[i + 2], x3 = x[i + 3];
        a0 += x0 * r0[i]; b0 += x1 * r0[i + 1]; c0 += x2 * r0[i + 2]; d0 += x3 * r0[i + 3];
        a1 += x0 * r1[i]; b1 += x1 * r1[i + 1]; c1 += x2 * r1[i + 2]; d1 += x3 * r1[i + 3];
        a2 += x0 * r2[i]; b2 += x1 * r2[i + 1]; c2 += x2 * r2[i + 2]; d2 += x3 * r2[i + 3];
        a3 += x0 * r3[i]; b3 += x1 * r3[i + 1]; c3 += x2 * r3[i + 2]; d3 += x3 * r3[i + 3];
    }
    for (; i < n; i++) {
        a0 += x[i] * r0[i]; a1 += x[i] * r1[i]; a2 += x[i] * r2[i]; a3 += x[i] * r3[i];
    }
    s[0] += (a0 + b0) + (c0 + d0);
    s[1] += (a1 + b1) + (c1 + d1);
    s[2] += (a2 + b2) + (c2 + d2);
    s[3] += (a3 + b3) + (c3 + d3);
}

/* The upper triangle of Sp += sum over n rows of c_i u_i u_i' for D columns u
   stored ld apart (c NULL: 1; then cu, n doubles of scratch, is not used) */
static void lag0_block(const ST_double *u, size_t ld, ST_int D, const ST_double *c, ST_double *cu,
                       ST_int n, ST_double *Sp)
{
    for (ST_int d = 0; d < D; d++) {
        const ST_double *x = u + (size_t)d * ld;
        if (c) {
            for (ST_int i = 0; i < n; i++) cu[i] = c[i] * x[i];
            x = cu;
        }
        for (ST_int a = d; a < D; a += 4) {
            const ST_double *r[4];
            ST_double s[4] = {0.0, 0.0, 0.0, 0.0};
            const ST_int m = D - a < 4 ? D - a : 4;
            for (ST_int q = 0; q < 4; q++) r[q] = u + (size_t)(q < m ? a + q : a) * ld;
            lag0_dots(x, r, n, s);
            for (ST_int q = 0; q < m; q++) Sp[(size_t)d * D + a + q] += s[q];
        }
    }
}

/* The number of parts for N rows and D x D sums */
static ST_int lag0_parts(ST_int N, ST_int D)
{
    const ST_int blocks = N / CIV_LAG0_ROWS + (N % CIV_LAG0_ROWS != 0);
    ST_int parts = CIV_LAG0_PARTS;
    if ((size_t)parts > CIV_LAG0_BUDGET / ((size_t)D * D))
        parts = (ST_int)(CIV_LAG0_BUDGET / ((size_t)D * D));
    if (parts > blocks) parts = blocks;
    return parts < 1 ? 1 : parts;
}

/* Both triangles of S += sign * the parts' upper triangles, in part order */
static void lag0_total(const ST_double *sums, ST_int parts, ST_int D, ST_double sign, ST_double *S)
{
    for (ST_int d = 0; d < D; d++)
        for (ST_int a = d; a < D; a++) {
            ST_double acc = 0.0;
            for (ST_int part = 0; part < parts; part++)
                acc += sums[((size_t)part * D + d) * D + a];
            S[(size_t)d * D + a] += sign * acc;
            if (a != d) S[(size_t)a * D + d] += sign * acc;
        }
}

/* S += f * sum_g h_g h_g', component d of h_g at h[d * G + g] */
static ST_retcode omega_outer(const ST_double *h, ST_int G, ST_int D, ST_double f, int nt,
                              ST_double *S)
{
    const ST_int parts = lag0_parts(G, D), blocks = G / CIV_LAG0_ROWS + (G % CIV_LAG0_ROWS != 0);
    ST_double *sums = (ST_double *)ctools_safe_calloc3((size_t)parts, (size_t)D * D, sizeof(ST_double));
    if (!sums) return 920;
    ST_int part;
    #pragma omp parallel for schedule(dynamic, 1) num_threads(nt) if (nt > 1 && (size_t)G * (size_t)D * (size_t)D > 200000)
    for (part = 0; part < parts; part++) {
        const ST_int b1 = (ST_int)((long long)blocks * (part + 1) / parts);
        for (ST_int b = (ST_int)((long long)blocks * part / parts); b < b1; b++) {
            const ST_int at = b * CIV_LAG0_ROWS;
            lag0_block(h + at, (size_t)G, D, NULL, NULL,
                       G - at < CIV_LAG0_ROWS ? G - at : CIV_LAG0_ROWS,
                       sums + (size_t)part * D * D);
        }
    }
    lag0_total(sums, parts, D, f, S);
    free(sums);
    return 0;
}

/* h[d * G + g] = component d of h_g = sum_{i in g} w_i u_i over the G groups
   gid (1-based; NULL: the periods of om->tidx), every sum over its rows in
   order, the components in parallel */
static ST_double *omega_group_sums(const civ_omega *om, const ST_double *E, ST_int K,
                                   const ST_double *Z, ST_int L, const ST_int *gid, ST_int G,
                                   const ST_double *mc)
{
    const ST_int D = K * L, N = om->N;
    const ST_double *w = om->w;
    ST_double *h = (ST_double *)ctools_safe_calloc3((size_t)G, (size_t)D, sizeof(ST_double));
    if (!h) return NULL;
    ST_int d;
    #pragma omp parallel for schedule(dynamic, 1) if (D > 1 && (size_t)N * (size_t)D > 200000)
    for (d = 0; d < D; d++) {
        const ST_double *e = E + (size_t)(d / L) * N;
        const ST_double *z = Z + (size_t)(d % L) * N;
        ST_double *hd = h + (size_t)d * G;
        const ST_double md = mc ? mc[d] : 0.0;
        if (gid && !om->mult) {
            /* ids are 1 .. G: every row has its clusters */
            if (w) {
                for (ST_int i = 0; i < N; i++) hd[gid[i] - 1] += w[i] * (e[i] * z[i]) - md;
            } else {
                for (ST_int i = 0; i < N; i++) hd[gid[i] - 1] += e[i] * z[i] - md;
            }
            continue;
        }
        for (ST_int i = 0; i < N; i++) {
            ST_int g = gid ? gid[i] - 1 : om->tidx[i];
            if (g < 0 || g >= G) continue;
            ST_double wi = w ? w[i] : 1.0;
            /* A bootstrap replicate's row stands for mult copies (om->w
               already carries the multiplicity), and each copy is centered */
            ST_double copies = om->mult ? om->mult[i] : 1.0;
            hd[g] += wi * (e[i] * z[i]) - copies * md;
        }
    }
    return h;
}

/* Rows taken together by omega_in_runs() (a run of one cluster is never cut),
   and the doubles that the parts' sums over the other variable may take */
#define CIV_RUN_ROWS 4096
#define CIV_RUN_BUDGET ((size_t)1 << 24)

/* S of clusters that are runs of rows (lead: ids that never decrease along the
   rows), and with other != NULL of the two-way combination S_lead + S_other -
   S_pairs. The sums of a stretch of whole runs are formed, multiplied and
   forgotten, so nothing is kept per cluster of lead or per pair; only the
   other variable's clusters, which many stretches share, have sums of their
   own in each part of the rows. The parts are fixed and added in order. */
static ST_retcode omega_in_runs(const civ_omega *om, const ST_double *E, ST_int K,
                                const ST_double *Z, ST_int L, const ST_int *lead,
                                const ST_int *other, const ST_int *pair_other, ST_int G_other,
                                const ST_double *mc, ST_double *S)
{
    const ST_int N = om->N, D = K * L;
    const size_t DD = (size_t)D * D, own = other ? (size_t)G_other * D : 0;
    const ST_double *w = om->w;
    const int nt = ctools_get_openmp_threads();
    ST_int parts = lag0_parts(N, D);
    /* too many clusters to have in every part: summed from the rows below */
    const int own_sums = own > 0 && own <= CIV_RUN_BUDGET / 8;
    if (own_sums && (size_t)parts > CIV_RUN_BUDGET / own) parts = (ST_int)(CIV_RUN_BUDGET / own);
    ST_double *sums = (ST_double *)ctools_safe_calloc3((size_t)parts, DD, sizeof(ST_double));
    ST_double *pairs = other ? (ST_double *)ctools_safe_calloc3((size_t)parts, DD, sizeof(ST_double)) : NULL;
    ST_double *h_other = own_sums ? (ST_double *)ctools_safe_calloc3((size_t)parts, own, sizeof(ST_double)) : NULL;
    int failed = !sums || (other && !pairs) || (own_sums && !h_other);
    const int ready = !failed; /* in the region each thread's failed starts at 0 */
    /* the ids whose sums the rows are added to */
    const ST_int *gid = other ? om->cl12 : lead;

    #pragma omp parallel num_threads(nt) reduction(| : failed) if (nt > 1 && (size_t)N * (size_t)D > 200000)
    {
        size_t cap = 0;
        ST_double *h = NULL;
        ST_int part;
        #pragma omp for schedule(dynamic, 1)
        for (part = 0; part < parts; part++) {
            if (!ready || failed) continue;
            ST_int r0 = (ST_int)((long long)N * part / parts);
            ST_int end = (ST_int)((long long)N * (part + 1) / parts);
            while (r0 > 0 && r0 < N && lead[r0] == lead[r0 - 1]) r0++;
            while (end > 0 && end < N && lead[end] == lead[end - 1]) end++;
            while (r0 < end) {
                ST_int r1 = end - r0 > CIV_RUN_ROWS ? r0 + CIV_RUN_ROWS : end;
                while (r1 < end && lead[r1] == lead[r1 - 1]) r1++;
                /* the groups of whole runs are consecutive */
                ST_int lo = gid[r0], hi = gid[r0];
                for (ST_int i = r0 + 1; i < r1; i++) {
                    if (gid[i] < lo) lo = gid[i];
                    if (gid[i] > hi) hi = gid[i];
                }
                const ST_int n = hi - lo + 1, leads = lead[r1 - 1] - lead[r0] + 1;
                if ((size_t)n + (size_t)leads > cap) {
                    cap = (size_t)n + (size_t)leads;
                    if (cap < 2 * CIV_RUN_ROWS) cap = 2 * CIV_RUN_ROWS;
                    free(h);
                    h = (ST_double *)ctools_safe_malloc3(cap, (size_t)D, sizeof(ST_double));
                    if (!h) {
                        cap = 0;
                        failed = 1;
                        break;
                    }
                }
                memset(h, 0, (size_t)n * D * sizeof(ST_double));
                for (ST_int d = 0; d < D; d++) {
                    const ST_double *e = E + (size_t)(d / L) * N, *z = Z + (size_t)(d % L) * N;
                    ST_double *hd = h + (size_t)d * n;
                    const ST_double md = mc ? mc[d] : 0.0;
                    if (w) {
                        for (ST_int i = r0; i < r1; i++) hd[gid[i] - lo] += w[i] * (e[i] * z[i]) - md;
                    } else {
                        for (ST_int i = r0; i < r1; i++) hd[gid[i] - lo] += e[i] * z[i] - md;
                    }
                }
                for (ST_int at = 0; at < n; at += CIV_LAG0_ROWS)
                    lag0_block(h + at, (size_t)n, D, NULL, NULL,
                               n - at < CIV_LAG0_ROWS ? n - at : CIV_LAG0_ROWS,
                               (other ? pairs : sums) + (size_t)part * DD);
                if (other) {
                    /* the pairs' sums into their clusters of either variable */
                    const ST_int *of_lead = lead == om->cl1 ? om->pair1 : om->pair2;
                    ST_double *hl = h + (size_t)n * D;
                    memset(hl, 0, (size_t)leads * D * sizeof(ST_double));
                    for (ST_int d = 0; d < D; d++) {
                        const ST_double *hd = h + (size_t)d * n;
                        ST_double *to = hl + (size_t)d * leads;
                        for (ST_int g = 0; g < n; g++) to[of_lead[lo - 1 + g] - lead[r0]] += hd[g];
                        if (!own_sums) continue;
                        to = h_other + (size_t)part * own + (size_t)d * G_other;
                        for (ST_int g = 0; g < n; g++) to[pair_other[lo - 1 + g] - 1] += hd[g];
                    }
                    for (ST_int at = 0; at < leads; at += CIV_LAG0_ROWS)
                        lag0_block(hl + at, (size_t)leads, D, NULL, NULL,
                                   leads - at < CIV_LAG0_ROWS ? leads - at : CIV_LAG0_ROWS,
                                   sums + (size_t)part * DD);
                }
                r0 = r1;
            }
        }
        free(h);
    }
    if (!failed) {
        lag0_total(sums, parts, D, 1.0, S);
        if (other) lag0_total(pairs, parts, D, -1.0, S);
    }
    free(sums);
    free(pairs);
    if (!failed && other) {
        ST_double *h = h_other;
        if (own_sums) {
            /* the parts' sums, in part order, into the first part's */
            ST_int d;
            #pragma omp parallel for schedule(static) num_threads(nt) if (nt > 1 && (size_t)parts * own > 200000)
            for (d = 0; d < D; d++)
                for (ST_int part = 1; part < parts; part++) {
                    ST_double *to = h + (size_t)d * G_other;
                    const ST_double *from = to + (size_t)part * own;
                    for (ST_int g = 0; g < G_other; g++) to[g] += from[g];
                }
        } else {
            h_other = h = omega_group_sums(om, E, K, Z, L, other, G_other, mc);
        }
        failed = !h || omega_outer(h, G_other, D, 1.0, nt, S);
    }
    free(h_other);
    return failed ? 920 : 0;
}

/* Two-way S = S1 + S2 - S12 (no kernel, no bootstrap replicate): the rows are
   summed once, into the intersection clusters, and those sums into the
   clusters of each variable */
static ST_retcode omega_twoway(const civ_omega *om, const ST_double *E, ST_int K,
                               const ST_double *Z, ST_int L, const ST_double *mc, ST_double *S)
{
    const ST_int D = K * L, G12 = om->ncl12;
    const int nt = ctools_get_openmp_threads();
    ST_double *h12 = omega_group_sums(om, E, K, Z, L, om->cl12, G12, mc);
    ST_retcode rc = h12 ? omega_outer(h12, G12, D, -1.0, nt, S) : 920;
    for (int v = 0; v < 2 && !rc; v++) {
        const ST_int *of = v ? om->pair2 : om->pair1;
        const ST_int G = v ? om->ncl2 : om->ncl1;
        ST_double *h = (ST_double *)ctools_safe_calloc3((size_t)G, (size_t)D, sizeof(ST_double));
        if (!h) {
            rc = 920;
            break;
        }
        ST_int d;
        #pragma omp parallel for schedule(dynamic, 1) if (D > 1 && (size_t)G12 * (size_t)D > 200000)
        for (d = 0; d < D; d++) {
            const ST_double *from = h12 + (size_t)d * G12;
            ST_double *to = h + (size_t)d * G;
            for (ST_int p = 0; p < G12; p++) to[of[p] - 1] += from[p];
        }
        rc = omega_outer(h, G, D, 1.0, nt, S);
        free(h);
    }
    free(h12);
    return rc;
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
    ST_double *h = omega_group_sums(om, E, K, Z, L, gid, G, mc);
    if (!h) return 920;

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
        if (tau == 0 && !gm) {
            if (omega_outer(h, G, D, f, om->mult ? 1 : ctools_get_openmp_threads(), S)) {
                free(h);
                return 920;
            }
            continue;
        }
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

/* S += sign * sum_i c_i u_i u_i' (c = w^2 for aw/pw, w for fw): the moments
   of a block of rows as columns, then the products of the upper triangle */
static ST_retcode omega_lag0(const civ_omega *om, const ST_double *E, ST_int K,
                             const ST_double *Z, ST_int L, ST_double sign, const ST_double *mc,
                             int nt, ST_double *S)
{
    const ST_int N = om->N, D = K * L;
    const ST_double *w = om->w;
    const ST_int blocks = N / CIV_LAG0_ROWS + (N % CIV_LAG0_ROWS != 0);
    const ST_int parts = lag0_parts(N, D);
    ST_double *sums = (ST_double *)ctools_safe_calloc3((size_t)parts, (size_t)D * D, sizeof(ST_double));
    int failed = !sums;

    #pragma omp parallel num_threads(nt) reduction(| : failed) if (N > 5000 && nt > 1)
    {
        /* D columns of moments, then the rows' c and a column times c */
        ST_double *u = sums ? (ST_double *)malloc(((size_t)D + 2) * CIV_LAG0_ROWS * sizeof(ST_double)) : NULL;
        if (!u) failed = 1;
        ST_int part;
        #pragma omp for schedule(dynamic, 1)
        for (part = 0; part < parts; part++) {
            if (!u) continue;
            ST_double *c = u + (size_t)D * CIV_LAG0_ROWS;
            const ST_int b1 = (ST_int)((long long)blocks * (part + 1) / parts);
            for (ST_int b = (ST_int)((long long)blocks * part / parts); b < b1; b++) {
                const ST_int at = b * CIV_LAG0_ROWS;
                const ST_int n = N - at < CIV_LAG0_ROWS ? N - at : CIV_LAG0_ROWS;
                if (w) {
                    for (ST_int i = 0; i < n; i++)
                        c[i] = om->wtype == 2 ? w[at + i] : w[at + i] * w[at + i];
                    if (om->mult && om->wtype != 2)
                        for (ST_int i = 0; i < n; i++) c[i] /= om->mult[at + i];
                }
                for (ST_int d = 0; d < D; d++) {
                    const ST_double *e = E + (size_t)(d / L) * N + at;
                    const ST_double *z = Z + (size_t)(d % L) * N + at;
                    const ST_double m = mc ? mc[d] : 0.0;
                    ST_double *ud = u + (size_t)d * CIV_LAG0_ROWS;
                    for (ST_int i = 0; i < n; i++) ud[i] = e[i] * z[i] - m;
                }
                lag0_block(u, CIV_LAG0_ROWS, D, w ? c : NULL, c + CIV_LAG0_ROWS, n,
                           sums + (size_t)part * D * D);
            }
        }
        free(u);
    }
    if (!failed) lag0_total(sums, parts, D, sign, S);
    free(sums);
    return failed ? 920 : 0;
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
    /* A bootstrap replicate (om->mult) already runs on a worker of the
       replicate scheduler and opens no nested team. The kernel lags' partial
       sums are added in thread order, so their last bits depend on the number
       of threads; lag 0 is summed over fixed blocks (omega_lag0). */
    int nt = om->mult ? 1 : ctools_get_openmp_threads();
    if (nt < 1) nt = 1;
    ST_int maxlag = om->kernel > 0 ? om->max_lag : 0;

    ST_double *buf = (ST_double *)ctools_safe_calloc3((size_t)nt, DD + 2 * (size_t)D, sizeof(ST_double));
    if (!buf) return 920;
    size_t per = DD + 2 * (size_t)D;
    if (omega_lag0(om, E, K, Z, L, sign, mc, nt, S)) {
        free(buf);
        return 920;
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
        ST_retcode rc = om->runs1 && !om->mult
            ? omega_in_runs(om, E, K, Z, L, om->cl1, NULL, NULL, 0, mc, S)
            : omega_groups(om, E, K, Z, L, om->cl1, om->ncl1, 0, 1.0, mc, S);
        free(mc);
        return rc;
    }
    if (om->kind == CIV_OMEGA_TWOWAY && om->kernel <= 0 && !om->mult) {
        ST_retcode rc =
            om->runs1 ? omega_in_runs(om, E, K, Z, L, om->cl1, om->cl2, om->pair2, om->ncl2, mc, S)
            : om->runs2 ? omega_in_runs(om, E, K, Z, L, om->cl2, om->cl1, om->pair1, om->ncl1, mc, S)
            : omega_twoway(om, E, K, Z, L, mc, S);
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
