/*
    civreghdfe_vce.c
    Variance-Covariance Estimation for IV Regression

    Implements unadjusted, robust (HC), clustered, and HAC VCE
    for k-class IV estimators.
*/

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "civreghdfe_vce.h"
#include "../ctools_config.h"
#include "../ctools_matrix.h"
#include "../ctools_hdfe_utils.h"
#include "civreghdfe_matrix.h"
#include "../ctools_conley.h"

/* Shared OLS functions */
#include "../ctools_ols.h"

/*
    Sandwich VCE from a Z-space moment covariance S (K_iv x K_iv, raw, from
    civ_omega_build): V = XkX_inv (A'SA) XkX_inv * dof_adj with
    A = temp_kiv_ktotal = (Z'Z)^-1 Z'X, ivreg2's s_iegmm / s_liml sandwich.
    Used for the kernel VCEs (HAC, AC, Driscoll-Kraay, Kiefer).
*/
ST_retcode ivvce_compute_sandwich(
    const ST_double *temp_kiv_ktotal,
    const ST_double *S,
    const ST_double *XkX_inv,
    ST_int K_total,
    ST_int K_iv,
    ST_double dof_adj,
    ST_double *V
)
{
    ST_double *SA = (ST_double *)calloc((size_t)K_iv * K_total, sizeof(ST_double));
    ST_double *meat = (ST_double *)calloc((size_t)K_total * K_total, sizeof(ST_double));
    ST_double *temp_v = (ST_double *)calloc((size_t)K_total * K_total, sizeof(ST_double));
    if (!SA || !meat || !temp_v) {
        free(SA); free(meat); free(temp_v);
        return 920;
    }

    /* meat = A' S A */
    ctools_matmul_ab(S, temp_kiv_ktotal, K_iv, K_iv, K_total, SA);
    ctools_matmul_atb(temp_kiv_ktotal, SA, K_iv, K_total, K_total, meat);

    /* V = XkX_inv * meat * XkX_inv * dof_adj */
    ctools_matmul_ab(XkX_inv, meat, K_total, K_total, K_total, temp_v);
    ctools_matmul_ab(temp_v, XkX_inv, K_total, K_total, K_total, V);
    for (ST_int i = 0; i < K_total * K_total; i++) V[i] *= dof_adj;

    free(SA); free(meat); free(temp_v);
    return 0;
}

/* Largest ratio of the terms' magnitudes to a diagonal element of A'SA with
   which the meat is taken from S: about four of a double's sixteen digits */
#define IVVCE_MEAT_CANCEL 1e4

/*
    V from S as ivvce_compute_sandwich forms it, when S (the moment covariance
    of the same residuals, weights and clusters) gives the meat (P_Z X)'(..)
    (P_Z X) = A'SA without loss: returns 1 with V, 0 when a diagonal element
    of A'SA is small next to its terms (nearly collinear instruments; the
    caller then sums over the observations) or is not positive, and 920.
*/
static ST_retcode ivvce_from_moments(const ST_double *A, const ST_double *S,
                                     const ST_double *XkX_inv, ST_int K_total, ST_int K_iv,
                                     ST_double dof_adj, ST_double *V)
{
    for (ST_int j = 0; j < K_total; j++) {
        const ST_double *a = A + (size_t)j * K_iv;
        ST_double sum = 0.0, size = 0.0;
        for (ST_int c = 0; c < K_iv; c++) {
            for (ST_int r = 0; r < K_iv; r++) {
                const ST_double term = a[r] * S[(size_t)c * K_iv + r] * a[c];
                sum += term;
                size += fabs(term);
            }
        }
        if (!(sum > 0.0) || !(size <= IVVCE_MEAT_CANCEL * sum)) return 0;
    }
    const ST_retcode rc = ivvce_compute_sandwich(A, S, XkX_inv, K_total, K_iv, dof_adj, V);
    return rc ? rc : 1;
}

/*
    P_Z X = Z (Z'Z)^-1 Z'X = Z * temp_kiv_ktotal, N x K_total column-major.
    Returns NULL on allocation failure; the caller frees the result.
*/
static ST_double *ivvce_project_x(const ST_double *Z, const ST_double *temp_kiv_ktotal,
                                  ST_int N, ST_int K_total, ST_int K_iv)
{
    ST_double *PzX = (ST_double *)ctools_safe_malloc3((size_t)N, (size_t)K_total, sizeof(ST_double));
    if (!PzX) return NULL;

    /* Each element sums Z[i,k] * temp[k,j] over k in order */
    ctools_matmul_xb(Z, N, K_iv, temp_kiv_ktotal, K_total, PzX);
    return PzX;
}

/*
    Compute two-way clustered VCE using Cameron-Gelbach-Miller (2011) formula.
    V = V1 + V2 - V_intersection
    Returns 0, 920 on allocation failure or the shared engine's error code;
    V is written only on success.
*/
ST_retcode ivvce_compute_twoway(
    const ST_double *Z,
    const ST_double *resid,
    const ST_double *temp_kiv_ktotal,
    const ST_double *XkX_inv,
    const ST_double *weights,
    ST_int weight_type,
    ST_int N,
    ST_double N_eff,  /* Effective sample size: sum(fw) for fweights (may exceed INT_MAX), N otherwise */
    ST_int K_total,
    ST_int K_iv,
    const ST_int *cluster1_ids,
    ST_int num_clusters1,
    const ST_int *cluster2_ids,
    ST_int num_clusters2,
    ST_int df_a, ST_int small,
    const ST_double *S,
    ST_double *V
)
{
    ST_int i;
    ST_retcode rc = 0;
    const size_t KK = (size_t)K_total * K_total;

    /* As ivreg2: the three terms share one small-sample factor,
       (N_eff-1)/(N_eff-K-df_a) * G/(G-1) with G = min(G1, G2), which equals
       combining the raw meats first (shat1 + shat2 - shat12) */
    ST_double df_r = N_eff - K_total - df_a;
    if (df_r <= 0) df_r = 1;
    ST_double N_clust = (ST_double)((num_clusters1 < num_clusters2) ? num_clusters1 : num_clusters2);
    ST_double dof_adj = ((ST_double)(N_eff - 1) / (ST_double)df_r) * (N_clust / (N_clust - 1.0));

    if (!small) dof_adj = 1.0;

    if (S && N_clust > 1) {
        rc = ivvce_from_moments(temp_kiv_ktotal, S, XkX_inv, K_total, K_iv, dof_adj, V);
        if (rc) return rc == 1 ? 0 : rc;
    }

    ST_double *PzX = ivvce_project_x(Z, temp_kiv_ktotal, N, K_total, K_iv);
    ST_double *V_sum = (ST_double *)calloc(KK, sizeof(ST_double));
    ST_double *V_term = (ST_double *)calloc(KK, sizeof(ST_double));
    /* 0-based ids for the shared engine: one dimension, then the pairs */
    ST_int *ids = (ST_int *)ctools_safe_malloc2((size_t)N, sizeof(ST_int));
    ST_int *pair_ids = (ST_int *)ctools_safe_malloc2((size_t)N, sizeof(ST_int));
    ST_int num_pairs = 0;

    if (!PzX || !V_sum || !V_term || !ids || !pair_ids ||
        ctools_intersect_cluster_ids(cluster1_ids, cluster2_ids, N, pair_ids, &num_pairs) != 0) {
        rc = 920;
        goto twoway_done;
    }

    ctools_vce_data d;
    d.X_eff = PzX;
    d.D = XkX_inv;
    d.resid = resid;
    d.weights = (weights && weight_type != 0) ? weights : NULL;
    d.weight_type = weight_type;
    d.N = N;
    d.K = K_total;
    d.normalize_weights = 0;  /* scores are w * e with the estimator's weights */

    for (ST_int term = 0; term < 3 && !rc; term++) {
        const ST_int *term_ids = pair_ids;
        ST_int term_clusters = num_pairs;
        if (term < 2) {
            const ST_int *src = term == 0 ? cluster1_ids : cluster2_ids;
            #pragma omp parallel for schedule(static) if(N > 200000)
            for (i = 0; i < N; i++) ids[i] = src[i] - 1;  /* 1-based on input */
            term_ids = ids;
            term_clusters = term == 0 ? num_clusters1 : num_clusters2;
        }
        rc = ctools_vce_cluster(&d, term_ids, term_clusters, dof_adj, V_term);
        ST_double sign = term < 2 ? 1.0 : -1.0;
        for (size_t e = 0; e < KK && !rc; e++) V_sum[e] += sign * V_term[e];
    }
    if (!rc) memcpy(V, V_sum, KK * sizeof(ST_double));

twoway_done:
    free(PzX);
    free(V_sum);
    free(V_term);
    free(ids);
    free(pair_ids);
    return rc;
}

/*
    Full VCE computation with P_Z X calculation.

    This is the main entry point for the unadjusted, robust (HC) and
    one-way cluster VCEs; the kernel VCEs use ivvce_compute_sandwich.

    Parameters:
    - Z: Instruments (N x K_iv)
    - resid: Residuals (N x 1)
    - temp_kiv_ktotal: (Z'Z)^-1 Z'X (K_iv x K_total)
    - XkX_inv: Inverse of k-class matrix (K_total x K_total)
    - weights, weight_type: Weighting
    - N, K_total, K_iv: Dimensions
    - vce_type: CIVREGHDFE_VCE_* constant
    - cluster_ids, num_clusters: Clustering info
    - df_a, nested_adj: DOF adjustments
    - V: Output VCE matrix (K_total x K_total)
*/
ST_retcode ivvce_compute_full(
    const ST_double *Z,
    const ST_double *resid,
    const ST_double *temp_kiv_ktotal,
    const ST_double *XkX_inv,
    const ST_double *weights,
    ST_int weight_type,
    ST_int N,
    ST_double N_eff,  /* Effective sample size: sum(fw) for fweights (may exceed INT_MAX), N otherwise */
    ST_int K_total,
    ST_int K_iv,
    ST_int vce_type,
    const ST_int *cluster_ids,
    ST_int num_clusters,
    ST_int df_a,
    ST_int nested_adj,
    ST_int dofminus, ST_int small,
    const ST_double *S,
    ST_double *V
)
{
    ST_int i;
    ST_retcode rc = 0;
    const int clustered = vce_type == CIVREGHDFE_VCE_CLUSTER && cluster_ids && num_clusters > 0;

    /* Residual sum of squares, sum (w * e) * e, over fixed blocks of rows
       added in a fixed order. (An OpenMP reduction adds its threads' partial
       sums in whatever order they finish: e(V) then differed in its last bit
       from one run to the next.) */
    ST_double rss = 0.0;
    ctools_matmul_atdb(resid, resid, (weights && weight_type != 0) ? weights : NULL, N, 1, 1, &rss);

    /* ivreg2: sigma^2 = e'e/(N-dofminus), V scaled by
       (N-dofminus)/(N-K-dofminus-sdofminus) without clusters */
    ST_double df_r = N_eff - K_total - df_a - dofminus;
    if (df_r <= 0) df_r = 1;

    if (vce_type == CIVREGHDFE_VCE_UNADJUSTED) {
        /* Unadjusted: V = sigma^2 * XkX_inv */
        ST_double sigma2 = rss / (small ? df_r : (N_eff - dofminus));
        for (i = 0; i < K_total * K_total; i++) {
            V[i] = sigma2 * XkX_inv[i];
        }
        return 0;
    }

    ST_double dof_adj = (ST_double)(N_eff - dofminus) / (ST_double)df_r;
    if (clustered) {
        ST_int effective_df_a = df_a;
        if (df_a == 0 && nested_adj == 1) effective_df_a = 1;
        ST_double denom = (ST_double)(N_eff - K_total - effective_df_a);
        if (denom <= 0) denom = 1.0;
        ST_double G = (ST_double)num_clusters;
        dof_adj = ((ST_double)(N_eff - 1) / denom) * (G / (G - 1.0));
    }
    if (!small) dof_adj = 1.0;

    if (S && (!clustered || num_clusters > 1)) {
        rc = ivvce_from_moments(temp_kiv_ktotal, S, XkX_inv, K_total, K_iv, dof_adj, V);
        if (rc) return rc == 1 ? 0 : rc;
    }

    ST_double *PzX = ivvce_project_x(Z, temp_kiv_ktotal, N, K_total, K_iv);
    if (!PzX) return 920;

    if (clustered) {
        /* Clustered VCE — delegate to shared VCE engine */
        /* Convert 1-based cluster IDs to 0-based for shared function */
        ST_int *cluster_ids_0 = (ST_int *)malloc((size_t)N * sizeof(ST_int));
        if (!cluster_ids_0) {
            free(PzX);
            return 920;
        }
        #pragma omp parallel for schedule(static) if(N > 200000)
        for (i = 0; i < N; i++) {
            cluster_ids_0[i] = cluster_ids[i] - 1;
        }

        ctools_vce_data d;
        d.X_eff = PzX;
        d.D = XkX_inv;
        d.resid = resid;
        d.weights = weights;
        d.weight_type = weight_type;
        d.N = N;
        d.K = K_total;
        d.normalize_weights = 1;  /* Normalize aw/pw weights for correct meat */

        rc = ctools_vce_cluster(&d, cluster_ids_0, num_clusters, dof_adj, V);
        free(cluster_ids_0);

    } else {
        /* Standard HC robust — delegate to shared VCE engine */
        ctools_vce_data d;
        d.X_eff = PzX;
        d.D = XkX_inv;
        d.resid = resid;
        d.weights = weights;
        d.weight_type = weight_type;
        d.N = N;
        d.K = K_total;
        d.normalize_weights = 1;  /* Normalize aw/pw weights for correct meat (w^2*e^2) */

        rc = ctools_vce_robust(&d, dof_adj, V);
    }

    free(PzX);
    return rc;
}

/*
    vce(conley): see civreghdfe_vce.h. The data are those of the robust
    branch of ivvce_compute_full, so that with a cutoff below the smallest
    distance between two points (and no time or panel structure) V is the
    robust V without its small-sample factor.
*/
ST_retcode ivvce_compute_conley(
    const ST_double *Z,
    const ST_double *resid,
    const ST_double *temp_kiv_ktotal,
    const ST_double *XkX_inv,
    const ST_double *weights,
    ST_int weight_type,
    ST_int N,
    ST_int K_total,
    ST_int K_iv,
    ST_int K_exog,
    const ST_double *coords,
    ST_int ncoords,
    ST_double *V
)
{
    ctools_conley_spec spec;
    ST_int has_time = 0, has_panel = 0;
    ST_retcode rc = ctools_conley_read_spec("__civreghdfe_", &spec, &has_time, &has_panel);
    if (rc) return rc;
    if (!coords || ncoords != 2 + has_time + has_panel) return 198;
    spec.lat = coords;
    spec.lon = coords + (size_t)N;
    spec.time = has_time ? coords + (size_t)2 * N : NULL;
    spec.panel = has_panel ? coords + (size_t)(2 + has_time) * N : NULL;

    ST_double *PzX = ivvce_project_x(Z, temp_kiv_ktotal, N, K_total, K_iv);
    if (!PzX) return 920;
    /* acreg's convention: columns, bread and V in acreg's order, column c
       of it being column (c + K_exog) mod K_total here */
    const int rotate = spec.acreg && K_exog > 0 && K_exog < K_total;
    ST_double *Xr = NULL, *Dr = NULL, *Vr = NULL;
    if (rotate) {
        const size_t KK = (size_t)K_total * K_total;
        Xr = (ST_double *)ctools_safe_malloc3((size_t)N, (size_t)K_total, sizeof(ST_double));
        Dr = (ST_double *)malloc(KK * sizeof(ST_double));
        Vr = (ST_double *)malloc(KK * sizeof(ST_double));
        if (!Xr || !Dr || !Vr) {
            free(PzX); free(Xr); free(Dr); free(Vr);
            return 920;
        }
        for (ST_int c = 0; c < K_total; c++) {
            const ST_int pc = (c + K_exog) % K_total;
            memcpy(Xr + (size_t)c * N, PzX + (size_t)pc * N, (size_t)N * sizeof(ST_double));
            for (ST_int r = 0; r < K_total; r++) {
                const ST_int pr = (r + K_exog) % K_total;
                Dr[(size_t)c * K_total + r] = XkX_inv[(size_t)pc * K_total + pr];
            }
        }
        free(PzX);
        PzX = NULL;
    }
    ctools_vce_data d;
    d.X_eff = rotate ? Xr : PzX;
    d.D = rotate ? Dr : XkX_inv;
    d.resid = resid;
    d.weights = weights;
    d.weight_type = weight_type;
    d.N = N;
    d.K = K_total;
    d.normalize_weights = 1;
    ctools_conley_info info;
    rc = ctools_vce_conley(&d, &spec, 1.0, rotate ? Vr : V, &info);
    if (!rc && rotate) {
        for (ST_int c = 0; c < K_total; c++) {
            const ST_int pc = (c + K_exog) % K_total;
            for (ST_int r = 0; r < K_total; r++) {
                const ST_int pr = (r + K_exog) % K_total;
                V[(size_t)pc * K_total + pr] = Vr[(size_t)c * K_total + r];
            }
        }
    }
    free(PzX); free(Xr); free(Dr); free(Vr);
    if (!rc) rc = ctools_conley_save_info("__civreghdfe_", &info);
    return rc;
}
