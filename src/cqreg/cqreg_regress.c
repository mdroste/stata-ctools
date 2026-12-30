/*
 * cqreg_regress.c
 *
 * Full quantile regression command orchestrator.
 * Part of the ctools suite.
 */

#include "cqreg_regress.h"
#include "cqreg_types.h"
#include "cqreg_fn.h"
#include "../ctools_cancel.h"
#include "cqreg_sparsity.h"
#include "cqreg_vce.h"
#include "cqreg_linalg.h"
#include "cqreg_blas.h"
#include "../ctools_runtime.h"
#include "../ctools_config.h"
#include "../ctools_types.h"  /* For ctools_data_load */
#include "../ctools_spi.h"
#include "../ctools_ols.h"    /* For detect_collinearity, fast_dot */
#include "../ctools_hdfe_utils.h"  /* For ctools_dense_cluster_ids */
#include "../ctools_fvinfo.h"     /* For ctools_fv_hrows */

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <stdio.h>
#include <stdarg.h>

/* Debug logging to file */
#define MAIN_DEBUG 0

#if MAIN_DEBUG
static FILE *main_debug_file = NULL;

static void main_debug_open(void) {
    if (main_debug_file == NULL) {
        main_debug_file = fopen("/tmp/cqreg_main_debug.log", "a");
        if (main_debug_file) {
            fprintf(main_debug_file, "\n=== cqreg_main Session Started ===\n");
            fflush(main_debug_file);
        }
    }
}

static void main_debug_close(void) {
    if (main_debug_file) {
        fprintf(main_debug_file, "=== cqreg_main Session Ended ===\n\n");
        fflush(main_debug_file);
        fclose(main_debug_file);
        main_debug_file = NULL;
    }
}

static void main_debug_log(const char *fmt, ...) {
    if (main_debug_file) {
        va_list args;
        va_start(args, fmt);
        vfprintf(main_debug_file, fmt, args);
        va_end(args);
        fflush(main_debug_file);
    }
}
#else
#define main_debug_open()
#define main_debug_close()
#define main_debug_log(...)
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

/* ============================================================================
 * Helper: Read scalar from Stata
 * ============================================================================ */

static ST_double read_scalar(const char *name, ST_double default_val)
{
    ST_double val;
    if (SF_scal_use((char *)name, &val) != 0) {
        return default_val;
    }
    return val;
}

static ST_int read_scalar_int(const char *name, ST_int default_val)
{
    ST_double val;
    if (SF_scal_use((char *)name, &val) != 0) {
        return default_val;
    }
    return (ST_int)val;
}

/* ============================================================================
 * Helper: Store scalar to Stata
 * ============================================================================ */

static ST_retcode store_scalar(const char *name, ST_double val)
{
    return SF_scal_save((char *)name, val);
}

/* ============================================================================
 * Helper: Load data from Stata using ctools_data_load (parallel loading)
 *
 * This function uses the common ctools_data_load which:
 * - Loads all variables in parallel (one thread per variable)
 * - Uses 8x loop unrolling for throughput
 * - Returns data in stata_data structure
 *
 * After loading:
 * - state->y is allocated for the centered, scaled response
 * - state->X is allocated as contiguous N*K array with X columns + constant
 * The caller frees the loaded columns once the cluster ids are copied too.
 * ============================================================================ */

/*
 * Load data using ctools_data_load for efficient parallel loading.
 *
 * Uses ctools_data_load() which:
 * - Handles if/in filtering at load time
 * - Loads only filtered observations (memory efficient)
 * - Returns obs_map for write-back operations
 *
 * The filtered data is already compact, so we just copy directly.
 */
static ST_int load_data_filtered(cqreg_state *state,
                                  ctools_filtered_data *filtered,
                                  ST_int K_x)
{
    ST_int K = K_x + 1;  /* +1 for constant */
    ST_int i, k;
    ST_int N = (ST_int)filtered->data.nobs;

    main_debug_log("load_data_filtered: N=%d, K_x=%d\n", N, K_x);

    /* Allocate final y and X arrays */
    size_t y_size;
    if (ctools_safe_mul_size((size_t)N, sizeof(ST_double), &y_size) != 0) {
        ctools_error("cqreg", "Overflow computing y array size");
        return 920;
    }
    state->y = (ST_double *)ctools_cacheline_alloc(y_size);
    if (state->y == NULL) {
        ctools_error("cqreg", "Failed to allocate y array");
        return 920;
    }
    state->y_owned = 1;

    size_t x_size;
    if (ctools_safe_alloc_size((size_t)N, (size_t)K, sizeof(ST_double), &x_size) != 0) {
        ctools_error("cqreg", "Overflow computing X matrix size");
        return 920;
    }
    state->X = (ST_double *)ctools_cacheline_alloc(x_size);
    if (state->X == NULL) {
        ctools_error("cqreg", "Failed to allocate X matrix");
        return 920;
    }

    /* Copy X columns in parallel - direct memcpy */
    #pragma omp parallel for if(K_x >= 2)
    for (k = 0; k < K_x; k++) {
        memcpy(&state->X[(size_t)k * N], filtered->data.vars[1 + k].data.dbl,
               (size_t)N * sizeof(ST_double));
    }

    /* Fill constant column */
    ST_double *const_col = &state->X[(size_t)K_x * N];
    for (i = 0; i < N; i++) {
        const_col[i] = 1.0;
    }

    main_debug_log("load_data_filtered: X matrix populated, constant added\n");

    return 0;
}

/* ============================================================================
 * Helper: Load cluster variable from pre-loaded data
 * ============================================================================ */

static ST_int load_clusters_from_data(cqreg_state *state,
                                      const ST_double *cluster_data,
                                      ST_int N)
{
    ST_int idx;

    /* Use ctools_cacheline_alloc to match ctools_aligned_free in cqreg_state_free */
    state->cluster_ids = (ST_int *)ctools_cacheline_alloc(N * sizeof(ST_int));
    if (state->cluster_ids == NULL) {
        return 920;
    }

    /* Convert pre-loaded doubles to integer cluster IDs */
    for (idx = 0; idx < N; idx++) {
        state->cluster_ids[idx] = (ST_int)cluster_data[idx];
    }

    /* Count unique clusters (a counting pass for compact codes, a sort otherwise) */
    ST_int *dense = (ST_int *)malloc((size_t)N * sizeof(ST_int));
    ST_int num_unique = 0;
    if (dense == NULL || ctools_dense_cluster_ids(state->cluster_ids, N, dense, &num_unique) != 0) {
        free(dense);
        return 920;
    }
    free(dense);

    state->num_clusters = num_unique;

    return 0;
}

/* ============================================================================
 * Helper: Siddiqui (Fitted) Sparsity Estimation
 * ============================================================================ */

/*
 * Location and power-of-two scale for the response. The shift is the median:
 * with the constant in every model, shifting y moves only the intercept and
 * the sample quantile, and y - median is exact for values within a factor of
 * two of the median. Fitting at a level such as 1e9 otherwise loses digits
 * in every basis solve, because the information is in differences far
 * smaller than the level.
 *
 * The scale is the spread: the median absolute deviation, or the mean
 * absolute deviation when more than half the values tie. A spread near one
 * gives exponent 0, so ordinary data keep qreg's absolute thresholds. The
 * exponent is raised when needed so the largest scaled |y| stays below
 * 2^400 and its squares remain finite. The caller has already rejected a
 * constant response.
 */
static void cqreg_response_transform(const ST_double *y, ST_int N,
                                     ST_double *dev, ST_double *work,
                                     ST_double *shift, int *exponent)
{
    const size_t rank = (N - 1) / 2;
    ST_double median, spread;
    cqreg_select_copy(y, N, 1, work, &rank, 1, &median);
    ST_double max_abs = 0.0, mean_dev = 0.0;
    for (ST_int i = 0; i < N; i++) {
        dev[i] = fabs(y[i] - median);
        mean_dev += dev[i];
        max_abs = fmax(max_abs, dev[i]);
    }
    mean_dev /= N;
    cqreg_select_copy(dev, N, 1, work, &rank, 1, &spread);
    if (!(spread > 0.0) || !isfinite(spread)) spread = mean_dev;
    if (!(spread > 0.0) || !isfinite(spread)) spread = max_abs;

    int spread_exponent = 0, max_exponent = 0;
    frexp(spread, &spread_exponent);
    frexp(max_abs, &max_exponent);
    *exponent = spread_exponent - 1;
    if (max_exponent - *exponent > 400) *exponent = max_exponent - 400;
    *shift = median;
}

static void cqreg_vce_bandwidth_error(void)
{
    ctools_error("cqreg", "VCE computation failed; try a different bandwidth or bsqreg");
}

static void cqreg_vce_iterations_error(void)
{
    ctools_error("cqreg", "VCE computation failed; try increasing the maximum "
                 "number of iterations or try bsqreg");
}

/*
 * The two auxiliary quantile fits (at q_lo and q_hi) behind the sparsity and
 * fitted-density estimates.
 *
 * The main solver state is reused for one fit and a lightweight state is
 * created for the other; both use the looser auxiliary tolerances, and
 * skip_crossover skips the crossover and residual computation, since only
 * the coefficients are needed.
 *
 * For large N the solver's own loops are parallel. Running the two fits side
 * by side would then confine each to a single thread (nested regions do not
 * spawn), so they run one after the other; for small N, or with at most two
 * threads, they run side by side. The fits are independent, so the results
 * are the same either way.
 *
 * On success the caller owns *beta_lo and *beta_hi (K values each) and the
 * solver return codes are in *rc_lo and *rc_hi (<= 0: not converged).
 * Returns 0, or 920 on allocation failure (after reporting it).
 */
/* Rows from which an auxiliary fit is solved on a band of rows */
#define CQREG_GLOB_MIN_N 200000
/* Half-width of the band in ranks of the residuals, as a share of N */
#define CQREG_GLOB_DELTA 0.04
#define CQREG_GLOB_SAMPLE 200000
#define CQREG_GLOB_ROUNDS 5

/*
 * One auxiliary quantile fit at tau, solved on a band of rows (Portnoy and
 * Koenker 1997). start is a nearby solution (the main fit). Each round:
 * residuals r = y - X b of the current coefficients; when the previous
 * round's rows outside the band all kept their sign, b is the optimum of the
 * full problem and the fit is done. Otherwise the rows whose residual lies
 * between the tau -/+ delta quantiles of r (cut values from a systematic
 * sample) form the band, the rows above and below it are summed into one
 * pseudo-observation each, and the reduced problem is solved to an exact
 * basic solution.
 *
 * Returns the solver's code (> 0) with beta filled in and the verified
 * full-sample residuals in work (N doubles), or 0 when the fit
 * should be made on all rows instead (small N, no gain, no verification
 * within CQREG_GLOB_ROUNDS, allocation failure or a solver failure).
 */
static ST_int cqreg_aux_fit_globbed(const ST_double *y, const ST_double *X,
                                    ST_int N, ST_int K, ST_double tau,
                                    const ST_double *start, const ST_double *start_residuals,
                                    const cqreg_ipm_config *aux_config,
                                    ST_double *beta, ST_double *work, ST_int *iterations)
{
    if (N < CQREG_GLOB_MIN_N) return 0;
    ST_int result = 0, solver_rc = 0, have_side = 0, total_iterations = 0;
    ST_double delta = CQREG_GLOB_DELTA;
    unsigned char *side = (unsigned char *)malloc((size_t)N);
    ST_double *cur = (ST_double *)malloc((size_t)K * sizeof(ST_double));
    const ST_int n_sample = N < CQREG_GLOB_SAMPLE ? N : CQREG_GLOB_SAMPLE;
    ST_double *sample = (ST_double *)malloc((size_t)n_sample * sizeof(ST_double));
    ST_double *Xs = NULL, *ys = NULL;
    if (!side || !cur || !sample) goto done;
    memcpy(cur, start, (size_t)K * sizeof(ST_double));

    for (int round = 0; round <= CQREG_GLOB_ROUNDS; round++) {
        ST_int i;
        const ST_double *r = round == 0 ? start_residuals : NULL;
        if (!r) {
            blas_dgemv(0, N, K, 1.0, X, N, cur, 0.0, work);
            /* 1 = summed as above the fit, 2 = as below it */
            ST_int wrong = 0;
            #pragma omp parallel for schedule(static) reduction(+ : wrong)
            for (i = 0; i < N; i++) {
                work[i] = y[i] - work[i];
                if (have_side)
                    wrong += (side[i] == 1 && !(work[i] > 0.0)) || (side[i] == 2 && !(work[i] < 0.0));
            }
            r = work;
            if (have_side && wrong == 0) {
                memcpy(beta, cur, (size_t)K * sizeof(ST_double));
                if (iterations) *iterations = total_iterations;
                result = solver_rc;
                goto done;
            }
            if ((ST_double)wrong > 0.001 * (ST_double)N) delta *= 2.0;
        }
        if (round == CQREG_GLOB_ROUNDS) break;

        /* Cut values: the tau -/+ delta quantiles of a systematic sample */
        const ST_int stride = N / n_sample;
        const ST_double p_lo = tau - delta, p_hi = tau + delta;
        /* Only the two boundary ranks are needed. An open end includes
         * every row on that side, including any ties at the other cut. */
        size_t ranks[2], nranks = 0;
        if (p_lo > 0.0) ranks[nranks++] = (size_t)(p_lo * (n_sample - 1));
        if (p_hi < 1.0) ranks[nranks++] = (size_t)ceil(p_hi * (n_sample - 1));
        if (!nranks) break;
        ST_double cuts[2];
        cqreg_select_copy(r, n_sample, stride, sample, ranks, nranks, cuts);
        const ST_double cut_lo = p_lo > 0.0 ? cuts[0] : -DBL_MAX;
        const ST_double cut_hi = p_hi < 1.0 ? cuts[nranks - 1] : DBL_MAX;

        ST_int n_band = 0, n_up = 0, n_dn = 0;
        #pragma omp parallel for schedule(static) reduction(+ : n_band, n_up, n_dn)
        for (i = 0; i < N; i++) {
            const unsigned char where = r[i] > cut_hi ? 1 : (r[i] < cut_lo ? 2 : 0);
            side[i] = where;
            n_band += where == 0;
            n_up += where == 1;
            n_dn += where == 2;
        }
        /* No gain from a band of most rows; too few rows cannot carry the fit */
        if (n_band > N / 2 || n_band < 20 * K + 1000) break;

        const ST_int n_s = n_band + (n_up > 0) + (n_dn > 0);
        free(Xs); free(ys);
        Xs = (ST_double *)malloc((size_t)n_s * (size_t)K * sizeof(ST_double));
        ys = (ST_double *)malloc((size_t)n_s * sizeof(ST_double));
        if (!Xs || !ys) break;
        /* Column by column (y last): the band's rows in order, then the sums
         * of the rows above and of the rows below, each in row order */
        ST_int col;
        #pragma omp parallel for schedule(static)
        for (col = 0; col <= K; col++) {
            const ST_double *source = col < K ? X + (size_t)col * N : y;
            ST_double *dest = col < K ? Xs + (size_t)col * n_s : ys;
            ST_double sum_up = 0.0, sum_dn = 0.0;
            ST_int pos = 0;
            for (ST_int row = 0; row < N; row++) {
                const ST_double value = source[row];
                /* The pseudo-observation slot leaves room for a store
                 * even after the last row in the band. */
                dest[pos] = value;
                pos += side[row] == 0;
                sum_up += side[row] == 1 ? value : 0.0;
                sum_dn += side[row] == 2 ? value : 0.0;
            }
            if (n_up > 0) dest[pos++] = sum_up;
            if (n_dn > 0) dest[pos++] = sum_dn;
        }

        cqreg_ipm_config config = *aux_config;
        config.skip_crossover = 0;      /* the reduced problem's exact basic solution */
        config.start_beta = cur;
        cqreg_ipm_state *ipm = cqreg_ipm_create_lite(n_s, K, &config);
        if (!ipm) break;
        solver_rc = cqreg_fn_solve(ipm, ys, Xs, tau, cur);
        const int ok = solver_rc > 0 && ipm->converged;
        total_iterations += ipm->iterations;
        cqreg_ipm_free(ipm);
        if (!ok) break;
        have_side = 1;
    }

done:
    free(side); free(cur); free(sample); free(Xs); free(ys);
    return result;
}

/*
 * Preprocessing for the main fit (Portnoy and Koenker 1997): the fit of a
 * systematic subsample of about (K N)^(2/3) rows (a few times that, at least
 * 100,000) starts the globbed fit of all rows. On success beta holds
 * coefficients that solve the full problem (verified on every row) and
 * *iterations the interior-point iterations used; returns 0 when the caller
 * should run the full solve.
 */
static ST_int cqreg_main_fit_preprocessed(const ST_double *y, const ST_double *X,
                                          ST_int N, ST_int K, ST_double tau,
                                          const cqreg_ipm_config *main_config,
                                          ST_double *beta, ST_double *residuals,
                                          ST_int *iterations)
{
    if (N < CQREG_GLOB_MIN_N) return 0;
    ST_double want = 3.0 * pow((ST_double)K * (ST_double)N, 2.0 / 3.0);
    if (want < 100000.0) want = 100000.0;
    if (want > (ST_double)N / 4.0) return 0;
    const ST_int m = (ST_int)want;
    const ST_int stride = N / m;
    ST_int result = 0;
    ST_double *Xm = (ST_double *)malloc((size_t)m * (size_t)K * sizeof(ST_double));
    ST_double *ym = (ST_double *)malloc((size_t)m * sizeof(ST_double));
    ST_double *start = (ST_double *)malloc((size_t)K * sizeof(ST_double));
    cqreg_ipm_state *ipm = NULL;
    if (!Xm || !ym || !start) goto done;
    ST_int col;
    #pragma omp parallel for schedule(static)
    for (col = 0; col <= K; col++) {
        const ST_double *source = col < K ? X + (size_t)col * N : y;
        ST_double *dest = col < K ? Xm + (size_t)col * m : ym;
        for (ST_int row = 0; row < m; row++) dest[row] = source[(size_t)row * stride];
    }
    cqreg_ipm_config config = *main_config;
    config.verbose = 0;
    config.skip_crossover = 1;      /* only a starting point for the band */
    config.tol_gap = 1e-8;
    config.start_beta = NULL;
    config.start_is_solution = 0;
    ipm = cqreg_ipm_create_lite(m, K, &config);
    if (!ipm) goto done;
    ST_int sub_rc = cqreg_fn_solve(ipm, ym, Xm, tau, start);
    if (!(sub_rc > 0 && ipm->converged)) goto done;
    ST_int sub_iterations = ipm->iterations, glob_iterations = 0;
    cqreg_ipm_free(ipm);
    ipm = NULL;
    free(Xm); Xm = NULL;
    free(ym); ym = NULL;

    config = *main_config;
    config.verbose = 0;
    result = cqreg_aux_fit_globbed(y, X, N, K, tau, start, NULL, &config, beta,
                                   residuals, &glob_iterations);
    if (result > 0 && iterations) *iterations = sub_iterations + glob_iterations;

done:
    cqreg_ipm_free(ipm);
    free(Xm); free(ym); free(start);
    return result;
}

static ST_retcode cqreg_auxiliary_fits(const ST_double *y, const ST_double *X,
                                       ST_int N, ST_int K,
                                       ST_double q_lo, ST_double q_hi,
                                       cqreg_ipm_state *main_ipm,
                                       ST_double **beta_lo, ST_double **beta_hi,
                                       ST_int *rc_lo, ST_int *rc_hi)
{
    *beta_lo = (ST_double *)malloc(K * sizeof(ST_double));
    *beta_hi = (ST_double *)malloc(K * sizeof(ST_double));
    if (*beta_lo == NULL || *beta_hi == NULL) {
        free(*beta_lo);
        free(*beta_hi);
        *beta_lo = *beta_hi = NULL;
        ctools_error_alloc("cqreg");
        return 920;
    }

    ST_int skip_cross = (N > 1000) ? 1 : 0;

    cqreg_ipm_config aux_config;
    cqreg_ipm_config_init(&aux_config);
    aux_config.maxiter = main_ipm->config.maxiter;  /* qreg passes iterate() to the auxiliary fits */
    /* Density is a difference of two fitted quantiles. The response is in
     * units of its spread here, so solve more tightly than the
     * seven-significant-figure output contract so that this subtraction
     * does not dominate VCE error. */
    aux_config.tol_gap = 1e-8;
    aux_config.verbose = 0;
    aux_config.skip_crossover = skip_cross;

    /* Large samples: both fits on bands of rows around the main fit, which
     * the main state still holds; a fit that does not verify is redone on
     * all rows below. nopreprocess() leaves both to the full solves. */
    if (N >= CQREG_GLOB_MIN_N && main_ipm->beta != NULL && !main_ipm->config.no_preprocess) {
        double t_glob_start = ctools_timer_seconds();
        /* Both first bands use the main fit's final y - X beta, in the
         * solver's weighted units. Later rounds use two distinct scratch
         * vectors from the completed main solve. */
        ST_int code[2] = {0, 0};
        /* Pair nominal bands of up to 100,000 rows. For wide designs,
         * leave the team available to parallelize each cross-product. */
        const int pair = N <= 1250000 && (size_t)N * K <= 6500000 && ctools_get_max_threads() > 1;
        #pragma omp parallel for num_threads(2) schedule(static) if(pair)
        for (int j = 0; j < 2; j++) {
            if (!pair && j == 1 && code[0] == 0) continue;
            code[j] = cqreg_aux_fit_globbed(y, X, N, K, j ? q_hi : q_lo,
                                            main_ipm->beta, main_ipm->r_primal, &aux_config,
                                            j ? *beta_hi : *beta_lo,
                                            j ? main_ipm->fn_tmp : main_ipm->fn_r, NULL);
        }
        if (code[0] > 0 && code[1] > 0) {
            SF_scal_save("_cqreg_time_sparsity_aux", ctools_timer_seconds() - t_glob_start);
            *rc_lo = code[0];
            *rc_hi = code[1];
            return 0;
        }
    }

    cqreg_ipm_state *ipm_hi = cqreg_ipm_create_lite(N, K, &aux_config);
    if (ipm_hi == NULL) {
        free(*beta_lo);
        free(*beta_hi);
        *beta_lo = *beta_hi = NULL;
        ctools_error_alloc("cqreg");
        return 920;
    }

    /* Temporarily reconfigure the main state for the lo solve */
    cqreg_ipm_config saved_config = main_ipm->config;
    main_ipm->config = aux_config;

    ST_int lo = 0, hi = 0;
    double t_aux_start = ctools_timer_seconds();

#ifdef _OPENMP
    const int threads = ctools_get_max_threads();
    if (threads > 1 && (N <= 100000 || threads == 2)) {
        #pragma omp parallel sections num_threads(2)
        {
            #pragma omp section
            { lo = cqreg_fn_solve(main_ipm, y, X, q_lo, *beta_lo); }
            #pragma omp section
            { hi = cqreg_fn_solve(ipm_hi, y, X, q_hi, *beta_hi); }
        }
    } else
#endif
    {
        lo = cqreg_fn_solve(main_ipm, y, X, q_lo, *beta_lo);
        hi = cqreg_fn_solve(ipm_hi, y, X, q_hi, *beta_hi);
    }

    SF_scal_save("_cqreg_time_sparsity_aux", ctools_timer_seconds() - t_aux_start);

    /* Restore original config and free lite state */
    main_ipm->config = saved_config;
    const int no_memory = main_ipm->no_memory || ipm_hi->no_memory;
    cqreg_ipm_free(ipm_hi);

    /* A failed crossover allocation, or a Break during the fits */
    const int cancelled = ctools_cancel_requested();
    if (no_memory || cancelled) {
        free(*beta_lo);
        free(*beta_hi);
        *beta_lo = *beta_hi = NULL;
        if (cancelled) return 1;
        ctools_error_alloc("cqreg");
        return 920;
    }

    *rc_lo = lo;
    *rc_hi = hi;
    return 0;
}

/*
 * Estimate sparsity using the Siddiqui difference quotient method.
 * This is Stata's default "fitted" method for vce(iid).
 *
 * The method:
 * 1. Fit quantile regression at τ-h and τ+h
 * 2. Evaluate predicted quantiles at X̄ (mean of X)
 * 3. Sparsity = (Q̂(τ+h|X̄) - Q̂(τ-h|X̄)) / (2h)
 *
 * Auxiliary fits use a 1e-8 gap in units of the response spread,
 * compared with the main fit's default 1e-12. The VCE comparisons in
 * tests/stata/commands/cqreg/ check seven significant figures of accuracy.
 *
 * For a weighted fit y and X are the rows scaled by the weights (the fits
 * minimize the weighted check loss) and sum_w is the sum of the weights, so
 * the column sums of X over sum_w are qreg's weighted means of the design.
 * Unweighted, sum_w is N.
 *
 * Reference: Hendricks and Koenker (1992), Koenker (2005, sec. 3.4)
 */
static ST_retcode estimate_siddiqui_sparsity(const ST_double *y,
                                             const ST_double *X,
                                             ST_double sum_w,
                                             ST_int N, ST_int K,
                                             ST_double quantile,
                                             cqreg_bw_method bw_method,
                                             cqreg_ipm_state *main_ipm,
                                             ST_double precomputed_bw,
                                             ST_double *out_sparsity)
{
    ST_double h = (precomputed_bw > 0) ? precomputed_bw : cqreg_compute_bandwidth(N, quantile, bw_method);
    ST_double q_lo = quantile - h;
    ST_double q_hi = quantile + h;

    /* qreg stops when tau -/+ h leaves (0, 1): restricting the interval
     * would understate the standard errors. */
    if (q_lo <= 0.0 || q_hi >= 1.0) {
        cqreg_vce_bandwidth_error();
        return 498;
    }

    /* Auxiliary fits at tau -/+ h */
    ST_double *beta_lo = NULL, *beta_hi = NULL;
    ST_int rc_lo = 0, rc_hi = 0;
    ST_retcode aux_rc = cqreg_auxiliary_fits(y, X, N, K, q_lo, q_hi, main_ipm,
                                             &beta_lo, &beta_hi, &rc_lo, &rc_hi);
    if (aux_rc) return aux_rc;

    main_debug_log("Siddiqui: q_lo=%.4f, q_hi=%.4f, rc_lo=%d, rc_hi=%d\n",
                   q_lo, q_hi, rc_lo, rc_hi);
    main_debug_log("Siddiqui: beta_lo[0]=%.4f, beta_lo[1]=%.4f\n",
                   beta_lo[0], K > 1 ? beta_lo[1] : 0.0);
    main_debug_log("Siddiqui: beta_hi[0]=%.4f, beta_hi[1]=%.4f\n",
                   beta_hi[0], K > 1 ? beta_hi[1] : 0.0);

    /* Check convergence */
    if (rc_lo <= 0 || rc_hi <= 0) {
        main_debug_log("Siddiqui: FAILED - auxiliary solves did not converge\n");
        free(beta_lo);
        free(beta_hi);
        cqreg_vce_iterations_error();
        return 498;
    }

    /* Compute X̄ (mean of each column of X)
     * OPTIMIZATION: Parallel column summation with 8x unrolling */
    ST_double *x_bar = (ST_double *)calloc(K, sizeof(ST_double));
    if (x_bar == NULL) {
        free(beta_lo);
        free(beta_hi);
        ctools_error_alloc("cqreg");
        return 920;
    }

    ST_double inv_N = 1.0 / sum_w;
    ST_int N8 = N - (N & 7);

    #pragma omp parallel for if(K >= 4 && N > 10000)
    for (ST_int k = 0; k < K; k++) {
        const ST_double *Xk = &X[(size_t)k * N];
        ST_double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
        ST_double s4 = 0.0, s5 = 0.0, s6 = 0.0, s7 = 0.0;
        ST_int i;
        for (i = 0; i < N8; i += 8) {
            s0 += Xk[i];     s1 += Xk[i + 1];
            s2 += Xk[i + 2]; s3 += Xk[i + 3];
            s4 += Xk[i + 4]; s5 += Xk[i + 5];
            s6 += Xk[i + 6]; s7 += Xk[i + 7];
        }
        ST_double sum = ((s0 + s4) + (s1 + s5)) + ((s2 + s6) + (s3 + s7));
        for (; i < N; i++) {
            sum += Xk[i];
        }
        x_bar[k] = sum * inv_N;
    }

    /* Compute Q̂(τ-h|X̄) = X̄'β_lo and Q̂(τ+h|X̄) = X̄'β_hi */
    ST_double Qhat_lo = 0.0;
    ST_double Qhat_hi = 0.0;
    for (ST_int k = 0; k < K; k++) {
        Qhat_lo += x_bar[k] * beta_lo[k];
        Qhat_hi += x_bar[k] * beta_hi[k];
    }

    /* Siddiqui sparsity = (Q̂(τ+h|X̄) - Q̂(τ-h|X̄)) / (2h). At the mean of
     * the design the fitted quantile is nondecreasing in τ, so a difference
     * below qreg's sqrt(c(epsdouble)) (in the scaled response units, as the
     * fitted robust densities) is rounding: y has an atom at the quantile,
     * where qreg's exact vertices give zero sparsity and a zero covariance. */
    ST_double Qhat_diff = Qhat_hi - Qhat_lo;
    if (!(Qhat_diff > sqrt(DBL_EPSILON))) Qhat_diff = 0.0;
    ST_double sparsity = Qhat_diff / (2.0 * h);

    main_debug_log("Siddiqui: Qhat_lo=%.4f, Qhat_hi=%.4f, h=%.6f\n",
                   Qhat_lo, Qhat_hi, h);
    main_debug_log("Siddiqui: sparsity = (%.4f - %.4f) / (2*%.6f) = %.4f\n",
                   Qhat_hi, Qhat_lo, h, sparsity);

    /* Reported as computed: qreg's fitted iid VCE uses sparsity^2. */

    /* Cleanup */
    free(beta_lo);
    free(beta_hi);
    free(x_bar);

    main_debug_log("Siddiqui: returning sparsity=%.4f\n", sparsity);
    *out_sparsity = sparsity;
    return 0;
}

/*
 * Estimate per-observation densities for robust VCE using Stata's fitted method.
 *
 * This implements Stata's qreg vce(robust) approach:
 * 1. Fit QR at τ-h to get β_lo
 * 2. Fit QR at τ+h to get β_hi
 * 3. For each observation i:
 *    f_i = (2*h) / (x_i' * β_hi - x_i' * β_lo)
 *
 * This is the "fitted" method density estimator - it uses predicted values
 * from auxiliary quantile regressions rather than kernel density estimation.
 *
 * Parameters:
 *   obs_density  - Output: per-observation density estimates (N)
 *   y            - Response variable (N), rows scaled by the weights if any
 *   X            - Design matrix (N x K, column-major), likewise scaled
 *   X_pred       - Unscaled design for the fitted quantiles x_i'beta
 *   N            - Number of observations
 *   K            - Number of regressors
 *   quantile     - Target quantile (0 < τ < 1)
 *   bw_method    - Bandwidth selection method
 *   ipm_config   - IPM solver configuration
 *   main_beta    - Beta from main solve (for warm start)
 *   out_bandwidth - Output: bandwidth used
 *
 * Returns:
 *   Average sparsity (for compatibility with IID method)
 */
static ST_retcode estimate_fitted_per_obs_density(ST_double *obs_density,
                                                  const ST_double *y,
                                                  const ST_double *X,
                                                  const ST_double *X_pred,
                                                  ST_int N, ST_int K,
                                                  ST_double quantile,
                                                  cqreg_bw_method bw_method,
                                                  cqreg_ipm_state *main_ipm,
                                                  ST_double *out_bandwidth,
                                                  ST_double precomputed_bw,
                                                  ST_double *out_sparsity)
{
    ST_double h = (precomputed_bw > 0) ? precomputed_bw : cqreg_compute_bandwidth(N, quantile, bw_method);
    ST_double q_lo = quantile - h;
    ST_double q_hi = quantile + h;

    *out_bandwidth = h;

    /* qreg stops when tau -/+ h leaves (0, 1) */
    if (q_lo <= 0.0 || q_hi >= 1.0) {
        cqreg_vce_bandwidth_error();
        return 498;
    }

    /* Auxiliary fits at tau -/+ h */
    ST_double *beta_lo = NULL, *beta_hi = NULL;
    ST_int rc_lo = 0, rc_hi = 0;
    ST_retcode aux_rc = cqreg_auxiliary_fits(y, X, N, K, q_lo, q_hi, main_ipm,
                                             &beta_lo, &beta_hi, &rc_lo, &rc_hi);
    if (aux_rc) return aux_rc;

    /* Check convergence */
    if (rc_lo <= 0 || rc_hi <= 0) {
        free(beta_lo);
        free(beta_hi);
        cqreg_vce_iterations_error();
        return 498;
    }

    /*
     * Compute per-observation densities using Stata's formula:
     * f_i = (2*h) / (xb_hi - xb_lo)
     *
     * where xb_lo = x_i' * beta_lo, xb_hi = x_i' * beta_hi
     *
     * If (xb_hi - xb_lo) is too small, set f_i = 0 (Stata uses sqrt(c(epsdouble)))
     *
     * Parallel over observations: each observation's density is independent.
     */
    /* qreg's sqrt(c(epsdouble)), applied in the scaled response units */
    ST_double eps_sqrt = sqrt(DBL_EPSILON);
    ST_double two_h = 2.0 * h;

    #pragma omp parallel for if(N > 1000)
    for (ST_int i = 0; i < N; i++) {
        /* Compute xb_lo = x_i' * beta_lo and xb_hi = x_i' * beta_hi
         * OPTIMIZATION: Compute both dot products in a single pass with 4x unrolling */
        ST_double xb_lo = 0.0;
        ST_double xb_hi = 0.0;

        ST_int K4 = K - (K & 3);
        ST_int k;
        for (k = 0; k < K4; k += 4) {
            ST_double x0 = X_pred[(size_t)k * N + i];
            ST_double x1 = X_pred[(size_t)(k + 1) * N + i];
            ST_double x2 = X_pred[(size_t)(k + 2) * N + i];
            ST_double x3 = X_pred[(size_t)(k + 3) * N + i];
            xb_lo += x0 * beta_lo[k] + x1 * beta_lo[k + 1] + x2 * beta_lo[k + 2] + x3 * beta_lo[k + 3];
            xb_hi += x0 * beta_hi[k] + x1 * beta_hi[k + 1] + x2 * beta_hi[k + 2] + x3 * beta_hi[k + 3];
        }
        for (; k < K; k++) {
            ST_double x_ik = X_pred[(size_t)k * N + i];
            xb_lo += x_ik * beta_lo[k];
            xb_hi += x_ik * beta_hi[k];
        }

        ST_double diff = xb_hi - xb_lo;

        if (diff > eps_sqrt) {
            obs_density[i] = two_h / diff;
        } else {
            obs_density[i] = 0.0;
        }
    }

    /* Cleanup */
    free(beta_lo);
    free(beta_hi);

    /* qreg reports no sparsity for the fitted robust and cluster VCEs, and
     * the VCE uses obs_density, so no average is formed. */
    *out_sparsity = SV_missval;
    return 0;
}

/*
 * Set to exactly zero the residuals that are zero to working precision:
 * |r_i| <= 8 (K+1) eps (|y_i| + sum_j |x_ij b_j|), the rounding error of
 * y_i - x_i'beta. With tied or discrete data many observations besides the
 * basis lie on the quantile hyperplane; that rounding would otherwise stand
 * in for zero-width percentile gaps or kernel bandwidths, where qreg's
 * exactly computed residuals give zero (and its r(498)). The bound must stay
 * at rounding level: a larger one also zeroes genuine residuals whenever
 * the level of y or of cancelling x_ij b_j terms is large (e.g. an uncentered
 * year trend).
 */
static void cqreg_snap_zero_residuals(ST_double *r, const ST_double *y,
                                      const ST_double *X, const ST_double *beta,
                                      ST_int N, ST_int K)
{
    const ST_double tol = 8.0 * (ST_double)(K + 1) * DBL_EPSILON;
    #pragma omp parallel for if(N > 100000)
    for (ST_int i = 0; i < N; i++) {
        ST_double m = fabs(y[i]);
        for (ST_int j = 0; j < K; j++) {
            m += fabs(X[(size_t)j * N + i] * beta[j]);
        }
        if (fabs(r[i]) <= tol * m) r[i] = 0.0;
    }
}

/*
 * Whether the reported vertex is one of several optima. At the basic solution
 * through the K basis observations (B, the K x K matrix of their rows), each
 * edge of the LP leaves along v_j = B^-1 e_j, moving basis residual j off zero
 * while the others stay at zero. Along +v_j (-v_j) the objective changes at
 * the rate
 *   D+_j = (1 - tau) - xi_j + sum_d rho(-a_dj),
 *   D-_j = tau + xi_j + sum_d rho(a_dj),
 * with a_ij = x_i'v_j, xi_j = sum of psi_i a_ij over the nonbasic observations
 * with nonzero residuals (psi_i = tau, or tau - 1 below the fit), and d the
 * other observations on the fitted hyperplane (degenerate, zero to working
 * precision as in cqreg_snap_zero_residuals). All rates are >= 0 at an
 * optimum (Koenker and Bassett 1978); a zero rate (a zero reduced cost) is an
 * edge of optimal solutions, so the optimum is not unique. Rates within
 * rounding of zero count as zero: 1000 eps times a bound on the sum of
 * |a_ij| over the nonbasic observations. With degenerate observations an
 * optimal face can also leave the vertex between edges, which this test does
 * not see; it never reports a unique optimum as not unique.
 * Returns 1 (not unique), 0, -1 (not determined: singular basis), or -2
 * (allocation failure).
 */
static int cqreg_optimum_not_unique(const ST_double *y, const ST_double *X,
                                    const ST_double *beta, const ST_double *r,
                                    ST_int N, ST_int K, ST_double tau,
                                    const ST_int *basis)
{
    ST_double *B = (ST_double *)malloc((size_t)K * 2 * K * sizeof(ST_double));
    ST_double *g = (ST_double *)calloc((size_t)K, sizeof(ST_double));
    ST_double *S = (ST_double *)calloc((size_t)K, sizeof(ST_double));
    ST_double *dplus = (ST_double *)calloc((size_t)K, sizeof(ST_double));
    ST_double *dminus = (ST_double *)calloc((size_t)K, sizeof(ST_double));
    unsigned char *in_basis = (unsigned char *)calloc((size_t)N, 1);
    int result = -1;
    ST_int i, j, k, c;
    const ST_int W = 2 * K;
    const ST_double rtol = 8.0 * (ST_double)(K + 1) * DBL_EPSILON;

    if (!B || !g || !S || !dplus || !dminus || !in_basis) { result = -2; goto done; }
    for (j = 0; j < K; j++) {
        if (basis[j] < 0 || basis[j] >= N) goto done;
        in_basis[basis[j]] = 1;
    }
    /* [B | I] -> [I | B^-1] by Gauss-Jordan with partial pivoting */
    for (j = 0; j < K; j++) {
        for (k = 0; k < K; k++) {
            B[j * W + k] = X[(size_t)k * N + basis[j]];
            B[j * W + K + k] = (j == k) ? 1.0 : 0.0;
        }
    }
    for (c = 0; c < K; c++) {
        ST_int pivot = c;
        for (j = c + 1; j < K; j++)
            if (fabs(B[j * W + c]) > fabs(B[pivot * W + c])) pivot = j;
        if (!(fabs(B[pivot * W + c]) > 0.0)) goto done;
        if (pivot != c) {
            for (k = 0; k < W; k++) {
                ST_double t = B[c * W + k]; B[c * W + k] = B[pivot * W + k]; B[pivot * W + k] = t;
            }
        }
        ST_double d = B[c * W + c];
        for (k = 0; k < W; k++) B[c * W + k] /= d;
        for (j = 0; j < K; j++) {
            if (j == c || B[j * W + c] == 0.0) continue;
            ST_double f = B[j * W + c];
            for (k = 0; k < W; k++) B[j * W + k] -= f * B[c * W + k];
        }
    }
    /* B^-1[k][j] = B[k * W + K + j]; a_ij = sum_k x_ik B^-1[k][j] */
    for (i = 0; i < N; i++) {
        if (in_basis[i]) continue;
        ST_double m = fabs(y[i]);
        for (k = 0; k < K; k++) {
            ST_double x = X[(size_t)k * N + i];
            S[k] += fabs(x);
            m += fabs(x * beta[k]);
        }
        if (fabs(r[i]) <= rtol * m) {
            /* degenerate: rho(-a) on +v_j, rho(a) on -v_j */
            for (j = 0; j < K; j++) {
                ST_double a = 0.0;
                for (k = 0; k < K; k++) a += X[(size_t)k * N + i] * B[k * W + K + j];
                dplus[j] += (a > 0.0) ? (1.0 - tau) * a : -tau * a;
                dminus[j] += (a > 0.0) ? tau * a : (tau - 1.0) * a;
            }
        } else {
            ST_double psi = (r[i] > 0.0) ? tau : tau - 1.0;
            for (k = 0; k < K; k++) g[k] += psi * X[(size_t)k * N + i];
        }
    }
    result = 0;
    for (j = 0; j < K; j++) {
        ST_double xi = 0.0, scale = 1.0;
        for (k = 0; k < K; k++) {
            xi += g[k] * B[k * W + K + j];
            scale += fabs(B[k * W + K + j]) * S[k];
        }
        ST_double tol = 1000.0 * DBL_EPSILON * scale;
        if ((1.0 - tau) - xi + dplus[j] <= tol || tau + xi + dminus[j] <= tol) result = 1;
    }

done:
    free(B); free(g); free(S); free(dplus); free(dminus); free(in_basis);
    return result;
}

/* ============================================================================
 * Helper: Store results to Stata
 * ============================================================================ */

/* Keep all fits and covariance calculations in the same well-scaled design.
 * An observed origin avoids summing a large level before subtracting it. */
static ST_retcode cqreg_normalize_design(cqreg_state *s)
{
    int invalid = 0;
    #pragma omp parallel for schedule(static) reduction(|:invalid) if(s->K > 2 && (size_t)s->N * (s->K - 1) > 200000)
    for (int j = 0; j < s->K - 1; j++) {
        double *x = s->X + (size_t)j * s->N;
        double origin = x[0], spread = 0;
        int indicator = 1;
        for (int i = 0; i < s->N; i++)
            if (x[i] != 0 && x[i] != 1) { indicator = 0; break; }
        /* Keep the original indicator/constant parameterization for qreg's
         * generalized inverse when discrete outcomes have zero density in
         * a factor level. These columns already have a safe origin. */
        if (indicator) origin = 0;
        for (int i = 0; i < s->N; i++) spread = fmax(spread, fabs(x[i] - origin));
        if (!isfinite(spread)) {
            invalid = 1;
            continue;
        }
        int exponent = 0;
        if (spread > 0) frexp(spread, &exponent);
        s->x_shift[j] = origin;
        s->x_exponent[j] = exponent;
        for (int i = 0; i < s->N; i++) {
            double delta = x[i] - origin;
            x[i] = scalbn(delta, -exponent);
            if (delta != 0 && fabs(x[i]) < sqrt(DBL_MIN)) {
                invalid = 1;
                break;
            }
        }
    }
    return invalid ? 498 : 0;
}

/* Apply b_original = T b + response_shift and V_original = T V T'.
 * Work in extended precision until the final power-of-two unit conversion;
 * never form an overflowing scale squared or invert the uncentered design. */
static ST_retcode cqreg_restore_units(cqreg_state *s, double shift, int exponent)
{
    int K = s->K, last = K - 1;
    long double *t = calloc((size_t)K, sizeof(*t));
    long double *cross = calloc((size_t)K, sizeof(*cross));
    if (!t || !cross) { free(t); free(cross); return 920; }
    t[last] = 1;
    for (int j = 0; j < last; j++) t[j] = -scalbnl(s->x_shift[j], -s->x_exponent[j]);
    long double intercept = 0, variance = 0;
    for (int i = 0; i < K; i++) {
        intercept += t[i] * s->beta[i];
        if (s->vce_unshifted) {
            /* V is already in the unshifted basis (cqreg_compute_vce) */
            cross[i] = s->V[(size_t)i*K+last];
            continue;
        }
        for (int j = 0; j < K; j++) cross[i] += s->V[(size_t)i*K+j] * t[j];
        variance += t[i] * cross[i];
    }
    if (s->vce_unshifted) variance = s->V[(size_t)last*K+last];
    for (int i = 0; i < last; i++) {
        s->beta[i] = (double)scalbnl(s->beta[i], exponent - s->x_exponent[i]);
        for (int j = 0; j < last; j++) {
            double old = s->V[(size_t)i*K+j];
            double value = (double)scalbnl(old, 2*exponent - s->x_exponent[i] - s->x_exponent[j]);
            if (i == j && old > 0 && value < DBL_MIN) { free(t); free(cross); return 498; }
            s->V[(size_t)i*K+j] = value;
        }
        s->V[(size_t)i*K+last] = s->V[(size_t)last*K+i] =
            (double)scalbnl(cross[i], 2*exponent - s->x_exponent[i]);
    }
    s->beta[last] = (double)(scalbnl(intercept, exponent) + shift);
    s->V[(size_t)last*K+last] = (double)scalbnl(variance, 2*exponent);
    free(t); free(cross);
    if (variance > 0 && s->V[(size_t)last*K+last] < DBL_MIN) return 498;
    for (int i = 0; i < K; i++) {
        if (!isfinite(s->beta[i]) || SF_is_missing(s->beta[i])) return 498;
        if (s->V[(size_t)i*K+i] < 0) return 498;
        for (int j = 0; j < K; j++)
            if (!isfinite(s->V[(size_t)i*K+j]) || SF_is_missing(s->V[(size_t)i*K+j])) return 498;
    }
    return 0;
}

static ST_retcode store_results(cqreg_state *state)
{
    ST_int K = state->K;
    ST_int k, j;
    char scalar_name[64];
    ST_retcode rc;

#define CQREG_SAVE(name, value) do { if ((rc = store_scalar(name, value))) return rc; } while (0)

    /* Store scalar results */
    CQREG_SAVE("__cqreg_N", (ST_double)state->N);
    CQREG_SAVE("__cqreg_K_keep", (ST_double)(K - 1));  /* Exclude constant for reporting */
    CQREG_SAVE("__cqreg_sum_adev", state->sum_adev);
    CQREG_SAVE("__cqreg_sum_rdev", state->sum_rdev);
    CQREG_SAVE("__cqreg_q_v", state->q_v);
    CQREG_SAVE("__cqreg_sparsity", state->sparsity);
    CQREG_SAVE("__cqreg_bandwidth", state->bandwidth);
    CQREG_SAVE("__cqreg_iterations", (ST_double)state->iterations);
    CQREG_SAVE("__cqreg_converged", (ST_double)state->converged);
    if (state->density_method == CQREG_DENSITY_KERNEL) {
        CQREG_SAVE("__cqreg_kbwidth", state->kbwidth);
    }

    /* Store coefficients (exclude constant for now, stored separately) */
    for (k = 0; k < K - 1; k++) {
        snprintf(scalar_name, sizeof(scalar_name), "__cqreg_beta_%d", k + 1);
        CQREG_SAVE(scalar_name, state->beta[k]);
    }

    /* Store constant */
    CQREG_SAVE("__cqreg_cons", state->beta[K - 1]);

    /* Store cluster info if applicable */
    if (state->vce_type == CQREG_VCE_CLUSTER) {
        CQREG_SAVE("__cqreg_N_clust", (ST_double)state->num_clusters);
    }

    /* Store VCE matrix */
    for (k = 0; k < K; k++) {
        for (j = 0; j < K; j++) {
            /* Stata matrices are 1-indexed */
            ST_retcode rc = ctools_mat_store("__cqreg_V", k + 1, j + 1,
                                            state->V[(size_t)k * K + j]);
            if (rc) return rc;
        }
    }
    return 0;
}
#undef CQREG_SAVE

/* ============================================================================
 * Main Entry Point
 * ============================================================================ */

ST_retcode cqreg_full_regression(const char *args)
{
    (void)args;  /* Unused - arguments parsed via Stata scalars */
    main_debug_open();
    main_debug_log("cqreg_full_regression: ENTRY\n");

    cqreg_state *state = NULL;
    cqreg_ipm_config ipm_config;
    ST_retcode rc = 0;
    int response_exponent = 0;
    ST_double response_shift = 0.0;


    /* Timer */
    double time_start = ctools_timer_seconds();


    /* ========================================================================
     * Step 1: Read parameters from Stata scalars
     * ======================================================================== */

    ST_double quantile = read_scalar("__cqreg_quantile", 0.5);
    ST_int K_total = read_scalar_int("__cqreg_K", 2);  /* depvar + indepvars */
    ST_int G = read_scalar_int("__cqreg_G", 0);
    ST_int vce_type = read_scalar_int("__cqreg_vce_type", 0);
    ST_int bw_method = read_scalar_int("__cqreg_bw_method", 0);
    ST_int density_method = read_scalar_int("__cqreg_density_method", 1);  /* Default: fitted */
    ST_double precomputed_bw = read_scalar("__cqreg_bandwidth", -1.0);  /* Pre-computed in Stata for precision */
    ST_int verbose = read_scalar_int("__cqreg_verbose", 0);
    ST_double tolerance = read_scalar("__cqreg_tolerance", 1e-12);
    ST_int maxiter = read_scalar_int("__cqreg_maxiter", 200);
    /* nopreprocess(#) with # > 0: no preprocessing in large samples. A wrapper
     * that predates the option does not set the scalar. */
    ST_int nopreprocess = read_scalar_int("__cqreg_nopreprocess", 0) != 0;
    /* Kernel method: kernel and invnormal(q+h) - invnormal(q-h) from Stata */
    ST_int kernel = read_scalar_int("__cqreg_kernel", CQREG_KERNEL_EPANECHNIKOV);
    ST_double kfactor = read_scalar("__cqreg_kfactor", -1.0);
    /* The sample marker follows every other variable in place of an if */
    ST_int touse = read_scalar_int("__cqreg_touse", 0);
    /* Weights, a variable after the cluster variable: 0 none, 1 fweight,
     * 2 iweight (qreg fits pweights as iweights) */
    ST_int weight_type = read_scalar_int("__cqreg_wtype", 0);
    if (weight_type < 0 || weight_type > 2) {
        ctools_error("cqreg", "invalid weight type");
        return 198;
    }

    if (!isfinite(tolerance) || tolerance <= 0.0 || tolerance > 1.0) {
        ctools_error("cqreg", "tolerance must be greater than zero and at most one");
        main_debug_close();
        return 198;
    }
    if (G > 0 || maxiter < 1) {
        ctools_error("cqreg", "absorb() is unsupported and maxiter must be positive");
        main_debug_close();
        return 198;
    }

    /* Validate quantile */
    if (quantile <= 0.0 || quantile >= 1.0) {
        ctools_error("cqreg", "Quantile must be between 0 and 1");
        return 198;
    }

    /* qreg defines the residual method for the iid VCE only (r(184)) */
    if (density_method == CQREG_DENSITY_RESIDUAL && vce_type != CQREG_VCE_IID) {
        ctools_error("cqreg", "denmethod(residual) may only be combined with vce(iid)");
        return 184;
    }
    if (density_method == CQREG_DENSITY_KERNEL &&
        (kernel < CQREG_KERNEL_EPANECHNIKOV || kernel > CQREG_KERNEL_TRIANGLE)) {
        ctools_error("cqreg", "invalid kernel");
        return 198;
    }

    /* Offsets into the K x K matrices are ST_int (see CQREG_MAX_K) */
    if (K_total < 1 || K_total > CQREG_MAX_K) {
        ctools_error("cqreg", "at most %d regressors are supported", CQREG_MAX_K - 1);
        return 103;
    }

    /* Build variable index array for filtered loading.
     * Load ALL variables in one shot: depvar + indepvars + cluster var.
     * This avoids a redundant SPI pass for cluster loading later. */
    ST_int depvar_idx = 1;  /* First variable */
    ST_int K_x = K_total - 1;  /* Number of indepvars */
    ST_int K = K_x + 1;  /* Including constant */

    ST_int has_cluster = (vce_type == CQREG_VCE_CLUSTER) ? 1 : 0;
    ST_int has_weight = (weight_type != 0) ? 1 : 0;
    ST_int nvars_to_load = 1 + K_x + has_cluster + has_weight;
    int *var_indices = (int *)malloc((size_t)nvars_to_load * sizeof(int));
    if (var_indices == NULL) {
        ctools_error("cqreg", "Memory allocation failed for var_indices");
        return 920;
    }
    var_indices[0] = depvar_idx;
    for (ST_int k = 0; k < K_x; k++) {
        var_indices[1 + k] = k + 2;  /* Variables 2 to K_total */
    }
    if (has_cluster) {
        var_indices[1 + K_x] = K_total + 1;  /* Cluster variable */
    }
    if (has_weight) {
        var_indices[1 + K_x + has_cluster] = K_total + 1 + has_cluster;
    }

    /* Load data with if/in filtering using ctools_data_load.
     * This selects rows by the sample marker (or SF_ifobs) and returns only
     * filtered observations. All vars (depvar, indepvars, cluster) are loaded
     * in one parallel pass. */
    ctools_filtered_data filtered;
    ctools_filtered_data_init(&filtered);
    int load_flags = CTOOLS_LOAD_NO_SORT_ORDER | (touse ? CTOOLS_LOAD_MARKER : CTOOLS_LOAD_CHECK_IF);
    stata_retcode load_rc = ctools_data_load(&filtered, var_indices,
                                                       (size_t)nvars_to_load, 0, 0, load_flags);
    free(var_indices);
    var_indices = NULL;

    if (load_rc != STATA_OK) {
        ctools_filtered_data_free(&filtered);
        ctools_error("cqreg", "Failed to load data");
        return ctools_stata_rc(load_rc);
    }

    ST_int N = (ST_int)filtered.data.nobs;

    if (N <= 0) {
        ctools_filtered_data_free(&filtered);
        ctools_error("cqreg", "No observations");
        return 2000;
    }

    main_debug_log("cqreg_full_regression: N_filtered=%d\n", N);

    /* Number of variables passed to plugin (for validation if needed) */
    (void)SF_nvars();

    /* Cluster data is already loaded in filtered.data.vars[].
     * Layout: [depvar, x1..xK, cluster]
     */
    main_debug_log("Step 1 done: N=%d, K=%d, q=%.3f\n", N, K, quantile);

    /* ========================================================================
     * Step 2: Create state and load data
     * ======================================================================== */

    main_debug_log("Step 2: Creating state...\n");
    state = cqreg_state_create(N, K);
    if (state == NULL) {
        ctools_filtered_data_free(&filtered);
        ctools_error("cqreg", "Failed to create state");
        return 920;
    }


    state->quantile = quantile;
    state->weight_type = weight_type;
    state->vce_type = (cqreg_vce_type)vce_type;
    state->bw_method = (cqreg_bw_method)bw_method;
    state->density_method = (cqreg_density_method)density_method;

    main_debug_log("State created. Loading data...\n");

    /* Load data from filtered structure (already loaded with if/in filtering) */
    if (load_data_filtered(state, &filtered, K_x) != 0) {
        main_debug_log("ERROR: load_data_filtered failed\n");
        cqreg_state_free(state);
        ctools_filtered_data_free(&filtered);
        main_debug_close();
        return 920;
    }

    main_debug_log("Data loaded successfully\n");

    /* Record data load time (matches creghdfe - pure data transfer) */
    state->time_load = ctools_timer_seconds() - time_start;

    const ST_double *raw_y = filtered.data.vars[0].data.dbl;
    /* Constant y: all values of y are the same */
    {
        ST_int i = 1;
        while (i < N && raw_y[i] == raw_y[0]) i++;
        if (i == N) {
            /* qreg fits the constant and then cannot estimate the density:
             * a kernel density posts missing values, r(504); the fitted and
             * residual densities stop with r(498) */
            ST_retcode y_rc = 498;
            if (state->density_method == CQREG_DENSITY_KERNEL) {
                ctools_error("cqreg", "matrix has missing values");
                y_rc = 504;
            } else if (state->density_method == CQREG_DENSITY_RESIDUAL) {
                ctools_error("cqreg", "sparsity estimate of 0 is too small; computation of "
                             "coefficient standard errors cannot be completed");
            } else {
                ctools_error("cqreg", "VCE computation failed; try increasing the maximum "
                             "number of iterations or try bsqreg");
            }
            cqreg_state_free(state);
            ctools_filtered_data_free(&filtered);
            main_debug_close();
            return y_rc;
        }
    }

    /* Keep all fits, crossover checks and density/VCE calculations in the
     * same centered, scaled response units. The scale is the spread of y,
     * not its magnitude: qreg's thresholds are absolute, so dividing by
     * max|y| would make them relative to one outlier or to the level.
     * Convert every response-dimensional result back after the VCE.
     * Read once from the loader for each pass. The destination can hold
     * the absolute deviations until the scale has been determined. */
    cqreg_response_transform(raw_y, N, state->y, state->residuals,
                             &response_shift, &response_exponent);
    #pragma omp parallel for schedule(static) if(N >= 65536)
    for (ST_int i = 0; i < N; i++)
        state->y[i] = scalbn(raw_y[i] - response_shift, -response_exponent);

    /* Weights, copied before the loaded columns are released. The ado
     * passes only positive weights (marksample drops zero weights and
     * cqreg rejects negative iweights). */
    if (has_weight) {
        const ST_double *wsrc = filtered.data.vars[1 + K_x + has_cluster].data.dbl;
        state->weights = (ST_double *)ctools_cacheline_alloc((size_t)N * sizeof(ST_double));
        if (state->weights == NULL) {
            ctools_error_alloc("cqreg");
            cqreg_state_free(state);
            ctools_filtered_data_free(&filtered);
            main_debug_close();
            return 920;
        }
        for (ST_int i = 0; i < N; i++) {
            if (!(wsrc[i] > 0.0) || !isfinite(wsrc[i]) || SF_is_missing(wsrc[i])) {
                ctools_error("cqreg", "weights must be positive");
                cqreg_state_free(state);
                ctools_filtered_data_free(&filtered);
                main_debug_close();
                return 402;
            }
            state->weights[i] = wsrc[i];
        }
    }

    rc = cqreg_normalize_design(state);
    if (rc) {
        ctools_error("cqreg", "regressor range cannot be represented safely; rescale the input");
        cqreg_state_free(state);
        ctools_filtered_data_free(&filtered);
        return rc;
    }

    /* Compute sample quantile and raw sum of deviations for pseudo R^2 */
    if (state->weights != NULL)
        state->q_v = cqreg_compute_quantile_w(state->y, state->weights, N, quantile);
    else
        /* The response transform already centered on rank (N-1)/2. */
        state->q_v = quantile == 0.5 ? 0.0 : cqreg_compute_quantile(state->y, N, quantile);
    if (isnan(state->q_v)) {
        ctools_error_alloc("cqreg");
        cqreg_state_free(state);
        ctools_filtered_data_free(&filtered);
        main_debug_close();
        return 920;
    }
    state->sum_rdev = (state->weights != NULL)
        ? cqreg_sum_raw_deviations_w(state->y, state->weights, N, state->q_v, quantile)
        : cqreg_sum_raw_deviations(state->y, N, state->q_v, quantile);
    main_debug_log("Computed q_v=%.6f, sum_rdev=%.4f\n", state->q_v, state->sum_rdev);

    /* Load cluster variable from pre-loaded data (no SPI re-read) */
    if (vce_type == CQREG_VCE_CLUSTER) {
        ST_double *cluster_data = filtered.data.vars[1 + K_x].data.dbl;
        if (load_clusters_from_data(state, cluster_data, N) != 0) {
            ctools_error_alloc("cqreg");
            cqreg_state_free(state);
            ctools_filtered_data_free(&filtered);
            return 920;
        }
    }

    /* y, X and the cluster ids are copied into the state: release the loaded
     * columns before the solver allocates its N-sized workspace. The
     * observation map stays with the state, for the basis (e(basis)). */
    state->obs_map = filtered.obs_map;
    filtered.obs_map = NULL;
    ctools_filtered_data_free(&filtered);

    /* ========================================================================
     * Step 3b: Collinearity detection
     * ======================================================================== */

    ST_int *is_collinear = NULL;
    /* Weighted fits solve the problem with each row scaled by its weight:
     * rho_q(w r) = w rho_q(r) for w > 0, so the scaled problem minimizes the
     * weighted check loss. Ys and Xs are those rows (y and X themselves
     * when unweighted); sum_w is the sum of the weights (N unweighted). */
    ST_double *Ys_owned = NULL, *Xs_owned = NULL;
    const ST_double *Ys = NULL, *Xs = NULL;
    ST_double sum_w = (ST_double)N;
    int weight_exponent = 0;

    if (K_x > 0) {
        /* Compute X'X for collinearity check */
        ST_double *xtx = (ST_double *)malloc((size_t)K_x * K_x * sizeof(ST_double));
        is_collinear = (ST_int *)calloc(K_x, sizeof(ST_int));

        if (!xtx || !is_collinear) {
            free(xtx);
            free(is_collinear);
            cqreg_state_free(state);
            ctools_filtered_data_free(&filtered);
            ctools_error("cqreg", "Memory allocation failed for collinearity check");
            main_debug_close();
            return 920;
        }

        /* Column means (the same sum for every pair a column appears in),
         * then the centred cross products, one row of the triangle per thread */
        ST_double *col_means = (ST_double *)malloc((size_t)(K_x > 0 ? K_x : 1) * sizeof(ST_double));
        if (!col_means) {
            free(xtx);
            free(is_collinear);
            cqreg_state_free(state);
            ctools_filtered_data_free(&filtered);
            ctools_error("cqreg", "Memory allocation failed for collinearity check");
            main_debug_close();
            return 920;
        }
        ST_int ci;
        #pragma omp parallel for schedule(static) if(K_x > 1 && (size_t)N * (size_t)K_x > 200000)
        for (ci = 0; ci < K_x; ci++) {
            const ST_double *Xi = &state->X[(size_t)ci * N];
            /* Anchor the sum so a constant column has exactly zero centred
             * norm. Summing Xi/N can round its mean away from Xi, turning
             * that zero norm into a spurious full-rank correlation column. */
            long double centered_sum = 0.0L;
            for (ST_int row = 0; row < N; row++)
                centered_sum += (long double)Xi[row] - Xi[0];
            col_means[ci] = Xi[0] + (ST_double)(centered_sum / N);
        }
        #pragma omp parallel for schedule(dynamic) if(K_x > 1 && (size_t)N * (size_t)K_x > 200000)
        for (ci = 0; ci < K_x; ci++) {
            const ST_double *Xi = &state->X[(size_t)ci * N];
            const ST_double mean_i = col_means[ci];
            for (ST_int j = ci; j < K_x; j++) {
                const ST_double *Xj = &state->X[(size_t)j * N];
                const ST_double mean_j = col_means[j];
                ST_double val = 0.0;
                for (ST_int row = 0; row < N; row++)
                    val += (Xi[row] - mean_i) * (Xj[row] - mean_j);
                xtx[ci * K_x + j] = val;
                xtx[j * K_x + ci] = val;
            }
        }
        free(col_means);

        /* Detect numerical collinearity via Cholesky on the correlation
         * matrix, as _rmcoll: the screen must not depend on the units of x */
        ST_int num_collinear = detect_collinearity_scaled(xtx, K_x, is_collinear, verbose);
        free(xtx);

        if (num_collinear < 0) {
            free(is_collinear);
            cqreg_state_free(state);
            ctools_filtered_data_free(&filtered);
            ctools_error("cqreg", "Collinearity detection failed");
            main_debug_close();
            return 920;
        }

        /* Store collinearity flags to Stata */
        char scalar_name[64];
        for (ST_int k = 0; k < K_x; k++) {
            snprintf(scalar_name, sizeof(scalar_name), "__cqreg_collinear_%d", k + 1);
            if ((rc = store_scalar(scalar_name, (ST_double)is_collinear[k]))) goto cleanup;
        }

        main_debug_log("Collinearity: %d of %d variables collinear\n", num_collinear, K_x);

        /* Compact X if any collinear variables found */
        if (num_collinear > 0) {
            ST_int K_keep_x = K_x - num_collinear;
            ST_int K_new = K_keep_x + 1;  /* +1 for constant */

            /* Compact X in-place: shift non-collinear columns to front */
            ST_int dst = 0;
            for (ST_int k = 0; k < K_x; k++) {
                if (!is_collinear[k]) {
                    if (dst != k) {
                        memcpy(&state->X[(size_t)dst * N], &state->X[(size_t)k * N],
                               (size_t)N * sizeof(ST_double));
                    }
                    state->x_shift[dst] = state->x_shift[k];
                    state->x_exponent[dst] = state->x_exponent[k];
                    dst++;
                }
            }
            /* Move constant column to new position */
            memcpy(&state->X[(size_t)K_keep_x * N], &state->X[(size_t)K_x * N],
                   (size_t)N * sizeof(ST_double));

            /* Update state dimensions */
            K_x = K_keep_x;
            K = K_new;
            state->K = K_new;

            /* Reallocate beta and V for new K */
            ctools_aligned_free(state->beta);
            state->beta = (ST_double *)ctools_cacheline_alloc(K_new * sizeof(ST_double));
            if (state->beta == NULL) {
                free(is_collinear);
                cqreg_state_free(state);
                ctools_filtered_data_free(&filtered);
                ctools_error("cqreg", "Memory allocation failed for beta");
                main_debug_close();
                return 920;
            }
            memset(state->beta, 0, K_new * sizeof(ST_double));

            ctools_aligned_free(state->V);
            state->V = (ST_double *)ctools_cacheline_alloc((size_t)K_new * K_new * sizeof(ST_double));
            if (state->V == NULL) {
                free(is_collinear);
                cqreg_state_free(state);
                ctools_filtered_data_free(&filtered);
                ctools_error("cqreg", "Memory allocation failed for V");
                main_debug_close();
                return 920;
            }
            memset(state->V, 0, (size_t)K_new * K_new * sizeof(ST_double));

            main_debug_log("Compacted X: K_x=%d, K=%d\n", K_x, K);
        }
    }

    /* The sample must exceed the effective rank, after redundant columns go.
     * qreg fits such a sample exactly and then cannot compute the VCE
     * (r(498)); fewer than three observations were refused before. */
    if (N <= K) {
        ctools_error("cqreg", "perfect fit; VCE computation failed");
        rc = 498;
        goto cleanup;
    }

    /* ========================================================================
     * Step 4: Run IPM solver
     * ======================================================================== */


    Ys = state->y;
    Xs = state->X;
    if (state->weights != NULL) {
        size_t xs_size;
        if (ctools_safe_alloc_size((size_t)N, (size_t)K, sizeof(ST_double), &xs_size) != 0) {
            ctools_error_alloc("cqreg");
            rc = 920;
            goto cleanup;
        }
        Ys_owned = (ST_double *)ctools_cacheline_alloc((size_t)N * sizeof(ST_double));
        Xs_owned = (ST_double *)ctools_cacheline_alloc(xs_size);
        if (Ys_owned == NULL || Xs_owned == NULL) {
            ctools_error_alloc("cqreg");
            rc = 920;
            goto cleanup;
        }
        double max_weight = 0;
        for (ST_int i = 0; i < N; i++) max_weight = fmax(max_weight, state->weights[i]);
        frexp(max_weight, &weight_exponent);
        sum_w = 0.0;
        /* The last column is the constant, so its weighted values are
         * exactly the scaled weights needed by all the other columns. */
        ST_double *scaled_w = Xs_owned + (size_t)(K - 1) * N;
        for (ST_int i = 0; i < N; i++) {
            double w = scalbn(state->weights[i], -weight_exponent);
            if (w < sqrt(DBL_MIN)) {
                ctools_error("cqreg", "weight range cannot be represented safely");
                rc = 498;
                goto cleanup;
            }
            scaled_w[i] = w;
            Ys_owned[i] = w * state->y[i];
            sum_w += state->weights[i];
        }
        if (!isfinite(sum_w) || SF_is_missing(sum_w)) {
            ctools_error("cqreg", "weight sum cannot be represented; rescale the weights");
            rc = 498;
            goto cleanup;
        }
        #pragma omp parallel for if(K > 2 && (size_t)N * (K - 1) > 200000)
        for (ST_int k = 0; k < K - 1; k++) {
            const ST_double *src = &state->X[(size_t)k * N];
            ST_double *dst = &Xs_owned[(size_t)k * N];
            for (ST_int i = 0; i < N; i++) dst[i] = scaled_w[i] * src[i];
        }
        Ys = Ys_owned;
        Xs = Xs_owned;
    }

    double ipm_start = ctools_timer_seconds();

    /* Configure the solver */
    cqreg_ipm_config_init(&ipm_config);
    ipm_config.maxiter = maxiter;
    ipm_config.tol_gap = tolerance;
    ipm_config.no_preprocess = nopreprocess;
    ipm_config.verbose = verbose;


    main_debug_log("Step 4: Creating IPM state...\n");

    state->ipm = cqreg_ipm_create_lite(N, K, &ipm_config);
    if (state->ipm == NULL) {
        main_debug_log("ERROR: cqreg_ipm_create_lite failed\n");
        ctools_error("cqreg", "Failed to create IPM solver");
        rc = 920;
        goto cleanup;
    }

    main_debug_log("IPM state created. Solving...\n");

    /* Solve quantile regression with the Frisch-Newton interior point method */
    /* Large samples: preprocessing finds the solution on a band of rows; the
     * solver then only crosses over from it on all rows. Anything that does
     * not verify is solved in full, as is everything with nopreprocess(). */
    ST_int ipm_result = 0;
    {
        ST_int pre_iterations = 0;
        const double pre_start = ctools_timer_seconds();
        ST_double *pre_beta = (ST_double *)malloc((size_t)K * sizeof(ST_double));
        if (pre_beta != NULL && !nopreprocess &&
            cqreg_main_fit_preprocessed(Ys, Xs, N, K, quantile, &ipm_config, pre_beta,
                                        state->ipm->r_primal, &pre_iterations) > 0) {
            const double pre_seconds = ctools_timer_seconds() - pre_start;
            cqreg_ipm_config saved_main = state->ipm->config;
            state->ipm->config.start_beta = pre_beta;
            state->ipm->config.start_is_solution = 1;
            ipm_result = cqreg_fn_solve(state->ipm, Ys, Xs, quantile, state->beta);
            state->ipm->config = saved_main;
            if (ipm_result > 0 && state->ipm->converged) {
                state->ipm->iterations = pre_iterations;
                /* reported as the iteration phase in the verbose timing */
                state->ipm->time_iterate = pre_seconds;
                ipm_result = pre_iterations > 0 ? pre_iterations : 1;
            } else {
                ipm_result = 0;
            }
        }
        free(pre_beta);
    }
    if (ipm_result <= 0)
        ipm_result = cqreg_fn_solve(state->ipm, Ys, Xs, quantile, state->beta);

    main_debug_log("Solver returned %d\n", ipm_result);

    state->iterations = state->ipm->iterations;
    state->converged = ipm_result > 0 && state->ipm->converged;

    /* The solver sets the residuals only after convergence */
    if (!state->converged) {
        state->time_ipm = ctools_timer_seconds() - ipm_start;
        if (ctools_cancel_requested()) {
            rc = 1;
            goto cleanup;
        }
        if (state->ipm->no_memory) {
            ctools_error_alloc("cqreg");
            rc = 920;
            goto cleanup;
        }
        ctools_error("cqreg", "IPM solver stopped without convergence after %d iterations; consider increasing maxiter()", state->iterations);
        rc = 430;
        goto cleanup;
    }

    main_debug_log("Getting objective value...\n");
    /* Get objective value */
    state->sum_adev = cqreg_ipm_get_objective(state->ipm, quantile);

    main_debug_log("Getting residuals...\n");
    /* Get residuals */
    cqreg_ipm_get_residuals(state->ipm, state->residuals);

    main_debug_log("IPM phase complete. sum_adev=%.4f\n", state->sum_adev);
    /* The basis as Stata observation numbers (qreg's hidden e(basis)) */
    if (state->ipm->basis_ok && state->ipm->basis != NULL) {
        const perm_idx_t *map = (const perm_idx_t *)state->obs_map;
        ST_int stored = 0;
        for (ST_int j = 0; j < K; j++) {
            ST_int row = state->ipm->basis[j];
            if (row < 0 || row >= N) { stored = 0; break; }
            ST_double obs = map ? (ST_double)map[row] : (ST_double)(row + 1);
            if ((rc = SF_mat_store("__cqreg_basis", 1, j + 1, obs))) goto cleanup;
            stored++;
        }
        if ((rc = store_scalar("__cqreg_basis_n", (ST_double)stored))) goto cleanup;
    }
    /* Before the auxiliary fits reuse the IPM state and its basis */
    const int nonunique = state->ipm->basis_ok
        ? cqreg_optimum_not_unique(Ys, Xs, state->beta, state->residuals, N, K, quantile,
                                   state->ipm->basis) : -1;
    if (nonunique == -2) {
        ctools_error_alloc("cqreg");
        rc = 920;
        goto cleanup;
    }
    rc = store_scalar("__cqreg_nonunique", (ST_double)nonunique);
    if (rc) goto cleanup;
    /* The solver's residuals are those of the scaled rows, w_i r_i */
    if (state->weights != NULL) {
        for (ST_int i = 0; i < N; i++) state->residuals[i] /= scalbn(state->weights[i], -weight_exponent);
    }
    state->time_ipm = ctools_timer_seconds() - ipm_start;

    /* Save IPM sub-timers now, before aux solves can overwrite them */
    double time_ipm_init = state->ipm->time_init;
    double time_ipm_iterate = state->ipm->time_iterate;
    double time_ipm_crossover = state->ipm->time_crossover;


    /* ========================================================================
     * Step 5: Estimate sparsity and compute VCE
     * ======================================================================== */

    main_debug_log("Step 5: Sparsity and VCE estimation...\n");
    double vce_start = ctools_timer_seconds();
    double time_sparsity = 0.0;
    double time_vce_matrix = 0.0;

    main_debug_log("Creating sparsity state...\n");
    /* Create sparsity state */
    state->sparsity_state = cqreg_sparsity_create(N, quantile, state->bw_method);
    if (state->sparsity_state == NULL) {
        main_debug_log("ERROR: cqreg_sparsity_create failed\n");
        ctools_error("cqreg", "Failed to create sparsity estimator");
        rc = 920;
        goto cleanup;
    }
    /* qreg's bandwidth counts the frequency weights: the ado computes the
     * full-sample bandwidth for sum_w then */
    state->sparsity_state->weights = state->weights;
    state->sparsity_state->fweights = (weight_type == 1);
    state->sparsity_state->bw_n = (weight_type == 1) ? sum_w : (ST_double)N;

    main_debug_log("Estimating sparsity/density (method=%d, vce=%d)...\n",
                   state->density_method, state->vce_type);

    /*
     * Estimate sparsity based on density method and VCE type:
     *
     * For IID VCE:
     * - RESIDUAL: Difference quotient of residual percentiles without the LP
     *   basis observations (matches qreg vce(iid, residual))
     * - FITTED: Siddiqui difference quotient at mean(X) (matches qreg default)
     * - KERNEL: kband / mean(K(r/kband)) (matches qreg vce(iid, kernel()))
     *
     * For Robust VCE:
     * - FITTED: Per-observation densities with Powell sandwich
     * - KERNEL: Kernel weights with Powell sandwich
     * (RESIDUAL was rejected above, as in qreg.)
     */
    if (state->density_method == CQREG_DENSITY_FITTED && state->vce_type != CQREG_VCE_IID) {
        /* Fitted method for robust: compute per-observation densities using
         * Stata's approach - difference quotients from QR at τ±h.
         * f_i = (2h) / (Q̂(τ+h|x_i) - Q̂(τ-h|x_i))
         */
        rc = estimate_fitted_per_obs_density(state->obs_density,
                                             Ys, Xs, state->X,
                                             N, K, quantile,
                                             state->bw_method,
                                             state->ipm,
                                             &state->bandwidth,
                                             precomputed_bw,
                                             &state->sparsity);
        /* qreg reports no sparsity for the fitted robust and cluster VCEs */
        if (rc == 0) state->sparsity = SV_missval;
    } else if (state->density_method == CQREG_DENSITY_FITTED) {
        /* Fitted method for IID: use Siddiqui difference quotient method.
         * This fits QR at τ±h and computes sparsity at mean(X).
         * Reuses main IPM state workspace (avoids ~2.8 GB allocation for N=5M).
         * Matches Stata's default vce(iid) "fitted" method exactly.
         */
        rc = estimate_siddiqui_sparsity(Ys, Xs, scalbn(sum_w, -weight_exponent),
                                        N, K, quantile,
                                        state->bw_method,
                                        state->ipm,
                                        precomputed_bw,
                                        &state->sparsity);
        state->bandwidth = (precomputed_bw > 0) ? precomputed_bw : cqreg_compute_bandwidth(N, quantile, state->bw_method);
    } else if (state->density_method == CQREG_DENSITY_KERNEL) {
        /* Kernel method (qreg's VCE_kernel): the bandwidth h is that of all
         * N observations; qreg stops when tau -/+ h leaves (0, 1). */
        ST_double h = (precomputed_bw > 0) ? precomputed_bw : cqreg_compute_bandwidth(N, quantile, state->bw_method);
        state->bandwidth = h;
        if (!(quantile - h > 0.0) || !(quantile + h < 1.0) ||
            SF_is_missing(kfactor) || !(kfactor > 0.0)) {
            cqreg_vce_bandwidth_error();
            rc = 498;
        } else {
            cqreg_snap_zero_residuals(state->residuals, state->y, state->X,
                                      state->beta, N, K);
            state->sparsity_state->kernel = (cqreg_kernel_type)kernel;
            state->sparsity_state->kfactor = kfactor;
            state->sparsity = cqreg_estimate_kernel_sparsity(state->sparsity_state,
                                                             state->residuals,
                                                             state->obs_density);
            state->kbwidth = state->sparsity_state->kbwidth;
            rc = state->sparsity_state->status;
            if (rc == 0 && state->vce_type != CQREG_VCE_IID) {
                /* qreg reports no sparsity for the robust kernel VCE */
                state->sparsity = SV_missval;
            } else if (rc == 0 && !isfinite(state->sparsity)) {
                ctools_error("cqreg", "no residual lies within the kernel bandwidth; "
                             "computation of coefficient standard errors cannot be completed");
                rc = 498;
            }
        }
    } else if (!state->ipm->basis_ok) {
        /* The residual method drops the LP basis observations, which only a
         * crossover to a basic solution identifies */
        ctools_error("cqreg", "denmethod(residual) requires the linear programming "
                     "basis, which the solver did not identify; use denmethod(fitted)");
        rc = 498;
    } else {
        /* Residual method: difference quotient sparsity without the K basis
         * observations (the IPM state has not been reused since the main solve) */
        cqreg_snap_zero_residuals(state->residuals, state->y, state->X,
                                  state->beta, N, K);
        state->sparsity_state->basis = state->ipm->basis;
        state->sparsity_state->n_basis = K;
        state->sparsity_state->full_bandwidth = precomputed_bw;
        state->sparsity = cqreg_estimate_sparsity(state->sparsity_state, state->residuals);
        state->bandwidth = state->sparsity_state->bandwidth;
        rc = state->sparsity_state->status;
    }

    /* Standard errors from a failed density estimate would be arbitrary:
     * stop like qreg (the message has been displayed). */
    if (rc != 0) goto cleanup;

    main_debug_log("Sparsity=%.4f, bandwidth=%.6f\n", state->sparsity, state->bandwidth);

    time_sparsity = ctools_timer_seconds() - vce_start;

    main_debug_log("Computing VCE...\n");
    double vce_matrix_start = ctools_timer_seconds();
    /* Compute VCE */
    ST_int vce_rc = cqreg_compute_vce(state, state->X);
    if (vce_rc != 0) {
        main_debug_log("ERROR: VCE computation failed\n");
        if (vce_rc == 920) {
            ctools_error_alloc("cqreg");
            rc = 920;
        } else {
            ctools_error("cqreg", "VCE computation failed");
            rc = 498;
        }
        goto cleanup;
    }
    main_debug_log("VCE computed\n");
    if ((rc = store_scalar("__cqreg_singular", (ST_double)state->vce_singular))) goto cleanup;
    time_vce_matrix = ctools_timer_seconds() - vce_matrix_start;

    state->time_vce = ctools_timer_seconds() - vce_start;


    /* ========================================================================
     * Step 6: Store results to Stata
     * ======================================================================== */

    /* The covariance in the scaled response units, where the spread of y is
     * near one, for the rank: Stata's invsym() treats tiny diagonal values
     * as zero in absolute terms, so this applies qreg's rule to y at unit
     * spread whatever its units. (Normalizing by the largest entry instead
     * would zero the constant beside a regressor on a very small scale.) */
    for (ST_int k = 0; k < K && rc == 0; k++) {
        for (ST_int j = 0; j < K && rc == 0; j++) {
            rc = ctools_mat_store("__cqreg_Vn", k + 1, j + 1, state->V[(size_t)k * K + j]);
        }
    }
    if (rc) goto cleanup;

    rc = cqreg_restore_units(state, response_shift, response_exponent);
    if (rc == 920) {
        ctools_error_alloc("cqreg");
        goto cleanup;
    }
    if (rc) {
        ctools_error("cqreg", "coefficients or covariance cannot be posted in the original units; rescale the input");
        goto cleanup;
    }
    state->sum_adev = scalbn(state->sum_adev, response_exponent + weight_exponent);
    state->sum_rdev = scalbn(state->sum_rdev, response_exponent);
    state->q_v = scalbn(state->q_v, response_exponent) + response_shift;
    if (!SF_is_missing(state->sparsity))
        state->sparsity = scalbn(state->sparsity, response_exponent);
    if (state->density_method == CQREG_DENSITY_KERNEL)
        state->kbwidth = scalbn(state->kbwidth, response_exponent);

    if (!isfinite(state->sum_adev) || SF_is_missing(state->sum_adev) ||
        !isfinite(state->sum_rdev) || SF_is_missing(state->sum_rdev)) {
        ctools_error("cqreg", "weighted deviation statistics cannot be represented; rescale the input");
        rc = 498;
        goto cleanup;
    }

    main_debug_log("Step 6: Storing results to Stata...\n");
    rc = store_results(state);
    if (rc) goto cleanup;
    /* the rows for the estimability information (cqreg.ado's _ctools_fvpost) */
    rc = ctools_fv_hrows("__cqreg", N, (const perm_idx_t *)state->obs_map);
    if (rc) goto cleanup;
    main_debug_log("Results stored\n");

    state->time_total = ctools_timer_seconds() - time_start;

    /* Store timing scalars for verbose display in Stata */
    SF_scal_save("_cqreg_time_load", state->time_load);
    SF_scal_save("_cqreg_time_ipm", state->time_ipm);
    SF_scal_save("_cqreg_time_ipm_init", time_ipm_init);
    SF_scal_save("_cqreg_time_ipm_iterate", time_ipm_iterate);
    SF_scal_save("_cqreg_time_ipm_crossover", time_ipm_crossover);
    SF_scal_save("_cqreg_time_vce", state->time_vce);
    SF_scal_save("_cqreg_time_sparsity", time_sparsity);
    SF_scal_save("_cqreg_time_vce_matrix", time_vce_matrix);
    SF_scal_save("_cqreg_time_total", state->time_total);
    SF_scal_save("_cqreg_ipm_iterations", (ST_double)state->iterations);
    CTOOLS_SAVE_THREAD_INFO("_cqreg");

    /* ========================================================================
     * Cleanup
     * ======================================================================== */

cleanup:
    ctools_aligned_free(Ys_owned);
    ctools_aligned_free(Xs_owned);
    main_debug_log("Cleanup: freeing state...\n");
    cqreg_state_free(state);
    main_debug_log("State freed\n");
    ctools_filtered_data_free(&filtered);
    main_debug_log("indepvar_idx freed\n");
    free(is_collinear);

    main_debug_log("cqreg_full_regression: EXIT (rc=%d)\n", rc);
    main_debug_close();
    return rc;
}
