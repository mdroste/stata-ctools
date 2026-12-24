/*
    cbsample_impl.c
    High-performance bootstrap sampling with replacement for Stata

    Performance approach:
    - O(n) sampling with replacement from one xoshiro256** stream per stratum,
      drawn serially so that a seed gives one sample in every build
    - Draws taken a block ahead, their cache lines requested together
    - Parallel transfers to and from Stata
    - Cluster-aware bootstrap (resample clusters, include all within)

    Author: ctools project
    License: MIT
*/

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
#include <errno.h>

#ifdef _OPENMP
#include <omp.h>
#endif

/* Resolve output indices in the plugin varlist, including hidden Stata variables. */
#define SD_SAFEMODE
#include "stplugin.h"
#include "ctools_types.h"
#include "ctools_parse.h"
#include "ctools_config.h"
#include "ctools_runtime.h"
#include "ctools_spi.h"
#include "cbsample_impl.h"

#define CBSAMPLE_MODULE "cbsample"

#include "ctools_rng.h"
#include "ctools_group.h"

/* ===========================================================================
   Argument Parsing
   =========================================================================== */

typedef struct {
    size_t n;           /* Number of observations in bootstrap sample (0 = same as original) */
    int verbose;
    uint64_t seed;
} cbsample_config;



/* Parse key=<unsigned decimal integer> as a whole token. Returns 1 when the
 * option is present and valid, 0 when absent, and -1 when malformed: a partial
 * parse (for example "2.30584300921e+18" read as 2) must not be accepted. */


/* The wrapper draws the seed from Stata's RNG as two exact 31-bit halves
 * (a single ~62-bit value loses digits in a Stata macro). Returns 1 when a
 * seed was supplied, 0 when not, -1 when malformed. */




/* ===========================================================================
   idcluster(): bsample's new cluster id, after the ado expanded the draw
   ===========================================================================

   The draw pass wrote, for every sampled observation, its 1-based position
   among the sample sorted by (strata, cluster, observation), its cluster's
   ordinal in that order and its stratum's ordinal. The ado then dropped the
   undrawn observations and expanded the rest, so each copy of an observation
   is one row. Plugin variables: pos cluster stratum idvar keyvar.

   bsample's NewClustID numbers the drawn copies of the clusters 1, 2, ...
   within each stratum (across strata in stratum order when called under
   version 14 or later: option iduniq) and sorts the rows by (strata, id,
   observation). The copies are numbered in cluster order, then copy order,
   unless some stratum draws fewer clusters than it has (option random): then
   bsample orders all copies of each stratum at random, here a uniform
   permutation from the draw's seed. keyvar receives each row's final position
   for the ado's sort. */

static ST_retcode cbsample_idcluster_pass(const char *args)
{
    uint64_t seed = 0;
    if (ctools_parse_seed_option(args, &seed) < 0) {
        ctools_error(CBSAMPLE_MODULE, "invalid seed option");
        return 198;
    }
    const int uniq = ctools_parse_bool_option(args, "iduniq");
    const int random = ctools_parse_bool_option(args, "idrandom");
    if (SF_nvars() < 5) {
        ctools_error(CBSAMPLE_MODULE, "idcluster pass needs five variables");
        return 198;
    }
    const ST_int in1 = SF_in1(), in2 = SF_in2();
    const size_t n = in2 >= in1 ? (size_t)(in2 - in1 + 1) : 0;
    if (n == 0) return 0;

    ST_retcode rc = 0;
    size_t *pos = NULL, *cl = NULL, *st = NULL, *copy = NULL;
    size_t *occ = NULL, *ncopies = NULL, *first = NULL, *last = NULL;
    size_t *cl_stratum = NULL, *offset = NULL, *local_id = NULL;
    size_t *order = NULL, *copy_start = NULL, *st_copies = NULL;
    size_t npos = 0, ncl = 0, nst = 0;

    pos = (size_t *)malloc(n * sizeof(size_t));
    cl = (size_t *)malloc(n * sizeof(size_t));
    st = (size_t *)malloc(n * sizeof(size_t));
    copy = (size_t *)malloc(n * sizeof(size_t));
    if (!pos || !cl || !st || !copy) { rc = 920; goto done; }

    /* Rows are independent: read and check them in parallel. */
    int read_rc = 0;
#pragma omp parallel for schedule(static) num_threads(ctools_get_max_threads()) \
    if (n >= MIN_OBS_PER_THREAD * 2) reduction(max : npos, ncl, nst)
    for (size_t i = 0; i < n; i++) {
        ST_double v[3];
        int bad = 0;
        for (int k = 0; k < 3 && !bad; k++) {
            bad = SF_vdata(k + 1, in1 + (ST_int)i, &v[k]);
            if (!bad && !(v[k] >= 1 && v[k] <= 2147483647.0 && v[k] == floor(v[k]))) bad = 198;
        }
        if (bad) {
#pragma omp atomic write
            read_rc = bad;
            continue;
        }
        pos[i] = (size_t)v[0];
        cl[i] = (size_t)v[1];
        st[i] = (size_t)v[2];
        if (pos[i] > npos) npos = pos[i];
        if (cl[i] > ncl) ncl = cl[i];
        if (st[i] > nst) nst = st[i];
    }
    if (read_rc) { rc = read_rc; goto done; }

    /* Copy number of each row: the j-th row of an observation is in copy j */
    occ = (size_t *)calloc(npos + 1, sizeof(size_t));
    ncopies = (size_t *)calloc(ncl + 1, sizeof(size_t));
    first = (size_t *)malloc((ncl + 1) * sizeof(size_t));
    last = (size_t *)calloc(ncl + 1, sizeof(size_t));
    cl_stratum = (size_t *)calloc(ncl + 1, sizeof(size_t));
    offset = (size_t *)calloc(ncl + 2, sizeof(size_t));
    st_copies = (size_t *)calloc(nst + 2, sizeof(size_t));
    if (!occ || !ncopies || !first || !last || !cl_stratum || !offset || !st_copies) {
        rc = 920;
        goto done;
    }
    for (size_t g = 0; g <= ncl; g++) first[g] = SIZE_MAX;
    for (size_t i = 0; i < n; i++) {
        size_t g = cl[i];
        copy[i] = occ[pos[i]]++;
        if (copy[i] + 1 > ncopies[g]) ncopies[g] = copy[i] + 1;
        if (pos[i] < first[g]) first[g] = pos[i];
        if (pos[i] > last[g]) last[g] = pos[i];
        cl_stratum[g] = st[i];
    }

    /* Copies in (cluster, copy) order: offset[g] is cluster g's first copy.
     * Clusters are numbered in (strata, cluster) order, so each stratum's
     * copies are one contiguous run. */
    size_t ncopy = 0;
    for (size_t g = 1; g <= ncl; g++) {
        offset[g] = ncopy;
        ncopy += ncopies[g];
        if (ncopies[g]) st_copies[cl_stratum[g]] += ncopies[g];
    }
    offset[ncl + 1] = ncopy;

    local_id = (size_t *)malloc((ncopy ? ncopy : 1) * sizeof(size_t));
    order = (size_t *)malloc((ncopy ? ncopy : 1) * sizeof(size_t));
    copy_start = (size_t *)malloc((ncopy ? ncopy : 1) * sizeof(size_t));
    size_t *copy_cluster = (size_t *)malloc((ncopy ? ncopy : 1) * sizeof(size_t));
    if (!local_id || !order || !copy_start || !copy_cluster) {
        free(copy_cluster);
        rc = 920;
        goto done;
    }
    for (size_t g = 1; g <= ncl; g++)
        for (size_t j = 0; j < ncopies[g]; j++) copy_cluster[offset[g] + j] = g;

    /* Number each stratum's copies, in order or at random; order[] lists
     * copies by (stratum, id) and copy_start[] gives each copy's first row. */
    ctools_rng rng;
    ctools_rng_seed(&rng, seed ^ 0x6964636c75737472ULL);
    size_t c0 = 0, row = 0;
    for (size_t h = 1; h <= nst; h++) {
        size_t m = st_copies[h];
        if (!m) continue;
        for (size_t k = 0; k < m; k++) order[c0 + k] = c0 + k;
        if (random) {
            for (size_t k = m - 1; k > 0; k--) {
                size_t r = ctools_rng_uniform(&rng, k + 1);
                size_t t = order[c0 + k];
                order[c0 + k] = order[c0 + r];
                order[c0 + r] = t;
            }
        }
        for (size_t k = 0; k < m; k++) {
            size_t c = order[c0 + k];
            size_t g = copy_cluster[c];
            local_id[c] = (uniq ? c0 : 0) + k + 1;
            copy_start[c] = row;
            row += last[g] - first[g] + 1;
        }
        c0 += m;
    }
    free(copy_cluster);
    if (row != n) { rc = 198; goto done; }

    /* One destination observation per row: store in parallel. */
    int write_rc = 0;
#pragma omp parallel for schedule(static) num_threads(ctools_get_max_threads()) \
    if (n >= MIN_OBS_PER_THREAD * 2)
    for (size_t i = 0; i < n; i++) {
        size_t g = cl[i];
        size_t c = offset[g] + copy[i];
        ST_int obs = in1 + (ST_int)i;
        int bad = SF_vstore(4, obs, (ST_double)local_id[c]);
        if (!bad) bad = SF_vstore(5, obs, (ST_double)(copy_start[c] + (pos[i] - first[g]) + 1));
        if (bad) {
#pragma omp atomic write
            write_rc = bad;
        }
    }
    rc = write_rc;

done:
    free(pos); free(cl); free(st); free(copy);
    free(occ); free(ncopies); free(first); free(last);
    free(cl_stratum); free(offset); free(local_id);
    free(order); free(copy_start); free(st_copies);
    if (rc == 920) ctools_error_alloc(CBSAMPLE_MODULE);
    else if (rc == 198) ctools_error(CBSAMPLE_MODULE, "invalid idcluster pass input");
    return rc;
}

/* ===========================================================================
   expandpass: the copies that expand would append, written by the plugin
   ===========================================================================

   The draw stored each observation's extra copies (its count less one) in
   the last plugin variable, and the ado has dropped the observations
   drawn no times (count -1). expand appends, after the last observation,
   count - 1 copies of each observation in turn. The ado has added those
   observations (they hold missing values), so this pass reads each
   observation with extra copies once and writes it to its run of new
   observations: every variable but the counts, which the ado drops. Only
   observations after rows= are written, so the ado undoes a failed pass
   by dropping them and runs expand instead.

   A copy through the plugin replaces Stata's expand, which copies each
   new observation in a serial pass (17-24 ms for 370,000 copies of 20
   variables, against a parallel load and store). */

static ST_retcode cbsample_expand_pass(const char *args)
{
    uint64_t rows_value = 0;
    const int nv = SF_nvars();
    const size_t nall = SF_nobs() > 0 ? (size_t)SF_nobs() : 0;
    if (ctools_parse_u64_option(args, "rows", &rows_value) != 1 || nv < 2 ||
        rows_value < 1 || rows_value > nall) {
        ctools_error(CBSAMPLE_MODULE, "invalid expansion pass input");
        return 198;
    }
    const size_t rows = (size_t)rows_value;
    /* The ado runs expand instead with a strL variable, which the plugin
     * cannot write; refuse one quietly all the same. */
    for (int v = 1; v <= nv; v++)
        if (SF_var_is_strl(v)) return 459;

    ctools_filtered_data src;
    ctools_filtered_data_init(&src);
    /* The observations with copies: the counts select them as a marker */
    stata_retcode load_rc = ctools_data_load(&src, NULL, 0, 1, rows,
                                             CTOOLS_LOAD_MARKER | CTOOLS_LOAD_NO_SORT_ORDER);
    if (load_rc != STATA_OK) {
        ctools_filtered_data_free(&src);
        return ctools_stata_rc(load_rc);
    }
    const size_t m = src.data.nobs;
    const perm_idx_t *map = src.obs_map;
    ST_retcode rc = 0;
    size_t *copies = (size_t *)malloc((m ? m : 1) * sizeof(size_t));
    if (!copies) { rc = 920; goto done; }

    int read_rc = 0;
    #pragma omp parallel for schedule(static) num_threads(ctools_get_max_threads()) \
        if (m >= MIN_OBS_PER_THREAD * 2)
    for (size_t i = 0; i < m; i++) {
        ST_double c = 0;
        int bad = SF_vdata(nv, map ? (ST_int)map[i] : (ST_int)(i + 1), &c);
        if (!bad && !(c >= 1 && c <= 2147483647.0 && c == floor(c))) bad = 198;
        if (bad) {
            #pragma omp atomic write
            read_rc = bad;
            continue;
        }
        copies[i] = (size_t)c;
    }
    if (read_rc) { rc = read_rc; goto done; }

    size_t total = 0;
    for (size_t i = 0; i < m; i++) total += copies[i];
    if (total != nall - rows || total > (size_t)UINT32_MAX) { rc = 198; goto done; }
    if (total == 0) goto done;

    {
        /* New observation j copies loaded row order[j]: the runs of the
         * loaded rows, in their order. */
        perm_idx_t *order = (perm_idx_t *)malloc(total * sizeof(perm_idx_t));
        stata_variable *vars = (stata_variable *)malloc(src.data.nvars * sizeof(stata_variable));
        if (!order || !vars) {
            free(order);
            free(vars);
            rc = 920;
            goto done;
        }
        for (size_t i = 0, k = 0; i < m; i++)
            for (size_t r = 0; r < copies[i]; r++) order[k++] = (perm_idx_t)i;
        /* A view of the loaded columns as total rows written through order:
         * the store reads row order[j] < m of each column for new row j. */
        memcpy(vars, src.data.vars, src.data.nvars * sizeof(stata_variable));
        for (size_t j = 0; j < src.data.nvars; j++) vars[j].nobs = total;
        stata_data view = src.data;
        view.vars = vars;
        view.nobs = total;
        view.sort_order = order;
        stata_retcode store_rc = ctools_data_store_sorted(&view, rows + 1);
        free(vars);
        free(order);
        if (store_rc != STATA_OK) rc = ctools_stata_rc(store_rc);
    }

done:
    free(copies);
    ctools_filtered_data_free(&src);
    if (rc == 920) ctools_error_alloc(CBSAMPLE_MODULE);
    return rc;
}

/* ===========================================================================
   Storing the draw counts
   =========================================================================== */

/* One destination observation per row: store in parallel. With fill_all,
 * every observation of the dataset is written and those outside the sample
 * get a count of zero, so the ado creates the variable without filling it.
 * With copies, each count is stored less one (-1 for an observation not
 * drawn), the form the expansion pass reads. Returns a Stata return code. */
static ST_retcode cbsample_store_counts(int idx, const double *w, size_t nobs,
                                        const perm_idx_t *obs_map, ST_int obs_start,
                                        int fill_all, int copies)
{
    const double shift = copies ? 1.0 : 0.0;
    const double *src = w;
    double *full = NULL;
    size_t n = nobs;
    if (fill_all && !(obs_map == NULL && obs_start == 1 && nobs == (size_t)SF_nobs())) {
        n = (size_t)SF_nobs();
        full = (double *)calloc(n ? n : 1, sizeof(double));
        if (!full) return 920;
        for (size_t i = 0; i < nobs; i++) {
            size_t obs = obs_map ? (size_t)obs_map[i] : (size_t)obs_start + i;
            if (obs < 1 || obs > n) { free(full); return 198; }
            full[obs - 1] = w[i];
        }
        src = full;
    }
    int store_rc = 0;
#pragma omp parallel for schedule(static) num_threads(ctools_get_max_threads()) \
    if (n >= MIN_OBS_PER_THREAD * 2)
    for (size_t i = 0; i < n; i++) {
        ST_int obs = full ? (ST_int)(i + 1) : obs_map ? (ST_int)obs_map[i] : (obs_start + (ST_int)i);
        int bad = SF_vstore(idx, obs, src[i] - shift);
        if (bad) {
#pragma omp atomic write
            store_rc = bad;
        }
    }
    free(full);
    return store_rc;
}

/* ===========================================================================
   Drawing observations
   =========================================================================== */

#define CBSAMPLE_BLOCK 64

/* target_n draws with replacement from positions start .. start + count - 1
 * of the rows (in order[] when there are strata), counted in weights[]: the
 * stream and the counts of ctools_rng_uniform() one draw at a time. A block of
 * rows is drawn first and its cache lines requested together, so counting a
 * large stratum does not wait on one miss after another. */
static void cbsample_draw_rows(ctools_rng *rng, double *weights, const perm_idx_t *order,
                               size_t start, size_t count, size_t target_n)
{
    if (!count) return;
    const uint64_t threshold = ctools_rng_threshold(count);
    size_t rows[CBSAMPLE_BLOCK];
    for (size_t drawn = 0; drawn < target_n;) {
        const size_t m = target_n - drawn < CBSAMPLE_BLOCK ? target_n - drawn : CBSAMPLE_BLOCK;
        for (size_t j = 0; j < m; j++) {
            rows[j] = start + ctools_rng_uniform_from(rng, count, threshold);
            if (order) CTOOLS_PREFETCH(&order[rows[j]]);
        }
        if (order)
            for (size_t j = 0; j < m; j++) rows[j] = order[rows[j]];
        for (size_t j = 0; j < m; j++) CTOOLS_PREFETCH_W(&weights[rows[j]]);
        for (size_t j = 0; j < m; j++) weights[rows[j]] += 1.0;
        drawn += m;
    }
}

/* ===========================================================================
   Main Entry Point
   =========================================================================== */

ST_retcode cbsample_main(const char *args) {
    double t_start, t_load, t_sort_cluster, t_sample, t_store;
    double t_post = 0.0;  /* end of the store, for verbose */
    int *cluster_indices = NULL;
    int *strata_indices = NULL;
    int *combined_indices = NULL;
    int *sort_vars = NULL;
    double *freq_weights = NULL;
    ctools_group_range *clusters = NULL;
    ctools_group_range *strata = NULL;
    const perm_idx_t *sort_perm = NULL;  /* (strata, cluster) order; by_filtered owns it */
    ctools_filtered_data by_filtered;
    perm_idx_t *obs_map = NULL;
    perm_idx_t *if_map = NULL;  /* obs_map when built here by SF_ifobs */
    ST_int obs_start = 0;  /* For null obs_map: first observation number */
    stata_retcode rc = STATA_OK;
    ctools_rng *thread_rngs = NULL;

    ctools_filtered_data_init(&by_filtered);
    t_start = ctools_timer_seconds();
    t_sort_cluster = 0.0;

    if (!args || strlen(args) == 0) {
        ctools_error(CBSAMPLE_MODULE, "no arguments specified");
        return 198;
    }
    if (ctools_parse_bool_option(args, "idpass")) return cbsample_idcluster_pass(args);
    if (ctools_parse_bool_option(args, "expandpass")) return cbsample_expand_pass(args);

    /* Parse options */
    cbsample_config config;
    uint64_t n_val = 0;
    int n_rc = ctools_parse_u64_option(args, "n", &n_val);
    config.n = (size_t)n_val;
    config.verbose = ctools_parse_bool_option(args, "verbose");
    config.seed = 0;
    int seed_rc = ctools_parse_seed_option(args, &config.seed);
    if (n_rc < 0 || seed_rc < 0 || n_val > SIZE_MAX) {
        ctools_error(CBSAMPLE_MODULE, "invalid n= or seed option");
        return 198;
    }
    int skip_if = ctools_parse_bool_option(args, "skipif");
    /* touse: the last plugin variable is the sample marker, in place of the
     * if condition; the shared loader reads it in parallel. */
    const int selection = skip_if ? CTOOLS_LOAD_SKIP_IF
                        : ctools_parse_bool_option(args, "touse") ? CTOOLS_LOAD_MARKER
                                                                  : CTOOLS_LOAD_CHECK_IF;

    /* Parse: freq_idx ncluster nstrata cluster_indices... strata_indices... */
    const char *p = args;
    while (*p == ' ' || *p == '\t') p++;

    int freq_idx;
    if (ctools_parse_next_int(&p, &freq_idx) || freq_idx < 1) {
        ctools_error(CBSAMPLE_MODULE, "invalid freq_idx");
        return 198;
    }

    while (*p == ' ' || *p == '\t') p++;
    int ncluster_value;
    if (ctools_parse_next_int(&p, &ncluster_value) || ncluster_value < 0 ||
        ncluster_value > SF_nvars()) {
        ctools_error(CBSAMPLE_MODULE, "invalid ncluster");
        return 198;
    }
    size_t ncluster = (size_t)ncluster_value;

    while (*p == ' ' || *p == '\t') p++;
    int nstrata_value;
    if (ctools_parse_next_int(&p, &nstrata_value) || nstrata_value < 0 ||
        nstrata_value > SF_nvars()) {
        ctools_error(CBSAMPLE_MODULE, "invalid nstrata");
        return 198;
    }
    size_t nstrata = (size_t)nstrata_value;

    /* sizeidx: a variable holding each stratum's resample size (sizes that
     * differ across strata). posidx/clidx/stidx: idcluster() outputs, each
     * sampled observation's sorted position, cluster and stratum ordinals. */
    int size_idx = 0, pos_idx = 0, clid_idx = 0, stid_idx = 0;
    if (ctools_parse_int_option(args, "sizeidx", &size_idx) < 0 ||
        ctools_parse_int_option(args, "posidx", &pos_idx) < 0 ||
        ctools_parse_int_option(args, "clidx", &clid_idx) < 0 ||
        ctools_parse_int_option(args, "stidx", &stid_idx) < 0 ||
        size_idx < 0 || size_idx > SF_nvars() || (size_idx && nstrata == 0) ||
        pos_idx < 0 || pos_idx > SF_nvars() || clid_idx < 0 || clid_idx > SF_nvars() ||
        stid_idx < 0 || stid_idx > SF_nvars() ||
        (pos_idx || clid_idx || stid_idx) != (pos_idx && clid_idx && stid_idx) ||
        (pos_idx && ncluster == 0)) {
        ctools_error(CBSAMPLE_MODULE, "invalid sizeidx= or idcluster options");
        return 198;
    }
    /* weight(): the user's variable, for counts stored there directly */
    int direct_idx = 0;
    const double direct_max = ctools_parse_double_option(args, "directmax", -1.0);
    if (ctools_parse_int_option(args, "directidx", &direct_idx) < 0 || direct_idx < 0 ||
        direct_idx > SF_nvars() || (direct_idx && ctools_parse_bool_option(args, "copies"))) {
        ctools_error(CBSAMPLE_MODULE, "invalid directidx= option");
        return 198;
    }
    const int want_ids = pos_idx > 0;
    const int iduniq = ctools_parse_bool_option(args, "iduniq");

    if (ncluster > 0) {
        cluster_indices = (int *)malloc(ncluster * sizeof(int));
        if (!cluster_indices) {
            ctools_error_alloc(CBSAMPLE_MODULE);
            return 920;
        }
        if (ctools_parse_int_array(cluster_indices, ncluster, &p) != 0) {
            free(cluster_indices);
            ctools_error(CBSAMPLE_MODULE, "failed to parse cluster indices");
            return 198;
        }
    }

    if (nstrata > 0) {
        strata_indices = (int *)malloc(nstrata * sizeof(int));
        if (!strata_indices) {
            if (cluster_indices) free(cluster_indices);
            ctools_error_alloc(CBSAMPLE_MODULE);
            return 920;
        }
        if (ctools_parse_int_array(strata_indices, nstrata, &p) != 0) {
            if (cluster_indices) free(cluster_indices);
            free(strata_indices);
            ctools_error(CBSAMPLE_MODULE, "failed to parse strata indices");
            return 198;
        }
    }

    if (seed_rc == 0) {
        config.seed = (uint64_t)time(NULL) ^ ((uint64_t)clock() << 32);
    }

    /* === Load Phase using ctools_data_load === */
    double load_start = ctools_timer_seconds();

    size_t total_by = nstrata + ncluster;
    size_t nclusters = 1;
    size_t nstrata_groups = 1;
    size_t nobs;

    if (total_by > 0) {
        /* Build combined indices array: strata first, then cluster, then the
         * per-stratum resample size (loaded and permuted, not sorted on) */
        combined_indices = (int *)malloc((total_by + 1) * sizeof(int));
        if (!combined_indices) {
            if (cluster_indices) free(cluster_indices);
            if (strata_indices) free(strata_indices);
            ctools_error_alloc(CBSAMPLE_MODULE);
            return 920;
        }

        for (size_t s = 0; s < nstrata; s++) {
            combined_indices[s] = strata_indices[s];
        }
        for (size_t c = 0; c < ncluster; c++) {
            combined_indices[nstrata + c] = cluster_indices[c];
        }
        if (size_idx) combined_indices[total_by] = size_idx;

        /* Load data using filtered loading */
        rc = ctools_data_load(&by_filtered, combined_indices, total_by + (size_idx ? 1 : 0),
                              0, 0, selection);
        if (rc != STATA_OK) {
            ctools_filtered_data_free(&by_filtered);
            free(combined_indices);
            if (cluster_indices) free(cluster_indices);
            if (strata_indices) free(strata_indices);
            ctools_error(CBSAMPLE_MODULE, "failed to load data");
            return ctools_stata_rc(rc);
        }
        nobs = by_filtered.data.nobs;
        obs_map = by_filtered.obs_map;
    } else {
        /* No strata/cluster */
        ST_int in1 = SF_in1();
        ST_int in2 = SF_in2();

        if (skip_if) {
            /* No if/in and no by-variables: skip data load entirely */
            nobs = (size_t)(in2 - in1 + 1);
            obs_map = NULL;
            obs_start = in1;
        } else if (selection == CTOOLS_LOAD_MARKER) {
            /* The sample marker, loaded as the only column, selects the rows */
            int marker = SF_nvars();
            rc = ctools_data_load(&by_filtered, &marker, 1, 0, 0,
                                  CTOOLS_LOAD_MARKER | CTOOLS_LOAD_NO_SORT_ORDER);
            if (rc != STATA_OK) {
                ctools_filtered_data_free(&by_filtered);
                if (cluster_indices) free(cluster_indices);
                if (strata_indices) free(strata_indices);
                ctools_error(CBSAMPLE_MODULE, "failed to load data");
                return ctools_stata_rc(rc);
            }
            nobs = by_filtered.data.nobs;
            obs_map = by_filtered.obs_map;
        } else {
            /* Has if/in: must check SF_ifobs */
            nobs = 0;
            for (ST_int obs = in1; obs <= in2; obs++) {
                if (SF_ifobs(obs)) nobs++;
            }

            if (nobs == 0) {
                if (cluster_indices) free(cluster_indices);
                if (strata_indices) free(strata_indices);
                ctools_error(CBSAMPLE_MODULE, "no observations");
                return 2000;
            }

            obs_map = if_map = (perm_idx_t *)malloc(nobs * sizeof(perm_idx_t));
            if (!obs_map) {
                if (cluster_indices) free(cluster_indices);
                if (strata_indices) free(strata_indices);
                ctools_error_alloc(CBSAMPLE_MODULE);
                return 920;
            }

            size_t idx = 0;
            for (ST_int obs = in1; obs <= in2; obs++) {
                if (SF_ifobs(obs)) {
                    obs_map[idx++] = (perm_idx_t)obs;
                }
            }
        }
    }

    if (nobs == 0) {
        ctools_filtered_data_free(&by_filtered);
        free(if_map);
        if (combined_indices) free(combined_indices);
        if (cluster_indices) free(cluster_indices);
        if (strata_indices) free(strata_indices);
        ctools_error(CBSAMPLE_MODULE, "no observations");
        return 2000;
    }

    /* n=0 means draw each stratum's original number of sampling units. */

    freq_weights = (double *)calloc(nobs, sizeof(double));
    if (!freq_weights) {
        ctools_filtered_data_free(&by_filtered);
        free(if_map);
        if (combined_indices) free(combined_indices);
        if (cluster_indices) free(cluster_indices);
        if (strata_indices) free(strata_indices);
        ctools_error_alloc(CBSAMPLE_MODULE);
        return 920;
    }

    t_load = ctools_timer_seconds() - load_start;

    /* === Sort and Detect Groups Phase using ctools_sort_dispatch === */
    double sort_start = ctools_timer_seconds();

    /* Allocate groups */
    clusters = (ctools_group_range *)malloc((nobs + 1) * sizeof(ctools_group_range));
    strata = (ctools_group_range *)malloc((nobs + 1) * sizeof(ctools_group_range));
    if (!clusters || !strata) {
        if (clusters) free(clusters);
        if (strata) free(strata);
        ctools_filtered_data_free(&by_filtered);
        free(if_map);
        free(combined_indices);
        free(freq_weights);
        if (cluster_indices) free(cluster_indices);
        if (strata_indices) free(strata_indices);
        ctools_error_alloc(CBSAMPLE_MODULE);
        return 920;
    }

    if (total_by > 0) {
        /* Build sort_vars array (1-based indices into loaded data) */
        sort_vars = (int *)malloc(total_by * sizeof(int));
        if (!sort_vars) {
            free(clusters);
            free(strata);
            ctools_filtered_data_free(&by_filtered);
            free(combined_indices);
            free(freq_weights);
            if (cluster_indices) free(cluster_indices);
            if (strata_indices) free(strata_indices);
            ctools_error_alloc(CBSAMPLE_MODULE);
            return 920;
        }
        for (size_t i = 0; i < total_by; i++) {
            sort_vars[i] = (int)(i + 1);  /* 1-based */
        }

        /* Sort using counting sort for integer group variables (optimal for ties),
           fall back to LSD radix if data isn't suitable for counting sort */
        rc = ctools_sort_dispatch(&by_filtered.data, sort_vars, total_by, SORT_ALG_COUNTING);
        if (rc != STATA_OK) {
            free(sort_vars);
            free(clusters);
            free(strata);
            ctools_filtered_data_free(&by_filtered);
            free(combined_indices);
            free(freq_weights);
            if (cluster_indices) free(cluster_indices);
            if (strata_indices) free(strata_indices);
            ctools_error(CBSAMPLE_MODULE, "sort failed");
            return ctools_stata_rc(rc);
        }

        /* Groups are read through the sort order; the columns stay put. */
        sort_perm = by_filtered.data.sort_order;

        free(sort_vars);
    }

    /* Detect strata groups (using first nstrata variables) */
    if (nstrata > 0) {
        /* Create a temporary view with just strata vars for group detection */
        stata_data strata_view;
        strata_view.nobs = by_filtered.data.nobs;
        strata_view.nvars = nstrata;
        strata_view.vars = by_filtered.data.vars;  /* First nstrata vars are strata */
        strata_view.sort_order = NULL;
        ctools_group_ranges(&strata_view, sort_perm, NULL, nstrata, strata, &nstrata_groups);
    } else {
        strata[0].start = 0;
        strata[0].count = nobs;
        nstrata_groups = 1;
    }

    /* Detect clusters (using cluster variables at offset nstrata) */
    if (ncluster > 0) {
        /* Create a temporary view with just cluster vars */
        stata_data cluster_view;
        cluster_view.nobs = by_filtered.data.nobs;
        cluster_view.nvars = total_by;
        cluster_view.vars = by_filtered.data.vars;  /* Include stratum boundaries. */
        cluster_view.sort_order = NULL;
        ctools_group_ranges(&cluster_view, sort_perm, NULL, total_by, clusters, &nclusters);
    } else {
        /* No clustering: each observation is its own sampling unit, which
         * the draw handles without a list of clusters. */
        nclusters = nobs;
    }

    t_sort_cluster = ctools_timer_seconds() - sort_start;

    /* === Bootstrap Sample Phase === */
    double sample_start = ctools_timer_seconds();

    /* Allocate thread-local RNGs */
    /* Strata are processed serially for reproducible draws. */
    thread_rngs = (ctools_rng *)malloc(sizeof(ctools_rng));
    if (!thread_rngs) {
        free(clusters);
        free(strata);
        ctools_filtered_data_free(&by_filtered);
        free(if_map);
        free(combined_indices);
        free(freq_weights);
        if (cluster_indices) free(cluster_indices);
        if (strata_indices) free(strata_indices);
        ctools_error_alloc(CBSAMPLE_MODULE);
        return 920;
    }

    /* Per-stratum resample sizes, by row (constant within strata) */
    const double *sizes = size_idx ? by_filtered.data.vars[total_by].data.dbl : NULL;
    /* idcluster(): bsample's largest cluster id stored before its final ids
     * (the variable's storage type follows it) and whether ids are random */
    size_t id_max = 0, id_total = 0;
    int id_random = 0;

    /* Process each stratum - use stratum-based seeding for reproducibility */
    if (ncluster > 0) {
        /* Cluster bootstrap: resample clusters with replacement within each stratum */
        /* For each stratum, identify which clusters are in it and sample from those */

        /* Strata and clusters are runs of the rows sorted by (strata,
         * cluster), both in row order, and cluster runs also break at every
         * stratum boundary, so each stratum owns a contiguous run of
         * clusters: one cursor walks them once across all strata. */
        size_t cl_cursor = 0;
        /* bsample refuses a stratum (or a sample) with a single cluster
         * before drawing anything: its resamples would all be the same. */
        for (size_t st = 0; st < nstrata_groups; st++) {
            size_t st_start = strata[st].start;
            size_t st_end = st_start + strata[st].count;
            while (cl_cursor < nclusters && clusters[cl_cursor].start < st_start) cl_cursor++;
            size_t first_cluster = cl_cursor;
            while (cl_cursor < nclusters && clusters[cl_cursor].start < st_end) cl_cursor++;
            if (cl_cursor - first_cluster == 1) { rc = 460; goto cleanup; }
        }
        cl_cursor = 0;
        for (size_t st = 0; st < nstrata_groups; st++) {
            size_t st_start = strata[st].start;
            size_t st_end = st_start + strata[st].count;

            /* Find clusters within this stratum */
            while (cl_cursor < nclusters && clusters[cl_cursor].start < st_start) cl_cursor++;
            size_t first_cluster = cl_cursor;
            while (cl_cursor < nclusters && clusters[cl_cursor].start < st_end) cl_cursor++;
            size_t last_cluster = cl_cursor;

            size_t n_clusters_in_stratum = last_cluster - first_cluster;
            if (n_clusters_in_stratum == 0) continue;

            size_t target_n = config.n ? config.n : n_clusters_in_stratum;
            if (sizes) {
                const double size = sizes[sort_perm[st_start]];
                if (!(size >= 1 && size <= (double)SIZE_MAX)) { rc = 198; goto cleanup; }
                target_n = (size_t)size;
            }
            if (target_n > n_clusters_in_stratum) { rc = 498; goto cleanup; }
            if (n_clusters_in_stratum > id_max) id_max = n_clusters_in_stratum;
            id_total += target_n;
            if (target_n != n_clusters_in_stratum) id_random = 1;

            /* Seed RNG based on stratum index for reproducibility */
            ctools_rng_seed(&thread_rngs[0], config.seed + (uint64_t)st * 0x9e3779b97f4a7c15ULL);
            ctools_rng *rng = &thread_rngs[0];

            /* Explicit n counts clusters within each stratum. */
            for (size_t draw = 0; draw < target_n; draw++) {
                size_t cluster_idx = first_cluster + ctools_rng_uniform(rng, n_clusters_in_stratum);
                size_t cl_start = clusters[cluster_idx].start;
                size_t cl_count = clusters[cluster_idx].count;

                /* Increment frequency weight for all obs in this cluster */
                for (size_t j = 0; j < cl_count; j++) {
                    size_t obs_idx = sort_perm ? sort_perm[cl_start + j] : (cl_start + j);
                    freq_weights[obs_idx] += 1.0;
                }
            }
        }
    } else {
        /* No clustering: simple bootstrap of observations */
        /* For reproducibility, use sequential processing with stratum-based seeding */
        for (size_t st = 0; st < nstrata_groups; st++) {
            size_t st_start = strata[st].start;
            size_t st_count = strata[st].count;

            size_t target_n = config.n ? config.n : st_count;
            if (sizes) {
                const double size = sizes[sort_perm[st_start]];
                if (!(size >= 1 && size <= (double)SIZE_MAX)) { rc = 198; goto cleanup; }
                target_n = (size_t)size;
            }
            if (target_n > st_count) { rc = 498; goto cleanup; }

            /* Seed RNG based on stratum index for reproducibility */
            ctools_rng_seed(&thread_rngs[0], config.seed + (uint64_t)st * 0x9e3779b97f4a7c15ULL);
            ctools_rng *rng = &thread_rngs[0];

            cbsample_draw_rows(rng, freq_weights, sort_perm, st_start, st_count, target_n);
        }
    }

    t_sample = ctools_timer_seconds() - sample_start;

    /* === Store Phase using obs_map === */
    double store_start = ctools_timer_seconds();

    /* Write frequency weights to Stata using obs_map (or arithmetic if NULL) */
    const int copies_form = ctools_parse_bool_option(args, "copies");
    /* weight(): directidx= is the user's variable and directmax= the
     * largest count its storage type holds exactly, without the promotion
     * replace would make. When every count fits, they go straight there
     * and the ado skips its replace (_cbsample_direct, saved before the store:
     * the ado marks the data changed also when the store fails or stops). */
    int out_idx = freq_idx;
    if (direct_idx && !SF_var_is_string(direct_idx)) {
        double max_count = 0.0;
        for (size_t i = 0; i < nobs; i++)
            if (freq_weights[i] > max_count) max_count = freq_weights[i];
        if (max_count <= direct_max) out_idx = direct_idx;
    }
    if (direct_idx &&
        (rc = SF_scal_save("_cbsample_direct", (double)(out_idx == direct_idx)))) goto cleanup;
    int store_rc = cbsample_store_counts(out_idx, freq_weights, nobs, obs_map, obs_start,
                                         ctools_parse_bool_option(args, "fillall"), copies_form);
    if (store_rc) { rc = store_rc; goto cleanup; }
    /* copies: whether the expansion pass can write every variable (none is
     * a strL); the ado runs expand otherwise */
    if (copies_form) {
        int any_strl = 0;
        for (int v = 1; v <= SF_nvars() && !any_strl; v++) any_strl = SF_var_is_strl(v);
        if ((rc = SF_scal_save("_cbsample_strl", (double)any_strl))) goto cleanup;
    }

    /* idcluster(): each sampled observation's position in (strata, cluster,
     * observation) order and its cluster and stratum ordinals */
    if (want_ids) {
        /* Strata and clusters are runs of the sorted rows: note each
         * cluster's stratum, then store the clusters' rows in parallel. */
        size_t *cluster_stratum = (size_t *)malloc((nclusters ? nclusters : 1) * sizeof(size_t));
        if (!cluster_stratum) {
            ctools_error_alloc(CBSAMPLE_MODULE);
            rc = 920;
            goto cleanup;
        }
        size_t listed = 0;
        for (size_t st = 0; st < nstrata_groups; st++) {
            size_t st_end = strata[st].start + strata[st].count;
            for (; listed < nclusters && clusters[listed].start < st_end; listed++)
                cluster_stratum[listed] = st;
        }
        int id_rc = 0;
#pragma omp parallel for schedule(guided) num_threads(ctools_get_max_threads()) \
    if (nobs >= MIN_OBS_PER_THREAD * 2)
        for (size_t c = 0; c < listed; c++) {
            for (size_t j = 0; j < clusters[c].count; j++) {
                size_t sorted = clusters[c].start + j;
                size_t obs_idx = sort_perm ? sort_perm[sorted] : sorted;
                ST_int obs = obs_map ? (ST_int)obs_map[obs_idx] : (obs_start + (ST_int)obs_idx);
                int bad = SF_vstore(pos_idx, obs, (double)(sorted + 1));
                if (!bad) bad = SF_vstore(clid_idx, obs, (double)(c + 1));
                if (!bad) bad = SF_vstore(stid_idx, obs, (double)(cluster_stratum[c] + 1));
                if (bad) {
#pragma omp atomic write
                    id_rc = bad;
                }
            }
        }
        free(cluster_stratum);
        if (id_rc) { rc = id_rc; goto cleanup; }
        if (iduniq && id_total > id_max) id_max = id_total;
        if ((rc = SF_scal_save("_cbsample_idmax", (double)id_max))) goto cleanup;
        if ((rc = SF_scal_save("_cbsample_idrandom", (double)id_random))) goto cleanup;
    }

    t_store = ctools_timer_seconds() - store_start;
    t_post = ctools_timer_seconds();

    /* Count statistics */
    size_t n_selected = 0;
    double total_weight = 0.0;
    for (size_t i = 0; i < nobs; i++) {
        if (freq_weights[i] > 0) n_selected++;
        total_weight += freq_weights[i];
    }

cleanup:
    /* No Stata output is written until all strata have valid draw counts. */
    free(thread_rngs);
    free(clusters);
    free(strata);
    ctools_filtered_data_free(&by_filtered);
    free(if_map);
    free(combined_indices);
    free(freq_weights);
    if (cluster_indices) free(cluster_indices);
    if (strata_indices) free(strata_indices);

    if (rc) {
        if (rc == 498) SF_error("cbsample: resample size exceeds sampling units in a stratum\n");
        if (rc == 460) SF_error("singleton cluster detected\n");
        if (rc == 198) SF_error("cbsample: invalid resample size\n");
        return rc;
    }

    /* Store timing scalars */
    double total = ctools_timer_seconds() - t_start;
    if ((rc = SF_scal_save("_cbsample_time_load", t_load))) return rc;
    if ((rc = SF_scal_save("_cbsample_time_sort", t_sort_cluster))) return rc;
    if ((rc = SF_scal_save("_cbsample_time_sample", t_sample))) return rc;
    if ((rc = SF_scal_save("_cbsample_time_store", t_store))) return rc;
    if ((rc = SF_scal_save("_cbsample_time_total", total))) return rc;
    if ((rc = SF_scal_save("_cbsample_nobs", (double)nobs))) return rc;
    if ((rc = SF_scal_save("_cbsample_n_selected", (double)n_selected))) return rc;
    if ((rc = SF_scal_save("_cbsample_total_weight", total_weight))) return rc;
    if ((rc = SF_scal_save("_cbsample_nclusters", (double)nclusters))) return rc;
    if ((rc = SF_scal_save("_cbsample_nstrata", (double)nstrata_groups))) return rc;

    /* Draws are serial in every build to preserve the seeded sequence. */
    if ((rc = SF_scal_save("_cbsample_threads", 1.0))) return rc;

    /* verbose: the phases the stored times leave out and the thread
     * settings, for the ado's timing breakdown (which drops them) */
    if (config.verbose) {
        if ((rc = SF_scal_save("_cbsample_time_parse", load_start - t_start))) return rc;
        if ((rc = SF_scal_save("_cbsample_time_cleanup", t_start + total - t_post))) return rc;
        CTOOLS_SAVE_THREAD_INFO("_cbsample");
    }

    return 0;
}
