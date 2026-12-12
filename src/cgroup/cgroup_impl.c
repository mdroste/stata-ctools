/*
    cgroup_impl.c
    Group identifiers in C, replacing egen group() in the ado files.

    Rank repeated tuples or sort the rows, numbering in egen group() order.
    Observations with any missing key stay missing.
*/
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#include "stplugin.h"
#include "ctools_types.h"
#include "ctools_config.h"
#include "ctools_runtime.h"
#include "ctools_parse.h"
#include "ctools_group.h"
#include "ctools_hash.h"
#include "ctools_rng.h"
#include "cgroup_impl.h"

/* egen group(..., label) defines at most this many label values. */
#define CGROUP_MAX_LABELS 65536

static int cgroup_key_missing(const stata_data *data, size_t nkeys, size_t row)
{
    for (size_t k = 0; k < nkeys; k++) {
        const stata_variable *v = &data->vars[k];
        if (v->type == STATA_TYPE_DOUBLE) {
            if (SF_is_missing(v->data.dbl[row])) return 1;
        } else if (!v->data.str[row] || v->data.str[row][0] == '\0') {
            return 1;
        }
    }
    return 0;
}

static int cgroup_same_keys(const stata_data *data, size_t nkeys, size_t a, size_t b)
{
    for (size_t k = 0; k < nkeys; k++) {
        const stata_variable *v = &data->vars[k];
        if (v->type == STATA_TYPE_DOUBLE) {
            if (v->data.dbl[a] != v->data.dbl[b]) return 0;
        } else if (strcmp(v->data.str[a], v->data.str[b]) != 0) {
            return 0;
        }
    }
    return 1;
}

#ifdef _OPENMP
/* A unique string ID would fill a table in every partition before
 * falling back to sorting. Look for a repeat first, sampling one row
 * per stratum to avoid aliasing periodic IDs. The sample only selects
 * the algorithm. Both algorithms compare all keys exactly. */
static int cgroup_repeated_strings(const stata_data *data)
{
    enum { slots = 1024 };
    const char *seen[slots] = {0};
    const size_t step = data->nobs / slots;
    uint64_t state = 0;
    for (size_t i = 0; i < slots && step; i++) {
        size_t row = i * step + ctools_rng_splitmix64(&state) % step;
        const char *s = data->vars[0].data.str[row];
        if (!s || !*s) continue;
        size_t slot = ctools_str_hash_compute(s) % slots;
        if (seen[slot] && strcmp(seen[slot], s) == 0) return 1;
        seen[slot] = s;
    }
    return 0;
}

/* The parallel tuple tables include missing keys. Check just the earliest
 * row of each distinct tuple and reuse first[] to translate the zero-based
 * ranks to consecutive positive IDs, reserving zero for excluded rows.
 * A NULL ids result asks the caller to sort high-cardinality data. */
static stata_retcode cgroup_rank(const stata_data *data, size_t nkeys, int out,
                                uint32_t **ids, size_t *groups)
{
    perm_idx_t *first = NULL;
    size_t levels = 0;
    const int threads = ctools_get_max_threads();
    stata_retcode rc = ctools_group_try_rank(data, nkeys, threads, ids, &first, &levels);
    if (rc != STATA_OK || !*ids) return rc;

    size_t valid = 0;
    for (size_t g = 0; g < levels; g++)
        first[g] = cgroup_key_missing(data, nkeys, first[g]) ? 0 : (perm_idx_t)++valid;
    *groups = valid;
    if (out) {
        uint32_t *rank = *ids;
        #pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
        for (size_t i = 0; i < data->nobs; i++)
            rank[i] = first[rank[i]];
    }
    free(first);
    return STATA_OK;
}
#endif

ST_retcode cgroup_main(const char *args)
{
    int nkeys = 0;
    if (!args || ctools_parse_int_option(args, "nkeys", &nkeys) != CTOOLS_PARSE_OK || nkeys < 1) {
        SF_error("group: invalid arguments\n");
        return 198;
    }
    const int out = ctools_parse_bool_option(args, "out");
    const int want_reps = ctools_parse_bool_option(args, "reps");
    /* Without an if condition (skipif), or with a sample marker after the
     * other variables in its place (touse), rows are selected without one
     * SF_ifobs() call per observation. */
    const int touse = ctools_parse_bool_option(args, "touse");
    int load_flags = ctools_parse_bool_option(args, "skipif") ? CTOOLS_LOAD_SKIP_IF
                   : touse ? CTOOLS_LOAD_MARKER : CTOOLS_LOAD_CHECK_IF;
#ifdef _OPENMP
    load_flags |= CTOOLS_LOAD_NO_SORT_ORDER;
#endif
    const ST_int dest = (ST_int)nkeys + 1;
    if (SF_nvars() != nkeys + (out ? 1 : 0) + (touse ? 1 : 0) || (out && SF_var_is_string(dest))) {
        SF_error("group: expected the key variables and a numeric destination\n");
        return 198;
    }

    int *key_vars = (int *)malloc((size_t)nkeys * sizeof(int));
    if (!key_vars) return 920;
    for (int k = 0; k < nkeys; k++) key_vars[k] = k + 1;

    ctools_filtered_data fd;
    ctools_filtered_data_init(&fd);
    stata_retcode load_rc = ctools_data_load(&fd, key_vars, (size_t)nkeys, 0, 0, load_flags);
    if (load_rc != STATA_OK) {
        free(key_vars);
        ctools_filtered_data_free(&fd);
        if (load_rc == STATA_ERR_UNSUPPORTED_TYPE) return 109;
        return ctools_stata_rc(load_rc);
    }

    const size_t nobs = fd.data.nobs;
    stata_retcode rc = STATA_OK;
    /* ids[i] is the group of loaded row i, zero when a key is missing.
     * Label generation needs representative rows and uses the stable sort. */
    uint32_t *ids = NULL;
    size_t groups = 0;
#ifdef _OPENMP
    /* A single numeric key already has a direct radix path. Avoid building
     * trial hash tables for continuous keys that will need it anyway. */
    if (!want_reps && nobs >= MIN_OBS_PER_THREAD * 2 &&
        (nkeys > 1 || (fd.data.vars[0].type != STATA_TYPE_DOUBLE &&
                       cgroup_repeated_strings(&fd.data))))
        rc = cgroup_rank(&fd.data, (size_t)nkeys, out, &ids, &groups);
    if (rc == STATA_OK && !ids && nobs > 1)
        rc = ctools_data_ensure_sort_order(&fd.data);
#endif
    const int ranked = ids != NULL;
    if (rc == STATA_OK && !ranked && nobs > 1)
        rc = ctools_sort_dispatch(&fd.data, key_vars, (size_t)nkeys, SORT_ALG_AUTO);
    free(key_vars);

    size_t reps_cap = 0, previous = 0;
    perm_idx_t *reps = NULL;
    int have_previous = 0;
    if (rc == STATA_OK && !ranked && nobs) {
        ids = calloc(nobs, sizeof(*ids));
        if (!ids) rc = STATA_ERR_MEMORY;
    }
    for (size_t pos = 0; !ranked && rc == STATA_OK && pos < nobs; pos++) {
        size_t row = nobs > 1 ? fd.data.sort_order[pos] : pos;
        if (cgroup_key_missing(&fd.data, (size_t)nkeys, row)) continue;
        if (!have_previous || !cgroup_same_keys(&fd.data, (size_t)nkeys, previous, row)) {
            groups++;
            if (want_reps) {
                if (groups > CGROUP_MAX_LABELS) {
                    SF_error("too many values for label define\n");
                    ctools_filtered_data_free(&fd);
                    free(ids);
                    free(reps);
                    return 134;
                }
                if (groups > reps_cap) {
                    size_t cap = reps_cap ? reps_cap * 2 : 64;
                    perm_idx_t *grown = (perm_idx_t *)realloc(reps, cap * sizeof(perm_idx_t));
                    if (!grown) {
                        rc = STATA_ERR_MEMORY;
                        break;
                    }
                    reps = grown;
                    reps_cap = cap;
                }
                reps[groups - 1] = fd.obs_map[row];
            }
        }
        ids[row] = (uint32_t)groups;
        previous = row;
        have_previous = 1;
    }

    /* Every observation of the in-range: its group, or missing. */
    if (rc == STATA_OK && out) {
        ST_int obs1 = SF_in1(), obs2 = SF_in2();
        size_t nrange = obs2 >= obs1 ? (size_t)(obs2 - obs1) + 1 : 0;
        /* For a complete sample the loaded IDs already follow Stata order.
         * For a subset scatter to the in-range, leaving excluded rows zero. */
        if (nobs < nrange) {
            uint32_t *full = calloc(nrange, sizeof(*full));
            if (!full) rc = STATA_ERR_MEMORY;
            else {
                #pragma omp parallel for schedule(static) if (nobs >= MIN_OBS_PER_THREAD * 2)
                for (size_t i = 0; i < nobs; i++)
                    full[fd.obs_map[i] - (perm_idx_t)obs1] = ids[i];
                free(ids);
                ids = full;
            }
        }
        if (rc == STATA_OK) {
            const double missing = SV_missval;
            int store_error = 0;
            const ST_IIID store_fn = (_stata_)->safestore;
            #pragma omp parallel for schedule(static) if (nrange >= MIN_OBS_PER_THREAD * 2)
            for (size_t i = 0; i < nrange; i++) {
                int io_rc = store_fn(dest, obs1 + (ST_int)i, ids[i] ? (double)ids[i] : missing);
                if (io_rc) {
                    #pragma omp atomic write
                    store_error = io_rc;
                }
            }
            if (store_error) rc = store_error == 1 ? STATA_ERR_CANCELLED : STATA_ERR_STATA_WRITE;
        }
    }

    if (rc == STATA_OK && want_reps) {
        /* Up to 11 characters per observation number. */
        char *list = (char *)malloc(groups * 12 + 1);
        if (!list) rc = STATA_ERR_MEMORY;
        else {
            size_t used = 0;
            list[0] = '\0';
            for (size_t g = 0; g < groups; g++)
                used += (size_t)snprintf(list + used, 13, g ? " %u" : "%u", (unsigned)reps[g]);
            if (SF_macro_save("_ctools_group_reps", list) != 0) rc = STATA_ERR_MEMORY;
            free(list);
        }
    }

    ctools_filtered_data_free(&fd);
    free(ids);
    free(reps);
    if (rc != STATA_OK) {
        if (rc == STATA_ERR_STATA_WRITE) SF_error("group: failed to write Stata data\n");
        return ctools_stata_rc(rc);
    }
    return SF_scal_save("_ctools_group_n", (double)groups);
}

/* 1 when every value of strL variable var in obs1..obs2 can be loaded. */
static int cgroup_strl_readable(int var, ST_int obs1, ST_int obs2)
{
    /* Stata's strL SPI accesses session-owned state and is not thread safe. */
    for (ST_int obs = obs1; obs <= obs2; obs++) {
        if (!ctools_io_strl_readable(var, obs)) return 0;
    }
    return 1;
}

ST_retcode cgroup_strlcheck_main(const char *args)
{
    (void)args;
    const int nvars = SF_nvars();
    const ST_int obs1 = SF_in1(), obs2 = SF_in2();
    char *list = (char *)malloc((size_t)nvars * 2 + 1);
    if (!list) return 920;
    size_t used = 0;
    list[0] = '\0';
    for (int j = 1; j <= nvars; j++) {
        int bad = SF_var_is_strl(j) && obs2 >= obs1 && !cgroup_strl_readable(j, obs1, obs2);
        used += (size_t)snprintf(list + used, 3, j > 1 ? " %d" : "%d", bad);
    }
    ST_retcode rc = SF_macro_save("_ctools_strl_bad", list);
    free(list);
    return rc ? 920 : 0;
}
