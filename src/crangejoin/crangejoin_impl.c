/* Inclusive interval join. Sort the using index once and search for the
 * upper bound only when a second match exists. Check the output size
 * before resizing Stata's dataset.
 * For expanding joins write keeps the master copy until "clear" (or "rollback",
 * which writes the master observations back) ends the join; a write that
 * fails part way restores them at once unless told norestore. */
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <limits.h>
/* Checked SPI writes resolve positions in the plugin varlist, even after
 * estimation has introduced internal Stata variables. */
#define SD_SAFEMODE
#include "crangejoin_impl.h"
#include "ctools_types.h"
#include "ctools_order.h"
#include "ctools_config.h"
#include "ctools_parse.h"
#include "ctools_runtime.h"

static struct {
    ctools_filtered_data using, master;
    int *ukeys;
    size_t *lo, *hi, *offset, *groups;
    double *sorted_key;
    size_t ngroups;
    int nby, key, nm, verbose, ready;
    size_t nout;
} state;

void crangejoin_cleanup_cache(void)
{
    ctools_filtered_data_free(&state.using);
    ctools_filtered_data_free(&state.master);
    free(state.ukeys);
    free(state.lo); free(state.hi); free(state.offset);
    free(state.groups); free(state.sorted_key);
    memset(&state, 0, sizeof(state));
}

static int compare_group(size_t m, size_t u)
{
    return ctools_compare_rows(&state.master.data, m, state.ukeys,
                              &state.using.data, u, state.ukeys, state.nby);
}

static size_t bound(double value, int upper, size_t l, size_t r)
{
    while (l < r) {
        size_t mid = l + (r-l)/2;
        double x = state.sorted_key[mid];
        if (upper ? x <= value : x < value) l = mid+1;
        else r = mid;
    }
    return l;
}

static size_t find_group(size_t m)
{
    /* Consecutive numeric identifiers need no search. Check the candidate
     * itself so gaps, fractional keys and rounded differences are safe. */
    if (state.nby == 1 && state.using.data.vars[0].type == STATA_TYPE_DOUBLE) {
        const double *u = state.using.data.vars[0].data.dbl;
        const perm_idx_t *order = state.using.data.sort_order;
        double x = state.master.data.vars[0].data.dbl[m];
        double d = x - u[order[0]];
        if (d >= 0 && d < (double)state.ngroups && u[order[state.groups[(size_t)d]]] == x)
            return (size_t)d;
    }
    size_t l = 0, r = state.ngroups;
    while (l < r) {
        size_t mid = l + (r-l)/2;
        if (compare_group(m, state.using.data.sort_order[state.groups[mid]]) > 0) l = mid+1;
        else r = mid;
    }
    if (l < state.ngroups && !compare_group(m, state.using.data.sort_order[state.groups[l]])) return l;
    return state.ngroups;
}

/* Count before resizing Stata or allocating output. Kept separate so the
 * INT_MAX boundary can be tested with small synthetic ranges. */
static int rangejoin_offsets(const size_t *lo, const size_t *hi, size_t n, size_t *offset)
{
    offset[0] = 0;
    for (size_t i = 0; i < n; i++) {
        size_t count = hi[i] - lo[i];
        if (!count) count = 1;
        if (count > INT_MAX - offset[i]) return 920;
        offset[i + 1] = offset[i] + count;
    }
    return 0;
}

/* verbose: the phase times of a call, in seconds, as scalars
 * _crangejoin_time_<name>; the wrapper reads and drops them after each call */
static int save_times(const char *const *names, const double *t, int n)
{
    char name[48];
    int rc = 0;
    for (int i = 0; !rc && i < n; i++) {
        snprintf(name, sizeof(name), "_crangejoin_time_%s", names[i]);
        rc = SF_scal_save(name, t[i]);
    }
    return rc;
}

static int restore_master(void)
{
    size_t n = state.master.data.nobs;
    if (state.nout == n) return 0; /* only the new columns were written */
    if ((size_t)SF_nobs() < n || SF_nvars() < state.nm) return 198;
    int rc = 0;
    enum { tile = 4096 };
    #pragma omp parallel for schedule(static) num_threads(ctools_get_max_threads()) if(n > 10000) reduction(max:rc)
    for (size_t begin = 0; begin < n; begin += tile) {
        size_t end = begin + tile < n ? begin + tile : n;
        for (int col = 0; col < state.nm; col++) {
            const stata_variable *v = state.master.data.vars + col;
            for (size_t i = begin; i < end; i++) {
                int err = v->type == STATA_TYPE_STRING
                    ? SF_sstore(col+1, (ST_int)(i+1), v->data.str[i])
                    : SF_vstore(col+1, (ST_int)(i+1), v->data.dbl[i]);
                if (err > rc) rc = err;
            }
        }
    }
    return rc;
}

ST_retcode crangejoin_main(const char *args)
{
    int rc = 0;
    if (!strcmp(args, "clear")) { crangejoin_cleanup_cache(); return 0; }
    if (!strcmp(args, "rollback")) {
        /* Only a completed write (ready 3) changed master rows; a failed
         * write restored them itself. */
        if (state.ready == 3) {
            rc = restore_master();
            if (rc) ctools_error("crangejoin", "the master observations could not be restored");
        }
        crangejoin_cleanup_cache();
        return rc;
    }
    if (!strncmp(args, "using ", 6)) {
        crangejoin_cleanup_cache(); args += 6;
        if (ctools_parse_next_int(&args, &state.nby) || state.nby < 0 || state.nby >= SF_nvars() ||
            ctools_parse_next_int(&args, &state.key) || state.key <= state.nby || state.key > SF_nvars() ||
            ctools_parse_next_int(&args, &state.verbose)) { rc = 198; goto fail; }
        state.key--;
        state.ukeys = malloc((state.nby+1) * sizeof(*state.ukeys));
        if (!state.ukeys) { rc = 920; goto fail; }
        for (int k = 0; k < state.nby; k++) state.ukeys[k] = k;
        state.ukeys[state.nby] = state.key;
        double start = ctools_timer_seconds();
        if ((rc = ctools_stata_rc(ctools_data_load(&state.using, NULL, 0, 0, 0, CTOOLS_LOAD_SKIP_IF)))) { goto fail; }
        if (!state.using.data.nobs) { rc = 2000; goto fail; }
        if (state.using.data.vars[state.key].type != STATA_TYPE_DOUBLE) { rc = 109; goto fail; }
        for (size_t i = 0; i < state.using.data.nobs; i++)
            if (state.using.data.vars[state.key].data.dbl[i] >= SV_missval) { rc = 198; goto fail; }
        double loaded = ctools_timer_seconds();
        if ((rc = ctools_stata_rc(ctools_order_stable(&state.using.data, state.ukeys, state.nby+1)))) { goto fail; }
        double sorted = ctools_timer_seconds();
        size_t n = state.using.data.nobs;
        state.sorted_key = malloc(n * sizeof(*state.sorted_key));
        state.groups = malloc((state.nby ? n+1 : 2) * sizeof(*state.groups));
        if (!state.sorted_key || !state.groups) { rc = 920; goto fail; }
        const perm_idx_t *p = state.using.data.sort_order;
        const double *x = state.using.data.vars[state.key].data.dbl;
        #pragma omp parallel for schedule(static) num_threads(ctools_get_max_threads()) if(n > 10000)
        for (size_t i = 0; i < n; i++) state.sorted_key[i] = x[p[i]];
        state.groups[0] = 0; state.ngroups = 1;
        if (state.nby) for (size_t i = 1; i < n; i++)
            if (ctools_compare_rows(&state.using.data, p[i-1], state.ukeys,
                                    &state.using.data, p[i], state.ukeys, state.nby))
                state.groups[state.ngroups++] = i;
        state.groups[state.ngroups] = n;
        state.ready = 1;
        if (state.verbose) {
            static const char *const names[] = {"uload", "usort", "uindex", "using"};
            double end = ctools_timer_seconds();
            double t[] = {loaded-start, sorted-loaded, end-sorted, end-start};
            if ((rc = save_times(names, t, 4)) ||
                (rc = SF_scal_save("_crangejoin_rows_using", (double)n)) ||
                (rc = SF_scal_save("_crangejoin_threads_max", (double)ctools_get_max_threads())) ||
                (rc = SF_scal_save("_crangejoin_openmp_enabled", (double)CTOOLS_OPENMP_ENABLED)))
                goto fail;
        }
        return 0;
    }
    if (!strncmp(args, "prepare ", 8)) {
        args += 8;
        if (state.ready != 1 || ctools_parse_next_int(&args, &state.nm) || state.nm < 1 ||
            SF_nvars() != state.nm + 2 + (int)state.using.data.nvars - state.nby) { rc = 198; goto fail; }
        /* First read just the grouping keys and bounds. Each row survives
         * even when unmatched, so only expansion needs a master copy. */
        if (state.nby > state.nm) { rc = 198; goto fail; }
        int *vars = malloc((state.nby+2) * sizeof(*vars));
        if (!vars) { rc = 920; goto fail; }
        for (int k = 0; k < state.nby; k++) {
            if (ctools_parse_next_int(&args, &vars[k]) || vars[k] < 1 || vars[k] > state.nm) {
                free(vars); rc = 198; goto fail;
            }
        }
        vars[state.nby] = state.nm+1;
        vars[state.nby+1] = state.nm+2;
        double start = ctools_timer_seconds();
        const int flags = CTOOLS_LOAD_SKIP_IF | CTOOLS_LOAD_NO_SORT_ORDER;
        rc = ctools_data_load(&state.master, vars, state.nby+2, 0, 0, flags);
        free(vars);
        if (rc) { rc = ctools_stata_rc(rc); goto fail; }
        for (int k = 0; k < state.nby; k++)
            if (state.master.data.vars[k].type != state.using.data.vars[k].type) { rc = 106; goto fail; }
        if (state.master.data.vars[state.nby].type != STATA_TYPE_DOUBLE || state.master.data.vars[state.nby+1].type != STATA_TYPE_DOUBLE) { rc = 109; goto fail; }
        size_t n = state.master.data.nobs;
        if (!n) { rc = 2000; goto fail; }
        state.lo = malloc(n * sizeof(*state.lo)); state.hi = malloc(n * sizeof(*state.hi));
        state.offset = malloc((n+1) * sizeof(*state.offset));
        if (!state.lo || !state.hi || !state.offset) { rc = 920; goto fail; }
        double loaded = ctools_timer_seconds();
        const double *low = state.master.data.vars[state.nby].data.dbl;
        const double *high = state.master.data.vars[state.nby+1].data.dbl;
        #pragma omp parallel num_threads(ctools_get_max_threads()) if(n > 10000)
        {
            size_t previous = n, group = state.ngroups;
            #pragma omp for schedule(static)
            for (size_t i = 0; i < n; i++) {
                if (low[i] > high[i]) { state.lo[i] = state.hi[i] = 0; continue; }
                if (!state.nby) group = 0;
                else if (previous == n || ctools_compare_rows(&state.master.data, previous, state.ukeys,
                                                              &state.master.data, i, state.ukeys, state.nby))
                    group = find_group(i);
                previous = i;
                if (group == state.ngroups) state.lo[i] = state.hi[i] = 0;
                else {
                    size_t end = state.groups[group+1];
                    size_t lo = bound(low[i], 0, state.groups[group], end);
                    size_t hi = lo;
                    if (lo < end && state.sorted_key[lo] <= high[i]) {
                        hi++;
                        if (hi < end && state.sorted_key[hi] <= high[i])
                            hi = bound(high[i], 1, hi+1, end);
                    }
                    state.lo[i] = lo;
                    state.hi[i] = hi;
                }
            }
        }
        if ((rc = rangejoin_offsets(state.lo, state.hi, n, state.offset))) {
            ctools_error("crangejoin", "joined output exceeds the Stata plugin observation limit");
            goto fail;
        }
        state.nout = state.offset[n];
        if (state.nout != n) {
            double matched = ctools_timer_seconds();
            ctools_filtered_data_free(&state.master);
            vars = malloc(state.nm * sizeof(*vars));
            if (!vars) { rc = 920; goto fail; }
            for (int k = 0; k < state.nm; k++) vars[k] = k+1;
            rc = ctools_data_load(&state.master, vars, state.nm, 0, 0, flags);
            free(vars);
            if (rc) { rc = ctools_stata_rc(rc); goto fail; }
            loaded += ctools_timer_seconds() - matched;
        }
        char result[32]; snprintf(result, sizeof(result), "%zu", state.nout);
        rc = SF_macro_save("_crangejoin_nout", result);
        if (rc) goto fail;
        state.ready = 2;
        if (state.verbose) {
            static const char *const names[] = {"mload", "match", "prepare"};
            double end = ctools_timer_seconds();
            double t[] = {loaded-start, end-loaded, end-start};
            if ((rc = save_times(names, t, 3)) ||
                (rc = SF_scal_save("_crangejoin_rows_master", (double)n)))
                goto fail;
        }
        return 0;
    }
    if (!strncmp(args, "write", 5) && (!args[5] || args[5] == ' ')) {
        /* fault_store (validation hook) writes half the output rows, then
         * fails as memory would; norestore (option fast) skips the restore */
        int fault_store = ctools_parse_bool_option(args + 5, "fault_store");
        int norestore = ctools_parse_bool_option(args + 5, "norestore");
        int nu = (int)state.using.data.nvars - state.nby;
        if (state.ready != 2 || (size_t)SF_nobs() != state.nout || SF_nvars() != state.nm+2+nu) { rc = 198; goto fail; }
        const size_t nm = state.master.data.nobs;
        const int first_col = state.nout == nm ? state.nm : 0;
        for (int col = first_col; col < state.nm+nu; col++) {
            int ismaster = col < state.nm;
            int dest = ismaster ? col+1 : col+3;
            const stata_variable *v = ismaster ? state.master.data.vars+col : state.using.data.vars+state.nby+col-state.nm;
            if (SF_var_is_string(dest) != (v->type == STATA_TYPE_STRING) || SF_var_is_strl(dest)) { rc = 109; goto fail; }
        }
        double start = ctools_timer_seconds();
        /* Tile by output rows, not columns: narrow results and a single
         * master row with millions of matches can both use every worker.
         * Workers own disjoint row ranges, avoiding cross-column false sharing. */
        enum { tile = 4096 };
        const size_t nwrite = fault_store ? state.nout / 2 : state.nout;
        #pragma omp parallel for schedule(dynamic, 1) num_threads(ctools_get_max_threads()) if(state.nout > 10000) reduction(max:rc)
        for (size_t begin = 0; begin < nwrite; begin += tile) {
            size_t end = begin + tile < nwrite ? begin + tile : nwrite;
            /* Resolve each source once per tile, including when a match
             * list spans tiles. A negative using index denotes no match. */
            ST_int master_row[tile], using_row[tile];
            const perm_idx_t *order = state.using.data.sort_order;
            if (state.nout == nm) {
                for (size_t j = begin; j < end; j++)
                    using_row[j-begin] = state.lo[j] < state.hi[j] ? (ST_int)order[state.lo[j]] : -1;
            }
            else {
                size_t l = 0, r = nm;
                while (l < r) {
                    size_t mid = l + (r-l)/2;
                    if (state.offset[mid+1] <= begin) l = mid+1;
                    else r = mid;
                }
                for (size_t i = l; i < nm && state.offset[i] < end; i++) {
                    size_t first = state.offset[i] > begin ? state.offset[i] : begin;
                    size_t stop = state.offset[i+1] < end ? state.offset[i+1] : end;
                    for (size_t j = first; j < stop; j++) {
                        master_row[j-begin] = (ST_int)i;
                        using_row[j-begin] = state.lo[i] < state.hi[i]
                            ? (ST_int)order[state.lo[i]+j-state.offset[i]] : -1;
                    }
                }
            }
            for (int col = first_col; col < state.nm+nu; col++) {
                int ismaster = col < state.nm;
                int dest = ismaster ? col+1 : col+3;
                const stata_variable *v = ismaster ? state.master.data.vars+col : state.using.data.vars+state.nby+col-state.nm;
                const ST_int *source = ismaster ? master_row : using_row;
                if (v->type == STATA_TYPE_STRING) {
                    for (size_t j = begin; j < end; j++) {
                        ST_int row = source[j-begin];
                        int err = SF_sstore(dest, (ST_int)(j+1), row < 0 ? "" : v->data.str[row]);
                        if (err > rc) rc = err;
                    }
                }
                else {
                    for (size_t j = begin; j < end; j++) {
                        ST_int row = source[j-begin];
                        int err = SF_vstore(dest, (ST_int)(j+1), row < 0 ? SV_missval : v->data.dbl[row]);
                        if (err > rc) rc = err;
                    }
                }
            }
        }
        if (!rc && fault_store) rc = 920;
        if (rc) {
            if (!norestore && restore_master())
                ctools_error("crangejoin", "the master observations could not be restored");
            goto fail;
        }
        if (state.verbose) {
            static const char *const names[] = {"write"};
            double t[] = {ctools_timer_seconds()-start};
            /* The rows are written: a failure to report the time restores
             * the master as a failed write does */
            if ((rc = save_times(names, t, 1))) {
                if (!norestore && restore_master())
                    ctools_error("crangejoin", "the master observations could not be restored");
                goto fail;
            }
        }
        state.ready = 3;
        return 0;
    }
    rc = 198;
fail:
    crangejoin_cleanup_cache();
    return rc;
}
