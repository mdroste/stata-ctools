/*
    csort_impl.c
    csort command implementation

    High-performance parallel sort for Stata datasets.
    Orchestrates the sorting process:
    1. Load data from Stata to C: whole observations, row by row, when every
       variable can be staged that way; otherwise column by column (or keys
       only in streaming mode)
    2. Sort the keys with the selected algorithm
    3. Transfer the data back to Stata in sorted order
*/

#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#include "stplugin.h"
#include "ctools_types.h"
#include "ctools_config.h"
#include "ctools_runtime.h"
#include "ctools_rowstage.h"
#include "ctools_sort_ordered.h"
#include "ctools_transport_internal.h"
#include "csort_impl.h"
#include "csort_stream.h"

/*
    Parse streaming mode option from argument string.
    Looks for "stream" or "stream(#)" to enable streaming mode,
    and "nostream" to explicitly disable auto-streaming.

    Streaming mode:
    - Only loads key (sort) variables into C memory
    - Streams permutation application to non-key variables
    - Reduces memory usage for wide datasets
    - Best when: many non-key columns, limited memory

    The optional number specifies how many variables to load at a time
    (1-16, default 1). Higher values use more memory but may be faster.

    Returns:
      -1       if explicitly disabled via "nostream"
       0       if not specified (auto-detect eligible)
       1-16    for the batch size (explicitly enabled)
*/
static int parse_stream_option(const char *args)
{
    const char *p;
    int batch_size = 1;  /* Default: process 1 variable at a time */

    /* Check for "nostream" first (must check before "stream" since
       "nostream" contains "stream" as a substring) */
    if (strstr(args, "nostream") != NULL) {
        return -1;  /* Explicitly disabled */
    }

    /* Look for "stream" in the arguments */
    p = strstr(args, "stream");
    if (p == NULL) {
        return 0;
    }

    /* Check if it's "stream=0" (explicitly disabled) */
    if (p[6] == '=' && p[7] == '0') {
        return 0;
    }

    /* Check for "stream(#)" format */
    if (p[6] == '(') {
        char *endptr;
        long val = strtol(p + 7, &endptr, 10);

        /* Validate: must be followed by ')' and be a positive integer */
        if (endptr != p + 7 && *endptr == ')') {
            if (val < 1) {
                batch_size = 1;
            } else if (val > 16) {
                batch_size = 16;  /* Cap at 16 */
            } else {
                batch_size = (int)val;
            }
        }
        /* If parsing fails, use default of 1 */
    }

    return batch_size;
}

/*
    Parse algorithm option from argument string.
    Looks for "alg=X" where X is:
      0 or "lsd"      -> SORT_ALG_LSD
      1 or "msd"      -> SORT_ALG_MSD
      2 or "timsort"  -> SORT_ALG_TIMSORT
      3 or "sample"   -> SORT_ALG_SAMPLE
      4 or "counting" -> SORT_ALG_COUNTING
      5 or "merge"    -> SORT_ALG_MERGE
      6 or "ips4o"    -> SORT_ALG_IPS4O
      7 or "auto"     -> SORT_ALG_AUTO (default)
*/
static sort_algorithm_t parse_algorithm(const char *args)
{
    const char *p;

    /* Look for "alg=" in the arguments */
    p = strstr(args, "alg=");
    if (p == NULL) {
        return SORT_ALG_AUTO;  /* Default: auto-select best algorithm */
    }

    p += 4;  /* Skip "alg=" */

    /* Check for numeric or string algorithm specifier */
    if (*p == '0' || strncmp(p, "lsd", 3) == 0) {
        return SORT_ALG_LSD;
    } else if (*p == '1' || strncmp(p, "msd", 3) == 0) {
        return SORT_ALG_MSD;
    } else if (*p == '2' || strncmp(p, "timsort", 7) == 0) {
        return SORT_ALG_TIMSORT;
    } else if (*p == '3' || strncmp(p, "sample", 6) == 0) {
        return SORT_ALG_SAMPLE;
    } else if (*p == '4' || strncmp(p, "counting", 8) == 0) {
        return SORT_ALG_COUNTING;
    } else if (*p == '5' || strncmp(p, "merge", 5) == 0) {
        return SORT_ALG_MERGE;
    } else if (*p == '6' || strncmp(p, "ips4o", 5) == 0) {
        return SORT_ALG_IPS4O;
    } else if (*p == '7' || strncmp(p, "auto", 4) == 0) {
        return SORT_ALG_AUTO;
    }

    return SORT_ALG_AUTO;  /* Default for unrecognized */
}

/* Parse the sort variable indices from the argument string.
   Only parse numbers that appear before options (alg=, stream, threads) to avoid
   picking up numbers from option values. */
/* Read a local macro of any length (SPI name, "_" + local name) into a heap
   string; NULL if it is unset or cannot be read whole. */
static char *csort_read_local(const char *spi_name)
{
    size_t cap = 4096;
    for (;;) {
        char *buf = (char *)malloc(cap);
        if (!buf) return NULL;
        buf[0] = buf[cap - 1] = '\0';
        if (SF_macro_use((char *)spi_name, buf, (ST_int)(cap - 1)) != 0) {
            free(buf);
            return NULL;
        }
        if (strlen(buf) + 2 < cap) return buf;
        free(buf);
        if (cap > (size_t)64 * 1024 * 1024) return NULL;
        cap *= 2;
    }
}

static int parse_sort_vars(const char *args, int **sort_vars, size_t *nsort)
{
    /* keyslocal: the indices are in local __csort_keys, since a list in the
       argument exceeds Stata's plugin-call argument length on wide data */
    if (strstr(args, "keyslocal") != NULL) {
        char *keys = csort_read_local("___csort_keys");
        if (keys == NULL || strstr(keys, "keyslocal") != NULL) {
            free(keys);
            return -1;
        }
        int rc = parse_sort_vars(keys, sort_vars, nsort);
        free(keys);
        return rc;
    }

    const char *p;
    const char *opts_start;
    char *endptr;
    size_t count = 0;
    size_t capacity = 16;
    int *vars;
    long val;

    vars = (int *)malloc(capacity * sizeof(int));
    if (vars == NULL) {
        return -1;
    }

    /* Find where options start - stop at any of: alg=, stream, threads, strw:, fault= */
    opts_start = strstr(args, "alg=");
    const char *stream_start = strstr(args, "stream");
    const char *threads_start = strstr(args, "threads");
    const char *strw_start = strstr(args, "strw:");
    const char *fault_start = strstr(args, "fault=");
    const char *mem_start = strstr(args, "memavail=");
    if (mem_start != NULL && (fault_start == NULL || mem_start < fault_start)) {
        fault_start = mem_start;
    }

    /* Use the earliest option as the stopping point */
    if (stream_start != NULL && (opts_start == NULL || stream_start < opts_start)) {
        opts_start = stream_start;
    }
    if (threads_start != NULL && (opts_start == NULL || threads_start < opts_start)) {
        opts_start = threads_start;
    }
    if (strw_start != NULL && (opts_start == NULL || strw_start < opts_start)) {
        opts_start = strw_start;
    }
    if (fault_start != NULL && (opts_start == NULL || fault_start < opts_start)) {
        opts_start = fault_start;
    }

    p = args;
    while (*p != '\0') {
        /* Stop if we've reached options */
        if (opts_start != NULL && p >= opts_start) {
            break;
        }

        /* Skip whitespace */
        while (*p == ' ' || *p == '\t') p++;
        if (*p == '\0') break;

        /* Stop if we've reached options after skipping spaces */
        if (opts_start != NULL && p >= opts_start) {
            break;
        }

        /* Parse integer */
        val = strtol(p, &endptr, 10);
        if (endptr == p) {
            /* No number found, skip this character */
            p++;
            continue;
        }

        /* Add to array */
        if (count >= capacity) {
            capacity *= 2;
            int *new_vars = (int *)realloc(vars, capacity * sizeof(int));
            if (new_vars == NULL) {
                free(vars);
                return -1;
            }
            vars = new_vars;
        }
        vars[count++] = (int)val;
        p = endptr;
    }

    *sort_vars = vars;
    *nsort = count;
    return 0;
}

/*
    Parse string widths from args.  Format: "strw:17,0,0,8,0,..."
    Returns malloc'd array of nvars ints (0 = numeric), or NULL if not found.
    Caller must free.
*/
static int *parse_string_widths(const char *args, size_t nvars)
{
    const char *p = strstr(args, "strw:");
    /* Without strw:, the widths come from local __ctools_strw */
    if (!p) return ctools_io_ctools_read_strw_from_stata(nvars);
    p += 5;  /* skip "strw:" */

    int *widths = (int *)calloc(nvars, sizeof(int));
    if (!widths) return NULL;

    for (size_t j = 0; j < nvars && *p != '\0' && *p != ' '; j++) {
        char *endptr;
        long val = strtol(p, &endptr, 10);
        widths[j] = (int)val;
        p = endptr;
        if (*p == ',') p++;
    }

    return widths;
}

/*
    Auto streaming. The standard mode holds a copy of every observation (the
    staged rows), the key columns and the sort's scratch records next to
    Stata's own data; streaming holds the keys and a few variables at a time
    and moves the rest in passes, which is slower (about 1.3x on 11 million
    rows of 38 variables). Stream only when the standard mode's copy would
    take more than half of the memory available now, which leaves room for
    estimate error, other programs and Stata itself. Available memory counts
    the OS file cache and other memory it frees at once
    (ctools_available_memory). When the platform cannot say, keep the
    fixed rule: more than 30 variables and 10 million observations.

    memavail=<bytes> in the arguments replaces the measured amount (a
    validation hook). Saves the estimate and the amount in _csort_mem_need
    and _csort_mem_avail (bytes, missing when unknown).
*/
#define CSORT_STREAM_MEMORY_SHARE 2       /* stream above 1/2 of what is available */
#define CSORT_SORT_SCRATCH_PER_ROW 32     /* order + two (key, row) record buffers */

static uint64_t csort_standard_bytes(const char *args, const int *sort_vars, size_t nsort,
                                     size_t nvars, size_t nobs)
{
    int *widths = parse_string_widths(args, nvars);
    uint64_t row = 0, keys = 0;
    for (size_t j = 0; j < nvars; j++) {
        int is_string = SF_var_is_string((ST_int)(j + 1));
        int width = widths ? widths[j] : 0;
        /* A string of unknown width may hold the longest str# */
        if (is_string && (width < 1 || width > STATA_STR_MAXLEN)) width = STATA_STR_MAXLEN;
        row += is_string ? (uint64_t)width + 1 : sizeof(double);
    }
    row = (row + 7) & ~(uint64_t)7;
    for (size_t k = 0; k < nsort; k++) {
        size_t j = (size_t)sort_vars[k] - 1;
        int width = widths ? widths[j] : 0;
        if (SF_var_is_string((ST_int)(j + 1))) {
            if (width < 1 || width > STATA_STR_MAXLEN) width = STATA_STR_MAXLEN;
            keys += (uint64_t)width + 1 + sizeof(char *);
        } else {
            keys += sizeof(double);
        }
    }
    free(widths);
    uint64_t per_row = row + keys + CSORT_SORT_SCRATCH_PER_ROW;
    return nobs <= UINT64_MAX / per_row ? (uint64_t)nobs * per_row : UINT64_MAX;
}

static int csort_auto_stream(const char *args, const int *sort_vars, size_t nsort,
                             size_t nvars, size_t nobs)
{
    uint64_t need = csort_standard_bytes(args, sort_vars, nsort, nvars, nobs);
    uint64_t available = 0;
    int known;
    const char *hook = strstr(args, "memavail=");
    if (hook) {
        available = (uint64_t)strtoull(hook + 9, NULL, 10);
        known = 1;
    } else {
        known = ctools_available_memory(&available);
    }
    SF_scal_save("_csort_mem_need", (double)need);
    SF_scal_save("_csort_mem_avail", known ? (double)available : SV_missval);
    if (!known) return nvars > 30 && nobs > 10000000;
    return need > available / CSORT_STREAM_MEMORY_SHARE;
}

/*
    Validation hook: fault=<var>:<row> makes a store fail after its first row
    output rows are written, as a failed SPI write would. In streaming mode
    only the store of plugin variable var fails (see csort_stream_set_fault);
    in the row-staged sort every variable is written together, so var only
    turns the hook on; the column store fails after it wrote every row.
*/
static int csort_fault_var;
static size_t csort_fault_row;

static void parse_fault_option(const char *args)
{
    const char *p = strstr(args, "fault=");
    csort_fault_var = 0;
    csort_fault_row = 0;
    if (!p) return;
    char *end;
    long var = strtol(p + 6, &end, 10);
    if (end == p + 6 || *end != ':' || var < 1) return;
    const char *row_text = end + 1;
    unsigned long long row = strtoull(row_text, &end, 10);
    if (end == row_text) return;
    csort_fault_var = (int)var;
    csort_fault_row = (size_t)row;
}

/* An identity order leaves every Stata observation untouched. Random orders
   usually differ at the first entry, so this scan adds no full pass unless
   rows are already in order (or have a long unchanged prefix). */
static int csort_order_is_identity(const perm_idx_t *order, size_t nobs)
{
    for (size_t i = 0; i < nobs; i++) {
        if (order[i] != (perm_idx_t)i) return 0;
    }
    return 1;
}

/* sort_vars holds one-based columns; the screen and its comparisons are the
   dispatcher's (ctools_sort_ordered.h). Both standard-mode loaders start
   from the identity order, so only the keys need checking here. */
static int csort_keys_are_ordered(const stata_data *data, const int *sort_vars, size_t nsort)
{
    return ctools_sort_keys_are_ordered(data, sort_vars, nsort, NULL);
}

/* Both standard-mode loaders initialize sort_order to identity. Only auto
   bypasses the requested engine when the input is already ordered. */
static stata_retcode csort_compute_order(stata_data *data, int *sort_vars, size_t nsort,
                                         sort_algorithm_t algorithm, int *identity)
{
    if (algorithm == SORT_ALG_AUTO && csort_keys_are_ordered(data, sort_vars, nsort)) {
        *identity = 1;
        return STATA_OK;
    }
    stata_retcode rc = ctools_sort_dispatch(data, sort_vars, nsort, algorithm);
    *identity = rc == STATA_OK && csort_order_is_identity(data->sort_order, data->nobs);
    return rc;
}

/*
    Observations held from "csort hold" to "csort put". Stata sets its sort
    marker only through sort, which passes over the keys of the whole dataset
    even when they are already in order. With the rows held here, csort.ado
    empties the dataset, sorts zero observations (setting the marker),
    restores the observation count with set obs (which keeps the marker) and
    put writes the rows in sorted order (SPI stores keep the marker too).
    The lifecycle (ctools_command_begin) frees them when any other call
    comes before put.
*/
static struct {
    int held;
    ctools_rowstage rows; /* every variable, in the original order */
    perm_idx_t *order;    /* ctools_aligned_alloc'd sorted order of rows */
    size_t nobs, obs1;
} csort_hold;

void csort_cleanup_state(void)
{
    if (csort_hold.held) {
        ctools_rowstage_free(&csort_hold.rows);
        ctools_aligned_free(csort_hold.order);
    }
    memset(&csort_hold, 0, sizeof(csort_hold));
}

/* "put [fault=<var>:<row>]": write the held rows, sorted, into observations
   obs1.. of the dataset. When the store fails the rows are written back in
   their original order, so the dataset is what csort found. */
static ST_retcode csort_put(const char *args)
{
    double t0 = ctools_timer_seconds();
    if (!csort_hold.held) {
        SF_error("csort: no observations are held for put\n");
        return 198;
    }
    const size_t nobs = csort_hold.nobs, obs1 = csort_hold.obs1;
    if ((size_t)SF_nobs() != obs1 + nobs - 1 || (size_t)SF_nvars() != csort_hold.rows.nvars) {
        SF_error("csort: the dataset changed after its observations were held\n");
        return 198;
    }
    parse_fault_option(args);
    size_t end = csort_fault_var && csort_fault_row < nobs ? csort_fault_row : nobs;
    stata_retcode rc = ctools_rowstage_store(&csort_hold.rows, csort_hold.order, end, obs1);
    if (rc == STATA_OK && end < nobs) rc = STATA_ERR_STATA_WRITE;
    if (rc != STATA_OK) {
        /* An in-order store allocates nothing (see csort_rowstaged) */
        if (ctools_rowstage_store(&csort_hold.rows, NULL, nobs, obs1) != STATA_OK)
            SF_error("csort: could not restore the original observations\n");
        csort_cleanup_state();
        return ctools_stata_rc(rc);
    }
    double t_store = ctools_timer_seconds() - t0;
    ctools_rowstage_release(&csort_hold.rows);
    ctools_aligned_free(csort_hold.order);
    memset(&csort_hold, 0, sizeof(csort_hold));
    /* The hold call left its own phases; add this store to them */
    double t_total = 0.0;
    SF_scal_use("_csort_time_total", &t_total);
    SF_scal_save("_csort_time_store", t_store);
    SF_scal_save("_csort_time_total", t_total + (ctools_timer_seconds() - t0));
    return 0;
}

/*
    Sort through row-major staging. The key columns are loaded and sorted
    first, so data already in key order are found without staging anything
    else. Only when rows move is every observation read once into staged rows
    and written once in sorted order. sort_vars holds one-based plugin
    variable indices and widths is indexed by plugin variable index minus one.

    *modified is set once Stata may have been written. A failure before that
    (a variable that cannot be staged, or no memory for the staged rows) leaves
    the dataset untouched, so the caller can use the column transport instead.
    With hold set, rows that move are kept in csort_hold for put instead of
    being written, and *modified stays 0.
*/
static stata_retcode csort_rowstaged(const int *widths, const int *sort_vars, size_t nsort,
                                     sort_algorithm_t algorithm, size_t obs1, size_t nobs,
                                     size_t nvars, int hold, stata_timer *timer, int *modified)
{
    ctools_rowstage staged;
    ctools_filtered_data keys;
    stata_retcode rc = STATA_OK;
    int identity = 0;
    int *all_vars = (int *)ctools_safe_malloc2(nvars, sizeof(int));
    int *key_vars = (int *)ctools_safe_malloc2(nsort, sizeof(int));
    int *key_idx = (int *)ctools_safe_malloc2(nsort, sizeof(int));

    *modified = 0;
    ctools_rowstage_init(&staged);
    ctools_filtered_data_init(&keys);
    if (!all_vars || !key_vars || !key_idx) rc = STATA_ERR_MEMORY;

    if (rc == STATA_OK) {
        for (size_t j = 0; j < nvars; j++) all_vars[j] = (int)j + 1;
        for (size_t k = 0; k < nsort; k++) {
            key_vars[k] = (int)k + 1;
            key_idx[k] = sort_vars[k];
        }
        /* Settle the transport before reading anything */
        if (!ctools_rowstage_supported(all_vars, nvars, widths, nobs)) rc = STATA_ERR_UNSUPPORTED_TYPE;
    }

    /* The keys alone, as contiguous columns */
    timer->load_time = ctools_timer_seconds();
    if (rc == STATA_OK) {
        rc = ctools_data_load(&keys, key_idx, nsort, obs1, obs1 + nobs - 1,
                              CTOOLS_LOAD_SKIP_IF | CTOOLS_LOAD_ROW_TILES);
        if (rc == STATA_OK && (!keys.data.vars || keys.data.nobs != nobs || !keys.data.sort_order))
            rc = STATA_ERR_MEMORY;
        /* A str# variable holds nothing longer than its declared width; the
         * loader may report the 2045-byte maximum, and the sort dispatcher
         * chooses its engine by this length. The keys are only read. */
        for (size_t k = 0; rc == STATA_OK && widths && k < nsort; k++) {
            stata_variable *v = &keys.data.vars[k];
            int w = widths[sort_vars[k] - 1];
            if (v->type == STATA_TYPE_STRING && w > 0 && (size_t)w < v->str_maxlen)
                v->str_maxlen = (size_t)w;
        }
    }
    timer->load_time = ctools_timer_seconds() - timer->load_time;

    if (rc == STATA_OK) {
        timer->sort_time = ctools_timer_seconds();
        rc = csort_compute_order(&keys.data, key_vars, nsort, algorithm, &identity);
        timer->sort_time = ctools_timer_seconds() - timer->sort_time;
    }

    if (rc == STATA_OK && !identity) {
        double t_stage = ctools_timer_seconds();
        rc = ctools_rowstage_load(&staged, all_vars, nvars, widths, obs1, nobs);
        timer->load_time += ctools_timer_seconds() - t_stage;
    }

    if (rc == STATA_OK && !identity && hold) {
        csort_hold.rows = staged;
        ctools_rowstage_init(&staged);
        csort_hold.order = keys.data.sort_order;
        keys.data.sort_order = NULL;
        csort_hold.nobs = nobs;
        csort_hold.obs1 = obs1;
        csort_hold.held = 1;
    }

    if (rc == STATA_OK && !identity && !hold) {
        timer->store_time = ctools_timer_seconds();
        *modified = 1;
        size_t end = csort_fault_var && csort_fault_row < nobs ? csort_fault_row : nobs;
        rc = ctools_rowstage_store(&staged, keys.data.sort_order, end, obs1);
        if (rc == STATA_OK && end < nobs) rc = STATA_ERR_STATA_WRITE;
        if (rc != STATA_OK) {
            /* The original rows are still staged. An identity store allocates
             * no gather buffers, so it can undo a partial publication even
             * when another worker failed to allocate its scratch tile. */
            stata_retcode undo_rc = ctools_rowstage_store(&staged, NULL, nobs, obs1);
            if (undo_rc != STATA_OK)
                SF_error("csort: could not restore the original observations\n");
        }
        timer->store_time = ctools_timer_seconds() - timer->store_time;
    }

    /* After a failure the caller may still load the columns: free now */
    if (rc == STATA_OK) {
        ctools_filtered_data_release(&keys);
        ctools_rowstage_release(&staged);
    } else {
        ctools_filtered_data_free(&keys);
        ctools_rowstage_free(&staged);
    }
    free(key_idx);
    free(key_vars);
    free(all_vars);
    return rc;
}

/*
    Main entry point for csort command.
*/
ST_retcode csort_main(const char *args)
{
    ctools_filtered_data filtered;
    ctools_filtered_data_init(&filtered);
    stata_timer timer;
    stata_retcode rc;
    int *sort_vars = NULL;
    size_t nsort = 0;
    size_t obs1, nvars;
    double t_start, t_end;
    char msg[256];
    sort_algorithm_t algorithm;

    /* Initialize timer */
    timer.load_time = 0.0;
    timer.sort_time = 0.0;
    timer.store_time = 0.0;
    timer.total_time = 0.0;

    /* Start total timer */
    t_start = ctools_timer_seconds();

    /* Check arguments */
    if (args == NULL || strlen(args) == 0) {
        SF_error("csort: no sort variables specified\n");
        return 198;
    }

    /* put writes what an earlier hold kept; hold sorts and keeps the rows.
       Both lead the arguments (after a threads() token, which the
       dispatcher removes), as the command lifecycle reads them. */
    if (strncmp(args, "put", 3) == 0 && (args[3] == '\0' || args[3] == ' '))
        return csort_put(args + 3);
    /* release frees what hold kept, when put cannot follow (the dataset
       could not be grown back); the lifecycle has already freed it, and
       freeing nothing is not an error. */
    if (strncmp(args, "release", 7) == 0 && (args[7] == '\0' || args[7] == ' ')) {
        csort_cleanup_state();
        return 0;
    }
    const int hold = strncmp(args, "hold", 4) == 0 && (args[4] == '\0' || args[4] == ' ');
    csort_cleanup_state();
    SF_scal_save("_csort_held", 0.0);

    /* Parse sort variable indices from arguments */
    if (parse_sort_vars(args, &sort_vars, &nsort) != 0) {
        SF_error("csort: memory allocation failed\n");
        return 920;
    }

    if (nsort == 0) {
        SF_error("csort: no valid sort variables specified\n");
        free(sort_vars);
        return 198;
    }

    /* Parse algorithm option */
    algorithm = parse_algorithm(args);
    parse_fault_option(args);

    /* Get observation range and variable count from Stata */
    obs1 = SF_in1();
    size_t obs2 = SF_in2();
    nvars = SF_nvars();

    /* Validate every column before empty/ordered-input shortcuts. Loading
       short strL text is supported, but sorting cannot publish strL rows;
       whether the permutation is identity must not change that contract. */
    for (size_t v = 1; v <= nvars; v++) {
        if (SF_var_is_string((ST_int)v) && SF_var_is_strl((ST_int)v)) {
            SF_error("csort: strL I/O is unsupported; recast to str2045 when lossless\n");
            free(sort_vars);
            return ctools_stata_rc(STATA_ERR_UNSUPPORTED_TYPE);
        }
    }

    /* Handle empty dataset case - nothing to sort, return success */
    if (obs2 < obs1) {
        free(sort_vars);
        return 0;  /* Success - nothing to do */
    }

    if (nvars == 0) {
        SF_error("csort: no variables in dataset\n");
        free(sort_vars);
        return 2000;
    }

    /* Both paths need valid keys, each listed once: sorting by (x, x) is
       sorting by x, and the streaming path counts every key as a separate
       variable. Keep the first occurrence of each. */
    size_t nunique = 0;
    for (size_t k = 0; k < nsort; k++) {
        if (sort_vars[k] < 1 || (size_t)sort_vars[k] > nvars) {
            SF_error("csort: invalid sort variable index\n");
            free(sort_vars);
            return 198;
        }
        size_t prev = 0;
        while (prev < nunique && sort_vars[prev] != sort_vars[k]) prev++;
        if (prev == nunique) sort_vars[nunique++] = sort_vars[k];
    }
    nsort = nunique;

    /* Check for streaming mode option (returns -1 if nostream, 0 if auto, 1-16 for batch size) */
    int stream_batch_size = parse_stream_option(args);

    /* Auto-detect streaming mode from the memory the standard mode needs */
    if (stream_batch_size == 0) {
        if (csort_auto_stream(args, sort_vars, nsort, nvars, obs2 - obs1 + 1)) {
            int nthreads = ctools_get_max_threads();
            stream_batch_size = nthreads > 16 ? 16 : nthreads;
            if (stream_batch_size < 1) stream_batch_size = 1;
        }
    } else if (stream_batch_size == -1) {
        /* Explicit nostream: force standard mode */
        stream_batch_size = 0;
    }

    /* ================================================================
       MEMORY-EFFICIENT MODE: For large datasets with many columns
       Only loads key variables, streams permutation to non-keys
       ================================================================ */
    if (stream_batch_size > 0) {
        csort_stream_timings stream_timings = {0};

        /* Build array of all variable indices (1-based) */
        int *all_var_indices = (int *)malloc(nvars * sizeof(int));
        if (!all_var_indices) {
            SF_error("csort: memory allocation failed\n");
            free(sort_vars);
            return 920;
        }
        for (size_t j = 0; j < nvars; j++) {
            all_var_indices[j] = (int)(j + 1);
        }

        /* Parse string widths for streaming mode */
        int *strwidths = parse_string_widths(args, nvars);

        /* Call streaming sort with batch size */
        csort_stream_set_fault(csort_fault_var, csort_fault_row);
        rc = csort_stream_sort(sort_vars, nsort, all_var_indices, nvars,
                                algorithm, 0, stream_batch_size, strwidths,
                                &stream_timings);
        csort_stream_set_fault(0, 0);

        free(strwidths);
        free(all_var_indices);
        free(sort_vars);

        if (rc != STATA_OK) {
            snprintf(msg, sizeof(msg), "csort: streaming sort failed (error %d)\n", rc);
            SF_error(msg);
            return ctools_stata_rc(rc);
        }

        /* Calculate total time */
        t_end = ctools_timer_seconds();
        timer.total_time = t_end - t_start;

        /* Store timing results in Stata scalars for streaming mode */
        SF_scal_save("_csort_stream", 1.0);  /* Flag indicating streaming mode was used */
        SF_scal_save("_csort_time_load", stream_timings.load_keys_time);
        SF_scal_save("_csort_time_sort", stream_timings.sort_time);
        SF_scal_save("_csort_time_permute", stream_timings.permute_keys_time);
        SF_scal_save("_csort_time_store", stream_timings.store_keys_time);
        SF_scal_save("_csort_time_stream", stream_timings.stream_nonkeys_time);
        SF_scal_save("_csort_time_cleanup", 0.0);  /* Minimal cleanup in streaming mode */
        SF_scal_save("_csort_time_total", timer.total_time);

        /* Store thread diagnostics */
        CTOOLS_SAVE_THREAD_INFO("_csort");

        return 0;
    }

    /* ================================================================
       STANDARD MODE: Load all data, sort, store
       ================================================================ */

    /* Whole observations move fastest row by row. Datasets that cannot be
       staged that way (strings without a usable width) and failures
       before any write continue with the column transport below. */
    {
        int modified = 0;
        int *strwidths = parse_string_widths(args, nvars);
        rc = csort_rowstaged(strwidths, sort_vars, nsort, algorithm, obs1, obs2 - obs1 + 1,
                             nvars, hold, &timer, &modified);
        free(strwidths);
        if (rc == STATA_OK) {
            free(sort_vars);
            timer.total_time = ctools_timer_seconds() - t_start;
            if (csort_hold.held) SF_scal_save("_csort_held", 1.0);
            SF_scal_save("_csort_stream", 0.0);
            SF_scal_save("_csort_time_load", timer.load_time);
            SF_scal_save("_csort_time_sort", timer.sort_time);
            SF_scal_save("_csort_time_permute", 0.0);
            SF_scal_save("_csort_time_store", timer.store_time);
            SF_scal_save("_csort_time_stream", 0.0);
            SF_scal_save("_csort_time_cleanup", 0.0);
            SF_scal_save("_csort_time_total", timer.total_time);
            CTOOLS_SAVE_THREAD_INFO("_csort");
            return 0;
        }
        if (modified || (rc != STATA_ERR_UNSUPPORTED_TYPE && rc != STATA_ERR_MEMORY)) {
            snprintf(msg, sizeof(msg), "csort: sort failed (error %d)\n", rc);
            SF_error(msg);
            free(sort_vars);
            return ctools_stata_rc(rc);
        }
        timer.load_time = timer.sort_time = timer.store_time = 0.0;
    }

    /* ================================================================
       PHASE 1: Load data from Stata to C
       ================================================================ */
    timer.load_time = ctools_timer_seconds();

    /* ctools_data_load auto-detects string widths from the __ctools_strw
       Stata local (set by _ctools_strw.ado) for flat buffer optimization. */
    rc = ctools_data_load(&filtered, NULL, 0, 0, 0, CTOOLS_LOAD_SKIP_IF);

    timer.load_time = ctools_timer_seconds() - timer.load_time;

    if (rc != STATA_OK) {
        snprintf(msg, sizeof(msg), "csort: failed to load data (error %d)\n", rc);
        SF_error(msg);
        ctools_filtered_data_free(&filtered);
        free(sort_vars);
        return ctools_stata_rc(rc);
    }

    /* ================================================================
       PHASE 2: Sort the data
       ================================================================ */

    timer.sort_time = ctools_timer_seconds();
    double t_permute = 0.0;  /* Permutation time */

    /* Call unified sort dispatcher (computes sort_order only) */
    int identity = 0;
    rc = csort_compute_order(&filtered.data, sort_vars, nsort, algorithm, &identity);

    /* Record sort computation time */
    timer.sort_time = ctools_timer_seconds() - timer.sort_time;

    /* Apply the order while storing, avoiding full-column permutation buffers. */

    if (rc != STATA_OK) {
        snprintf(msg, sizeof(msg), "csort: sort failed (error %d)\n", rc);
        SF_error(msg);
        ctools_filtered_data_free(&filtered);
        free(sort_vars);
        return ctools_stata_rc(rc);
    }


    /* ================================================================
       PHASE 3: Transfer sorted data back to Stata
       ================================================================ */
    if (!identity) {
        timer.store_time = ctools_timer_seconds();
        rc = ctools_data_store_sorted(&filtered.data, obs1);
        if (rc == STATA_OK && csort_fault_var) rc = STATA_ERR_STATA_WRITE;
        timer.store_time = ctools_timer_seconds() - timer.store_time;
    }

    if (rc != STATA_OK) {
        snprintf(msg, sizeof(msg), "csort: failed to store data (error %d)\n", rc);
        SF_error(msg);
        /* Columns are still in their original order: the permutation was
         * applied only by the store. Undo writes before releasing that copy. */
        if (ctools_data_store(&filtered.data, obs1) != STATA_OK)
            SF_error("csort: could not restore the original observations\n");
        ctools_filtered_data_free(&filtered);
        free(sort_vars);
        return ctools_stata_rc(rc);
    }

    /* Clean up C memory (this can be slow for large datasets!) */
    double t_cleanup = ctools_timer_seconds();
    ctools_filtered_data_release(&filtered);
    free(sort_vars);
    t_cleanup = ctools_timer_seconds() - t_cleanup;

    /* Calculate total time (AFTER cleanup, so it's fully accounted) */
    t_end = ctools_timer_seconds();
    timer.total_time = t_end - t_start;

    /* Store timing results in Stata scalars (standard mode) */
    SF_scal_save("_csort_stream", 0.0);  /* Flag indicating standard mode was used */
    SF_scal_save("_csort_time_load", timer.load_time);
    SF_scal_save("_csort_time_sort", timer.sort_time);
    SF_scal_save("_csort_time_permute", t_permute);
    SF_scal_save("_csort_time_store", timer.store_time);
    SF_scal_save("_csort_time_stream", 0.0);  /* No streaming in standard mode */
    SF_scal_save("_csort_time_cleanup", t_cleanup);
    SF_scal_save("_csort_time_total", timer.total_time);

    /* Store thread diagnostics */
    CTOOLS_SAVE_THREAD_INFO("_csort");

    return 0;
}
