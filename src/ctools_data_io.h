#ifndef CTOOLS_DATA_IO_H
#define CTOOLS_DATA_IO_H
#include "ctools_data.h"

/* ---------------------------------------------------------------------------
   Data I/O Operations
   --------------------------------------------------------------------------- */

// Write all variables from C memory back to Stata
stata_retcode ctools_data_store(stata_data *data, size_t obs1);

// Write in data->sort_order without copying/permuting the loaded columns.
// Leaves both the columns and sort_order unchanged.
stata_retcode ctools_data_store_sorted(stata_data *data, size_t obs1);

// Write variables from C memory to specified Stata variable indices
// var_indices[j] is the 1-based Stata variable index for data->vars[j]
stata_retcode ctools_data_store_selective(stata_data *data, int *var_indices, size_t nvars,
                                          size_t obs1);

// Store with the transport chosen from the columns and rows: row-parallel for one variable, row
// tiles where every column can be tiled, else one column per worker
// var_indices == NULL → sequential 1..data->nvars
stata_retcode ctools_data_store_ex(stata_data *data, int *var_indices, size_t nvars, size_t obs1);

// Only the transport tests call this; commands write staged rows (ctools_rowstage.h).
// Write specific output variable values to Stata using a source row mapping
// For each output row i, reads from source_rows[i] (0-based, -1 = missing)
// var_idx: 1-based Stata variable index
// Handles both numeric and string variables
stata_retcode ctools_stream_var_permuted(int var_idx, int64_t *source_rows, size_t output_nobs,
                                         size_t obs1);

/* Allocate an identity permutation when data->sort_order is NULL. */
stata_retcode ctools_data_ensure_sort_order(stata_data *data);

/* ---------------------------------------------------------------------------
   Filtered Data Loading

   Unified data loading with if/in filtering at load time. Eliminates per-command
   filtering code and reduces memory allocation to only filtered observations.
   --------------------------------------------------------------------------- */

/*
    Filtered dataset structure.

    Contains the standard stata_data plus observation mapping for write-back.
    Memory is allocated only for N_filtered observations, not the full in-range.

    Usage:
    1. Call ctools_data_load() to load only observations passing SF_ifobs()
    2. Access data directly: fd.data.vars[k].data.dbl[i] (no indirection needed)
    3. For write-back: ctools_store_filtered(values, N, var_idx, fd.obs_map)
    4. Call ctools_filtered_data_free() when done
*/
typedef struct
{
    stata_data data;     /* Standard data structure (N = N_filtered) */
    perm_idx_t *obs_map; /* obs_map[i] = 1-based Stata obs for filtered index i */
    size_t n_range;      /* Original range size (before filtering) */
    int was_filtered;    /* 1 if any filtering occurred, 0 if identity */
} ctools_filtered_data;

/*
    Initialize filtered data structure to safe empty state.
    Sets all pointers to NULL, all counts to 0.
*/
void ctools_filtered_data_init(ctools_filtered_data *fd);

/*
    Free all memory associated with filtered data.
    Safe to call multiple times; resets structure to empty state.
*/
void ctools_filtered_data_free(ctools_filtered_data *fd);

/*
    As ctools_filtered_data_free, but at a command's final cleanup inside a
    release session the memory is returned by the helper thread after the
    plugin call (ctools_release.h). Resets the structure either way.
*/
void ctools_filtered_data_release(ctools_filtered_data *fd);

/*
    Flags for ctools_data_load()
*/
#define CTOOLS_LOAD_CHECK_IF 0x00      /* Default: check SF_ifobs for each observation */
#define CTOOLS_LOAD_SKIP_IF 0x01       /* Skip SF_ifobs checks, assume all observations pass */
#define CTOOLS_LOAD_NO_SORT_ORDER 0x02 /* Omit the initial identity permutation */
#define CTOOLS_LOAD_MARKER 0x04        /* Select by a sample marker, the last plugin variable */
#define CTOOLS_LOAD_ROW_TILES 0x08     /* Read every variable of a tile of rows together (one pass over the
                                          Stata observations) whenever the columns can be tiled (string
                                          widths known, no strL). Loads from 2 variables and 200,000
                                          selected rows do so without the flag; it matters only in builds
                                          with IO_AUTO_TILES 0 */
#define CTOOLS_LOAD_FILL_MARKER 0x10   /* With SKIP_IF: write 1 to the last plugin variable, a numeric
                                          sample marker the wrapper did not fill, on every observation of
                                          the in-range (in the row tiles when the load takes them) */
#define CTOOLS_LOAD_SMALL_TILES 0x20   /* Also tile short loads and single columns with enough chunks. */

/*
    Load variables with if/in filtering applied at load time.

    This is the PRIMARY data loading function for ctools. It handles:
    - Selective loading of specific variables
    - "Load all" mode when var_indices is NULL
    - If/in filtering at load time (or skip with CTOOLS_LOAD_SKIP_IF)

    Only the selected observations take memory (O(N_filtered × K)). They are
    counted and mapped first, then loaded; with a marker both can happen in
    one pass over Stata's records.

    Special modes:
    - If var_indices is NULL: loads ALL variables
    - If CTOOLS_LOAD_SKIP_IF flag is set: skips SF_ifobs() checks entirely
    - If CTOOLS_LOAD_MARKER is set (without SKIP_IF): the last plugin variable,
      SF_nvars(), is a numeric sample marker such as the ado's touse, passed
      in place of `if touse'. Observations of the in-range where it is nonzero
      are selected, as `if marker' selects them (missing counts as nonzero).
      The marker is read in parallel, where SF_ifobs() costs one serial SPI
      call per observation. Load-all mode leaves the marker out.
    - If CTOOLS_LOAD_NO_SORT_ORDER is set: leaves data.sort_order NULL.
      Call ctools_data_ensure_sort_order before sorting if an order is needed later.
      Without this flag the identity sort_order is always populated.

    @param result       [out] Filtered data structure to populate (caller frees)
    @param var_indices  [in]  Array of 1-based Stata variable indices to load,
                              or NULL to load all variables
    @param nvars        [in]  Number of variables (ignored if var_indices is NULL)
    @param obs_start    [in]  First observation (1-based), 0 = use SF_in1()
    @param obs_end      [in]  Last observation (1-based), 0 = use SF_in2()
    @param flags        [in]  CTOOLS_LOAD_CHECK_IF (0), CTOOLS_LOAD_SKIP_IF or
                              CTOOLS_LOAD_MARKER, with any of
                              CTOOLS_LOAD_NO_SORT_ORDER, CTOOLS_LOAD_ROW_TILES, CTOOLS_LOAD_SMALL_TILES
                              and CTOOLS_LOAD_FILL_MARKER

    @return STATA_OK on success, or:
            STATA_ERR_INVALID_INPUT if result is NULL
            STATA_ERR_MEMORY on allocation failure
*/
stata_retcode ctools_data_load(ctools_filtered_data *result, int *var_indices, size_t nvars,
                               size_t obs_start, size_t obs_end, int flags);

/*
    How a load chooses its rows while it reads them: pick() writes the numbers
    of the observations first .. first + len - 1 that count, ascending, to sel
    and returns how many, or -1 when a read failed. The loading threads call
    it, each with a work space of its own from begin() (NULL: no memory),
    which end() frees. ctools_condition.h has one for an if condition.
*/
typedef struct
{
    const void *what;
    void *(*begin)(const void *what);
    ptrdiff_t (*pick)(const void *what, void *space, int first, size_t len, perm_idx_t *sel);
    void (*end)(void *space);
} ctools_row_picker;

/*
    ctools_data_load() with the sample given by picker in place of a marker
    variable: each tile of observations picks its rows and then reads their
    variables. The in-range is the plugin call's. No sort order.

    STATA_ERR_UNSUPPORTED_TYPE, with nothing loaded and no message, when a
    string column has no width hint or is a strL: mark the sample and load
    with CTOOLS_LOAD_MARKER.
*/
stata_retcode ctools_data_load_picked(ctools_filtered_data *result, int *var_indices, size_t nvars,
                                      const ctools_row_picker *picker);

/*
    Resolve the if/in selection without loading variables.

    Fills result->obs_map, n_range and was_filtered, and sets
    result->data.nobs to the number of selected observations (no variables
    are allocated). Free with ctools_filtered_data_free().
*/
stata_retcode ctools_data_select(ctools_filtered_data *result, size_t obs_start, size_t obs_end,
                                 int flags);

/* Streaming readers can use an implicit map for a contiguous in range.
 * With SKIP_IF, obs_map stays NULL and first is the first Stata observation.
 * Otherwise the ordinary selection owns its map. Free either selection with
 * ctools_filtered_data_free(). */
stata_retcode ctools_data_select_stream(ctools_filtered_data *result, int flags, size_t *first);

static inline perm_idx_t ctools_stream_obs(const perm_idx_t *map, size_t first, size_t row)
{
    return map ? map[row] : (perm_idx_t)(first + row);
}

/* Load a batch of a stream without repeating selection. The caller supplies
 * the batch's first observation or a pointer to its first map entry. The
 * loader borrows map only for this call. The result owns the data columns
 * and has neither an observation map nor a sort order. */
stata_retcode ctools_data_load_batch(ctools_filtered_data *result, int *var_indices, size_t nvars,
                                     perm_idx_t *map, size_t first, size_t nobs);

/*
    Extended data load with string width hints for flat buffer optimization.

    Same as ctools_data_load but accepts an optional array of string variable
    widths. When provided, string variables are loaded into contiguous flat
    buffers (one SF_sdata read per observation, no arena overhead) instead
    of the default arena path (strlen + memcpy + atomic CAS per string).

    @param str_widths   [in]  Array indexed by plugin-visible variable index - 1
                              (e.g. 17 for str17, 0 for numeric/unknown/strL).
                              Array length must be SF_nvars(), including when
                              var_indices selects or reorders a subset.
                              NULL = auto-detect the caller width macro; if
                              unavailable, use the default arena path.

    All other parameters are identical to ctools_data_load.
*/
stata_retcode ctools_data_load_ex(ctools_filtered_data *result, int *var_indices, size_t nvars,
                                  size_t obs_start, size_t obs_end, int flags,
                                  const int *str_widths);

/*
    Write filtered variable values back to Stata using obs_map.

    For each filtered index i, writes values[i] to Stata observation obs_map[i].
    This enables write-back after processing without maintaining full-range arrays.

    @param values       [in] Array of values to store (length n_filtered)
    @param n_filtered   [in] Number of filtered observations
    @param var_idx      [in] 1-based Stata variable index to store to
    @param obs_map      [in] Observation mapping from filtered to Stata indices

    @return STATA_OK on success, STATA_ERR_INVALID_INPUT if parameters invalid
*/
stata_retcode ctools_store_filtered(double *values, size_t n_filtered, int var_idx,
                                    perm_idx_t *obs_map);

/*
    ctools_store_filtered without the error message, for calls on OpenMP
    workers (SF_error must run on Stata's thread). Pass the region's
    result to ctools_store_filtered_report() after the region.
*/
stata_retcode ctools_store_filtered_quiet(double *values, size_t n_filtered, int var_idx,
                                          perm_idx_t *obs_map);
/* Prints the write-failure message for a failed store and returns rc */
stata_retcode ctools_store_filtered_report(stata_retcode rc);

/*
    Row-parallel store for a single numeric variable.
    Skips per-element bounds checks (obs_map is trusted).

    @param values       [in] Array of values to store (length n_filtered)
    @param n_filtered   [in] Number of filtered observations
    @param var_idx      [in] 1-based Stata variable index to store to
    @param obs_map      [in] Observation mapping from filtered to Stata indices
*/
stata_retcode ctools_store_filtered_rowpar(double *values, size_t n_filtered, int var_idx,
                                           perm_idx_t *obs_map);

/*
    Several filtered numeric columns in one pass over Stata's records.

    For each filtered row i and column j, writes columns[j][i] * scale[j] to
    variable var_idx[j] at observation obs_map[i] (scale NULL: unscaled; a
    NULL column is the constant scale[j], or 1). Workers own contiguous row
    ranges and write every column of a tile of rows before the next tile, so
    each record is fetched once for all of its outputs instead of once per
    column, which is what bounds a one-column-at-a-time store.

    With fill_rows > 0 every observation 1..fill_rows is written: the rows
    not in obs_map get fill[j] (fill NULL: missing). Variables may then be
    created without filling them (st_addvar's nofill).

    obs_map must be strictly increasing (checked before any write). A value
    that is not storable (missing, infinite or NaN after scaling) is written
    as missing and reported through *unstorable (may be NULL).
*/
stata_retcode ctools_store_filtered_cols(const double *const *columns, const double *scale,
                                         const double *fill, const int *var_idx, size_t ncols,
                                         size_t n_filtered, const perm_idx_t *obs_map,
                                         size_t fill_rows, int *unstorable);

/*
    Write filtered string values back to Stata using obs_map.

    @param strings      [in] Array of strings to store (length n_filtered)
    @param n_filtered   [in] Number of filtered observations
    @param var_idx      [in] 1-based Stata variable index to store to
    @param obs_map      [in] Observation mapping from filtered to Stata indices

    @return STATA_OK on success, STATA_ERR_INVALID_INPUT if parameters invalid
*/
stata_retcode ctools_store_filtered_str(char **strings, size_t n_filtered, int var_idx,
                                        perm_idx_t *obs_map);

/*
    1 when the loaders can read observation obs of strL variable var_idx: text
    of at most 2,045 bytes. Every load refuses binary values and longer text
    (error 109), so the ado files check first and give such keys numbers of
    their own (_ctools_strlkey.ado).
*/
int ctools_io_strl_readable(int var_idx, int obs);

#endif /* CTOOLS_DATA_IO_H */
