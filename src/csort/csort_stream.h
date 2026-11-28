/*
    csort_stream.h
    Streaming permutation for memory-efficient sorting

    This module implements a memory-efficient alternative to the standard
    load-all → sort → permute-all → store-all approach. Instead:

    1. Load ONLY key variables into C memory
    2. Sort keys to produce permutation array
    3. Apply permutation to keys in C memory (they're already loaded)
    4. Write sorted keys back to Stata
    5. Stream-permute non-key variables in blocks:
       - For each output block, gather required source rows
       - Read from Stata, permute in buffer, write back to Stata
       - Memory: O(block_size × num_non_key_vars) per block

    Memory Comparison (10M obs, 3 keys, 97 non-key vars):
    - Standard approach: ~8 GB (all data) + permutation overhead
    - Streaming approach: ~240 MB (keys only) + ~50 MB (per block buffer)

    Trade-offs:
    - Pros: Dramatically reduced memory footprint
    - Cons: Non-key variables read twice (once for each source position)
            Random access to Stata data has overhead

    Best for:
    - Large datasets where memory is constrained
    - Sorting on few key variables with many non-key variables
    - Datasets too large to fit in memory with standard approach
*/

#ifndef CSORT_STREAM_H
#define CSORT_STREAM_H

#include <stddef.h>
#include <stdint.h>
#include "ctools_types.h"

/* ============================================================================
   Configuration
   ============================================================================ */

/*
    Default block size for streaming permutation.
    Larger blocks = fewer passes, better amortization of overhead
    Smaller blocks = less memory usage

    64K observations is a good balance:
    - 64K × 100 vars × 8 bytes = ~50 MB per block
    - Small enough to fit in L3 cache for many systems
*/
#define CSORT_STREAM_DEFAULT_BLOCK_SIZE (64 * 1024)

/* ============================================================================
   Types
   ============================================================================ */

/*
    Timing breakdown for streaming sort operations.
*/
typedef struct {
    double load_keys_time;      /* Time to load key variables */
    double sort_time;           /* Time for sort algorithm */
    double permute_keys_time;   /* Time to permute key variables in C */
    double store_keys_time;     /* Time to write sorted keys to Stata */
    double stream_nonkeys_time; /* Time to stream-permute non-key variables (total) */
    /* Detailed breakdown of stream_nonkeys_time: */
    double stream_build_inv_time;   /* Time to build inverse permutation */
    double stream_scatter_time;     /* Time for Phase 1: read Stata + scatter to buffer */
    double stream_writeback_time;   /* Time for Phase 2: write buffer back to Stata */
    double stream_string_time;      /* Time for string variable processing */
    double total_time;          /* Total wall-clock time */
    size_t num_blocks;          /* Number of blocks processed */
    size_t block_size;          /* Actual block size used */
    size_t n_numeric_vars;      /* Number of numeric non-key variables */
    size_t n_string_vars;       /* Number of string non-key variables */
} csort_stream_timings;

/* ============================================================================
   Streaming Sort API
   ============================================================================ */

/*
    Perform a memory-efficient streaming sort.

    This is the main entry point for streaming sort. It:
    1. Loads only key variables
    2. Sorts to produce permutation
    3. Applies permutation to keys and writes them back
    4. Streams permutation to non-key variables in blocks

    @param key_var_indices   [in] 1-based Stata indices of key variables (sort columns)
    @param nkeys             [in] Number of key variables
    @param all_var_indices   [in] 1-based Stata indices of ALL variables in dataset
    @param nvars             [in] Total number of variables
    @param algorithm         [in] Sort algorithm to use
    @param block_size        [in] Block size for streaming (0 = use default)
    @param vars_per_batch    [in] Number of variables to process at a time (1-16)
    @param str_widths        [in] Array of string widths per variable (0=numeric), or NULL
    @param timings           [out] Optional timing breakdown (can be NULL)

    @return STATA_OK on success, error code otherwise. On any failure every
            variable is back in its original rows (see Rollback in
            csort_stream.c); if that restore itself fails, an error message
            says the data may be inconsistent.
*/
stata_retcode csort_stream_sort(
    int *key_var_indices,
    size_t nkeys,
    int *all_var_indices,
    size_t nvars,
    sort_algorithm_t algorithm,
    size_t block_size,
    int vars_per_batch,
    const int *str_widths,
    csort_stream_timings *timings
);

/* ============================================================================
   Internal Functions (exposed for testing)
   ============================================================================ */

/*
    Apply permutation to non-key variables using variable-at-a-time approach.

    Every buffer is allocated before the first write to Stata (a pool of
    O(nobs) buffers, one per variable in a numeric batch or per string
    worker, reused across variables), so STATA_ERR_MEMORY leaves the
    variables untouched. Then for each non-key variable (parallelized with
    OpenMP):
      1. Read all values in permuted order: buffer[i] = Stata[perm[i]]
      2. Write all values back: Stata[i] = buffer[i]

    This avoids the read-after-write hazard of block-based streaming.
    csort_stream_sort performs the same allocation before it writes the keys.
    An SPI error after earlier variables were permuted puts every variable
    back in its original rows before the error is returned.

    @param perm              [in] Permutation array (sorted_idx -> original_idx)
    @param nobs              [in] Number of observations
    @param nonkey_var_indices[in] 1-based Stata indices of non-key variables
    @param nvars_nonkey      [in] Number of non-key variables
    @param obs_map           [in] Maps filtered index to 1-based Stata obs
    @param block_size        [in] Unused (kept for API compatibility)
    @param vars_per_batch    [in] Number of variables to process at a time (1-16)
    @param nonkey_str_widths [in] String widths for nonkey vars (0=numeric), or NULL
    @param timings           [out] Optional timing breakdown (can be NULL)

    @return STATA_OK on success, error code otherwise
*/
stata_retcode csort_stream_apply_permutation(
    const perm_idx_t *perm,
    size_t nobs,
    int *nonkey_var_indices,
    size_t nvars_nonkey,
    const perm_idx_t *obs_map,
    size_t block_size,
    int vars_per_batch,
    const int *nonkey_str_widths,
    csort_stream_timings *timings
);

/*
    Validation hook: the store of plugin variable var fails after its first
    row output rows are written (var 0 turns it off). csort_main sets it from
    the plugin argument fault=<var>:<row> and clears it after the call.
*/
void csort_stream_set_fault(int var, size_t row);

#endif /* CSORT_STREAM_H */
