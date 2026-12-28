#ifndef CRANGESTAT_INTERNAL_H
#define CRANGESTAT_INTERNAL_H
/*
    crangestat_impl.c
    High-performance range statistics for Stata

    Performance optimizations:
    - Parallel IPS4o sort (via ctools infrastructure)
    - Binary search for O(log n) window finding
    - Run-length optimization: same-key observations share results
    - Single-pass statistics without data copying
    - SIMD-accelerated window statistics
    - Small group batching to reduce parallel overhead
    - OpenMP parallelization across observations/runs

    Author: ctools project
    License: MIT
*/

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <stdint.h>
#include <math.h>
#include <float.h>

#ifdef _OPENMP
#include <omp.h>
#endif

/* Checked SPI writes resolve positions in the plugin varlist, even after
 * estimation has introduced internal Stata variables. */
#define SD_SAFEMODE
#include "stplugin.h"
#include "ctools_simd.h"
#include "ctools_types.h"
#include "ctools_parse.h"
#include "ctools_config.h"
#include "ctools_runtime.h"
#include "ctools_order.h"
#include "ctools_select.h"

#define CRANGESTAT_MODULE "crangestat"

/* Thresholds for optimizations */
#define CRANGESTAT_RUN_OPT_THRESHOLD 1000    /* Min group size for run optimization */
#define CRANGESTAT_PARALLEL_THRESHOLD 10000  /* Min work for parallelization */
#define CRANGESTAT_PARALLEL_GROUPS_MIN 8     /* Min groups for cross-group parallelism */
#define CRANGESTAT_SMALL_GROUP_THRESHOLD 500 /* Max avg group size for cross-group parallelism */
#define CRANGESTAT_PREFIX_SUM_THRESHOLD 64   /* Min window size to use prefix sums */
#define CRANGESTAT_SPARSE_TABLE_LOG 20       /* Max log2(n) for sparse table */
/* min/max use a sparse table only in by-groups whose windows average at
 * least this many rows; narrower windows are scanned */
#define CRANGESTAT_SPARSE_MIN_WINDOW 64

/* A centered prefix can hide cancellation even if both endpoints have
 * small totals. Cauchy-Schwarz bounds the absolute sum of its terms from
 * the sum of squares and total weight (count for unweighted windows).
 * Recompute sums and means directly if half the precision may be lost. */
static inline int crangestat_unstable_total(double total, double scale, double sq_a, double sq_b,
                                           double weight_a, double weight_b)
{
    if (!isfinite(total) || (sq_b == 0.0 && fabs(total) < sqrt(DBL_MIN)))
        return 1;
    scale += sqrt(sq_b) * sqrt(weight_b) + sqrt(sq_a) * sqrt(weight_a);
    return !isfinite(scale) || fabs(total) <= sqrt(DBL_EPSILON) * scale;
}

/* Statistics identifiers */
typedef enum
{
    STAT_COUNT = 0,
    STAT_MEAN,
    STAT_SUM,
    STAT_MIN,
    STAT_MAX,
    STAT_SD,
    STAT_VARIANCE,
    STAT_MEDIAN,
    STAT_IQR,
    STAT_FIRST,
    STAT_LAST,
    STAT_FIRSTNM,
    STAT_LASTNM,
    STAT_P1,
    STAT_P5,
    STAT_P10,
    STAT_P25,
    STAT_P75,
    STAT_P90,
    STAT_P95,
    STAT_P99,
    STAT_SKEWNESS,
    STAT_KURTOSIS,
    STAT_OBS,     /* rows in the window, as rangestat's obs */
    STAT_MISSING, /* rows in the window minus nonmissing values (self counts under excludeself) */
    STAT_RAWCOUNT, /* nonmissing values, unweighted: casewise's hidden count with weights */
    STAT_COUNT_ALL /* Total number of statistic types */
} stat_type;

/* Computed overflow is Stata missing, never an IEEE NaN/Inf or a number in
 * Stata's reserved missing range. Endpoint statistics preserve .a-.z. */
static inline double crangestat_stata_value(stat_type type, double value)
{
    if (!isfinite(value) || value <= -SV_missval)
        return SV_missval;
    if (value >= SV_missval && type != STAT_FIRST && type != STAT_LAST)
        return SV_missval;
    return value;
}

/* Configuration */
typedef struct
{
    int exclude_self;
    int verbose;
    double interval_low;  /* Offset for low bound (can be . for -inf) */
    double interval_high; /* Offset for high bound (can be . for +inf) */
    int low_is_missing;   /* 1 if low bound is . (meaning -infinity) */
    int high_is_missing;  /* 1 if high bound is . (meaning +infinity) */
    int var_bounds;       /* 1: bounds per observation, from two extra sources */
    int low_src;          /* 0-based source holding the low bounds */
    int high_src;         /* 0-based source holding the high bounds */
} crangestat_config;

/* Stata computes scalar offsets in a double variable. Positive values in the
 * missing range and IEEE overflow become missing/unbounded. Finite negative
 * values below -SV_missval remain valid Stata expression results. */
static inline double crangestat_interval_bound(double key, double offset,
                                               int unbounded, int upper)
{
    double value = key + offset;
    if (unbounded || !isfinite(value) || value >= SV_missval)
        return upper ? DBL_MAX : -DBL_MAX;
    return value;
}

/* Statistic specification */
typedef struct
{
    stat_type type;
    int source_var_idx; /* Index into loaded source variables */
    int result_var_idx; /* 1-based Stata variable index for result */
} stat_spec;

/* ===========================================================================
   Binary search for window boundaries
   =========================================================================== */

/* Find first index where key[i] >= target */

/* Find first index where key[i] > target */

/* ===========================================================================
   Quickselect for median/percentiles (shared ctools_quickselect_double,
   which stays O(n) on tied windows)
   =========================================================================== */

/* ===========================================================================
   Group detection
   =========================================================================== */

typedef struct
{
    size_t start;
    size_t count;
} group_info;

/* ===========================================================================
   Prefix Sum Arrays for O(1) Range Queries

   For sum, count, mean, sd, variance, we precompute prefix sums:
   - prefix_sum[i] = sum of data[0..i-1] (exclusive end)
   - prefix_sum2[i] = sum of data[0..i-1]^2
   - prefix_count[i] = count of non-missing in [0..i-1]

   Range query: sum[a..b) = prefix[b] - prefix[a]
   With excludeself: subtract self contribution
   =========================================================================== */

typedef struct
{
    double *prefix_sum;   /* Prefix sums: prefix_sum[i] = sum of [0,i) */
    double *prefix_sum2;  /* Prefix sum of squares */
    size_t *prefix_count; /* Prefix count of non-missing */
    size_t nobs;
    double origin; /* Center moments before accumulating squares. */
} prefix_arrays;

/* Build prefix arrays for a source variable within a group */

/* Query sum for range [win_start, win_end) within group starting at g_start */

/* ===========================================================================
   Sparse Table for O(1) Range Min/Max Queries

   sparse_min[i][j] = min of range [i, i + 2^j)
   sparse_max[i][j] = max of range [i, i + 2^j)

   Query [l, r]: k = log2(r - l), answer = min(sparse[l][k], sparse[r - 2^k][k])
   =========================================================================== */

typedef struct
{
    double **sparse_min; /* sparse_min[i][j] = min of [i, i + 2^j) */
    double **sparse_max; /* sparse_max[i][j] = max of [i, i + 2^j) */
    int *log_table;      /* Precomputed log2 values */
    size_t nobs;
    int max_log;
} sparse_table;

/* Build sparse table for range min/max queries */

/* Query range min for [l, r) - l and r are group-relative.
 * Levels stop at max_log to bound memory, so a range longer than
 * 2^(max_log+1) is covered by several top-level blocks; shorter ranges use
 * the usual two overlapping blocks. */

/* Query range max for [l, r) - l and r are group-relative (see query_range_min) */

/* Free sparse table */

/* Allocate sparse table buffers without filling data.
 * max_count is the maximum group size; actual groups may be smaller.
 * Returns 0 on success, -1 on allocation failure. */

/* Rebuild sparse table data for a specific group using pre-allocated buffers.
 * st must have been allocated with alloc_sparse_table(st, max_count) where
 * max_count >= count. Pointer stride remains max_count (the allocation capacity).
 * Only count entries per level are meaningful; queries must use indices < count. */

/* ===========================================================================
   Statistics computation for a window
   =========================================================================== */

/* Check if stat type needs work array (percentiles, etc.) */

/* Check if stat can use O(1) prefix sum queries */

/* Check if stat can use O(1) sparse table queries */

/* Two-pass centered moments for small windows and ill-conditioned prefix
 * differences. Long double helps on platforms where it exceeds double precision. */

/*
    compute_stat_with_prefix - O(1) stat computation using prefix sums

    For count, sum, mean, sd, variance, this is O(1) instead of O(window_size)!
    This is a massive speedup for large windows.
*/

/*
    compute_minmax_with_sparse - O(1) min/max using sparse table

    For min/max without excludeself, this is O(1) instead of O(window_size)!
    With excludeself, we check if result equals self and rescan if needed.
*/

/* SIMD-accelerated sum for window statistics */

/* Compute simple statistics directly without copying to work array */

/* Compute statistics that need work array (percentiles, etc.) */

/* ===========================================================================
   Argument parsing
   =========================================================================== */

/* ===========================================================================
   Main Entry Point
   =========================================================================== */

/* Private kernels: caller owns samples, workspaces and output buffers.
 * Matching/window traversal preserve stable order and existing definitions. */
size_t crangestat_lower_bound(const double *key, size_t start, size_t end, double target);
size_t crangestat_upper_bound(const double *key, size_t start, size_t end, double target);

/* Complete-case multivariate statistics. The caller initializes all results
 * to missing. EMPTY means no window produced the full set of columns.
 * REPAIR requests a reference calculation only for rows marked with -1. */
typedef enum
{
    CRS_MULTI_EMPTY = 0,
    CRS_MULTI_OK,
    CRS_MULTI_REPAIR,
    CRS_MULTI_NOMEM
} crangestat_multi_status;
crangestat_multi_status crangestat_pairs(const double *key, const double *x, const double *y,
                                         const group_info *groups, size_t ngroups,
                                         const crangestat_config *cfg, const double *lows,
                                         const double *highs, const uint32_t *classes,
                                         int corr, int threads, double *counts, double *values);
crangestat_multi_status crangestat_reg(const double *key, double *const *src, size_t k,
                                       const group_info *groups, size_t ngroups,
                                       const crangestat_config *cfg, const double *lows,
                                       const double *highs, const uint32_t *classes,
                                       int threads, double **results);

/* Window of observation i when the bounds come from variables (rangestat's
 * interval(key lowvar highvar)): the keys in [low, high], where a missing
 * low is unbounded below and a missing high unbounded above, as inrange().
 * A low above the high gives an empty window. */
static inline void crangestat_var_window(const double *key, size_t g_start, size_t g_end,
                                         double low, double high,
                                         size_t *win_start, size_t *win_end)
{
    if (low >= SV_missval) low = -DBL_MAX;
    if (high >= SV_missval) high = DBL_MAX;
    *win_start = crangestat_lower_bound(key, g_start, g_end, low);
    *win_end = crangestat_upper_bound(key, g_start, g_end, high);
    if (*win_end < *win_start) *win_end = *win_start;
}
double crangestat_compute_percentile(double *work, size_t n, double pctl);
/* Whether the windows of the rows [start, end) of a by-group (those with a
 * key, sorted by it) average at least CRANGESTAT_SPARSE_MIN_WINDOW rows,
 * from up to 64 rows spread over the group. lows/highs are the bound
 * sources under var_bounds (else unused). */
int crangestat_windows_wide(const double *key, size_t start, size_t end,
                            const crangestat_config *cfg, const double *lows,
                            const double *highs);
void crangestat_build_prefix_arrays(const double *data, size_t start, size_t count,
                                    prefix_arrays *pa);
void crangestat_query_prefix_sums(const prefix_arrays *pa, size_t g_start, size_t win_start,
                                  size_t win_end, double *out_sum, double *out_sum2,
                                  size_t *out_count);
int crangestat_build_sparse_table(const double *data, size_t start, size_t count, sparse_table *st,
                                  const double miss);
double crangestat_query_range_min(const sparse_table *st, size_t l, size_t r);
double crangestat_query_range_max(const sparse_table *st, size_t l, size_t r);
void crangestat_free_sparse_table(sparse_table *st);
int crangestat_alloc_sparse_table(sparse_table *st, size_t max_count);
void crangestat_rebuild_sparse_table(sparse_table *st, const double *data, size_t start,
                                     size_t count, double miss);
int crangestat_stat_needs_work_array(stat_type type);
int crangestat_stat_uses_prefix_sums(stat_type type);
int crangestat_stat_uses_sparse_table(stat_type type);
double crangestat_stable_window_variance(const double *data, size_t start, size_t end, size_t self,
                                         int exclude_self);
double crangestat_compute_stat_with_prefix(stat_type type, const prefix_arrays *pa,
                                           const double *data, size_t g_start, size_t win_start,
                                           size_t win_end, size_t self_idx, int exclude_self);
double crangestat_compute_minmax_with_sparse(stat_type type, const sparse_table *st,
                                             const double *data, size_t g_start, size_t win_start,
                                             size_t win_end, size_t self_idx, int exclude_self);
void crangestat_simd_sum_minmax(const double *data, size_t start, size_t end, double *out_sum,
                                double *out_sum2, double *out_min, double *out_max, size_t *out_n);
double crangestat_compute_window_stat_simple(stat_type type, const double *data, size_t win_start,
                                             size_t win_end, size_t self_idx, int exclude_self);
double crangestat_compute_window_stat_complex(stat_type type, const double *data, size_t win_start,
                                              size_t win_end, size_t self_idx, int exclude_self,
                                              double *work);

/* ===========================================================================
   excludeby() classes and weights (crangestat_general.c)
   =========================================================================== */

typedef enum
{
    CRS_W_NONE = 0,
    CRS_W_AWEIGHT = 1,
    CRS_W_FWEIGHT = 2,
    CRS_W_IWEIGHT = 3,
    CRS_W_PWEIGHT = 4
} crangestat_wtype;

/* Loaded columns sorted by (by-groups, key); results by sorted position */
typedef struct
{
    size_t nobs;
    const double *key;
    double **source;          /* masked in place by the weights */
    size_t nsource;
    const stat_spec *specs;
    size_t nstats;
    const group_info *groups;
    size_t ngroups;
    const crangestat_config *config;
    const uint32_t *cid;      /* excludeby() class of each row, or NULL */
    size_t nclasses;
    int weight_src;           /* source holding the weights, or -1 */
    crangestat_wtype wtype;
    double **result;
    int threads;
} crangestat_general_job;

/* Dense class ids of the rows by the values of columns keys (zero based):
 * rows equal as by() compares them share an id. Uses and restores
 * data->sort_order. Returns 0 or 920. */
int crangestat_class_ids(stata_data *data, const int *keys, size_t nkeys, uint32_t *cid,
                         size_t *nclasses);
/* Returns 0, 920 (memory) or 1 (Break) */
int crangestat_compute_general(const crangestat_general_job *job);
#endif
