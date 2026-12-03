#ifndef CTOOLS_GROUP_H
#define CTOOLS_GROUP_H
#include "ctools_data.h"
/* Runs refer to positions in order (zero based), or physical rows if NULL.
 * keys are zero-based columns, or NULL for the first nkeys columns.
 * Caller provides nobs ranges. No allocation failure escapes: the parallel
 * boundary bitmap falls back to serial construction. Exact numeric equality,
 * including distinct Stata missings; NULL string and empty string are equal. */
typedef struct
{
    size_t start, count;
} ctools_group_range;
void ctools_group_ranges(const stata_data *data, const perm_idx_t *order, const int *keys,
                         size_t nkeys, ctools_group_range *groups, size_t *ngroups);
/* Rank the first nkeys columns of a nonempty Stata sample by hashing tuples
 * or combining per-column ranks in a bounded cell table. On success, rank[i]
 * is zero-based in key order and first[g] is the earliest row of group g.
 * The caller owns both arrays. STATA_OK with NULL outputs and zero groups
 * asks the caller to sort when both tables would be too large. */
stata_retcode ctools_group_try_rank(const stata_data *data, size_t nkeys, int threads,
                                    uint32_t **rank, perm_idx_t **first, size_t *ngroups);
#endif
