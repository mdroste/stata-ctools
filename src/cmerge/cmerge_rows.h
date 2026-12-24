/*
 * cmerge_rows.h - the rows of the merged data
 *
 * A plan is two row numbers for each output row: the master observation and
 * the using row it takes its values from. The result code follows from them
 * (cmerge_row_code). Rows are in merge's order: the master observations in
 * key order, each with its first using row, then the using-only rows and the
 * later pairings of 1:m and m:m in key order; with preserve_order the master
 * observations in their own order, using-only rows last.
 *
 * keep(): the results in `keep` are planned, the others are counted and left
 * out, as merge's own keep() drops them. When a result of `needs_all` occurs
 * (one that fails assert(), which leaves the whole merge in memory) every row
 * is planned.
 */
#ifndef CMERGE_ROWS_H
#define CMERGE_ROWS_H

#include <stddef.h>
#include <stdint.h>
#include "../ctools_types.h"
#include "cmerge_join.h"

#define CMERGE_KEEP_MASTER 1
#define CMERGE_KEEP_USING 2
#define CMERGE_KEEP_MATCH 4
#define CMERGE_KEEP_ALL 7

typedef struct {
    size_t n;         /* output rows */
    size_t n_master;  /* rows of the merge by result, before keep */
    size_t n_using;
    size_t n_match;
    int32_t *mrow;    /* owned [n]: zero-based master observation, -1 none */
    int32_t *urow;    /* owned [n]: row of the using keys as they are held, -1 none */
    int filtered;     /* keep left rows out */
} cmerge_rows;

static inline int cmerge_row_code(int32_t m, int32_t u)
{
    return m < 0 ? MERGE_RESULT_USING_ONLY : u < 0 ? MERGE_RESULT_MASTER_ONLY : MERGE_RESULT_BOTH;
}

void cmerge_rows_free(cmerge_rows *r);
int cmerge_rows_unique(const stata_data *keys, int nkeys);

/* Return codes of the planners */
enum {
    CMERGE_ROWS_OK = 0,
    CMERGE_ROWS_NOT_DIRECT = 1, /* cmerge_rows_direct: use cmerge_rows_join */
    CMERGE_ROWS_MEMORY = -1,
    CMERGE_ROWS_MASTER_DUP = -2,
    CMERGE_ROWS_USING_DUP = -3,
    CMERGE_ROWS_TYPES = -4
};

/* Keys sorted on both sides. mperm[i] is the observation of sorted master row
 * i (NULL: the master is in key order). */
int cmerge_rows_join(const stata_data *mkeys, const perm_idx_t *mperm, const stata_data *ukeys,
                     int nkeys, cmerge_type_t type, int keep, int needs_all, int preserve_order,
                     cmerge_rows *out);

/* Integer keys whose combined range is small against the rows, for 1:1 and
 * m:1: a table with one slot for each possible key replaces both sorts and
 * the join. The keys of neither side need to be sorted. */
int cmerge_rows_direct(const stata_data *mkeys, const stata_data *ukeys, int nkeys,
                       cmerge_type_t type, int keep, int needs_all, int preserve_order,
                       cmerge_rows *out);

#endif /* CMERGE_ROWS_H */
