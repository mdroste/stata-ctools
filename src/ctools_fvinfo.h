/*
 * ctools_fvinfo.h - factor-variable support for posting estimation results
 *
 * Part of the ctools suite for Stata.
 */

#ifndef CTOOLS_FVINFO_H
#define CTOOLS_FVINFO_H

#include "stplugin.h"
#include "ctools_data.h"

/* Evenly spaced rows picked besides the cells' rows, and the rows picked of
 * each cell */
#define CTOOLS_FVH_SPACED 2000
#define CTOOLS_FVH_PER_CELL 2

/*
 * Rows for the estimability information of a fit with factor variables
 * (src/ado/_ctools_fvpost.ado). ereturn post's buildfvinfo computes the
 * matrix H and the empty cells from the data, a pass that costs about 2 s
 * at 10M rows with 50 levels; the ado instead posts on these rows in a small
 * frame and keeps that post only when it must equal the whole sample's.
 *
 * With scalar <stub>_hcap (the capacity of matrix <stub>_hrows) set by the
 * ado, picks among the fit's N rows, whose Stata observations obs_map gives
 * in ascending order (NULL: observations 1..N):
 *   - CTOOLS_FVH_SPACED evenly spaced rows (all of them when N is smaller);
 *   - for each group of matrix <stub>_hterm (a row of 1-based positions in
 *     <stub>_hvar, 0 padded), the first CTOOLS_FVH_PER_CELL rows of every
 *     distinct combination of the group's variables, so that every cell of
 *     every factor-variable term has rows. <stub>_hvar (1 x V) holds the
 *     plugin-variable positions of the factor variables.
 * The observation numbers, ascending and each once, go to <stub>_hrows row
 * by row, and their count to scalar <stub>_nhrows: 0 when they do not fit,
 * the request is malformed or a read fails. Without <stub>_hcap nothing is
 * done. Reads Stata's data; call it from the plugin's own thread.
 */
ST_retcode ctools_fv_hrows(const char *stub, ST_int N, const perm_idx_t *obs_map);

#endif /* CTOOLS_FVINFO_H */
