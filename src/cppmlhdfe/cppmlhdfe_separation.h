/*
 * cppmlhdfe_separation.h
 *
 * Separation detection for PPML estimation
 * Part of the ctools Stata plugin suite
 */

#ifndef CPPMLHDFE_SEPARATION_H
#define CPPMLHDFE_SEPARATION_H

#include "cppmlhdfe_types.h"

/* Select on original rows until singleton and all-zero FE removals stabilize.
 * levels are 1-based, mask is initialized by the caller; -1 means allocation
 * or invalid-level failure. No compact/original index spaces are mixed. */
ST_int ppml_select_fe_sample(const ST_double *y, ST_int *const *levels,
    const ST_int *num_levels, ST_int G, ST_int N, ST_int *mask,
    ST_int *num_singletons, ST_int *num_separated);

ST_int ppml_select_fe_sample_ex(const ST_double *y, ST_int *const *levels,
    const ST_int *num_levels, ST_int G, ST_int N, ST_int *mask,
    ST_int *num_singletons, ST_int *num_separated,
    const ST_int *slope_only, ST_int keep_singletons, ST_int check_separation);

/* The same, handing out its counts when rows_left is not NULL: on success
 * (*rows_left)[g][2 * l] is the number of rows level l of factor g has left
 * (the odd entries are the selection's own), G arrays of 2 * (num_levels[g]
 * + 1) entries and the array of them, all the caller's to free; NULL after a
 * failure. This is the layout HDFE_Singletons.rows_left takes
 * (hdfe_singletons_counted). */
ST_int ppml_select_fe_sample_counted(const ST_double *y, ST_int *const *levels,
    const ST_int *num_levels, ST_int G, ST_int N, ST_int *mask,
    ST_int *num_singletons, ST_int *num_separated,
    const ST_int *slope_only, ST_int keep_singletons, ST_int check_separation,
    ST_int ***rows_left);
/* The same with frequency weights fw (N, or NULL for row counts): a level is
 * a singleton when the fweights of its kept rows sum to one, as ftools'
 * drop_singletons with fweights (ppmlhdfe's reload after a separation drop) */
ST_int ppml_select_fe_sample_counted_fw(const ST_double *y, ST_int *const *levels,
    const ST_int *num_levels, ST_int G, ST_int N, ST_int *mask,
    ST_int *num_singletons, ST_int *num_separated,
    const ST_int *slope_only, ST_int keep_singletons, ST_int check_separation,
    const ST_double *fw, ST_int ***rows_left);

/* Whether ppml_select_fe_sample_ex() would keep every row of a sample whose
 * mask is all ones, found in one pass: no factor has a row alone in a level
 * (num_single[g], the load's count of such rows, is 0 for every factor;
 * negative means not known; not looked at with keep_singletons), and with
 * check_separation every level of every factor that is not slope-only has a
 * positive outcome. Returns 1 when so; 0 when a row would be dropped or this
 * cannot tell (the selection then decides). */
int ppml_fe_sample_is_whole(const ST_double *y, ST_int *const *levels,
    const ST_int *num_levels, const ST_int *num_single, ST_int G, ST_int N,
    const ST_int *slope_only, ST_int keep_singletons, ST_int check_separation);

/* The rows that two fixed effects separate between them, all of them and
 * no others, in time linear in the rows. first and second: the two effects'
 * levels (1-based, N each) and level counts. A row is separated when its
 * outcome is zero and some a + b, a number for each level of either effect,
 * is zero on every row with a positive outcome, negative on no row and
 * positive on this one.
 *
 * A level without a positive outcome is separated by its effect alone: its
 * rows are left to the checks for that (the screen of the selection above,
 * or the ReLU check) and count as absent here, which changes nothing for
 * the other rows.
 *
 * mask (N, or NULL for every row): the rows in the sample. With take, a row
 * found is taken out of it (set to 0) and the number of rows found is
 * returned; without, nothing is written and the return value is 1 when
 * there is such a row. certificate (N, or NULL; with take): a + b on the
 * rows found, a whole number of 1 or more; other rows are not written.
 * Returns -1 when memory runs out. */
ST_int ppml_pair_separated(const ST_double *y, const ST_int *first, ST_int first_levels,
    const ST_int *second, ST_int second_levels, ST_int N, ST_int *mask, int take,
    ST_double *certificate);

/* ppml_pair_separated() for every two of G effects, leaving out those
 * marked in skip (G, or NULL): first each pair on the sample as it is, side
 * by side and writing nothing; then, with mask, the pairs that found a row
 * one after the other, each on the rows the ones before left. Returns the
 * rows taken out of mask (with mask NULL, 1 when some pair has such a row),
 * or -1 when memory runs out. */
ST_int ppml_pairs_separated(const ST_double *y, ST_int *const *levels,
    const ST_int *num_levels, const ST_int *skip, ST_int G, ST_int N, ST_int *mask,
    ST_double *certificate);

/* Whether the effects alone can separate no row of a sample in which no two
 * of them do (ppml_pair_separated finds nothing for any pair): 1 when that
 * is shown, 0 when it is not (which says nothing either way), -1 when
 * memory runs out. G effects with an intercept and no slope, levels 1-based
 * with every level in use.
 *
 * Shown when every level of every effect has a positive outcome and, with
 * three or more effects, every effect beside the two with the most levels
 * adds nothing to those two on the rows with a positive outcome: its
 * coefficients are tied to one value, or tied in groups that one of the two
 * effects nests. Two levels are tied when two rows with a positive outcome
 * in the same cell of the two effects differ in them and in no other
 * effect's coefficient (a worker's years at one firm tie the years). */
ST_int ppml_effects_settled(const ST_double *y, ST_int *const *levels,
    const ST_int *num_levels, ST_int G, ST_int N);

#endif /* CPPMLHDFE_SEPARATION_H */
