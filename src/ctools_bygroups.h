/*
 * ctools_bygroups.h
 * The by-groups of a by prefix, for commands declared byable(onecall)
 *
 * Stata has checked that the data are sorted by the keys, so a group starts
 * where any key differs from the row above: exact numeric equality (each
 * missing code its own value) and byte equality of strings, as in
 * ctools_group_ranges(). Workers compare their rows in parallel, reading the
 * keys through the plugin interface without copying the columns; the starts
 * are then joined in order.
 */
#ifndef CTOOLS_BYGROUPS_H
#define CTOOLS_BYGROUPS_H

#define CTOOLS_BYGROUPS_MAX 64

/* vars: nby one-based plugin variables, numeric or str# (not strL). On
 * success returns 0 and *first_row, which the caller frees: the zero-based
 * first row of each of the *ngroups groups, then nobs. Otherwise 920 or an
 * SPI error, and *first_row is NULL. */
int ctools_bygroups(const int *vars, int nby, int nobs, int workers, int **first_row, int *ngroups);

#endif /* CTOOLS_BYGROUPS_H */
