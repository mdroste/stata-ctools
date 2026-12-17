/*
 * cstatsby_impl.h
 *
 * statsby's groups, and the results of the commands it runs, for Stata: the
 * plugin side of cstatsby (cstatsby.ado), which follows Stata's statsby.
 * Part of the ctools suite.
 *
 * The ado makes three calls, the first two before the result dataset exists:
 *
 *   plan nby=<b> nvar=<v> kind=<k> wtype=<w> nitems=<n> [detail] [meanonly]
 *        [nocons] [missing] [total] [subsets] [marker] [lastrow] [verbose]
 *       The plugin varlist holds the by() variables, the command's variables
 *       (regress: the dependent variable, then the regressors; summarize:
 *       the variable whose results it returns; count: none), the weight
 *       variable unless wtype is none, and last, with marker, a 0/1 marker
 *       of the command's if and in.
 *
 *       kind is none (groups only: Stata runs every group), count, summarize,
 *       regress or mean. The results are in the calling ado's local
 *       cstatsby_items, one word per result variable: b:<j> and se:<j> (j
 *       the zero-based regressor, the number of regressors for _cons),
 *       e:<name>, r:<name>, or miss (always missing).
 *
 *       Rows of the result dataset come in statsby's posting order: with
 *       total, the whole sample first; then the groups of the observations
 *       without a missing by() value (all of them with missing) in the sort
 *       order of their keys. With subsets, every subset of the by()
 *       variables in statsby's order, the empty one the whole sample.
 *       The whole sample is every marked observation, whatever its by()
 *       values. Each row gets a status: 0 computed, 1 the command fails on
 *       it (results missing), 2 Stata runs it.
 *
 *       Sets scalars __cstatsby_ok (0: the command's first call, on the
 *       whole sample, is not one the plugin reproduces; the ado then runs
 *       every group in Stata), __cstatsby_nrows, __cstatsby_ngroups,
 *       __cstatsby_nstata (group rows Stata runs), __cstatsby_nobs (marked
 *       observations), __cstatsby_nsobs (their observations),
 *       __cstatsby_nfull (summarize: nonmissing values of the
 *       whole sample), __cstatsby_lasttotal (lastrow: the last row the
 *       command succeeds on is the whole sample, which the ado runs; else
 *       that row has status 2) and __cstatsby_time_*.
 *
 *   rows
 *       The plugin varlist holds three numeric variables, in a dataset of at
 *       least __cstatsby_nsobs and __cstatsby_nstata + 1 observations (the
 *       ado makes one of that size); every observation of each is written.
 *       For the group rows
 *       with status 2, in posting order, the first holds the observation
 *       numbers of each group (in their order in the dataset), the second
 *       where each group starts in the first (one-based, with the end after
 *       the last group), the third the group's row of the result dataset.
 *       Missing elsewhere.
 *
 *   store
 *       The plugin varlist holds the by() variables, one variable per result
 *       and a status variable, in the result dataset of nrows observations.
 *       Writes every row and frees what plan kept.
 *
 *   discard
 *       Frees what plan kept. Any other call, and any failure, does too.
 */

#ifndef CSTATSBY_IMPL_H
#define CSTATSBY_IMPL_H

#include "stplugin.h"

ST_retcode cstatsby_main(const char *args);

/* Frees what plan kept. Idempotent. */
void cstatsby_cleanup_state(void);

#endif /* CSTATSBY_IMPL_H */
