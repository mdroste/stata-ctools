/*
 * cineq_impl.h
 *
 * Distributional statistics for Stata: the plugin side of cineq, which
 * follows ineqdeco (Stephen P. Jenkins) and extends it.
 * Part of the ctools suite
 *
 * The statistics are named in two locals of the calling ado, cineq_shown
 * (those it displays) and cineq_hidden (those it only returns), of shlen and
 * hilen bytes, in the names of help cineq (cineq_parse.c). Both calls below
 * that take them parse them the same way, so their columns agree.
 *
 * The ado works in up to five calls:
 *
 *   parse shlen=<n> hilen=<n> [bygroup]
 *       Names the result columns for the ado, in locals: cineq_K, cineq_nshown
 *       and for column j cineq_n<j> (name), cineq_a<j> (every name given to
 *       it), cineq_l<j> (label), cineq_c<j> (level or index); with bygroup the
 *       decomposition columns cineq_D, cineq_Dsh (those of shown statistics,
 *       which come first) and for column d cineq_dn<d>, cineq_dp<d> (within,
 *       between, overlap), cineq_ds<d> (its statistic's column), cineq_dl<d>.
 *       An unknown name is r(198) with cineq_bad and cineq_why.
 *
 *   compute nby=<b> wtype=<w> nstrata=<s> shlen=<n> hilen=<n> [bygroup]
 *           [cluster] [marker] [nonpositive] [reps=<r> seed=<u64> level=<l>
 *           z=<z> [pctci]] [nsrc=<k>] [verbose]
 *       The plugin varlist holds the income variable, the weight variable
 *       when wtype is not none, the by() variables, the bygroup() variable,
 *       the cluster() variable, the strata() variables, the k sources() and,
 *       with marker, a sample marker last. An in range is passed on the
 *       plugin call. Sources (not with reps or bygroup) must add up to the
 *       income variable (r(459) otherwise); their decomposition is kept for
 *       fetch src, its parameters (2, then each S-Gini's) in the local
 *       cineq_srcnu.
 *
 *       Applies ineqdeco's sample (missing incomes, missing or zero weights
 *       and missing bygroup() values out; a negative weight is r(402) and a
 *       noninteger frequency weight r(401); incomes <= 0 out unless
 *       nonpositive), sorts each by() group and computes every statistic,
 *       the decomposition by bygroup() within each by() group, and the
 *       bootstrap replications. Keeps the results; writes nothing to the
 *       dataset. Sets scalars _cineq_G (groups), _cineq_nfine (subgroup
 *       rows), _cineq_ndecomp (decomposition columns), _cineq_N, _cineq_W,
 *       _cineq_nneg and _cineq_nzero (incomes < 0 and = 0 in the sample
 *       before they are left out), _cineq_threads and _cineq_t_* (seconds).
 *       Returns 2000 when no observation is left.
 *
 *   fetch [by] [boot] [sub]
 *       Fills the matrices the ado has made: __cineq_R (G x (K + D):
 *       statistics, then decomposition columns), __cineq_I (G x 3: the
 *       observation that holds the group's by() values, observations, sum
 *       of weights); with by __cineq_B (the numeric by() values, missing
 *       for strings); with boot __cineq_SE, __cineq_LB, __cineq_UB and
 *       __cineq_NR (replications with a value); with sub __cineq_S
 *       (subgroup rows x (9 + K): group, observation holding the subgroup's
 *       value, observations, sum of weights, population share, mean,
 *       relative mean, income share, log of the mean, statistics) and
 *       __cineq_V (the numeric subgroup values). Sets the locals cineq_rows
 *       (row names: the by() values when one numeric by() variable holds
 *       whole nonnegative numbers, else 1, 2, ...), and with sub
 *       cineq_srows, cineq_swhole and cineq_levels (the subgroup values).
 *       With src: __cineq_X (G * (k + 1) rows: each group's sources, then
 *       its total; columns mean, share, Shorrocks share, then for each
 *       parameter index, concentration, Gini correlation, contribution,
 *       share of inequality, elasticity; cineq_sources.h).
 *
 *   store [boot]
 *       The plugin varlist holds the by() variables, two variables for the
 *       observations and the sum of weights, the K + D result variables and,
 *       with boot, as many for the standard errors, the lower and the upper
 *       bounds. Writes group g to observation g.
 *
 *   clear
 *       Frees the results. So does any other ctools call.
 */

#ifndef CINEQ_IMPL_H
#define CINEQ_IMPL_H

#include "stplugin.h"

ST_retcode cineq_main(const char *args);

/* Frees the results compute kept. Idempotent. */
void cineq_cleanup_state(void);

#endif /* CINEQ_IMPL_H */
