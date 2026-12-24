/*
 * csummarize_impl.h
 *
 * Stata's summarize in C: counts, means, variances, extremes, and with
 * detail the skewness, kurtosis, percentiles and the four smallest and
 * largest values.
 *
 * Plugin calls (build/csummarize.ado makes them):
 *
 *   csummarize run [detail|meanonly] cols=# [first=#] [columns=#]
 *       wtype=none|aweight|fweight|iweight [weight=#] [marker=#]
 *       [in1=# in2=#] [by=# bypos=#,#,...] rows=# [verbose]
 *     summarizes and fills the matrix named in local __cs_matrix with the
 *     first rows= results, or with the last result alone when rows=1.
 *     Locals __cs_results (results in all: columns times by-groups) and
 *     __cs_groups go back. Results beyond the matrix are kept for fetch.
 *   csummarize fetch from=# rows=#
 *     fills the matrix with results from .. from+rows-1.
 *   csummarize clear
 *     frees kept results.
 *
 * weight, marker and bypos are positions in the plugin varlist. The columns
 * are the variables first .. first+cols-1. With factor variables a column is
 * a product of variables and indicators: local __cs_columns, columns= bytes
 * long, then lists one per word, each a "*"-separated
 * list of plugin variable numbers p or p=level. An if condition in local
 * __cs_if is evaluated in C (ctools_expr.h), with __cs_vars, __cs_scalars
 * and __cs_literals as cgenerate passes them; local __cs_done stays empty
 * when the condition is outside that grammar, and nothing was computed.
 */
#ifndef CSUMMARIZE_IMPL_H
#define CSUMMARIZE_IMPL_H

#include "stplugin.h"

ST_retcode csummarize_main(const char *args);
void csummarize_cleanup_state(void);

#endif /* CSUMMARIZE_IMPL_H */
