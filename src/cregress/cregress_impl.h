/*
 * cregress_impl.h
 *
 * Linear regression by least squares, as Stata's regress, and with one
 * absorbed categorical variable, as areg.
 * Part of the ctools Stata plugin suite.
 */

#ifndef CREGRESS_IMPL_H
#define CREGRESS_IMPL_H

#include "stplugin.h"

/*
 * Entry point. Subcommand "fit": reads its settings from the __cregress_*
 * scalars and the __cregress_cols matrix the ado file sets, fits the model
 * on the observations the sample marker (the last plugin variable) selects
 * and returns the results in __cregress_* scalars and matrices
 * (cregress.ado documents the layout). "fitstart" and "fitfinish" split
 * the same fit in two calls: fitstart reads (and marks) the data and leaves
 * the computation running on a thread of its own; fitfinish waits for it
 * and returns the results.
 */
ST_retcode cregress_main(const char *args);

/*
 * Lifecycle cleanup (ctools_commands.def): joins and frees a fit that
 * "fitstart" left computing on a thread of its own, when any plugin call
 * other than "fitfinish" comes first. Idempotent.
 */
void cregress_cleanup_state(void);

#endif /* CREGRESS_IMPL_H */
