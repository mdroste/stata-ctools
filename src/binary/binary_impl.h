/*
 * binary_impl.h
 *
 * clogistic and cprobit: logit and probit models fitted as Stata's logit
 * and probit fit them (ml's Newton-Raphson with _rmcoll's checks), on the
 * shared engine of binary_model.h.
 *
 * Part of the ctools Stata plugin suite.
 */

#ifndef BINARY_IMPL_H
#define BINARY_IMPL_H

#include "stplugin.h"

/*
 * Entry point of both commands (src/clogistic, src/cprobit), link BIN_LOGIT
 * or BIN_PROBIT (binary_model.h). Subcommand "fit": reads its settings from the __cbinary_*
 * scalars and the __cbinary_cols matrix the ado file sets, fits the model
 * on the observations the sample marker (the last plugin variable) selects,
 * writes 0 to the marker for the observations the fit does not use, and
 * returns the results in __cbinary_* scalars and matrices (the layout is
 * documented in src/ado/_ctools_binary.ado). "fitstart" and "fitfinish"
 * split the same fit in two calls: fitstart reads (and marks) the data and
 * leaves the computation running on a thread of its own; fitfinish waits for
 * it and returns the results.
 */
ST_retcode cbinary_main(const char *args, int link);

/*
 * Lifecycle cleanup (ctools_commands.def): joins and frees a fit that
 * "fitstart" left computing, when any plugin call other than "fitfinish"
 * comes first. Idempotent.
 */
void cbinary_cleanup_state(void);

#endif /* BINARY_IMPL_H */
