/*
 * cprobit_impl.h
 *
 * cprobit: probit models fitted as Stata's probit fits them, on the shared
 * binary-outcome engine of src/binary.
 * Part of the ctools Stata plugin suite.
 */

#ifndef CPROBIT_IMPL_H
#define CPROBIT_IMPL_H

#include "stplugin.h"

/* Entry point (ctools_commands.def): cbinary_main() with the probit link */
ST_retcode cprobit_main(const char *args);

#endif /* CPROBIT_IMPL_H */
