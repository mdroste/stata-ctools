/*
 * clogistic_impl.h
 *
 * clogistic: logit models fitted as Stata's logit fits them, on the shared
 * binary-outcome engine of src/binary.
 * Part of the ctools Stata plugin suite.
 */

#ifndef CLOGISTIC_IMPL_H
#define CLOGISTIC_IMPL_H

#include "stplugin.h"

/* Entry point (ctools_commands.def): cbinary_main() with the logit link */
ST_retcode clogistic_main(const char *args);

#endif /* CLOGISTIC_IMPL_H */
