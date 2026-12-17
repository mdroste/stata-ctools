/*
 * clogistic_impl.c
 *
 * The clogistic command: the shared binary-outcome engine (src/binary) with
 * the logit link.
 * Part of the ctools Stata plugin suite.
 */

#include "clogistic_impl.h"
#include "../binary/binary_impl.h"
#include "../binary/binary_model.h"

ST_retcode clogistic_main(const char *args)
{
    return cbinary_main(args, BIN_LOGIT);
}
