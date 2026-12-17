/*
 * cprobit_impl.c
 *
 * The cprobit command: the shared binary-outcome engine (src/binary) with
 * the probit link.
 * Part of the ctools Stata plugin suite.
 */

#include "cprobit_impl.h"
#include "../binary/binary_impl.h"
#include "../binary/binary_model.h"

ST_retcode cprobit_main(const char *args)
{
    return cbinary_main(args, BIN_PROBIT);
}
