/*
    csort_impl.h
    csort command implementation

    High-performance radix sort for Stata datasets.
*/

#ifndef CSORT_IMPL_H
#define CSORT_IMPL_H

#include "stplugin.h"

/*
    Main entry point for csort command.

    Performs high-performance radix sort on the current dataset.

    @param args  Space-separated list of 1-based variable indices to sort by

    @return 0 on success, Stata error code on failure

    "hold ..." sorts as usual but keeps the staged observations instead of
    writing them; "put" writes them into the dataset the ado emptied and
    grew back (see csort.ado: the sort marker is set on zero observations).
*/
ST_retcode csort_main(const char *args);

/* Frees observations held by "csort hold" that no "csort put" wrote. */
void csort_cleanup_state(void);

#endif /* CSORT_IMPL_H */
