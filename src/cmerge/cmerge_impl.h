/*
    cmerge_impl.h
    C-Accelerated Merge for Stata

    High-performance drop-in replacement for Stata's merge command.
    Uses parallel data loading, radix sort (if needed), and parallel merge.
*/

#ifndef CMERGE_IMPL_H
#define CMERGE_IMPL_H

#include "stplugin.h"

/*
    Main entry point for cmerge command.

    Performs a merge operation between master (in memory) and using datasets.
    Supports 1:1, m:1, 1:m, and m:m merge types.

    The first word of args is the phase:
        load_using  reads the using observations (in memory, in a frame)
        plan        sorts both sides and pairs them; nothing is written
        execute     writes the merged observations
        rollback    puts the master back after a failed execute
        commit      keeps the result and frees the undo copy
        clear       frees everything
    cmerge.ado creates the observations and variables between plan and
    execute, and sets labels and the sort marker afterwards.

    Returns:
        0 on success, Stata error code on failure
*/
ST_retcode cmerge_main(const char *args);

/*
 * Cleanup function for cmerge persistent state.
 * Frees the global using dataset cache if loaded.
 * Safe to call multiple times (idempotent).
 */
void cmerge_cleanup_cache(void);

#endif /* CMERGE_IMPL_H */
