/*
 * cimport_impl.h
 *
 * Delimited text and Excel import for Stata
 * Part of the ctools suite
 *
 * Replaces "import delimited" with a C-accelerated implementation
 * featuring multi-threaded parsing, SIMD scanning, and direct DTA writing.
 */

#ifndef CIMPORT_IMPL_H
#define CIMPORT_IMPL_H

#include "stplugin.h"

/*
 * Main entry point for cimport command.
 *
 * Arguments passed via args string:
 *   "scan filename delimiter [options]"  - reads the file, reports its columns
 *   "load filename delimiter [options]"  - stores the scanned values
 *   "fulldta", "strldta"                 - write them as a .dta file instead
 *   "blobs", "blobmem", "blob ...",
 *   "blobfill #", "blobtext # # #"       - text longer than str2045
 *   "clear"                              - frees the scanned file
 * cimport_main() lists the options.
 *
 * Returns:
 *   0 on success, Stata error code on failure
 */
ST_retcode cimport_main(const char *args);

/*
 * Cleanup function for cimport persistent state.
 * Frees the global parsed CSV context cache if loaded.
 * Safe to call multiple times (idempotent).
 */
void cimport_cleanup_cache(void);

#endif /* CIMPORT_IMPL_H */
