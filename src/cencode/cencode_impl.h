/*
 * cencode_impl.h
 *
 * High-performance string encoding for Stata
 * Part of the ctools suite
 *
 * Replaces "encode" with a C-accelerated implementation featuring:
 * - Parallel string collection in a shared insert-only dictionary
 * - Per-worker arenas for immutable label text
 * - Parallel publication of the final numeric codes
 */

#ifndef CENCODE_IMPL_H
#define CENCODE_IMPL_H

#include "stplugin.h"

/*
 * Main entry point for cencode command.
 *
 * Arguments passed via args string:
 *   "var_idx gen_idx [label=name] [noextend]"
 *
 * Where:
 *   var_idx  - 1-based index of the source string variable
 *   gen_idx  - 1-based index of the destination numeric variable (pre-created by .ado)
 *
 * The plugin:
 *   1. Reads the source string variable
 *   2. Preserves existing label codes and numbers new strings in byte order
 *   3. Writes the encoded values to the destination variable
 *   4. Writes label data to a file for the .ado to install
 *
 * Returns:
 *   0 on success, Stata error code on failure
 */
ST_retcode cencode_main(const char *args);
void cencode_cleanup_state(void);

#endif /* CENCODE_IMPL_H */
