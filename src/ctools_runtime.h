/*
 * ctools_runtime.h - Runtime infrastructure for ctools
 *
 * Consolidates error reporting, timing, and lifecycle cleanup utilities.
 *
 * Part of the ctools suite for Stata.
 */

#ifndef CTOOLS_RUNTIME_H
#define CTOOLS_RUNTIME_H

#include <stdarg.h>
#include <stdint.h>
#include "stplugin.h"

/* ============================================================================
 * Error Reporting
 *
 * Provides consistent error message formatting across all ctools modules.
 * All functions output via Stata's SF_error() and SF_display().
 * ============================================================================ */

/*
 * Display an informational message to Stata.
 * Automatically adds newline if not present.
 *
 * Example: ctools_msg("csort", "Loaded %zu observations", nobs);
 */
void ctools_msg(const char *module, const char *fmt, ...);

/*
 * Display an error message to Stata.
 * Automatically adds newline if not present.
 *
 * Example: ctools_error("csort", "Failed to allocate memory");
 */
void ctools_error(const char *module, const char *fmt, ...);

/*
 * Display a standard "memory allocation failed" error.
 *
 * Example: ctools_error_alloc("csort");
 * Output:  "csort: memory allocation failed"
 */
void ctools_error_alloc(const char *module);

/*
 * Display a verbose/debug message (only if verbose flag is set).
 * Use for timing and progress information.
 *
 * Example: ctools_verbose("csort", verbose, "Sorted in %.1f ms", elapsed);
 */
void ctools_verbose(const char *module, int verbose, const char *fmt, ...);

/* Convenience macros for common patterns */

/* Check allocation and return error code if NULL */
#define CTOOLS_CHECK_ALLOC(ptr, module, retval) \
    do { \
        if ((ptr) == NULL) { \
            ctools_error_alloc(module); \
            return (retval); \
        } \
    } while (0)

/* Check allocation with cleanup before return */
#define CTOOLS_CHECK_ALLOC_CLEANUP(ptr, module, cleanup, retval) \
    do { \
        if ((ptr) == NULL) { \
            ctools_error_alloc(module); \
            cleanup; \
            return (retval); \
        } \
    } while (0)

/* ============================================================================
 * High-Resolution Timer
 *
 * Cross-platform timing utilities:
 * - macOS (mach_absolute_time)
 * - Linux (clock_gettime with CLOCK_MONOTONIC)
 * - Windows (QueryPerformanceCounter)
 * - Fallback (gettimeofday)
 * ============================================================================ */

/*
 * Initialize the timer subsystem.
 * Call once at program start. Safe to call multiple times.
 */
void ctools_timer_init(void);

/*
 * Get current time in seconds (double precision).
 * Resolution: ~1 microsecond on most platforms.
 * Returns: seconds since an arbitrary epoch (use for elapsed time only)
 */
double ctools_timer_seconds(void);

/*
 * Get current time in milliseconds (double precision).
 * Resolution: ~1 microsecond on most platforms.
 * Returns: milliseconds since an arbitrary epoch (use for elapsed time only)
 */
double ctools_timer_ms(void);

/*
 * Convenience macro for timing a code block.
 * Usage:
 *   double elapsed;
 *   CTOOLS_TIME_BLOCK(elapsed) {
 *       // code to time
 *   }
 *   printf("Elapsed: %.3f ms\n", elapsed);
 */
#define CTOOLS_TIME_BLOCK(elapsed_ms) \
    for (double _t_start = ctools_timer_ms(), _t_done = 0; \
         !_t_done; \
         elapsed_ms = ctools_timer_ms() - _t_start, _t_done = 1)

/*
 * Simple timer start/end macros for phase timing.
 * Usage:
 *   CTOOLS_TIMER_START(load);
 *   // ... loading code ...
 *   CTOOLS_TIMER_END(load);
 *   printf("Load took %.3f sec\n", _timer_load_elapsed);
 */
#define CTOOLS_TIMER_START(name) \
    double _timer_##name##_start = ctools_timer_seconds()

#define CTOOLS_TIMER_END(name) \
    double _timer_##name##_elapsed = ctools_timer_seconds() - _timer_##name##_start

/*
 * Timer macros that store elapsed time in a variable.
 * Usage:
 *   double t_load;
 *   CTOOLS_TIMER_BEGIN(load);
 *   // ... loading code ...
 *   CTOOLS_TIMER_STORE(load, t_load);
 */
#define CTOOLS_TIMER_BEGIN(name) \
    double _timer_##name##_begin = ctools_timer_seconds()

#define CTOOLS_TIMER_STORE(name, var) \
    (var) = ctools_timer_seconds() - _timer_##name##_begin

/* ============================================================================
 * Lifecycle Cleanup
 *
 * Centralized cleanup for persistent global state. Called by the dispatcher at
 * phase transitions and after failures to discard incomplete operations.
 *
 * Design principles:
 * - All cleanup functions are idempotent (safe to call multiple times)
 * - Cleanup functions handle NULL/uninitialized state gracefully
 * - State is preserved only for the active owner's valid continuation phases
 * ============================================================================ */

/*
 * Command identifiers for tracking which command is running.
 * Used to preserve state for multi-phase operations within the same command.
 */
typedef enum {
    CTOOLS_CMD_NONE = 0,
    CTOOLS_CMD_CSORT,
    CTOOLS_CMD_CMERGE,
    CTOOLS_CMD_CIMPORT,
    CTOOLS_CMD_CEXPORT,
    CTOOLS_CMD_CREGHDFE,
    CTOOLS_CMD_CIVREGHDFE,
    CTOOLS_CMD_CQREG,
    CTOOLS_CMD_CBINSCATTER,
    CTOOLS_CMD_CENCODE,
    CTOOLS_CMD_CDECODE,
    CTOOLS_CMD_CWINSOR,
    CTOOLS_CMD_CDESTRING,
    CTOOLS_CMD_CSAMPLE,
    CTOOLS_CMD_CBSAMPLE,
    CTOOLS_CMD_CRANGESTAT,
    CTOOLS_CMD_CPSMATCH,
    CTOOLS_CMD_CPPMLHDFE,
    CTOOLS_CMD_CSPLIT,
    CTOOLS_CMD_CRANGEJOIN,
    CTOOLS_CMD_CJOINBY,
    CTOOLS_CMD_CIO,
    CTOOLS_CMD_CPARQUET,
    CTOOLS_CMD_CINTERPOLATE,
    CTOOLS_CMD_CDISTINCT,
    CTOOLS_CMD_CHDFE,
    CTOOLS_CMD_CEGEN,
    CTOOLS_CMD_CCOLLAPSE,
    CTOOLS_CMD_CRESHAPE,
    CTOOLS_CMD_CFUZZYJOIN,
    CTOOLS_CMD_CSQL,
    CTOOLS_CMD_CGEONEAR,
    CTOOLS_CMD_CINEQ,
    CTOOLS_CMD_CTSFILL,
    CTOOLS_CMD_CREGRESS,
    CTOOLS_CMD_CGENERATE,
    CTOOLS_CMD_CSTATSBY,
    CTOOLS_CMD_CBINARY,
    CTOOLS_CMD_CAPPEND,
    CTOOLS_CMD_OTHER
} ctools_command_t;

/* A descriptor is also the lifecycle contract: aliases share an owner. */
typedef struct {
    const char *name;
    ctools_command_t owner;
    int (*handler)(const char *);
    void (*cleanup)(void);
} ctools_command_descriptor;

/* Begin validates continuation phases; finish discards state on every error.
 * All calls run on the Stata thread, after outstanding workers have joined. */
int ctools_command_begin(const ctools_command_descriptor *, const char *args);
void ctools_command_finish(int rc);
void ctools_command_reset(void);
void cio_cleanup(void);

/* Idempotent cleanup hooks, registered alongside handlers in commands.def. */
void csplit_cleanup_cache(void);
void crangejoin_cleanup_cache(void);
void cjoinby_cleanup_cache(void);

/* cmerge: Clears the using dataset cache (g_using_cache) */
void cmerge_cleanup_cache(void);

/* cimport: Clears the parsed CSV context cache (g_cimport_ctx) */
void cimport_cleanup_cache(void);

/* creghdfe: Clears the HDFE state (g_state) - usually already cleaned */
void creghdfe_cleanup_state(void);

/* civreghdfe: Clears the IV-HDFE state - usually already cleaned */
void civreghdfe_cleanup_state(void);

/* cppmlhdfe: Clears the PPML state - usually already cleaned */
void cppmlhdfe_cleanup_state(void);

/* cexport: Clears any export context - usually stack-allocated */
void cexport_cleanup_state(void);

/* ccollapse: Frees the collapsed dataset compute keeps for store */
void ccollapse_cleanup_state(void);

/* creshape: Frees the staged observations and the plan */
void creshape_cleanup_state(void);

/* cfuzzyjoin: Frees the staged data, indexes and results */
void cfuzzyjoin_cleanup_state(void);

#endif /* CTOOLS_RUNTIME_H */
