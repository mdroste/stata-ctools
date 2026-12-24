/*
 * ctools_runtime.c - Runtime infrastructure for ctools
 *
 * Consolidates error reporting, timing, and lifecycle cleanup.
 */

#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <stdarg.h>
#include <stdatomic.h>

#include "stplugin.h"
#include "ctools_runtime.h"

/* ============================================================================
 * Error Reporting
 * ============================================================================ */

/* Bounded formatter shared by all diagnostics. snprintf returns the requested
 * length, so never use it as a buffer offset without clamping it first. */
#define CTOOLS_MSG_BUFSIZE 1024
static void ctools_vmessage(int error, const char *module, const char *fmt, va_list args)
{
    char buf[CTOOLS_MSG_BUFSIZE];
    size_t used = 0;
    buf[0] = 0;
    if (module && *module) {
        int n = snprintf(buf, sizeof(buf), "%s: ", module);
        if (n > 0) used = (size_t)n < sizeof(buf) ? (size_t)n : sizeof(buf) - 1;
    }
    if (used < sizeof(buf) - 1) vsnprintf(buf + used, sizeof(buf) - used, fmt, args);
    used = strlen(buf);
    if (used && buf[used - 1] != '\n') {
        if (used > sizeof(buf) - 2) used = sizeof(buf) - 2;
        buf[used++] = '\n';
        buf[used] = 0;
    }
    if (error) SF_error(buf);
    else SF_display(buf);
}

void ctools_msg(const char *module, const char *fmt, ...)
{
    va_list args;
    va_start(args, fmt);
    ctools_vmessage(0, module, fmt, args);
    va_end(args);
}

void ctools_error(const char *module, const char *fmt, ...)
{
    va_list args;
    va_start(args, fmt);
    ctools_vmessage(1, module, fmt, args);
    va_end(args);
}

void ctools_error_alloc(const char *module)
{
    ctools_error(module, "memory allocation failed");
}

void ctools_verbose(const char *module, int verbose, const char *fmt, ...)
{
    if (!verbose) return;
    va_list args;
    va_start(args, fmt);
    ctools_vmessage(0, module, fmt, args);
    va_end(args);
}

/* ============================================================================
 * High-Resolution Timer
 * ============================================================================ */

#include "ctools_runtime.h"

/* Platform detection */
#if defined(__APPLE__) && defined(__MACH__)
    #define CTOOLS_TIMER_MACH 1
    #include <mach/mach_time.h>
#elif defined(_WIN32) || defined(_WIN64)
    #define CTOOLS_TIMER_WINDOWS 1
    #define WIN32_LEAN_AND_MEAN
    #include <windows.h>
#elif defined(__linux__) || defined(__unix__) || defined(_POSIX_VERSION)
    #define CTOOLS_TIMER_POSIX 1
    #include <time.h>
#else
    #include <sys/time.h>
#endif

/* Publish timer calibration once before any worker observes it. */
#if defined(CTOOLS_TIMER_MACH)
    static mach_timebase_info_data_t g_timebase_info;
    static atomic_int g_timer_initialized = 0;

#elif defined(CTOOLS_TIMER_WINDOWS)
    static LARGE_INTEGER g_frequency;
    static atomic_int g_timer_initialized = 0;

#else
    /* POSIX and fallback don't need initialization */
    static atomic_int g_timer_initialized = 2;
#endif

void ctools_timer_init(void)
{
    int expected = 0;
    if (atomic_compare_exchange_strong_explicit(&g_timer_initialized, &expected, 1,
            memory_order_acq_rel, memory_order_acquire)) {
#if defined(CTOOLS_TIMER_MACH)
        mach_timebase_info(&g_timebase_info);
#elif defined(CTOOLS_TIMER_WINDOWS)
        QueryPerformanceFrequency(&g_frequency);
#endif
        atomic_store_explicit(&g_timer_initialized, 2, memory_order_release);
    } else {
        while (atomic_load_explicit(&g_timer_initialized, memory_order_acquire) != 2) {}
    }
}

/*
 * Get current time in seconds.
 */
double ctools_timer_seconds(void) {
    /* Auto-initialize on first call */
    if (atomic_load_explicit(&g_timer_initialized, memory_order_acquire) != 2) {
        ctools_timer_init();
    }

#if defined(CTOOLS_TIMER_MACH)
    uint64_t t = mach_absolute_time();
    /* Convert to nanoseconds, then to seconds */
    double nanos = (double)t * g_timebase_info.numer / g_timebase_info.denom;
    return nanos / 1e9;

#elif defined(CTOOLS_TIMER_WINDOWS)
    LARGE_INTEGER counter;
    QueryPerformanceCounter(&counter);
    return (double)counter.QuadPart / (double)g_frequency.QuadPart;

#elif defined(CTOOLS_TIMER_POSIX)
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec / 1e9;

#else /* Fallback: gettimeofday */
    struct timeval tv;
    gettimeofday(&tv, NULL);
    return tv.tv_sec + tv.tv_usec / 1e6;
#endif
}

/*
 * Get current time in milliseconds.
 */
double ctools_timer_ms(void) {
    return ctools_timer_seconds() * 1000.0;
}

/* ============================================================================
 * Lifecycle Cleanup
 * ============================================================================ */

static const ctools_command_descriptor *active;
static int phase, next_phase;

void ctools_command_reset(void)
{
    if (active && active->cleanup) active->cleanup();
    active = NULL;
    phase = next_phase = 0;
}

int ctools_command_begin(const ctools_command_descriptor *cmd, const char *args)
{
    char op[32] = {0};
    int required = 0, preserve = 0;
    next_phase = 0;
    if (args) sscanf(args, "%31s", op);
    if (!cmd) { ctools_command_reset(); return 198; }
    switch (cmd->owner) {
    case CTOOLS_CMD_CMERGE:
        /* describe keeps the using file's description for load_using */
        if (!strcmp(op, "describe")) next_phase = 4;
        else if (!strcmp(op, "load_using")) { next_phase = 1; if (phase == 4) preserve = 1; }
        /* stream writes a master that stays in place; tail or plan may follow */
        else if (!strcmp(op, "stream") || !strcmp(op, "tail")) { required = 1; next_phase = 1; }
        else if (!strcmp(op, "plan")) { required = 1; next_phase = 2; }
        /* execute keeps the undo copy until rollback or commit ends the merge */
        else if (!strcmp(op, "execute")) { required = 2; next_phase = 3; }
        else if (!strcmp(op, "rollback") || !strcmp(op, "commit")) preserve = 1;
        break;
    case CTOOLS_CMD_CSPLIT:
        if (!strcmp(op, "scan")) next_phase = 1;
        else if (!strcmp(op, "write")) required = 1;
        break;
    case CTOOLS_CMD_CRANGEJOIN:
        if (!strcmp(op, "using")) next_phase = 1;
        else if (!strcmp(op, "prepare")) { required = 1; next_phase = 2; }
        /* write keeps the master copy until rollback or clear ends the join */
        else if (!strcmp(op, "write")) { required = 2; next_phase = 3; }
        else if (!strcmp(op, "rollback")) preserve = 1;
        break;
    case CTOOLS_CMD_CJOINBY:
        if (!strcmp(op, "using")) next_phase = 1;
        else if (!strcmp(op, "plan")) { required = 1; next_phase = 2; }
        /* write keeps the master copy until rollback or clear ends the join */
        else if (!strcmp(op, "write")) { required = 2; next_phase = 3; }
        else if (!strcmp(op, "rollback")) preserve = 1;
        break;
    case CTOOLS_CMD_CWINSOR:
        /* an in-place call keeps its undo copy until rollback or commit */
        if (!strcmp(op, "rollback") || !strcmp(op, "commit")) preserve = 1;
        else if (!strcmp(op, "apply")) { required = 1; next_phase = 2; }
        else next_phase = 1;
        break;
    case CTOOLS_CMD_CENCODE:
    case CTOOLS_CMD_CDECODE:
        /* Freeze a state-sensitive if before its marker/output columns exist. */
        if (!strcmp(op, "sample")) next_phase = 1;
        else if (!strcmp(op, "sample_store")) required = 1;
        break;
    case CTOOLS_CMD_CDESTRING:
        /* parse keeps the converted values for store; any other call frees them */
        if (!strcmp(op, "parse")) next_phase = 1;
        else if (!strcmp(op, "store")) required = 1;
        break;
    case CTOOLS_CMD_CIMPORT:
        if (!strcmp(op, "scan")) next_phase = 1;
        else if (!strcmp(op, "blob") || !strcmp(op, "blobs") || !strcmp(op, "strldta") ||
                 !strcmp(op, "fulldta") || !strcmp(op, "blobmem") ||
                 !strcmp(op, "blobfill") || !strcmp(op, "blobtext")) { required = 1; next_phase = 1; }
        /* A direct load may parse its file without a preceding scan. */
        else if (!strcmp(op, "load")) preserve = 1;
        break;
    case CTOOLS_CMD_CREGHDFE:
        /* fitstart leaves the fit running for fitfinish while Stata posts
         * e(sample); any other call drops it (ctools_async.h) */
        if (!strcmp(op, "fitstart")) next_phase = 5;
        else if (!strcmp(op, "fitfinish")) required = 5;
        /* vce(bootstrap): full_regression retain keeps the model through
         * boot_chunk calls until boot_finish (or any other call) frees it */
        else if (!strcmp(op, "full_regression") && args && strstr(args, " retain")) next_phase = 1;
        else if (!strcmp(op, "boot_chunk")) { required = 1; next_phase = 1; }
        else if (!strcmp(op, "boot_finish")) required = 1;
        /* wildbootstrap(): wild_finish keep leaves the fit for fevce() */
        else if (!strcmp(op, "wild_setup") || !strcmp(op, "wild_chunk")) { required = 1; next_phase = 1; }
        else if (!strcmp(op, "wild_finish")) {
            required = 1;
            if (args && strstr(args, " keep")) next_phase = 1;
        }
        break;
    case CTOOLS_CMD_CPPMLHDFE:
        /* vce(bootstrap): full_regression retain keeps the fit through
         * boot_chunk calls until boot_finish (or any other call) frees it */
        if (!strcmp(op, "full_regression") && args && strstr(args, " retain")) next_phase = 1;
        else if (!strcmp(op, "boot_chunk")) { required = 1; next_phase = 1; }
        else if (!strcmp(op, "boot_finish")) required = 1;
        /* wildbootstrap(): wild_finish keep leaves the fit for fevce() */
        else if (!strcmp(op, "wild_setup") || !strcmp(op, "wild_chunk")) { required = 1; next_phase = 1; }
        else if (!strcmp(op, "wild_finish")) {
            required = 1;
            if (args && strstr(args, " keep")) next_phase = 1;
        }
        break;
    case CTOOLS_CMD_CIVREGHDFE:
        /* vce(bootstrap), fevce(bootstrap): iv_regression retain keeps the
         * model through boot_chunk calls until boot_finish (or any other
         * call) frees it */
        if (!strcmp(op, "iv_regression") && args && strstr(args, " retain")) next_phase = 1;
        else if (!strcmp(op, "boot_chunk")) { required = 1; next_phase = 1; }
        else if (!strcmp(op, "boot_finish")) required = 1;
        /* wildbootstrap(): wild_finish keep leaves the fit for fevce() */
        else if (!strcmp(op, "wild_setup") || !strcmp(op, "wild_chunk")) { required = 1; next_phase = 1; }
        else if (!strcmp(op, "wild_finish")) {
            required = 1;
            if (args && strstr(args, " keep")) next_phase = 1;
        }
        break;
    case CTOOLS_CMD_CREGRESS:
        /* fitstart leaves the fit computing on a thread of its own for
         * fitfinish; any other call joins and frees it */
        if (!strcmp(op, "fitstart")) next_phase = 1;
        else if (!strcmp(op, "fitfinish")) required = 1;
        break;
    case CTOOLS_CMD_CBINARY:
        /* clogistic and cprobit: fitstart leaves the fit computing on a
         * thread of its own for fitfinish; any other call joins and frees it */
        if (!strcmp(op, "fitstart")) next_phase = 1;
        else if (!strcmp(op, "fitfinish")) required = 1;
        break;
    case CTOOLS_CMD_CSORT:
        /* hold keeps the sorted observations for put; any other call frees them */
        if (!strcmp(op, "hold")) next_phase = 1;
        else if (!strcmp(op, "put")) required = 1;
        break;
    case CTOOLS_CMD_CGENERATE:
        /* eval keeps the values for store; any other call frees them */
        if (!strcmp(op, "eval")) next_phase = 1;
        else if (!strcmp(op, "store")) required = 1;
        break;
    case CTOOLS_CMD_CEGEN:
        /* compute keeps the result for store; any other call frees it */
        if (!strcmp(op, "compute")) next_phase = 1;
        else if (!strcmp(op, "store")) required = 1;
        break;
    case CTOOLS_CMD_CCOLLAPSE:
        /* compute keeps the collapsed dataset for store; any other call frees it */
        if (!strcmp(op, "compute")) next_phase = 1;
        else if (!strcmp(op, "store")) required = 1;
        break;
    case CTOOLS_CMD_CRESHAPE:
        /* plan stages the observations; they stay until the store succeeds
         * or restore puts them back */
        if (!strcmp(op, "plan")) next_phase = 1;
        else if (!strcmp(op, "schema")) { required = 1; next_phase = 2; }
        else if (!strcmp(op, "store")) { required = 2; next_phase = 3; }
        else if (!strcmp(op, "restore")) preserve = 1;
        break;
    case CTOOLS_CMD_CGEONEAR:
        /* base and using keep the locations for compute; a long-form
         * compute keeps the pairs for store */
        if (!strcmp(op, "base")) next_phase = 1;
        else if (!strcmp(op, "using")) { required = 1; next_phase = 2; }
        else if (!strcmp(op, "compute")) {
            required = 2;
            if (args && strstr(args, " long")) next_phase = 3;
        }
        else if (!strcmp(op, "store")) required = 3;
        break;
    case CTOOLS_CMD_CINEQ:
        /* compute keeps the results for fetch and store; parse, clear and
         * any other call free them */
        if (!strcmp(op, "compute")) next_phase = 1;
        else if (!strcmp(op, "fetch") || !strcmp(op, "store")) { required = 1; next_phase = 1; }
        break;
    case CTOOLS_CMD_CTSFILL:
        /* plan keeps the layout (and the staged observations) for write or
         * fill; write keeps the stage until clear or restore */
        if (!strcmp(op, "plan")) next_phase = 1;
        else if (!strcmp(op, "write")) { required = 1; next_phase = 1; }
        else if (!strcmp(op, "fill") || !strcmp(op, "restore")) required = 1;
        break;
    case CTOOLS_CMD_CSTATSBY:
        /* plan keeps the groups and results for rows and store; store
         * frees them, and so does any other call */
        if (!strcmp(op, "plan")) next_phase = 1;
        else if (!strcmp(op, "rows")) { required = 1; next_phase = 1; }
        else if (!strcmp(op, "store")) required = 1;
        break;
    case CTOOLS_CMD_CSUMMARIZE:
        /* run keeps the results its matrix had no room for; fetch reads them */
        if (!strcmp(op, "run")) next_phase = 1;
        else if (!strcmp(op, "fetch")) { required = 1; next_phase = 1; }
        break;
    case CTOOLS_CMD_CFUZZYJOIN:
        /* a weights file stays for the master or column call after it; the
         * master data for the using call; the results for the store */
        if (!strcmp(op, "match_weights")) next_phase = 10;
        else if (!strcmp(op, "match_master")) { preserve = 1; next_phase = 1; }
        else if (!strcmp(op, "match_mweights")) { required = 1; next_phase = 1; }
        else if (!strcmp(op, "match_using")) { required = 1; next_phase = 2; }
        else if (!strcmp(op, "match_store")) required = 2;
        else if (!strcmp(op, "match_columns")) preserve = 1;
        else if (!strcmp(op, "link_master")) next_phase = 11;
        else if (!strcmp(op, "link_exclude")) { required = 11; next_phase = 11; }
        else if (!strcmp(op, "link_using")) { required = 11; next_phase = 12; }
        else if (!strcmp(op, "link_layout")) { required = 12; next_phase = 13; }
        else if (!strcmp(op, "link_store")) required = 13;
        break;
    case CTOOLS_CMD_CPARQUET:
        /* start leaves a decode running for scan, which takes it over (or
         * starts afresh); scan keeps the decoded columns for load and
         * blobfile; clear hands them to the release helper, so they are not
         * freed here first */
        if (!strcmp(op, "start")) next_phase = 2;
        else if (!strcmp(op, "scan")) { preserve = 1; next_phase = 1; }
        else if (!strcmp(op, "load") || !strcmp(op, "blobfile") || !strcmp(op, "dictfile")) { required = 1; next_phase = 1; }
        else if (!strcmp(op, "clear")) preserve = 1;
        break;
    case CTOOLS_CMD_CIO:
        if (!strcmp(op, "scan") || !strcmp(op, "scanrange") ||
            !strcmp(op, "scanfirsttab")) next_phase = 1;
        else if (!strcmp(op, "column") || !strcmp(op, "label") ||
                 !strcmp(op, "blob") || !strcmp(op, "textnumbers") ||
                 !strcmp(op, "load")) { required = 1; next_phase = 1; }
        /* clear frees the data itself, on the release helper */
        else if (!strcmp(op, "clear")) preserve = 1;
        break;
    default: break;
    }
    int target_phase = next_phase;
    int same = active && active->owner == cmd->owner;
    if (required && (!same || phase != required)) {
        ctools_command_reset();
        return 198;
    }
    if (!same || (!required && !preserve)) ctools_command_reset();
    active = cmd;
    next_phase = target_phase;
    return 0;
}

void ctools_command_finish(int rc)
{
    if (rc || !next_phase) ctools_command_reset();
    else phase = next_phase;
}
