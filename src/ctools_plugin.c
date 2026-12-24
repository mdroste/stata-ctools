/*
    ctools_plugin.c
    Main plugin entry point for the ctools Stata package

    This is the single entry point for all ctools commands. It dispatches
    to the appropriate command handler based on the first argument.

    ctools_commands.def lists the commands and their handlers.

    From Stata: plugin call ctools_plugin [varlist] [if] [in], "<command> <args>"
*/

#if defined(__linux__) && !defined(_GNU_SOURCE)
#define _GNU_SOURCE  /* dladdr */
#endif
#include <errno.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#ifdef _WIN32
#include <windows.h>
#else
#include <dlfcn.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

#include "stplugin.h"
#include "ctools_config.h"
#include "ctools_threads.h"
#include "ctools_runtime.h"
#include "ctools_cancel.h"
#include "ctools_release.h"
#include "ctools_async.h"
#include "cdistinct/cdistinct_impl.h"
#include "chdfe/chdfe_impl.h"
#include "ctools_version.h"

/*
    Initialize OpenMP safely to avoid conflicts with other OpenMP runtimes
    that may already be loaded (e.g., by Stata's Java VM).

    The KMP_DUPLICATE_LIB_OK environment variable tells the LLVM/Intel OpenMP
    runtime to tolerate multiple copies of the runtime library being loaded.
    Without this, the runtime aborts when it detects another copy.
*/
static int ctools_omp_initialized = 0;

/*
    Keep this image mapped for the life of the process. The OpenMP runtime and
    the persistent thread pool register pthread_atfork handlers and park worker
    threads inside the plugin; if Stata unloads it (e.g. clear all), the next
    fork (shell, !) or pool wakeup would execute unmapped code.
*/
static void ctools_pin_image(void)
{
#ifdef _WIN32
    HMODULE self;
    GetModuleHandleExA(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS | GET_MODULE_HANDLE_EX_FLAG_PIN,
                       (LPCSTR)(void *)&ctools_pin_image, &self);
#else
    Dl_info info;
    if (dladdr((void *)&ctools_pin_image, &info) && info.dli_fname)
        (void)dlopen(info.dli_fname, RTLD_NOW | RTLD_NOLOAD | RTLD_NODELETE);
#endif
}

static void ctools_init_openmp(void)
{
    if (ctools_omp_initialized) return;
    ctools_omp_initialized = 1;
    ctools_pin_image();

#ifdef _OPENMP
    /* Set KMP_DUPLICATE_LIB_OK to prevent abort when another OpenMP runtime
       is already loaded (common with Stata's Java VM) */
    #if defined(__APPLE__) || defined(__linux__)
    setenv("KMP_DUPLICATE_LIB_OK", "TRUE", 0);  /* 0 = don't overwrite if set */
    #elif defined(_WIN32)
    _putenv_s("KMP_DUPLICATE_LIB_OK", "TRUE");
    #endif
#endif
}

/*
    Parse threads(N) argument from command string.
    If found, sets the global thread limit and removes the argument from the string.

    Format: threads(N) where N is a positive integer

    @param cmd_args   [in/out] Command arguments string (modified in place)
    @return           Thread count if found (>0), 0 if not found, -1 on error
*/
static int parse_threads_arg(char *cmd_args)
{
    char *threads_start;
    char *paren_open;
    char *paren_close;
    int num_threads;
    char *rest;

    if (cmd_args == NULL || *cmd_args == '\0') {
        return 0;  /* No args */
    }

    /* Only the leading option token belongs to the dispatcher. */
    threads_start = cmd_args;
    while (*threads_start == ' ' || *threads_start == '\t') threads_start++;
    if (strncmp(threads_start, "threads(", 8) != 0) return 0;

    paren_open = threads_start + 7;  /* Point to '(' */
    if (*paren_open != '(') {
        return 0;  /* Malformed */
    }

    paren_close = strchr(paren_open, ')');
    if (paren_close == NULL || (paren_close[1] != '\0' &&
                               paren_close[1] != ' ' && paren_close[1] != '\t')) {
        return -1;  /* Missing closing paren */
    }

    /* Parse the number - temporarily null-terminate at closing paren */
    *paren_close = '\0';
    int parse_ok = ctools_safe_atoi(paren_open + 1, &num_threads);
    *paren_close = ')';  /* Restore for memmove below */
    if (!parse_ok) {
        return -1;  /* Invalid number format */
    }
    if (num_threads <= 0 || num_threads > CTOOLS_MAX_THREADS) {
        return -1;  /* Invalid number */
    }

    /* Remove the threads() argument from the string:
       Copy everything after "threads(N)" over the threads(...) portion */
    rest = paren_close + 1;
    while (*rest == ' ' || *rest == '\t') rest++;  /* Skip whitespace after ) */

    /* Move the rest of the string over threads(...) */
    memmove(threads_start, rest, strlen(rest) + 1);

    /* Trim trailing whitespace if threads() was at the end */
    size_t len = strlen(cmd_args);
    while (len > 0 && (cmd_args[len-1] == ' ' || cmd_args[len-1] == '\t')) {
        cmd_args[--len] = '\0';
    }

    return num_threads;
}

/*
    Session thread setting from ctools, threads(#): global CTOOLS_THREADS.
    Encoded like ctools_parse_thread_value (>0 set, 0 unset, -1 invalid).
*/
static int session_threads(void)
{
    char value[64] = "";
    if (SF_macro_use("CTOOLS_THREADS", value, (int)sizeof(value)) != 0) return 0;
    return ctools_parse_thread_value(value, 0);
}

static ST_retcode save_thread_local(char *name, int value)
{
    char text[16] = "";
    if (value < 0) snprintf(text, sizeof(text), "invalid");
    else if (value > 0) snprintf(text, sizeof(text), "%d", value);
    return SF_macro_save(name, text);
}

/*
    Thread settings for ctools.ado: "threads_info" reports the policy in
    locals; "threads_save N" saves N to the per-user settings file, or
    removes the saved value when N is 0. No worker threads are started.
*/
static ST_retcode thread_settings_call(const char *args)
{
    const ctools_thread_policy *p;
    char text[32];
    int n = 0, session, effective;
    ST_retcode rc = 0;

    if (strncmp(args, "save ", 5) == 0) {
        if (!ctools_safe_atoi(args + 5, &n) || n < 0 || n > CTOOLS_MAX_THREADS) {
            SF_error("ctools: threads() must be an integer from 1 through 256, or default\n");
            return 198;
        }
        if (ctools_save_thread_setting(n) != 0) {
            char msg[4400];
            const char *path = ctools_thread_policy_get()->settings_path;
            snprintf(msg, sizeof(msg), "ctools: could not update thread setting in %s (%s)\n",
                     path[0] ? path : "home directory", strerror(errno));
            SF_error(msg);
            return 603;
        }
    } else if (strcmp(args, "info") != 0) {
        SF_error("ctools: unknown thread settings request\n");
        return 198;
    }

    p = ctools_thread_policy_get();
    session = session_threads();
    effective = session > 0 ? ctools_clamp_thread_request(session) : p->threads;
    snprintf(text, sizeof(text), "%d", effective);
    rc = rc ? rc : SF_macro_save("_ctools_threads_effective", text);
    snprintf(text, sizeof(text), "%d", p->threads);
    rc = rc ? rc : SF_macro_save("_ctools_threads_default", text);
    rc = rc ? rc : SF_macro_save("_ctools_threads_source", (char *)p->source);
    snprintf(text, sizeof(text), "%d", p->detected);
    rc = rc ? rc : SF_macro_save("_ctools_threads_detected", text);
    snprintf(text, sizeof(text), "%d", p->available);
    rc = rc ? rc : SF_macro_save("_ctools_threads_available", text);
    snprintf(text, sizeof(text), "%d", p->limit);
    rc = rc ? rc : SF_macro_save("_ctools_threads_limit", text);
    snprintf(text, sizeof(text), "%d", CTOOLS_DEFAULT_THREAD_CAP);
    rc = rc ? rc : SF_macro_save("_ctools_threads_cap", text);
    snprintf(text, sizeof(text), "%d", CTOOLS_OPENMP_ENABLED);
    rc = rc ? rc : SF_macro_save("_ctools_threads_openmp", text);
    rc = rc ? rc : save_thread_local("_ctools_threads_session", session);
    rc = rc ? rc : save_thread_local("_ctools_threads_saved", p->saved);
    rc = rc ? rc : save_thread_local("_ctools_threads_env", p->env_ctools);
    rc = rc ? rc : save_thread_local("_ctools_threads_omp", p->env_omp);
    rc = rc ? rc : save_thread_local("_ctools_threads_omp_limit", p->omp_limit);
    rc = rc ? rc : SF_macro_save("_ctools_threads_file", (char *)p->settings_path);
    return rc;
}
#include "csort/csort_impl.h"
#include "creghdfe/creghdfe_impl.h"
#include "civreghdfe/civreghdfe_impl.h"
#include "cimport/cimport_impl.h"
#include "io/cio.h"
#include "io/cparquet.h"
#include "io/cexport_xls.h"
#include "cexport/cexport_impl.h"
#include "cexport/cexport_xlsx.h"
#include "cmerge/cmerge_impl.h"
#include "cqreg/cqreg_impl.h"
#include "cregress/cregress_impl.h"
#include "binary/binary_impl.h"
#include "clogistic/clogistic_impl.h"
#include "cprobit/cprobit_impl.h"
#include "cbinscatter/cbinscatter_impl.h"
#include "cencode/cencode_impl.h"
#include "cwinsor/cwinsor_impl.h"
#include "cdestring/cdestring_impl.h"
#include "creplace/creplace_impl.h"
#include "cgenerate/cgenerate_impl.h"
#include "cdecode/cdecode_impl.h"
#include "csample/csample_impl.h"
#include "cbsample/cbsample_impl.h"
#include "crangestat/crangestat_impl.h"
#include "cpsmatch/cpsmatch_impl.h"
#include "cppmlhdfe/cppmlhdfe_impl.h"
#include "cinterpolate/cinterpolate_impl.h"
#include "csplit/csplit_impl.h"
#include "crangejoin/crangejoin_impl.h"
#include "cjoinby/cjoinby_impl.h"
#include "cgroup/cgroup_impl.h"
#include "ccollapse/ccollapse_impl.h"
#include "cegen/cegen_impl.h"
#include "creshape/creshape_impl.h"
#include "cfuzzyjoin/cfuzzyjoin_impl.h"
#include "csql/csql_impl.h"
#include "cgeonear/cgeonear_impl.h"
#include "cineq/cineq_impl.h"
#include "ctsfill/ctsfill_impl.h"
#include "cstatsby/cstatsby_impl.h"
#include "cappend/cappend_impl.h"
#include "csummarize/csummarize_impl.h"
#include "ctools_mark.h"
#include "formats/ctools_dta.h"
#include "hdfe/hdfe_missing.h"

static const ctools_command_descriptor commands[] = {
#define CTOOLS_COMMAND(name, owner, handler, cleanup) {name, owner, handler, cleanup},
#include "ctools_commands.def"
#undef CTOOLS_COMMAND
};

static int ctools_host_cancel(void)
{
    if (SF_poll) SF_poll();
    return _stata_->stopflag && SW_stopflag;
}

/*
    The text of the caller's local __ctools_args (argument "argslocal"): an ado
    file passes lists there that could exceed Stata's limit on the length of a
    plugin argument. NULL when the local is not set or memory runs out.
*/
static char *read_args_local(void)
{
    for (size_t cap = 4096; cap <= (size_t)64 * 1024 * 1024; cap *= 2) {
        char *buf = (char *)malloc(cap);
        if (!buf) return NULL;
        buf[0] = buf[cap - 1] = '\0';
        if (SF_macro_use("___ctools_args", buf, (ST_int)(cap - 1)) != 0 || !buf[0]) {
            free(buf);
            return NULL;
        }
        /* A longer value is cut without notice: read it again */
        if (strlen(buf) + 2 < cap) return buf;
        free(buf);
    }
    return NULL;
}

/*
    Main plugin entry point.

    Arguments (passed from Stata):
        argv[0]: Command string in format "command args..."
                 First word is the command name, rest are command-specific args

    Returns:
        0 on success, Stata error code on failure
*/
/* Calls that allocate next to nothing and use no thread pool may start while
 * the helper is still returning the memory of the call before them: the
 * second half of a command that computes in one call and stores in the next
 * would otherwise wait for the columns of the first half to be freed. */
static int overlaps_release(const char *args)
{
    const size_t n = strlen(args);
    return n >= 16 && !strncmp(args, "ccollapse ", 10) && !strcmp(args + n - 6, " store");
}

STDLL stata_call(int argc, char *argv[])
{
    char *cmd_str;
    char cmd_local[4096];
    char *cmd_name;
    char *cmd_args;
    char *space_pos;
    ST_retcode rc;
    int thread_count;

    /* A job left running by the last call keeps its call table, also where
     * Stata reset the plugin's (ctools_async.h) */
    ctools_async_reinstall();

    /* Identity queries do not start threads or alter command state. */
    if (argc > 0 && argv[0] && strcmp(argv[0], "version") == 0) {
        ST_retcode version_rc = SF_macro_save("_ctools_plugin_version", CTOOLS_VERSION);
        if (version_rc) return version_rc;
        /* _ctools_load refuses a plugin whose protocol differs from the ado's. */
        version_rc = SF_macro_save("_ctools_plugin_protocol", CTOOLS_PROTOCOL);
        if (version_rc) return version_rc;
        version_rc = SF_macro_save("_ctools_plugin_hdfe_screen", "1");
        if (version_rc) return version_rc;
        version_rc = SF_macro_save("_ctools_plugin_hdfe_markout", "1");
        if (version_rc) return version_rc;
        version_rc = SF_macro_save("_ctools_plugin_hdfe_fvlevels", "1");
        if (version_rc) return version_rc;
        return SF_macro_save("_ctools_plugin_revision", CTOOLS_BUILD_REVISION);
    }

    /* Read-only monotonic clock query: preserve phase caches and caller timers. */
    if (argc > 0 && argv[0] && strcmp(argv[0], "clock") == 0) {
        char seconds[32];
        snprintf(seconds, sizeof(seconds), "%.17g", ctools_timer_seconds());
        return SF_macro_save("_ctools_clock_value", seconds);
    }

    /* The previous command's memory is returned before this one allocates */
    if (!(argc > 0 && argv[0] && overlaps_release(argv[0])))
        ctools_release_wait();

    /* Initialize OpenMP safely before any parallel code runs */
    ctools_init_openmp();

    /* Capture the true system thread count on first call, before any
     * external plugin (reghdfe, gtools, etc.) can pollute it */
    ctools_init_thread_count();

    /* Reset thread limit to default at start of each call */
    ctools_reset_max_threads();

    if (argc > 0 && argv[0] && strncmp(argv[0], "threads_", 8) == 0) {
        return thread_settings_call(argv[0] + 8);
    }

    /* Check for arguments */
    if (argc < 1 || argv[0] == NULL || strlen(argv[0]) == 0) {
        SF_error("ctools: no command specified\n");
        ctools_command_reset();
        return 198;
    }

    /* Make a copy of the command string to parse: on the stack unless it is
     * long, so a call that writes back held observations (csort put, creshape
     * store, a rollback) cannot fail here. Should the heap copy fail, the
     * state stays: what an earlier call holds may be the only copy. */
    const size_t cmd_bytes = strlen(argv[0]) + 1;
    cmd_str = cmd_bytes <= sizeof(cmd_local) ? cmd_local : (char *)malloc(cmd_bytes);
    if (cmd_str == NULL) {
        SF_error("ctools: memory allocation failed\n");
        return 920;
    }
    memcpy(cmd_str, argv[0], cmd_bytes);

    /* Find the first space to separate command from args */
    space_pos = strpbrk(cmd_str, " \t\r\n");
    if (space_pos != NULL) {
        *space_pos = '\0';
        cmd_name = cmd_str;
        cmd_args = space_pos + 1;
        /* Skip leading whitespace in args */
        while (*cmd_args == ' ' || *cmd_args == '\t') cmd_args++;
    } else {
        cmd_name = cmd_str;
        cmd_args = "";
    }

    char *long_args = NULL;
    if (!strcmp(cmd_args, "argslocal")) {
        long_args = read_args_local();
        if (long_args == NULL) {
            SF_error("ctools: could not read the plugin arguments\n");
            if (cmd_str != cmd_local) free(cmd_str);
            ctools_command_reset();
            return 920;
        }
        cmd_args = long_args;
        while (*cmd_args == ' ' || *cmd_args == '\t') cmd_args++;
    }

    /* Parse threads(N) argument and set thread limit if specified */
    thread_count = parse_threads_arg(cmd_args);
    if (thread_count < 0) {
        SF_error("ctools: threads() must be an integer from 1 through 256\n");
        free(long_args);
        if (cmd_str != cmd_local) free(cmd_str);
        ctools_command_reset();
        return 198;
    }
    if (thread_count == 0) {
        /* No threads() option: the session setting applies, if any. */
        thread_count = session_threads();
        if (thread_count < 0) {
            SF_error("ctools: global CTOOLS_THREADS must be an integer from 1 through 256; "
                     "clear it with ctools, threads(default)\n");
            free(long_args);
            if (cmd_str != cmd_local) free(cmd_str);
            ctools_command_reset();
            return 198;
        }
    }
    if (thread_count > 0) {
        /* More threads than usable CPUs only adds contention. */
        ctools_set_max_threads(ctools_clamp_thread_request(thread_count));
    }

    const ctools_command_descriptor *command = NULL;
    for (size_t i = 0; i < sizeof(commands) / sizeof(commands[0]); i++) {
        if (!strcmp(cmd_name, commands[i].name)) { command = &commands[i]; break; }
    }
    rc = ctools_command_begin(command, cmd_args);
    if (!rc) {
        ctools_cancel_begin(ctools_host_cancel);
        /* the command's final cleanup may leave its memory to a helper
         * thread, which returns it while Stata goes on */
        ctools_release_open();
        rc = command->handler(cmd_args);
        ctools_release_end();
        ctools_cancel_end();
    }
    else SF_error("ctools: unknown command or invalid command phase\n");

    free(long_args);
    if (cmd_str != cmd_local) free(cmd_str);
    ctools_command_finish(rc);

    /* Clean up thread pool at end of each plugin call: after the queued
     * memory, on the helper thread when the command queued any (no pool
     * work is pending here; every submit waits for its tasks) */
    ctools_release_close(ctools_async_active() ? NULL : ctools_destroy_global_pool);

    return rc;
}
