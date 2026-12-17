/*
 * creghdfe_impl.c
 *
 * Main entry point and dispatcher for creghdfe command
 * Part of the ctools Stata plugin suite
 *
 * This file provides the main entry point that dispatches to:
 *   - creghdfe_hdfe.c: HDFE initialization, singleton detection
 *   - creghdfe_main.c: Full regression (init + partial out + OLS + VCE)
 */

#include "creghdfe_impl.h"
#include "../ctools_async.h"
#include "creghdfe_hdfe.h"
#include "creghdfe_regress.h"
#include "creghdfe_boot.h"
#include "../ctools_parse.h"
#include "../ctools_spi.h"

#include <stdlib.h>
#include <string.h>
#include <stdio.h>

static ST_retcode creghdfe_async_job(void *arg)
{
    (void)arg;
    return creghdfe_full_regression(0);
}

/* "fitstart": the fit of full_regression, on a thread of its own once the
 * sample is final (ctools_async.h): __creghdfe_started is 1 when the fit
 * goes on after this call, for "fitfinish", and 0 when it is done. Any other
 * plugin call first drops it (creghdfe_cleanup_state). */
static ST_retcode creghdfe_fitstart(void)
{
    int started = 0;
    creghdfe_async_detach_hook = ctools_async_detach;
    ST_retcode rc = ctools_async_run(creghdfe_async_job, NULL, &started);
    creghdfe_async_detach_hook = NULL;
    if (!rc && !started) rc = ctools_scal_save("__creghdfe_started", 0.0);
    return rc;
}

/* "fitfinish": the rest of fitstart's fit, and its results */
static ST_retcode creghdfe_fitfinish(void)
{
    ST_retcode rc = ctools_async_finish();
    ST_retcode stall_rc = ctools_scal_save("__creghdfe_async_stalls", (ST_double)ctools_async_stalls());
    return rc ? rc : stall_rc;
}

/*
 * Main entry point for creghdfe command.
 * Parses the subcommand and dispatches to appropriate handler.
 */
ST_retcode creghdfe_main(const char *args)
{
    char *args_copy;
    char *subcommand;
    char *space_pos;
    ST_retcode rc;

    /* Handle empty args */
    if (args == NULL || strlen(args) == 0) {
        SF_error("creghdfe: no subcommand specified\n");
        return 198;
    }

    /* Make a copy to parse */
    args_copy = strdup(args);
    if (args_copy == NULL) {
        SF_error("creghdfe: memory allocation failed\n");
        return 920;
    }

    /* Extract subcommand (first word) */
    space_pos = strchr(args_copy, ' ');
    if (space_pos != NULL) {
        *space_pos = '\0';
    }
    subcommand = args_copy;

    /* vce(bootstrap) is linked here, not into the fit (creghdfe_hdfe.h) */
    creghdfe_boot_install();
    creghdfe_async_drop_hook = ctools_async_drop;

    /* Dispatch to appropriate handler */
    if (strcmp(subcommand, "full_regression") == 0) {
        /* retain keeps the model for vce(bootstrap) (ctools_runtime.c
         * holds the command in phase 1 until boot_finish) */
        rc = creghdfe_full_regression(ctools_parse_bool_option(args, "retain"));
    }
    else if (strcmp(subcommand, "fitstart") == 0) {
        /* the fit, finished by fitfinish while Stata posts e(sample) */
        rc = creghdfe_fitstart();
    }
    else if (strcmp(subcommand, "fitfinish") == 0) {
        rc = creghdfe_fitfinish();
    }
    else if (strcmp(subcommand, "fitdrop") == 0) {
        /* the phase reset at the start of this call dropped the fit */
        rc = 0;
    }
    else if (strcmp(subcommand, "boot_chunk") == 0) {
        rc = creghdfe_boot_chunk(args);
    }
    else if (strcmp(subcommand, "boot_finish") == 0) {
        rc = creghdfe_boot_finish(args);
    }
    else if (strcmp(subcommand, "wild_setup") == 0) {
        rc = creghdfe_wild_setup(args);
    }
    else if (strcmp(subcommand, "wild_chunk") == 0) {
        rc = creghdfe_wild_chunk(args);
    }
    else if (strcmp(subcommand, "wild_finish") == 0) {
        rc = creghdfe_wild_finish(args);
    }
    else if (strcmp(subcommand, "boot_release") == 0) {
        /* The phase reset at the start of this call freed the model */
        creghdfe_boot_release();
        rc = 0;
    }
    else {
        char msg[256];
        snprintf(msg, sizeof(msg), "creghdfe: unknown subcommand '%s'\n", subcommand);
        SF_error(msg);
        free(args_copy);
        return 198;
    }

    free(args_copy);
    return rc;
}
