/*
    ctsfill_impl.c
    C-accelerated tsfill: plugin calls and state

    Plugin calls, in order:

    plan ppos=<#> tpos=<#> ttype=<1-5> full=<0|1> delta=<scalar> stage=<0|1>
         verbose=<0|1>
        ppos and tpos are the positions of the panel (0 = none) and time
        variables in the varlist (the ado passes just those two), ttype the
        time variable's storage type (byte .. double), delta the name of a
        scalar holding the delta. Loads panel and time, orders them as tsfill
        sorts and finds the gaps as tsfill does (ctsfill_plan.c); with stage
        the output layout is kept for a staged write. Nothing in Stata
        changes. Sets local _ctsfill_route:
            error_full      full with a missing time (r(451))
            error_repeated  repeated time values (r(451))
            toomany         more than 2,147,483,647 observations would result
            tsfill          the gaps are not on the delta grid: run tsfill
            sort            nothing to add: tsfill only sorts
            add             observations to add (staged or medium route)
        and _ctsfill_nadd, _ctsfill_nout, _ctsfill_groups, _ctsfill_sorted
        (1 when the rows are already in panel and time order).

    write stage=1 tpos=<#> ppos=<#> [verbose=1]
        After an add plan, with every variable of the dataset in order and
        their storage types in local __ctsfill_types: copies every
        observation into the stage (ctsfill_stage.c). Sets local
        _ctsfill_staged to 1, or to 0 when the data cannot be staged (strL,
        str2045) or there is no memory for it; the ado then takes the medium
        route. Nothing in Stata changes.

    write gen=<0|1> [keep=1] [verbose=1]
        After the ado emptied the dataset, created the marker variable
        (gen=1, last in the varlist) and set obs to nout: writes the filled
        dataset and hands the stage to the release helper. Sets local
        _ctsfill_wrc instead of failing, and then keeps the stage for the
        restore (as keep=1 always does: the validation hook for a later
        failure).

    write restore=1
        Writes the staged observations back in their original order into
        observations 1..N and releases everything. Sets local _ctsfill_wrc;
        on a failure the stage is kept, so that the ado (or ctsfill, restore)
        can try again.

    write info=1
        Sets local _ctsfill_held to the number of staged observations (0
        when nothing is held).

    (Every one of these is a write call because the command registry keeps
    the state only from a plan call through write calls.)

    fill ppos=<#> tpos=<#> gpos=<#> [verbose=1]
        The medium route, after set obs: writes panel, time and marker of the
        added observations at the end of the data (positions in the varlist;
        0 = none).

    restore
        As write restore=1, but the state is released on a failure too.

    clear
        Releases everything.
*/
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#include "stplugin.h"
#include "ctools_types.h"
#include "ctools_runtime.h"
#include "ctools_config.h"
#include "ctools_parse.h"
#include "ctools_order.h"
#include "ctools_spi.h"
#include "ctsfill_impl.h"
#include "ctsfill_internal.h"

#define CTSF_MODULE "ctsfill"

static struct
{
    int staged;
    int nvars; /* variables of the stage call */
    int tpos, ppos;
    size_t nobs;
    ctsf_plan plan;
    ctsf_stage stage;
} st;

void ctsfill_cleanup_state(void)
{
    ctsf_plan_release(&st.plan);
    ctsf_stage_release(&st.stage);
    memset(&st, 0, sizeof(st));
    ctsf_plan_init(&st.plan);
    ctsf_stage_init(&st.stage);
}

static ST_retcode ctsf_fail(ST_retcode rc)
{
    ctsfill_cleanup_state();
    return rc;
}

static ST_retcode ctsf_local_size(const char *name, size_t v)
{
    char buf[32];
    snprintf(buf, sizeof(buf), "%zu", v);
    return SF_macro_save((char *)name, buf);
}

/* Whether the rows are already in (panel, time) order */
static int ctsf_in_order(const double *panel, const double *time, size_t n)
{
    int bad = 0;
    const int threads = n >= 100000 ? ctools_get_max_threads() : 1;
    (void)threads;
#pragma omp parallel for schedule(static) reduction(| : bad) num_threads(threads) if (threads > 1)
    for (size_t i = 1; i < n; i++)
    {
        if (panel && panel[i - 1] != panel[i])
            bad |= panel[i - 1] > panel[i];
        else
            bad |= time[i - 1] > time[i];
    }
    return !bad;
}

static ST_retcode ctsf_plan_call(const char *args)
{
    ctsfill_cleanup_state();
    int ppos = 0, tpos = 0, ttype = 0, full = 0, stage = 0, verbose = 0;
    char dname[64] = {0};
    if (ctools_parse_int_option(args, "ppos", &ppos) != CTOOLS_PARSE_OK ||
        ctools_parse_int_option(args, "tpos", &tpos) != CTOOLS_PARSE_OK ||
        ctools_parse_int_option(args, "ttype", &ttype) != CTOOLS_PARSE_OK ||
        ctools_parse_int_option(args, "full", &full) != CTOOLS_PARSE_OK ||
        ctools_parse_int_option(args, "stage", &stage) != CTOOLS_PARSE_OK ||
        ctools_parse_string_option(args, "delta", dname, sizeof(dname)) != CTOOLS_PARSE_OK)
        return ctsf_fail(198);
    if (ctools_parse_int_option(args, "verbose", &verbose) == CTOOLS_PARSE_INVALID)
        return ctsf_fail(198);
    const int nvars = SF_nvars();
    if (tpos < 1 || tpos > nvars || ppos < 0 || ppos > nvars || ppos == tpos || ttype < 1 ||
        ttype > 5)
        return ctsf_fail(198);
    double delta = 0;
    if (SF_scal_use(dname, &delta))
        return ctsf_fail(198);
    const size_t n = (size_t)SF_nobs();
    double t[4] = {0};
    t[0] = ctools_timer_seconds();

    /* Only panel and time decide the route: the other variables are copied
     * later, and only when the staged route needs them. */
    int vars[2], keys[2] = {0, 1};
    size_t nk = 0;
    if (ppos)
        vars[nk++] = ppos;
    vars[nk++] = tpos;
    ctools_filtered_data fd;
    ctools_filtered_data_init(&fd);
    stata_data *kd = &fd.data;
    stata_retcode lrc = STATA_OK;
    if (n)
        lrc = ctools_data_load(&fd, vars, nk, 0, 0, CTOOLS_LOAD_SKIP_IF | CTOOLS_LOAD_NO_SORT_ORDER);
    if (lrc)
    {
        ctools_filtered_data_free(&fd);
        if (lrc == STATA_ERR_MEMORY)
            ctools_error_alloc(CTSF_MODULE);
        return ctsf_fail(ctools_stata_rc(lrc));
    }
    if (n && (kd->nobs != n || kd->vars[nk - 1].type != STATA_TYPE_DOUBLE ||
              (ppos && kd->vars[0].type != STATA_TYPE_DOUBLE)))
    {
        ctools_filtered_data_free(&fd);
        return ctsf_fail(109);
    }
    const double *panel = n && ppos ? kd->vars[0].data.dbl : NULL;
    const double *time = n ? kd->vars[nk - 1].data.dbl : NULL;
    t[1] = ctools_timer_seconds();

    /* (panel, time) order: tsfill sorts first */
    const perm_idx_t *order = NULL;
    if (n > 1 && !ctsf_in_order(panel, time, n))
    {
        stata_retcode orc = STATA_OK;
        kd->sort_order = (perm_idx_t *)ctools_aligned_alloc(CACHE_LINE_SIZE, n * sizeof(perm_idx_t));
        if (!kd->sort_order)
            orc = STATA_ERR_MEMORY;
        else
        {
            for (size_t i = 0; i < n; i++)
                kd->sort_order[i] = (perm_idx_t)i;
            orc = ctools_order_stable(kd, keys, nk);
        }
        if (orc)
        {
            ctools_filtered_data_free(&fd);
            if (orc == STATA_ERR_MEMORY)
                ctools_error_alloc(CTSF_MODULE);
            return ctsf_fail(ctools_stata_rc(orc));
        }
        order = kd->sort_order;
    }
    t[2] = ctools_timer_seconds();

    ctsf_input in = {panel, time, order, n, delta, full != 0, ttype};
    int prc = ctsf_plan_build(&in, stage != 0, &st.plan);
    ctools_filtered_data_release(&fd);
    if (prc)
    {
        ctools_error_alloc(CTSF_MODULE);
        return ctsf_fail(920);
    }
    t[3] = ctools_timer_seconds();

    const char *route = "add";
    switch (st.plan.status)
    {
    case CTSF_ERR_FULL_MISSING:
        route = "error_full";
        break;
    case CTSF_ERR_REPEATED:
        route = "error_repeated";
        break;
    case CTSF_TOO_MANY:
        route = "toomany";
        break;
    case CTSF_FALLBACK:
        route = "tsfill";
        break;
    default:
        if (st.plan.nadd == 0)
            route = "sort";
        break;
    }
    st.nobs = n;

    ST_retcode rc = SF_macro_save("_ctsfill_route", (char *)route);
    if (!rc)
        rc = ctsf_local_size("_ctsfill_nadd", st.plan.nadd);
    if (!rc)
        rc = ctsf_local_size("_ctsfill_nout", st.plan.nout ? st.plan.nout : n + st.plan.nadd);
    if (!rc)
        rc = ctsf_local_size("_ctsfill_groups", st.plan.ngroups);
    if (!rc)
        rc = ctsf_local_size("_ctsfill_sorted", (size_t)(st.plan.in_order != 0));
    if (!rc && verbose)
    {
        rc = ctools_scal_save("_ctsfill_time_load", t[1] - t[0]);
        if (!rc)
            rc = ctools_scal_save("_ctsfill_time_order", t[2] - t[1]);
        if (!rc)
            rc = ctools_scal_save("_ctsfill_time_plan", t[3] - t[2]);
        if (!rc)
            rc = ctools_scal_save("_ctsfill_threads_max", (double)ctools_get_max_threads());
        if (!rc)
            rc = ctools_scal_save("_ctsfill_openmp_enabled", (double)CTOOLS_OPENMP_ENABLED);
    }
    if (rc)
        return ctsf_fail(rc);
    /* Keep only what a later call uses: the added rows for the medium
     * route, and the layout for the staged one */
    if (strcmp(route, "add"))
        ctsf_plan_free(&st.plan);
    return 0;
}

/* The ado's storage types of the varlist, from local __ctsfill_types */
static int ctsf_read_types(size_t nvars, int *type, int *width)
{
    size_t cap = nvars * 9 + 64;
    char *buf = (char *)malloc(cap);
    if (!buf)
        return -2;
    buf[0] = '\0';
    int rc = -1;
    if (SF_macro_use("___ctsfill_types", buf, (ST_int)(cap - 1)) == 0 && strlen(buf) + 2 < cap)
        rc = ctsf_parse_types(buf, nvars, type, width);
    free(buf);
    return rc;
}

static ST_retcode ctsf_stage_call(const char *args)
{
    int tpos = 0, ppos = 0, verbose = 0;
    if (ctools_parse_int_option(args, "tpos", &tpos) != CTOOLS_PARSE_OK ||
        ctools_parse_int_option(args, "ppos", &ppos) != CTOOLS_PARSE_OK ||
        ctools_parse_int_option(args, "verbose", &verbose) == CTOOLS_PARSE_INVALID)
        return ctsf_fail(198);
    const int nvars = SF_nvars();
    if (!st.plan.src || st.staged || (size_t)SF_nobs() != st.nobs || st.nobs == 0 || tpos < 1 ||
        tpos > nvars || ppos < 0 || ppos > nvars || ppos == tpos)
        return ctsf_fail(198);
    const double t0 = ctools_timer_seconds();
    int *type = (int *)malloc((size_t)nvars * sizeof(int));
    int *width = (int *)malloc((size_t)nvars * sizeof(int));
    if (!type || !width)
    {
        free(type);
        free(width);
        ctools_error_alloc(CTSF_MODULE);
        return ctsf_fail(920);
    }
    int trc = ctsf_read_types((size_t)nvars, type, width);
    if (trc == -2)
    {
        free(type);
        free(width);
        ctools_error_alloc(CTSF_MODULE);
        return ctsf_fail(920);
    }
    if (trc < 0 || (trc == 0 && (type[tpos - 1] == CTSF_TYPE_STR ||
                                 (ppos && type[ppos - 1] == CTSF_TYPE_STR))))
    {
        free(type);
        free(width);
        ctools_error(CTSF_MODULE, "the storage types of the variables were not passed");
        return ctsf_fail(198);
    }
    int staged = 0;
    if (trc == 0)
    {
        stata_retcode src = ctsf_stage_load(&st.stage, type, width, (size_t)nvars, st.nobs);
        if (src == STATA_OK)
            staged = 1;
        else if (src != STATA_ERR_MEMORY && src != STATA_ERR_UNSUPPORTED_TYPE)
        {
            free(type);
            free(width);
            return ctsf_fail(ctools_stata_rc(src));
        }
    }
    free(type);
    free(width);
    const double t1 = ctools_timer_seconds();
    st.staged = staged;
    st.nvars = nvars;
    st.tpos = tpos;
    st.ppos = ppos;
    if (!staged)
    {
        /* The medium route needs only the added rows */
        free(st.plan.src);
        st.plan.src = NULL;
    }
    ST_retcode rc = SF_macro_save("_ctsfill_staged", staged ? "1" : "0");
    if (!rc && verbose)
        rc = ctools_scal_save("_ctsfill_time_stage", t1 - t0);
    if (rc)
        return ctsf_fail(rc);
    return 0;
}

static ST_retcode ctsf_save_wrc(stata_retcode rc)
{
    char buf[16];
    snprintf(buf, sizeof(buf), "%d", rc ? (int)ctools_stata_rc(rc) : 0);
    return SF_macro_save("_ctsfill_wrc", buf);
}

/* The staged rows back into observations 1..N. 0 on success. */
static stata_retcode ctsf_put_back(void)
{
    if (!st.staged || SF_nvars() < st.nvars || (size_t)SF_nobs() < st.nobs)
        return STATA_ERR_INVALID_INPUT;
    return ctsf_store_layout(&st.stage, NULL, -1, -1, 0);
}

static ST_retcode ctsf_write_call(const char *args)
{
    int gen = 0, verbose = 0, keep = 0, stage = 0, restore = 0, info = 0;
    if (ctools_parse_int_option(args, "stage", &stage) == CTOOLS_PARSE_INVALID ||
        ctools_parse_int_option(args, "restore", &restore) == CTOOLS_PARSE_INVALID ||
        ctools_parse_int_option(args, "info", &info) == CTOOLS_PARSE_INVALID ||
        ctools_parse_int_option(args, "gen", &gen) == CTOOLS_PARSE_INVALID ||
        ctools_parse_int_option(args, "keep", &keep) == CTOOLS_PARSE_INVALID ||
        ctools_parse_int_option(args, "verbose", &verbose) == CTOOLS_PARSE_INVALID)
        return ctsf_fail(198);
    if (stage)
        return ctsf_stage_call(args);
    if (info)
        return ctsf_local_size("_ctsfill_held", st.staged ? st.nobs : 0);
    if (restore)
    {
        stata_retcode rc = ctsf_put_back();
        if (rc)
            ctools_error(CTSF_MODULE, "the original observations could not be written back");
        ST_retcode mrc = ctsf_save_wrc(rc);
        /* A failure keeps the stage for another try */
        if (!rc || mrc)
            ctsfill_cleanup_state();
        return mrc;
    }
    if (!st.staged || SF_nvars() != st.nvars + (gen != 0) || (size_t)SF_nobs() != st.plan.nout)
        return ctsf_fail(198);
    const double t0 = ctools_timer_seconds();
    stata_retcode rc = ctsf_store_layout(&st.stage, &st.plan, st.tpos - 1, st.ppos - 1,
                                         gen ? st.nvars + 1 : 0);
    const double t1 = ctools_timer_seconds();
    if (rc)
        ctools_error(CTSF_MODULE, "the filled data could not be written");
    ST_retcode mrc = ctsf_save_wrc(rc);
    if (!mrc && verbose)
        mrc = ctools_scal_save("_ctsfill_time_write", t1 - t0);
    /* the write is the largest parallel step: show its thread limit */
    if (!mrc && verbose)
        mrc = ctools_scal_save("_ctsfill_threads_max", (double)ctools_get_max_threads());
    if (mrc)
        return ctsf_fail(mrc);
    /* Done with: the release helper returns the stage after the call */
    if (!rc && !keep)
        ctsfill_cleanup_state();
    return 0;
}

static ST_retcode ctsf_fill_call(const char *args)
{
    int ppos = 0, tpos = 0, gpos = 0, verbose = 0;
    if (ctools_parse_int_option(args, "ppos", &ppos) != CTOOLS_PARSE_OK ||
        ctools_parse_int_option(args, "tpos", &tpos) != CTOOLS_PARSE_OK ||
        ctools_parse_int_option(args, "gpos", &gpos) != CTOOLS_PARSE_OK)
        return ctsf_fail(198);
    if (ctools_parse_int_option(args, "verbose", &verbose) == CTOOLS_PARSE_INVALID)
        return ctsf_fail(198);
    const int nv = SF_nvars();
    if (tpos < 1 || tpos > nv || ppos < 0 || ppos > nv || gpos < 0 || gpos > nv ||
        st.staged || !st.plan.fill_time || (size_t)SF_nobs() != st.nobs + st.plan.nadd ||
        (st.plan.fill_panel != NULL) != (ppos != 0))
        return ctsf_fail(198);
    const double t0 = ctools_timer_seconds();
    stata_retcode rc = ctsf_store_fills(&st.plan, ppos, tpos, gpos, st.nobs + 1);
    const double t1 = ctools_timer_seconds();
    ctsfill_cleanup_state();
    if (rc)
    {
        ctools_error(CTSF_MODULE, "the added observations could not be written");
        return ctools_stata_rc(rc);
    }
    ST_retcode mrc = 0;
    if (verbose)
        mrc = ctools_scal_save("_ctsfill_time_write", t1 - t0);
    if (!mrc && verbose)
        mrc = ctools_scal_save("_ctsfill_threads_max", (double)ctools_get_max_threads());
    return mrc;
}

static ST_retcode ctsf_restore_call(void)
{
    stata_retcode rc = ctsf_put_back();
    if (rc)
        ctools_error(CTSF_MODULE, "the original observations could not be restored");
    ctsfill_cleanup_state();
    return rc ? ctools_stata_rc(rc) : 0;
}

ST_retcode ctsfill_main(const char *args)
{
    if (!args)
        return ctsf_fail(198);
    while (*args == ' ' || *args == '\t')
        args++;
    if (!strcmp(args, "clear"))
    {
        ctsfill_cleanup_state();
        return 0;
    }
    if (!strcmp(args, "restore"))
        return ctsf_restore_call();
    if (!strncmp(args, "plan ", 5))
        return ctsf_plan_call(args + 5);
    if (!strncmp(args, "write ", 6))
        return ctsf_write_call(args + 6);
    if (!strncmp(args, "fill ", 5))
        return ctsf_fill_call(args + 5);
    return ctsf_fail(198);
}
