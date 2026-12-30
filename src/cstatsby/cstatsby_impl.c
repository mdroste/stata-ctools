/*
 * cstatsby_impl.c
 *
 * The plugin side of cstatsby: the plan, rows and store calls
 * (cstatsby_impl.h describes their arguments).
 *
 * plan reads the marked observations of the by() variables, the command's
 * variables and the weight in one tiled pass. The groups are those of
 * ccollapse (cc_group_rows: numbered in the sort order of their keys, rows
 * ascending within a group), formed over the observations that statsby
 * groups: those without a missing by() value, or all of them with missing.
 * Each row of the result dataset is a sample of rows: a group, or every
 * marked observation (total, and the empty subset). The results of a
 * sample come from cstatsby_stats.c, the unweighted summarize percentiles
 * from ccollapse's selection (cc_compute_quantiles, which agrees with
 * summarize, detail) and the weighted ones from csummarize. Samples are
 * independent: workers take rows of the result dataset.
 *
 * The first call statsby makes, the command on the whole sample, decides
 * the result variables' names and the command's validity; the ado leaves it
 * out when the plugin computes the results. plan therefore checks that
 * call: a negative aweight or fweight, a noninteger fweight (the command
 * fails on the whole sample) or a whole-sample regress the plugin would not
 * vouch for sets __cstatsby_ok to 0, and the ado runs statsby's own steps.
 *
 * Nothing in the dataset changes until store, which writes into the result
 * dataset the ado has made; rows writes only the three variables it is
 * given.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "stplugin.h"
#include "cstatsby_impl.h"
#include "cstatsby_internal.h"
#include "ccollapse/ccollapse_internal.h"
#include "csummarize/csummarize_internal.h"
#include "ctools_alloc.h"
#include "ctools_arena.h"
#include "ctools_cancel.h"
#include "ctools_config.h"
#include "ctools_data_io.h"
#include "ctools_parse.h"
#include "ctools_runtime.h"
#include "ctools_spi.h"

/* At most this many by() variables with subsets (2^16 subsets) */
#define CSB_MAX_SUBSET_VARS 16
/* At most this many by() variables (the grouping views) */
#define CSB_MAX_BY 64
/* Groups of at least this many rows are computed one at a time with every
 * thread (regress: its blocks in parallel) */
#define CSB_LARGE_GROUP ((size_t)1 << 17)

/* ===========================================================================
   What plan keeps for rows and store
   =========================================================================== */

static struct
{
    int ready;
    size_t nby, nitems, nrows;
    stata_data out;        /* nby by() columns, nitems results, the status */
    perm_idx_t *sobs;      /* observation numbers of the groups Stata runs */
    size_t nsobs;
    double *sstart;        /* [nstata + 1] one-based starts in sobs */
    double *srow;          /* [nstata] one-based rows of the result dataset */
    size_t nstata;
} csb_state;

void cstatsby_cleanup_state(void)
{
    stata_data_free(&csb_state.out);
    free(csb_state.sobs);
    free(csb_state.sstart);
    free(csb_state.srow);
    memset(&csb_state, 0, sizeof(csb_state));
}

/* ===========================================================================
   Arguments
   =========================================================================== */

typedef struct
{
    csb_kind kind;
    csb_wtype wtype;
    size_t nby, nvar, nitems;
    int detail, meanonly, cons, missing, total, subsets, marker, lastrow, verbose;
    csb_item *items;
} csb_config;

static int csb_parse_item(const char *word, csb_item *item)
{
    static const struct
    {
        const char *name;
        csb_item_code code;
    } names[] = {
        {"e:N", CSB_ITEM_E_N},         {"e:df_m", CSB_ITEM_E_DF_M},   {"e:df_r", CSB_ITEM_E_DF_R},
        {"e:F", CSB_ITEM_E_F},         {"e:r2", CSB_ITEM_E_R2},       {"e:rmse", CSB_ITEM_E_RMSE},
        {"e:mss", CSB_ITEM_E_MSS},     {"e:rss", CSB_ITEM_E_RSS},     {"e:r2_a", CSB_ITEM_E_R2_A},
        {"e:ll", CSB_ITEM_E_LL},       {"e:ll_0", CSB_ITEM_E_LL_0},   {"e:rank", CSB_ITEM_E_RANK},
        {"r:N", CSB_ITEM_R_N},         {"r:sum_w", CSB_ITEM_R_SUM_W}, {"r:mean", CSB_ITEM_R_MEAN},
        {"r:Var", CSB_ITEM_R_VAR},     {"r:sd", CSB_ITEM_R_SD},       {"r:min", CSB_ITEM_R_MIN},
        {"r:max", CSB_ITEM_R_MAX},     {"r:sum", CSB_ITEM_R_SUM},
        {"r:skewness", CSB_ITEM_R_SKEWNESS},                          {"r:kurtosis", CSB_ITEM_R_KURTOSIS},
        {"miss", CSB_ITEM_MISSING},
    };
    item->param = 0;
    for (size_t k = 0; k < sizeof(names) / sizeof(names[0]); k++)
    {
        if (!strcmp(word, names[k].name))
        {
            item->code = names[k].code;
            return 0;
        }
    }
    char *end = NULL;
    if (!strncmp(word, "b:", 2) || !strncmp(word, "se:", 3))
    {
        const char *num = word[0] == 'b' ? word + 2 : word + 3;
        long j = strtol(num, &end, 10);
        if (end == num || *end || j < 0 || j > 100000)
            return -1;
        item->code = word[0] == 'b' ? CSB_ITEM_B : CSB_ITEM_SE;
        item->param = (int)j;
        return 0;
    }
    if (!strncmp(word, "r:p", 3))
    {
        long p = strtol(word + 3, &end, 10);
        if (end == word + 3 || *end || csb_pct_slot((int)p) < 0)
            return -1;
        item->code = CSB_ITEM_R_PCT;
        item->param = (int)p;
        return 0;
    }
    return -1;
}

static int csb_parse_config(const char *args, csb_config *c)
{
    int nby = -1, nvar = -1, nitems = -1, ilen = -1;
    char kind[16] = "", wtype[16] = "";
    memset(c, 0, sizeof(*c));
    if (ctools_parse_int_option(args, "nby", &nby) != CTOOLS_PARSE_OK || nby < 1 ||
        nby > CSB_MAX_BY ||
        ctools_parse_int_option(args, "nvar", &nvar) != CTOOLS_PARSE_OK || nvar < 0 ||
        ctools_parse_int_option(args, "nitems", &nitems) != CTOOLS_PARSE_OK || nitems < 0 ||
        ctools_parse_string_option(args, "kind", kind, sizeof(kind)) != CTOOLS_PARSE_OK ||
        ctools_parse_string_option(args, "wtype", wtype, sizeof(wtype)) != CTOOLS_PARSE_OK)
        return 198;
    c->nby = (size_t)nby;
    c->nvar = (size_t)nvar;
    c->nitems = (size_t)nitems;
    if (!strcmp(kind, "none"))
        c->kind = CSB_KIND_NONE;
    else if (!strcmp(kind, "count"))
        c->kind = CSB_KIND_COUNT;
    else if (!strcmp(kind, "summarize"))
        c->kind = CSB_KIND_SUMMARIZE;
    else if (!strcmp(kind, "regress"))
        c->kind = CSB_KIND_REGRESS;
    else if (!strcmp(kind, "mean"))
        c->kind = CSB_KIND_MEAN;
    else
        return 198;
    if (!strcmp(wtype, "none"))
        c->wtype = CSB_W_NONE;
    else if (!strcmp(wtype, "aweight"))
        c->wtype = CSB_W_AW;
    else if (!strcmp(wtype, "fweight"))
        c->wtype = CSB_W_FW;
    else if (!strcmp(wtype, "iweight"))
        c->wtype = CSB_W_IW;
    else
        return 198;
    c->detail = ctools_parse_bool_option(args, "detail");
    c->meanonly = ctools_parse_bool_option(args, "meanonly");
    c->cons = !ctools_parse_bool_option(args, "nocons");
    c->missing = ctools_parse_bool_option(args, "missing");
    c->total = ctools_parse_bool_option(args, "total");
    c->subsets = ctools_parse_bool_option(args, "subsets");
    c->marker = ctools_parse_bool_option(args, "marker");
    c->lastrow = ctools_parse_bool_option(args, "lastrow");
    c->verbose = ctools_parse_bool_option(args, "verbose");
    if (c->subsets && c->nby > CSB_MAX_SUBSET_VARS)
        return 198;
    if ((c->kind == CSB_KIND_REGRESS && c->nvar < 2) ||
        (c->kind == CSB_KIND_MEAN && (c->nvar < 1 || (c->wtype != CSB_W_NONE &&
                                                      c->wtype != CSB_W_FW))) ||
        (c->kind == CSB_KIND_SUMMARIZE && c->nvar != 1) ||
        ((c->kind == CSB_KIND_COUNT || c->kind == CSB_KIND_NONE) && c->nvar != 0) ||
        ((c->kind == CSB_KIND_COUNT || c->kind == CSB_KIND_NONE) && c->wtype != CSB_W_NONE))
        return 198;

    /* The items are the ado's local cstatsby_items, of ilen bytes: a
     * plugin's argument string is cut off after a few thousand bytes */
    if (c->kind == CSB_KIND_NONE)
        return 0;
    if (ctools_parse_int_option(args, "ilen", &ilen) != CTOOLS_PARSE_OK || ilen < 1 ||
        nitems < 1)
        return 198;
    char *list = malloc((size_t)ilen + 2);
    c->items = malloc((size_t)nitems * sizeof(*c->items));
    if (!list || !c->items)
    {
        free(list);
        return 920;
    }
    list[0] = '\0';
    int rc = 0;
    if (SF_macro_use("_cstatsby_items", list, ilen + 1) != 0 || strlen(list) != (size_t)ilen)
        rc = 198;
    size_t n = 0;
    for (char *word = rc ? NULL : strtok(list, " "); word; word = strtok(NULL, " "))
    {
        if (n >= c->nitems || csb_parse_item(word, &c->items[n]))
        {
            rc = 198;
            break;
        }
        n++;
    }
    if (!rc && n != c->nitems)
        rc = 198;
    free(list);
    if (!rc && (c->kind == CSB_KIND_REGRESS || c->kind == CSB_KIND_MEAN))
    {
        /* regress: the regressors and the constant; mean: its variables */
        size_t ncoef = c->kind == CSB_KIND_MEAN ? c->nvar : c->nvar - 1 + (size_t)c->cons;
        for (size_t t = 0; t < n; t++)
            if ((c->items[t].code == CSB_ITEM_B || c->items[t].code == CSB_ITEM_SE) &&
                (size_t)c->items[t].param >= ncoef)
                rc = 198;
    }
    return rc;
}

/* ===========================================================================
   Columns of the result dataset
   =========================================================================== */

static stata_retcode csb_alloc_numbers(stata_variable *dst, size_t count)
{
    dst->type = STATA_TYPE_DOUBLE;
    dst->nobs = count;
    dst->data.dbl = ctools_safe_cacheline_alloc2(count ? count : 1, sizeof(double));
    return dst->data.dbl ? STATA_OK : STATA_ERR_MEMORY;
}

/* dst: the strings of src at rows[g] (rows[g] == SIZE_MAX: empty), in an
 * arena of their own */
static stata_retcode csb_gather_strings(const stata_variable *src, const size_t *rows,
                                        size_t count, stata_variable *dst)
{
    size_t bytes = 0, longest = 0;
    for (size_t g = 0; g < count; g++)
    {
        const char *s = rows[g] == SIZE_MAX ? NULL : src->data.str[rows[g]];
        size_t length = s ? strlen(s) : 0;
        if (length > longest)
            longest = length;
        bytes += length + 1;
    }
    dst->type = STATA_TYPE_STRING;
    dst->nobs = count;
    dst->str_maxlen = longest;
    dst->data.str = ctools_safe_cacheline_alloc2(count ? count : 1, sizeof(char *));
    ctools_string_arena *arena =
        ctools_string_arena_create(bytes ? bytes : 1, CTOOLS_STRING_ARENA_NO_FALLBACK);
    dst->_arena = arena;
    if (dst->data.str)
        memset(dst->data.str, 0, (count ? count : 1) * sizeof(char *));
    if (!dst->data.str || !arena)
        return STATA_ERR_MEMORY;
    for (size_t g = 0; g < count; g++)
    {
        const char *s = rows[g] == SIZE_MAX ? NULL : src->data.str[rows[g]];
        dst->data.str[g] = ctools_string_arena_strdup(arena, s ? s : "");
        if (!dst->data.str[g])
            return STATA_ERR_MEMORY;
    }
    return STATA_OK;
}

/* ===========================================================================
   Group scheduling and weighted percentiles
   =========================================================================== */

/* Keep enough batches to occupy the team even with few groups. For many
 * small groups amortize the dispatch over consecutive result rows. */
static int csb_batch(size_t groups, int threads)
{
    size_t batch = groups / (4 * (size_t)threads);
    return batch < 1 ? 1 : batch > 16 ? 16 : (int)batch;
}

/* Reuse csummarize's weighted cutoffs, including its rule at a boundary.
 * Gather just the current group's nonmissing rows. A fixed view per group
 * keeps the weight sums independent of team size. The taskgroup keeps the
 * view and its scratch alive until every selected bucket is finished. */
static stata_retcode csb_weighted_pct(const csb_job *job, const cc_groups *gs,
                                     const perm_idx_t *rows, const int *pct, int npct,
                                     double *values, int threads)
{
    const size_t G = gs->ngroups;
    const double miss = SV_missval;
    const int batch = csb_batch(G, threads);
    int failure = 0;
    #pragma omp parallel num_threads(threads) if (threads > 1 && gs->nobs >= CS_ORDER_PARALLEL) \
                         reduction(|:failure)
    {
        double *buf = NULL;
        size_t cap = 0;
        #pragma omp for schedule(dynamic, batch)
        for (size_t g = 0; g < G; g++)
        {
            size_t lo = gs->starts[g], hi = gs->starts[g + 1];
            if (hi - lo > cap)
            {
                double *grown = realloc(buf, 2 * (hi - lo) * sizeof(double));
                if (!grown)
                {
                    failure = 1;
                    continue;
                }
                buf = grown;
                cap = hi - lo;
            }
            double *x = buf, *w = buf + cap;
            dd_real sum = {0, 0};
            int m = 0;
            for (size_t q = lo; q < hi; q++)
            {
                size_t i = rows ? rows[q] : q;
                if (job->y[i] < miss)
                {
                    x[m] = job->y[i];
                    w[m++] = job->w[i];
                    sum = dd_add_d(sum, job->w[i]);
                }
            }
            cs_order_result result;
            if (m)
            {
                /* cs_order_spawn supports four tasks per worker. Keep at
                 * most four chunks even on one worker, so the boundaries
                 * and order of the weight sums never vary with threads. */
                int chunks = m < CS_ORDER_PARALLEL ? 1 : 4;
                size_t width = ((size_t)m + chunks - 1) / chunks;
                int kept[4] = {(int)width, (int)width, (int)width, (int)width};
                kept[chunks - 1] = m - (int)(width * (chunks - 1));
                const cs_view view = {x, w, width, kept, chunks, m, sum.hi + sum.lo};
                int error = 0;
                if (m >= CS_ORDER_PARALLEL)
                {
                    #pragma omp taskgroup
                    {
                        cs_order_spawn(&view, &result, threads, &error);
                    }
                }
                else
                    error = cs_order_serial(&view, &result);
                if (error)
                {
                    failure = 1;
                    continue;
                }
            }
            for (int k = 0; k < npct; k++)
                values[(size_t)k * G + g] = m ? result.pct[csb_pct_slot(pct[k])] : miss;
        }
        free(buf);
    }
    return failure ? STATA_ERR_MEMORY : STATA_OK;
}

/* ===========================================================================
   plan
   =========================================================================== */

/* One grouping: the groups of the rows statsby groups, by some of the by()
 * variables */
typedef struct
{
    uint64_t mask;   /* by() variable j is a key when bit j is set */
    cc_groups groups;
    perm_idx_t *rows; /* loaded rows in group order */
} csb_part;

/* One row of the result dataset */
typedef struct
{
    int part;     /* -1: the whole sample */
    size_t group; /* group of the part */
} csb_out;

static int csb_has_missing(const stata_variable *v, size_t i)
{
    if (v->type == STATA_TYPE_STRING)
        return !v->data.str[i] || !v->data.str[i][0];
    return !(v->data.dbl[i] < SV_missval);
}

/* Only the pointer arrays of string columns belong to the grouping view. */
static void csb_free_eligible(stata_variable *ecols, size_t nby)
{
    if (ecols)
    {
        for (size_t k = 0; k < nby; k++)
        {
            if (ecols[k].type == STATA_TYPE_STRING)
                free(ecols[k].data.str);
            else
                free(ecols[k].data.dbl);
        }
        free(ecols);
    }
}

static ST_retcode csb_save_scalars(double ok, size_t nrows, size_t ngroups, size_t nstata,
                                   size_t nobs, double nfull, int lasttotal, const double *t)
{
    ST_retcode rc = ctools_scal_save("__cstatsby_ok", ok);
    rc = rc ? rc : ctools_scal_save("__cstatsby_nrows", (double)nrows);
    rc = rc ? rc : ctools_scal_save("__cstatsby_ngroups", (double)ngroups);
    rc = rc ? rc : ctools_scal_save("__cstatsby_nstata", (double)nstata);
    rc = rc ? rc : ctools_scal_save("__cstatsby_nobs", (double)nobs);
    rc = rc ? rc : ctools_scal_save("__cstatsby_nfull", nfull);
    rc = rc ? rc : ctools_scal_save("__cstatsby_lasttotal", (double)lasttotal);
    rc = rc ? rc : ctools_scal_save("__cstatsby_time_load", t[0]);
    rc = rc ? rc : ctools_scal_save("__cstatsby_time_group", t[1]);
    rc = rc ? rc : ctools_scal_save("__cstatsby_time_stats", t[2]);
    rc = rc ? rc : ctools_scal_save("__cstatsby_time_plan", t[3]);
    return rc;
}

static ST_retcode csb_plan(const char *args)
{
    csb_config config;
    ctools_filtered_data loaded;
    csb_part *parts = NULL;
    size_t nparts = 0;
    csb_out *outs = NULL;
    unsigned char *elig = NULL;
    perm_idx_t *elig_map = NULL;
    stata_variable *ecols = NULL; /* by() columns of the eligible rows */
    stata_variable *empty_vars = NULL; /* the columns when no observation is loaded */
    double **pctvals = NULL;      /* [nparts + 1][npct * groups] */
    int *columns = NULL;
    size_t *byrow = NULL;
    stata_data out;
    ST_retcode rc = 0;
    stata_retcode status = STATA_OK;
    double seconds[4] = {0};

    cstatsby_cleanup_state();
    ctools_filtered_data_init(&loaded);
    stata_data_init(&out);

    double started = ctools_timer_seconds();
    rc = csb_parse_config(args, &config);
    if (rc)
    {
        if (rc == 920)
            ctools_error_alloc(CSB_MODULE);
        else
            ctools_error(CSB_MODULE, "invalid arguments");
        goto done;
    }
    const int weighted = config.wtype != CSB_W_NONE;
    const size_t nload = config.nby + config.nvar + (size_t)weighted;
    if ((size_t)SF_nvars() != nload + (size_t)config.marker)
    {
        ctools_error(CSB_MODULE, "the variables do not match the arguments");
        rc = 198;
        goto done;
    }
    for (size_t v = 1; v <= nload; v++)
    {
        if (SF_var_is_strl((int)v) || (v > config.nby && SF_var_is_string((int)v)))
        {
            ctools_error(CSB_MODULE, "unsupported variable type");
            rc = 109;
            goto done;
        }
    }
    int threads = ctools_get_max_threads();
    if (threads < 1)
        threads = 1;

    /* Load */
    columns = malloc(nload * sizeof(*columns));
    if (!columns)
    {
        status = STATA_ERR_MEMORY;
        goto failed;
    }
    for (size_t v = 0; v < nload; v++)
        columns[v] = (int)v + 1;
    status = ctools_data_load(&loaded, columns, nload, 0, 0,
                              (config.marker ? CTOOLS_LOAD_MARKER : CTOOLS_LOAD_SKIP_IF) |
                                  CTOOLS_LOAD_NO_SORT_ORDER | CTOOLS_LOAD_ROW_TILES |
                                  CTOOLS_LOAD_SMALL_TILES);
    if (status != STATA_OK)
        goto failed;
    seconds[0] = ctools_timer_seconds() - started;
    const size_t n = loaded.data.nobs;
    stata_variable *vars = loaded.data.vars;
    if (!vars)
    {
        /* no observation in the range: empty columns of the right types */
        empty_vars = calloc(nload, sizeof(*empty_vars));
        if (!empty_vars)
        {
            status = STATA_ERR_MEMORY;
            goto failed;
        }
        for (size_t v = 0; v < nload; v++)
            empty_vars[v].type = SF_var_is_string((int)v + 1) ? STATA_TYPE_STRING : STATA_TYPE_DOUBLE;
        vars = empty_vars;
    }
    if (n >= UINT32_MAX)
    {
        status = STATA_ERR_UNSUPPORTED_TYPE;
        goto failed;
    }

    /* The whole-sample checks of the command's first call, and the rows
     * out of every sample for their weight */
    double ok = 1.0;
    double *wcol = weighted ? vars[config.nby + config.nvar].data.dbl : NULL;
    if (weighted && n)
    {
        const double missval = SV_missval;
        int negative = 0, fractional = 0;
        double *y = config.kind == CSB_KIND_SUMMARIZE ? vars[config.nby].data.dbl : NULL;
        #pragma omp parallel for num_threads(threads) if (threads > 1 && n >= 20000) \
                             reduction(|:negative,fractional)
        for (size_t i = 0; i < n; i++)
        {
            double v = wcol[i];
            if (!(v < missval) || v == 0.0)
            {
                if (y)
                    y[i] = missval;
                continue;
            }
            negative |= v < 0.0;
            fractional |= config.wtype == CSB_W_FW && v != floor(v);
        }
        /* summarize and mean refuse a negative aweight or fweight
         * (regress leaves the observation out); all refuse a noninteger
         * fweight */
        if ((negative && config.wtype != CSB_W_IW &&
             (config.kind == CSB_KIND_SUMMARIZE || config.kind == CSB_KIND_MEAN)) ||
            fractional)
            ok = 0.0;
    }

    /* The rows statsby groups */
    double mark = ctools_timer_seconds();
    size_t check[CSB_MAX_BY], ncheck = 0;
    for (size_t k = 0; !config.missing && k < config.nby; k++)
        if (vars[k].type == STATA_TYPE_STRING || vars[k].missing_state != CTOOLS_MISSING_NONE)
            check[ncheck++] = k;
    size_t n_elig = n;
    if (ncheck && n)
    {
        elig = malloc(n);
        if (!elig)
        {
            status = STATA_ERR_MEMORY;
            goto failed;
        }
        n_elig = 0;
        for (size_t i = 0; i < n; i++)
        {
            int miss = 0;
            for (size_t k = 0; k < ncheck && !miss; k++)
                miss = csb_has_missing(&vars[check[k]], i);
            elig[i] = (unsigned char)!miss;
            n_elig += !miss;
        }
    }
    if (n_elig < n)
    {
        /* the by() columns of the eligible rows, in their order */
        elig_map = malloc((n_elig ? n_elig : 1) * sizeof(*elig_map));
        ecols = calloc(config.nby, sizeof(*ecols));
        if (!elig_map || !ecols)
        {
            status = STATA_ERR_MEMORY;
            goto failed;
        }
        for (size_t i = 0, e = 0; i < n; i++)
            if (elig[i])
                elig_map[e++] = (perm_idx_t)i;
        for (size_t k = 0; k < config.nby; k++)
        {
            ecols[k] = vars[k];
            ecols[k].nobs = n_elig;
            ecols[k]._arena = NULL;
            ecols[k].buffer_storage = CTOOLS_BUFFER_HEAP;
            ecols[k].string_storage = CTOOLS_STRINGS_BORROWED;
            if (vars[k].type == STATA_TYPE_STRING)
            {
                ecols[k].data.str = malloc((n_elig ? n_elig : 1) * sizeof(char *));
                if (!ecols[k].data.str)
                {
                    status = STATA_ERR_MEMORY;
                    goto failed;
                }
                for (size_t e = 0; e < n_elig; e++)
                    ecols[k].data.str[e] = vars[k].data.str[elig_map[e]];
            }
            else
            {
                ecols[k].data.dbl = malloc((n_elig ? n_elig : 1) * sizeof(double));
                if (!ecols[k].data.dbl)
                {
                    status = STATA_ERR_MEMORY;
                    goto failed;
                }
                for (size_t e = 0; e < n_elig; e++)
                    ecols[k].data.dbl[e] = vars[k].data.dbl[elig_map[e]];
            }
        }
    }

    free(elig);
    elig = NULL;

    /* The groupings: every subset in statsby's order (by() variable j is in
     * subset t when bit nby - 1 - j of t is set), or all the by()
     * variables */
    const uint64_t full = config.nby >= 64 ? UINT64_MAX : (((uint64_t)1 << config.nby) - 1);
    nparts = config.subsets ? ((size_t)1 << config.nby) : 1;
    parts = calloc(nparts, sizeof(*parts));
    if (!parts)
    {
        status = STATA_ERR_MEMORY;
        goto failed;
    }
    for (size_t t = 0; t < nparts; t++)
    {
        uint64_t m = 0;
        if (config.subsets)
        {
            for (size_t j = 0; j < config.nby; j++)
                if ((t >> (config.nby - 1 - j)) & 1)
                    m |= (uint64_t)1 << j;
        }
        else
            m = full;
        parts[t].mask = m;
        if (m == 0 || n_elig == 0)
            continue;
        stata_variable stack[CSB_MAX_BY];
        size_t nk = 0;
        for (size_t j = 0; j < config.nby; j++)
            if ((m >> j) & 1)
                stack[nk++] = ecols ? ecols[j] : vars[j];
        stata_data view;
        memset(&view, 0, sizeof(view));
        view.nobs = n_elig;
        view.nvars = nk;
        view.vars = stack;
        status = cc_group_rows_nogid(&view, nk, threads, &parts[t].groups);
        if (status == STATA_OK)
            status = cc_groups_order(&parts[t].groups, threads);
        if (status != STATA_OK)
            goto failed;
        /* Only starts and the ordered loaded rows are used below. Transfer
         * the stable permutation and translate eligible indices in place. */
        cc_groups *groups = &parts[t].groups;
        free(groups->gid);
        groups->gid = NULL;
        free(groups->first);
        groups->first = NULL;
        parts[t].rows = groups->perm;
        groups->perm = NULL;
        if (!parts[t].rows)
        {
            /* Contiguous groups have an implicit identity permutation. */
            parts[t].rows = malloc(n_elig * sizeof(perm_idx_t));
            if (!parts[t].rows)
            {
                status = STATA_ERR_MEMORY;
                goto failed;
            }
            for (size_t e = 0; e < n_elig; e++)
                parts[t].rows[e] = (perm_idx_t)(elig_map ? elig_map[e] : e);
        }
        else if (elig_map)
        {
            for (size_t e = 0; e < n_elig; e++)
                parts[t].rows[e] = (perm_idx_t)elig_map[parts[t].rows[e]];
        }
        if (ctools_cancel_requested())
        {
            status = STATA_ERR_CANCELLED;
            goto failed;
        }
    }

    /* Every partition now uses loaded row numbers. */
    csb_free_eligible(ecols, config.nby);
    ecols = NULL;
    free(elig_map);
    elig_map = NULL;

    /* The rows of the result dataset, in statsby's posting order */
    size_t nrows = 0, ngroups = 0;
    if (config.total && !config.subsets)
        nrows++;
    for (size_t t = 0; t < nparts; t++)
        nrows += parts[t].mask == 0 ? 1 : parts[t].groups.ngroups;
    outs = malloc((nrows ? nrows : 1) * sizeof(*outs));
    if (!outs)
    {
        status = STATA_ERR_MEMORY;
        goto failed;
    }
    {
        size_t r = 0;
        if (config.total && !config.subsets)
            outs[r++] = (csb_out){-1, 0};
        for (size_t t = 0; t < nparts; t++)
        {
            if (parts[t].mask == 0)
            {
                outs[r++] = (csb_out){-1, 0};
                continue;
            }
            for (size_t g = 0; g < parts[t].groups.ngroups; g++)
                outs[r++] = (csb_out){(int)t, g};
        }
        ngroups = config.subsets ? nrows : (config.total ? nrows - 1 : nrows);
    }
    seconds[1] = ctools_timer_seconds() - mark;

    /* The result dataset: by() columns, results, status */
    mark = ctools_timer_seconds();
    out.nvars = config.nby + config.nitems + 1;
    out.nobs = nrows;
    out.vars = ctools_safe_cacheline_alloc2(out.nvars, sizeof(*out.vars));
    if (out.vars)
        memset(out.vars, 0, out.nvars * sizeof(*out.vars));
    byrow = malloc((nrows ? nrows : 1) * sizeof(*byrow));
    if (!out.vars || !byrow)
    {
        out.nvars = 0;
        status = STATA_ERR_MEMORY;
        goto failed;
    }
    for (size_t k = 0; k < config.nby && status == STATA_OK; k++)
    {
        for (size_t r = 0; r < nrows; r++)
        {
            const csb_out *o = &outs[r];
            int shown = o->part >= 0 && ((parts[o->part].mask >> k) & 1);
            byrow[r] = shown ? parts[o->part].rows[parts[o->part].groups.starts[o->group]] : SIZE_MAX;
        }
        if (vars[k].type == STATA_TYPE_STRING)
            status = csb_gather_strings(&vars[k], byrow, nrows, &out.vars[k]);
        else
        {
            status = csb_alloc_numbers(&out.vars[k], nrows);
            for (size_t r = 0; r < nrows && status == STATA_OK; r++)
                out.vars[k].data.dbl[r] =
                    byrow[r] == SIZE_MAX ? SV_missval : vars[k].data.dbl[byrow[r]];
        }
    }
    for (size_t t = 0; t <= config.nitems && status == STATA_OK; t++)
        status = csb_alloc_numbers(&out.vars[config.nby + t], nrows);
    if (status != STATA_OK)
        goto failed;
    double **res = malloc((config.nitems + 1) * sizeof(double *));
    if (!res)
    {
        status = STATA_ERR_MEMORY;
        goto failed;
    }
    for (size_t t = 0; t <= config.nitems; t++)
        res[t] = out.vars[config.nby + t].data.dbl;
    double *stat = res[config.nitems];

    /* The results */
    double nfull = 0.0;
    int lastdone_total = 0;
    if (config.kind == CSB_KIND_NONE)
    {
        for (size_t r = 0; r < nrows; r++)
        {
            for (size_t t = 0; t < config.nitems; t++)
                res[t][r] = SV_missval;
            stat[r] = CSB_STATA;
        }
    }
    else
    {
        csb_job job;
        memset(&job, 0, sizeof(job));
        const double *xcols[CSB_MAX_BY + 256];
        job.kind = config.kind;
        job.wtype = config.wtype;
        job.detail = config.detail;
        job.meanonly = config.meanonly;
        job.cons = config.cons;
        job.items = config.items;
        job.nitems = config.nitems;
        job.w = wcol;
        if (config.kind != CSB_KIND_COUNT && config.kind != CSB_KIND_MEAN)
            job.y = vars[config.nby].data.dbl;
        if (config.kind == CSB_KIND_MEAN)
        {
            job.K = config.nvar;
            if (job.K > CSB_MAX_REG)
            {
                status = STATA_ERR_INVALID_INPUT;
                free(res);
                goto failed;
            }
            for (size_t j = 0; j < job.K; j++)
                xcols[j] = vars[config.nby + j].data.dbl;
            job.x = xcols;
        }
        if (config.kind == CSB_KIND_REGRESS)
        {
            job.K = config.nvar - 1;
            if (job.K > sizeof(xcols) / sizeof(xcols[0]))
            {
                status = STATA_ERR_INVALID_INPUT;
                free(res);
                goto failed;
            }
            job.complete = !weighted && vars[config.nby].missing_state == CTOOLS_MISSING_NONE;
            for (size_t j = 0; j < job.K; j++)
            {
                const stata_variable *x = &vars[config.nby + 1 + j];
                xcols[j] = x->data.dbl;
                job.complete &= x->missing_state == CTOOLS_MISSING_NONE;
            }
            job.x = xcols;
        }
        /* Compute each requested percentile once, in ascending order.
         * pctslot maps the standard summarize slots to the compact output. */
        int pctslot[CSB_NPCT] = {0}, pct[CSB_NPCT], npct = 0;
        if (config.kind == CSB_KIND_SUMMARIZE && config.detail)
        {
            for (size_t it = 0; it < config.nitems; it++)
                if (config.items[it].code == CSB_ITEM_R_PCT)
                    pctslot[csb_pct_slot(config.items[it].param)] = 1;
            for (int k = 0; k < CSB_NPCT; k++)
                if (pctslot[k])
                {
                    pctslot[k] = npct;
                    pct[npct++] = csb_pct[k];
                }
        }

        /* The whole sample: statsby's first call (regress), and the total
         * rows */
        int need_whole = config.kind == CSB_KIND_REGRESS || config.subsets || config.total;
        /* Without an output row for the whole sample, mean only needs
         * proof of two complete observations. Its validated positive
         * frequency weights are at least one. */
        if (!need_whole && config.kind == CSB_KIND_MEAN)
        {
            int usable = 0;
            for (size_t i = 0; i < n && usable < 2; i++)
            {
                if (wcol && !(wcol[i] > 0 && wcol[i] < SV_missval))
                    continue;
                size_t j = 0;
                while (j < job.K && job.x[j][i] < SV_missval)
                    j++;
                usable += j == job.K;
            }
            if (usable < 2)
                ok = 0.0;
        }
        double *whole = malloc((config.nitems ? config.nitems : 1) * sizeof(double));
        csb_scratch s0;
        if (!whole || csb_scratch_init(&s0, &job))
        {
            free(whole);
            free(res);
            status = STATA_ERR_MEMORY;
            goto failed;
        }
        int whole_status = need_whole ? csb_eval(&job, NULL, n, &s0, whole, threads) : CSB_STATA;
        if (need_whole && (config.kind == CSB_KIND_REGRESS || config.kind == CSB_KIND_MEAN) &&
            whole_status != CSB_DONE)
            ok = 0.0;
        if (config.kind == CSB_KIND_SUMMARIZE)
        {
            /* Weight exclusions can have introduced missing values after loading. */
            if (!weighted && vars[config.nby].missing_state == CTOOLS_MISSING_NONE)
                nfull = (double)n;
            else
            {
                #pragma omp parallel for num_threads(threads) if (threads > 1 && n >= 20000) reduction(+:nfull)
                for (size_t i = 0; i < n; i++)
                    nfull += job.y[i] < SV_missval;
            }
        }

        /* Large groups first, each with every thread; then the others, a
         * group per thread at a time */
        int failure = whole_status < 0;
        unsigned char *done = calloc(nrows ? nrows : 1, 1);
        if (!done)
            failure = 1;
        for (size_t r = 0; r < nrows && !failure; r++)
        {
            const csb_out *o = &outs[r];
            if (o->part < 0)
            {
                for (size_t t = 0; t < config.nitems; t++)
                    res[t][r] = whole[t];
                stat[r] = whole_status;
                done[r] = 1;
                continue;
            }
            const csb_part *p = &parts[o->part];
            size_t lo = p->groups.starts[o->group], hi = p->groups.starts[o->group + 1];
            if (config.kind != CSB_KIND_REGRESS || hi - lo < CSB_LARGE_GROUP || threads < 2)
                continue;
            int st = csb_eval(&job, p->rows + lo, hi - lo, &s0, whole, threads);
            if (st < 0)
                failure = 1;
            for (size_t t = 0; t < config.nitems; t++)
                res[t][r] = whole[t];
            stat[r] = st;
            done[r] = 1;
        }
        csb_scratch_free(&s0);
        int team = threads;
        if ((size_t)team > nrows)
            team = nrows ? (int)nrows : 1;
        const int batch = csb_batch(nrows, team);
        const int ready = !failure;
        #pragma omp parallel num_threads(team) if (team > 1 && n >= 20000 && ready) reduction(|:failure)
        {
            csb_scratch s;
            double *row = malloc((config.nitems ? config.nitems : 1) * sizeof(double));
            int mine = row && ready && !csb_scratch_init(&s, &job);
            if (!mine)
                failure = 1;
            #pragma omp for schedule(dynamic, batch)
            for (size_t r = 0; r < nrows; r++)
            {
                if (!mine || done[r])
                    continue;
                const csb_out *o = &outs[r];
                const csb_part *p = &parts[o->part];
                size_t lo = p->groups.starts[o->group], hi = p->groups.starts[o->group + 1];
                int st = csb_eval(&job, p->rows + lo, hi - lo, &s, row, 1);
                if (st < 0)
                {
                    failure = 1;
                    continue;
                }
                for (size_t t = 0; t < config.nitems; t++)
                    res[t][r] = row[t];
                stat[r] = st;
            }
            if (mine)
                csb_scratch_free(&s);
            free(row);
        }
        free(done);
        free(whole);
        if (failure)
        {
            free(res);
            status = STATA_ERR_MEMORY;
            goto failed;
        }

        /* The percentiles of summarize, detail */
        if (npct && ok)
        {
            pctvals = calloc(nparts + 1, sizeof(*pctvals));
            if (!pctvals)
            {
                free(res);
                status = STATA_ERR_MEMORY;
                goto failed;
            }
            for (size_t t = 0; t < nparts + (size_t)need_whole && status == STATA_OK; t++)
            {
                /* t == nparts: the whole sample, one group of every row */
                size_t one_start[2] = {0, n};
                cc_groups g1;
                memset(&g1, 0, sizeof(g1));
                const cc_groups *gs;
                const perm_idx_t *rows = NULL;
                if (t == nparts)
                {
                    g1.nobs = n;
                    g1.ngroups = n ? 1 : 0;
                    g1.starts = one_start;
                    g1.contiguous = 1;
                    gs = &g1;
                }
                else
                {
                    if (parts[t].mask == 0 || parts[t].groups.ngroups == 0)
                        continue;
                    g1 = parts[t].groups;
                    g1.perm = parts[t].rows;
                    g1.contiguous = 0;
                    g1.gid = NULL;
                    gs = &g1;
                    rows = parts[t].rows;
                }
                const size_t G = gs->ngroups;
                if (G == 0)
                    continue;
                pctvals[t] = malloc((size_t)npct * G * sizeof(double));
                if (!pctvals[t])
                {
                    status = STATA_ERR_MEMORY;
                    break;
                }
                if (!weighted)
                {
                    cc_target targets[CSB_NPCT];
                    double *vals[CSB_NPCT];
                    for (int k = 0; k < npct; k++)
                    {
                        targets[k].source = 0;
                        targets[k].stat = CC_STAT_PCTILE;
                        targets[k].pct = pct[k];
                        vals[k] = pctvals[t] + (size_t)k * G;
                    }
                    stata_variable ycol = vars[config.nby];
                    stata_data view;
                    memset(&view, 0, sizeof(view));
                    view.nobs = n;
                    view.nvars = 1;
                    view.vars = &ycol;
                    cc_job cj;
                    memset(&cj, 0, sizeof(cj));
                    cj.data = &view;
                    cj.nby = 0;
                    cj.nsources = 1;
                    cj.groups = gs;
                    cj.targets = targets;
                    cj.ntargets = (size_t)npct;
                    cj.values = vals;
                    cj.threads = threads;
                    status = cc_compute_quantiles(&cj);
                }
                else
                    status = csb_weighted_pct(&job, gs, rows, pct, npct, pctvals[t], threads);
            }
            if (status != STATA_OK)
            {
                free(res);
                goto failed;
            }
            for (size_t r = 0; r < nrows; r++)
            {
                const csb_out *o = &outs[r];
                size_t t = o->part < 0 ? nparts : (size_t)o->part;
                size_t G = o->part < 0 ? 1 : parts[t].groups.ngroups;
                size_t g = o->part < 0 ? 0 : o->group;
                for (size_t it = 0; it < config.nitems; it++)
                {
                    if (config.items[it].code != CSB_ITEM_R_PCT)
                        continue;
                    int slot = pctslot[csb_pct_slot(config.items[it].param)];
                    double v = pctvals[t] ? pctvals[t][(size_t)slot * G + g] : SV_missval;
                    res[it][r] = v < SV_missval ? v : SV_missval;
                }
            }
        }

        /* e-class commands: Stata runs the last row the plugin computed
         * (with the rows Stata runs anyway, after it), which leaves e() as
         * statsby leaves it: regress's results where it succeeds, none
         * where it finds no observations (other failures keep e()). Rows
         * of the whole sample come first; the ado runs that one before the
         * groups. */
        if (config.lastrow)
        {
            for (size_t r = nrows; r-- > 0;)
            {
                if (stat[r] == CSB_STATA)
                    continue;
                if (outs[r].part >= 0)
                    stat[r] = CSB_STATA;
                else
                    lastdone_total = 1;
                break;
            }
        }
    }
    free(res);
    seconds[2] = ctools_timer_seconds() - mark;

    /* The groups Stata runs: their observations, in posting order */
    size_t nstata = 0, nsobs = 0;
    for (size_t r = 0; r < nrows; r++)
    {
        const csb_out *o = &outs[r];
        if (o->part < 0 || stat[r] != CSB_STATA)
            continue;
        nstata++;
        nsobs += parts[o->part].groups.starts[o->group + 1] - parts[o->part].groups.starts[o->group];
    }
    csb_state.sobs = malloc((nsobs ? nsobs : 1) * sizeof(perm_idx_t));
    csb_state.sstart = malloc((nstata + 1) * sizeof(double));
    csb_state.srow = malloc((nstata ? nstata : 1) * sizeof(double));
    if (!csb_state.sobs || !csb_state.sstart || !csb_state.srow)
    {
        status = STATA_ERR_MEMORY;
        goto failed;
    }
    {
        size_t at = 0, k = 0;
        for (size_t r = 0; r < nrows; r++)
        {
            const csb_out *o = &outs[r];
            if (o->part < 0 || stat[r] != CSB_STATA)
                continue;
            const csb_part *p = &parts[o->part];
            csb_state.sstart[k] = (double)(at + 1);
            csb_state.srow[k] = (double)(r + 1);
            k++;
            for (size_t q = p->groups.starts[o->group]; q < p->groups.starts[o->group + 1]; q++)
            {
                size_t i = p->rows[q];
                csb_state.sobs[at++] = loaded.obs_map ? loaded.obs_map[i] : (perm_idx_t)(i + 1);
            }
        }
        csb_state.sstart[k] = (double)(at + 1);
    }
    int lasttotal = lastdone_total;
    seconds[3] = ctools_timer_seconds() - started;

    rc = csb_save_scalars(ok, nrows, ngroups, nstata, n, nfull, lasttotal, seconds);
    rc = rc ? rc : ctools_scal_save("__cstatsby_nsobs", (double)nsobs);
    if (!rc && config.verbose)
        CTOOLS_SAVE_THREAD_INFO("__cstatsby");
    if (!rc)
    {
        csb_state.out = out;
        stata_data_init(&out);
        csb_state.nby = config.nby;
        csb_state.nitems = config.nitems;
        csb_state.nrows = nrows;
        csb_state.nsobs = nsobs;
        csb_state.nstata = nstata;
        csb_state.ready = 1;
    }
    else
        cstatsby_cleanup_state();
    goto done;

failed:
    if (status == STATA_ERR_MEMORY)
        ctools_error_alloc(CSB_MODULE);
    else if (status == STATA_ERR_UNSUPPORTED_TYPE)
        ctools_error(CSB_MODULE, "too many observations");
    else if (status != STATA_ERR_CANCELLED)
        ctools_error(CSB_MODULE, "failed to read or group the data");
    rc = ctools_stata_rc(status);
    cstatsby_cleanup_state();

done:
    if (pctvals)
    {
        for (size_t t = 0; t <= nparts; t++)
            free(pctvals[t]);
        free(pctvals);
    }
    if (parts)
    {
        for (size_t t = 0; t < nparts; t++)
        {
            cc_groups_free(&parts[t].groups);
            free(parts[t].rows);
        }
        free(parts);
    }
    csb_free_eligible(ecols, config.nby);
    free(empty_vars);
    free(elig_map);
    free(elig);
    free(outs);
    free(byrow);
    free(columns);
    free(config.items);
    stata_data_free(&out);
    ctools_filtered_data_release(&loaded);
    return rc;
}

/* ===========================================================================
   rows and store
   =========================================================================== */

static ST_retcode csb_rows(void)
{
    if (!csb_state.ready)
    {
        ctools_error(CSB_MODULE, "nothing planned");
        return 198;
    }
    if (SF_nvars() != 3 || SF_var_is_string(1) || SF_var_is_string(2) || SF_var_is_string(3))
    {
        ctools_error(CSB_MODULE, "rows needs three numeric variables");
        return 198;
    }
    const size_t N = (size_t)SF_nobs();
    const size_t L = csb_state.nsobs > csb_state.nstata + 1 ? csb_state.nsobs
                                                             : csb_state.nstata + 1;
    if (L > N || N > (size_t)UINT32_MAX)
    {
        ctools_error(CSB_MODULE, "the dataset does not match the plan");
        return 198;
    }
    /* The work list fills the frame in order. Use the dense store and
     * avoid building and checking an identity observation map. */
    double *buf = ctools_safe_cacheline_alloc2(N, 3 * sizeof(double));
    if (!buf)
    {
        ctools_error_alloc(CSB_MODULE);
        return 920;
    }
    stata_variable vars[3] = {0};
    stata_data view = {.nobs = N, .nvars = 3, .vars = vars};
    for (size_t j = 0; j < 3; j++)
    {
        vars[j].type = STATA_TYPE_DOUBLE;
        vars[j].nobs = N;
        vars[j].data.dbl = buf + j * N;
    }
    const double miss = SV_missval;
    #pragma omp parallel for schedule(static) if (N >= 20000)
    for (size_t i = 0; i < N; i++)
    {
        buf[i] = i < csb_state.nsobs ? (double)csb_state.sobs[i] : miss;
        buf[N + i] = i <= csb_state.nstata ? csb_state.sstart[i] : miss;
        buf[2 * N + i] = i < csb_state.nstata ? csb_state.srow[i] : miss;
    }
    stata_retcode status = ctools_data_store(&view, 1);
    free(buf);
    if (status != STATA_OK)
    {
        if (status != STATA_ERR_CANCELLED)
            ctools_error(CSB_MODULE, "failed to write the groups' observations");
        return ctools_stata_rc(status);
    }
    return 0;
}

static ST_retcode csb_store(void)
{
    if (!csb_state.ready)
    {
        ctools_error(CSB_MODULE, "nothing planned");
        return 198;
    }
    stata_data *out = &csb_state.out;
    if ((size_t)SF_nvars() != out->nvars || (size_t)SF_nobs() < out->nobs)
    {
        ctools_error(CSB_MODULE, "the dataset does not match the results");
        return 198;
    }
    for (size_t v = 0; v < out->nvars; v++)
    {
        int is_string = SF_var_is_string((int)v + 1) != 0;
        if (is_string != (out->vars[v].type == STATA_TYPE_STRING) || SF_var_is_strl((int)v + 1))
        {
            ctools_error(CSB_MODULE, "the dataset does not match the results");
            return 198;
        }
    }
    double started = ctools_timer_seconds();
    stata_retcode status = out->nobs ? ctools_data_store(out, 1) : STATA_OK;
    if (status != STATA_OK)
    {
        if (status != STATA_ERR_CANCELLED)
            ctools_error(CSB_MODULE, "failed to store the results");
        return ctools_stata_rc(status);
    }
    ST_retcode rc = ctools_scal_save("__cstatsby_time_store", ctools_timer_seconds() - started);
    cstatsby_cleanup_state();
    return rc;
}

/* ===========================================================================
   Entry point
   =========================================================================== */

ST_retcode cstatsby_main(const char *args)
{
    char op[16] = "";
    if (args)
        sscanf(args, "%15s", op);
    if (!strcmp(op, "plan"))
        return csb_plan(args);
    if (!strcmp(op, "rows"))
        return csb_rows();
    if (!strcmp(op, "store"))
        return csb_store();
    if (!strcmp(op, "discard"))
    {
        cstatsby_cleanup_state();
        return 0;
    }
    cstatsby_cleanup_state();
    ctools_error(CSB_MODULE, "unknown operation");
    return 198;
}
