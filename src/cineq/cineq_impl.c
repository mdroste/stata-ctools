/*
 * cineq_impl.c
 *
 * The plugin side of cineq: the compute, fetch, store and clear calls.
 *
 * compute reads the selected observations in one tiled pass, applies
 * ineqdeco's sample rules, finds the by() groups (ccollapse's grouping:
 * runs, dense integer boxes, hashing or a sort, whichever the keys allow),
 * sorts each group's incomes once (cineq_sort.c) and computes every
 * statistic of every group from that order (cineq_stats.c). A bygroup()
 * decomposition reorders each sorted group by subgroup with a stable
 * counting pass, so the subgroups come out sorted too, and computes the
 * subgroups' statistics and the decomposition (cineq_decomp.c). The
 * bootstrap reuses the sorted order (cineq_boot.c). Results stay here until
 * fetch (matrices) and store (a dataset) hand them to the ado.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "stplugin.h"
#include "cineq_impl.h"
#include "cineq_internal.h"
#include "cineq_boot.h"
#include "cineq_parse.h"
#include "cineq_sources.h"
#include "ccollapse/ccollapse_internal.h"
#include "ctools_alloc.h"
#include "ctools_arena.h"
#include "ctools_cancel.h"
#include "ctools_config.h"
#include "ctools_data_io.h"
#include "ctools_parse.h"
#include "ctools_runtime.h"
#include "ctools_spi.h"

/* A group at least this large has the team to itself */
#define CI_GROUP_BIG ((size_t)1 << 18)

/* ===========================================================================
   What compute keeps
   =========================================================================== */

static struct
{
    int ready, boot, sub;
    size_t G, K, D, nfine, nby;
    double *R;               /* [G * (K + D)] */
    double *info;            /* [G * 3] observation, N, sum of weights */
    double *se, *lb, *ub, *nr; /* [G * (K + D)] with boot */
    double *S;               /* [nfine * (9 + K)] with sub */
    double *X;               /* [G * (nsrc + 1) * ncolX] with sources() */
    size_t nsrc, ncolX;
    stata_data keys;         /* the by() values of each group */
    stata_data subkeys;      /* the bygroup() value of each subgroup row */
} ci_state;

void cineq_cleanup_state(void)
{
    free(ci_state.R);
    free(ci_state.info);
    free(ci_state.se);
    free(ci_state.lb);
    free(ci_state.ub);
    free(ci_state.nr);
    free(ci_state.S);
    free(ci_state.X);
    stata_data_free(&ci_state.keys);
    stata_data_free(&ci_state.subkeys);
    memset(&ci_state, 0, sizeof(ci_state));
    stata_data_init(&ci_state.keys);
    stata_data_init(&ci_state.subkeys);
}

/* ===========================================================================
   Arguments
   =========================================================================== */

typedef enum
{
    CI_W_NONE = 0,
    CI_W_FWEIGHT,
    CI_W_AWEIGHT,
    CI_W_IWEIGHT,
    CI_W_PWEIGHT
} ci_wtype;

typedef struct
{
    size_t nby, nstrata, nstats, nsrc;
    ci_wtype wtype;
    int bygroup, cluster, marker, nonpositive, verbose, pctci;
    int reps;
    uint64_t seed;
    double level, z;
    ci_stat *stats;
} ci_config;

/* The local name (without the underscore Stata adds) of len bytes */
static int ci_read_local(const char *name, const char *args, const char *lenopt, char **out)
{
    int len = 0;
    *out = NULL;
    if (ctools_parse_int_option(args, lenopt, &len) != CTOOLS_PARSE_OK)
        len = 0;
    if (len < 0)
        return 198;
    char *buf = malloc((size_t)len + 2);
    if (!buf)
        return 920;
    buf[0] = '\0';
    if (len > 0 &&
        (SF_macro_use((char *)name, buf, (ST_int)len + 1) != 0 || strlen(buf) != (size_t)len))
    {
        free(buf);
        return 198;
    }
    *out = buf;
    return 0;
}

/* The columns of the ado's locals cineq_shown and cineq_hidden */
static int ci_read_columns(const char *args, ci_column **cols, size_t *K, size_t *nshown,
                           char *bad, size_t badlen, const char **why)
{
    char *shown = NULL, *hidden = NULL;
    int rc = ci_read_local("_cineq_shown", args, "shlen", &shown);
    if (!rc)
        rc = ci_read_local("_cineq_hidden", args, "hilen", &hidden);
    if (!rc)
        rc = ci_parse_columns(shown, hidden, cols, K, nshown, bad, badlen, why);
    free(shown);
    free(hidden);
    return rc;
}

static int ci_parse_config(const char *args, ci_config *config)
{
    int nby = -1, nstrata = 0, reps = 0, nsrc = 0;
    char wtype[16] = "";
    memset(config, 0, sizeof(*config));
    if (ctools_parse_int_option(args, "nby", &nby) != CTOOLS_PARSE_OK || nby < 0 ||
        ctools_parse_string_option(args, "wtype", wtype, sizeof(wtype)) != CTOOLS_PARSE_OK)
        return 198;
    if (ctools_parse_int_option(args, "nstrata", &nstrata) == CTOOLS_PARSE_OK && nstrata < 0)
        return 198;
    if (ctools_parse_int_option(args, "nsrc", &nsrc) == CTOOLS_PARSE_OK && nsrc < 0)
        return 198;
    config->nby = (size_t)nby;
    config->nstrata = (size_t)nstrata;
    config->nsrc = (size_t)nsrc;
    if (!strcmp(wtype, "none"))
        config->wtype = CI_W_NONE;
    else if (!strcmp(wtype, "fweight"))
        config->wtype = CI_W_FWEIGHT;
    else if (!strcmp(wtype, "aweight"))
        config->wtype = CI_W_AWEIGHT;
    else if (!strcmp(wtype, "iweight"))
        config->wtype = CI_W_IWEIGHT;
    else if (!strcmp(wtype, "pweight"))
        config->wtype = CI_W_PWEIGHT;
    else
        return 198;
    config->bygroup = ctools_parse_bool_option(args, "bygroup");
    config->cluster = ctools_parse_bool_option(args, "cluster");
    config->marker = ctools_parse_bool_option(args, "marker");
    config->nonpositive = ctools_parse_bool_option(args, "nonpositive");
    config->verbose = ctools_parse_bool_option(args, "verbose");
    config->pctci = ctools_parse_bool_option(args, "pctci");
    if (ctools_parse_int_option(args, "reps", &reps) == CTOOLS_PARSE_OK)
    {
        if (reps < 0)
            return 198;
        config->reps = reps;
    }
    if (config->reps > 0)
    {
        if (ctools_parse_u64_option(args, "seed", &config->seed) != CTOOLS_PARSE_OK ||
            ctools_parse_double_checked(args, "level", &config->level) != CTOOLS_PARSE_OK ||
            ctools_parse_double_checked(args, "z", &config->z) != CTOOLS_PARSE_OK)
            return 198;
    }
    if ((config->cluster || config->nstrata) && config->reps <= 0)
        return 198;
    /* sources: neither with a bootstrap nor with bygroup() */
    if (config->nsrc && (config->reps > 0 || config->bygroup))
        return 198;

    ci_column *cols = NULL;
    size_t K = 0, nshown = 0;
    char bad[64];
    const char *why = NULL;
    int rc = ci_read_columns(args, &cols, &K, &nshown, bad, sizeof(bad), &why);
    if (rc)
        return rc;
    config->stats = calloc(K, sizeof(*config->stats));
    if (!config->stats)
    {
        free(cols);
        return 920;
    }
    for (size_t j = 0; j < K; j++)
        config->stats[j] = cols[j].stat;
    config->nstats = K;
    free(cols);
    return 0;
}

/* ===========================================================================
   parse: the columns, for the ado
   =========================================================================== */

static ST_retcode ci_save_local(const char *stem, size_t index, const char *value)
{
    char name[48];
    if (index)
        snprintf(name, sizeof(name), "_cineq_%s%zu", stem, index);
    else
        snprintf(name, sizeof(name), "_cineq_%s", stem);
    return SF_macro_save(name, (char *)value);
}

static ST_retcode ci_parse_call(const char *args)
{
    ci_column *cols = NULL;
    size_t K = 0, nshown = 0;
    char bad[64], buf[320];
    const char *why = NULL;
    int rc = ci_read_columns(args, &cols, &K, &nshown, bad, sizeof(bad), &why);
    if (rc)
    {
        if (rc == 198)
        {
            ci_save_local("bad", 0, bad);
            ci_save_local("why", 0, why ? why : "");
        }
        return rc;
    }
    ci_stat *stats = malloc(K * sizeof(*stats));
    ci_plan plan;
    if (!stats)
    {
        free(cols);
        return 920;
    }
    for (size_t j = 0; j < K; j++)
        stats[j] = cols[j].stat;
    if (ci_plan_build(&plan, stats, K, 0, SV_missval))
    {
        ci_save_local("bad", 0, "");
        ci_save_local("why", 0, "too many different parameters");
        free(stats);
        free(cols);
        return 198;
    }
    ST_retcode src = 0;
    snprintf(buf, sizeof(buf), "%zu", K);
    src |= ci_save_local("K", 0, buf);
    snprintf(buf, sizeof(buf), "%zu", nshown);
    src |= ci_save_local("nshown", 0, buf);
    for (size_t j = 0; j < K && !src; j++)
    {
        src |= ci_save_local("n", j + 1, cols[j].name);
        src |= ci_save_local("a", j + 1, cols[j].aliases);
        src |= ci_save_local("l", j + 1, cols[j].label);
        src |= ci_save_local("c", j + 1, cols[j].level ? "level" : "index");
    }
    /* the decomposition columns, in the order compute makes them */
    if (ctools_parse_bool_option(args, "bygroup"))
    {
        size_t D = 0, Dsh = 0;
        for (size_t j = 0; j < K && !src; j++)
        {
            ci_kind kind = cols[j].stat.kind;
            if (kind != CI_GE && kind != CI_ATK && kind != CI_GINI)
                continue;
            static const char *const parts[] = {"within", "between", "overlap"};
            int nparts = kind == CI_GINI ? 3 : 2;
            for (int p = 0; p < nparts; p++)
            {
                D++;
                if (cols[j].shown)
                    Dsh++;
                snprintf(buf, sizeof(buf), "%s_%s", parts[p], cols[j].name);
                src |= ci_save_local("dn", D, buf);
                src |= ci_save_local("dp", D, parts[p]);
                snprintf(buf, sizeof(buf), "%zu", j + 1);
                src |= ci_save_local("ds", D, buf);
                snprintf(buf, sizeof(buf), "%c:%s", parts[p][0] - 32, cols[j].label);
                src |= ci_save_local("dl", D, buf);
            }
        }
        snprintf(buf, sizeof(buf), "%zu", D);
        src |= ci_save_local("D", 0, buf);
        snprintf(buf, sizeof(buf), "%zu", Dsh);
        src |= ci_save_local("Dsh", 0, buf);
    }
    free(stats);
    free(cols);
    return src;
}

/* ===========================================================================
   The sample
   =========================================================================== */

/* Keep the rows with keep[i] != 0, in order, in every column and in the
 * observation map. Returns the number kept. */
static size_t ci_compact(ctools_filtered_data *loaded, const unsigned char *keep, int threads)
{
    stata_data *data = &loaded->data;
    size_t n = data->nobs, kept = 0;
    for (size_t i = 0; i < n; i++)
        kept += keep[i] != 0;
    if (kept == n)
        return n;
    int team = (size_t)threads < data->nvars + 1 ? threads : (int)data->nvars + 1;
    #pragma omp parallel for schedule(dynamic, 1) num_threads(team) if (team > 1 && n >= 100000)
    for (size_t v = 0; v <= data->nvars; v++)
    {
        if (v == data->nvars)
        {
            if (loaded->obs_map)
            {
                size_t at = 0;
                for (size_t i = 0; i < n; i++)
                    if (keep[i])
                        loaded->obs_map[at++] = loaded->obs_map[i];
            }
            continue;
        }
        stata_variable *var = &data->vars[v];
        size_t at = 0;
        if (var->type == STATA_TYPE_DOUBLE)
        {
            double *x = var->data.dbl;
            for (size_t i = 0; i < n; i++)
                if (keep[i])
                    x[at++] = x[i];
        }
        else
        {
            ctools_string_arena *arena = var->_arena;
            int owned = var->string_storage == CTOOLS_STRINGS_OWNED &&
                        (!arena || arena->has_fallback);
            char **s = var->data.str;
            for (size_t i = 0; i < n; i++)
            {
                if (keep[i])
                    s[at++] = s[i];
                else if (owned && s[i] && (!arena || !ctools_string_arena_owns(arena, s[i])))
                    free(s[i]);
            }
        }
        var->nobs = kept;
    }
    data->nobs = kept;
    return kept;
}

static inline int ci_missing_key(const stata_variable *v, size_t i, double missval)
{
    if (v->type == STATA_TYPE_STRING)
    {
        const char *s = v->data.str[i];
        return !s || !*s;
    }
    return !(v->data.dbl[i] < missval);
}

/*
    ineqdeco's sample. Returns 0, 401, 402, 2000 or 920. Counts the incomes
    below zero and at zero among the rows the other rules keep.
*/
static int ci_apply_sample(ctools_filtered_data *loaded, const ci_config *config,
                           size_t first_key, size_t nkeys_checked, int threads, double *nneg,
                           double *nzero)
{
    stata_data *data = &loaded->data;
    const size_t n = data->nobs;
    const double missval = SV_missval;
    const double *x = data->vars[0].data.dbl;
    const double *w = config->wtype != CI_W_NONE ? data->vars[1].data.dbl : NULL;
    const int whole = config->wtype == CI_W_FWEIGHT;
    unsigned char *keep = malloc(n ? n : 1);
    if (!keep)
        return 920;
    int team = n >= 200000 ? threads : 1;
    int negative = 0, fractional = 0, dropped = 0;
    double neg = 0, zero = 0;
    #pragma omp parallel for schedule(static) num_threads(team) if (team > 1) \
        reduction(|: negative, fractional, dropped) reduction(+: neg, zero)
    for (size_t i = 0; i < n; i++)
    {
        int k = x[i] < missval;
        if (w)
        {
            double v = w[i];
            if (!(v < missval) || v == 0.0)
                k = 0;
            else
            {
                negative |= v < 0.0;
                fractional |= whole && v != floor(v);
            }
        }
        for (size_t c = 0; c < nkeys_checked && k; c++)
            if (ci_missing_key(&data->vars[first_key + c], i, missval))
                k = 0;
        if (k)
        {
            neg += x[i] < 0.0;
            zero += x[i] == 0.0;
            if (!config->nonpositive && !(x[i] > 0.0))
                k = 0;
        }
        keep[i] = (unsigned char)k;
        dropped |= !k;
    }
    *nneg = neg;
    *nzero = zero;
    if (fractional || negative)
    {
        free(keep);
        return fractional ? 401 : 402;
    }
    size_t kept = dropped ? ci_compact(loaded, keep, threads) : n;
    free(keep);
    return kept ? 0 : 2000;
}

/* ===========================================================================
   Groups within groups
   =========================================================================== */

/* Shallow view of some loaded columns, for ccollapse's grouping */
static stata_data ci_view(const stata_data *data, stata_variable *vars, const size_t *columns,
                          size_t ncolumns)
{
    stata_data view;
    stata_data_init(&view);
    for (size_t k = 0; k < ncolumns; k++)
        vars[k] = data->vars[columns[k]];
    view.nobs = data->nobs;
    view.nvars = ncolumns;
    view.vars = vars;
    return view;
}

static int ci_equal_rows(const stata_data *view, size_t nkeys, size_t a, size_t b)
{
    for (size_t k = 0; k < nkeys; k++)
    {
        const stata_variable *v = &view->vars[k];
        if (v->type == STATA_TYPE_STRING)
        {
            const char *s = v->data.str[a], *t = v->data.str[b];
            if (strcmp(s ? s : "", t ? t : ""))
                return 0;
        }
        else if (v->data.dbl[a] != v->data.dbl[b])
            return 0;
    }
    return 1;
}

/*
    The groups of (by, extra) and, for each by() group c, its first such
    group cell_first[c] (cell_first[G] = the number of groups): groups are
    numbered by key, by() values first, so the groups of one by() group are
    consecutive. The local index of a row within its by() group is
    gid[row] - cell_first[cell of row].
*/
static stata_retcode ci_subgroups(const stata_data *data, const size_t *by, size_t nby,
                                  const size_t *extra, size_t nextra, size_t G, int threads,
                                  cc_groups *out, size_t **cell_first)
{
    stata_variable stack[64];
    size_t cols[64];
    if (nby + nextra > 64)
        return STATA_ERR_INVALID_INPUT;
    for (size_t k = 0; k < nby; k++)
        cols[k] = by[k];
    for (size_t k = 0; k < nextra; k++)
        cols[nby + k] = extra[k];
    stata_data view = ci_view(data, stack, cols, nby + nextra);
    stata_retcode rc = cc_group_rows(&view, nby + nextra, threads, out);
    if (rc != STATA_OK)
        return rc;
    size_t *first = malloc((G + 1) * sizeof(*first));
    if (!first)
        return STATA_ERR_MEMORY;
    size_t c = 0;
    for (size_t f = 0; f < out->ngroups; f++)
    {
        if (f == 0 || !ci_equal_rows(&view, nby, out->first[f], out->first[f - 1]))
        {
            if (c >= G)
            {
                free(first);
                return STATA_ERR_INVALID_INPUT;
            }
            first[c++] = f;
        }
    }
    if (c != G)
    {
        free(first);
        return STATA_ERR_INVALID_INPUT;
    }
    first[G] = out->ngroups;
    *cell_first = first;
    return STATA_OK;
}

/* ===========================================================================
   compute
   =========================================================================== */

/* The statistics of the segments [starts[s], starts[s+1]) of x and w into
 * out[s * stride ...], the moments into mom[s]: large segments one at a
 * time with the team, the others in parallel */
static stata_retcode ci_all_segments(const ci_plan *plan, const double *x, const double *w,
                                     const size_t *starts, size_t nseg, double *out,
                                     size_t stride, ci_moments *mom, int threads)
{
    stata_retcode status = STATA_OK;
    for (size_t s = 0; s < nseg && status == STATA_OK; s++)
    {
        size_t lo = starts[s], len = starts[s + 1] - lo;
        if (threads > 1 && len >= CI_GROUP_BIG)
            status = ci_segment_stats(plan, x + lo, w ? w + lo : NULL, len, out + s * stride,
                                      &mom[s], threads);
    }
    if (status != STATA_OK)
        return status;
    int failed = 0;
    #pragma omp parallel for schedule(dynamic, 16) num_threads(threads) \
        if (threads > 1 && nseg > 1) reduction(| : failed)
    for (size_t s = 0; s < nseg; s++)
    {
        size_t lo = starts[s], len = starts[s + 1] - lo;
        if (threads > 1 && len >= CI_GROUP_BIG)
            continue;
        if (ci_segment_stats(plan, x + lo, w ? w + lo : NULL, len, out + s * stride, &mom[s], 1) !=
            STATA_OK)
            failed = 1;
    }
    return failed ? STATA_ERR_MEMORY : STATA_OK;
}

static stata_retcode ci_gather_keys(const stata_data *data, const size_t *by, size_t nby,
                                    const perm_idx_t *first, size_t G, stata_data *keys)
{
    stata_data_init(keys);
    if (!nby)
        return STATA_OK;
    keys->vars = ctools_safe_cacheline_alloc2(nby, sizeof(*keys->vars));
    if (!keys->vars)
        return STATA_ERR_MEMORY;
    memset(keys->vars, 0, nby * sizeof(*keys->vars));
    keys->nvars = nby;
    keys->nobs = G;
    for (size_t k = 0; k < nby; k++)
    {
        const stata_variable *src = &data->vars[by[k]];
        stata_variable *dst = &keys->vars[k];
        dst->nobs = G;
        if (src->type == STATA_TYPE_DOUBLE)
        {
            dst->type = STATA_TYPE_DOUBLE;
            dst->data.dbl = ctools_safe_cacheline_alloc2(G ? G : 1, sizeof(double));
            if (!dst->data.dbl)
                return STATA_ERR_MEMORY;
            /* + 0.0 turns a -0.0 key (grouped with +0.0) into +0.0, so row
               names, r(levels) and stored by() values never read "-0" */
            for (size_t g = 0; g < G; g++)
                dst->data.dbl[g] = src->data.dbl[first[g]] + 0.0;
            continue;
        }
        size_t bytes = 0, longest = 0;
        for (size_t g = 0; g < G; g++)
        {
            const char *s = src->data.str[first[g]];
            size_t len = s ? strlen(s) : 0;
            bytes += len + 1;
            if (len > longest)
                longest = len;
        }
        dst->type = STATA_TYPE_STRING;
        dst->str_maxlen = longest;
        dst->data.str = ctools_safe_cacheline_alloc2(G ? G : 1, sizeof(char *));
        ctools_string_arena *arena =
            ctools_string_arena_create(bytes ? bytes : 1, CTOOLS_STRING_ARENA_NO_FALLBACK);
        dst->_arena = arena;
        if (dst->data.str)
            memset(dst->data.str, 0, (G ? G : 1) * sizeof(char *));
        if (!dst->data.str || !arena)
            return STATA_ERR_MEMORY;
        for (size_t g = 0; g < G; g++)
        {
            const char *s = src->data.str[first[g]];
            dst->data.str[g] = ctools_string_arena_strdup(arena, s ? s : "");
            if (!dst->data.str[g])
                return STATA_ERR_MEMORY;
        }
    }
    return STATA_OK;
}

static ST_retcode ci_compute(const char *args)
{
    ci_config config;
    ctools_filtered_data loaded;
    cc_groups cells, fine, clus, strat;
    ci_plan plan;
    ST_retcode rc = 0;
    stata_retcode status = STATA_OK;
    int *columns = NULL;
    uint64_t *keys = NULL, *skeys = NULL;
    uint32_t *idx = NULL, *sidx = NULL;
    double *ws = NULL, *R = NULL, *info = NULL, *S = NULL, *subR = NULL, *X = NULL;
    const double **srcs = NULL;
    double *fx = NULL, *fw = NULL, *mean0 = NULL;
    double *se = NULL, *lb = NULL, *ub = NULL, *nr = NULL;
    ci_moments *mom = NULL, *fmom = NULL;
    size_t *cell_fine = NULL, *fine_starts = NULL, *cell_clus = NULL, *cell_strat = NULL;
    size_t *nsubk = NULL, *nclusk = NULL, *nstratk = NULL;
    uint32_t *subpos = NULL, *finepos = NULL, *cluspos = NULL, *stratpos = NULL;
    stata_data keydata, subdata;
    double seconds[8] = {0};
    double nneg = 0, nzero = 0;

    cineq_cleanup_state();
    ctools_filtered_data_init(&loaded);
    stata_data_init(&keydata);
    stata_data_init(&subdata);
    memset(&cells, 0, sizeof(cells));
    memset(&fine, 0, sizeof(fine));
    memset(&clus, 0, sizeof(clus));
    memset(&strat, 0, sizeof(strat));

    double started = ctools_timer_seconds();
    /* no warning of an earlier call may outlive a failure of this one */
    ctools_scal_save("_cineq_nneg", 0.0);
    ctools_scal_save("_cineq_nzero", 0.0);
    rc = ci_parse_config(args, &config);
    if (rc)
    {
        if (rc == 198)
            ctools_error(CINEQ_MODULE, "invalid arguments");
        else
            ctools_error_alloc(CINEQ_MODULE);
        goto done;
    }
    const double missval = SV_missval;
    if (ci_plan_build(&plan, config.stats, config.nstats, config.nonpositive, missval))
    {
        ctools_error(CINEQ_MODULE, "too many distinct parameters");
        rc = 198;
        goto done;
    }
    const size_t K = config.nstats;
    const size_t D = config.bygroup ? ci_decomp_columns(&plan) : 0;
    const size_t KD = K + D;
    const int weighted = config.wtype != CI_W_NONE;
    /* column layout of the loaded data */
    const size_t c_by = 1 + (size_t)weighted;
    const size_t c_bygroup = c_by + config.nby;
    const size_t c_cluster = c_bygroup + (size_t)config.bygroup;
    const size_t c_strata = c_cluster + (size_t)config.cluster;
    const size_t c_src = c_strata + config.nstrata;
    const size_t nload = c_src + config.nsrc;
    if ((size_t)SF_nvars() != nload + (size_t)config.marker)
    {
        ctools_error(CINEQ_MODULE, "the variables do not match the arguments");
        rc = 198;
        goto done;
    }
    if (SF_var_is_string(1) || (weighted && SF_var_is_string(2)))
    {
        rc = 109;
        goto done;
    }
    for (size_t v = 1; v <= nload; v++)
    {
        if (SF_var_is_strl((int)v))
        {
            ctools_error(CINEQ_MODULE, "strL variables are not supported");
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
                                  CTOOLS_LOAD_NO_SORT_ORDER | CTOOLS_LOAD_ROW_TILES);
    if (status != STATA_OK)
    {
        if (status != STATA_ERR_CANCELLED)
            ctools_error(CINEQ_MODULE, "failed to load data");
        rc = ctools_stata_rc(status);
        goto done;
    }
    seconds[0] = ctools_timer_seconds() - started;
    if (loaded.data.nobs == 0)
    {
        rc = 2000;
        goto done;
    }

    /* Sample: the bygroup(), cluster() and strata() values must not be missing */
    double mark = ctools_timer_seconds();
    rc = ci_apply_sample(&loaded, &config, c_bygroup, nload - c_bygroup, threads, &nneg, &nzero);
    if (rc)
    {
        if (rc == 920)
            ctools_error_alloc(CINEQ_MODULE);
        if (rc == 2000)
        {
            ctools_scal_save("_cineq_nneg", nneg);
            ctools_scal_save("_cineq_nzero", nzero);
        }
        goto done;
    }
    const stata_data *data = &loaded.data;
    const size_t N = data->nobs;
    const double *x = data->vars[0].data.dbl;
    const double *w = weighted ? data->vars[1].data.dbl : NULL;
    if (config.nsrc)
    {
        /* the sources must add up to the income variable */
        srcs = malloc(config.nsrc * sizeof(*srcs));
        if (!srcs)
        {
            status = STATA_ERR_MEMORY;
            goto failed;
        }
        for (size_t k = 0; k < config.nsrc; k++)
            srcs[k] = data->vars[c_src + k].data.dbl;
        size_t bad = 0;
        if (!ci_sources_check(x, srcs, config.nsrc, N, &bad))
        {
            char msg[160];
            snprintf(msg, sizeof(msg),
                     "the sources do not add up to the income variable (observation %.0f)",
                     (double)loaded.obs_map[bad]);
            ctools_error(CINEQ_MODULE, msg);
            rc = 459;
            goto done;
        }
    }
    seconds[1] = ctools_timer_seconds() - mark;

    /* Groups */
    mark = ctools_timer_seconds();
    size_t bycols[64];
    /* every key set below (by() plus cluster() and strata(), or by() plus
       bygroup()) is grouped through 64-column arrays */
    if (config.nby > 64 || config.nby + config.nstrata + (config.cluster ? 1 : 0) > 64 ||
        config.nby + (config.bygroup ? 1 : 0) > 64)
    {
        ctools_error(CINEQ_MODULE, "too many variables in by(), bygroup(), cluster() and "
                                   "strata(); at most 64 together");
        rc = 103;
        goto done;
    }
    for (size_t k = 0; k < config.nby; k++)
        bycols[k] = c_by + k;
    {
        stata_variable stack[64];
        stata_data view = ci_view(data, stack, bycols, config.nby);
        status = cc_group_rows(&view, config.nby, threads, &cells);
        if (status == STATA_OK)
            status = cc_groups_order(&cells, threads);
    }
    if (status != STATA_OK)
        goto failed;
    const size_t G = cells.ngroups;
    const size_t *starts = cells.starts;
    if (config.bygroup)
    {
        size_t col = c_bygroup;
        status = ci_subgroups(data, bycols, config.nby, &col, 1, G, threads, &fine, &cell_fine);
    }
    if (status == STATA_OK && config.cluster)
    {
        /* PSU identifiers are local to a stratum, not globally unique. */
        size_t cols[65];
        cols[0] = c_cluster;
        for (size_t k = 0; k < config.nstrata; k++) cols[k + 1] = c_strata + k;
        status = ci_subgroups(data, bycols, config.nby, cols, 1 + config.nstrata,
                             G, threads, &clus, &cell_clus);
    }
    if (status == STATA_OK && config.nstrata)
    {
        size_t scols[64];
        for (size_t k = 0; k < config.nstrata && k < 64; k++)
            scols[k] = c_strata + k;
        status = ci_subgroups(data, bycols, config.nby, scols, config.nstrata, G, threads, &strat,
                              &cell_strat);
    }
    if (status != STATA_OK)
        goto failed;
    seconds[2] = ctools_timer_seconds() - mark;
    if (ctools_cancel_requested())
    {
        rc = 1;
        goto done;
    }

    /* Sort each group's incomes, carrying the row when anything else is
     * needed of it */
    mark = ctools_timer_seconds();
    const int need_idx = weighted || config.bygroup || config.cluster || config.nstrata || config.nsrc;
    keys = ctools_safe_malloc2(N, sizeof(*keys));
    skeys = ctools_safe_malloc2(N, sizeof(*skeys));
    if (need_idx)
    {
        idx = ctools_safe_malloc2(N, sizeof(*idx));
        sidx = ctools_safe_malloc2(N, sizeof(*sidx));
    }
    if (!keys || !skeys || (need_idx && (!idx || !sidx)))
    {
        status = STATA_ERR_MEMORY;
        goto failed;
    }
    {
        const perm_idx_t *perm = cells.contiguous ? NULL : cells.perm;
        #pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1 && N >= 100000)
        for (size_t p = 0; p < N; p++)
        {
            size_t row = perm ? perm[p] : p;
            keys[p] = ci_key(x[row]);
            if (idx)
                idx[p] = (uint32_t)row;
        }
    }
    status = ci_sort_segments(keys, idx, starts, G, skeys, sidx, threads);
    if (status != STATA_OK)
        goto failed;
    double *xs = (double *)keys;
    #pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1 && N >= 100000)
    for (size_t p = 0; p < N; p++)
        xs[p] = ci_unkey(keys[p]);
    if (weighted)
    {
        ws = (double *)skeys; /* the key scratch is free */
        skeys = NULL;
        #pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1 && N >= 100000)
        for (size_t p = 0; p < N; p++)
            ws[p] = w[idx[p]];
    }
    seconds[3] = ctools_timer_seconds() - mark;
    if (ctools_cancel_requested())
    {
        rc = 1;
        goto done;
    }

    /* The statistics of each group */
    mark = ctools_timer_seconds();
    R = ctools_safe_malloc2(G ? G : 1, KD * sizeof(*R));
    info = ctools_safe_malloc2(G ? G : 1, 3 * sizeof(*info));
    mom = ctools_safe_malloc2(G ? G : 1, sizeof(*mom));
    if (!R || !info || !mom)
    {
        status = STATA_ERR_MEMORY;
        goto failed;
    }
    status = ci_all_segments(&plan, xs, ws, starts, G, R, KD, mom, threads);
    if (status != STATA_OK)
        goto failed;
    for (size_t g = 0; g < G; g++)
    {
        info[g * 3] = (double)loaded.obs_map[cells.first[g]];
        info[g * 3 + 1] = mom[g].n;
        info[g * 3 + 2] = ci_storable(ci_mom_weight(&mom[g]), missval);
    }
    seconds[4] = ctools_timer_seconds() - mark;

    /* Decomposition by bygroup(): each sorted group reordered by subgroup */
    mark = ctools_timer_seconds();
    const size_t nfine = config.bygroup ? fine.ngroups : 0;
    if (config.bygroup)
    {
        fine_starts = malloc((nfine + 1) * sizeof(*fine_starts));
        subpos = ctools_safe_malloc2(N, sizeof(*subpos));
        finepos = ctools_safe_malloc2(N, sizeof(*finepos));
        fx = ctools_safe_malloc2(N, sizeof(*fx));
        fw = weighted ? ctools_safe_malloc2(N, sizeof(*fw)) : NULL;
        subR = ctools_safe_malloc2(nfine ? nfine : 1, K * sizeof(*subR));
        fmom = ctools_safe_malloc2(nfine ? nfine : 1, sizeof(*fmom));
        nsubk = malloc((G ? G : 1) * sizeof(*nsubk));
        size_t *cursor = malloc((nfine ? nfine : 1) * sizeof(*cursor));
        if (!fine_starts || !subpos || !finepos || !fx || (weighted && !fw) || !subR || !fmom ||
            !nsubk || !cursor)
        {
            free(cursor);
            status = STATA_ERR_MEMORY;
            goto failed;
        }
        memset(fine_starts, 0, (nfine + 1) * sizeof(*fine_starts));
        for (size_t i = 0; i < N; i++)
            fine_starts[fine.gid[i] + 1]++;
        for (size_t f = 0; f < nfine; f++)
            fine_starts[f + 1] += fine_starts[f];
        memcpy(cursor, fine_starts, nfine * sizeof(*cursor));
        #pragma omp parallel for schedule(dynamic, 16) num_threads(threads) if (threads > 1 && G > 1)
        for (size_t g = 0; g < G; g++)
        {
            nsubk[g] = cell_fine[g + 1] - cell_fine[g];
            for (size_t p = starts[g]; p < starts[g + 1]; p++)
            {
                const size_t f = fine.gid[idx[p]];
                const size_t q = cursor[f]++;
                fx[q] = xs[p];
                if (fw)
                    fw[q] = ws[p];
                finepos[q] = (uint32_t)(p - starts[g]);
                subpos[p] = (uint32_t)(f - cell_fine[g]);
            }
        }
        free(cursor);
        status = ci_all_segments(&plan, fx, fw, fine_starts, nfine, subR, K, fmom, threads);
        if (status != STATA_OK)
            goto failed;
        int oom = 0;
        #pragma omp parallel for schedule(dynamic, 16) num_threads(threads) if (threads > 1 && G > 1) reduction(|:oom)
        for (size_t g = 0; g < G; g++)
        {
            ci_decomp_input in;
            in.K = nsubk[g];
            in.mom = fmom + cell_fine[g];
            in.sub = subR + cell_fine[g] * K;
            in.whole = R + g * KD;
            in.total = mom[g];
            oom |= ci_decomp_compute(&plan, &in, R + g * KD + K) != STATA_OK;
        }
        if (oom)
        {
            status = STATA_ERR_MEMORY;
            goto failed;
        }
        /* the subgroup rows */
        S = ctools_safe_malloc2(nfine ? nfine : 1, (9 + K) * sizeof(*S));
        if (!S)
        {
            status = STATA_ERR_MEMORY;
            goto failed;
        }
        for (size_t g = 0; g < G; g++)
        {
            const double mg = ci_mom_mean(&mom[g]);
            for (size_t f = cell_fine[g]; f < cell_fine[g + 1]; f++)
            {
                double *row = S + f * (9 + K);
                const double mk = ci_mom_mean(&fmom[f]), v = ci_mom_share(&fmom[f], &mom[g]);
                row[0] = (double)(g + 1);
                row[1] = (double)loaded.obs_map[fine.first[f]];
                row[2] = fmom[f].n;
                row[3] = ci_storable(ci_mom_weight(&fmom[f]), missval);
                row[4] = ci_storable(v, missval);
                row[5] = ci_storable(mk, missval);
                row[6] = ci_storable(mk / mg, missval);
                row[7] = ci_storable(v * mk / mg, missval);
                row[8] = mk > 0.0 ? ci_storable(log(mk), missval) : missval;
                memcpy(row + 9, subR + f * K, K * sizeof(*row));
            }
        }
    }
    /* Decomposition by income source: the Gini, then each S-Gini */
    size_t ncolX = 0;
    double nus[CI_SRC_MAXNU];
    int nnu = 0;
    if (config.nsrc)
    {
        nus[nnu++] = 2.0;
        for (int q = 0; q < plan.nnu; q++)
            if (plan.nu[q] != 2.0)
                nus[nnu++] = plan.nu[q];
        ncolX = CI_SRC_FIXED + CI_SRC_PERNU * (size_t)nnu;
        X = ctools_safe_malloc2(G * (config.nsrc + 1), ncolX * sizeof(*X));
        if (!X)
        {
            status = STATA_ERR_MEMORY;
            goto failed;
        }
        ci_src_input sin;
        memset(&sin, 0, sizeof(sin));
        sin.G = G;
        sin.starts = starts;
        sin.xs = xs;
        sin.w = ws;
        sin.idx = idx;
        sin.nsrc = config.nsrc;
        sin.src = srcs;
        sin.nnu = nnu;
        sin.nu = nus;
        sin.missval = missval;
        sin.threads = threads;
        status = ci_sources_compute(&sin, X);
        if (status != STATA_OK)
            goto failed;
        char list[CI_SRC_MAXNU * 24] = "";
        for (int q = 0; q < nnu; q++)
        {
            char one[32];
            snprintf(one, sizeof(one), "%s%.15g", q ? " " : "", nus[q]);
            strcat(list, one);
        }
        rc = SF_macro_save("_cineq_srcnu", list);
        if (rc)
            goto done;
    }
    seconds[5] = ctools_timer_seconds() - mark;
    if (ctools_cancel_requested())
    {
        rc = 1;
        goto done;
    }

    /* Bootstrap */
    mark = ctools_timer_seconds();
    if (config.reps > 0)
    {
        se = ctools_safe_malloc2(G, KD * sizeof(*se));
        lb = ctools_safe_malloc2(G, KD * sizeof(*lb));
        ub = ctools_safe_malloc2(G, KD * sizeof(*ub));
        nr = ctools_safe_malloc2(G, KD * sizeof(*nr));
        mean0 = malloc(G * sizeof(*mean0));
        if (!se || !lb || !ub || !nr || !mean0)
        {
            status = STATA_ERR_MEMORY;
            goto failed;
        }
        for (size_t g = 0; g < G; g++)
            mean0[g] = ci_mom_mean(&mom[g]);
        if (config.cluster)
        {
            cluspos = ctools_safe_malloc2(N, sizeof(*cluspos));
            nclusk = malloc(G * sizeof(*nclusk));
            if (!cluspos || !nclusk)
            {
                status = STATA_ERR_MEMORY;
                goto failed;
            }
            #pragma omp parallel for schedule(dynamic, 16) num_threads(threads) if (threads > 1 && G > 1)
            for (size_t g = 0; g < G; g++)
            {
                nclusk[g] = cell_clus[g + 1] - cell_clus[g];
                for (size_t p = starts[g]; p < starts[g + 1]; p++)
                    cluspos[p] = (uint32_t)(clus.gid[idx[p]] - cell_clus[g]);
            }
        }
        if (config.nstrata)
        {
            stratpos = ctools_safe_malloc2(N, sizeof(*stratpos));
            nstratk = malloc(G * sizeof(*nstratk));
            if (!stratpos || !nstratk)
            {
                status = STATA_ERR_MEMORY;
                goto failed;
            }
            #pragma omp parallel for schedule(dynamic, 16) num_threads(threads) if (threads > 1 && G > 1)
            for (size_t g = 0; g < G; g++)
            {
                nstratk[g] = cell_strat[g + 1] - cell_strat[g];
                for (size_t p = starts[g]; p < starts[g + 1]; p++)
                    stratpos[p] = (uint32_t)(strat.gid[idx[p]] - cell_strat[g]);
            }
        }
        ci_boot_job job;
        memset(&job, 0, sizeof(job));
        job.plan = &plan;
        job.ndecomp = D;
        job.G = G;
        job.starts = starts;
        job.x = xs;
        job.w = ws;
        job.mean0 = mean0;
        job.estimates = R;
        job.fweights = config.wtype == CI_W_FWEIGHT;
        job.cluster = cluspos;
        job.nclusters = nclusk;
        job.stratum = stratpos;
        job.nstrata = nstratk;
        job.sub = config.bygroup ? subpos : NULL;
        job.nsub = nsubk;
        job.fine_pos = finepos;
        job.fine_starts = fine_starts;
        job.cell_fine = cell_fine;
        job.reps = config.reps;
        job.seed = config.seed;
        job.level = config.level;
        job.z = config.z;
        job.pctci = config.pctci;
        job.threads = threads;
        job.se = se;
        job.lb = lb;
        job.ub = ub;
        job.nrep = nr;
        status = ci_boot_run(&job);
        if (status != STATA_OK)
            goto failed;
    }
    seconds[6] = ctools_timer_seconds() - mark;

    status = ci_gather_keys(data, bycols, config.nby, cells.first, G, &keydata);
    if (status == STATA_OK && config.bygroup)
    {
        size_t col = c_bygroup;
        status = ci_gather_keys(data, &col, 1, fine.first, nfine, &subdata);
    }
    if (status != STATA_OK)
        goto failed;
    seconds[7] = ctools_timer_seconds() - started;

    {
        static const char *const names[] = {"_cineq_t_load", "_cineq_t_sample", "_cineq_t_group",
                                            "_cineq_t_sort", "_cineq_t_stats", "_cineq_t_decomp",
                                            "_cineq_t_boot", "_cineq_t_total"};
        double W = 0.0;
        for (size_t g = 0; g < G; g++)
            W += ci_mom_weight(&mom[g]);
        rc = ctools_scal_save("_cineq_G", (double)G);
        rc = rc ? rc : ctools_scal_save("_cineq_nfine", (double)nfine);
        rc = rc ? rc : ctools_scal_save("_cineq_ndecomp", (double)D);
        rc = rc ? rc : ctools_scal_save("_cineq_N", (double)N);
        rc = rc ? rc : ctools_scal_save("_cineq_W", ci_storable(W, missval));
        rc = rc ? rc : ctools_scal_save("_cineq_nneg", nneg);
        rc = rc ? rc : ctools_scal_save("_cineq_nzero", nzero);
        rc = rc ? rc : ctools_scal_save("_cineq_threads", (double)threads);
        rc = rc ? rc : ctools_scal_save("_cineq_threads_max", (double)threads);
#ifdef _OPENMP
        rc = rc ? rc : ctools_scal_save("_cineq_openmp_enabled", 1.0);
#else
        rc = rc ? rc : ctools_scal_save("_cineq_openmp_enabled", 0.0);
#endif
        for (size_t k = 0; k < sizeof(names) / sizeof(names[0]) && !rc; k++)
            rc = ctools_scal_save(names[k], seconds[k]);
    }
    if (!rc)
    {
        ci_state.ready = 1;
        ci_state.boot = config.reps > 0;
        ci_state.sub = config.bygroup;
        ci_state.G = G;
        ci_state.K = K;
        ci_state.D = D;
        ci_state.nfine = nfine;
        ci_state.nby = config.nby;
        ci_state.R = R;
        ci_state.info = info;
        ci_state.se = se;
        ci_state.lb = lb;
        ci_state.ub = ub;
        ci_state.nr = nr;
        ci_state.S = S;
        ci_state.X = X;
        ci_state.nsrc = config.nsrc;
        ci_state.ncolX = ncolX;
        ci_state.keys = keydata;
        ci_state.subkeys = subdata;
        R = info = se = lb = ub = nr = S = X = NULL;
        stata_data_init(&keydata);
        stata_data_init(&subdata);
    }
    goto done;

failed:
    if (status == STATA_ERR_MEMORY)
        ctools_error_alloc(CINEQ_MODULE);
    else if (status == STATA_ERR_UNSUPPORTED_TYPE)
        ctools_error(CINEQ_MODULE, "too many observations");
    else if (status != STATA_ERR_CANCELLED)
        ctools_error(CINEQ_MODULE, "internal error");
    rc = ctools_stata_rc(status);

done:
    free(columns);
    free(keys);
    free(skeys);
    free(idx);
    free(sidx);
    free(ws);
    free(R);
    free(info);
    free(S);
    free(X);
    free(srcs);
    free(subR);
    free(fx);
    free(fw);
    free(mean0);
    free(se);
    free(lb);
    free(ub);
    free(nr);
    free(mom);
    free(fmom);
    free(cell_fine);
    free(fine_starts);
    free(cell_clus);
    free(cell_strat);
    free(nsubk);
    free(nclusk);
    free(nstratk);
    free(subpos);
    free(finepos);
    free(cluspos);
    free(stratpos);
    free(config.stats);
    stata_data_free(&keydata);
    stata_data_free(&subdata);
    cc_groups_free(&cells);
    cc_groups_free(&fine);
    cc_groups_free(&clus);
    cc_groups_free(&strat);
    ctools_filtered_data_release(&loaded);
    return rc;
}

/* ===========================================================================
   fetch and store
   =========================================================================== */

static ST_retcode ci_store_matrix(const char *name, const double *values, size_t rows,
                                  size_t cols)
{
    if ((size_t)SF_row((char *)name) != rows || (size_t)SF_col((char *)name) != cols)
    {
        ctools_error(CINEQ_MODULE, "matrix %s does not match the results", name);
        return 503;
    }
    for (size_t r = 0; r < rows; r++)
        for (size_t c = 0; c < cols; c++)
        {
            ST_retcode rc = ctools_mat_store(name, (ST_int)(r + 1), (ST_int)(c + 1),
                                             values[r * cols + c]);
            if (rc)
                return rc;
        }
    return 0;
}

/* A growing string for the long locals fetch writes */
typedef struct
{
    char *s;
    size_t len, cap;
} ci_text;

static int ci_text_add(ci_text *t, const char *piece)
{
    size_t n = strlen(piece);
    if (t->len + n + 2 > t->cap)
    {
        size_t cap = (t->cap ? t->cap * 2 : 4096) + n;
        char *grown = realloc(t->s, cap);
        if (!grown)
            return -1;
        t->s = grown;
        t->cap = cap;
    }
    if (t->len)
        t->s[t->len++] = ' ';
    memcpy(t->s + t->len, piece, n + 1);
    t->len += n;
    return 0;
}

/* 1 when v holds numbers that are all whole, nonnegative and below 1e15 */
static int ci_whole_values(const stata_variable *v, size_t n)
{
    if (v->type != STATA_TYPE_DOUBLE)
        return 0;
    for (size_t i = 0; i < n; i++)
    {
        double x = v->data.dbl[i];
        if (!(x >= 0.0 && x < 1e15 && x == floor(x)))
            return 0;
    }
    return 1;
}

/* Row names: the values of v when they are whole numbers, else 1, 2, ... */
static int ci_row_names(const stata_variable *v, size_t n, ci_text *t)
{
    char buf[64];
    int whole = v && ci_whole_values(v, n);
    for (size_t i = 0; i < n; i++)
    {
        if (whole)
            snprintf(buf, sizeof(buf), "%.0f", v->data.dbl[i]);
        else
            snprintf(buf, sizeof(buf), "%zu", i + 1);
        if (ci_text_add(t, buf))
            return -1;
    }
    return whole;
}

static ST_retcode ci_fetch_names(int sub)
{
    ci_text t = {NULL, 0, 0};
    ST_retcode rc = 0;
    if (ci_state.nby == 0)
        rc = ci_text_add(&t, "all") ? 920 : 0;
    else if (ci_row_names(ci_state.nby == 1 ? &ci_state.keys.vars[0] : NULL, ci_state.G, &t) < 0)
        rc = 920;
    if (!rc)
        rc = SF_macro_save("_cineq_rows", t.s ? t.s : (char *)"");
    if (!rc && sub && ci_state.subkeys.nvars == 1)
    {
        const stata_variable *v = &ci_state.subkeys.vars[0];
        const size_t n = ci_state.nfine;
        t.len = 0;
        int whole = ci_row_names(v, n, &t);
        if (whole < 0)
            rc = 920;
        if (!rc)
            rc = SF_macro_save("_cineq_srows", t.s ? t.s : (char *)"");
        if (!rc)
            rc = SF_macro_save("_cineq_swhole", whole ? "1" : "0");
        /* the values, as levelsof lists them */
        t.len = 0;
        char buf[64];
        for (size_t i = 0; i < n && !rc; i++)
        {
            if (v->type == STATA_TYPE_DOUBLE)
            {
                snprintf(buf, sizeof(buf), "%.15g", v->data.dbl[i]);
                rc = ci_text_add(&t, buf) ? 920 : 0;
            }
            else
            {
                const char *s = v->data.str[i] ? v->data.str[i] : "";
                char *q = malloc(strlen(s) + 5);
                if (!q)
                    rc = 920;
                else
                {
                    sprintf(q, "`\"%s\"'", s);
                    rc = ci_text_add(&t, q) ? 920 : 0;
                    free(q);
                }
            }
        }
        if (!rc)
            rc = SF_macro_save("_cineq_levels", t.s ? t.s : (char *)"");
        if (!rc && v->type == STATA_TYPE_DOUBLE)
        {
            const char *name = "__cineq_V";
            if ((size_t)SF_row((char *)name) == n && SF_col((char *)name) == 1)
                for (size_t i = 0; i < n && !rc; i++)
                    rc = ctools_mat_store(name, (ST_int)(i + 1), 1, v->data.dbl[i]);
        }
    }
    free(t.s);
    return rc;
}

static ST_retcode ci_fetch(const char *args)
{
    if (!ci_state.ready)
    {
        ctools_error(CINEQ_MODULE, "nothing to fetch");
        return 198;
    }
    const size_t KD = ci_state.K + ci_state.D;
    ST_retcode rc = ci_store_matrix("__cineq_R", ci_state.R, ci_state.G, KD);
    rc = rc ? rc : ci_store_matrix("__cineq_I", ci_state.info, ci_state.G, 3);
    if (!rc && ctools_parse_bool_option(args, "boot") && ci_state.boot)
    {
        rc = ci_store_matrix("__cineq_SE", ci_state.se, ci_state.G, KD);
        rc = rc ? rc : ci_store_matrix("__cineq_LB", ci_state.lb, ci_state.G, KD);
        rc = rc ? rc : ci_store_matrix("__cineq_UB", ci_state.ub, ci_state.G, KD);
        rc = rc ? rc : ci_store_matrix("__cineq_NR", ci_state.nr, ci_state.G, KD);
    }
    if (!rc && ctools_parse_bool_option(args, "sub") && ci_state.sub)
        rc = ci_store_matrix("__cineq_S", ci_state.S, ci_state.nfine, 9 + ci_state.K);
    if (!rc && ctools_parse_bool_option(args, "src") && ci_state.X)
        rc = ci_store_matrix("__cineq_X", ci_state.X, ci_state.G * (ci_state.nsrc + 1),
                             ci_state.ncolX);
    if (!rc && ctools_parse_bool_option(args, "by") && ci_state.nby)
    {
        /* numeric by() values; a string by() variable gives missing */
        const size_t G = ci_state.G, nby = ci_state.nby;
        double *B = ctools_safe_malloc2(G ? G : 1, nby * sizeof(*B));
        if (!B)
            return 920;
        for (size_t g = 0; g < G; g++)
            for (size_t k = 0; k < nby; k++)
            {
                const stata_variable *v = &ci_state.keys.vars[k];
                B[g * nby + k] = v->type == STATA_TYPE_DOUBLE ? v->data.dbl[g] : SV_missval;
            }
        rc = ci_store_matrix("__cineq_B", B, G, nby);
        free(B);
    }
    if (!rc)
        rc = ci_fetch_names(ctools_parse_bool_option(args, "sub") && ci_state.sub);
    return rc;
}

/* Explicit long export. Stream from the retained subgroup table into an
 * otherwise empty frame. Its first columns are the original keys, followed
 * by N through lgmean and the requested statistics (no hidden columns). */
static ST_retcode ci_store_subgroups(void)
{
    const size_t nby = ci_state.nby;
    const size_t cols = (size_t)SF_nvars();
    if (!ci_state.sub || !ci_state.S || ci_state.subkeys.nvars != 1 ||
        cols < nby + 8 || cols > nby + 8 + ci_state.K ||
        (size_t)SF_nobs() != ci_state.nfine)
        return 198;

    for (size_t j = 0; j < cols; j++)
    {
        const stata_variable *key = j < nby  ? &ci_state.keys.vars[j]
                                  : j == nby ? &ci_state.subkeys.vars[0]
                                             : NULL;
        const int str = key && key->type == STATA_TYPE_STRING;
        const ST_int var = (ST_int)(j + 1);
        if ((SF_var_is_string(var) != 0) != str)
            return 198;
        for (size_t f = 0; f < ci_state.nfine; f++)
        {
            const double *row = ci_state.S + f * (9 + ci_state.K);
            const size_t index = j < nby ? (size_t)row[0] - 1 : f;
            const ST_int obs = (ST_int)(f + 1);
            ST_retcode rc;
            if (str)
                rc = SF_sstore(var, obs, key->data.str[index] ? key->data.str[index] : "");
            else
                rc = SF_vstore(var, obs, key ? key->data.dbl[index] : row[j - nby + 1]);
            if (rc)
                return rc;
        }
    }
    return SF_macro_save("_cineq_subgroups_stored", "1");
}

static ST_retcode ci_store(const char *args)
{
    if (!ci_state.ready)
    {
        ctools_error(CINEQ_MODULE, "nothing to store");
        return 198;
    }
    if (ctools_parse_bool_option(args, "subgroups"))
        return ci_store_subgroups();
    const int boot = ctools_parse_bool_option(args, "boot") && ci_state.boot;
    const size_t G = ci_state.G, KD = ci_state.K + ci_state.D, nby = ci_state.nby;
    const size_t nout = nby + 2 + KD * (boot ? 4 : 1);
    if ((size_t)SF_nvars() != nout || (size_t)SF_nobs() < G)
    {
        ctools_error(CINEQ_MODULE, "the dataset does not match the results");
        return 198;
    }
    for (size_t v = 0; v < nby; v++)
    {
        int is_string = SF_var_is_string((int)v + 1) != 0;
        if (is_string != (ci_state.keys.vars[v].type == STATA_TYPE_STRING))
        {
            ctools_error(CINEQ_MODULE, "the dataset does not match the results");
            return 198;
        }
    }
    /* by() columns are borrowed from the kept keys; the numbers are laid
     * out column by column */
    stata_data out;
    stata_data_init(&out);
    out.nvars = nout;
    out.nobs = G;
    out.vars = ctools_safe_cacheline_alloc2(nout, sizeof(*out.vars));
    double *block = ctools_safe_malloc2(G ? G : 1, (nout - nby) * sizeof(double));
    if (!out.vars || !block)
    {
        ctools_aligned_free(out.vars);
        free(block);
        ctools_error_alloc(CINEQ_MODULE);
        return 920;
    }
    memset(out.vars, 0, nout * sizeof(*out.vars));
    for (size_t v = 0; v < nby; v++)
    {
        out.vars[v] = ci_state.keys.vars[v];
        out.vars[v].buffer_storage = CTOOLS_BUFFER_BORROWED;
        out.vars[v].string_storage = CTOOLS_STRINGS_BORROWED;
    }
    for (size_t c = 0; c < nout - nby; c++)
    {
        double *col = block + c * G;
        stata_variable *var = &out.vars[nby + c];
        var->type = STATA_TYPE_DOUBLE;
        var->nobs = G;
        var->data.dbl = col;
        var->buffer_storage = CTOOLS_BUFFER_BORROWED;
        for (size_t g = 0; g < G; g++)
        {
            double v;
            if (c < 2)
                v = ci_state.info[g * 3 + 1 + c];
            else
            {
                size_t k = c - 2, part = k / KD, j = k % KD;
                const double *src = part == 0   ? ci_state.R
                                    : part == 1 ? ci_state.se
                                    : part == 2 ? ci_state.lb
                                                : ci_state.ub;
                v = src[g * KD + j];
            }
            col[g] = v;
        }
    }
    stata_retcode status = ctools_data_store(&out, 1);
    ctools_aligned_free(out.vars);
    free(block);
    if (status != STATA_OK)
    {
        ctools_error(CINEQ_MODULE, "failed to store the results");
        return ctools_stata_rc(status);
    }
    return 0;
}

/* ===========================================================================
   Entry point
   =========================================================================== */

ST_retcode cineq_main(const char *args)
{
    char op[16] = "";
    if (args)
        sscanf(args, "%15s", op);
    if (!strcmp(op, "parse"))
    {
        cineq_cleanup_state();
        return ci_parse_call(args);
    }
    if (!strcmp(op, "compute"))
        return ci_compute(args);
    if (!strcmp(op, "fetch"))
        return ci_fetch(args);
    if (!strcmp(op, "store"))
        return ci_store(args);
    cineq_cleanup_state();
    if (!strcmp(op, "clear"))
        return 0;
    ctools_error(CINEQ_MODULE, "unknown operation");
    return 198;
}
