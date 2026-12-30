/*
    cegen_impl.c
    Extensions to generate: the functions of egen in C

    Two plugin calls per command (see cegen_impl.h):

    compute  parse the request, load the sample (sources, by-variables and
             the sample marker in one parallel pass), run the function's
             kernel and keep the result with the sample's observation map;
    store    write the kept result into the new variable, which the ado
             created in between with its final storage type.

    The loaded sources are released as soon as the result exists. Memory is
    returned on the helper thread after the call, so Stata does not wait for
    it.

    License: MIT
*/

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "stplugin.h"
#include "ctools_alloc.h"
#include "ctools_config.h"
#include "ctools_parse.h"
#include "ctools_release.h"
#include "ctools_runtime.h"
#include "ctools_types.h"
#include "cegen_impl.h"
#include "cegen_internal.h"

/* ---------------------------------------------------------------------------
   The result kept between compute and store
   --------------------------------------------------------------------------- */

static struct
{
    int active;
    cegen_result result;
    ctools_filtered_data fd; /* the observation map; sources a string result borrows */
    size_t n;                /* rows of the sample */
    ST_int host_nobs;        /* _N when the result was computed */
} pending;

static void result_free(cegen_result *result, int later)
{
    if (later)
    {
        ctools_release_later_aligned(result->num);
        ctools_release_later(result->str);
        ctools_release_later(result->arena);
    }
    else
    {
        ctools_aligned_free(result->num);
        free(result->str);
        free(result->arena);
    }
    memset(result, 0, sizeof(*result));
}

void cegen_cleanup_state(void)
{
    result_free(&pending.result, 0);
    ctools_filtered_data_free(&pending.fd);
    memset(&pending, 0, sizeof(pending));
}

/* The same at the end of a store: the helper thread returns the memory */
static void pending_release(void)
{
    result_free(&pending.result, 1);
    ctools_filtered_data_release(&pending.fd);
    memset(&pending, 0, sizeof(pending));
}

/* ---------------------------------------------------------------------------
   Request parsing
   --------------------------------------------------------------------------- */

static const struct
{
    const char *name;
    cegen_fn fn;
} cegen_functions[] = {
    {"count", CEGEN_FN_COUNT},         {"mean", CEGEN_FN_MEAN},
    {"total", CEGEN_FN_TOTAL},         {"sd", CEGEN_FN_SD},
    {"min", CEGEN_FN_MIN},             {"max", CEGEN_FN_MAX},
    {"mdev", CEGEN_FN_MDEV},           {"skew", CEGEN_FN_SKEW},
    {"kurt", CEGEN_FN_KURT},           {"std", CEGEN_FN_STD},
    {"pc", CEGEN_FN_PC},               {"median", CEGEN_FN_MEDIAN},
    {"pctile", CEGEN_FN_PCTILE},       {"iqr", CEGEN_FN_IQR},
    {"mad", CEGEN_FN_MAD},             {"seq", CEGEN_FN_SEQ},
    {"rank", CEGEN_FN_RANK},           {"mode", CEGEN_FN_MODE},
    {"rowtotal", CEGEN_FN_ROWTOTAL},   {"rowmean", CEGEN_FN_ROWMEAN},
    {"rowsd", CEGEN_FN_ROWSD},         {"rowmin", CEGEN_FN_ROWMIN},
    {"rowmax", CEGEN_FN_ROWMAX},       {"rowfirst", CEGEN_FN_ROWFIRST},
    {"rowlast", CEGEN_FN_ROWLAST},     {"rowmiss", CEGEN_FN_ROWMISS},
    {"rownonmiss", CEGEN_FN_ROWNONMISS}, {"rowmedian", CEGEN_FN_ROWMEDIAN},
    {"rowpctile", CEGEN_FN_ROWPCTILE}, {"anycount", CEGEN_FN_ANYCOUNT},
    {"anymatch", CEGEN_FN_ANYMATCH},   {"anyvalue", CEGEN_FN_ANYVALUE},
    {"diff", CEGEN_FN_DIFF},           {"group", CEGEN_FN_GROUP},
    {"tag", CEGEN_FN_TAG},             {"cut", CEGEN_FN_CUT},
    {"fill", CEGEN_FN_FILL},           {"ma", CEGEN_FN_MA},
    {"concat", CEGEN_FN_CONCAT},       {"ends", CEGEN_FN_ENDS},
    {"xtile", CEGEN_FN_XTILE},
};

static void job_free(cegen_job *job)
{
    free(job->list);
    free(job->punct);
    job->list = NULL;
    job->punct = NULL;
}

static void report_free(cegen_report *report)
{
    free(report->needfmt);
    free(report->cuts);
    free(report->reps);
    memset(report, 0, sizeof(*report));
}

/* A real option that may be absent; 0 when it is present but not a number */
static int parse_real(const char *args, const char *key, double *value)
{
    return ctools_parse_double_checked(args, key, value) != CTOOLS_PARSE_INVALID;
}

/* Local macro `name' of the calling ado, of the stated byte length (owned
 * copy, terminated); NULL when it cannot be read */
static char *read_local(const char *name, size_t length)
{
    char spi_name[64];
    char *text = (char *)malloc(length + 2);
    if (!text)
        return NULL;
    snprintf(spi_name, sizeof(spi_name), "_%s", name);
    text[0] = '\0';
    if (length && SF_macro_use(spi_name, text, (ST_int)(length + 1)) != 0)
    {
        free(text);
        return NULL;
    }
    text[length] = '\0';
    return text;
}

/* The numbers of local cegen_list, as Stata wrote them: 0, 198 for text that
 * is no list, or 920 */
static ST_retcode parse_list(cegen_job *job, size_t length)
{
    char *text = read_local("cegen_list", length);
    if (!text)
        return 920;
    size_t cap = 16, n = 0;
    double *list = (double *)malloc(cap * sizeof(double));
    char *p = text;
    int ok = list != NULL;
    ST_retcode failure = ok ? 198 : 920;
    while (ok)
    {
        while (*p == ' ')
            p++;
        if (!*p)
            break;
        char *end;
        const double v = strtod(p, &end);
        if (end == p || (*end && *end != ' ') || !isfinite(v))
        {
            ok = 0;
            break;
        }
        if (n == cap)
        {
            cap *= 2;
            double *grown = (double *)realloc(list, cap * sizeof(double));
            if (!grown)
            {
                failure = 920;
                ok = 0;
                break;
            }
            list = grown;
        }
        list[n++] = v;
        p = end;
    }
    free(text);
    if (!ok)
    {
        free(list);
        return failure;
    }
    job->list = list;
    job->nlist = n;
    return 0;
}

/* ---------------------------------------------------------------------------
   xtile percentiles(): the values _pctile uses

   numlist, which wrote cegen_list, shows 13 significant digits, while
   _pctile (what egenmore passes percentiles() to) reads the text as typed:
   each number at full precision, and a range a(d)c, a[d]c or a/c (d = 1)
   expanded as numlist does internally. That expansion, fitted to _pctile's
   results on 16,000 elements of random ranges (Stata 19.5):

     v_1 = a; v_(i+1) = v_i + d, replaced by the nearest integer r when
     |v_(i+1) - r| < 1e-14 * (i+1) * |d| (i steps from a); the count is
     m + 1 with m = (c - a)/d rounded when within 2e-14 * m of an integer
     (then the last element is c itself), m truncated otherwise.

   The forms numlist also has (a b to c, a b:c) are not modeled: the values
   cegen_list shows are kept then, as they are when the count or a value
   does not agree with cegen_list.
   --------------------------------------------------------------------------- */

static const char *skip_blanks(const char *p)
{
    while (*p == ' ' || *p == '\t' || *p == ',')
        p++;
    return p;
}

static const char *skip_spaces(const char *p)
{
    while (*p == ' ' || *p == '\t')
        p++;
    return p;
}

/* A number at p; NULL when there is none */
static const char *read_number(const char *p, double *v)
{
    char *end;
    p = skip_spaces(p);
    if (!((*p >= '0' && *p <= '9') || *p == '.' || *p == '-' || *p == '+'))
        return NULL;
    *v = strtod(p, &end);
    if (end == p || !isfinite(*v))
        return NULL;
    return end;
}

/* Append the elements of a(d)c to out (cap grows); 0 when not modeled */
static int expand_range(double a, double d, double c, double **out, size_t *n, size_t *cap)
{
    if (d == 0.0 || !isfinite(d))
        return 0;
    const double m = (c - a) / d;
    if (!(m >= 0.0) || m > 1e7)
        return 0;
    const double r = floor(m + 0.5);
    const int on_grid = fabs(m - r) <= 2e-14 * r;
    const size_t steps = (size_t)(on_grid ? r : floor(m));
    if (*n + steps + 1 > *cap)
    {
        size_t want = *cap ? *cap : 16;
        while (want < *n + steps + 1)
            want *= 2;
        double *grown = (double *)realloc(*out, want * sizeof(double));
        if (!grown)
            return 0;
        *out = grown;
        *cap = want;
    }
    double v = a;
    (*out)[(*n)++] = v;
    for (size_t i = 1; i <= steps; i++)
    {
        v += d;
        const double nearest = floor(v + 0.5);
        if (fabs(v - nearest) < 1e-14 * (double)(i + 1) * fabs(d))
            v = nearest;
        (*out)[(*n)++] = v;
    }
    if (on_grid && steps)
        (*out)[*n - 1] = c;
    return 1;
}

static int exact_list(cegen_job *job, size_t length)
{
    char *text = read_local("cegen_praw", length);
    if (!text)
        return 0;
    size_t cap = job->nlist + 16, n = 0;
    double *vals = (double *)malloc(cap * sizeof(double));
    int ok = vals != NULL;
    const char *p = text;
    while (ok)
    {
        p = skip_blanks(p);
        if (!*p)
            break;
        double a, d, c;
        const char *q = read_number(p, &a);
        if (!q)
        {
            ok = 0;
            break;
        }
        const char *after = q;
        q = skip_spaces(q);
        if (*q == '/')
        {
            q = read_number(q + 1, &c);
            ok = q && expand_range(a, c >= a ? 1.0 : -1.0, c, &vals, &n, &cap);
        }
        else if (*q == '(' || *q == '[')
        {
            const char close = *q == '(' ? ')' : ']';
            q = read_number(q + 1, &d);
            if (q)
                q = skip_spaces(q);
            if (!q || *q != close)
            {
                ok = 0;
                break;
            }
            q = read_number(q + 1, &c);
            ok = q && expand_range(a, d, c, &vals, &n, &cap);
        }
        else
        {
            if (n == cap)
            {
                cap *= 2;
                double *grown = (double *)realloc(vals, cap * sizeof(double));
                if (!grown)
                {
                    ok = 0;
                    break;
                }
                vals = grown;
            }
            vals[n++] = a;
            q = after;
        }
        p = q;
        /* the next item starts after a blank or a comma */
        if (ok && *p && *p != ' ' && *p != '\t' && *p != ',')
            ok = 0;
    }
    free(text);
    /* the same elements as numlist's, up to its 13 digits */
    if (ok && n != job->nlist)
        ok = 0;
    for (size_t i = 0; ok && i < n; i++)
    {
        const double shown = job->list[i];
        if (fabs(vals[i] - shown) > 1e-9 * (fabs(shown) > 1.0 ? fabs(shown) : 1.0))
            ok = 0;
    }
    for (size_t i = 1; ok && i < n; i++)
        if (vals[i] < vals[i - 1])
            ok = 0;
    if (ok)
    {
        free(job->list);
        job->list = vals;
    }
    else
        free(vals);
    return 1;
}

static ST_retcode job_parse(const char *args, cegen_job *job)
{
    char name[32] = "", type[16] = "";
    int value = 0;
    memset(job, 0, sizeof(*job));

    if (ctools_parse_string_option(args, "fn", name, sizeof(name)) != CTOOLS_PARSE_OK)
        return 198;
    for (size_t i = 0; i < sizeof(cegen_functions) / sizeof(cegen_functions[0]); i++)
        if (!strcmp(name, cegen_functions[i].name))
            job->fn = cegen_functions[i].fn;
    if (job->fn == CEGEN_FN_NONE)
        return 198;

    if (ctools_parse_int_option(args, "nsrc", &value) != CTOOLS_PARSE_OK || value < 0)
        return 198;
    job->nsrc = (size_t)value;
    if (ctools_parse_int_option(args, "nby", &value) != CTOOLS_PARSE_OK || value < 0)
        return 198;
    job->nby = (size_t)value;
    job->type = CEGEN_T_DOUBLE;
    if (ctools_parse_string_option(args, "type", type, sizeof(type)) == CTOOLS_PARSE_OK &&
        !cegen_type_parse(type, &job->type))
        return 198;

    job->xfloat = ctools_parse_bool_option(args, "xfloat");
    job->stats = ctools_parse_bool_option(args, "stats");
    job->missing = ctools_parse_bool_option(args, "missing");
    job->prop = ctools_parse_bool_option(args, "prop");
    job->field = ctools_parse_bool_option(args, "field");
    job->track = ctools_parse_bool_option(args, "track");
    job->unique = ctools_parse_bool_option(args, "unique");
    job->minmode = ctools_parse_bool_option(args, "minmode");
    job->maxmode = ctools_parse_bool_option(args, "maxmode");
    job->strok = ctools_parse_bool_option(args, "strok");
    job->icodes = ctools_parse_bool_option(args, "icodes");
    job->label = ctools_parse_bool_option(args, "label");
    job->nomiss = ctools_parse_bool_option(args, "nomiss");
    job->head = ctools_parse_bool_option(args, "head");
    job->last = ctools_parse_bool_option(args, "last");
    job->tail = ctools_parse_bool_option(args, "tail");
    job->trim = ctools_parse_bool_option(args, "trim");
    job->altdef = ctools_parse_bool_option(args, "altdef");
    job->weighted = ctools_parse_bool_option(args, "weighted");

    job->p = 50.0;
    job->std_mean = 0.0;
    job->std_sd = 1.0;
    job->seq_from = 1.0;
    job->seq_block = 1.0;
    job->nobs_total = (double)SF_nobs();
    job->seq_to = job->nobs_total;
    double real = 0.0;
    if (!parse_real(args, "p", &job->p) || !parse_real(args, "smean", &job->std_mean) ||
        !parse_real(args, "ssd", &job->std_sd) || !parse_real(args, "from", &job->seq_from) ||
        !parse_real(args, "to", &job->seq_to) || !parse_real(args, "block", &job->seq_block))
        return 198;
    if (!parse_real(args, "nummode", &real))
        return 198;
    job->nummode = (long long)real;
    real = 0.0;
    if (!parse_real(args, "nq", &real))
        return 198;
    job->nq = (long long)real;
    real = 0.0;
    if (!parse_real(args, "window", &real))
        return 198;
    job->window = (long long)real;
    if (job->seq_block < 1.0 || job->nummode < 0 || job->nq < 0 || job->window < 0 ||
        job->nq > 2147483647LL)
        return 198;

    if (ctools_parse_int_option(args, "listlen", &value) == CTOOLS_PARSE_OK)
    {
        ST_retcode rc = value < 0 ? 198 : parse_list(job, (size_t)value);
        if (rc)
            return rc;
    }
    /* xtile percentiles(): the text as typed, for _pctile's own values */
    value = 0;
    if (ctools_parse_int_option(args, "prawlen", &value) == CTOOLS_PARSE_OK && value > 0 &&
        job->nlist)
    {
        if (!exact_list(job, (size_t)value))
            return 920;
    }
    job->verbose = ctools_parse_bool_option(args, "verbose");
    value = 0;
    if (ctools_parse_int_option(args, "punctlen", &value) == CTOOLS_PARSE_INVALID || value < 0)
        return 198;
    job->punct = read_local("cegen_punct", (size_t)value);
    if (!job->punct)
        return 920;
    job->punct_len = strlen(job->punct);
    return 0;
}

/* ---------------------------------------------------------------------------
   Reports: locals of the calling ado
   --------------------------------------------------------------------------- */

static ST_retcode save_text(const char *name, const char *text)
{
    char spi_name[64];
    snprintf(spi_name, sizeof(spi_name), "_%s", name);
    return SF_macro_save(spi_name, (char *)text) ? 920 : 0;
}

static ST_retcode save_count(const char *name, size_t value)
{
    char text[32];
    snprintf(text, sizeof(text), "%llu", (unsigned long long)value);
    return save_text(name, text);
}

static ST_retcode save_real(const char *name, double value)
{
    char text[40];
    snprintf(text, sizeof(text), "%.17g", value);
    return save_text(name, text);
}

static ST_retcode report_save(const cegen_job *job, const cegen_report *report,
                              const cegen_result *result, size_t n)
{
    ST_retcode rc = save_count("cegen_n", n);
    rc = rc ? rc : save_count("cegen_ngroups", report->ngroups);
    rc = rc ? rc : save_text("cegen_kind", result->str ? "str" : "num");
    rc = rc ? rc : save_count("cegen_strlen", report->strlen_max);
    rc = rc ? rc : save_count("cegen_allmiss", (size_t)report->all_missing);
    rc = rc ? rc : save_count("cegen_groupmiss", (size_t)report->group_missing);
    rc = rc ? rc : save_count("cegen_multiple", (size_t)report->multiple);
    rc = rc ? rc : save_count("cegen_maxmodes", report->max_modes);
    rc = rc ? rc : save_count("cegen_badgroups", report->bad_groups);
    rc = rc ? rc : save_text("cegen_needfmt", report->needfmt ? report->needfmt : "");
    rc = rc ? rc : save_count("cegen_overflow", (size_t)report->reps_overflow);
    rc = rc ? rc
            : save_text("cegen_ftype",
                        report->has_final_type ? cegen_type_name(report->final_type) : "");
    if (rc)
        return rc;

    /* The range and kind of a numeric result, for promotion and autotype */
    cegen_range range = {0, 1, 1, 0.0, 0.0};
    if (job->stats && result->num)
    {
        cegen_result_range(result->num, result->scalar && n ? 1 : n, &range);
        if (result->scalar && range.nonmissing)
            range.nonmissing = n;
    }
    rc = save_count("cegen_nonmissing", range.nonmissing);
    rc = rc ? rc : save_count("cegen_isint", (size_t)range.all_integer);
    rc = rc ? rc : save_count("cegen_isfloat", (size_t)range.all_float);
    rc = rc ? rc : save_real("cegen_min", range.min);
    rc = rc ? rc : save_real("cegen_max", range.max);
    if (rc)
        return rc;

    /* cut(): the cut points; group(, label): one observation per group */
    size_t items = report->ncuts > report->nreps ? report->ncuts : report->nreps;
    char *text = (char *)malloc(items * 26 + 1);
    if (!text)
        return 920;
    size_t used = 0;
    text[0] = '\0';
    for (size_t i = 0; i < report->ncuts; i++)
        used += (size_t)snprintf(text + used, 27, i ? " %.17g" : "%.17g", report->cuts[i]);
    rc = save_text("cegen_cuts", text);
    used = 0;
    text[0] = '\0';
    for (size_t i = 0; i < report->nreps; i++)
        used += (size_t)snprintf(text + used, 13, i ? " %u" : "%u", (unsigned)report->reps[i]);
    rc = rc ? rc : save_text("cegen_reps", text);
    free(text);
    return rc;
}

/* ---------------------------------------------------------------------------
   compute
   --------------------------------------------------------------------------- */

static stata_retcode run_kernel(const cegen_job *job, ctools_filtered_data *fd,
                                cegen_result *result, cegen_report *report)
{
    switch (job->fn)
    {
    case CEGEN_FN_RANK:
    case CEGEN_FN_MODE:
        return cegen_order_run(job, &fd->data, result, report);
    case CEGEN_FN_GROUP:
    case CEGEN_FN_TAG:
    case CEGEN_FN_CUT:
    case CEGEN_FN_FILL:
    case CEGEN_FN_MA:
        return cegen_keys_run(job, &fd->data, fd->obs_map, result, report);
    case CEGEN_FN_CONCAT:
    case CEGEN_FN_ENDS:
        return cegen_strings_run(job, &fd->data, result, report);
    case CEGEN_FN_XTILE:
        return cegen_xtile_run(job, &fd->data, result, report);
    case CEGEN_FN_PCTILE:
        if (job->altdef || job->weighted)
            return cegen_xtile_run(job, &fd->data, result, report);
        return cegen_stats_run(job, &fd->data, result, report);
    default:
        if (job->fn >= CEGEN_FN_ROWTOTAL && job->fn <= CEGEN_FN_DIFF)
            return cegen_rows_run(job, &fd->data, result, report);
        return cegen_stats_run(job, &fd->data, result, report);
    }
}

static ST_retcode cegen_compute(const char *args)
{
    const double t_start = ctools_timer_seconds();
    cegen_job job;
    cegen_report report;
    cegen_result result;
    ctools_filtered_data fd;
    memset(&report, 0, sizeof(report));
    memset(&result, 0, sizeof(result));
    ctools_filtered_data_init(&fd);
    cegen_cleanup_state();

    ST_retcode rc = job_parse(args, &job);
    if (rc)
    {
        job_free(&job);
        if (rc == 920)
            ctools_error_alloc(CEGEN_MODULE);
        else
            ctools_error(CEGEN_MODULE, "invalid request");
        return rc;
    }

    /* Sources, by-variables, then the sample marker */
    const int touse = ctools_parse_bool_option(args, "touse");
    const int skipif = ctools_parse_bool_option(args, "skipif");
    const int cutvar = ctools_parse_bool_option(args, "cutvar");
    const size_t nload = job.nsrc + job.nby;
    if ((size_t)SF_nvars() != nload + (touse ? 1 : 0) + (cutvar ? 1 : 0))
    {
        job_free(&job);
        ctools_error(CEGEN_MODULE, "unexpected number of variables");
        return 198;
    }
    /* cutpoints(): the variable after the by-variables (before the sample
     * marker, which comes last), read over every observation */
    if (cutvar)
        job.cutvar = (int)nload + 1;
    int flags = skipif ? CTOOLS_LOAD_SKIP_IF : touse ? CTOOLS_LOAD_MARKER : CTOOLS_LOAD_CHECK_IF;
    /* The grouping and ordering kernels allocate a permutation only if they sort. */
    flags |= CTOOLS_LOAD_NO_SORT_ORDER;

    stata_retcode status;
    if (nload)
    {
        int *indices = (int *)malloc(nload * sizeof(int));
        if (!indices)
        {
            job_free(&job);
            return 920;
        }
        for (size_t j = 0; j < nload; j++)
            indices[j] = (int)j + 1;
        /* A full column is its own observation map. Labeled groups still
         * need explicit observation numbers for their representatives. */
        if (skipif && !job.label && SF_in1() == 1 && SF_in2() == SF_nobs() &&
            SF_nobs() >= 2 * MIN_OBS_PER_THREAD)
            status = ctools_data_load_batch(&fd, indices, nload, NULL, 1, (size_t)SF_nobs());
        else
            status = ctools_data_load(&fd, indices, nload, 0, 0, flags | CTOOLS_LOAD_SMALL_TILES);
        free(indices);
    }
    else
        status = ctools_data_select(&fd, 0, 0, flags);
    const double t_load = ctools_timer_seconds();

    const size_t n = fd.data.nobs;
    result.fill = SV_missval;
    if (job.fn == CEGEN_FN_ANYCOUNT || job.fn == CEGEN_FN_ANYMATCH || job.fn == CEGEN_FN_TAG)
        result.fill = 0.0;
    if (status == STATA_OK)
        status = run_kernel(&job, &fd, &result, &report);
    const double t_compute = ctools_timer_seconds();

    if (status == STATA_OK)
        rc = report_save(&job, &report, &result, n);
    else
        rc = ctools_stata_rc(status);
    if (!rc)
    {
        char text[32];
        snprintf(text, sizeof(text), "%.6f", t_load - t_start);
        rc = save_text("cegen_t_load", text);
        snprintf(text, sizeof(text), "%.6f", t_compute - t_load);
        rc = rc ? rc : save_text("cegen_t_compute", text);
        rc = rc ? rc : save_count("cegen_threads", (size_t)ctools_get_max_threads());
    }
    /* verbose: the time of the result summary (the range and type checks
     * and the macros above) and the OpenMP flag, for the timing breakdown */
    if (!rc && ctools_parse_bool_option(args, "verbose"))
    {
        char text[32];
        snprintf(text, sizeof(text), "%.6f", ctools_timer_seconds() - t_compute);
        rc = save_text("cegen_t_report", text);
        rc = rc ? rc : save_count("cegen_openmp", (size_t)CTOOLS_OPENMP_ENABLED);
    }

    if (!rc && (result.num || result.str))
    {
        /* Keep the result and the observation map. A string result that
         * points into the sources (mode() of a string) keeps them too. */
        const int borrows = result.str && !result.arena;
        pending.active = 1;
        pending.result = result;
        pending.n = n;
        pending.host_nobs = SF_nobs();
        if (borrows)
        {
            pending.fd = fd;
            ctools_filtered_data_init(&fd);
        }
        else
        {
            pending.fd.obs_map = fd.obs_map;
            fd.obs_map = NULL;
        }
        memset(&result, 0, sizeof(result));
    }
    result_free(&result, 1);
    ctools_filtered_data_release(&fd);
    report_free(&report);
    job_free(&job);
    return rc;
}

/* ---------------------------------------------------------------------------
   store
   --------------------------------------------------------------------------- */

static ST_retcode cegen_store(const char *args)
{
    const double t_start = ctools_timer_seconds();
    char type_name[16] = "";
    cegen_type type = CEGEN_T_DOUBLE;
    if (!pending.active || pending.host_nobs != SF_nobs() || SF_nvars() != 1)
    {
        cegen_cleanup_state();
        ctools_error(CEGEN_MODULE, "no result to store");
        return 198;
    }
    if (ctools_parse_string_option(args, "type", type_name, sizeof(type_name)) !=
            CTOOLS_PARSE_OK ||
        !cegen_type_parse(type_name, &type))
    {
        cegen_cleanup_state();
        return 198;
    }

    const size_t nobs_total = (size_t)SF_nobs();
    size_t nmissing = 0;
    stata_retcode status;
    if (pending.result.str)
        status = cegen_store_strings(pending.result.str, pending.n, pending.fd.obs_map, 1,
                                     nobs_total, &nmissing);
    else
        status = cegen_store_numeric(&pending.result, pending.n, pending.fd.obs_map, 1,
                                     nobs_total, type, &nmissing);
    pending_release();
    if (status != STATA_OK)
    {
        if (status == STATA_ERR_STATA_WRITE)
            ctools_error(CEGEN_MODULE, "failed to write Stata data");
        return ctools_stata_rc(status);
    }
    char text[32];
    snprintf(text, sizeof(text), "%.6f", ctools_timer_seconds() - t_start);
    ST_retcode rc = save_text("cegen_t_store", text);
    return rc ? rc : save_count("cegen_nmiss", nmissing);
}

/* ---------------------------------------------------------------------------
   Entry point
   --------------------------------------------------------------------------- */

ST_retcode cegen_main(const char *args)
{
    if (!args)
        return 198;
    while (*args == ' ')
        args++;
    if (!strncmp(args, "compute ", 8))
        return cegen_compute(args + 8);
    if (!strncmp(args, "store ", 6))
        return cegen_store(args + 6);
    if (!strcmp(args, "discard"))
    {
        cegen_cleanup_state();
        return 0;
    }
    ctools_error(CEGEN_MODULE, "unknown request");
    return 198;
}
