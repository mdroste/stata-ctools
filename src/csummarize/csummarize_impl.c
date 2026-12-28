/*
 * csummarize_impl.c
 *
 * summarize in C (see csummarize_impl.h for the plugin calls and
 * csummarize_internal.h for the arithmetic).
 *
 * The rows are read once, a tile of 256 at a time and every variable of the
 * tile, because Stata keeps an observation's values together: one variable
 * after another would fetch every observation again. Workers take chunks of
 * rows as they finish. The first pass adds up sums, weights and extremes
 * while it reads. Deviations need the mean, so the values are kept in memory
 * for a second pass, which is much cheaper than reading them from Stata
 * again; meanonly has no second pass and keeps nothing. Detail's second pass
 * runs the serial third and fourth moments of each column next to its
 * percentiles (csummarize_order.c).
 *
 * Sums are formed per chunk and joined in the order of the chunks, whose
 * size depends on the data alone, so no result depends on the number of
 * threads.
 *
 * With a by prefix every group is a run of rows with results of its own.
 * Large groups are summarized one at a time by all workers, small ones side
 * by side by one worker each.
 *
 * Part of the ctools Stata plugin suite.
 */

#include "csummarize_impl.h"
#include "csummarize_internal.h"
#include "ctools_bygroups.h"
#include "ctools_cancel.h"
#include "ctools_config.h"
#include "ctools_expr.h"
#include "ctools_parse.h"
#include "ctools_release.h"
#include "ctools_runtime.h"
#include "ctools_spi.h"
#include "ctools_transport_internal.h"

#include <ctype.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

/* The columns of the result matrix; the ado reads them by these positions */
enum
{
    CS_R_N,
    CS_R_SUMW,
    CS_R_MEAN,
    CS_R_VAR,
    CS_R_SD,
    CS_R_MIN,
    CS_R_MAX,
    CS_R_SUM,
    CS_R_PLAIN, /* how many without detail */
    CS_R_SKEWNESS = CS_R_PLAIN,
    CS_R_KURTOSIS,
    CS_R_P1,
    CS_R_LOW = CS_R_P1 + CS_PERCENTILES,
    CS_R_HIGH = CS_R_LOW + CS_EXTREMES,
    CS_R_DETAIL = CS_R_HIGH + CS_EXTREMES
};

/* A worker is worth starting for this many values read (about 30
 * microseconds; benchmarks/csummarize.do) */
#define CS_MIN_CELLS 8192
/* Values per chunk of rows, and the most chunks. Chunks four times as large
 * left workers without a share at 30,000-100,000 rows of one variable. */
#define CS_CHUNK_CELLS 16384
#define CS_MAX_CHUNKS 2048
/* Bytes for the chunks' sums: fewer chunks when there are many columns */
#define CS_PART_BYTES ((size_t)64 << 20)
#define CS_MIN_CHUNKS 64
/* Bytes of values kept for the second pass: more columns take turns */
#ifndef CS_KEEP_BYTES /* tests set a small one */
#define CS_KEEP_BYTES ((size_t)2 << 30)
#endif
/* By-groups up to this many rows go to one worker each */
#define CS_GROUP_ROWS 65536

typedef enum
{
    CS_NONE,
    CS_AWEIGHT,
    CS_FWEIGHT,
    CS_IWEIGHT
} cs_wtype;

/* A variable read from Stata. direct is the first column that is this
 * variable alone, whose memory the values are read into, or -1. */
typedef struct
{
    int var, direct, node;
} cs_source;

/* A column is the product of factors[first .. first+count): the values of a
 * source, or 1 where it equals level and 0 elsewhere. A string variable is a
 * column without factors and has no observations. */
typedef struct
{
    int source, indicator;
    double level;
} cs_factor;
typedef struct
{
    int first, count;
} cs_column;

typedef struct
{
    int ncols, position, nsources, nfactors;
    cs_column *cols;
    cs_factor *factors;
    cs_source *sources;
    int weight, marker; /* plugin variables, or 0 */
    cs_wtype wtype;
    int detail, meanonly, verbose;
    int final_only; /* one result requested for an ordinary numeric varlist */
    int fields;
    int in1, in2;
    /* the if condition */
    char *text;
    ce_node *nodes;
    unsigned char *need;
    ce_parser parser;
    int filter, *strw;
    /* by-groups */
    int by[CTOOLS_BYGROUPS_MAX], nby;
    int *gfirst, ngroups;
} cs_plan;

/* One chunk's part of a column */
typedef struct
{
    dd_real sum, weight;
    double min, max;
    int64_t n;
} cs_part;

typedef struct
{
    int rows[CS_TILE];
    ce_scratch scratch;
    int have_scratch;
    double weights[CS_TILE];
    double *tiles;   /* CS_TILE values of each source, then of each column */
    double **values; /* where each source of the tile was read into */
    cs_first *first;
} cs_worker;

/* Memory of one run over a range of rows, reused by the next */
typedef struct
{
    cs_worker *workers;
    int nworkers;
    double *keep, *keepw;
    size_t keep_size, keepw_size, stride;
    int *kept;
    cs_part *part;
    dd_real *square;
    size_t kept_size, part_size, square_size;
} cs_space;

typedef struct
{
    double groups, read, moments; /* seconds */
} cs_times;

/* What a run leaves for fetch */
static struct
{
    double *results;
    size_t count;
    int fields;
} cs_saved;

void csummarize_cleanup_state(void)
{
    free(cs_saved.results);
    memset(&cs_saved, 0, sizeof(cs_saved));
}

/* ---- the statement ------------------------------------------------------- */

static int cs_local(const char *name, char *buffer, int size)
{
    buffer[0] = 0;
    if (SF_macro_use((char *)name, buffer, size - 1))
        return 198;
    buffer[size - 1] = 0;
    return 0;
}

static void cs_plan_free(cs_plan *p)
{
    if (!p)
        return;
    free(p->cols);
    free(p->factors);
    free(p->sources);
    free(p->text);
    free(p->nodes);
    free(p->need);
    free(p->strw);
    free(p->gfirst);
    free(p);
}

static int cs_source_of(cs_plan *p, int var)
{
    for (int s = 0; s < p->nsources; s++)
        if (p->sources[s].var == var)
            return s;
    p->sources[p->nsources] = (cs_source){var, -1, -1};
    return p->nsources++;
}

/* __cs_columns, columns= bytes long: one word a column, "3" or "3*5=2". The
 * usual list of variables first= to first+cols-1 is not spelled out: columns=
 * is then absent. */
static ST_retcode cs_parse_columns(cs_plan *p, int length)
{
    const int nvars = SF_nvars();
    size_t words = 0;
    char *text = malloc((size_t)length + 2);
    if (!text)
        return 920;
    ST_retcode rc = 0;
    text[0] = 0;
    /* (SF_macro_use would cut a longer text without saying so) */
    if (length && ((rc = cs_local("___cs_columns", text, length + 2)) || strlen(text) != (size_t)length))
        rc = 198;
    for (const char *s = text; *s; s++)
        words += *s == '*' || (*s != ' ' && (s == text || s[-1] == ' '));
    if (!*text)
        words = (size_t)p->ncols;
    p->cols = calloc((size_t)p->ncols, sizeof(*p->cols));
    p->factors = calloc(words + 1, sizeof(*p->factors));
    p->sources = calloc(words + 1, sizeof(*p->sources));
    if (!rc && (!p->cols || !p->factors || !p->sources))
        rc = 920;
    const char *s = text;
    int spelled = *text != 0;
    /* (without products every variable is a source of its own; a repeated
     * variable is then read twice) */
    for (int j = 0; j < p->ncols && !rc; j++)
    {
        cs_column *col = &p->cols[j];
        col->first = p->nfactors;
        for (;;)
        {
            char *end;
            long var = p->position + j;
            cs_factor f = {0, 0, 0.0};
            if (spelled)
            {
                var = strtol(s, &end, 10);
                if (end == s)
                    var = 0;
                s = end;
                if (*s == '=')
                {
                    f.indicator = 1;
                    f.level = strtod(s + 1, &end);
                    s = end;
                }
            }
            if (var < 1 || var > nvars || (size_t)p->nfactors >= words)
            {
                rc = 198;
                break;
            }
            if (!SF_var_is_string((ST_int)var))
            {
                if (spelled)
                    f.source = cs_source_of(p, (int)var);
                else
                {
                    f.source = p->nsources;
                    p->sources[p->nsources++] = (cs_source){(int)var, -1, -1};
                }
                p->factors[p->nfactors++] = f;
                col->count++;
            }
            if (!spelled || *s != '*')
                break;
            s++;
        }
        if (col->count == 1 && !p->factors[col->first].indicator)
        {
            cs_source *source = &p->sources[p->factors[col->first].source];
            if (source->direct < 0)
                source->direct = j;
        }
    }
    free(text);
    return rc;
}

/* The if condition, if there is one. Returns -1 when it is outside the
 * grammar. */
static ST_retcode cs_parse_filter(cs_plan *p)
{
    enum { TEXT = 16384 };
    p->filter = -1;
    p->text = malloc(4 * TEXT);
    if (!p->text)
        return 920;
    char *vars = p->text + TEXT, *scalars = vars + TEXT, *literals = scalars + TEXT;
    if (cs_local("___cs_if", p->text, TEXT))
        return 198;
    const char *c = p->text;
    while (isspace((unsigned char)*c))
        c++;
    if (!*c)
        return 0;
    if (cs_local("___cs_vars", vars, TEXT) || cs_local("___cs_scalars", scalars, TEXT) ||
        cs_local("___cs_literals", literals, TEXT))
        return 198;
    p->nodes = malloc(CE_MAX_NODES * sizeof(*p->nodes));
    p->need = calloc(CE_MAX_NODES, 1);
    if (!p->nodes || !p->need)
        return 920;
    p->strw = ctools_io_ctools_read_strw_from_stata((size_t)SF_nvars());
    ce_parser_init(&p->parser, p->nodes, CE_MAX_NODES, CE_GRAMMAR_GENERATE, vars, scalars, p->strw);
    p->parser.literals = literals;
    p->parser.fast = 0; /* which rows count must be Stata's choice */
    p->filter = ce_parse(&p->parser, c);
    if (p->filter < 0 || p->nodes[p->filter].is_str || p->parser.nsum || p->parser.nrand ||
        (p->nby && p->parser.uses_rows))
        return -1;
    p->parser.vars = p->parser.scalars = p->parser.literals = NULL;
    ce_mark_needed(&p->parser, p->filter, p->need, 0);
    /* a variable the condition reads is not read again */
    for (int s = 0; s < p->nsources; s++)
        for (int k = 0; k < p->parser.count; k++)
            if (p->need[k] && p->nodes[k].op == CE_VAR && p->nodes[k].a == p->sources[s].var)
                p->sources[s].node = k;
    return 0;
}

static ST_retcode cs_plan_build(const char *args, int rows, cs_plan **out)
{
    cs_plan *p = calloc(1, sizeof(*p));
    char wtype[16] = "none";
    int rc = 0, length = 0;
    *out = p;
    if (!p)
        return 920;
    p->position = 1;
    p->in1 = 1;
    p->in2 = SF_nobs();
    p->detail = ctools_parse_bool_option(args, "detail");
    p->meanonly = ctools_parse_bool_option(args, "meanonly");
    p->verbose = ctools_parse_bool_option(args, "verbose");
    p->fields = p->detail ? CS_R_DETAIL : CS_R_PLAIN;
    if (ctools_parse_int_option(args, "cols", &p->ncols) != CTOOLS_PARSE_OK || p->ncols < 1 ||
        ctools_parse_int_option(args, "first", &p->position) < 0 || p->position < 1 ||
        ctools_parse_int_option(args, "columns", &length) < 0 || length < 0 || length > INT_MAX - 2 ||
        ctools_parse_string_option(args, "wtype", wtype, sizeof(wtype)) < 0 ||
        ctools_parse_int_option(args, "weight", &p->weight) < 0 ||
        ctools_parse_int_option(args, "marker", &p->marker) < 0 ||
        ctools_parse_int_option(args, "in1", &p->in1) < 0 ||
        ctools_parse_int_option(args, "in2", &p->in2) < 0 ||
        ctools_parse_int_option(args, "by", &p->nby) < 0)
        return 198;
    p->wtype = !strcmp(wtype, "aweight")   ? CS_AWEIGHT
               : !strcmp(wtype, "fweight") ? CS_FWEIGHT
               : !strcmp(wtype, "iweight") ? CS_IWEIGHT
                                           : CS_NONE;
    const int nvars = SF_nvars();
    if ((p->wtype != CS_NONE) != (p->weight > 0) || p->weight < 0 || p->weight > nvars ||
        p->marker < 0 || p->marker > nvars || p->in1 < 1 || p->in2 > SF_nobs() || p->nby < 0 ||
        p->nby > CTOOLS_BYGROUPS_MAX || p->nby > nvars ||
        (p->weight && SF_var_is_string(p->weight)) || (p->marker && SF_var_is_string(p->marker)))
        return 198;
    if (p->nby)
    {
        /* by=3 bypos=5,6,7 */
        const char *by = strstr(args, "bypos=");
        by = by ? by + 6 : "";
        for (int k = 0; k < p->nby; k++)
        {
            char *end;
            long v = strtol(by, &end, 10);
            if (end == by || v < 1 || v > nvars)
                return 198;
            p->by[k] = (int)v;
            by = *end == ',' ? end + 1 : end;
        }
    }
    if (!(rc = cs_parse_columns(p, length)))
        rc = cs_parse_filter(p);
    /* Quiet calls and meanonly use only the last variable's r() results.
     * Keep the full plan for validation and for the reduction boundaries.
     * With no column expressions and no strings, source j is column j. */
    p->final_only = !rc && rows == 1 && p->ncols > 1 && !length &&
                    p->nsources == p->ncols && !p->nby && !p->weight &&
                    !p->marker && p->filter < 0;
    return rc;
}

/* ---- memory -------------------------------------------------------------- */

static void cs_space_free(cs_space *s, int later)
{
    for (int w = 0; w < s->nworkers; w++)
    {
        if (s->workers[w].have_scratch)
            ce_scratch_free(&s->workers[w].scratch);
        free(s->workers[w].tiles);
        free(s->workers[w].values);
        free(s->workers[w].first);
    }
    free(s->workers);
    if (later)
    {
        ctools_release_later_aligned(s->keep);
        ctools_release_later_aligned(s->keepw);
    }
    else
    {
        ctools_aligned_free(s->keep);
        ctools_aligned_free(s->keepw);
    }
    free(s->kept);
    free(s->part);
    free(s->square);
    memset(s, 0, sizeof(*s));
}

static int cs_space_init(const cs_plan *p, cs_space *s, int nworkers)
{
    memset(s, 0, sizeof(*s));
    s->workers = calloc((size_t)nworkers, sizeof(*s->workers));
    if (!s->workers)
        return 920;
    s->nworkers = nworkers;
    for (int k = 0; k < nworkers; k++)
    {
        cs_worker *w = &s->workers[k];
        w->tiles = malloc(((size_t)p->nsources + p->ncols) * CS_TILE * sizeof(double));
        w->values = malloc(((size_t)p->nsources + 1) * sizeof(*w->values));
        w->first = malloc((size_t)p->ncols * sizeof(*w->first));
        if (!w->tiles || !w->values || !w->first)
            return 920;
        if (p->filter >= 0)
        {
            w->have_scratch = 1;
            if (ce_scratch_init(&w->scratch, p->parser.count, p->parser.has_strings))
                return 920;
        }
    }
    return 0;
}

/* Grow *block to count elements of size bytes; the old contents go */
static int cs_reserve(void **block, size_t *have, size_t count, size_t size, int aligned)
{
    if (*block && count <= *have)
        return 0;
    if (aligned)
        ctools_aligned_free(*block);
    else
        free(*block);
    *have = 0;
    *block = count > SIZE_MAX / size ? NULL
             : aligned               ? ctools_cacheline_alloc(count * size)
                                     : malloc(count * size);
    if (!*block)
        return 920;
    *have = count;
    return 0;
}

/* ---- first pass ---------------------------------------------------------- */

typedef struct
{
    const cs_plan *plan;
    cs_space *space;
    int row1, row2;     /* one-based */
    int from, to;       /* columns of this turn */
    size_t chunk_rows;
    int nchunks, team;
    int error; /* set by any worker */
    int bad_row, bad_rc; /* the first row with a weight not allowed: 402 when
                            it is negative, 401 for a fraction with fweights */
} cs_run;

static CTOOLS_INLINE void cs_flag(int *flag, int value)
{
#pragma omp atomic write
    *flag = value;
}

/* The rows of [row, row + count) in the sample, in w->rows, and their
 * weights. Returns how many, or -1 after an error. */
static int cs_select(cs_run *r, cs_worker *w, int row, int count, double *weights)
{
    const cs_plan *p = r->plan;
    int *rows = w->rows, n = count, rc = 0;
    for (int i = 0; i < n; i++)
        rows[i] = row + i;
    if (p->filter >= 0)
    {
        ce_rows context = {rows, n, SF_nobs(), NULL, NULL, NULL, NULL};
        ce_arena_rewind(&w->scratch);
        if ((rc = ce_eval_tile(&p->parser, p->need, &context, &w->scratch)))
        {
            cs_flag(&r->error, rc);
            return -1;
        }
        const double *keep = ce_slot(&w->scratch, p->filter);
        int k = 0;
        for (int i = 0; i < n; i++)
        {
            rows[k] = row + i;
            k += keep[i] != 0;
        }
        n = k;
    }
    if (p->marker)
    {
        int k = 0;
        for (int i = 0; i < n; i++)
        {
            double keep;
            rc |= IO_VDATA_FN(p->marker, rows[i], &keep);
            rows[k] = rows[i];
            k += keep != 0;
        }
        n = k;
    }
    if (p->weight)
    {
        const double miss = SV_missval;
        int k = 0, bad = 0;
        for (int i = 0; i < n; i++)
        {
            double v;
            rc |= IO_VDATA_FN(p->weight, rows[i], &v);
            bad |= v < 0 || (v < miss && v != floor(v));
            rows[k] = rows[i];
            weights[k] = v;
            k += v < miss && v != 0;
        }
        for (int i = 0; bad && p->wtype != CS_IWEIGHT && i < k; i++)
        {
            const double v = weights[i];
            if (v < 0 || (v != floor(v) && p->wtype == CS_FWEIGHT))
            {
#pragma omp critical(csummarize_weights)
                if (!r->bad_rc || rows[i] < r->bad_row)
                {
                    r->bad_row = rows[i];
                    r->bad_rc = v < 0 ? 402 : 401;
                }
                break;
            }
        }
        n = k;
    }
    if (rc)
    {
        cs_flag(&r->error, rc);
        return -1;
    }
    return n;
}

/* A column that is not one variable alone: the product of its factors,
 * missing where one of them is. */
static void cs_product(const cs_plan *p, const cs_column *col, double *const *values, int n,
                       double *out)
{
    const double miss = SV_missval;
    for (int k = 0; k < col->count; k++)
    {
        const cs_factor *f = &p->factors[col->first + k];
        const double *x = values[f->source], level = f->level;
        if (f->indicator && !k)
            for (int i = 0; i < n; i++)
                out[i] = x[i] < miss ? (double)(x[i] == level) : miss;
        else if (f->indicator)
            for (int i = 0; i < n; i++)
                out[i] = x[i] < miss && out[i] < miss ? out[i] * (double)(x[i] == level) : miss;
        else if (!k)
            memcpy(out, x, (size_t)n * sizeof(*out));
        else
            for (int i = 0; i < n; i++)
            {
                double v = out[i] * x[i];
                out[i] = x[i] < miss && out[i] < miss && fabs(v) < miss ? v : miss;
            }
    }
}

static void cs_read_chunk(cs_run *r, cs_worker *w, int chunk)
{
    const cs_plan *p = r->plan;
    cs_space *s = r->space;
    const double miss = SV_missval;
    const size_t base = (size_t)chunk * r->chunk_rows;
    const int start = r->row1 + (int)base;
    const int stop = (size_t)(r->row2 - start) < r->chunk_rows ? r->row2
                                                               : start + (int)r->chunk_rows - 1;
    const int keep = !p->meanonly, ncols = r->to - r->from;
    size_t used = 0;
    double **values = w->values;
    for (int j = 0; j < ncols; j++)
        cs_k_first_init(&w->first[j]);
    for (int64_t at = start; at <= stop; at += CS_TILE) /* (past INT_MAX at the end) */
    {
        const int row = (int)at, count = stop - row < CS_TILE ? stop - row + 1 : CS_TILE;
        double *weights = !p->weight ? NULL : keep ? s->keepw + base + used : w->weights;
        const int n = cs_select(r, w, row, count, weights);
        if (n < 0)
            break;
        if (!n)
            continue;
        int rc = 0;
        for (int k = p->final_only ? r->from : 0; k < p->nsources; k++)
        {
            const cs_source *source = &p->sources[k];
            const int j = source->direct - r->from;
            double *to = w->tiles + (size_t)k * CS_TILE;
            if (source->direct >= r->from && source->direct < r->to)
                to = keep ? s->keep + (size_t)j * s->stride + base + used
                          : w->tiles + (size_t)(p->nsources + j) * CS_TILE;
            else if (r->from > 0 || r->to < p->ncols)
            {
                /* another turn's column: read only if this turn needs it */
                int needed = 0;
                for (int c = r->from; c < r->to && !needed; c++)
                    for (int f = 0; f < p->cols[c].count && !needed; f++)
                        needed = p->factors[p->cols[c].first + f].source == k;
                if (!needed)
                    continue;
            }
            values[k] = to;
            if (source->node >= 0)
            {
                const double *from = ce_slot(&w->scratch, source->node);
                for (int i = 0; i < n; i++)
                    to[i] = from[w->rows[i] - row];
            }
            else
                for (int i = 0; i < n; i++)
                    rc |= IO_VDATA_FN(source->var, w->rows[i], &to[i]);
        }
        if (rc)
        {
            cs_flag(&r->error, rc);
            break;
        }
        for (int j = 0; j < ncols; j++)
        {
            const cs_column *col = &p->cols[r->from + j];
            if (!col->count)
                continue;
            double *x = keep ? s->keep + (size_t)j * s->stride + base + used
                             : w->tiles + (size_t)(p->nsources + j) * CS_TILE;
            const cs_factor *f = &p->factors[col->first];
            if (col->count > 1 || f->indicator || p->sources[f->source].direct != r->from + j)
                cs_product(p, col, values, n, x);
            cs_k_first(x, weights, (size_t)n, miss, &w->first[j]);
        }
        used += (size_t)n;
    }
    s->kept[chunk] = (int)used;
    for (int j = 0; j < ncols; j++)
    {
        const cs_first *a = &w->first[j];
        cs_part *part = &s->part[(size_t)chunk * ncols + j];
        part->sum = cs_k_fold((dd_real){0.0, 0.0}, a->s, a->c);
        part->weight = cs_k_fold((dd_real){0.0, 0.0}, a->ws, a->wc);
        part->n = a->n;
        part->min = HUGE_VAL;
        part->max = -HUGE_VAL;
        for (int l = 0; l < CS_LANES; l++)
        {
            part->min = a->mn[l] < part->min ? a->mn[l] : part->min;
            part->max = a->mx[l] > part->max ? a->mx[l] : part->max;
        }
    }
}

static int cs_thread(void)
{
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

/* ---- second pass --------------------------------------------------------- */

/* A result Stata can hold */
static double cs_number(double v)
{
    return fabs(v) < SV_missval ? v : SV_missval;
}

static dd_real cs_dd_add(dd_real t, dd_real v)
{
    return dd_add_d(dd_add_d(t, v.hi), v.lo);
}

static void cs_square_chunk(cs_run *r, int chunk, const double *results)
{
    const cs_plan *p = r->plan;
    cs_space *s = r->space;
    const size_t base = (size_t)chunk * r->chunk_rows;
    const int ncols = r->to - r->from;
    for (int j = 0; j < ncols; j++)
    {
        const double *res = results + (size_t)j * p->fields;
        cs_second a = {{0}, {0}, 0.0, 0.0};
        if (res[CS_R_N] > 0)
            cs_k_square(s->keep + (size_t)j * s->stride + base, p->weight ? s->keepw + base : NULL,
                        (size_t)s->kept[chunk], SV_missval, res[CS_R_MEAN], &a);
        s->square[(size_t)chunk * ncols + j] = cs_k_fold((dd_real){0.0, 0.0}, a.s, a.c);
    }
}

/* Var and sd. With iweights r(Var) is missing for one value and can be
 * negative, whose sd is missing. n is the number of values (their total
 * weight with detail and fweights). */
static void cs_variance(const cs_plan *p, double square, double n, double *res)
{
    const double W = res[CS_R_SUMW], miss = SV_missval;
    double v = miss;
    if (p->detail || p->wtype == CS_AWEIGHT)
    {
        if (n > 1)
            v = square / W * (n / (n - 1));
    }
    else if (W != 1 && (n > 1 || p->wtype != CS_IWEIGHT))
        v = square / (W - 1);
    if (!(res[CS_R_MEAN] < miss))
        v = miss;
    res[CS_R_VAR] = v = cs_number(v);
    res[CS_R_SD] = v >= 0 && v < miss ? sqrt(v) : miss;
}

/* All sums of squares, cubes and fourth powers of one column, by one worker:
 * the last two are ordinary sums in the order of the data. */
static void cs_moments(cs_run *r, int j, double *res)
{
    const cs_plan *p = r->plan;
    const cs_space *s = r->space;
    const double miss = SV_missval, W = res[CS_R_SUMW];
    cs_second a = {{0}, {0}, 0.0, 0.0};
    dd_real total = {0.0, 0.0};
    if (!(res[CS_R_MEAN] < miss))
    {
        cs_variance(p, 0.0, 0.0, res);
        return;
    }
    for (int c = 0; c < r->nchunks; c++)
    {
        const size_t base = (size_t)c * r->chunk_rows;
        if (ctools_cancel_requested())
            return;
        memset(a.s, 0, sizeof(a.s));
        memset(a.c, 0, sizeof(a.c));
        cs_k_moments(s->keep + (size_t)j * s->stride + base, p->weight ? s->keepw + base : NULL,
                     (size_t)s->kept[c], miss, res[CS_R_MEAN], &a);
        total = cs_k_fold(total, a.s, a.c);
    }
    cs_variance(p, total.hi, res[CS_R_N], res);
    double m2 = total.hi / W;
    if (m2 > 0)
    {
        res[CS_R_SKEWNESS] = cs_number(a.m3 / W / sqrt(m2 * m2 * m2));
        res[CS_R_KURTOSIS] = cs_number(a.m4 / W / (m2 * m2));
    }
}

static void cs_order_store(const cs_order_result *o, double *res)
{
    memcpy(res + CS_R_P1, o->pct, sizeof(o->pct));
    memcpy(res + CS_R_LOW, o->low, sizeof(o->low));
    memcpy(res + CS_R_HIGH, o->high, sizeof(o->high));
}

static int cs_detail(cs_run *r, const int64_t *values, double *results, int nested)
{
    const cs_plan *p = r->plan;
    const cs_space *s = r->space;
    const int ncols = r->to - r->from;
    cs_order_result *order = malloc((size_t)ncols * sizeof(*order));
    int error = 0;
    if (!order)
        return 920;
#define CS_VIEW(j)                                                                                 \
    {                                                                                              \
        s->keep + (size_t)(j) * s->stride, p->weight ? s->keepw : NULL, r->chunk_rows, s->kept,    \
            r->nchunks, values[j], results[(size_t)(j) * p->fields + CS_R_SUMW]                    \
    }
    if (nested)
    {
        for (int j = 0; j < ncols && !error; j++)
            if (values[j])
            {
                const cs_view view = CS_VIEW(j);
                cs_moments(r, j, results + (size_t)j * p->fields);
                error = cs_order_serial(&view, &order[j]);
            }
    }
    else
    {
        /* long serial tasks first */
#pragma omp parallel num_threads(r->team)
#pragma omp single
        {
            for (int j = 0; j < ncols; j++)
                if (values[j])
                {
#pragma omp task firstprivate(j)
                    cs_moments(r, j, results + (size_t)j * p->fields);
                }
            for (int j = 0; j < ncols; j++)
            {
                if (!values[j])
                    continue;
                const cs_view view = CS_VIEW(j);
                if (values[j] >= CS_ORDER_PARALLEL)
                    cs_order_spawn(&view, &order[j], r->team, &error);
                else
                {
#pragma omp task firstprivate(view, j) shared(error)
                    {
                        int rc = cs_order_serial(&view, &order[j]);
                        if (rc)
                            cs_flag(&error, rc);
                    }
                }
            }
        }
    }
#undef CS_VIEW
    for (int j = 0; j < ncols && !error; j++)
        if (values[j])
            cs_order_store(&order[j], results + (size_t)j * p->fields);
    free(order);
    return error;
}

/* ---- a run over rows row1 .. row2 ---------------------------------------- */

static int cs_team(double cells)
{
    int team = ctools_get_openmp_threads();
    double useful = cells / CS_MIN_CELLS;
    if (team > useful)
        team = (int)useful;
    return team < 1 ? 1 : team > CTOOLS_MAX_THREADS ? CTOOLS_MAX_THREADS : team;
}

/* Fills results, fields values for every column. nested: called by a worker
 * of a parallel region, so it runs alone. */
static ST_retcode cs_summarize(const cs_plan *p, cs_space *s, int row1, int row2, int nested,
                               double *results, cs_times *times)
{
    const double miss = SV_missval;
    const size_t rows = row2 >= row1 ? (size_t)(row2 - row1) + 1 : 0;
    const int reads = p->nsources + (p->weight > 0) + (p->marker > 0) + (p->filter >= 0);
    int turn = p->ncols;
    ST_retcode rc = 0;
    for (size_t k = 0; k < (size_t)p->ncols * p->fields; k++)
        results[k] = miss;
    for (int j = 0; j < p->ncols; j++)
    {
        double *res = results + (size_t)j * p->fields;
        res[CS_R_N] = res[CS_R_SUMW] = res[CS_R_SUM] = 0;
    }
    if (!rows || (!p->nsources && !p->weight))
        return 0;
    if (!p->meanonly && rows > CS_KEEP_BYTES / sizeof(double) / (size_t)turn)
    {
        turn = (int)(CS_KEEP_BYTES / sizeof(double) / rows);
        turn = turn < 1 ? 1 : turn;
    }
    cs_run r = {p, s, row1, row2, 0, 0, 0, 0, 1, 0, 0, 0};
    r.team = nested ? 1 : cs_team((double)rows * reads);
    if (r.team > s->nworkers)
        r.team = s->nworkers;
    size_t chunk = CS_CHUNK_CELLS / (size_t)(reads + 1);
    size_t most = CS_PART_BYTES / sizeof(cs_part) / (size_t)turn;
    most = most > CS_MAX_CHUNKS ? CS_MAX_CHUNKS : most < CS_MIN_CHUNKS ? CS_MIN_CHUNKS : most;
    chunk = chunk < rows / most ? rows / most : chunk;
    r.chunk_rows = (chunk / CS_TILE + 1) * CS_TILE;
    r.nchunks = (int)((rows + r.chunk_rows - 1) / r.chunk_rows);
    /* Narrow the buffers only once the original chunk sizes are fixed. */
    if (p->final_only)
        turn = 1;
    int64_t *values = malloc((size_t)turn * sizeof(*values));
    /* columns a few cache lines out of step, so that a tile's rows of many
     * columns do not compete for the same cache sets */
    s->stride = (size_t)r.nchunks * r.chunk_rows + 72;
    if (!values ||
        cs_reserve((void **)&s->kept, &s->kept_size, (size_t)r.nchunks, sizeof(*s->kept), 0) ||
        cs_reserve((void **)&s->part, &s->part_size, (size_t)r.nchunks * turn, sizeof(*s->part), 0) ||
        (!p->meanonly &&
         cs_reserve((void **)&s->keep, &s->keep_size, s->stride * turn, sizeof(double), 1)) ||
        (!p->meanonly && p->weight &&
         cs_reserve((void **)&s->keepw, &s->keepw_size, s->stride, sizeof(double), 1)) ||
        (!p->meanonly && !p->detail &&
         cs_reserve((void **)&s->square, &s->square_size, (size_t)r.nchunks * turn,
                    sizeof(*s->square), 0)))
        rc = 920;
    for (r.from = p->final_only ? p->ncols - 1 : 0; r.from < p->ncols && !rc; r.from = r.to)
    {
        double *out = results + (size_t)r.from * p->fields;
        double t0 = times ? ctools_timer_seconds() : 0;
        r.to = r.from + turn < p->ncols ? r.from + turn : p->ncols;
        const int ncols = r.to - r.from;
#pragma omp parallel for schedule(dynamic, 1) num_threads(r.team) if (r.team > 1)
        for (int c = 0; c < r.nchunks; c++)
        {
            s->kept[c] = 0;
            if (!ctools_cancel_requested())
                cs_read_chunk(&r, &s->workers[nested ? 0 : cs_thread()], c);
        }
        rc = ctools_cancel_requested() ? 1
             : r.error                 ? r.error
                                       : r.bad_rc;
        if (rc)
            break;
        for (int j = 0; j < ncols; j++)
        {
            dd_real sum = {0.0, 0.0}, weight = {0.0, 0.0};
            double least = HUGE_VAL, greatest = -HUGE_VAL;
            int64_t n = 0;
            for (int c = 0; c < r.nchunks; c++)
            {
                const cs_part *part = &s->part[(size_t)c * ncols + j];
                sum = cs_dd_add(sum, part->sum);
                if (p->weight)
                    weight = cs_dd_add(weight, part->weight);
                least = part->min < least ? part->min : least;
                greatest = part->max > greatest ? part->max : greatest;
                n += part->n;
            }
            values[j] = n;
            if (!n)
                continue;
            double *res = out + (size_t)j * p->fields;
            const double W = p->weight ? weight.hi : (double)n;
            res[CS_R_N] = p->wtype == CS_FWEIGHT ? W : (double)n;
            res[CS_R_SUMW] = W;
            res[CS_R_SUM] = cs_number(sum.hi);
            res[CS_R_MEAN] = W != 0 ? cs_number(sum.hi / W) : miss;
            res[CS_R_MIN] = least;
            res[CS_R_MAX] = greatest;
        }
        double t1 = times ? ctools_timer_seconds() : 0;
        if (p->detail)
            rc = cs_detail(&r, values, out, nested);
        else if (!p->meanonly)
        {
            const int team = nested ? 1 : cs_team((double)rows * ncols / 4);
            (void)team; /* unused without OpenMP */
#pragma omp parallel for schedule(dynamic, 1) num_threads(team) if (team > 1)
            for (int c = 0; c < r.nchunks; c++)
                if (!ctools_cancel_requested())
                    cs_square_chunk(&r, c, out);
            for (int j = 0; j < ncols; j++)
            {
                dd_real total = {0.0, 0.0};
                for (int c = 0; c < r.nchunks; c++)
                    total = cs_dd_add(total, s->square[(size_t)c * ncols + j]);
                if (values[j])
                    cs_variance(p, total.hi, (double)values[j], out + (size_t)j * p->fields);
            }
        }
        if (!rc && ctools_cancel_requested())
            rc = 1;
        if (times)
        {
            times->read += t1 - t0;
            times->moments += ctools_timer_seconds() - t1;
        }
    }
    free(values);
    return rc;
}

/* ---- by-groups ----------------------------------------------------------- */

static ST_retcode cs_summarize_groups(const cs_plan *p, double *results, cs_times *times)
{
    const size_t width = (size_t)p->ncols * p->fields;
    const int team = cs_team((double)SF_nobs() * (p->nsources + 1));
    /* groups a worker takes at a time: several of many small ones */
    const int share = p->ngroups / (team * 32) < 1 ? 1 : p->ngroups / (team * 32);
    ST_retcode rc = 0;
    int error = 0, largest = 0;
    double t0 = ctools_timer_seconds();
    for (int g = 0; g < p->ngroups; g++)
    {
        int size = p->gfirst[g + 1] - p->gfirst[g];
        largest = size > largest ? size : largest;
    }
    (void)share; /* unused without OpenMP */
    if (largest <= CS_GROUP_ROWS || p->ngroups > 1)
    {
#pragma omp parallel num_threads(team) if (team > 1)
        {
            cs_space own;
            int bad = cs_space_init(p, &own, 1);
            if (bad)
                cs_flag(&error, bad);
#pragma omp for schedule(dynamic, share)
            for (int g = 0; g < p->ngroups; g++)
            {
                const int size = p->gfirst[g + 1] - p->gfirst[g];
                if (bad || size > CS_GROUP_ROWS || ctools_cancel_requested())
                    continue;
                bad = cs_summarize(p, &own, p->gfirst[g] + 1, p->gfirst[g + 1], 1,
                                   results + (size_t)g * width, NULL);
                if (bad)
                    cs_flag(&error, bad);
            }
            cs_space_free(&own, 0);
        }
        rc = error;
    }
    if (!rc && ctools_cancel_requested())
        rc = 1;
    if (times)
        times->read += ctools_timer_seconds() - t0;
    if (!rc && largest > CS_GROUP_ROWS)
    {
        cs_space all;
        rc = cs_space_init(p, &all, cs_team((double)largest * (p->nsources + 1)));
        for (int g = 0; g < p->ngroups && !rc; g++)
            if (p->gfirst[g + 1] - p->gfirst[g] > CS_GROUP_ROWS)
                rc = cs_summarize(p, &all, p->gfirst[g] + 1, p->gfirst[g + 1], 0,
                                  results + (size_t)g * width, times);
        cs_space_free(&all, 1);
    }
    return rc;
}

/* ---- results ------------------------------------------------------------- */

static ST_retcode cs_save_count(const char *name, size_t value)
{
    char text[32];
    snprintf(text, sizeof(text), "%zu", value);
    return SF_macro_save((char *)name, text);
}

static ST_retcode cs_save_seconds(const char *name, double value)
{
    char text[40];
    snprintf(text, sizeof(text), "%.9f", value);
    return SF_macro_save((char *)name, text);
}

/* Rows of the matrix named in __cs_matrix from results from .. from+rows-1
 * (from 0) */
static ST_retcode cs_fill(const double *results, int fields, size_t from, int rows)
{
    char name[64];
    ST_retcode rc = cs_local("___cs_matrix", name, sizeof(name));
    if (!rc && (SF_row(name) < rows || SF_col(name) < fields))
        rc = 503;
    for (int i = 0; i < rows && !rc; i++)
        for (int f = 0; f < fields && !rc; f++)
            rc = SF_mat_store(name, i + 1, f + 1, results[(from + (size_t)i) * fields + f]);
    return rc;
}

static ST_retcode cs_run_command(const char *args)
{
    cs_plan *p = NULL;
    cs_times times = {0, 0, 0};
    double *results = NULL, t0 = ctools_timer_seconds();
    size_t count = 0;
    int rows = 0;
    ST_retcode rc = SF_macro_save("___cs_done", "");
    if (!rc && (ctools_parse_int_option(args, "rows", &rows) != CTOOLS_PARSE_OK || rows < 1))
        rc = 198;
    if (!rc)
        rc = cs_plan_build(args, rows, &p);
    if (rc == -1) /* a condition for Stata to evaluate */
    {
        cs_plan_free(p);
        return 0;
    }
    if (!rc && p->nby)
    {
        double t = ctools_timer_seconds();
        rc = ctools_bygroups(p->by, p->nby, SF_nobs(), cs_team((double)SF_nobs() * p->nby),
                             &p->gfirst, &p->ngroups);
        times.groups = ctools_timer_seconds() - t;
    }
    if (!rc)
    {
        count = (size_t)(p->nby ? p->ngroups : 1) * p->ncols;
        if (count > SIZE_MAX / sizeof(double) / p->fields ||
            !(results = malloc((count ? count : 1) * p->fields * sizeof(double))))
            rc = 920;
    }
    if (!rc && p->nby)
        rc = cs_summarize_groups(p, results, p->verbose ? &times : NULL);
    else if (!rc)
    {
        cs_space space;
        rc = cs_space_init(p, &space,
                           cs_team((double)SF_nobs() * (p->nsources + 1 + (p->weight > 0) +
                                                        (p->marker > 0) + (p->filter >= 0))));
        if (!rc)
            rc = cs_summarize(p, &space, p->in1, p->in2, 0, results, p->verbose ? &times : NULL);
        cs_space_free(&space, 1);
    }
    if (rc == 402)
        SF_error("negative weights encountered\n");
    else if (rc == 401)
        SF_error("may not use noninteger frequency weights\n");
    else if (rc == 920)
        ctools_error_alloc("csummarize");
    if (!rc)
        rc = cs_save_count("___cs_results", count);
    if (!rc && p->nby)
        rc = cs_save_count("___cs_groups", (size_t)p->ngroups);
    if (!rc && count)
    {
        if (rows == 1)
            rc = cs_fill(results, p->fields, count - 1, 1);
        else
            rc = cs_fill(results, p->fields, 0, count < (size_t)rows ? (int)count : rows);
    }
    if (!rc && rows > 1 && count > (size_t)rows)
    {
        cs_saved.results = results;
        cs_saved.count = count;
        cs_saved.fields = p->fields;
        results = NULL;
    }
    free(results);
    if (!rc && p->verbose)
    {
        double all = ctools_timer_seconds() - t0;
        rc = cs_save_seconds("___cs_t_groups", times.groups);
        rc = rc ? rc : cs_save_seconds("___cs_t_read", times.read);
        rc = rc ? rc : cs_save_seconds("___cs_t_moments", times.moments);
        rc = rc ? rc : cs_save_seconds("___cs_t_other",
                                       all - times.groups - times.read - times.moments);
        rc = rc ? rc : cs_save_seconds("___cs_t_total", all);
        rc = rc ? rc : cs_save_count("___cs_threads", (size_t)ctools_get_max_threads());
        rc = rc ? rc : cs_save_count("___cs_openmp", CTOOLS_OPENMP_ENABLED);
    }
    cs_plan_free(p);
    return rc ? rc : SF_macro_save("___cs_done", "1");
}

ST_retcode csummarize_main(const char *args)
{
    if (!strncmp(args, "run", 3) && (args[3] == ' ' || !args[3]))
        return cs_run_command(args + 3);
    if (!strncmp(args, "fetch ", 6))
    {
        int from = 0, rows = 0;
        if (ctools_parse_int_option(args + 6, "from", &from) != CTOOLS_PARSE_OK ||
            ctools_parse_int_option(args + 6, "rows", &rows) != CTOOLS_PARSE_OK || from < 1 ||
            rows < 1 || !cs_saved.results || (size_t)from + rows - 1 > cs_saved.count)
            return 198;
        return cs_fill(cs_saved.results, cs_saved.fields, (size_t)from - 1, rows);
    }
    if (!strcmp(args, "clear"))
    {
        csummarize_cleanup_state();
        return 0;
    }
    return 198;
}
