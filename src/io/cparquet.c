/* cimport parquet: plugin entry points.
 *
 *   cparquet schema         footer: rows, columns, names and type names
 *   cparquet describe       the same; then every page is decoded, and an
 *                           unreadable file reports -1 rows, as Stata's
 *                           describe does
 *   cparquet start          starts what scan does on threads that keep
 *                           running after the call returns, while Stata
 *                           copies the data in memory for undo; reports
 *                           nothing (scan does)
 *   cparquet scan           decodes the selected columns over the row range
 *                           (in parallel), or waits for the decode start
 *                           began, and reports each one's Stata storage
 *                           type, format and dictionary size
 *   cparquet load           stores numeric and str# columns into the
 *                           variables named on the plugin call (all of a
 *                           dataset whose observations set obs just made)
 *   cparquet blobfile j     writes column j's values, length-prefixed, for
 *                           Mata to store (strL and text holding NUL bytes)
 *   cparquet dictfile j     writes column j's dictionary entries, for its
 *                           value labels
 *   cparquet clear          frees the scanned columns
 *   cparquet write ...      cexport parquet (parquet_export.c)
 *
 * Inputs and results are globals: CTOOLS_PQ_file (absolute path),
 * CTOOLS_PQ_cols (0-based field indices), CTOOLS_PQ_first and CTOOLS_PQ_last
 * (1-based rows); the ado file drops them all when it is done. */
#include "cparquet.h"
#include "parquet_internal.h"
#include "ctools_cancel.h"
#include "ctools_config.h"
#include "ctools_file.h"
#include "ctools_release.h"
#include "ctools_threads.h"
#include <math.h>
#include <stdatomic.h>
#include <stdlib.h>
#include <string.h>

typedef enum
{
    ST_BYTE,
    ST_INT,
    ST_LONG,
    ST_FLOAT,
    ST_DOUBLE,
    ST_HEX,
    ST_STR,
    ST_STRL,
    ST_EMPTY /* a dictionary column without entries: str1, all empty */
} pq_storage;

typedef struct
{
    pq_file file;
    int open;
    pq_values *cols;
    pq_storage *storage;
    struct column_text *text;
    int ncols;
} pq_scan_state;

static pq_scan_state state;

/* Rows r0..r0+n-1 of a text column: row r0+i is the bytes off[i]..off[i+1] */
typedef struct
{
    size_t r0, n;
    const uint64_t *off;
    const uint8_t *bytes;
} text_run;

/* A text column's rows in runs: one, or, for a column decoded in parts, one
 * per part, whose bytes stay where the part decoded them */
typedef struct column_text
{
    int n; /* runs */
    text_run *run;
    pq_values *part; /* the parts the runs point into, or NULL */
    int nparts;
} column_text;

static void free_state(pq_scan_state *s)
{
    for (int j = 0; s->text && j < s->ncols; j++)
    {
        column_text *t = &s->text[j];
        for (int k = 0; k < t->nparts; k++)
        {
            free(t->part[k].off);
            free(t->part[k].bytes);
        }
        free(t->part);
        free(t->run);
    }
    free(s->text);
    for (int j = 0; s->cols && j < s->ncols; j++)
        pq_values_free(&s->cols[j]);
    free(s->cols);
    free(s->storage);
    if (s->open)
        pq_close(&s->file);
    memset(s, 0, sizeof(*s));
}

static void drop_started(void);

void cparquet_cleanup(void)
{
    drop_started();
    free_state(&state);
}

static void release_state(void *held)
{
    free_state(held);
    free(held);
}

/* cparquet clear, a load's last call: the decoded columns are freed on the
 * release helper while Stata goes on. The file is closed first: the caller
 * may erase or replace it as soon as this returns. */
static void release_scan(void)
{
    drop_started();
    if (state.open && state.file.fp)
    {
        fclose(state.file.fp);
        state.file.fp = NULL;
    }
    pq_scan_state *held = malloc(sizeof(*held));
    if (!held)
    {
        cparquet_cleanup();
        return;
    }
    *held = state;
    memset(&state, 0, sizeof(state));
    ctools_release_later_call(release_state, held);
}

static int local_text(const char *name, char *out, int cap)
{
    out[0] = 0;
    return SF_macro_use((char *)name, out, cap - 1);
}

static int save_local(const char *name, const char *value)
{
    return SF_macro_save((char *)name, (char *)value);
}

static int save_number(const char *name, long long v)
{
    char s[32];
    snprintf(s, sizeof(s), "%lld", v);
    return save_local(name, s);
}

static int report(int rc, const char *err)
{
    if (err && *err)
    {
        char line[1100];
        snprintf(line, sizeof(line), "%s\n", err);
        SF_error(line);
    }
    return rc;
}

static int open_file(pq_file *f, char *err, size_t cap)
{
    char path[4096];
    if (local_text("CTOOLS_PQ_file", path, sizeof(path)) || !*path)
        return 198;
    return pq_open(f, path, err, cap);
}

static int is_supported(pq_arrow a)
{
    return a != PA_NULL && a != PA_STRUCT && a != PA_LIST && a != PA_MAP && a != PA_INVALID &&
           a != PA_DURATION;
}

static int describe(int check)
{
    pq_file f;
    char err[1024] = "";
    int rc = open_file(&f, err, sizeof(err));
    if (rc)
    {
        pq_close(&f);
        return rc == 603 ? 603 : report(rc, err);
    }
    /* Stata's describe reads the data; data it cannot read show as -1 rows */
    long long rows = f.num_rows;
    for (int i = 0; check && i < f.nfields && rows >= 0; i++)
    {
        const pq_field *fd = &f.fields[i];
        pq_values v;
        int bad;
        if (fd->leaf >= 0 && is_supported(fd->arrow))
        {
            bad = pq_read_column(&f, fd, 0, -1, 2, &v, err, sizeof(err));
            pq_values_free(&v);
        }
        else
            bad = pq_check_field(&f, fd, err, sizeof(err));
        if (bad == 909)
        {
            pq_close(&f);
            return 909;
        }
        if (bad)
            rows = -1;
    }
    rc = save_number("CTOOLS_PQ_N", rows);
    rc = rc ? rc : save_number("CTOOLS_PQ_k", f.nfields);
    char name[64];
    for (int i = 0; i < f.nfields && !rc; i++)
    {
        snprintf(name, sizeof(name), "CTOOLS_PQ_name_%d", i + 1);
        rc = save_local(name, f.fields[i].name);
        snprintf(name, sizeof(name), "CTOOLS_PQ_type_%d", i + 1);
        rc = rc ? rc : save_local(name, pq_type_name(f.fields[i].arrow));
    }
    pq_close(&f);
    return rc;
}

/* The storage type import parquet gives a column, from the values in range
 * (numbers) or in the whole column (text lengths). */
static pq_storage storage_of(const pq_values *v, int *width)
{
    const double maxfloat = 1.70141173319264430e+38;
    *width = 0;
    switch (v->field->arrow)
    {
    case PA_BOOL:
        return ST_BYTE;
    case PA_INT8:
    case PA_UINT8:
        return v->any && v->maxv > 100 ? ST_INT : ST_BYTE;
    case PA_INT16:
    case PA_UINT16:
        return v->any && v->maxv > 32740 ? ST_LONG : ST_INT;
    case PA_INT32:
    case PA_UINT32:
        return v->any && v->maxv > 2147483620.0 ? ST_DOUBLE : ST_LONG;
    case PA_INT64:
    case PA_UINT64:
        if (v->wide)
        {
            *width = 16;
            return ST_HEX;
        }
        return ST_LONG;
    case PA_HALF:
    case PA_FLOAT:
        return v->any && v->maxv > maxfloat ? ST_DOUBLE : ST_FLOAT;
    case PA_DATE32:
        return ST_LONG;
    case PA_DOUBLE:
    case PA_TIME32:
    case PA_TIME64:
    case PA_TIMESTAMP:
        return ST_DOUBLE;
    case PA_DECIMAL128:
    case PA_DECIMAL256:
        /* Sign, decimal point, and the leading zero of DECIMAL(p,p). */
        *width = v->field->precision + 2 + (v->field->scale >= v->field->precision);
        return *width > 2045 ? ST_STRL : ST_STR;
    case PA_DICT:
        /* Codes into the column's dictionary, labeled with its entries */
        if (!v->dn)
        {
            *width = 1;
            return ST_EMPTY;
        }
        return v->dn <= 100 ? ST_BYTE : v->dn <= 32740 ? ST_INT : ST_LONG;
    case PA_UTF8:
    case PA_LARGE_UTF8:
        *width = v->max_len ? (int)(v->max_len > 2046 ? 2046 : v->max_len) : 1;
        return v->max_len > 2045 ? ST_STRL : ST_STR;
    default:
        return ST_STRL;
    }
}

/* One unit of decoding: row groups [g0, g1) of a column, rows first..last,
 * into the column itself or into a part of it (rows base.. of the column) */
typedef struct
{
    pq_file *file;
    const pq_field *field;
    int g0, g1;
    int64_t first, last;
    pq_values *out;
    int column;
    size_t base;
    pq_values part;
    int rc;
    char err[512];
} pq_task;

static void *decode_task(void *arg)
{
    pq_task *t = arg;
    if (!t->rc)
        t->rc = pq_read_groups(t->file, t->field, t->g0, t->g1, t->first, t->last, 1, t->out, t->err,
                               sizeof(t->err));
    return NULL;
}

/* The expected cost of decoding row groups [g0, g1) of a column: the bytes
 * of its chunks and its rows, text the dearest of both */
static double groups_cost(const pq_file *f, const pq_field *fd, int g0, int g1)
{
    const int text = fd->arrow == PA_UTF8 || fd->arrow == PA_LARGE_UTF8;
    double cost = 0;
    for (int g = g0; g < g1; g++)
        cost += (double)f->groups[g].chunks[fd->leaf].total_compressed +
                (text ? 16.0 : 2.0) * (double)f->groups[g].num_rows;
    return cost;
}

static double task_cost(const pq_task *t)
{
    return groups_cost(t->file, t->field, t->g0, t->g1);
}

/* Parts per column: one, unless there are several row groups and either the
 * columns are few against the threads (at most a quarter as many) or the
 * column is text, the costliest to decode, or it costs more than half of
 * share (each thread's share of all the columns: such a column, decoded
 * whole, would leave the other threads waiting at the end); then the
 * column's groups are shared out in runs of about equal rows. A dictionary
 * column is read whole (its entries are numbered in the order of every row
 * group). */
static int parts_for(const pq_file *f, const pq_field *fd, int ncols, double share)
{
    size_t threads = (size_t)ctools_get_max_threads(), parts = 1;
    if (f->ngroups < 2 || fd->arrow == PA_DICT || ncols < 1)
        return 1;
    if ((size_t)ncols * 4 <= threads)
        parts = (2 * threads + (size_t)ncols - 1) / (size_t)ncols;
    else if (fd->arrow == PA_UTF8 || fd->arrow == PA_LARGE_UTF8)
        parts = threads / 2;
    else if (share > 0)
    {
        double halves = 2 * groups_cost(f, fd, 0, f->ngroups) / share;
        parts = halves < (double)threads ? (size_t)ceil(halves) : threads;
    }
    if (parts < 1)
        parts = 1;
    return parts < (size_t)f->ngroups ? (int)parts : f->ngroups;
}

typedef struct
{
    pq_task *task;
    double cost;
} pq_queued;

static int costlier(const void *a, const void *b)
{
    const pq_queued *x = a, *y = b;
    if (x->cost != y->cost)
        return x->cost > y->cost ? -1 : 1;
    return x->task < y->task ? -1 : x->task > y->task;
}

static void *decode_queued(void *arg)
{
    return decode_task(((pq_queued *)arg)->task);
}

/* Runs the tasks on the pool, the costliest first: a long one started last
 * would leave the other threads waiting for it. A task's reader buffers go
 * on to the next task. */
static void run_tasks(pq_task *tasks, int ntasks, ctools_persistent_pool *pool)
{
    pq_buffers_keep();
    pq_queued *queue = pool ? malloc((size_t)ntasks * sizeof(*queue)) : NULL;
    if (queue)
    {
        for (int t = 0; t < ntasks; t++)
            queue[t] = (pq_queued){&tasks[t], task_cost(&tasks[t])};
        qsort(queue, (size_t)ntasks, sizeof(*queue), costlier);
    }
    if (queue && !ctools_persistent_pool_submit_batch(pool, decode_queued, queue, (size_t)ntasks,
                                                      sizeof(*queue)))
        ctools_persistent_pool_wait(pool);
    else
        for (int t = 0; t < ntasks; t++)
            decode_task(&tasks[t]);
    free(queue);
    pq_buffers_release();
}

/* The parts' row groups: part k is groups [cut[k], cut[k+1]) */
static void group_runs(const pq_file *f, int parts, int *cut)
{
    int64_t total = f->num_rows, seen = 0;
    int k = 1;
    cut[0] = 0;
    for (int g = 0; g < f->ngroups && k < parts; g++)
    {
        seen += f->groups[g].num_rows;
        /* Close part k-1 at the group boundary nearest its share of the rows,
           leaving at least a group for each part still to come */
        const int64_t next = g + 1 < f->ngroups ? f->groups[g + 1].num_rows : 0;
        if (((double)seen + (double)next / 2 >= (double)total * k / parts ||
             f->ngroups - (g + 1) <= parts - k) &&
            f->ngroups - (g + 1) >= parts - k)
            cut[k++] = g + 1;
    }
    while (k < parts)
        cut[k++] = f->ngroups; /* fewer runs than parts: empty ones */
    cut[parts] = f->ngroups;
}

/* Sets up the tasks for columns [0, n): every column's arrays, and a task
 * per part. Returns the number of tasks, or -1 when memory runs out. */
static int plan_tasks(pq_file *f, const pq_field *const *fields, int n, int64_t first,
                      int64_t last, pq_values *cols, pq_task **out)
{
    int total = 0, *parts = calloc(n ? (size_t)n : 1, sizeof(int));
    if (!parts)
        return -1;
    double share = 0;
    for (int j = 0; j < n; j++)
        share += groups_cost(f, fields[j], 0, f->ngroups);
    share /= (double)ctools_get_max_threads();
    for (int j = 0; j < n; j++)
        total += parts[j] = parts_for(f, fields[j], n, share);
    pq_task *tasks = calloc(total ? (size_t)total : 1, sizeof(pq_task));
    int *cut = malloc(((size_t)f->ngroups + 2) * sizeof(int));
    if (!tasks || !cut)
    {
        free(parts);
        free(tasks);
        free(cut);
        return -1;
    }
    int t = 0;
    for (int j = 0; j < n; j++)
    {
        int rc = pq_alloc_column(fields[j], first, last, &cols[j]);
        if (parts[j] == 1)
        {
            tasks[t++] = (pq_task){f, fields[j], 0, f->ngroups, first, last, &cols[j], j, 0, {0}, rc, ""};
            continue;
        }
        group_runs(f, parts[j], cut);
        int64_t row = 0;
        int g = 0;
        for (int k = 0; k < parts[j]; k++)
        {
            int64_t r0 = row;
            for (; g < cut[k + 1]; g++)
                row += f->groups[g].num_rows;
            /* The part's rows of the range, and where they sit in the column */
            int64_t lo = first > r0 ? first : r0, hi = last < row - 1 ? last : row - 1;
            size_t n_rows = hi >= lo ? (size_t)(hi - lo + 1) : 0;
            size_t base = lo > first ? (size_t)(lo - first) : 0;
            if (base > cols[j].n)
                base = cols[j].n;
            pq_task *task = &tasks[t++];
            *task = (pq_task){f, fields[j], cut[k], cut[k + 1], lo, hi, NULL, j, base, {0}, rc, ""};
            if (!task->rc)
                task->rc = pq_part_view(&cols[j], base, n_rows, &task->part);
            task->out = &task->part;
        }
    }
    free(parts);
    free(cut);
    *out = tasks;
    return t;
}

/* The runs of a column's text: its own arrays, or those of its k decoded
 * parts (tasks, in row order), whose bytes the runs take over */
static int text_runs(const pq_values *column, pq_task *tasks, int k, column_text *out)
{
    if (!column->off)
        return 0;
    out->run = calloc(tasks ? (size_t)k : 1, sizeof(text_run));
    out->part = tasks ? calloc((size_t)k, sizeof(pq_values)) : NULL;
    if (!out->run || (tasks && !out->part))
        return 909;
    if (!tasks)
    {
        out->run[0] = (text_run){0, column->n, column->off, column->bytes};
        out->n = 1;
        return 0;
    }
    for (int u = 0; u < k; u++)
    {
        out->part[u] = tasks[u].part;
        tasks[u].part.off = NULL;
        tasks[u].part.bytes = NULL;
        if (out->part[u].n)
            out->run[out->n++] = (text_run){tasks[u].base, out->part[u].n, out->part[u].off,
                                            out->part[u].bytes};
    }
    out->nparts = k;
    return 0;
}

/* The run holding row i, from run r on */
static inline int run_of(const column_text *t, size_t i, int r)
{
    while (i >= t->run[r].r0 + t->run[r].n)
        r++;
    return r;
}

/* What scan sets up before it decodes: the file, the columns' arrays and
 * one task per column or part. rc is 0, or the failure scan reports
 * (open_failed: from opening the file, reported as scan reports it). */
typedef struct
{
    pq_task *tasks;
    int ntasks;
    int rc, open_failed;
    char err[1024];
} pq_plan;

static void plan_scan(pq_plan *pl)
{
    char text[64];
    memset(pl, 0, sizeof(*pl));
    int rc = open_file(&state.file, pl->err, sizeof(pl->err));
    if (rc)
    {
        pq_close(&state.file);
        pl->rc = rc;
        pl->open_failed = 1;
        return;
    }
    state.open = 1;
    long long first, last;
    if (local_text("CTOOLS_PQ_first", text, sizeof(text)) || sscanf(text, "%lld", &first) != 1 ||
        local_text("CTOOLS_PQ_last", text, sizeof(text)) || sscanf(text, "%lld", &last) != 1)
    {
        pl->rc = 198;
        return;
    }
    /* Reject the requested SPI row count before allocating or decoding columns. */
    if (first < 1 || last < first || last > state.file.num_rows)
    {
        pl->rc = 198;
        return;
    }
    if ((uint64_t)last - (uint64_t)first + 1 > INT32_MAX)
    {
        pl->rc = 920;
        return;
    }
    size_t cap = (size_t)state.file.nfields * 12 + 64;
    char *list = malloc(cap);
    if (!list)
    {
        pl->rc = 909;
        return;
    }
    if (local_text("CTOOLS_PQ_cols", list, (int)(cap > 0x7fffffff ? 0x7fffffff : cap)))
    {
        free(list);
        pl->rc = 198;
        return;
    }
    int n = 0;
    for (char *p = list; *p;)
    {
        while (*p == ' ')
            p++;
        if (!*p)
            break;
        n++;
        while (*p && *p != ' ')
            p++;
    }
    state.cols = calloc(n ? (size_t)n : 1, sizeof(pq_values));
    state.storage = calloc(n ? (size_t)n : 1, sizeof(pq_storage));
    state.text = calloc(n ? (size_t)n : 1, sizeof(column_text));
    const pq_field **fields = calloc(n ? (size_t)n : 1, sizeof(*fields));
    if (!state.cols || !state.storage || !state.text || !fields)
    {
        free(list);
        free(fields);
        pl->rc = 909;
        return;
    }
    char *p = list;
    for (int j = 0; j < n && !rc; j++)
    {
        int index = (int)strtol(p, &p, 10);
        if (index < 0 || index >= state.file.nfields ||
            state.file.fields[index].leaf < 0 || !is_supported(state.file.fields[index].arrow))
            rc = 198;
        else
            fields[j] = &state.file.fields[index];
    }
    free(list);
    if (rc)
    {
        free(fields);
        pl->rc = rc;
        return;
    }
    state.ncols = n;
    pl->ntasks = plan_tasks(&state.file, fields, n, first - 1, last - 1, state.cols, &pl->tasks);
    free(fields);
    if (pl->ntasks < 0)
    {
        pl->ntasks = 0;
        pl->tasks = NULL;
        pl->rc = 909;
    }
}

/* Frees a plan's tasks and the text of parts no column took over */
static void free_tasks(pq_task *tasks, int ntasks)
{
    for (int t = 0; tasks && t < ntasks; t++)
        if (tasks[t].out == &tasks[t].part)
        {
            free(tasks[t].part.off);
            free(tasks[t].part.bytes);
        }
    free(tasks);
}

/* A decode that cparquet start began: it runs on a thread of its own, with
 * a pool of its own (the shared pool ends with each plugin call), while
 * Stata copies the data for undo; scan joins it */
static struct
{
    int active, thread;
    pthread_t id;
    size_t threads;
    pq_plan plan;
} started;

static void *decode_thread(void *arg)
{
    (void)arg;
    ctools_persistent_pool pool;
    if (started.threads > 1 && started.plan.ntasks > 1 &&
        !ctools_persistent_pool_init(&pool, started.threads))
    {
        run_tasks(started.plan.tasks, started.plan.ntasks, &pool);
        ctools_persistent_pool_destroy(&pool);
    }
    else
        run_tasks(started.plan.tasks, started.plan.ntasks, NULL);
    return NULL;
}

/* Waits for a started decode and frees its tasks; the columns stay in state */
static void drop_started(void)
{
    if (!started.active)
        return;
    if (started.thread)
        pthread_join(started.id, NULL);
    free_tasks(started.plan.tasks, started.plan.ntasks);
    memset(&started, 0, sizeof(started));
}

/* cparquet start: plans the scan and decodes on a thread of its own; it
 * reports nothing, scan does */
static int start(void)
{
    cparquet_cleanup();
    started.active = 1;
    plan_scan(&started.plan);
    if (started.plan.rc || !started.plan.ntasks)
        return 0;
    started.threads = (size_t)ctools_get_max_threads();
    pthread_attr_t attr;
    if (!ctools_worker_attr_init(&attr))
    {
        if (!pthread_create(&started.id, &attr, decode_thread, NULL))
            started.thread = 1;
        pthread_attr_destroy(&attr);
    }
    return 0;
}

static int scan(void)
{
    pq_plan pl;
    if (started.active)
    {
        if (started.thread)
            pthread_join(started.id, NULL);
        else if (!started.plan.rc)
            run_tasks(started.plan.tasks, started.plan.ntasks,
                      started.plan.ntasks > 1 ? ctools_get_global_pool() : NULL);
        pl = started.plan;
        memset(&started, 0, sizeof(started));
    }
    else
    {
        cparquet_cleanup();
        plan_scan(&pl);
        /* Columns, and runs of a column's row groups, decode independently,
           each with its own file handle */
        if (!pl.rc)
            run_tasks(pl.tasks, pl.ntasks, pl.ntasks > 1 ? ctools_get_global_pool() : NULL);
    }
    if (pl.rc)
    {
        free_tasks(pl.tasks, pl.ntasks);
        if (pl.open_failed)
            return pl.rc == 603 ? 603 : report(pl.rc, pl.err);
        if (pl.rc == 909)
            cparquet_cleanup();
        return pl.rc;
    }
    int rc = 0, n = state.ncols;
    char err[1024] = "";
    pq_task *tasks = pl.tasks;
    int ntasks = pl.ntasks;
    /* The first failing column, in order, reports (and within it the first
       failing run of row groups); a column's parts are then summed up into it */
    for (int t = 0; t < ntasks;)
    {
        int t1 = t;
        while (t1 < ntasks && tasks[t1].column == tasks[t].column)
            t1++;
        for (int u = t; u < t1; u++)
            if (tasks[u].rc && !rc)
            {
                rc = tasks[u].rc;
                snprintf(err, sizeof(err), "%s", tasks[u].err);
            }
        if (!rc)
        {
            const int split = tasks[t].out == &tasks[t].part;
            for (int u = t; split && u < t1; u++)
                pq_part_merge(&state.cols[tasks[t].column], &tasks[u].part);
            rc = text_runs(&state.cols[tasks[t].column], split ? &tasks[t] : NULL, t1 - t,
                           &state.text[tasks[t].column]);
        }
        t = t1;
    }
    /* Parts of columns that failed */
    free_tasks(tasks, ntasks);
    for (int j = 0; j < n && !rc; j++)
    {
        const pq_field *fd = state.cols[j].field;
        int width;
        pq_storage st = storage_of(&state.cols[j], &width);
        state.storage[j] = st;
        static const char *names[] = {"byte", "int", "long", "float", "double"};
        char type[32], key[64];
        if (st <= ST_DOUBLE)
            snprintf(type, sizeof(type), "%s", names[st]);
        else if (st == ST_STRL)
            snprintf(type, sizeof(type), "strL");
        else if (st == ST_EMPTY)
            snprintf(type, sizeof(type), "str1");
        else
            snprintf(type, sizeof(type), "str%d", width);
        snprintf(key, sizeof(key), "CTOOLS_PQ_vtype_%d", j + 1);
        rc = save_local(key, type);
        /* A labeled dictionary column is displayed as wide as its longest
           entry (in bytes, at most 2045), when that exceeds the default */
        char fmt[32] = "";
        if (fd->arrow == PA_DATE32)
            snprintf(fmt, sizeof(fmt), "%%td");
        else if (fd->arrow == PA_TIMESTAMP)
            snprintf(fmt, sizeof(fmt), "%%tc");
        else if (fd->arrow == PA_DICT && st != ST_EMPTY)
        {
            size_t w = state.cols[j].dmax_len > 2045 ? 2045 : state.cols[j].dmax_len;
            if (w > (st == ST_LONG ? 12u : 8u))
                snprintf(fmt, sizeof(fmt), "%%%zu.0g", w);
        }
        snprintf(key, sizeof(key), "CTOOLS_PQ_fmt_%d", j + 1);
        rc = rc ? rc : save_local(key, fmt);
        snprintf(key, sizeof(key), "CTOOLS_PQ_dict_%d", j + 1);
        rc = rc ? rc : save_number(key, fd->arrow == PA_DICT && st != ST_EMPTY ? (long long)state.cols[j].dn : 0);
        /* strL and text with NUL bytes go through Mata, which stores bytes */
        snprintf(key, sizeof(key), "CTOOLS_PQ_blob_%d", j + 1);
        rc = rc ? rc : save_number(key, st == ST_STRL || (st == ST_STR && state.cols[j].has_nul));
    }
    if (rc)
    {
        cparquet_cleanup();
        return rc == 691 || rc == 3900 ? report(rc, err) : rc;
    }
    return 0;
}

static double stored(pq_storage st, double x)
{
    if (!isfinite(x))
        return SV_missval;
    switch (st)
    {
    case ST_BYTE:
        return x >= -127 && x <= 100 ? x : SV_missval;
    case ST_INT:
        return x >= -32767 && x <= 32740 ? x : SV_missval;
    case ST_LONG:
        return x >= -2147483647.0 && x <= 2147483620.0 ? x : SV_missval;
    case ST_FLOAT:
        return fabs(x) <= 1.70141173319264430e+38 ? x : SV_missval;
    default:
        return x;
    }
}

/* Whether load() stores column j through the SPI (strL and text with NUL
 * bytes go through Mata; a column without dictionary entries is created
 * empty) */
static int spi_column(int j)
{
    pq_storage st = state.storage[j];
    return st != ST_STRL && st != ST_EMPTY && !(st == ST_STR && state.cols[j].has_nul);
}

/* Numeric stores go through Stata's checked callback. The unchecked one
 * (SF_vstore without SD_SAFEMODE) indexes the dataset's variables, not the
 * plugin call's varlist, so it is right only while the two coincide; see
 * ctools_transport_internal.h. */
#define PQ_VSTORE(i, j, v) ((_stata_)->safestore((i), (j), (v)))

/* Stores rows [i0, i1) of column j; buf holds the longest str# value (its
 * column's max_len, at most 2045 bytes, plus the NUL). The observations are
 * new (set obs), so they hold missing and empty already: those rows are
 * skipped. */
static int store_rows(int j, size_t i0, size_t i1, char *buf)
{
    const pq_values *v = &state.cols[j];
    const pq_storage st = state.storage[j];
    const int var = j + 1;
    int rc = 0;
    /* read only where a row is missing: untouched pages stay unmapped */
    const uint8_t *nulls = v->any_null ? v->nulls : NULL;
    if (st == ST_HEX)
    {
        for (size_t i = i0; i < i1 && !rc; i++)
        {
            char hex[24];
            if (nulls && nulls[i])
                continue;
            snprintf(hex, sizeof(hex), "%llx", (unsigned long long)v->i64[i]);
            rc = SF_sstore(var, (int)i + 1, hex);
        }
    }
    else if (st == ST_STR)
    {
        /* a missing value is empty, as Stata stores it */
        const column_text *t = &state.text[j];
        int r = 0;
        for (size_t i = i0; i < i1 && !rc;)
        {
            r = run_of(t, i, r);
            const text_run *u = &t->run[r];
            const size_t end = u->r0 + u->n < i1 ? u->r0 + u->n : i1;
            for (; i < end && !rc; i++)
            {
                const size_t a = i - u->r0;
                size_t len = (size_t)(u->off[a + 1] - u->off[a]);
                if (!len)
                    continue;
                memcpy(buf, u->bytes + u->off[a], len);
                buf[len] = 0;
                rc = SF_sstore(var, (int)i + 1, buf);
            }
        }
    }
    else
    {
        /* A missing float or double is NaN, which stored() makes missing;
           a missing integer is marked in nulls */
#define PQ_STORE_LOOP(T, ADD)                                                                      \
    {                                                                                              \
        const T *x = (const T *)v->raw;                                                            \
        for (size_t i = i0; i < i1 && !rc; i++)                                                    \
        {                                                                                          \
            if (nulls && nulls[i])                                                                 \
                continue;                                                                          \
            const double y = stored(st, (double)x[i] ADD);                                         \
            if (y != miss)                                                                         \
                rc = PQ_VSTORE(var, (int)i + 1, y);                                                \
        }                                                                                          \
    }
        const double miss = SV_missval;
        switch (v->hold)
        {
        case PQ_HOLD_F64:
            PQ_STORE_LOOP(double, )
            break;
        case PQ_HOLD_F32:
            PQ_STORE_LOOP(float, )
            break;
        case PQ_HOLD_I8:
            PQ_STORE_LOOP(int8_t, )
            break;
        case PQ_HOLD_U8:
            PQ_STORE_LOOP(uint8_t, )
            break;
        case PQ_HOLD_I16:
            PQ_STORE_LOOP(int16_t, )
            break;
        case PQ_HOLD_U16:
            PQ_STORE_LOOP(uint16_t, )
            break;
        case PQ_HOLD_I32:
            /* dates count days from 1970 in the file and from 1960 in Stata */
            if (v->field->arrow == PA_DATE32)
                PQ_STORE_LOOP(int32_t, +3653.0)
            else
                PQ_STORE_LOOP(int32_t, )
            break;
        case PQ_HOLD_U32:
            PQ_STORE_LOOP(uint32_t, )
            break;
        case PQ_HOLD_I64:
            PQ_STORE_LOOP(int64_t, )
            break;
        default:
            rc = 198;
            break;
        }
#undef PQ_STORE_LOOP
    }
    return rc;
}

/* Rows per unit of the parallel store. A unit stores its rows of every
 * column in turn, so the rows' records in Stata's observation-major data
 * stay in cache while each column is written. With benchmarks/profiles.do
 * (import_pq, 200k rows), 1024 vs 8192 rows reduced the store from 3.0 to
 * 2.6 ms on arm64. At 1M both took about 12 ms. */
#define PQ_STORE_ROWS 1024

static int load(void)
{
    if (!state.cols || SF_nvars() != state.ncols)
        return 198;
    size_t nobs = state.ncols ? state.cols[0].n : 0;
    if ((size_t)SF_nobs() < nobs)
        return 198;
    size_t width = 1;
    for (int j = 0; j < state.ncols; j++)
    {
        if (!spi_column(j))
            continue;
        if ((state.storage[j] >= ST_HEX) != !!SF_var_is_string(j + 1))
            return 109;
        if (state.cols[j].n != nobs)
            return 198;
        if (state.storage[j] == ST_STR && state.cols[j].max_len + 1 > width)
            width = state.cols[j].max_len + 1;
    }
    size_t units = (nobs + PQ_STORE_ROWS - 1) / PQ_STORE_ROWS;
    atomic_int failed = 0;
    ctools_cancel_team team = {0};
#pragma omp parallel if (units > 1)
    {
        char *buf = malloc(width);
        if (!buf)
            atomic_store(&failed, 909);
#pragma omp for schedule(dynamic, 1) nowait
        for (size_t u = 0; u < units; u++)
        {
            if (atomic_load(&failed) || ctools_cancel_requested())
                continue;
            size_t i0 = u * PQ_STORE_ROWS, i1 = i0 + PQ_STORE_ROWS < nobs ? i0 + PQ_STORE_ROWS : nobs;
            for (int j = 0; j < state.ncols; j++)
            {
                if (!spi_column(j))
                    continue;
                int rc = store_rows(j, i0, i1, buf);
                if (rc)
                {
                    int none = 0;
                    atomic_compare_exchange_strong(&failed, &none, rc);
                    break;
                }
            }
        }
        free(buf);
        ctools_cancel_wait(&team);
    }
    if (ctools_cancel_requested())
        return 1;
    return atomic_load(&failed);
}

/* A dictionary column's entries, length-prefixed, for its value labels */
static int dictfile(const pq_values *v)
{
    char path[4096];
    if (local_text("CTOOLS_PQ_blobpath", path, sizeof(path)) || !*path)
        return 198;
    FILE *out = ctools_fopen(path, "wb");
    if (!out)
        return 603;
    setvbuf(out, NULL, _IOFBF, (size_t)1 << 20);
    int rc = 0;
    for (size_t e = 0; e < v->dn && !rc; e++)
    {
        uint64_t len = v->doff[e + 1] - v->doff[e];
        uint8_t head[4] = {(uint8_t)len, (uint8_t)(len >> 8), (uint8_t)(len >> 16),
                           (uint8_t)(len >> 24)};
        if (len > UINT32_MAX || fwrite(head, 1, 4, out) != 4 ||
            (len && fwrite(v->dbytes + v->doff[e], 1, (size_t)len, out) != len))
            rc = 693;
    }
    if (fclose(out) && !rc)
        rc = 693;
    return rc;
}

static int blobfile(int j, int dict)
{
    if (!state.cols || j < 1 || j > state.ncols)
        return 198;
    pq_values *v = &state.cols[j - 1];
    if (dict)
        return dictfile(v);
    char path[4096];
    if (local_text("CTOOLS_PQ_blobpath", path, sizeof(path)) || !*path)
        return 198;
    FILE *out = ctools_fopen(path, "wb");
    if (!out)
        return 603;
    /* Long values in few large writes, not a 4-byte prefix and a value per call
       through the runtime's small default buffer */
    setvbuf(out, NULL, _IOFBF, (size_t)4 << 20);
    int rc = 0, r = 0;
    const column_text *t = &state.text[j - 1];
    for (size_t i = 0; i < v->n && !rc; i++)
    {
        r = run_of(t, i, r);
        const text_run *u = &t->run[r];
        const size_t a = i - u->r0;
        uint64_t len = u->off[a + 1] - u->off[a];
        if (len > UINT32_MAX)
        {
            rc = 109;
            break;
        }
        uint8_t head[4] = {(uint8_t)len, (uint8_t)(len >> 8), (uint8_t)(len >> 16),
                           (uint8_t)(len >> 24)};
        if (fwrite(head, 1, 4, out) != 4 || (len && fwrite(u->bytes + u->off[a], 1, (size_t)len, out) != len))
            rc = 693;
    }
    if (fclose(out) && !rc)
        rc = 693;
    return rc;
}

ST_retcode cparquet_main(const char *args)
{
    char op[32] = "";
    int j = 0;
    if (!args || sscanf(args, "%31s %d", op, &j) < 1)
        return 198;
    if (!strcmp(op, "describe"))
        return describe(1);
    if (!strcmp(op, "schema"))
        return describe(0);
    if (!strcmp(op, "start"))
        return start();
    if (!strcmp(op, "scan"))
        return scan();
    if (!strcmp(op, "load"))
        return load();
    if (!strcmp(op, "blobfile") || !strcmp(op, "dictfile"))
        return blobfile(j, op[0] == 'd');
    if (!strcmp(op, "clear"))
    {
        release_scan();
        return 0;
    }
    if (!strcmp(op, "write"))
        return cparquet_write(args + strlen("write"));
    return 198;
}
