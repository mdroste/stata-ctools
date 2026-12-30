/*
 * csql_impl.c - run an SQL script in DuckDB from Stata.
 *
 * The session: the first call loads the DuckDB library, opens an in-memory
 * database and registers the table functions that read the data in memory
 * (__csql_stata, views `stata`, `stata_n` and `data`) and .dta files. The
 * database stays open between calls, with its tables, views, settings and
 * attached databases, until csql, close. Each call sets its threads and
 * memory limit, attaches database() for the call, runs every statement of
 * the script, and sends the rows of the last one to their destination. The
 * Stata thread runs DuckDB's tasks itself between polls for Break and
 * serves strL reads (csql_internal.h).
 */
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifdef _WIN32
#include <windows.h>
#else
#include <dirent.h>
#include <sched.h>
#include <sys/stat.h>
#endif

#include "stplugin.h"
#include "csql/csql_impl.h"
#include "csql/csql_internal.h"
#include "csql/csql_scan.h"
#include "ctools_config.h"
#include "ctools_runtime.h"
#include "ctools_cancel.h"
#include "ctools_parse.h"
#include "ctools_file.h"
#include "formats/ctools_output.h"

/* ------------------------------------------------------------ helpers */

/* A local macro of any length (NULL on failure). */
static char *csql_local(const char *name)
{
    char macro[160];
    snprintf(macro, sizeof(macro), "_%s", name);
    for (size_t cap = (size_t)1 << 12; cap <= ((size_t)1 << 24); cap *= 8) {
        char *buf = calloc(cap, 1);
        if (!buf) return NULL;
        if (SF_macro_use(macro, buf, (int)cap) != 0) buf[0] = 0;
        if (strlen(buf) < cap - 1) return buf;
        free(buf);
    }
    return NULL;
}

/* Print text line by line (SF_error and SF_display take one line a call). */
static void csql_print(int error, const char *prefix, const char *text)
{
    const char *p = text;
    int first = 1;
    while (p && *p) {
        const char *nl = strchr(p, '\n');
        size_t n = nl ? (size_t)(nl - p) : strlen(p);
        while (n && (p[n - 1] == '\r' || p[n - 1] == ' ')) n--;
        if (n || !first) {
            size_t cap = n + (prefix ? strlen(prefix) : 0) + 4;
            char *line = malloc(cap);
            if (!line) return;
            snprintf(line, cap, "%s%.*s\n", first && prefix ? prefix : "", (int)n, p);
            /* SF_error shows SMCL as typed; braces in DuckDB's messages are literal */
            if (error) SF_error(line);
            else SF_display(line);
            free(line);
        }
        first = 0;
        p = nl ? nl + 1 : NULL;
    }
}

static int csql_fail(const char *text, int rc)
{
    csql_print(1, "csql: ", text);
    return rc;
}

/* A text file (NULL, with the reason in msg, on failure). */
static char *read_text(const char *path, char *msg, size_t cap)
{
    FILE *f = ctools_fopen(path, "rb");
    if (!f) {
        snprintf(msg, cap, "could not open %s", path);
        return NULL;
    }
    ctools_fseek(f, 0, SEEK_END);
    long long n = (long long)ctools_ftell(f);
    ctools_fseek(f, 0, SEEK_SET);
    char *buf = n >= 0 ? malloc((size_t)n + 1) : NULL;
    if (!buf || fread(buf, 1, (size_t)n, f) != (size_t)n) {
        fclose(f);
        snprintf(msg, cap, n >= 0 && !buf ? "out of memory" : "could not read %s", path);
        free(buf);
        return NULL;
    }
    fclose(f);
    buf[n] = '\0';
    /* a UTF-8 byte order mark */
    if (n >= 3 && (unsigned char)buf[0] == 0xEF && (unsigned char)buf[1] == 0xBB &&
        (unsigned char)buf[2] == 0xBF)
        memmove(buf, buf + 3, (size_t)n - 2);
    return buf;
}

/* The return code for read_text's msg */
static int read_text_rc(const char *msg)
{
    return strcmp(msg, "out of memory") ? 601 : 920;
}

static void csql_yield(void)
{
#ifdef _WIN32
    SwitchToThread();
#else
    sched_yield();
#endif
}

/* A DuckDB worker finishing a task does not signal wake. Start with a
 * short timeout, backing off to 1 ms when all workers remain busy. */
static void csql_wait(csql_ctx *ctx, int step)
{
    struct timespec ts;
    clock_gettime(CLOCK_REALTIME, &ts);
    ts.tv_nsec += step < 5 ? 1000000 >> (5 - step) : 1000000;
    if (ts.tv_nsec >= 1000000000) {
        ts.tv_sec++;
        ts.tv_nsec -= 1000000000;
    }
    pthread_mutex_lock(&ctx->lock);
    if (!ctx->pending) pthread_cond_timedwait(&ctx->wake, &ctx->lock, &ts);
    pthread_mutex_unlock(&ctx->lock);
}

int csql_break_requested(const csql_ctx *ctx)
{
    if (ctools_cancel_requested()) return 1;
    return ctx->test_break_at > 0 && ctools_timer_seconds() >= ctx->test_break_at;
}

/* The test deadline of this call: global CTOOLS_csql_test_break, in
 * milliseconds from now (tests/stata/commands/csql/break_handling.do) */
static void csql_test_break_begin(csql_ctx *ctx)
{
    char buf[64] = "";
    ctx->test_break_at = 0;
    if (SF_macro_use("CTOOLS_csql_test_break", buf, (int)sizeof(buf)) != 0 || !buf[0]) return;
    char *end = NULL;
    double ms = strtod(buf, &end);
    if (end != buf && ms > 0) ctx->test_break_at = ctools_timer_seconds() + ms / 1000.0;
}

/* Called at every poll after a Break: DuckDB clears the interrupt when a
 * statement starts, so one can be lost. */
static void csql_cancel(csql_ctx *ctx)
{
    atomic_store(&ctx->cancelled, 1);
    DK(interrupt)(ctx->con);
    pthread_mutex_lock(&ctx->lock);
    pthread_cond_broadcast(&ctx->served);
    pthread_mutex_unlock(&ctx->lock);
}

/* Poll for Break before a statement: 1, with ctx->error set, when it was
 * pressed. */
static int csql_stopped(csql_ctx *ctx)
{
    if (ctx->no_cancel) return 0;
    if (csql_break_requested(ctx)) csql_cancel(ctx);
    if (!atomic_load(&ctx->cancelled)) return 0;
    snprintf(ctx->error, sizeof(ctx->error), "--Break--");
    return 1;
}

/* The end of a call's set-up statements, which run with no_cancel: each is
 * short, and one stopped halfway would leave the session's settings or views
 * undone. A Break pressed meanwhile takes effect here. */
static int csql_setup_done(csql_ctx *ctx)
{
    ctx->no_cancel = 0;
    return csql_stopped(ctx) ? csql_fail(ctx->error, 1) : 0;
}

/* The return code of an error DuckDB reports: 920 when it passes on that
 * csql's table functions ran out of memory (DuckDB's own such errors, as with
 * a low memory(), read otherwise) */
static int sql_error_rc(csql_ctx *ctx)
{
    int rc = atomic_load(&ctx->source_rc);
    return rc ? rc : strstr(ctx->error, " Error: out of memory") ? 920 : 198;
}

/*
 * Execute a prepared statement: the Stata thread runs DuckDB's tasks one at
 * a time, serving strL requests and polling Break between them. Returns 0
 * with *res set, 1 on Break, or sql_error_rc with the error in ctx->error.
 */
static int csql_execute(csql_ctx *ctx, duckdb_prepared_statement stmt, int streaming, duckdb_result *res)
{
    duckdb_pending_result pending = NULL;
    memset(res, 0, sizeof(*res));
    if (csql_stopped(ctx)) return 1;
    duckdb_state st = streaming && DK(pending_prepared_streaming) ? DK(pending_prepared_streaming)(stmt, &pending)
                                                                  : DK(pending_prepared)(stmt, &pending);
    if (st != DuckDBSuccess) {
        const char *e = pending ? DK(pending_error)(pending) : NULL;
        snprintf(ctx->error, sizeof(ctx->error), "%s", e && *e ? e : "could not run the statement");
        if (pending) DK(destroy_pending)(&pending);
        return sql_error_rc(ctx);
    }
    enum { YIELDS = 256 };
    int idle = 0;
    double start = ctools_timer_seconds(), next_report = start + 5.0, shown = -1;
    for (;;) {
        duckdb_pending_state ps = DK(pending_execute_task)(pending);
        /* a long statement: its progress every 5 seconds */
        if (ctx->progress && !ctx->no_cancel && DK(query_progress)) {
            double now = ctools_timer_seconds();
            if (now >= next_report) {
                /* DuckDB's estimate when it has one; else the time so far,
                 * every 15 seconds */
                duckdb_query_progress_type q = DK(query_progress)(ctx->con);
                char text[96];
                text[0] = '\0';
                if (q.percentage >= 0 && q.percentage != shown) {
                    snprintf(text, sizeof(text), "{txt}(csql: %.0f%% done after %.0f seconds)\n", q.percentage,
                             now - start);
                    shown = q.percentage;
                } else if (q.percentage < 0 && now - start >= 14.5) {
                    snprintf(text, sizeof(text), "{txt}(csql: running for %.0f seconds)\n", now - start);
                }
                if (text[0]) SF_display(text);
                next_report = now + (q.percentage >= 0 ? 5.0 : 15.0);
            }
        }
        if (ps == DUCKDB_PENDING_RESULT_READY) break;
        if (ps == DUCKDB_PENDING_ERROR) {
            const char *e = DK(pending_error)(pending);
            snprintf(ctx->error, sizeof(ctx->error), "%s", e && *e ? e : "the statement failed");
            DK(destroy_pending)(&pending);
            return atomic_load(&ctx->cancelled) ? 1 : sql_error_rc(ctx);
        }
        csql_service_once(ctx);
        if (!ctx->no_cancel && csql_break_requested(ctx)) csql_cancel(ctx);
        if (ps == DUCKDB_PENDING_NO_TASKS_AVAILABLE) {
            if (idle < YIELDS + 5) idle++;
            if (idle < YIELDS) csql_yield();
            else csql_wait(ctx, idle - YIELDS);
        } else {
            idle = 0;
        }
    }
    /* No poll here: DuckDB commits a statement as its result becomes ready,
     * so a Break pressed now is too late, and r(1) would come with a changed
     * table. Stopped before, the statement ends in an error above. */
    if (!ctx->no_cancel && atomic_load(&ctx->cancelled)) {
        DK(destroy_pending)(&pending);
        return 1;
    }
    st = DK(execute_pending)(pending, res);
    DK(destroy_pending)(&pending);
    if (st != DuckDBSuccess) {
        const char *e = DK(result_error)(res);
        snprintf(ctx->error, sizeof(ctx->error), "%s", e && *e ? e : "the statement failed");
        DK(destroy_result)(res);
        return atomic_load(&ctx->cancelled) ? 1 : sql_error_rc(ctx);
    }
    return 0;
}

static int prepare_setup(csql_ctx *ctx, const char *sql, duckdb_prepared_statement *stmt)
{
    if (DK(prepare)(ctx->con, sql, stmt) != DuckDBSuccess) {
        const char *e = *stmt ? DK(prepare_error)(*stmt) : NULL;
        snprintf(ctx->error, sizeof(ctx->error), "%s", e && *e ? e : "could not prepare a statement");
        DK(destroy_prepare)(stmt);
        return sql_error_rc(ctx) == 920 ? 920 : 198;
    }
    return 0;
}

/* Run one statement of setup SQL. On success the caller owns the result. */
static int setup_query(csql_ctx *ctx, const char *sql, duckdb_result *res)
{
    duckdb_prepared_statement stmt = NULL;
    int rc = prepare_setup(ctx, sql, &stmt);
    if (rc) return rc;
    rc = csql_execute(ctx, stmt, 0, res);
    DK(destroy_prepare)(&stmt);
    return rc;
}

static int csql_exec_sql(csql_ctx *ctx, const char *sql)
{
    duckdb_result res;
    int rc = setup_query(ctx, sql, &res);
    if (!rc) DK(destroy_result)(&res);
    return rc;
}

/* Cleanup SQL: run even after Break, errors ignored. */
static void csql_exec_quiet(csql_ctx *ctx, const char *sql)
{
    char keep[sizeof(ctx->error)];
    int no_cancel = ctx->no_cancel, cancelled = atomic_load(&ctx->cancelled);
    memcpy(keep, ctx->error, sizeof(keep));
    ctx->no_cancel = 1;
    atomic_store(&ctx->cancelled, 0);
    (void)csql_exec_sql(ctx, sql);
    ctx->no_cancel = no_cancel;
    atomic_store(&ctx->cancelled, cancelled);
    memcpy(ctx->error, keep, sizeof(keep));
}

/* The first value of the first row of sql (which must return VARCHAR) in
 * out: 0, -1 when there is no row or the value is NULL, else an error. */
static int scalar_text(csql_ctx *ctx, const char *sql, char *out, size_t cap)
{
    duckdb_result res;
    out[0] = '\0';
    int rc = setup_query(ctx, sql, &res);
    if (rc) return rc;
    rc = -1;
    duckdb_data_chunk chunk = DK(column_count)(&res) > 0 ? DK(fetch_chunk)(res) : NULL;
    if (chunk) {
        if (DK(data_chunk_get_size)(chunk) > 0) {
            duckdb_vector vec = DK(data_chunk_get_vector)(chunk, 0);
            const uint64_t *valid = DK(vector_get_validity)(vec);
            if (!valid || (valid[0] & 1)) {
                const duckdb_string_t *s = DK(vector_get_data)(vec);
                uint32_t n = s->value.inlined.length;
                const char *p = n <= 12 ? s->value.inlined.inlined : s->value.pointer.ptr;
                snprintf(out, cap, "%.*s", (int)n, p);
                rc = 0;
            }
        }
        DK(destroy_data_chunk)(&chunk);
    }
    DK(destroy_result)(&res);
    return rc;
}

static int has_suffix(const char *s, const char *suffix)
{
    size_t n = strlen(s), m = strlen(suffix);
    if (m > n) return 0;
    for (size_t i = 0; i < m; i++) {
        char a = s[n - m + i], b = suffix[i];
        if (a >= 'A' && a <= 'Z') a = (char)(a - 'A' + 'a');
        if (a != b) return 0;
    }
    return 1;
}

/* The reader for csql's using file, by extension. */
static int using_reader(csql_buf *b, const char *path)
{
    const char *fn = NULL;
    char base[4096];
    snprintf(base, sizeof(base), "%s", path);
    /* compressed text: judge by the name before .gz/.zst */
    size_t n = strlen(base);
    if (has_suffix(base, ".gz")) base[n - 3] = '\0';
    else if (has_suffix(base, ".zst")) base[n - 4] = '\0';
    if (has_suffix(base, ".parquet") || has_suffix(base, ".parq") || has_suffix(base, ".pq")) fn = "read_parquet";
    else if (has_suffix(base, ".csv") || has_suffix(base, ".tsv") || has_suffix(base, ".txt") ||
             has_suffix(base, ".tab") || has_suffix(base, ".dat"))
        fn = "read_csv";
    else if (has_suffix(base, ".json") || has_suffix(base, ".jsonl") || has_suffix(base, ".ndjson"))
        fn = "read_json";
    else if (has_suffix(base, ".dta")) fn = "read_dta";
    else if (has_suffix(base, ".xlsx")) fn = "read_xlsx";
    int rc = 0;
    if (fn) {
        rc = csql_buf_str(b, fn);
        rc = rc ? rc : csql_buf_str(b, "(");
        rc = rc ? rc : csql_buf_literal(b, path);
        rc = rc ? rc : csql_buf_str(b, ")");
    } else {
        rc = csql_buf_literal(b, path);
    }
    return rc;
}

static void reset_used(csql_ctx *ctx)
{
    for (csql_source *s = ctx->sources; s; s = s->next) s->used = 0, s->order = 0;
    ctx->nused = 0;
}

/* ------------------------------------------------------------ options */

typedef struct
{
    int verbose, labels, datetime, readonly;
    int rows, linesize, strl;
    int store;     /* 0, 1 generate, 2 replace */
    char copy[16]; /* parquet, csv, json: saving() through COPY; dta: with partition() */
    int explain;   /* EXPLAIN ANALYZE the last statement */
    int progress;  /* show the progress of long statements */
    int firstrow;  /* keep the first row (scalar(), local()) */
    int matrix;    /* the rows to a matrix file (__csql_out) */
    int64_t maxrows;
} run_opts;

static void parse_run_opts(const char *args, run_opts *o)
{
    int v;
    char store[16] = "";
    memset(o, 0, sizeof(*o));
    o->labels = 1;
    o->datetime = 1;
    o->rows = 20;
    o->linesize = 80;
    o->strl = 2045;
    o->verbose = ctools_parse_bool_option(args, "verbose");
    o->readonly = ctools_parse_bool_option(args, "readonly");
    if (ctools_parse_int_option(args, "labels", &v) == CTOOLS_PARSE_OK) o->labels = v != 0;
    if (ctools_parse_int_option(args, "datetime", &v) == CTOOLS_PARSE_OK) o->datetime = v != 0;
    if (ctools_parse_int_option(args, "rows", &v) == CTOOLS_PARSE_OK && v >= 0) o->rows = v;
    if (ctools_parse_int_option(args, "linesize", &v) == CTOOLS_PARSE_OK && v > 0) o->linesize = v;
    if (ctools_parse_int_option(args, "strl", &v) == CTOOLS_PARSE_OK && v >= 1 && v <= 2045) o->strl = v;
    ctools_parse_string_option(args, "copy", o->copy, sizeof(o->copy));
    ctools_parse_string_option(args, "store", store, sizeof(store));
    o->store = !strcmp(store, "generate") ? 1 : !strcmp(store, "replace") ? 2 : 0;
    o->explain = ctools_parse_bool_option(args, "explain");
    o->progress = !ctools_parse_bool_option(args, "noprogress");
    o->firstrow = ctools_parse_bool_option(args, "firstrow");
    o->matrix = ctools_parse_bool_option(args, "matrix");
    o->maxrows = 65534;
    if (ctools_parse_int_option(args, "maxrows", &v) == CTOOLS_PARSE_OK && v > 0) o->maxrows = v;
}

typedef struct
{
    char *lib, *sqlfile, *meta, *out, *usingf, *database, *memory, *tempdir, *tempdef;
    char *vlnames, *curframe, *frame, *vars, *args;
} run_locals;

static void free_locals(run_locals *l)
{
    free(l->lib), free(l->sqlfile), free(l->meta), free(l->out);
    free(l->usingf), free(l->database), free(l->memory), free(l->tempdir), free(l->tempdef);
    free(l->vlnames), free(l->curframe), free(l->frame), free(l->vars), free(l->args);
    memset(l, 0, sizeof(*l));
}

static int read_locals(run_locals *l)
{
    l->lib = csql_local("__csql_lib");
    l->sqlfile = csql_local("__csql_sqlfile");
    l->meta = csql_local("__csql_meta");
    l->out = csql_local("__csql_out");
    l->usingf = csql_local("__csql_using");
    l->database = csql_local("__csql_database");
    l->memory = csql_local("__csql_memory");
    l->tempdir = csql_local("__csql_tempdir");
    l->tempdef = csql_local("__csql_tempdef");
    l->vlnames = csql_local("__csql_vlnames");
    l->curframe = csql_local("__csql_curframe");
    l->frame = csql_local("__csql_frame");
    l->vars = csql_local("__csql_vars");
    l->args = csql_local("__csql_args");
    return l->lib && l->sqlfile && l->meta && l->out && l->usingf && l->database && l->memory && l->tempdir &&
           l->tempdef && l->vlnames && l->curframe && l->frame && l->vars && l->args;
}

/* ------------------------------------------------------------ session */

static const struct
{
    const char *name;
    const char *source;
    bool fixed_schema;
} aliases[] = {
    {"stata", "__csql_stata()", false},
    {"stata_n", "__csql_stata(obs := true)", false},
    {"stata_vars", "__csql_stata_vars()", true},
    {"stata_labels", "__csql_stata_labels()", true},
    {"stata_chars", "__csql_stata_chars()", true},
    {"data", "__csql_stata()", false}
};
enum { ALIAS_COUNT = sizeof(aliases) / sizeof(aliases[0]), DATA_ALIAS = ALIAS_COUNT - 1 };

/*
 * One in-memory DuckDB database for the Stata session. Its table functions
 * keep the address of g_ctx, which every call fills anew; between calls no
 * query runs, so nothing reads it.
 */
typedef struct
{
    int open;
    duckdb_database db;
    duckdb_connection con;
    int threads;           /* DuckDB's threads setting */
    char default_memory[64]; /* DuckDB prints the limit in rounded units */
    char lib[4096];        /* the library that opened it */
    char tempdir[4096];    /* its temp_directory */
    int tempdir_own;       /* csql's own folder (no tempdir()): close removes it */
    int frames_db;         /* the catalog frames is attached */
    csql_source *frames;   /* frames copied in for the next run */
    uint64_t alias_oid[ALIAS_COUNT]; /* only replace views this session created */
    csql_buf view_schema; /* projected names and types of the in-memory views */
    duckdb_prepared_statement catalog[2]; /* alias lookup, indexed by views_only */
} csql_session;

static csql_session sess;
static csql_ctx g_ctx;

static void ctx_begin(csql_ctx *ctx, int datetime, int verbose)
{
    memset(ctx, 0, sizeof(*ctx));
    ctx->main_thread = csql_thread_id();
    ctx->threads = ctools_get_max_threads();
    if (ctx->threads < 1) ctx->threads = 1;
    ctx->datetime = datetime;
    ctx->verbose = verbose;
    atomic_init(&ctx->cancelled, 0);
    atomic_init(&ctx->source_rc, 0);
    pthread_mutex_init(&ctx->lock, NULL);
    pthread_cond_init(&ctx->wake, NULL);
    pthread_cond_init(&ctx->served, NULL);
    ctx->service_ready = 1;
    ctx->db = sess.db;
    ctx->con = sess.con;
}

static void ctx_end(csql_ctx *ctx)
{
    csql_scan_pool_free(ctx);
    while (ctx->sources) {
        csql_source *n = ctx->sources->next;
        csql_source_free(ctx->sources);
        ctx->sources = n;
    }
    while (ctx->files) {
        csql_source *n = ctx->files->next;
        csql_source_free(ctx->files);
        ctx->files = n;
    }
    free(ctx->stata_obs);
    free(ctx->stata_cols);
    ctx->stata_obs = NULL;
    ctx->stata_cols = NULL;
    ctx->stata = NULL;
    ctx->frames = NULL;
    ctx->service_ready = 0;
    pthread_cond_destroy(&ctx->wake);
    pthread_cond_destroy(&ctx->served);
    pthread_mutex_destroy(&ctx->lock);
}

static void frames_free(void)
{
    while (sess.frames) {
        csql_source *n = sess.frames->next;
        csql_source_free(sess.frames);
        sess.frames = n;
    }
}

/* Drop the tables of the frames copied in. */
static void frames_drop(csql_ctx *ctx)
{
    csql_buf b = {0};
    for (csql_source *s = sess.frames; s; s = s->next) {
        b.len = 0;
        csql_buf_str(&b, "DROP TABLE IF EXISTS frames.main.");
        csql_buf_ident(&b, s->origin);
        if (b.p) csql_exec_quiet(ctx, b.p);
    }
    csql_buf_free(&b);
    frames_free();
}

static void session_close(void)
{
    csql_store_free();
    frames_free();
    for (int i = 0; i < 2; i++)
        if (sess.catalog[i]) DK(destroy_prepare)(&sess.catalog[i]);
    if (sess.con) DK(disconnect)(&sess.con);
    if (sess.db) DK(close)(&sess.db);
    csql_dta_close_all();
    sess.open = 0;
    sess.frames_db = 0;
    sess.threads = 0;
    sess.lib[0] = '\0';
    sess.con = NULL;
    sess.db = NULL;
    memset(sess.alias_oid, 0, sizeof(sess.alias_oid));
    csql_buf_free(&sess.view_schema);
}

/* The library: a session opened by another one closes first (its handles
 * belong to that library's functions). */
static int api_load(const char *lib, char *msg, size_t cap)
{
    if (sess.open && strcmp(sess.lib, lib) != 0) session_close();
    return csql_api_load(lib, msg, cap);
}

static int session_open(csql_ctx *ctx, const char *lib, const char *tempdir)
{
    duckdb_config config = NULL;
    char text[64], *err = NULL;
    if (DK(create_config)(&config) != DuckDBSuccess) return csql_fail("could not configure DuckDB", 920);
    snprintf(text, sizeof(text), "%d", ctx->threads);
    DK(set_config)(config, "threads", text);
    if (tempdir[0]) DK(set_config)(config, "temp_directory", tempdir);
    duckdb_state st = DK(open_ext)(NULL, &sess.db, config, &err);
    DK(destroy_config)(&config);
    if (st != DuckDBSuccess) {
        char msg[2400];
        snprintf(msg, sizeof(msg), "could not open a DuckDB database: %s", err ? err : "unknown error");
        if (err) DK(free)(err);
        sess.db = NULL;
        return csql_fail(msg, 603);
    }
    if (DK(connect)(sess.db, &sess.con) != DuckDBSuccess) {
        DK(close)(&sess.db);
        sess.db = NULL;
        sess.con = NULL;
        return csql_fail("could not connect to the database", 603);
    }
    ctx->db = sess.db;
    ctx->con = sess.con;
    if (scalar_text(ctx, "SELECT current_setting('memory_limit')", sess.default_memory,
                    sizeof(sess.default_memory)) != 0)
        sess.default_memory[0] = '\0';
    if (csql_stata_register(ctx) != 0 || csql_dta_register(ctx) != 0 || csql_info_register(ctx) != 0 ||
        csql_stata_fn_register(ctx) != 0) {
        session_close();
        ctx->db = NULL;
        ctx->con = NULL;
        return csql_fail("could not register csql's table functions", 198);
    }
    /* progress for long statements, polled by csql_execute, never printed
     * by DuckDB (connection settings: the database config does not take them) */
    csql_exec_quiet(ctx, "SET enable_progress_bar = true");
    csql_exec_quiet(ctx, "SET enable_progress_bar_print = false");
    sess.open = 1;
    sess.threads = ctx->threads;
    snprintf(sess.lib, sizeof(sess.lib), "%s", lib);
    snprintf(sess.tempdir, sizeof(sess.tempdir), "%s", tempdir);
    return 0;
}

static int session_open_with(csql_ctx *ctx, const run_locals *l)
{
    int rc = session_open(ctx, l->lib, l->tempdir[0] ? l->tempdir : l->tempdef);
    if (!rc) sess.tempdir_own = !l->tempdir[0];
    return rc;
}

/* Load the library, open the session or take the open one, and apply this
 * call's threads and temporary folder. */
static int session_begin(csql_ctx *ctx, const run_locals *l)
{
    char msg[4400] = "";
    int rc = api_load(l->lib, msg, sizeof(msg));
    if (rc) return csql_fail(msg, rc);
    if (!sess.open) return session_open_with(ctx, l);
    ctx->db = sess.db;
    ctx->con = sess.con;
    if (ctx->threads != sess.threads) {
        char sql[64];
        snprintf(sql, sizeof(sql), "SET threads = %d", ctx->threads);
        if (csql_exec_sql(ctx, sql) != 0) {
            snprintf(msg, sizeof(msg), "could not set the threads: %s", ctx->error);
            return csql_fail(msg, 198);
        }
        sess.threads = ctx->threads;
    }
    if (l->tempdir[0] && strcmp(l->tempdir, sess.tempdir) != 0) {
        csql_buf b = {0};
        csql_buf_str(&b, "SET temp_directory = ");
        csql_buf_literal(&b, l->tempdir);
        rc = b.p ? csql_exec_sql(ctx, b.p) : 920;
        csql_buf_free(&b);
        if (rc) {
            if (rc == 920) return csql_fail("out of memory", 920);
            snprintf(msg, sizeof(msg), "could not use tempdir(): %s", ctx->error);
            return csql_fail(msg, 198);
        }
        snprintf(sess.tempdir, sizeof(sess.tempdir), "%s", l->tempdir);
        sess.tempdir_own = 0;
    }
    return 0;
}

/* memory(): the limit for this call; *saved holds the session's to restore. */
static int memory_set(csql_ctx *ctx, const char *memory, char *saved, size_t cap)
{
    saved[0] = '\0';
    if (!memory[0]) return 0;
    if (scalar_text(ctx, "SELECT current_setting('memory_limit')", saved, cap) != 0)
        return csql_fail("could not read the session memory limit", 198);
    csql_buf b = {0};
    csql_buf_str(&b, "SET memory_limit = ");
    csql_buf_literal(&b, memory);
    int rc = b.p ? csql_exec_sql(ctx, b.p) : 920;
    csql_buf_free(&b);
    if (rc) {
        char msg[2400];
        saved[0] = '\0';
        if (rc == 920) return csql_fail("out of memory", 920);
        snprintf(msg, sizeof(msg), "invalid memory() limit: %s", ctx->error);
        return csql_fail(msg, 198);
    }
    return 0;
}

static void memory_restore(csql_ctx *ctx, const char *saved)
{
    if (!saved[0]) return;
    /* Setting the displayed default back can progressively lower it. Let
     * DuckDB restore its original byte count instead. */
    if (strcmp(saved, sess.default_memory) == 0) {
        csql_exec_quiet(ctx, "RESET memory_limit");
        return;
    }
    csql_buf b = {0};
    csql_buf_str(&b, "SET memory_limit = ");
    csql_buf_literal(&b, saved);
    if (b.p) csql_exec_quiet(ctx, b.p);
    csql_buf_free(&b);
}

/* database(): the file attached for this call, as the default database. */
typedef struct
{
    char alias[CSQL_NAME_BYTES * 2];
    char prev[512];
    int attached; /* attached by this call: detached at its end */
    int used;
} db_use;

/* DuckDB's name for a database file: its name up to the first dot. */
static void db_alias(const char *path, char *out, size_t cap)
{
    const char *b = path;
    for (const char *p = path; *p; p++)
        if (*p == '/' || *p == '\\') b = p + 1;
    size_t n = 0;
    while (b[n] && b[n] != '.') n++;
    if (!n) snprintf(out, cap, "db");
    else snprintf(out, cap, "%.*s", (int)n, b);
    /* reserved, in any case */
    if (csql_name_eq_ci(out, "main") || csql_name_eq_ci(out, "temp") || csql_name_eq_ci(out, "system") ||
        csql_name_eq_ci(out, "memory") || csql_name_eq_ci(out, "frames"))
        snprintf(out + strlen(out), cap - strlen(out), "_db");
}

static int database_use(csql_ctx *ctx, const char *path, int readonly, db_use *u)
{
    csql_buf b = {0};
    char found[4096], msg[4400];
    int rc;
    memset(u, 0, sizeof(*u));
    db_alias(path, u->alias, sizeof(u->alias));
    if (scalar_text(ctx, "SELECT CAST(current_database() AS VARCHAR)", u->prev, sizeof(u->prev)) != 0)
        snprintf(u->prev, sizeof(u->prev), "memory");
    csql_buf_str(&b, "SELECT CAST(path AS VARCHAR) FROM duckdb_databases() WHERE database_name = ");
    csql_buf_literal(&b, u->alias);
    rc = b.p ? scalar_text(ctx, b.p, found, sizeof(found)) : 920;
    if (rc == 0 && strcmp(found, path) != 0) {
        csql_buf_free(&b);
        snprintf(msg, sizeof(msg),
                 "a database named %s is attached already, from %s; DETACH it first, or rename the file",
                 u->alias, found);
        return csql_fail(msg, 198);
    }
    if (rc == -1) {
        b.len = 0;
        csql_buf_str(&b, "ATTACH ");
        csql_buf_literal(&b, path);
        csql_buf_str(&b, " AS ");
        csql_buf_ident(&b, u->alias);
        if (readonly) csql_buf_str(&b, " (READ_ONLY)");
        rc = b.p ? csql_exec_sql(ctx, b.p) : 920;
        if (rc) {
            csql_buf_free(&b);
            if (rc == 920) return csql_fail("out of memory", 920);
            snprintf(msg, sizeof(msg), "could not open the database %s: %s", path, ctx->error);
            return csql_fail(msg, rc == 1 ? 1 : 603);
        }
        u->attached = 1;
    } else if (rc != 0) {
        csql_buf_free(&b);
        return csql_fail(rc == 920 ? "out of memory" : ctx->error, rc);
    }
    b.len = 0;
    csql_buf_str(&b, "USE ");
    csql_buf_ident(&b, u->alias);
    rc = b.p ? csql_exec_sql(ctx, b.p) : 920;
    csql_buf_free(&b);
    u->used = 1;
    if (rc) {
        if (rc == 920) return csql_fail("out of memory", 920);
        snprintf(msg, sizeof(msg), "could not use the database %s: %s", path, ctx->error);
        return csql_fail(msg, rc);
    }
    return 0;
}

static void database_done(csql_ctx *ctx, db_use *u)
{
    csql_buf b = {0};
    if (!u->used) return;
    csql_buf_str(&b, "USE ");
    csql_buf_ident(&b, u->prev[0] ? u->prev : "memory");
    if (b.p) csql_exec_quiet(ctx, b.p);
    if (u->attached) {
        b.len = 0;
        csql_buf_str(&b, "DETACH ");
        csql_buf_ident(&b, u->alias);
        if (b.p) csql_exec_quiet(ctx, b.p);
    }
    csql_buf_free(&b);
    u->used = 0;
}

static int frames_attach(csql_ctx *ctx)
{
    int rc = csql_exec_sql(ctx, "ATTACH IF NOT EXISTS ':memory:' AS frames");
    if (rc) {
        char msg[2400];
        snprintf(msg, sizeof(msg), "could not make the catalog frames: %s", ctx->error);
        return csql_fail(msg, rc);
    }
    sess.frames_db = 1;
    return 0;
}

/* After an error: no transaction left open, and a session DuckDB gave up on
 * (or that no longer answers after Break) closed, so the next call starts
 * a new one. */
static void session_after_error(csql_ctx *ctx, int rc)
{
    if (!sess.open) return;
    int invalid = strstr(ctx->error, "invalidated") != NULL;
    if (!invalid) csql_exec_quiet(ctx, "ROLLBACK");
    if (!invalid && rc == 1) {
        int nc = ctx->no_cancel, was = atomic_load(&ctx->cancelled);
        ctx->no_cancel = 1;
        atomic_store(&ctx->cancelled, 0);
        invalid = csql_exec_sql(ctx, "SELECT 1") != 0;
        ctx->no_cancel = nc;
        atomic_store(&ctx->cancelled, was);
    }
    if (invalid) {
        session_close();
        ctx->db = NULL;
        ctx->con = NULL;
        SF_display("{txt}(csql: the DuckDB session was closed; the next csql call starts a new one)\n");
    }
}

/* ------------------------------------------------------------ run */

/* SELECT #1, CAST(#2 AS VARCHAR) AS "name", ... FROM (<last>): 1, 0 when no
 * column needs it, or -920 */
static int wrap_casts(duckdb_prepared_statement stmt, duckdb_result *schema, const char *last, size_t len, csql_buf *out)
{
    if (!DK(prepared_statement_column_count) || !DK(prepared_statement_column_type) ||
        !DK(prepared_statement_column_name))
        return 0;
    idx_t n = schema ? DK(column_count)(schema) : DK(prepared_statement_column_count)(stmt);
    int need = 0;
    for (idx_t j = 0; j < n && !need; j++)
        need = !csql_type_supported(schema ? DK(column_type)(schema, j) : DK(prepared_statement_column_type)(stmt, j));
    if (!need) return 0;
    int rc = csql_buf_str(out, "SELECT ");
    for (idx_t j = 0; j < n && !rc; j++) {
        char pos[32];
        const char *name = schema ? DK(column_name)(schema, j) : DK(prepared_statement_column_name)(stmt, j);
        int ok = csql_type_supported(schema ? DK(column_type)(schema, j) : DK(prepared_statement_column_type)(stmt, j));
        snprintf(pos, sizeof(pos), "#%llu", (unsigned long long)j + 1);
        rc = csql_buf_str(out, j ? ", " : "");
        if (!ok) rc = rc ? rc : csql_buf_str(out, "CAST(");
        rc = rc ? rc : csql_buf_str(out, pos);
        if (!ok) rc = rc ? rc : csql_buf_str(out, " AS VARCHAR)");
        rc = rc ? rc : csql_buf_str(out, " AS ");
        rc = rc ? rc : csql_buf_ident(out, name ? name : "");
        if (name && !schema) DK(free)((void *)name);
    }
    rc = rc ? rc : csql_buf_str(out, " FROM (");
    rc = rc ? rc : csql_buf_add(out, last, len);
    rc = rc ? rc : csql_buf_str(out, "\n) AS __csql_q");
    return rc ? -920 : 1;
}

/* The data in memory described by the ado (meta file), as ctx->stata.
 * use_if: the plugin call's if selects the rows of the table stata; vars:
 * the variables it has (space-separated names; empty for all). */
static int read_stata_meta(csql_ctx *ctx, const char *meta, int use_if, const char *vars)
{
    char msg[4400] = "";
    int rc = csql_meta_read(meta, &ctx->stata, msg, sizeof(msg));
    if (rc) return csql_fail(msg, rc);
    if ((ST_int)ctx->stata->nvars != SF_nvars()) {
        csql_source_free(ctx->stata);
        ctx->stata = NULL;
        return csql_fail("the description of the data in memory does not match the variables", 198);
    }
    ctx->stata_N = (int64_t)SF_nobs();
    /* The table contains the plugin's in range. Keep _N and the scanner's
     * absolute observation numbers intact for generate and replace. */
    const int64_t first = SF_in1(), last = SF_in2();
    ctx->stata_offset = first > 0 ? first - 1 : 0;
    ctx->stata_nobs = first > 0 && last >= first ? last - first + 1 : 0;
    ctx->stata->next = ctx->sources;
    ctx->sources = ctx->stata;
    if (use_if && ctx->stata_nobs) {
        int64_t n = 0;
        ctx->stata_obs = malloc((size_t)ctx->stata_nobs * sizeof(int32_t));
        if (!ctx->stata_obs) return csql_fail("out of memory", 920);
        for (int64_t j = first; j <= last; j++)
            if (SF_ifobs((ST_int)j)) ctx->stata_obs[n++] = (int32_t)j;
        ctx->stata_nobs = n;
    }
    if (vars && *vars) {
        size_t cap = 16, k = 0;
        ctx->stata_cols = malloc(cap * sizeof(int));
        for (const char *q = vars; ctx->stata_cols && *q;) {
            while (*q == ' ') q++;
            if (!*q) break;
            const char *e = q;
            while (*e && *e != ' ') e++;
            size_t v = 0, len = (size_t)(e - q);
            for (; v < ctx->stata->nvars; v++)
                if (strlen(ctx->stata->vars[v].name) == len && !memcmp(ctx->stata->vars[v].name, q, len)) break;
            if (v == ctx->stata->nvars) {
                snprintf(msg, sizeof(msg), "variable %.*s not found", (int)len, q);
                return csql_fail(msg, 111);
            }
            if (k == cap) {
                int *x = realloc(ctx->stata_cols, (cap *= 2) * sizeof(int));
                if (!x) return csql_fail("out of memory", 920);
                ctx->stata_cols = x;
            }
            ctx->stata_cols[k++] = (int)v;
            q = e;
        }
        if (!ctx->stata_cols) return csql_fail("out of memory", 920);
        ctx->stata_ncols = k;
    }
    return 0;
}

static int display_plain(const char *text, size_t len);

static int word_char(char c)
{
    return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') || c == '_' || (c & 0x80);
}

/* Whether SQL text holds name as a word without a database before it. A word
 * in a string, a comment or a column's place counts too. */
static int sql_names(const char *sql, const char *name)
{
    size_t n = strlen(name), len = strlen(sql);
    for (size_t i = 0; i + n <= len; i++) {
        size_t k = 0;
        while (k < n && (sql[i + k] | 0x20) == (name[k] | 0x20)) k++;
        if (k < n || word_char(sql[i + n])) continue;
        size_t b = i && sql[i - 1] == '"' ? i - 1 : i;
        if (!b || (sql[b - 1] != '.' && !word_char(sql[b - 1]))) return 1;
    }
    return 0;
}

typedef struct
{
    uint64_t oid;   /* temporary view, zero for a table or absent */
    bool temporary; /* the name is taken in temp.main */
    bool conflict;  /* also taken outside temp and frames */
} alias_state;

/* Read all six names together. Each catalog function enumerates the whole
 * catalog even for one name. Keep the ownership check live on every call:
 * user SQL can replace a temporary view between two calls. */
static int read_aliases(csql_ctx *ctx, alias_state *state, bool views_only)
{
    const char *sql = views_only ?
        "SELECT lower(view_name), true, view_oid::UBIGINT FROM duckdb_views() "
        "WHERE database_name='temp' AND schema_name='main'" :
        "SELECT lower(name), db='temp', oid FROM ("
        "SELECT database_name AS db, schema_name, view_name AS name, view_oid::UBIGINT AS oid, internal FROM duckdb_views() "
        "UNION ALL SELECT database_name, schema_name, table_name, 0::UBIGINT, false FROM duckdb_tables()) "
        "WHERE ((db='temp' AND schema_name='main') OR (db NOT IN ('temp','frames') AND NOT internal)) "
        "AND lower(name) IN ('stata','stata_n','stata_vars','stata_labels','stata_chars','data')";
    duckdb_result res;
    /* Reuse only the prepared SQL. Run it against the live catalog. */
    duckdb_prepared_statement *stmt = &sess.catalog[views_only ? 1 : 0];
    int rc = *stmt ? 0 : prepare_setup(ctx, sql, stmt);
    if (rc) return rc;
    rc = csql_execute(ctx, *stmt, 0, &res);
    if (rc) {
        DK(destroy_prepare)(stmt);
        return rc;
    }
    duckdb_data_chunk chunk;
    while ((chunk = DK(fetch_chunk)(res)) != NULL) {
        idx_t n = DK(data_chunk_get_size)(chunk);
        const duckdb_string_t *names = DK(vector_get_data)(DK(data_chunk_get_vector)(chunk, 0));
        const bool *temp = DK(vector_get_data)(DK(data_chunk_get_vector)(chunk, 1));
        const uint64_t *oids = DK(vector_get_data)(DK(data_chunk_get_vector)(chunk, 2));
        for (idx_t i = 0; i < n; i++) {
            size_t len = names[i].value.inlined.length;
            const char *name = len <= 12 ? names[i].value.inlined.inlined : names[i].value.pointer.ptr;
            for (int j = 0; j < ALIAS_COUNT; j++) {
                if (len != strlen(aliases[j].name) || memcmp(name, aliases[j].name, len)) continue;
                if (temp[i]) {
                    state[j].temporary = true;
                    state[j].oid = oids[i];
                } else {
                    state[j].conflict = true;
                }
                break;
            }
        }
        DK(destroy_data_chunk)(&chunk);
    }
    const char *error = DK(result_error)(&res);
    if (error && *error) {
        snprintf(ctx->error, sizeof(ctx->error), "%s", error);
        rc = sql_error_rc(ctx);
    }
    DK(destroy_result)(&res);
    return rc;
}

/* Where a database has a table called name too: whether this call reads the
 * name as its own data, in its SQL or through a temporary view. If not, the
 * table keeps the name, for the database's own views: DuckDB stores the
 * names they read without the database, and a temporary view would take
 * them over. If so, a note says when such views exist. */
static int alias_wanted(csql_ctx *ctx, const char *name, const char *query, int *wanted)
{
    char sql[1024], view[512];
    int rc;
    *wanted = 1;
    if (!sql_names(query, name)) {
        snprintf(sql, sizeof(sql),
                 "SELECT view_name FROM duckdb_views() WHERE NOT internal AND database_name='temp' AND lower(view_name)<>'%s' "
                 "AND regexp_matches(sql, '(^|[^.\\w\"])\"?%s\\b', 'i')", name, name);
        rc = scalar_text(ctx, sql, view, sizeof(view));
        *wanted = rc == 0;
        if (rc) return rc == -1 ? 0 : rc;
    }
    snprintf(sql, sizeof(sql),
             "SELECT database_name || '.' || view_name FROM duckdb_views() WHERE NOT internal AND database_name NOT IN ('temp', 'frames') "
             "AND lower(view_name)<>'%s' AND regexp_matches(sql, '(^|[^.\\w\"])(main\\.)?\"?%s\\b', 'i')", name, name);
    rc = scalar_text(ctx, sql, view, sizeof(view));
    if (rc) return rc == -1 ? 0 : rc;
    snprintf(sql, sizeof(sql), "(csql: %s is the data of this call, also in views that read a table of that name, such as %s)\n",
             name, view);
    return display_plain(sql, strlen(sql));
}

/* The temporary view name over the data of this call: the data in memory or
 * the using file. Without a definition (no such data) it is dropped; a
 * session keeps it otherwise. DuckDB looks up temporary names first, so the
 * view also stands for its name where the default database, a frame or an
 * attached database has a table so named; that one stays readable as
 * database.name. Only a temporary table or view of the user's keeps the name,
 * with a note: replacing it would destroy the user's rows. */
static int make_alias(csql_ctx *ctx, int slot, const alias_state *state, const char *definition,
                      const char *query, unsigned *created)
{
    const char *name = aliases[slot].name;
    char sql[512];
    int owned = state->oid && state->oid == sess.alias_oid[slot];
    int wanted = definition != NULL;
    if (definition && state->temporary && !owned) {
        snprintf(sql, sizeof(sql),
                 "{txt}(csql: %s is this session's own temporary table or view, not the data of this call; drop or rename it to read them)\n",
                 name);
        SF_display(sql);
        return 0;
    }
    if (definition && state->conflict) {
        int rc = alias_wanted(ctx, name, query, &wanted);
        if (rc) return rc;
    }
    if (!wanted) {
        if (!owned) return 0;
        snprintf(sql, sizeof(sql), "DROP VIEW temp.main.\"%s\"", name);
        int rc = csql_exec_sql(ctx, sql);
        if (!rc) sess.alias_oid[slot] = 0;
        return rc;
    }
    /* The metadata functions bind to the current call when queried. Their
     * column names and types, unlike those of SELECT * FROM stata, are fixed. */
    if (owned && aliases[slot].fixed_schema) return 0;
    int rc = csql_exec_sql(ctx, definition);
    if (!rc) *created |= 1u << slot;
    return rc;
}

/* DuckDB binds the table functions again on each query. A view over
 * SELECT * can keep its definition while its SQL names and types match.
 * Compare the exact projection, including order and date conversions.
 * A failed allocation simply leaves the views to be rebuilt. */
static void view_schema(const csql_ctx *ctx, csql_buf *schema)
{
    size_t n = ctx->stata_cols ? ctx->stata_ncols : ctx->stata->nvars;
    for (size_t i = 0; i < n; i++) {
        const csql_meta_var *v = &ctx->stata->vars[ctx->stata_cols ? (size_t)ctx->stata_cols[i] : i];
        char type = (char)csql_map_stata_var(v->type, v->format, ctx->datetime);
        if (csql_buf_add(schema, &type, 1) || csql_buf_add(schema, v->sqlname, strlen(v->sqlname) + 1)) {
            csql_buf_free(schema);
            return;
        }
    }
}

static int make_views(csql_ctx *ctx, const run_locals *l, const char *query)
{
    csql_buf b = {0};
    bool have = ctx->stata && ctx->stata->nvars;
    bool drop_only = !have && !l->usingf[0];
    /* With no input or owned view there is nothing to create or drop. */
    if (drop_only) {
        int i = 0;
        while (i < ALIAS_COUNT && !sess.alias_oid[i]) i++;
        if (i == ALIAS_COUNT) return 0;
    }
    alias_state state[ALIAS_COUNT] = {0};
    unsigned created = 0;
    int rc = read_aliases(ctx, state, drop_only);
    csql_buf schema = {0};
    bool simple = !rc && have && !l->usingf[0];
    bool owned = true;
    for (int i = 0; simple && i < ALIAS_COUNT; i++) {
        bool ours = state[i].oid && state[i].oid == sess.alias_oid[i];
        if (state[i].conflict || (state[i].temporary && !ours)) simple = false;
        if (!ours) owned = false;
    }
    if (simple) view_schema(ctx, &schema);
    bool reuse = owned && schema.len && schema.len == sess.view_schema.len &&
                 !memcmp(schema.p, sess.view_schema.p, schema.len);
    for (int i = 0; i < ALIAS_COUNT && !rc && !reuse; i++) {
        char sql[160];
        const char *definition = NULL;
        if (i == DATA_ALIAS && l->usingf[0]) {
            rc = csql_buf_str(&b, "CREATE OR REPLACE TEMP VIEW data AS SELECT * FROM ");
            if (!rc) rc = using_reader(&b, l->usingf);
            if (rc) break;
            definition = b.p;
        } else if (have) {
            snprintf(sql, sizeof(sql), "CREATE OR REPLACE TEMP VIEW %s AS SELECT * FROM %s",
                     aliases[i].name, aliases[i].source);
            definition = sql;
        }
        rc = make_alias(ctx, i, &state[i], definition, query, &created);
    }
    /* Record only views we just made, even if a later definition failed
     * (e.g. a missing using file). Never adopt a user's temporary view. */
    if (created) {
        char original[sizeof(ctx->error)];
        if (rc) memcpy(original, ctx->error, sizeof(original));
        alias_state fresh[ALIAS_COUNT] = {0};
        int err = read_aliases(ctx, fresh, true);
        if (!err) {
            for (int i = 0; i < ALIAS_COUNT; i++) {
                if (!(created & (1u << i))) continue;
                sess.alias_oid[i] = fresh[i].oid;
                if (!fresh[i].oid) {
                    snprintf(ctx->error, sizeof(ctx->error), "could not identify temporary view %s", aliases[i].name);
                    err = 198;
                }
            }
        }
        if (rc) memcpy(ctx->error, original, sizeof(original));
        else rc = err;
    }
    csql_buf_free(&sess.view_schema);
    if (rc) csql_buf_free(&schema);
    else sess.view_schema = schema;
    if (rc) {
        char text[2400];
        snprintf(text, sizeof(text), "%s%s", l->usingf[0] ? "could not read the using file: " : "",
                 rc == 920 ? "out of memory" : ctx->error);
        if (rc != 1 && rc != 920) rc = atomic_load(&ctx->source_rc) ? 610 : l->usingf[0] ? 601 : 198;
        csql_fail(text, rc);
    }
    /* frames.<current frame>: the data in memory */
    if (!rc && have && l->curframe[0]) {
        rc = frames_attach(ctx);
        if (!rc) {
            b.len = 0;
            csql_buf_str(&b, "CREATE OR REPLACE VIEW frames.main.");
            csql_buf_ident(&b, l->curframe);
            csql_buf_str(&b, " AS SELECT * FROM __csql_stata()");
            rc = b.p ? csql_exec_sql(ctx, b.p) : 920;
            if (rc) {
                char text[2400];
                snprintf(text, sizeof(text), "could not make frames.%s: %s", l->curframe,
                         rc == 920 ? "out of memory" : ctx->error);
                csql_fail(text, rc);
            }
        }
    }
    csql_buf_free(&b);
    return rc;
}

/* ------------------------------------------------------------ args() */

/* $1, $2, ... (or ?) of every statement: the args() values, from a file
 * the ado writes ("A <type> <text>" records, fields as in the meta file;
 * type n number, s string, z NULL). */
typedef struct
{
    char type;
    double num;
    char *text;
    size_t len;
} run_arg;

typedef struct
{
    run_arg *v;
    size_t n;
} run_args;

static void free_args(run_args *a)
{
    for (size_t i = 0; i < a->n; i++) free(a->v[i].text);
    free(a->v);
    memset(a, 0, sizeof(*a));
}

static int arg_field(const char **p, const char *end, const char **text, size_t *len)
{
    size_t v = 0;
    const char *q = *p;
    if (q >= end || *q < '0' || *q > '9') return -1;
    while (q < end && *q >= '0' && *q <= '9') v = v * 10 + (size_t)(*q++ - '0');
    if (q >= end || *q != ':' || (size_t)(end - q - 1) < v) return -1;
    *text = q + 1;
    *len = v;
    *p = q + 1 + v;
    return 0;
}

static int read_args(const char *path, run_args *a)
{
    char msg[512];
    memset(a, 0, sizeof(*a));
    if (!path[0]) return 0;
    char *buf = read_text(path, msg, sizeof(msg));
    if (!buf) return csql_fail(msg, read_text_rc(msg));
    const char *p = buf, *end = buf + strlen(buf);
    int rc = 0;
    while (p < end && !rc) {
        if (*p == '\n' || *p == '\r') {
            p++;
            continue;
        }
        const char *t1, *t2;
        size_t l1, l2;
        if (p + 2 > end || p[0] != 'A' || p[1] != ' ') {
            rc = 610;
            break;
        }
        p += 2;
        if (arg_field(&p, end, &t1, &l1) || arg_field(&p, end, &t2, &l2) || l1 != 1) {
            rc = 610;
            break;
        }
        run_arg *x = realloc(a->v, (a->n + 1) * sizeof(*x));
        if (!x) {
            rc = 920;
            break;
        }
        a->v = x;
        run_arg *r = &a->v[a->n++];
        memset(r, 0, sizeof(*r));
        r->type = t1[0];
        r->text = malloc(l2 + 1);
        if (!r->text) {
            rc = 920;
            break;
        }
        memcpy(r->text, t2, l2);
        r->text[l2] = '\0';
        r->len = l2;
        if (r->type == 'n') {
            /* Stata accepts d/D exponents; strtod does not. */
            for (char *q = r->text; *q; q++) if (*q == 'd' || *q == 'D') *q = 'e';
            char *endnum;
            r->num = strtod(r->text, &endnum);
            if (*endnum || endnum == r->text || !isfinite(r->num)) rc = 198;
        }
    }
    free(buf);
    if (rc) {
        free_args(a);
        return csql_fail(rc == 920 ? "out of memory" : "args(): the values are damaged", rc);
    }
    return 0;
}

/* Bind the args() values to the parameters of stmt; 0 or 198. */
static int bind_args(csql_ctx *ctx, duckdb_prepared_statement stmt, const run_args *a, const char *prefix)
{
    if (!DK(nparams)) return 0;
    idx_t np = DK(nparams)(stmt);
    if (np != a->n) {
        snprintf(ctx->error, sizeof(ctx->error), "%sthe statement has %llu parameter%s ($1 or ?); args() gives %llu value%s",
                 prefix, (unsigned long long)np, np == 1 ? "" : "s", (unsigned long long)a->n, a->n == 1 ? "" : "s");
        return 198;
    }
    if (!DK(bind_null) || !DK(bind_int64) || !DK(bind_double) || !DK(bind_varchar_length)) {
        snprintf(ctx->error, sizeof(ctx->error), "args() needs DuckDB 1.1 or later");
        return 198;
    }
    for (idx_t k = 1; k <= np; k++) {
        const run_arg *r = &a->v[k - 1];
        duckdb_state st;
        if (r->type == 'z') st = DK(bind_null)(stmt, k);
        else if (r->type == 'n') {
            char *endint;
            errno = 0;
            int64_t exact = strtoll(r->text, &endint, 10);
            if (!errno && endint != r->text && !*endint) st = DK(bind_int64)(stmt, k, exact);
            else if (errno == ERANGE && !*endint && DK(bind_hugeint)) {
                const char *p = r->text;
                int negative = *p == '-';
                if (*p == '-' || *p == '+') p++;
                unsigned __int128 value = 0;
                unsigned __int128 limit = ((unsigned __int128)1 << 127) - !negative;
                for (; *p; p++) {
                    unsigned digit = (unsigned)(*p - '0');
                    if (digit > 9 || value > (limit - digit) / 10) {
                        snprintf(ctx->error, sizeof(ctx->error), "args(): integer is outside signed 128-bit range; pass quoted text with an explicit SQL cast");
                        return 198;
                    }
                    value = value * 10 + digit;
                }
                if (negative) value = (~value) + 1;
                duckdb_hugeint huge = {.lower=(uint64_t)value, .upper=(int64_t)(value >> 64)};
                st = DK(bind_hugeint)(stmt, k, huge);
            }
            else st = DK(bind_double)(stmt, k, r->num);
        }
        else st = DK(bind_varchar_length)(stmt, k, r->text, (idx_t)r->len);
        if (st != DuckDBSuccess) {
            snprintf(ctx->error, sizeof(ctx->error), "%scould not bind the value of $%llu (%s)", prefix,
                     (unsigned long long)k, r->text);
            return 198;
        }
    }
    return 0;
}

/* Prepare sql and bind args(); 0, or 198 with the error in ctx->error. */
static int prepare_bound(csql_ctx *ctx, const char *sql, const run_args *a, const char *prefix,
                         duckdb_prepared_statement *stmt)
{
    *stmt = NULL;
    if (DK(prepare)(ctx->con, sql, stmt) != DuckDBSuccess) {
        const char *e = *stmt ? DK(prepare_error)(*stmt) : NULL;
        snprintf(ctx->error, sizeof(ctx->error), "%s%s", prefix, e && *e ? e : "invalid statement");
        DK(destroy_prepare)(stmt);
        return sql_error_rc(ctx);
    }
    int rc = bind_args(ctx, *stmt, a, prefix);
    if (rc) DK(destroy_prepare)(stmt);
    return rc;
}

/* DuckDB's prepared column metadata remains unresolved for parameters.
 * Resolve only the schema with LIMIT 0; never evaluate the user's rows twice.
 * As wrap_casts; an error is the negative of its return code (ctx->error). */
static int wrap_bound_casts(csql_ctx *ctx, duckdb_prepared_statement stmt, const char *sql, size_t len,
                            const run_args *args, csql_buf *out)
{
    if (!args->n) return wrap_casts(stmt, NULL, sql, len, out);
    csql_buf q = {0};
    csql_buf_str(&q, "SELECT * FROM (");
    csql_buf_add(&q, sql, len);
    csql_buf_str(&q, "\n) AS __csql_schema LIMIT 0");
    duckdb_prepared_statement probe = NULL;
    int rc = q.p ? prepare_bound(ctx, q.p, args, "", &probe) : 920;
    csql_buf_free(&q);
    if (rc) return -rc;
    duckdb_result schema;
    rc = csql_execute(ctx, probe, 0, &schema);
    DK(destroy_prepare)(&probe);
    if (rc) return -rc;
    int wrapped = wrap_casts(NULL, &schema, sql, len, out);
    DK(destroy_result)(&schema);
    return wrapped;
}

/* ------------------------------------------------------------ Parquet metadata */

static int pq_candidate(const char *t, size_t n)
{
    char low[4096];
    if (!n || n >= sizeof(low) || strstr(t, "://")) return 0;
    for (size_t i = 0; i <= n; i++) low[i] = (char)(t[i] >= 'A' && t[i] <= 'Z' ? t[i] - 'A' + 'a' : t[i]);
    return strstr(low, ".parquet") || has_suffix(low, ".parq") || has_suffix(low, ".pq");
}

typedef struct
{
    char **paths;
    size_t n;
    int failed;
} path_list;

static void pq_collect(void *arg, const char *t, size_t n)
{
    path_list *l = arg;
    if (!pq_candidate(t, n) || l->n >= 64) return;
    for (size_t i = 0; i < l->n; i++)
        if (!strcmp(l->paths[i], t)) return;
    char **x = realloc(l->paths, (l->n + 1) * sizeof(char *));
    if (x) l->paths = x;
    char *path = x ? malloc(n + 1) : NULL;
    if (!path) {
        l->failed = 1;
        return;
    }
    l->paths[l->n] = path;
    memcpy(l->paths[l->n], t, n + 1);
    l->n++;
}

/* The text of column col of every row of sql's result: fn(arg, row, col
 * texts). 0, or an error (left in ctx->error). */
static int query_texts(csql_ctx *ctx, const char *sql, int ncol,
                       void (*fn)(void *, char **texts, size_t *lens, int ncol), void *arg, const run_args *a)
{
    duckdb_prepared_statement stmt = NULL;
    duckdb_result res;
    run_args none = {0};
    int rc = prepare_bound(ctx, sql, a ? a : &none, "", &stmt);
    if (rc) return rc;
    rc = csql_execute(ctx, stmt, 0, &res);
    DK(destroy_prepare)(&stmt);
    if (rc) return rc;
    if ((int)DK(column_count)(&res) < ncol) {
        DK(destroy_result)(&res);
        return 198;
    }
    char **texts = calloc(ncol ? (size_t)ncol : 1, sizeof(*texts));
    size_t *lens = calloc(ncol ? (size_t)ncol : 1, sizeof(*lens));
    if (!texts || !lens) {
        free(texts);
        free(lens);
        DK(destroy_result)(&res);
        return 920;
    }
    duckdb_data_chunk chunk;
    while ((chunk = DK(fetch_chunk)(res)) != NULL) {
        idx_t m = DK(data_chunk_get_size)(chunk);
        for (idx_t i = 0; i < m; i++) {
            memset(texts, 0, (size_t)ncol * sizeof(*texts));
            memset(lens, 0, (size_t)ncol * sizeof(*lens));
            for (int c = 0; c < ncol; c++) {
                duckdb_vector v = DK(data_chunk_get_vector)(chunk, (idx_t)c);
                const uint64_t *valid = DK(vector_get_validity)(v);
                if (valid && !((valid[i >> 6] >> (i & 63)) & 1)) continue;
                const duckdb_string_t *s = (const duckdb_string_t *)DK(vector_get_data)(v) + i;
                uint32_t n = s->value.inlined.length;
                texts[c] = (char *)(n <= 12 ? s->value.inlined.inlined : s->value.pointer.ptr);
                lens[c] = n;
            }
            fn(arg, texts, lens, ncol);
        }
        DK(destroy_data_chunk)(&chunk);
    }
    free(texts);
    free(lens);
    DK(destroy_result)(&res);
    return 0;
}

typedef struct
{
    char *text[4];
    size_t len[4];
    char first[4096];
    int failed;
} pq_keys;

static void pq_take_first(void *arg, char **t, size_t *l, int n)
{
    pq_keys *k = arg;
    (void)n;
    if (!k->first[0] && t[0]) snprintf(k->first, sizeof(k->first), "%.*s", (int)l[0], t[0]);
}

static void pq_take_key(void *arg, char **t, size_t *l, int n)
{
    static const char *const keys[4] = {"parqit.schema", "parqit.vallabs", "parqit.chars", "parqit.dtalabel"};
    pq_keys *k = arg;
    (void)n;
    if (!t[0] || !t[1]) return;
    for (int i = 0; i < 4; i++)
        if (l[0] == strlen(keys[i]) && !memcmp(t[0], keys[i], l[0]) && !k->text[i]) {
            k->text[i] = malloc(l[1] + 1);
            if (k->text[i]) {
                memcpy(k->text[i], t[1], l[1]);
                k->text[i][l[1]] = '\0';
                k->len[i] = l[1];
            } else {
                k->failed = 1;
            }
        }
}

/* The Stata metadata (parqit.* keys) of the Parquet files the script names
 * in string literals, and of a Parquet using file, as sources results take
 * labels from (after those the statements bind). The first file of a
 * pattern speaks for it. Remote files are not read. 0, or 920. */
static int load_parquet_meta(csql_ctx *ctx, const char *sql, const char *usingf)
{
    path_list l = {0};
    if (usingf && usingf[0]) pq_collect(&l, usingf, strlen(usingf));
    csql_sql_literals(sql, 0, strlen(sql), pq_collect, &l);
    char keep[sizeof(ctx->error)];
    memcpy(keep, ctx->error, sizeof(keep));
    int nc = ctx->no_cancel, rc = l.failed ? 920 : 0;
    ctx->no_cancel = 1;
    for (size_t i = 0; i < l.n && !rc; i++) {
        csql_buf b = {0};
        pq_keys k;
        memset(&k, 0, sizeof(k));
        csql_buf_str(&b, "SELECT CAST(file AS VARCHAR) FROM glob(");
        csql_buf_literal(&b, l.paths[i]);
        csql_buf_str(&b, ") LIMIT 1");
        if (b.p && query_texts(ctx, b.p, 1, pq_take_first, &k, NULL) == 0 && k.first[0]) {
            b.len = 0;
            csql_buf_str(&b, "SELECT CAST(decode(key) AS VARCHAR), CAST(decode(value) AS VARCHAR) FROM parquet_kv_metadata(");
            csql_buf_literal(&b, k.first);
            csql_buf_str(&b, ") WHERE starts_with(decode(key), 'parqit.')");
            if (b.p && query_texts(ctx, b.p, 2, pq_take_key, &k, NULL) == 0 && (k.text[0] || k.text[1] || k.text[2] || k.text[3])) {
                csql_source *s = NULL;
                int got = csql_pq_source(l.paths[i], k.text[0], k.len[0], k.text[1], k.len[1], k.text[2], k.len[2],
                                         k.text[3], k.len[3], &s);
                if (got == 920) k.failed = 1;
                if (got == 0 && s) {
                    int n = 0;
                    for (csql_source *x = ctx->files; x; x = x->next) n++;
                    s->used = 1;
                    s->order = 500000 + n;
                    /* in order: the using file first */
                    csql_source **pp = &ctx->files;
                    while (*pp) pp = &(*pp)->next;
                    *pp = s;
                }
            }
        }
        if (k.failed || b.failed) rc = 920;
        for (int j = 0; j < 4; j++) free(k.text[j]);
        csql_buf_free(&b);
    }
    ctx->no_cancel = nc;
    memcpy(ctx->error, keep, sizeof(keep));
    for (size_t i = 0; i < l.n; i++) free(l.paths[i]);
    free(l.paths);
    return rc;
}

/* ------------------------------------------------------------ COPY to .dta */

static int make_dir(const char *path)
{
#ifdef _WIN32
    int n = MultiByteToWideChar(CP_UTF8, 0, path, -1, NULL, 0);
    wchar_t *w = n > 0 ? malloc((size_t)n * sizeof(wchar_t)) : NULL;
    int ok = 0;
    if (w && MultiByteToWideChar(CP_UTF8, 0, path, -1, w, n) > 0)
        ok = CreateDirectoryW(w, NULL) || GetLastError() == ERROR_ALREADY_EXISTS;
    free(w);
    return ok ? 0 : 603;
#else
    return mkdir(path, 0777) == 0 || errno == EEXIST ? 0 : 603;
#endif
}

/* Every folder of path (a folder). */
static int make_dirs(const char *path)
{
    char buf[4096];
    size_t n = strlen(path);
    if (n >= sizeof(buf)) return 603;
    memcpy(buf, path, n + 1);
    for (size_t i = 1; i <= n; i++) {
        if (i < n && buf[i] != '/' && buf[i] != '\\') continue;
        if (i > 0 && (buf[i - 1] == ':' || buf[i - 1] == '/' || buf[i - 1] == '\\')) continue;
        char c = buf[i];
        buf[i] = '\0';
        int rc = make_dir(buf);
        buf[i] = c;
        if (rc) return rc;
    }
    return 0;
}

/* A partitioned save without replace needs a new or empty folder, even
 * when none of the incoming key values occurred in an earlier save. */
static int partition_folder(const char *path)
{
#ifdef _WIN32
    csql_buf pattern = {0};
    csql_buf_str(&pattern, path);
    csql_buf_str(&pattern, "/*");
    wchar_t *wide = pattern.p ? ctools_wpath(pattern.p) : NULL;
    csql_buf_free(&pattern);
    if (!wide) return 920;
    WIN32_FIND_DATAW entry;
    HANDLE h = FindFirstFileW(wide, &entry);
    DWORD error = GetLastError();
    free(wide);
    if (h == INVALID_HANDLE_VALUE)
        return error == ERROR_PATH_NOT_FOUND || error == ERROR_FILE_NOT_FOUND ? 0 : 603;
    int rc = 0;
    do {
        if (wcscmp(entry.cFileName, L".") && wcscmp(entry.cFileName, L"..")) {
            rc = 602;
            break;
        }
    } while (FindNextFileW(h, &entry));
    if (!rc && GetLastError() != ERROR_NO_MORE_FILES) rc = 603;
    FindClose(h);
    return rc;
#else
    DIR *dir = opendir(path);
    if (!dir) return errno == ENOENT ? 0 : 603;
    int rc = 0;
    struct dirent *entry;
    errno = 0;
    while ((entry = readdir(dir))) {
        if (strcmp(entry->d_name, ".") && strcmp(entry->d_name, "..")) {
            rc = 602;
            break;
        }
    }
    if (!rc && errno) rc = 603;
    closedir(dir);
    return rc;
#endif
}

static int is_dta_copy(const csql_copy_stmt *c)
{
    return c->format_dta || (!c->format_other && has_suffix(c->path, ".dta"));
}

/* The rows of query q (NUL-terminated) to the .dta file path. */
static int write_dta_query(csql_ctx *ctx, const char *q, const char *path, const run_opts *o, const run_args *a,
                           const char *prefix, int64_t *rows)
{
    duckdb_prepared_statement stmt = NULL;
    int rc = prepare_bound(ctx, q, a, prefix, &stmt);
    if (rc) return rc;
    if (DK(prepared_statement_type)(stmt) != DUCKDB_STATEMENT_TYPE_SELECT) {
        DK(destroy_prepare)(&stmt);
        snprintf(ctx->error, sizeof(ctx->error), "%sCOPY ... TO a .dta file needs a query or a table", prefix);
        return 198;
    }
    csql_buf alt = {0};
    int casts = wrap_bound_casts(ctx, stmt, q, strlen(q), a, &alt);
    if (casts == -920 || casts == -1) {
        rc = -casts;
        if (rc == 920) snprintf(ctx->error, sizeof(ctx->error), "out of memory");
        DK(destroy_prepare)(&stmt);
    } else if (casts > 0) {
        DK(destroy_prepare)(&stmt);
        rc = prepare_bound(ctx, alt.p, a, prefix, &stmt);
    }
    csql_buf_free(&alt);
    if (rc) return rc;
    duckdb_result res;
    rc = csql_execute(ctx, stmt, 0, &res);
    DK(destroy_prepare)(&stmt);
    if (rc) return rc;
    csql_out_opts out = {0};
    out.mode = CSQL_OUT_DTA;
    out.path = path;
    out.labels = o->labels;
    out.strl_min = o->strl;
    int64_t nr = 0, nc = 0;
    ctx->error[0] = '\0';
    rc = csql_result_output(ctx, &res, 0, &out, &nr, &nc);
    DK(destroy_result)(&res);
    if (rc && !ctx->error[0]) snprintf(ctx->error, sizeof(ctx->error), "could not write %s", path);
    *rows += nr;
    return rc;
}

static void hive_value(csql_buf *b, const char *v)
{
    static const char hex[] = "0123456789ABCDEF";
    /* Keep NULL for SQL missing. Escape the first letter of literal null
     * so that the two folders are distinct even without case sensitivity. */
    if (!strcmp(v, "null")) {
        csql_buf_str(b, "%6Eull");
        return;
    }
    for (const unsigned char *p = (const unsigned char *)v; *p; p++) {
        if ((*p >= 'a' && *p <= 'z') || (*p >= '0' && *p <= '9') || *p == '_' || *p == '-') {
            char c = (char)*p;
            csql_buf_add(b, &c, 1);
        } else {
            char e[3] = {'%', hex[*p >> 4], hex[*p & 15]};
            csql_buf_add(b, e, 3);
        }
    }
}

typedef struct
{
    char **vals; /* rows x cols; NULL for NULL */
    size_t nrows, ncols, cap;
    int failed;
} combo_list;

static void combo_take(void *arg, char **t, size_t *l, int n)
{
    combo_list *c = arg;
    if (c->failed) return;
    for (int k = 0; k < n; k++) {
        if (t[k] && memchr(t[k], 0, l[k])) {
            c->failed = 198;
            return;
        }
    }
    if (c->nrows == c->cap) {
        size_t cap = c->cap ? c->cap * 2 : 64;
        char **x = realloc(c->vals, cap * c->ncols * sizeof(char *));
        if (!x) { c->failed = 920; return; }
        c->vals = x, c->cap = cap;
    }
    for (int k = 0; k < n; k++) {
        char *v = NULL;
        if (t[k]) {
            v = malloc(l[k] + 1);
            if (v) memcpy(v, t[k], l[k]), v[l[k]] = '\0';
            else c->failed = 920;
        }
        c->vals[c->nrows * c->ncols + (size_t)k] = v;
    }
    c->nrows++;
}

/* COPY <table | (query)> TO 'file.dta' [(FORMAT dta, PARTITION_BY (cols),
 * OVERWRITE_OR_IGNORE)]: through csql's .dta writer. With PARTITION_BY, a
 * folder of Hive partitions, path/col=value/.../data_0.dta. */

/* The hive folder of one partition: path/col=value/... (NULL for a missing
 * value), the column names without their quotes */
static void copy_partition_dir(csql_buf *dir, const char *path, char (*cols)[256], size_t ncols,
                               char **vals)
{
    csql_buf_str(dir, path);
    for (size_t k = 0; k < ncols; k++) {
        const char *v = vals[k];
        char name[256];
        size_t o2 = 0;
        for (const char *s = cols[k]; *s && o2 + 1 < sizeof(name); s++)
            if (*s != '"') name[o2++] = *s;
        name[o2] = '\0';
        csql_buf_str(dir, "/");
        csql_buf_str(dir, name);
        csql_buf_str(dir, "=");
        if (v) hive_value(dir, v);
        else csql_buf_str(dir, "NULL");
    }
}

static int copy_dta(csql_ctx *ctx, const char *sql, csql_copy_stmt *cp, const run_opts *o, const run_args *a,
                    const char *prefix, int64_t *rows)
{
    csql_buf inner = {0}, b = {0};
    int rc = 0;
    *rows = 0;
    if (cp->bad_option) {
        snprintf(ctx->error, sizeof(ctx->error),
                 "%sCOPY ... TO a .dta file takes the options FORMAT dta, PARTITION_BY and OVERWRITE_OR_IGNORE%s%s",
                 prefix, cp->bad[0] ? ", not " : "", cp->bad);
        return 198;
    }
    {
        char path[sizeof(cp->path)];
        csql_home_path(cp->path, path, sizeof(path));
        memcpy(cp->path, path, sizeof(path));
    }
    if (!cp->is_query) csql_buf_str(&inner, "SELECT * FROM ");
    csql_buf_add(&inner, sql + cp->src_start, cp->src_end - cp->src_start);
    if (!inner.p) return 920;
    ctx->query_text = inner.p;
    ctx->query_len = inner.len;
    if (!cp->partition[0]) {
        rc = write_dta_query(ctx, inner.p, cp->path, o, a, prefix, rows);
        ctx->query_text = NULL;
        csql_buf_free(&inner);
        return rc;
    }

    /* the partition columns, as written */
    char cols[16][256];
    size_t ncols = 0;
    {
        const char *p = cp->partition;
        while (*p && ncols < 16) {
            while (*p == ' ' || *p == '\t' || *p == '\n' || *p == '\r' || *p == ',') p++;
            if (!*p) break;
            const char *e = p;
            int inq = 0;
            while (*e && (inq || *e != ',')) {
                if (*e == '"') inq = !inq;
                e++;
            }
            const char *t = e;
            while (t > p && (t[-1] == ' ' || t[-1] == '\t' || t[-1] == '\n' || t[-1] == '\r')) t--;
            if ((size_t)(t - p) >= sizeof(cols[0])) {
                csql_buf_free(&inner);
                snprintf(ctx->error, sizeof(ctx->error), "PARTITION_BY column name is too long");
                return 198;
            }
            snprintf(cols[ncols++], sizeof(cols[0]), "%.*s", (int)(t - p), p);
            p = e;
        }
        while (*p == ' ' || *p == '\t' || *p == '\n' || *p == '\r' || *p == ',') p++;
        if (*p) {
            csql_buf_free(&inner);
            snprintf(ctx->error, sizeof(ctx->error), "PARTITION_BY supports at most 16 columns");
            return 198;
        }
    }
    if (!ncols) {
        csql_buf_free(&inner);
        snprintf(ctx->error, sizeof(ctx->error), "%sPARTITION_BY names no column", prefix);
        return 198;
    }
    csql_buf_str(&b, "CREATE OR REPLACE TEMP TABLE __csql_copy AS ");
    csql_buf_add(&b, inner.p, inner.len);
    duckdb_prepared_statement stmt = NULL;
    rc = b.p ? prepare_bound(ctx, b.p, a, prefix, &stmt) : 920;
    if (!rc) {
        duckdb_result res;
        rc = csql_execute(ctx, stmt, 0, &res);
        DK(destroy_prepare)(&stmt);
        if (!rc) DK(destroy_result)(&res);
    }
    combo_list combos = {NULL, 0, ncols, 0, 0};
    if (!rc) {
        b.len = 0;
        csql_buf_str(&b, "SELECT DISTINCT ");
        for (size_t k = 0; k < ncols; k++) {
            csql_buf_str(&b, k ? ", CAST(" : "CAST(");
            csql_buf_str(&b, cols[k]);
            csql_buf_str(&b, " AS VARCHAR)");
        }
        csql_buf_str(&b, " FROM __csql_copy ORDER BY ALL");
        rc = b.p ? query_texts(ctx, b.p, (int)ncols, combo_take, &combos, NULL) : 920;
        if (!rc && combos.failed) {
            rc = combos.failed;
            if (rc == 198)
                snprintf(ctx->error, sizeof(ctx->error), "%sa partition value contains a zero byte", prefix);
        }
    }
    if (!rc && !cp->overwrite) {
        rc = partition_folder(cp->path);
        if (rc == 602)
            snprintf(ctx->error, sizeof(ctx->error),
                     "%sfolder %s is not empty; add OVERWRITE_OR_IGNORE (saving(..., replace))", prefix, cp->path);
    }
    /* Write each partition to a sibling temporary. Group commit checks
     * destinations for aliases and publishes only after all writes succeed. */
    ctools_output *stages = NULL;
    ctools_output **group = NULL;
    if (!rc && combos.nrows) {
        stages = calloc(combos.nrows, sizeof(*stages));
        group = calloc(combos.nrows, sizeof(*group));
        if (!stages || !group) rc = 920;
    }
    for (size_t r = 0; !rc && r < combos.nrows; r++) {
        csql_buf dir = {0}, q = {0};
        copy_partition_dir(&dir, cp->path, cols, ncols, combos.vals + r * ncols);
        rc = !dir.p ? 920 : make_dirs(dir.p) == 0 ? 0 : 603;
        if (rc == 603) snprintf(ctx->error, sizeof(ctx->error), "%scould not make the folder %s", prefix, dir.p);
        csql_buf_str(&dir, "/data_0.dta");
        group[r] = &stages[r];
        if (!rc) rc = dir.p ? ctools_output_prepare(group[r], dir.p, cp->overwrite) : 920;
        if (!rc) {
            csql_buf_str(&q, "SELECT * EXCLUDE (");
            for (size_t k = 0; k < ncols; k++) {
                csql_buf_str(&q, k ? ", " : "");
                csql_buf_str(&q, cols[k]);
            }
            csql_buf_str(&q, ") FROM __csql_copy WHERE ");
            for (size_t k = 0; k < ncols; k++) {
                const char *v = combos.vals[r * ncols + k];
                csql_buf_str(&q, k ? " AND " : "");
                if (!v) {
                    csql_buf_str(&q, cols[k]);
                    csql_buf_str(&q, " IS NULL");
                } else {
                    csql_buf_str(&q, "CAST(");
                    csql_buf_str(&q, cols[k]);
                    csql_buf_str(&q, " AS VARCHAR) = ");
                    csql_buf_literal(&q, v);
                }
            }
            run_args none = {0};
            ctx->query_text = inner.p;
            ctx->query_len = inner.len;
            rc = q.p ? write_dta_query(ctx, q.p, group[r]->temporary, o, &none, prefix, rows) : 920;
        }
        csql_buf_free(&dir);
        csql_buf_free(&q);
    }
    if (!rc && combos.nrows) rc = ctools_output_commit_group(group, combos.nrows);
    if (stages)
        for (size_t r = 0; r < combos.nrows; r++) ctools_output_cleanup(&stages[r]);
    free(group);
    free(stages);
    for (size_t i = 0; i < combos.nrows * ncols; i++) free(combos.vals[i]);
    free(combos.vals);
    csql_exec_quiet(ctx, "DROP TABLE IF EXISTS temp.main.__csql_copy");
    ctx->query_text = NULL;
    csql_buf_free(&inner);
    csql_buf_free(&b);
    return rc;
}

/* ------------------------------------------------------------ saving() through COPY */

/* DuckDB's COPY moves its file into place in the statement's last task,
 * before a Break pressed during that task is seen. saving() therefore writes
 * through a temporary beside the file, published when the statement has ended
 * without a Break. Without one (a folder of partitions, a remote file, a
 * device or pipe, a directory that takes no temporary) COPY writes to the
 * destination itself. The empty temporary is removed at once, and only its
 * name used, so that no file pattern in the query finds it. */
static int copy_stage(ctools_output *stage, const char *path, const char *copyopts, csql_buf *sql)
{
    int staged = !strstr(copyopts, "PARTITION_BY");
#ifndef _WIN32
    struct stat st;
    if (staged && stat(path, &st) == 0 && !S_ISREG(st.st_mode)) staged = 0;
#endif
    if (staged) {
        int rc = ctools_output_prepare(stage, path, true);
        if (rc == 920) return 920;
        staged = rc == 0;
    }
    if (staged) ctools_remove(stage->temporary);
    return csql_buf_literal(sql, staged ? stage->temporary : path);
}

static int copy_publish(csql_ctx *ctx, ctools_output *stage)
{
    int rc = stage->temporary ? ctools_output_commit(stage) : 0;
    if (rc)
        snprintf(ctx->error, sizeof(ctx->error),
                 rc == 608 ? "file %s is read-only; cannot be modified" : "could not write %s", stage->destination);
    return rc;
}

/* ------------------------------------------------------------ explain */

/* Text for SF_display: braces as SMCL characters. 0 or 920. */
static int display_plain(const char *text, size_t len)
{
    const char *p = text, *end = text + len;
    int rc = 0;
    while (p < end && !rc) {
        const char *nl = memchr(p, '\n', (size_t)(end - p));
        size_t n = nl ? (size_t)(nl - p) : (size_t)(end - p);
        csql_buf b = {0};
        csql_buf_str(&b, "{txt}");
        for (size_t i = 0; i < n; i++) {
            if (p[i] == '{') csql_buf_str(&b, "{c -(}");
            else if (p[i] == '}') csql_buf_str(&b, "{c )-}");
            else if (p[i] != '\r') csql_buf_add(&b, p + i, 1);
        }
        csql_buf_str(&b, "\n");
        if (b.p) SF_display(b.p);
        else rc = 920;
        csql_buf_free(&b);
        p = nl ? nl + 1 : end;
    }
    return rc;
}

static void explain_row(void *arg, char **t, size_t *l, int n)
{
    int *rc = arg;
    if (n >= 2 && t[1] && !*rc) *rc = display_plain(t[1], l[1]);
}

/* Whether a statement starts as a query does (after its comments). */
static int sql_is_query(const char *sql, size_t len)
{
    static const char *const words[] = {"PIVOT", "PIVOT_WIDER", "FROM", "SELECT", "WITH"};
    const char *p = sql, *end = sql + len;
    for (;;) {
        while (p < end && (*p == ' ' || *p == '\t' || *p == '\n' || *p == '\r' || *p == '(')) p++;
        if (end - p >= 2 && p[0] == '-' && p[1] == '-') {
            while (p < end && *p != '\n') p++;
        } else if (end - p >= 2 && p[0] == '/' && p[1] == '*') {
            for (p += 2; p < end && !(p[-1] == '*' && p[0] == '/' && p - sql > 2); p++) {}
            if (p < end) p++;
        } else break;
    }
    char word[16];
    size_t n = 0;
    while (p + n < end && word_char(p[n]) && n + 1 < sizeof(word)) word[n] = p[n], n++;
    word[n] = '\0';
    for (size_t i = 0; i < sizeof(words) / sizeof(words[0]); i++)
        if (csql_name_eq_ci(word, words[i])) return 1;
    return 0;
}

/* The rows of a dynamic PIVOT, in the table __csql_pivot: 0, -1 when sql is
 * no query a table can be made from, or an error. */
#define PIVOT_QUERY "SELECT * FROM temp.main.__csql_pivot"
static int pivot_table(csql_ctx *ctx, const char *sql, size_t len, const run_args *a, const char *prefix)
{
    csql_buf b = {0};
    duckdb_prepared_statement stmt = NULL;
    duckdb_result res;
    csql_buf_str(&b, "CREATE OR REPLACE TEMP TABLE __csql_pivot AS ");
    csql_buf_add(&b, sql, len);
    int rc = b.p ? prepare_bound(ctx, b.p, a, prefix, &stmt) : 920;
    csql_buf_free(&b);
    if (rc) return rc == 198 ? -1 : rc;
    rc = csql_execute(ctx, stmt, 0, &res);
    DK(destroy_prepare)(&stmt);
    if (!rc) DK(destroy_result)(&res);
    return rc;
}

static int csql_run(const char *args)
{
    csql_ctx *ctx = &g_ctx;
    run_opts o;
    run_locals l = {0};
    run_args av = {0};
    db_use dbu = {0};
    char savedmem[256] = "";
    int rc = 0;
    double t0 = ctools_timer_seconds(), t_setup = 0, t_ran = 0;
    duckdb_extracted_statements ext = NULL;
    char *sql = NULL, *copyopts = NULL;
    size_t *st_s = NULL, *st_e = NULL, nranges = 0;
    int64_t nrows = 0, ncols = 0, changed = -1;
    int pivoted = 0;
    ctools_output stage = {0};
    char msg[4400] = "";

    parse_run_opts(args, &o);
    if (!read_locals(&l) || !(copyopts = csql_local("__csql_copyopts"))) {
        free_locals(&l);
        free(copyopts);
        return csql_fail("out of memory", 920);
    }
    /* a result an earlier run left for a store that never came */
    csql_store_free();
    csql_dta_close_all();
    sql = read_text(l.sqlfile, msg, sizeof(msg));
    if (!sql) {
        free_locals(&l);
        free(copyopts);
        return csql_fail(msg, read_text_rc(msg));
    }

    ctx_begin(ctx, o.datetime, o.verbose);
    ctx->progress = o.progress;
    csql_test_break_begin(ctx);
    ctx->no_cancel = 1;
    rc = read_args(l.args, &av);
    if (rc) goto done;
    rc = session_begin(ctx, &l);
    if (rc) goto done;
    if (l.meta[0] && (rc = read_stata_meta(ctx, l.meta, ctools_parse_bool_option(args, "if"), l.vars)) != 0)
        goto done;
    /* DuckDB may join its workers while reporting an error. A worker
     * waiting for the host's strL service would deadlock that join. */
    for (size_t j = 0; ctx->stata && j < ctx->stata->nvars; j++) {
        if (ctx->stata->vars[j].type != CTOOLS_DTA_CODE_STRL) continue;
        ctx->threads = 1;
        rc = csql_exec_sql(ctx, "SET threads = 1");
        if (rc) goto done;
        sess.threads = 1;
        break;
    }
    {
        int k = 0;
        for (csql_source *s = sess.frames; s; s = s->next) s->used = 1, s->order = 1000000 + k++;
        ctx->frames = sess.frames;
    }
    rc = memory_set(ctx, l.memory, savedmem, sizeof(savedmem));
    if (rc) goto done;
    if (l.database[0] && (rc = database_use(ctx, l.database, o.readonly, &dbu)) != 0) goto done;
    rc = make_views(ctx, &l, sql);
    if (rc || (rc = csql_setup_done(ctx)) != 0) goto done;
    reset_used(ctx);
    t_setup = ctools_timer_seconds();

    idx_t nstmt = DK(extract_statements)(ctx->con, sql, &ext);
    if (nstmt == 0) {
        const char *e = ext ? DK(extract_statements_error)(ext) : NULL;
        snprintf(ctx->error, sizeof(ctx->error), "%s", e && *e ? e : "the query has no SQL statement");
        rc = csql_fail(ctx->error, 198);
        goto done;
    }
    /* each statement's text, when csql's splitter agrees with DuckDB's */
    st_s = calloc((size_t)nstmt, sizeof(size_t));
    st_e = calloc((size_t)nstmt, sizeof(size_t));
    if (st_s && st_e) nranges = csql_sql_statements(sql, st_s, st_e, (size_t)nstmt);
    if (nranges != (size_t)nstmt) nranges = 0;

    for (idx_t i = 0; i < nstmt && !rc; i++) {
        int last = i + 1 == nstmt;
        duckdb_prepared_statement stmt = NULL;
        int binds_before = ctx->stata_binds;
        char prefix[64] = "";
        if (nstmt > 1) snprintf(prefix, sizeof(prefix), "statement %llu: ", (unsigned long long)i + 1);

        /* COPY ... TO 'file.dta': csql writes it */
        if (nranges) {
            csql_copy_stmt cp;
            if (csql_sql_copy(sql, st_s[i], st_e[i], &cp) && is_dta_copy(&cp)) {
                int64_t nr = 0;
                if (last && o.labels) rc = load_parquet_meta(ctx, sql, l.usingf);
                rc = rc ? rc : copy_dta(ctx, sql, &cp, &o, &av, prefix, &nr);
                if (rc) {
                    csql_fail(rc == 920 ? "out of memory" : ctx->error, rc);
                    break;
                }
                if (last) {
                    changed = nr;
                    if (l.out[0] || o.store || o.explain) {
                        rc = csql_fail("the last statement returns no rows", 198);
                    } else {
                        char text[128];
                        snprintf(text, sizeof(text), "{txt}(%lld row%s copied)\n", (long long)nr, nr == 1 ? "" : "s");
                        SF_display(text);
                    }
                }
                continue;
            }
        }
        /* labels from Parquet files the script names, for the result */
        if (last && o.labels && (rc = load_parquet_meta(ctx, sql, l.usingf)) != 0) {
            csql_fail("out of memory", rc);
            break;
        }

        if (DK(prepare_extracted_statement)(ctx->con, ext, i, &stmt) != DuckDBSuccess) {
            const char *e = stmt ? DK(prepare_error)(stmt) : NULL;
            snprintf(ctx->error, sizeof(ctx->error), "%s%s", prefix, e && *e ? e : "invalid statement");
            DK(destroy_prepare)(&stmt);
            rc = csql_fail(ctx->error, sql_error_rc(ctx));
            break;
        }
        if ((rc = bind_args(ctx, stmt, &av, prefix)) != 0) {
            DK(destroy_prepare)(&stmt);
            csql_fail(ctx->error, rc);
            break;
        }
        if (!last) {
            duckdb_result res;
            rc = csql_execute(ctx, stmt, 0, &res);
            DK(destroy_prepare)(&stmt);
            if (rc) {
                char text[2200];
                snprintf(text, sizeof(text), "%s%s", prefix, ctx->error);
                csql_fail(text, rc);
            } else {
                DK(destroy_result)(&res);
            }
            continue;
        }

        /* the last statement: its rows go to the destination */
        duckdb_statement_type stype = DK(prepared_statement_type)(stmt);
        size_t s0 = 0, s1 = 0;
        int have_text = nranges ? (s0 = st_s[i], s1 = st_e[i], 1) : csql_sql_last_statement(sql, &s0, &s1) == 0;
        ctx->query_text = have_text ? sql + s0 : NULL;
        ctx->query_len = have_text ? s1 - s0 : 0;
        csql_buf alt = {0};

        /* explain: EXPLAIN ANALYZE, and its profile listed */
        if (o.explain) {
            DK(destroy_prepare)(&stmt);
            if (!have_text) {
                rc = csql_fail("explain: the last statement's text was not found", 198);
                break;
            }
            csql_buf_str(&alt, "EXPLAIN ANALYZE ");
            csql_buf_add(&alt, sql + s0, s1 - s0);
            int shown_rc = 0;
            rc = alt.p ? query_texts(ctx, alt.p, 2, explain_row, &shown_rc, &av) : 920;
            csql_buf_free(&alt);
            rc = rc ? rc : shown_rc;
            if (rc) csql_fail(rc == 920 ? "out of memory" : ctx->error[0] ? ctx->error : "explain failed", rc);
            continue;
        }
        const char *q = have_text ? sql + s0 : NULL;
        size_t qlen = have_text ? s1 - s0 : 0;
        if (stype == DUCKDB_STATEMENT_TYPE_MULTI && have_text && sql_is_query(q, qlen)) {
            /* A PIVOT without a list of values expands into several statements,
             * which COPY does not take and whose columns are not known: the
             * query then reads its rows, kept in a temporary table. The COPY
             * of copy=dta makes a table itself. Any other statement (WITH ...
             * INSERT) makes no table and runs as it is. */
            pivoted = 1;
            rc = strcmp(o.copy, "dta") ? pivot_table(ctx, q, qlen, &av, prefix) : 0;
            if (rc >= 0) stype = DUCKDB_STATEMENT_TYPE_SELECT;
            if (rc == 0 && strcmp(o.copy, "dta")) {
                DK(destroy_prepare)(&stmt);
                q = PIVOT_QUERY;
                qlen = strlen(q);
                rc = prepare_bound(ctx, q, &av, prefix, &stmt);
            }
            if (rc > 0) {
                DK(destroy_prepare)(&stmt);
                csql_fail(rc == 920 ? "out of memory" : ctx->error, rc);
                break;
            }
            rc = 0;
        }
        if (o.copy[0] && (stype != DUCKDB_STATEMENT_TYPE_SELECT || !have_text)) {
            DK(destroy_prepare)(&stmt);
            rc = csql_fail("saving() needs a query: the last statement must return rows", 198);
            break;
        }
        /* r(k) counts the query's columns; COPY itself returns none */
        if (o.copy[0] && DK(prepared_statement_column_count))
            ncols = (int64_t)DK(prepared_statement_column_count)(stmt);
        /* saving(file.dta, partition()): COPY ... TO through csql's writer */
        if (!strcmp(o.copy, "dta")) {
            csql_buf cs = {0};
            csql_copy_stmt cp;
            int64_t nr = 0;
            DK(destroy_prepare)(&stmt);
            csql_buf_str(&cs, "COPY (");
            csql_buf_add(&cs, q, qlen);
            csql_buf_str(&cs, "\n) TO ");
            csql_buf_literal(&cs, l.out);
            csql_buf_str(&cs, " (FORMAT dta");
            if (copyopts[0]) {
                csql_buf_str(&cs, ", ");
                csql_buf_str(&cs, copyopts);
            }
            csql_buf_str(&cs, ")");
            if (!cs.p) rc = 920;
            else if (!csql_sql_copy(cs.p, 0, cs.len, &cp)) rc = 198;
            else rc = copy_dta(ctx, cs.p, &cp, &o, &av, prefix, &nr);
            if (rc) csql_fail(rc == 920 ? "out of memory" : ctx->error[0] ? ctx->error : "could not save the result", rc);
            csql_buf_free(&cs);
            nrows = nr;
            continue;
        }
        if (o.copy[0]) {
            csql_buf_str(&alt, "COPY (");
            csql_buf_add(&alt, q, qlen);
            csql_buf_str(&alt, "\n) TO ");
            rc = copy_stage(&stage, l.out, copyopts, &alt);
            csql_buf_str(&alt, " (FORMAT ");
            csql_buf_str(&alt, o.copy);
            /* what DuckDB would have read off the file's own name */
            if (stage.temporary && has_suffix(l.out, ".gz") && !strstr(copyopts, "COMPRESSION"))
                csql_buf_str(&alt, ", COMPRESSION gzip");
            if (!strcmp(o.copy, "parquet")) {
                /* the Stata description, in parqit's keys */
                csql_buf kv = {0};
                rc = rc ? rc : csql_parquet_kv(ctx, stmt, o.labels, &kv);
                if (!rc && kv.p) {
                    csql_buf_str(&alt, ", ");
                    csql_buf_add(&alt, kv.p, kv.len);
                }
                csql_buf_free(&kv);
            }
            if (copyopts[0]) {
                csql_buf_str(&alt, ", ");
                csql_buf_str(&alt, copyopts);
            }
            csql_buf_str(&alt, ")");
            if (rc || !alt.p) {
                DK(destroy_prepare)(&stmt);
                csql_buf_free(&alt);
                rc = csql_fail("out of memory", 920);
                break;
            }
        } else if (stype == DUCKDB_STATEMENT_TYPE_SELECT && have_text) {
            int casts = wrap_bound_casts(ctx, stmt, q, qlen, &av, &alt);
            if (casts < 0) {
                DK(destroy_prepare)(&stmt);
                rc = atomic_load(&ctx->cancelled) ? 1 : -casts;
                csql_fail(rc == 920 ? "out of memory" : ctx->error, rc);
                break;
            }
        }
        if (alt.len) {
            DK(destroy_prepare)(&stmt);
            binds_before = ctx->stata_binds;
            rc = prepare_bound(ctx, alt.p, &av, prefix, &stmt);
            if (rc) {
                csql_buf_free(&alt);
                csql_fail(ctx->error, rc);
                break;
            }
        }
        csql_buf_free(&alt);
        /* Rows for Stata: a materialized result (built by every thread),
         * read chunk by chunk, so DuckDB's copy is the only one. A listing
         * streams: it keeps only the rows it shows. A streaming result has
         * the Stata thread wait inside DuckDB, so strL reads from the data
         * in memory, which need that thread, rule it out. A store keeps the
         * materialized result for the store call. */
        int strl_mem = 0;
        if (ctx->stata && ctx->stata_binds != binds_before)
            for (size_t j = 0; j < ctx->stata->nvars && !strl_mem; j++)
                strl_mem = ctx->stata->vars[j].type == CTOOLS_DTA_CODE_STRL;
        int random_ok = DK(result_get_chunk) && DK(result_chunk_count);
        if (o.store && !random_ok) {
            DK(destroy_prepare)(&stmt);
            rc = csql_fail("storing into the data needs DuckDB 1.1 or later (duckdb_result_get_chunk)", 198);
            break;
        }
        int streaming = !o.copy[0] && !o.store && !strl_mem && (o.matrix || !l.out[0] || !random_ok);
        duckdb_result res;
        rc = csql_execute(ctx, stmt, streaming, &res);
        DK(destroy_prepare)(&stmt);
        if (rc) {
            char text[2200];
            snprintf(text, sizeof(text), "%s%s", prefix, ctx->error);
            csql_fail(text, rc);
            break;
        }
        duckdb_result_type rt = DK(result_return_type)(res);
        if (o.copy[0] || rt != DUCKDB_RESULT_TYPE_QUERY_RESULT) {
            const int64_t affected = (int64_t)DK(rows_changed)(&res);
            if (!o.copy[0] && rt == DUCKDB_RESULT_TYPE_CHANGED_ROWS) changed = affected;
            if (!o.copy[0] && l.out[0]) {
                rc = csql_fail(o.store ? "the last statement returns no rows to store"
                               : o.matrix ? "the last statement returns no rows for matrix()"
                                          : "the last statement returns no rows to load",
                               198);
            } else if (o.copy[0]) {
                nrows = affected; /* the ado reports the file */
            } else if (changed >= 0) {
                char text[128];
                snprintf(text, sizeof(text), "{txt}(%lld row%s changed)\n", (long long)changed, changed == 1 ? "" : "s");
                SF_display(text);
            }
            DK(destroy_result)(&res);
            if (!rc && (rc = copy_publish(ctx, &stage)) != 0) csql_fail(ctx->error, rc);
            continue;
        }
        /* rows of RETURNING: the table has changed, too late for a Break */
        if (stype == DUCKDB_STATEMENT_TYPE_INSERT || stype == DUCKDB_STATEMENT_TYPE_UPDATE ||
            stype == DUCKDB_STATEMENT_TYPE_DELETE || stype == DUCKDB_STATEMENT_TYPE_MERGE_INTO)
            ctx->no_cancel = 1;
        csql_out_opts out = {0};
        out.mode = o.store ? CSQL_OUT_STORE : o.matrix ? CSQL_OUT_MATRIX : l.out[0] ? CSQL_OUT_DTA : CSQL_OUT_DISPLAY;
        out.path = l.out;
        out.temporary = ctools_parse_bool_option(args, "temporary");
        out.labels = o.labels;
        out.rows = o.rows;
        out.linesize = o.linesize;
        out.strl_min = o.strl;
        out.replace = o.store == 2;
        out.vlnames = l.vlnames;
        out.firstrow = o.firstrow;
        out.maxrows = o.maxrows;
        ctx->error[0] = '\0';
        rc = csql_result_output(ctx, &res, streaming, &out, &nrows, &ncols);
        /* Once the plan owns the result, even a later first-row error
         * releases it via csql_store_free(), exactly once. */
        if (!(o.store && csql_store_pending())) DK(destroy_result)(&res);
        if (rc) {
            if (rc == 1 && !ctx->error[0]) snprintf(ctx->error, sizeof(ctx->error), "--Break--");
            if (rc != 1 || ctx->error[0])
                csql_fail(ctx->error[0] ? ctx->error : rc == 920 ? "out of memory" : "could not store the result", rc);
        }
    }
    if (o.verbose)
        t_ran = ctools_timer_seconds();

done:
    if (!rc && atomic_load(&ctx->cancelled)) rc = 1;
    ctx->query_text = NULL;
    if (ext) DK(destroy_extracted)(&ext);
    if (sess.open) {
        if (rc) session_after_error(ctx, rc);
    }
    /* after the rollback: DuckDB has closed the file */
    ctools_output_cleanup(&stage);
    if (sess.open) {
        if (pivoted) csql_exec_quiet(ctx, "DROP TABLE IF EXISTS temp.main.__csql_pivot");
        database_done(ctx, &dbu);
        memory_restore(ctx, savedmem);
        if (l.curframe[0] && sess.frames_db) {
            csql_buf b = {0};
            csql_buf_str(&b, "DROP VIEW IF EXISTS frames.main.");
            csql_buf_ident(&b, l.curframe);
            if (b.p) csql_exec_quiet(ctx, b.p);
            csql_buf_free(&b);
        }
        frames_drop(ctx);
    } else {
        frames_free();
    }
    /* a kept result may hold strings of a mapped .dta: unmap with it */
    if (!csql_store_pending()) csql_dta_close_all();
    ctx_end(ctx);
    free(sql);
    free(copyopts);
    free(st_s);
    free(st_e);
    free_args(&av);
    free_locals(&l);
    if (!rc) {
        char text[64];
        SF_scal_save("__csql_N", (double)nrows);
        SF_scal_save("__csql_k", (double)ncols);
        SF_scal_save("__csql_changed", changed >= 0 ? (double)changed : SV_missval);
        snprintf(text, sizeof(text), "%s", csql_db.version);
        SF_macro_save("_csql_version", text);
        /* verbose: the phase times in seconds, the .dta size and the
         * threads, which the wrapper shows and drops; the total last, as
         * the wrapper looks for it */
        if (o.verbose) {
            double end = ctools_timer_seconds();
            double output = ctx->t_fetch + ctx->t_types + ctx->t_write + ctx->t_display;
            SF_scal_save("_csql_time_setup", t_setup - t0);
            SF_scal_save("_csql_time_query", t_ran - t_setup - output);
            SF_scal_save("_csql_time_fetch", ctx->t_fetch);
            SF_scal_save("_csql_time_types", ctx->t_types);
            SF_scal_save("_csql_time_write", ctx->t_write);
            SF_scal_save("_csql_time_display", ctx->t_display);
            SF_scal_save("_csql_time_cleanup", end - t_ran);
            SF_scal_save("_csql_dta_mb", ctx->dta_bytes / 1e6);
            SF_scal_save("_csql_duckdb_threads", (double)ctx->threads);
            SF_scal_save("_csql_threads_max", (double)ctools_get_max_threads());
            SF_scal_save("_csql_openmp_enabled", (double)CTOOLS_OPENMP_ENABLED);
            SF_scal_save("_csql_time_total", end - t0);
        }
    } else {
        csql_store_free();
    }
    return rc;
}

/* ------------------------------------------------------------ frames */

/* csql frame: copy the current frame (the data passed to the plugin) into
 * table frames.<name> of the session, for the run that follows. */
static int csql_frame(const char *args)
{
    csql_ctx *ctx = &g_ctx;
    run_opts o;
    run_locals l = {0};
    char savedmem[256] = "";
    int rc;
    parse_run_opts(args, &o);
    if (!read_locals(&l)) {
        free_locals(&l);
        return csql_fail("out of memory", 920);
    }
    if (!l.frame[0] || !l.meta[0]) {
        free_locals(&l);
        return csql_fail("frame: no frame name or description", 198);
    }
    csql_store_free();
    csql_dta_close_all();
    ctx_begin(ctx, o.datetime, 0);
    ctx->no_cancel = 1;
    rc = session_begin(ctx, &l);
    if (!rc && ctools_parse_bool_option(args, "first")) frames_drop(ctx);
    if (!rc) rc = read_stata_meta(ctx, l.meta, 0, "");
    for (size_t j = 0; !rc && ctx->stata && j < ctx->stata->nvars; j++) {
        if (ctx->stata->vars[j].type != CTOOLS_DTA_CODE_STRL) continue;
        ctx->threads = 1;
        rc = csql_exec_sql(ctx, "SET threads = 1");
        if (!rc) sess.threads = 1;
        break;
    }
    if (!rc) rc = memory_set(ctx, l.memory, savedmem, sizeof(savedmem));
    if (!rc) rc = frames_attach(ctx);
    if (!rc) rc = csql_setup_done(ctx);
    if (!rc) {
        csql_buf b = {0};
        csql_buf_str(&b, "CREATE OR REPLACE TABLE frames.main.");
        csql_buf_ident(&b, l.frame);
        csql_buf_str(&b, " AS SELECT * FROM __csql_stata()");
        rc = b.p ? csql_exec_sql(ctx, b.p) : 920;
        csql_buf_free(&b);
        if (rc) {
            char text[2400];
            snprintf(text, sizeof(text), "could not copy frame %s: %s", l.frame, ctx->error);
            csql_fail(text, rc);
            session_after_error(ctx, rc);
        }
    }
    if (!rc) {
        /* its description stays with the session, for labels */
        csql_source **pp = &sess.frames;
        while (*pp) {
            if (!strcmp((*pp)->origin, l.frame)) {
                csql_source *n = (*pp)->next;
                csql_source_free(*pp);
                *pp = n;
            } else {
                pp = &(*pp)->next;
            }
        }
        csql_source *s = ctx->stata;
        ctx->sources = s->next;
        snprintf(s->origin, sizeof(s->origin), "%s", l.frame);
        s->next = sess.frames;
        sess.frames = s;
        ctx->stata = NULL;
    }
    if (sess.open) memory_restore(ctx, savedmem);
    csql_dta_close_all();
    ctx_end(ctx);
    free_locals(&l);
    return rc;
}

/* ------------------------------------------------------------ entry */

ST_retcode csql_main(const char *args)
{
    char op[32] = "";
    char msg[4400] = "";
    sscanf(args ? args : "", "%31s", op);
    /* a test deadline lasts one run */
    g_ctx.test_break_at = 0;
    if (!strcmp(op, "run")) return csql_run(args + 3);
    if (!strcmp(op, "frame")) return csql_frame(args + 5);
    if (!strcmp(op, "discard")) {
        /* after an error in the ado: the frames copied in, a result kept
         * for a store */
        csql_store_free();
        csql_dta_close_all();
        if (sess.open) {
            ctx_begin(&g_ctx, 1, 0);
            frames_drop(&g_ctx);
            ctx_end(&g_ctx);
        }
        return 0;
    }
    if (!strcmp(op, "store")) {
        char *strl = csql_local("__csql_strlfile");
        int nstrl = 0, rc;
        if (!strl) return csql_fail("out of memory", 920);
        if (!csql_store_pending() || !sess.open) {
            free(strl);
            return csql_fail("there is no result to store", 198);
        }
        ctx_begin(&g_ctx, 1, 0);
        g_ctx.error[0] = '\0';
        rc = csql_store_values(&g_ctx, strl, &nstrl);
        if (rc) csql_fail(g_ctx.error[0] ? g_ctx.error : "could not store the result", rc);
        csql_store_free();
        csql_dta_close_all();
        ctx_end(&g_ctx);
        free(strl);
        if (!rc) {
            char text[32];
            snprintf(text, sizeof(text), "%d", nstrl);
            SF_macro_save("_csql_nstrl", text);
        }
        return rc;
    }
    if (!strcmp(op, "close")) {
        char dir[4200];
        int was = sess.open;
        snprintf(dir, sizeof(dir), "%s", was && sess.tempdir_own ? sess.tempdir : "");
        if (was) session_close();
        sess.tempdir[0] = '\0';
        SF_macro_save("_csql_tempdir", dir);
        SF_macro_save("_csql_closed", was ? "1" : "0");
        return 0;
    }
    if (!strcmp(op, "version")) {
        char *lib = csql_local("__csql_lib");
        csql_api active = csql_db;
        int rc = lib ? csql_api_load(lib, msg, sizeof(msg)) : 920;
        char version[64];
        snprintf(version, sizeof(version), "%s", csql_db.version);
        if (sess.open) csql_db = active;
        free(lib);
        if (rc) return csql_fail(msg[0] ? msg : "out of memory", rc);
        SF_macro_save("_csql_version", version);
        SF_macro_save("_csql_session", sess.open ? "1" : "0");
        return 0;
    }
    if (!strcmp(op, "install")) {
        char *archive = csql_local("__csql_archive"), *sha = csql_local("__csql_sha256");
        char *member = csql_local("__csql_member"), *dest = csql_local("__csql_dest");
        int rc = archive && sha && member && dest ? csql_install_extract(archive, sha, member, dest, msg, sizeof(msg)) : 920;
        free(archive), free(sha), free(member), free(dest);
        if (rc) return csql_fail(msg[0] ? msg : "out of memory", rc);
        return 0;
    }
    return csql_fail("unknown subcommand", 198);
}
