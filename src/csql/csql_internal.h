#ifndef CSQL_INTERNAL_H
#define CSQL_INTERNAL_H
/*
 * csql internals: the first plugin call of a Stata session opens an
 * in-memory DuckDB database (the session) and registers the Stata dataset
 * and the .dta reader as table functions; every call then runs its SQL
 * script there and sends the last statement's rows to a .dta file (which
 * the ado loads with use), another file, the screen, or back into the data
 * in memory by observation number. The session keeps its tables, views,
 * settings and attached databases until csql, close. Between calls DuckDB's
 * worker threads wait idle; nothing of the data in memory or of a .dta file
 * is kept (both are read again by the next statement that names them).
 *
 * Threads: DuckDB runs the query on its own worker threads and on the Stata
 * thread that called the plugin. Worker threads read numeric and str#
 * variables through the SPI, as ctools' loaders do; strL values are read
 * only on the Stata thread, which serves requests from the workers while it
 * waits for the query (csql_service_*).
 */
#include <stddef.h>
#include <stdint.h>
#include <pthread.h>
#include <stdatomic.h>

#include "csql/csql_api.h"
#include "formats/ctools_dta_schema.h"

#define DK(fn) (csql_db.duckdb_##fn)

#define CSQL_NAME_BYTES CTOOLS_DTA_NAME_BYTES
#define CSQL_FORMAT_BYTES CTOOLS_DTA_FORMAT_BYTES
#define CSQL_LABEL_BYTES CTOOLS_DTA_LABEL_BYTES
#define CSQL_STR_MAX 2045

/* Stata missing (.) as stored in a double; every value from 2^1023 up is
 * missing (.a to .z follow .), as is any NaN. */
#define CSQL_MISSING_BITS UINT64_C(0x7FE0000000000000)
static inline int csql_is_missing(double z) { return !(z < 8.98846567431157954e307); }
double csql_missing(void);

/* Stata's date origin is 1960-01-01, DuckDB's 1970-01-01. */
#define CSQL_DAYS_1960_1970 3653
#define CSQL_MS_1960_1970 INT64_C(315619200000)

/* ------------------------------------------------------------ metadata */

/* A value label: n (value, text) pairs. */
typedef struct
{
    char name[CSQL_NAME_BYTES];
    size_t n;
    int32_t *values;
    char **texts;
} csql_vlabel;

/* What Stata knows about a variable beyond its values. */
typedef struct
{
    char name[CSQL_NAME_BYTES];
    /* the column name SQL sees: name, or name_2, name_3 ... for a variable
     * whose name differs from an earlier one only in case (SQL names are
     * not case-sensitive) */
    char sqlname[CSQL_NAME_BYTES + 8];
    uint16_t type; /* CTOOLS_DTA_CODE_* or a str# width */
    char format[CSQL_FORMAT_BYTES];
    char vlabel[CSQL_NAME_BYTES];
    char label[CSQL_LABEL_BYTES];
} csql_meta_var;

/* A characteristic: owner "_dta" (the dataset) or a variable name. Notes
 * are characteristics (note0 holds their count, note1... the texts). */
typedef struct
{
    char owner[CSQL_NAME_BYTES];
    char name[CSQL_NAME_BYTES];
    char *text;
} csql_char;

/* A dataset whose variables a query may pass through: the data in memory, a
 * .dta file, a frame, or a Parquet file with Stata metadata. Results take
 * labels and formats from the first source that was read and has a
 * variable of the same name, and the data label and the dataset's
 * characteristics of the first source read. */
typedef struct csql_source
{
    char origin[4096]; /* "stata", the path, or the frame name */
    size_t nvars;
    csql_meta_var *vars;
    size_t nlabels;
    csql_vlabel *labels;
    char *datalabel; /* NULL for none */
    size_t nchars;
    csql_char *chars;
    int used; /* bound by a statement of this call */
    int order; /* position among used sources */
    struct csql_source *next;
} csql_source;

void csql_source_free(csql_source *s);
const csql_vlabel *csql_source_label(const csql_source *s, const char *name);
/* Add a characteristic (lengths in bytes); 0 or 920. */
int csql_source_add_char(csql_source *s, const char *owner, size_t olen, const char *name, size_t nlen,
                         const char *text, size_t tlen);
/* Set the data label; 0 or 920. */
int csql_source_set_datalabel(csql_source *s, const char *text, size_t len);

/* How a Stata numeric variable reads in SQL, from its storage type and
 * display format: DATE for %td, TIMESTAMP for %tc, else by storage type. */
typedef enum
{
    CSQL_MAP_TINYINT = 1,
    CSQL_MAP_SMALLINT,
    CSQL_MAP_INTEGER,
    CSQL_MAP_FLOAT,
    CSQL_MAP_DOUBLE,
    CSQL_MAP_DATE,
    CSQL_MAP_TIMESTAMP,
    CSQL_MAP_VARCHAR,
    CSQL_MAP_BIGINT, /* _n of stata_n */
    CSQL_MAP_DATE_M, /* %tm, %tq, %th, %tw periods read as the DATE they start on */
    CSQL_MAP_DATE_Q,
    CSQL_MAP_DATE_H,
    CSQL_MAP_DATE_W
} csql_map;

csql_map csql_map_stata_var(uint16_t type, const char *format, int datetime);
duckdb_logical_type csql_map_logical(csql_map m);
/* Store a Stata double z (not missing) into a DuckDB vector slot. *invalid:
 * 0; 1 for a fractional day or period, 2 for a date DuckDB cannot hold,
 * neither of them stored. */
void csql_map_store(csql_map m, void *data, size_t row, double z, int *invalid);

/* ------------------------------------------------------------ context */

/* A request from a worker for strL values, served by the Stata thread. */
typedef struct
{
    int var;        /* 1-based plugin variable */
    int64_t row0;   /* first 1-based observation */
    size_t n;       /* observations */
    duckdb_vector out;
    int rc;
    int done;
} csql_strl_request;

typedef struct csql_ctx
{
    duckdb_database db;
    duckdb_connection con;
    uint64_t main_thread;
    int threads;
    int datetime;  /* map %td/%tc variables to DATE/TIMESTAMP */
    int verbose;

    /* The data in memory: plugin variables 1..k, observations 1..N. The
     * table stata has stata_nobs rows: observation stata_obs[r] (1-based)
     * for row r with if, else stata_offset + r + 1, and the columns of
     * the variables stata_cols[] (0-based plugin variables; all when
     * NULL). stata_N is _N. */
    csql_source *stata;
    int64_t stata_nobs, stata_N, stata_offset;
    int32_t *stata_obs;
    int *stata_cols;
    size_t stata_ncols;
    int stata_binds; /* times a statement bound __csql_stata */

    /* Sources registered (the data in memory and every .dta opened). */
    csql_source *sources;
    int nused;
    /* Parquet files with Stata metadata the script names (owned by the
     * call), then frames copied into the session for this run (owned by
     * the session): results take labels from them after the sources above. */
    csql_source *files;
    csql_source *frames;
    int no_cancel; /* set-up and cleanup statements: do not poll for Break */
    /* tests: the time (ctools_timer_seconds) from which the call acts as if
     * Break had been pressed; 0 for none. Set from the global
     * CTOOLS_csql_test_break (milliseconds after the call starts). */
    double test_break_at;
    int progress;  /* show the progress of long statements */
    /* The statement whose rows are the result (not NUL-terminated), and the
     * DuckDB version: the result's characteristics csql_query, csql_duckdb */
    const char *query_text;
    size_t query_len;

    /* strL service */
    pthread_mutex_t lock;
    pthread_cond_t wake;  /* the Stata thread waits here */
    pthread_cond_t served;
    csql_strl_request *pending;
    int waiting_workers;
    atomic_int cancelled;
    /* 610 once a .dta file read by this call proved to be damaged or no
     * Stata dataset; an error of DuckDB's then returns it instead of 198 */
    atomic_int source_rc;
    int service_ready;

    /* worker threads for decoding batches (csql_scan.c) */
    void *pool;
    int pool_failed;

    /* verbose: seconds csql_result_output spends fetching the rows, finding
     * the column types, writing the .dta and showing the rows, and the size
     * of the .dta it writes (csql_run saves them for the wrapper) */
    double t_fetch, t_types, t_write, t_display, dta_bytes;

    char error[2048];
} csql_ctx;

uint64_t csql_thread_id(void);
/* Break: pressed (polled on the Stata thread), or the test deadline passed */
int csql_break_requested(const csql_ctx *ctx);
int csql_on_main(const csql_ctx *ctx);

/* Ask the Stata thread for strL values (from a worker), or read them
 * directly (on the Stata thread). Returns 0 or a Stata return code. */
int csql_read_strls(csql_ctx *ctx, int var, int64_t row0, size_t n, duckdb_vector out);
/* The Stata thread: serve one pending request, if any. */
void csql_service_once(csql_ctx *ctx);

/* ------------------------------------------------------------ modules */

/* csql_meta.c: the ado's description of the data in memory. */
int csql_meta_read(const char *path, csql_source **out, char *msg, size_t cap);
/* "byte", "str12", "strL", ... as a .dta type code; 0 when invalid. */
uint16_t csql_meta_type_code(const char *type, size_t len);

/* csql_stata_scan.c: table function __csql_stata(). */
int csql_stata_register(csql_ctx *ctx);

/* csql_info.c: __csql_stata_vars(), __csql_stata_labels(), __csql_stata_chars(). */
int csql_info_register(csql_ctx *ctx);

/* csql_stata_fn.c: Stata's date arithmetic and its functions in SQL. Days
 * of csql_days_from_civil count from 1970-01-01; a Stata day number from
 * 1960-01-01; a period ('m', 'q', 'h', 'w') from 1960's first. */
void csql_civil_from_days(int64_t z, int64_t *y, unsigned *m, unsigned *d);
int64_t csql_days_from_civil(int64_t y, unsigned m, unsigned d);
int64_t csql_period_of_day(int64_t stata_day, char period);
int64_t csql_day_of_period(int64_t per, char period);
/* 'm', 'q', 'h', 'w' for a %tm, %tq, %th or %tw format; else 0. */
char csql_period_format(const char *format);
int csql_stata_fn_register(csql_ctx *ctx);

/* csql_meta_parquet.c: a source from the parqit.* keys of a Parquet file
 * (JSON texts, any of them NULL); 0, or 920. */
int csql_pq_source(const char *origin, const char *schema, size_t sl, const char *vallabs, size_t vl,
                   const char *chars, size_t cl, const char *dtalabel, size_t dl, csql_source **out);

/* csql_dta_scan.c: table function read_dta(path) and FROM 'file.dta'. */
int csql_dta_register(csql_ctx *ctx);
/* Unmap every .dta opened by this call (after the database is closed). */
void csql_dta_close_all(void);
/* A file name with a leading ~ (alone, or before / or \) replaced by the home
 * directory, as Stata and DuckDB read it; other names as they are. */
void csql_home_path(const char *path, char *out, size_t cap);

/* csql_result.c: types stored as they are (others are cast to VARCHAR). */
int csql_type_supported(duckdb_type t);

/* csql_sql.c */
/* Byte range [*start, *end) of the last statement of script (without a
 * trailing semicolon); 0, or -1 when the script has no statement. */
int csql_sql_last_statement(const char *sql, size_t *start, size_t *end);
/* Ranges [starts[i], ends[i]) of every statement of the script (as
 * csql_sql_last_statement finds the last); returns how many there are, at
 * most max stored. */
size_t csql_sql_statements(const char *sql, size_t *starts, size_t *ends, size_t max);
/* fn(arg, text, len) for each '' string literal of sql[start, end), with ''
 * undoubled. */
void csql_sql_literals(const char *sql, size_t start, size_t end, void (*fn)(void *, const char *, size_t),
                       void *arg);
/* COPY <table | (query)> TO 'path' [(options)]: what csql needs to write it
 * as a .dta file. */
typedef struct
{
    int is_query;            /* COPY (query): the query is sql[src_start, src_end) */
    size_t src_start, src_end;
    char path[4096];
    int format_dta, format_other;
    char partition[1024];    /* PARTITION_BY columns, as written */
    int overwrite;           /* OVERWRITE_OR_IGNORE */
    int bad_option;          /* an option csql does not take for .dta */
    char bad[64];
} csql_copy_stmt;
/* 1 when sql[start, end) is a COPY ... TO statement (parsed into c). */
int csql_sql_copy(const char *sql, size_t start, size_t end, csql_copy_stmt *c);
/* Append text to a growing buffer; 0 or 920. After a failure p is NULL and
 * every further append fails, until csql_buf_free: a text is whole or absent,
 * so a caller may append without checks and test p at the end. */
typedef struct
{
    char *p;
    size_t len, cap;
    int failed;
} csql_buf;
int csql_buf_add(csql_buf *b, const char *text, size_t n);
int csql_buf_str(csql_buf *b, const char *text);
int csql_buf_ident(csql_buf *b, const char *name);   /* "name" with "" doubled */
int csql_buf_literal(csql_buf *b, const char *text); /* 'text' with '' doubled */
void csql_buf_free(csql_buf *b);
/* A valid, unique Stata name from a column name (strtoname rules); returns
 * 1 when the name changed. taken: names already used, n of them. */
int csql_stata_name(const char *in, char out[CSQL_NAME_BYTES], char (*taken)[CSQL_NAME_BYTES],
                    size_t n);
int csql_name_reserved(const char *name);
/* Equal names, ignoring the case of ASCII letters (as SQL compares names). */
int csql_name_eq_ci(const char *a, const char *b);
/* Set vars[].sqlname: unique without regard to case. */
int csql_sql_names(csql_meta_var *vars, size_t n);

/* csql_result.c */
typedef enum
{
    CSQL_OUT_DISPLAY = 0,
    CSQL_OUT_DTA,  /* write a .dta (loaded by the ado for clear) */
    CSQL_OUT_STORE, /* into the data in memory by _n (generate, replace) */
    CSQL_OUT_MATRIX /* a file of doubles for a Stata matrix */
} csql_out_mode;

typedef struct
{
    csql_out_mode mode;
    const char *path;    /* DTA: the file; STORE: the plan for the ado */
    int temporary;       /* the file is the ado's tempfile */
    int labels;          /* carry variable and value labels */
    int64_t rows;        /* DISPLAY: rows to list */
    int linesize;
    int strl_min;        /* strings longer than this become strL (<= 2045) */
    int replace;         /* STORE: existing variables may be replaced */
    const char *vlnames; /* STORE: value labels in memory, space-separated */
    int firstrow;        /* keep the first row for scalar() and local() */
    int64_t maxrows;     /* MATRIX: rows and columns a Stata matrix holds */
} csql_out_opts;

/* Receive the rows of res (a query result) and send them to opts. For
 * CSQL_OUT_STORE, a materialized result: on success csql keeps it (and
 * *res is emptied) until csql_store_values or csql_store_free. */
int csql_result_output(csql_ctx *ctx, duckdb_result *res, int streaming, const csql_out_opts *opts,
                       int64_t *nrows, int64_t *ncols);

/* The store kept by a STORE output: whether there is one; store its values
 * into the variables passed to the plugin (the plan's targets, in order),
 * writing strL values to strl_path for the ado; free it. */
int csql_store_pending(void);
/* The KV_METADATA option of a COPY to Parquet: the Stata metadata of the
 * columns of stmt (prepared: its sources are bound) in parqit's keys,
 * appended to kv; 0 or 920. */
int csql_parquet_kv(csql_ctx *ctx, duckdb_prepared_statement stmt, int labels, csql_buf *kv);
int csql_store_values(csql_ctx *ctx, const char *strl_path, int *nstrl);
void csql_store_free(void);

/* csql_install.c: verify and unpack a DuckDB release archive. */
int csql_install_extract(const char *archive, const char *sha256_hex, const char *member,
                         const char *dest, char *msg, size_t cap);

#endif /* CSQL_INTERNAL_H */
