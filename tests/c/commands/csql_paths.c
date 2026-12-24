/* csql's parts that need no DuckDB library: statement splitting and string
 * literals, COPY ... TO parsing, Stata names from column names, the JSON
 * reader and writer, Stata's date arithmetic and distribution functions,
 * the Parquet metadata (parqit.* keys, as cexport parquet writes them)
 * read back as a source of labels and formats, and the scan of a table
 * after a Break, with the few library functions it calls replaced here. */
#undef NDEBUG
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "csql/csql_json.c"
#include "csql/csql_sql.c"
#include "csql/csql_meta.c"
#include "csql/csql_meta_parquet.c"
#include "csql/csql_stata_fn.c"
#include "csql/csql_scan.c"
#include "ctools_utf8.h"

/* the function table of the library (not loaded here) */
csql_api csql_db;

static int close_to(double a, double b, double tol)
{
    return a == b || fabs(a - b) <= tol * fmax(fabs(b), 1e-300);
}

static void test_statements(void)
{
    static const char *sql = "-- a comment; still a comment\n"
                             "CREATE TABLE t AS SELECT 'a;b' AS s, \"x;y\" AS q;\n"
                             "/* block; /* nested; */ still */ INSERT INTO t VALUES ('it''s', E'\\';x');\n"
                             "SELECT $tag$ ; $tag$ AS d FROM t ;  \n  ; -- trailing\n";
    size_t starts[8], ends[8];
    size_t n = csql_sql_statements(sql, starts, ends, 8);
    assert(n == 3);
    assert(!strncmp(sql + starts[0], "CREATE TABLE", 12) && sql[ends[0] - 1] == 'q');
    assert(!strncmp(sql + starts[1], "INSERT INTO", 11));
    assert(!strncmp(sql + starts[2], "SELECT $tag$", 12) && sql[ends[2] - 1] == 't');
    size_t a, b;
    assert(csql_sql_last_statement(sql, &a, &b) == 0 && a == starts[2] && b == ends[2]);
    assert(csql_sql_last_statement("  -- nothing\n ; ", &a, &b) == -1);
    assert(csql_sql_statements("", starts, ends, 8) == 0);
}

typedef struct
{
    char text[8][64];
    int n;
} lits;

static void collect(void *arg, const char *t, size_t len)
{
    lits *l = arg;
    if (l->n < 8)
        snprintf(l->text[l->n++], 64, "%.*s", (int)len, t);
}

static void test_literals(void)
{
    const char *sql = "SELECT * FROM 'a.parquet' WHERE x = 'it''s' AND y = \"not 'this'\"";
    lits l = {.n = 0};
    csql_sql_literals(sql, 0, strlen(sql), collect, &l);
    assert(l.n == 2 && !strcmp(l.text[0], "a.parquet") && !strcmp(l.text[1], "it's"));
}

static void test_copy(void)
{
    csql_copy_stmt c;
    const char *s1 = "copy (SELECT 1 AS x, (2) AS y) TO 'out''s.dta' (FORMAT dta, PARTITION_BY (g, h), OVERWRITE_OR_IGNORE)";
    assert(csql_sql_copy(s1, 0, strlen(s1), &c) == 1);
    assert(c.is_query && !strncmp(s1 + c.src_start, "SELECT 1", 8) && s1[c.src_end] == ')');
    assert(!strcmp(c.path, "out's.dta") && c.format_dta && !c.format_other);
    assert(!strcmp(c.partition, "g, h") && c.overwrite && !c.bad_option);
    const char *s2 = "COPY t TO 'x.parquet' WITH (FORMAT 'parquet', COMPRESSION zstd)";
    assert(csql_sql_copy(s2, 0, strlen(s2), &c) == 1);
    assert(!c.is_query && !strncmp(s2 + c.src_start, "t", 1) && c.format_other && c.bad_option);
    assert(!strcmp(c.bad, "COMPRESSION"));
    const char *s3 = "COPY t FROM 'x.csv'";
    assert(csql_sql_copy(s3, 0, strlen(s3), &c) == 0);
    const char *s4 = "SELECT 1";
    assert(csql_sql_copy(s4, 0, strlen(s4), &c) == 0);
    const char *s5 = "COPY t (x) TO 'out.dta'";
    assert(csql_sql_copy(s5, 0, strlen(s5), &c) == 1 && c.bad_option && !strcmp(c.path, "out.dta"));
    const char *s6 = "COPY main.t TO 'out.dta'";
    assert(csql_sql_copy(s6, 0, strlen(s6), &c) == 1 && !strcmp(c.path, "out.dta"));
}

static void test_utf8_and_tail_bounds(void)
{
    assert(ctools_utf8_valid("caf\xc3\xa9", 5));
    assert(!ctools_utf8_valid("\xc3", 1));
    assert(!ctools_utf8_valid("\xc0\x80", 2));
    assert(!ctools_utf8_valid("\xed\xa0\x80", 3));
    assert(!ctools_utf8_valid("\xf4\x90\x80\x80", 4));
    assert(isfinite(inv_normal(1e-320)));
    double t = inv_t_tail(10, 1e-20);
    assert(isfinite(t) && fabs(t_tail(10, t) / 1e-20 - 1) < 1e-10);
    double chi = inv_chi2(3, 1e-20, 1), lo, hi;
    gamma_pq(1.5, chi / 2, &lo, &hi);
    assert(isfinite(chi) && fabs(hi / 1e-20 - 1) < 1e-10);
}

static void test_names(void)
{
    char taken[8][CSQL_NAME_BYTES], out[CSQL_NAME_BYTES];
    assert(csql_stata_name("my col", out, taken, 0) == 1 && !strcmp(out, "my_col"));
    assert(csql_stata_name("2020", out, taken, 0) == 1 && !strcmp(out, "_2020"));
    assert(csql_stata_name("_n", out, taken, 0) == 1 && !strcmp(out, "__n"));
    assert(csql_stata_name("str80", out, taken, 0) == 1 && !strcmp(out, "_str80"));
    assert(csql_stata_name("caf\xc3\xa9", out, taken, 0) == 0 && !strcmp(out, "caf\xc3\xa9"));
    assert(csql_stata_name("", out, taken, 0) == 1 && !strcmp(out, "v"));
    snprintf(taken[0], CSQL_NAME_BYTES, "x");
    snprintf(taken[1], CSQL_NAME_BYTES, "x_1");
    assert(csql_stata_name("x", out, taken, 2) == 1 && !strcmp(out, "x_2"));
    /* 40 characters: cut to 32, then the suffix still fits */
    const char *longname = "abcdefghijklmnopqrstuvwxyz0123456789ABCD";
    assert(csql_stata_name(longname, out, taken, 0) == 1 && strlen(out) == 32);
    snprintf(taken[0], CSQL_NAME_BYTES, "%s", out);
    assert(csql_stata_name(longname, out, taken, 1) == 1 && strlen(out) == 32 &&
           !strcmp(out + 30, "_1"));
    assert(csql_name_eq_ci("Wage", "wAGE") && !csql_name_eq_ci("wage", "wages"));
    assert(csql_name_reserved("if") && csql_name_reserved("str2045") && !csql_name_reserved("str2046"));
}

static void test_json(void)
{
    const char *doc = "{\"a\": [1, 2.5e3, -3], \"b\": {\"c\": \"x\\\"y\\u00e9\\n\"}, \"t\": true, \"z\": null}";
    csql_json *j = csql_json_parse(doc, strlen(doc));
    assert(j && j->type == CSQL_J_OBJ && j->n == 4);
    const csql_json *a = csql_json_get(j, "a");
    assert(a && a->type == CSQL_J_ARR && a->n == 3 && a->child->next->num == 2500);
    size_t n = 0;
    const char *c = csql_json_text(csql_json_get(csql_json_get(j, "b"), "c"), &n);
    assert(c && n == 6 && !memcmp(c, "x\"y\xc3\xa9\n", 6));
    assert(csql_json_get(j, "t")->type == CSQL_J_BOOL && csql_json_get(j, "z")->type == CSQL_J_NULL);
    assert(!csql_json_get(j, "missing"));
    csql_json_free(j);
    static const char *bad[] = {"", "{", "[1,]", "{\"a\" 1}", "\"\\x\"", "tru", "{\"a\":1} 2"};
    for (size_t k = 0; k < sizeof(bad) / sizeof(bad[0]); k++)
        assert(!csql_json_parse(bad[k], strlen(bad[k])));
    /* writer: escapes that the reader undoes */
    csql_buf b = {0};
    const char raw[] = "q\"b\\c\x01 \xc3\xa9\t";
    assert(!csql_json_put_string(&b, raw, sizeof(raw) - 1));
    csql_json *r = csql_json_parse(b.p, b.len);
    assert(r && r->type == CSQL_J_STR && r->len == sizeof(raw) - 1 && !memcmp(r->str, raw, r->len));
    csql_json_free(r);
    csql_buf_free(&b);
}

/* A failed append leaves no partial text, and the later ones fail too. */
static void test_buffer_failure(void)
{
    csql_buf b = {0};
    assert(csql_buf_str(&b, "SELECT ") == 0);
    assert(csql_buf_add(&b, "x", SIZE_MAX) == 920 && !b.p);
    assert(csql_buf_str(&b, "1") == 920 && !b.p && b.failed);
    csql_buf_free(&b);
    assert(csql_buf_str(&b, "1") == 0 && !strcmp(b.p, "1"));
    csql_buf_free(&b);
}

static void test_dates(void)
{
    /* Stata's days: mdy(1,1,1960) = 0, mdy(1,1,2000) = 14610 */
    assert(sday(1960, 1, 1) == 0 && sday(1970, 1, 1) == 3653 && sday(2000, 1, 1) == 14610);
    assert(sday(2000, 2, 29) == 14669 && sday(1959, 12, 31) == -1 && sday(1900, 3, 1) == -21855);
    for (int64_t z = -800000; z <= 800000; z += 997)
    {
        int64_t y;
        unsigned m, d;
        csql_civil_from_days(z, &y, &m, &d);
        assert(csql_days_from_civil(y, m, d) == z);
    }
    /* periods of Stata's day 14655 (15 February 2000) */
    assert(csql_period_of_day(14655, 'm') == 481 && csql_period_of_day(14655, 'q') == 160);
    assert(csql_period_of_day(14655, 'h') == 80 && csql_period_of_day(14655, 'w') == 2086);
    /* week 52 runs to 31 December */
    assert(csql_period_of_day(sday(2000, 12, 31), 'w') == 2131);
    assert(csql_day_of_period(481, 'm') == 14641 && csql_day_of_period(160, 'q') == 14610);
    assert(csql_day_of_period(2081, 'w') == 14617 && csql_day_of_period(-1, 'm') == -31);
    for (int64_t p = -500; p <= 500; p++)
    {
        static const char kinds[] = "mqhw";
        for (int k = 0; k < 4; k++)
            assert(csql_period_of_day(csql_day_of_period(p, kinds[k]), kinds[k]) == p);
    }
    assert(csql_period_format("%tm") == 'm' && csql_period_format("%-tqCCYY") == 'q');
    assert(!csql_period_format("%td") && !csql_period_format("%9.0g") && !csql_period_format(NULL));
}

static void test_distributions(void)
{
    assert(normal_cdf(0) == 0.5);
    assert(close_to(normal_cdf(1.959963984540054), 0.975, 1e-14));
    assert(close_to(inv_normal(0.975), 1.959963984540054, 1e-13));
    assert(close_to(inv_normal(1e-10), -6.361340902404056, 1e-12));
    for (double x = 0.1; x < 30; x *= 1.7)
    {
        double P, Q;
        gamma_pq(1.0, x / 2.0, &P, &Q); /* chi2 with 2 df: tail exp(-x/2) */
        assert(close_to(Q, exp(-x / 2.0), 1e-12));
        assert(close_to(P + Q, 1.0, 1e-14));
        for (double df = 1; df <= 30; df += 7)
        {
            /* F(1, df) at t^2 is the two-sided t */
            double lo, hi;
            f_lohi(1.0, df, x, &lo, &hi);
            assert(close_to(hi, 2.0 * t_tail(df, sqrt(x)), 1e-11));
            assert(close_to(inv_t_tail(df, t_tail(df, x / 3.0)), x / 3.0, 1e-9));
            assert(close_to(inv_chi2(df, 0.37, 0), inv_chi2(df, 0.63, 1), 1e-10));
        }
    }
}

static void test_parquet_metadata(void)
{
    /* the keys cexport parquet writes */
    const char *schema = "{\"version\":1,\"vars\":[{\"name\":\"price\",\"src\":\"price\",\"type\":\"int\","
                         "\"fmt\":\"%8.0gc\",\"varlab\":\"Price\",\"vallab\":\"\"},{\"name\":\"foreign\","
                         "\"src\":\"foreign\",\"type\":\"byte\",\"fmt\":\"%8.0g\",\"varlab\":\"Car \\\"origin\\\"\","
                         "\"vallab\":\"origin\"},{\"name\":\"make\",\"src\":\"make\",\"type\":\"str18\","
                         "\"fmt\":\"%-18s\",\"varlab\":\"\",\"vallab\":\"\"}],\"sortedby\":[\"foreign\"]}";
    const char *vallabs = "{\"origin\":{\"entries\":[[\"0\",\"Domestic\"],[\"1\",\"Foreign\"],[\".a\",\"n/a\"]]}}";
    const char *dtalabel = "\"1978 automobile data\"";
    csql_source *s = NULL;
    assert(!csql_pq_source("auto.parquet", schema, strlen(schema), vallabs, strlen(vallabs), NULL, 0, dtalabel,
                           strlen(dtalabel), &s));
    assert(s && s->nvars == 3);
    assert(!strcmp(s->vars[0].name, "price") && !strcmp(s->vars[0].format, "%8.0gc") &&
           !strcmp(s->vars[0].label, "Price") && s->vars[0].type == csql_meta_type_code("int", 3));
    assert(!strcmp(s->vars[1].label, "Car \"origin\"") && !strcmp(s->vars[1].vlabel, "origin") &&
           s->vars[1].type == csql_meta_type_code("byte", 4));
    assert(s->vars[2].type == 18);
    const csql_vlabel *l = csql_source_label(s, "origin");
    assert(l && l->n == 3 && l->values[1] == 1 && !strcmp(l->texts[1], "Foreign"));
    assert(l->values[2] == 2147483622); /* extended missing label survives */
    assert(s->datalabel && !strcmp(s->datalabel, "1978 automobile data"));
    csql_source_free(s);
}

/* ------------------------------------------------ a scan and Break */

/* the pool belongs to scans with several threads, strL reads to Stata */
int ctools_persistent_pool_init(ctools_persistent_pool *p, size_t n) { (void)p; (void)n; abort(); }
int ctools_persistent_pool_submit_batch(ctools_persistent_pool *p, ctools_thread_func f, void *a, size_t n, size_t s)
{
    (void)p; (void)f; (void)a; (void)n; (void)s;
    abort();
}
int ctools_persistent_pool_wait(ctools_persistent_pool *p) { (void)p; abort(); }
void ctools_persistent_pool_destroy(ctools_persistent_pool *p) { (void)p; }
int csql_read_strls(csql_ctx *ctx, int var, int64_t row0, size_t n, duckdb_vector out)
{
    (void)ctx; (void)var; (void)row0; (void)n; (void)out;
    abort();
}

static struct
{
    csql_scan_def def;
    scan_global global;
    scan_local local;
    double chunk[2048];
    long long size; /* rows of the chunk handed over; -1 before */
    char error[64];
} fake;

static void *fake_bind(duckdb_function_info i) { (void)i; return &fake.def; }
static void *fake_global(duckdb_function_info i) { (void)i; return &fake.global; }
static void *fake_local(duckdb_function_info i) { (void)i; return &fake.local; }
static idx_t fake_vector_size(void) { return 2048; }
static void fake_set_size(duckdb_data_chunk c, idx_t n) { (void)c; fake.size = (long long)n; }
static void fake_error(duckdb_function_info i, const char *e) { (void)i; snprintf(fake.error, sizeof(fake.error), "%s", e); }
static duckdb_vector fake_vector(duckdb_data_chunk c, idx_t j) { (void)c; (void)j; return (duckdb_vector)fake.chunk; }
static void *fake_data(duckdb_vector v) { return v; }

static int fake_decode(void *bind, const idx_t *proj, size_t nproj, csql_pre *pre)
{
    (void)bind, (void)proj, (void)nproj;
    for (size_t i = 0; i < pre->n; i++) {
        ((double *)pre->data[0])[i] = (double)(pre->r0 + (int64_t)i);
        csql_valid_set(pre->valid[0], i);
    }
    return 0;
}

static void fake_scan(void)
{
    fake.size = -1;
    fake.error[0] = '\0';
    csql_scan_function(NULL, NULL);
}

/* The scan ends with an empty chunk. After a Break it must report an error
 * instead: DuckDB would take the empty chunk for the end of the table and
 * complete the statement on the rows read so far. */
static void test_scan_break(void)
{
    static const csql_map map[1] = {CSQL_MAP_DOUBLE};
    static csql_ctx ctx;
    static idx_t proj[1] = {0};
    csql_db.duckdb_function_get_bind_data = fake_bind;
    csql_db.duckdb_function_get_init_data = fake_global;
    csql_db.duckdb_function_get_local_init_data = fake_local;
    csql_db.duckdb_vector_size = fake_vector_size;
    csql_db.duckdb_data_chunk_set_size = fake_set_size;
    csql_db.duckdb_function_set_error = fake_error;
    csql_db.duckdb_data_chunk_get_vector = fake_vector;
    csql_db.duckdb_vector_get_data = fake_data;
    ctx.threads = 1;
    fake.def = (csql_scan_def){.ctx = &ctx, .nrows = 5000, .nsrc = 1, .map = map, .decode = fake_decode};
    fake.global.nproj = 1;
    fake.global.proj = proj;

    static const long long sizes[] = {2048, 2048, 904, 0};
    for (int i = 0; i < 4; i++) {
        fake_scan();
        assert(fake.size == sizes[i] && !fake.error[0]);
        if (i < 3) assert(fake.chunk[0] == 2048.0 * i);
    }
    /* a Break in the middle, and one after the last row */
    for (int last = 0; last < 2; last++) {
        atomic_store(&ctx.cancelled, 0);
        atomic_store(&fake.global.next, 0);
        fake.def.nrows = last ? 2048 : 5000;
        fake_scan();
        assert(fake.size == 2048 && !fake.error[0]);
        atomic_store(&ctx.cancelled, 1);
        fake_scan();
        assert(fake.size == -1 && !strcmp(fake.error, "cancelled"));
    }
    for (int i = 0; i < CSQL_BATCH; i++) pre_free(&fake.local.pre[i], 1);
}

#define STEP(f)                                                                                    \
    do                                                                                             \
    {                                                                                              \
        fprintf(stderr, "csql_paths: %s\n", #f);                                                   \
        f();                                                                                       \
    } while (0)

int main(void)
{
    STEP(test_statements);
    STEP(test_literals);
    STEP(test_copy);
    STEP(test_names);
    STEP(test_json);
    STEP(test_buffer_failure);
    STEP(test_dates);
    STEP(test_distributions);
    STEP(test_parquet_metadata);
    STEP(test_utf8_and_tail_bounds);
    STEP(test_scan_break);
    puts("csql_paths: ok");
    return 0;
}
