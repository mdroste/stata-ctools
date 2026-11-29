/* cexport parquet's writer: encoders against the reader's decoders, and
 * whole files written with parquet_writer.c and read back with the
 * cimport parquet reader (types, nulls, values, row groups, dictionaries,
 * every codec), with output identical at 1 and 4 threads. */
#undef NDEBUG
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "io/parquet_encode.c"
#include "io/parquet_writer.c"
#include "io/parquet_thrift.c"
#include "io/parquet_decode.c"
#include "io/parquet_codec.c"
#include "io/parquet_zstd.c"
#include "io/parquet_brotli.c"

#ifndef PQW_TEST_DIR
#define PQW_TEST_DIR "."
#endif

static uint64_t rng = 0x243f6a8885a308d3ull;
static uint64_t next(void)
{
    rng ^= rng << 13;
    rng ^= rng >> 7;
    rng ^= rng << 17;
    return rng;
}

/* ---------------------------------------------------------------------------
   Encoders
   --------------------------------------------------------------------------- */
static void check_rle(const uint32_t *v, size_t n, int w)
{
    pqw_buf b = {0};
    pqw_rle(&b, v, n, w);
    assert(!b.failed);
    uint32_t *out = malloc((n + 8) * sizeof(uint32_t));
    assert(out);
    assert(!rle_decode(b.p ? b.p : (const uint8_t *)"", b.n, w, out, n));
    for (size_t i = 0; i < n; i++)
        assert(out[i] == v[i]);
    free(out);
    pqw_buf_free(&b);
}

static void test_rle(void)
{
    static uint32_t v[70000];
    for (int w = 1; w <= 32; w += (w < 4 ? 1 : 5))
    {
        uint32_t mask = w == 32 ? 0xffffffffu : ((1u << w) - 1);
        for (int pattern = 0; pattern < 5; pattern++)
        {
            size_t n = pattern == 4 ? 70000 : (size_t)(next() % 300);
            for (size_t i = 0; i < n; i++)
            {
                switch (pattern)
                {
                case 0: /* noise */
                    v[i] = (uint32_t)next() & mask;
                    break;
                case 1: /* runs of every length around 8 */
                    v[i] = i ? (next() % 9 ? v[i - 1] : (uint32_t)next() & mask) : 0;
                    break;
                case 2: /* constant */
                    v[i] = mask;
                    break;
                case 3: /* alternating short runs and literals */
                    v[i] = (uint32_t)((i / (1 + i % 11)) & mask);
                    break;
                default:
                    v[i] = (uint32_t)(next() % 3 ? 0 : next()) & mask;
                }
            }
            check_rle(v, n, w);
            for (size_t m = 0; m < 20 && m <= n; m++)
                check_rle(v, m, w);
        }
    }
}

static void test_def_levels(void)
{
    static uint8_t valid[100000];
    static uint32_t want[100000], got[100000];
    for (int pattern = 0; pattern < 6; pattern++)
        for (size_t n = 0; n < 100000; n = n < 40 ? n + 1 : n * 3 + 7)
        {
            for (size_t i = 0; i < n; i++)
            {
                valid[i] = pattern == 0   ? 1
                           : pattern == 1 ? 0
                           : pattern == 2 ? (uint8_t)(next() & 1)
                           : pattern == 3 ? (uint8_t)(next() % 50 != 0)
                           : pattern == 4 ? (uint8_t)((i / 13) & 1)
                                          : (uint8_t)(i % 9 != 0);
                want[i] = valid[i];
            }
            pqw_buf b = {0};
            pqw_def_levels(&b, valid, n);
            assert(!b.failed && b.n >= 4);
            uint32_t len = b.p[0] | (uint32_t)b.p[1] << 8 | (uint32_t)b.p[2] << 16 | (uint32_t)b.p[3] << 24;
            assert(len == b.n - 4);
            assert(!rle_decode(b.p + 4, len, 1, got, n));
            for (size_t i = 0; i < n; i++)
                assert(got[i] == want[i]);
            if (pattern == 0 && n > 100)
                assert(b.n < 16); /* one run */
            pqw_buf_free(&b);
        }
}

static void check_snappy(const uint8_t *s, size_t n)
{
    uint8_t *c = malloc(pqw_snappy_bound(n));
    uint8_t *d = malloc(n ? n : 1);
    assert(c && d);
    size_t m = pqw_snappy_compress(s, n, c);
    assert(m <= pqw_snappy_bound(n));
    assert(!snappy(c, m, d, n));
    assert(!n || !memcmp(s, d, n));
    free(c);
    free(d);
}

static void test_snappy(void)
{
    size_t big = (size_t)3 << 20;
    uint8_t *s = malloc(big);
    assert(s);
    for (int pattern = 0; pattern < 4; pattern++)
    {
        for (size_t i = 0; i < big; i++)
            s[i] = pattern == 0   ? (uint8_t)next()
                   : pattern == 1 ? (uint8_t)(i % 7)
                   : pattern == 2 ? (uint8_t)"the quick brown fox "[i % 20]
                                  : (uint8_t)(next() % 4 ? 0 : next());
        static const size_t sizes[] = {0, 1, 2, 3, 4, 14, 15, 16, 17, 60, 61, 255, 256, 65535, 65536,
                                       65537, 131072, 200000};
        for (size_t k = 0; k < sizeof(sizes) / sizeof(sizes[0]); k++)
            check_snappy(s, sizes[k]);
        check_snappy(s, big);
    }
    /* compressible input compresses */
    for (size_t i = 0; i < big; i++)
        s[i] = (uint8_t)(i % 3);
    uint8_t *c = malloc(pqw_snappy_bound(big));
    assert(c && pqw_snappy_compress(s, big, c) < big / 10);
    free(c);
    free(s);
}

static void test_gzip(void)
{
    size_t n = 300000;
    uint8_t *s = malloc(n), *d = malloc(n);
    assert(s && d);
    for (size_t i = 0; i < n; i++)
        s[i] = (uint8_t)(next() % 5 ? 'a' + i % 13 : next());
    for (int level = 1; level <= 9; level += 4)
    {
        pqw_buf b = {0};
        assert(!pqw_gzip_compress(s, n, level, &b));
        assert(!pq_decompress(PQ_GZIP, b.p, b.n, d, n));
        assert(!memcmp(s, d, n));
        pqw_buf_free(&b);
    }
    pqw_buf b = {0};
    assert(!pqw_gzip_compress(s, 0, 6, &b));
    assert(!pq_decompress(PQ_GZIP, b.p, b.n, d, 0));
    pqw_buf_free(&b);
    free(s);
    free(d);
}

/* ---------------------------------------------------------------------------
   Files
   --------------------------------------------------------------------------- */
#define NCOL 11
static const char *names[NCOL] = {"b", "i", "l", "f", "d", "date", "ts", "s_rep", "s_uniq", "s_empty", "allmiss"};
static const pqw_kind kinds[NCOL] = {PQW_INT8,   PQW_INT16,     PQW_INT32,  PQW_FLOAT,
                                     PQW_DOUBLE, PQW_DATE,      PQW_TIMESTAMP, PQW_STRING,
                                     PQW_STRING, PQW_STRING,    PQW_DOUBLE};
static const pq_arrow arrows[NCOL] = {PA_INT8, PA_INT16, PA_INT32, PA_FLOAT, PA_DOUBLE, PA_DATE32,
                                      PA_TIMESTAMP, PA_UTF8, PA_UTF8, PA_UTF8, PA_DOUBLE};

typedef struct
{
    size_t n;
    double *num[NCOL];
    char **str[NCOL];
} dataset;

static double missing(void)
{
    /* Stata's . and the extended missing values */
    return 8.98846567431158e307 * (1.0 + (double)(next() % 27) / 1024.0);
}

static void make(dataset *d, size_t n)
{
    d->n = n;
    static const char *words[] = {"alpha", "beta", "", "gamma delta", "\xc3\xa9t\xc3\xa9", "z"};
    for (int j = 0; j < NCOL; j++)
    {
        if (kinds[j] == PQW_STRING)
        {
            d->str[j] = malloc(n * sizeof(char *));
            assert(d->str[j]);
            for (size_t i = 0; i < n; i++)
            {
                char buf[64];
                const char *t = j == 7   ? words[next() % 6]
                                : j == 8 ? (snprintf(buf, sizeof(buf), "id-%zu-%llu", i,
                                                     (unsigned long long)(next() % 1000)),
                                            buf)
                                         : "";
                d->str[j][i] = strdup(t);
                assert(d->str[j][i]);
            }
            continue;
        }
        d->num[j] = malloc(n * sizeof(double));
        assert(d->num[j]);
        for (size_t i = 0; i < n; i++)
        {
            double x;
            switch (j)
            {
            case 0:
                x = (double)((int)(next() % 228) - 127);
                break;
            case 1:
                x = (double)((int)(next() % 65508) - 32767);
                break;
            case 2:
                x = (double)((int64_t)(next() % 4294967268ull) - 2147483647);
                break;
            case 3:
                x = (double)(float)((double)(int64_t)next() / 1e15);
                break;
            case 4:
                x = (double)(int64_t)next() / 3e9;
                break;
            case 5:
                x = (double)((int)(next() % 40000) - 3000);
                break;
            case 6:
                x = (double)((int64_t)(next() % 4000000000000ull)) - 1e12;
                break;
            default:
                x = missing();
            }
            if (j != 10 && next() % 10 == 0)
                x = missing();
            d->num[j][i] = x;
        }
    }
    /* edge values */
    if (n > 4)
    {
        d->num[0][0] = -127, d->num[0][1] = 100;
        d->num[1][0] = -32767, d->num[1][1] = 32740;
        d->num[2][0] = -2147483647, d->num[2][1] = 2147483620;
        d->num[4][0] = 0.0, d->num[4][1] = -0.0, d->num[4][2] = 8.988465674311579e307;
        d->num[5][0] = 0, d->num[5][1] = 3653;
    }
}

static void drop(dataset *d)
{
    for (int j = 0; j < NCOL; j++)
    {
        free(d->num[j]);
        if (d->str[j])
            for (size_t i = 0; i < d->n; i++)
                free(d->str[j][i]);
        free(d->str[j]);
    }
}

static void write_file(const char *path, const dataset *d, size_t group, int codec, int threads)
{
    char err[256];
    pqw_writer *w = pqw_open(path, NCOL, names, kinds, codec, 6, err, sizeof(err));
    assert(w);
    for (size_t r = 0; r < d->n; r += group)
    {
        size_t m = d->n - r < group ? d->n - r : group;
        assert(!pqw_rowgroup_begin(w, m));
        pqw_column_data cols[NCOL];
        memset(cols, 0, sizeof(cols));
        for (int j = 0; j < NCOL; j++)
        {
            cols[j].dbl = d->num[j] ? d->num[j] + r : NULL;
            cols[j].str = d->str[j] ? d->str[j] + r : NULL;
        }
        /* columns in two batches */
        assert(!pqw_add_columns(w, 0, 4, cols, threads));
        assert(!pqw_add_columns(w, 4, NCOL - 4, cols + 4, threads));
        assert(!pqw_rowgroup_end(w));
    }
    assert(!pqw_add_kv(w, "parqit.dtalabel", "\"test\"", 6));
    assert(!pqw_close(w, err, sizeof(err)));
}

static unsigned char *slurp(const char *path, size_t *n)
{
    FILE *f = fopen(path, "rb");
    assert(f);
    fseek(f, 0, SEEK_END);
    long len = ftell(f);
    fseek(f, 0, SEEK_SET);
    unsigned char *p = malloc((size_t)len + 1);
    assert(p && fread(p, 1, (size_t)len, f) == (size_t)len);
    fclose(f);
    *n = (size_t)len;
    return p;
}

static void verify(const char *path, const dataset *d, size_t group)
{
    pq_file f;
    char err[512];
    int rc = pq_open(&f, path, err, sizeof(err));
    if (rc)
        fprintf(stderr, "pq_open: %s\n", err);
    assert(!rc);
    assert(f.num_rows == (int64_t)d->n && f.nfields == NCOL);
    assert(f.ngroups == (int)((d->n + group - 1) / group));
    for (int j = 0; j < NCOL; j++)
    {
        const pq_field *fd = &f.fields[j];
        assert(!strcmp(fd->name, names[j]));
        assert(fd->arrow == arrows[j]);
        pq_values v;
        rc = pq_read_column(&f, fd, 0, (int64_t)d->n - 1, 2, &v, err, sizeof(err));
        if (rc)
            fprintf(stderr, "column %s: %s\n", names[j], err);
        assert(!rc && v.n == d->n);
        for (size_t i = 0; i < d->n; i++)
        {
            if (kinds[j] == PQW_STRING)
            {
                const char *s = d->str[j][i];
                size_t l = strlen(s);
                assert(v.valid[i]);
                /* a column of empty strings has no bytes buffer at all */
                assert(v.off[i + 1] - v.off[i] == l && (!l || !memcmp(v.bytes + v.off[i], s, l)));
                continue;
            }
            double x = d->num[j][i];
            int ok = x < 8.98846567431158e307;
            assert(v.valid[i] == ok);
            if (!ok)
                continue;
            /* the reader gives timestamps as Stata milliseconds in num */
            assert(v.num);
            double y = v.num[i];
            if (y != x)
                fprintf(stderr, "%s row %zu: wrote %.17g read %.17g\n", names[j], i, x, y);
            assert(y == x);
        }
        pq_values_free(&v);
    }
    pq_close(&f);
}

static void test_files(void)
{
    static const size_t sizes[] = {1, 7, 1000, 300001};
    for (size_t k = 0; k < sizeof(sizes) / sizeof(sizes[0]); k++)
    {
        dataset d;
        memset(&d, 0, sizeof(d));
        make(&d, sizes[k]);
        size_t group = sizes[k] > 1000 ? 131072 : 3;
        for (int codec = 0; codec <= 2; codec++)
        {
            char p1[1024], p4[1024];
            snprintf(p1, sizeof(p1), "%s/w%zu_%d_1.parquet", PQW_TEST_DIR, k, codec);
            snprintf(p4, sizeof(p4), "%s/w%zu_%d_4.parquet", PQW_TEST_DIR, k, codec);
            write_file(p1, &d, group, codec, 1);
            write_file(p4, &d, group, codec, 4);
            size_t n1, n4;
            unsigned char *a = slurp(p1, &n1), *b = slurp(p4, &n4);
            assert(n1 == n4 && !memcmp(a, b, n1));
            free(a);
            free(b);
            verify(p1, &d, group);
            if (!getenv("PQW_KEEP"))
                remove(p1);
            remove(p4);
        }
        drop(&d);
    }
}

/* a dictionary that passes 1 MiB falls back to plain pages */
static void test_dictionary_fallback(void)
{
    size_t n = 40000;
    char **s = malloc(n * sizeof(char *));
    assert(s);
    for (size_t i = 0; i < n; i++)
    {
        size_t l = 30 + i % 50;
        s[i] = malloc(l + 1);
        assert(s[i]);
        for (size_t c = 0; c < l; c++)
            s[i][c] = (char)('a' + (i * 7 + c) % 26);
        snprintf(s[i], l + 1, "%zu", i % (n / 2));
        s[i][strlen(s[i])] = 'x';
        s[i][l] = '\0';
    }
    const char *nm[1] = {"t"};
    pqw_kind kd[1] = {PQW_STRING};
    char err[256], path[1024];
    snprintf(path, sizeof(path), "%s/dict.parquet", PQW_TEST_DIR);
    pqw_writer *w = pqw_open(path, 1, nm, kd, PQW_CODEC_SNAPPY, 0, err, sizeof(err));
    assert(w);
    assert(!pqw_rowgroup_begin(w, n));
    pqw_column_data c = {NULL, s, NULL};
    assert(!pqw_add_columns(w, 0, 1, &c, 4));
    assert(!pqw_rowgroup_end(w));
    assert(!pqw_close(w, err, sizeof(err)));
    pq_file f;
    assert(!pq_open(&f, path, err, sizeof(err)));
    pq_values v;
    assert(!pq_read_column(&f, &f.fields[0], 0, (int64_t)n - 1, 2, &v, err, sizeof(err)));
    for (size_t i = 0; i < n; i++)
        assert(v.off[i + 1] - v.off[i] == strlen(s[i]) && !memcmp(v.bytes + v.off[i], s[i], strlen(s[i])));
    pq_values_free(&v);
    pq_close(&f);
    remove(path);
    for (size_t i = 0; i < n; i++)
        free(s[i]);
    free(s);
}

/* Audit EXP-05/07/12: reject malformed data and hostile recursive metadata. */
static void test_audit_boundaries(void)
{
    unsigned char nested[4096];
    memset(nested, 0x19, sizeof(nested)); /* one LIST element, itself a LIST */
    tr parser = {nested, nested + sizeof(nested), 0, 0};
    tr_skip(&parser, T_LIST);
    assert(parser.bad);
    memset(nested, 0x1a, sizeof(nested));
    parser = (tr){nested, nested + sizeof(nested), 0, 0};
    tr_skip(&parser, T_SET);
    assert(parser.bad);
    for (size_t i = 0; i + 1 < sizeof(nested); i += 2) { nested[i] = 1; nested[i+1] = 0xbb; }
    parser = (tr){nested, nested + sizeof(nested), 0, 0};
    tr_skip(&parser, T_MAP);
    assert(parser.bad);
    assert(ctools_utf8_valid("valid \xc3\xa9", 8));
    assert(!ctools_utf8_valid("\xc0\xaf", 2));
    assert(!ctools_utf8_valid("\xed\xa0\x80", 3));
    assert(!ctools_utf8_valid("\xf4\x90\x80\x80", 4));
    assert(!ctools_utf8_valid("\xe2", 1));
    const char *names[] = {"bad"};
    pqw_kind kinds[] = {PQW_STRING};
    char err[256], path[1024];
    snprintf(path, sizeof(path), "%s/rejected.parquet", PQW_TEST_DIR);
    pqw_writer *w = pqw_open(path, 1, names, kinds, 0, 0, err, sizeof(err));
    assert(w && !pqw_rowgroup_begin(w, 1));
    char *invalid[] = {"bad\xff"};
    pqw_column_data col = {NULL, invalid, NULL};
    assert(pqw_add_columns(w, 0, 1, &col, 4) == 459);
    pqw_abort(w);
    kinds[0] = PQW_DATE;
    w = pqw_open(path, 1, names, kinds, 0, 0, err, sizeof(err));
    assert(w && !pqw_rowgroup_begin(w, 1));
    double huge[] = {1e12};
    col = (pqw_column_data){huge, NULL, NULL};
    assert(pqw_add_columns(w, 0, 1, &col, 1) == 459);
    pqw_abort(w);
    remove(path);
}

#define STEP(f)                                                                                    \
    do                                                                                             \
    {                                                                                              \
        fprintf(stderr, "parquet_write: %s\n", #f);                                               \
        fflush(stderr);                                                                            \
        f();                                                                                       \
    } while (0)

int main(void)
{
    STEP(test_audit_boundaries);
    STEP(test_rle);
    STEP(test_def_levels);
    STEP(test_snappy);
    STEP(test_gzip);
    STEP(test_files);
    STEP(test_dictionary_fallback);
    puts("parquet_write: ok");
    return 0;
}
