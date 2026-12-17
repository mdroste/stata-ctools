/* cappend's .dta record reader (src/cappend/cappend_read.c and the decoders in
 * cappend_internal.h) on files the .dta writer produces: every storage type,
 * all 27 missing values and the extremes of each type, str# values of every
 * length up to full width (no terminator), the layout and offsets the schema
 * reader records, positional reads from several threads, a file cut inside its
 * records, and the kinds the plugin leaves to append (strL). */
#undef NDEBUG
#include <assert.h>
#include <pthread.h>
#include <stdio.h>
#include <string.h>
#ifdef _WIN32
#undef SYSTEM
#define SYSTEM STWIN32
#endif
#include "formats/ctools_dta.c"
#include "formats/ctools_output.c"
#include "formats/ctools_dta_schema.c"
#include "cappend/cappend_read.c"

double ctools_timer_seconds(void) { return 0; }
int ctools_get_max_threads(void) { return 1; }
ctools_persistent_pool *ctools_get_global_pool(void) { return NULL; }
int ctools_worker_attr_init(pthread_attr_t *attr) { return pthread_attr_init(attr); }
int ctools_persistent_pool_submit_batch(ctools_persistent_pool *p, void *(*f)(void *), void *a, size_t n, size_t stride)
{ (void)p; (void)f; (void)a; (void)n; (void)stride; return -1; }
int ctools_persistent_pool_wait(ctools_persistent_pool *p) { (void)p; return 0; }

#define ROWS 3000
#define NCOL 9

static uint64_t bits_of(double d)
{
    uint64_t b;
    memcpy(&b, &d, sizeof(b));
    return b;
}

/* Stata's double missing value m (0 = ., 1..26 = .a to .z) */
static double missing(unsigned m)
{
    return capp_missing(m);
}

/* the value of row i of a numeric column of type t, in the type's range */
static double value_of(int t, size_t i)
{
    if (i % 31 < 27)
        return missing((unsigned)(i % 31)); /* all 27 missing values */
    switch (t)
    {
    case CTOOLS_DTA_BYTE:
        return i % 2 ? -127 : 100 - (double)(i % 200);
    case CTOOLS_DTA_INT:
        return i % 2 ? -32767 : 32740 - (double)(i % 60000);
    case CTOOLS_DTA_LONG:
        return i % 2 ? -2147483647.0 : 2147483620.0 - (double)i * 1000;
    case CTOOLS_DTA_FLOAT:
        return i % 3 ? (double)(float)(1.70141173319e38 / (double)(i + 1)) : -1.5;
    default:
        return i % 3 ? 8.988465674311579e307 / (double)(i + 1) : -0.1 * (double)i;
    }
}

typedef struct
{
    const capp_file *f;
    const ctools_dta_schema *s;
    const size_t *offsets;
    size_t width, from, to;
    const double *expect[5];
    char *const *strings;
    int width_str;
    int failures;
} reader_job;

/* Read rows [from, to) a block of 37 at a time and check every cell. */
static void *read_rows(void *arg)
{
    reader_job *j = (reader_job *)arg;
    unsigned char *buf = malloc(37 * j->width);
    char text[2046];
    assert(buf);
    for (size_t r = j->from; r < j->to; r += 37)
    {
        size_t n = j->to - r < 37 ? j->to - r : 37;
        assert(!capp_file_read(j->f, buf, n * j->width, j->s->data_offset + r * j->width));
        for (size_t i = 0; i < n; i++)
        {
            const unsigned char *rec = buf + i * j->width;
            for (int c = 0; c < 5; c++)
            {
                capp_kind kind = capp_kind_of(j->s->vars[c].type);
                double got = capp_numeric(kind, rec + j->offsets[c]);
                if (bits_of(got) != bits_of(j->expect[c][r + i]))
                    j->failures++;
            }
            size_t len = capp_string(rec + j->offsets[5], (size_t)j->width_str, text);
            if (len != strlen(j->strings[r + i]) || strcmp(text, j->strings[r + i]))
                j->failures++;
        }
    }
    free(buf);
    return NULL;
}

int main(void)
{
    const char *path = "cappend-reader.dta";
    static double num[5][ROWS];
    static char *str[ROWS], *str1[ROWS];
    static ctools_dta_span spans[ROWS];
    const int types[5] = {CTOOLS_DTA_BYTE, CTOOLS_DTA_INT, CTOOLS_DTA_LONG, CTOOLS_DTA_FLOAT,
                          CTOOLS_DTA_DOUBLE};
    const int width = 40;
    for (size_t i = 0; i < ROWS; i++)
    {
        for (int c = 0; c < 5; c++)
            num[c][i] = value_of(types[c], i);
        size_t len = (i * 7) % (width + 1); /* 0 .. 40 bytes: full width has no NUL */
        str[i] = malloc(len + 1);
        for (size_t k = 0; k < len; k++)
            str[i][k] = (char)('a' + (i + k) % 26);
        str[i][len] = '\0';
        str1[i] = i % 3 ? "x" : "";
        spans[i].ptr = i % 5 ? "a strL" : "";
        spans[i].len = i % 5 ? 6 : 0;
        spans[i].binary = 0;
    }
    ctools_dta_column cols[NCOL] = {
        {.name = "b", .type = CTOOLS_DTA_BYTE, .source = CTOOLS_DTA_SRC_F64, .data = num[0]},
        {.name = "i", .type = CTOOLS_DTA_INT, .source = CTOOLS_DTA_SRC_F64, .data = num[1]},
        {.name = "l", .type = CTOOLS_DTA_LONG, .source = CTOOLS_DTA_SRC_F64, .data = num[2]},
        {.name = "f", .type = CTOOLS_DTA_FLOAT, .source = CTOOLS_DTA_SRC_F64, .data = num[3]},
        {.name = "d", .type = CTOOLS_DTA_DOUBLE, .source = CTOOLS_DTA_SRC_F64, .data = num[4]},
        {.name = "s", .type = CTOOLS_DTA_STR, .width = width, .source = CTOOLS_DTA_SRC_CSTR, .data = str},
        {.name = "s1", .type = CTOOLS_DTA_STR, .width = 1, .source = CTOOLS_DTA_SRC_CSTR, .data = str1},
        {.name = "L", .type = CTOOLS_DTA_STRL, .source = CTOOLS_DTA_SRC_SPAN, .data = spans},
        {.name = "z", .type = CTOOLS_DTA_DOUBLE, .source = CTOOLS_DTA_SRC_F64, .data = num[4]},
    };
    ctools_dta_spec spec;
    ctools_dta_spec_init(&spec);
    spec.nobs = ROWS;
    spec.ncols = NCOL;
    spec.cols = cols;
    spec.threads = 1;
    ctools_dta_result result;
    assert(ctools_dta_write(path, &spec, &result) == 0);

    /* the description, the layout and the offsets */
    ctools_dta_schema s;
    char msg[256];
    assert(ctools_dta_schema_read(path, &s, msg, sizeof(msg)) == 0);
    assert(s.nobs == ROWS && s.nvars == NCOL);
    size_t offsets[NCOL], w = 0;
    assert(capp_layout(&s, offsets, &w) == 0);
    assert(w == 1 + 2 + 4 + 4 + 8 + 40 + 1 + 8 + 8);
    assert(offsets[0] == 0 && offsets[1] == 1 && offsets[2] == 3 && offsets[3] == 7 &&
           offsets[4] == 11 && offsets[5] == 19 && offsets[6] == 59 && offsets[7] == 60 &&
           offsets[8] == 68);
    assert(capp_kind_of(s.vars[7].type) == CAPP_STRL && capp_type_bytes(s.vars[7].type) == 8);
    assert(capp_kind_of(s.vars[5].type) == CAPP_STR && capp_type_bytes(s.vars[5].type) == 40);
    capp_file f = {0};
    assert(capp_file_open(&f, path) == 0);
    assert(capp_records_complete(&s, w, f.size));

    /* every cell, read by four threads at once */
    reader_job jobs[4];
    pthread_t threads[4];
    for (int t = 0; t < 4; t++)
    {
        jobs[t] = (reader_job){.f = &f, .s = &s, .offsets = offsets, .width = w,
                               .from = (size_t)t * ROWS / 4, .to = (size_t)(t + 1) * ROWS / 4,
                               .strings = str, .width_str = width};
        for (int c = 0; c < 5; c++)
            jobs[t].expect[c] = num[c];
        assert(!pthread_create(&threads[t], NULL, read_rows, &jobs[t]));
    }
    for (int t = 0; t < 4; t++)
    {
        assert(!pthread_join(threads[t], NULL));
        assert(jobs[t].failures == 0);
    }

    /* the one-byte string and the decoders' missing values one by one */
    unsigned char cell[8];
    char text[2];
    for (size_t i = 0; i < 10; i++)
    {
        assert(!capp_file_read(&f, cell, 1, s.data_offset + i * w + offsets[6]));
        capp_string(cell, 1, text);
        assert(!strcmp(text, str1[i]));
    }
    for (unsigned m = 0; m <= 26; m++)
    {
        unsigned char b = (unsigned char)(101 + m);
        int16_t i16 = (int16_t)(32741 + m);
        int32_t i32 = (int32_t)(2147483621u + m);
        uint32_t fl = 0x7F000000u + (m << 11);
        memcpy(cell, &i16, 2);
        assert(bits_of(capp_int(cell)) == bits_of(missing(m)));
        memcpy(cell, &i32, 4);
        assert(bits_of(capp_long(cell)) == bits_of(missing(m)));
        memcpy(cell, &fl, 4);
        assert(bits_of(capp_float(cell)) == bits_of(missing(m)));
        assert(bits_of(capp_byte(&b)) == bits_of(missing(m)));
    }
    /* reading past the end of the file fails */
    unsigned char tail[16];
    assert(capp_file_read(&f, tail, sizeof(tail), f.size - 4) == 692);
    capp_file_close(&f);
    capp_file_close(&f); /* idempotent */

    /* a file cut inside its records is not complete */
    FILE *in = fopen(path, "rb");
    assert(in);
    size_t keep = (size_t)s.data_offset + 10 * w + 3;
    unsigned char *head = malloc(keep);
    assert(head && fread(head, 1, keep, in) == keep);
    fclose(in);
    FILE *out = fopen("cappend-cut.dta", "wb");
    assert(out && fwrite(head, 1, keep, out) == keep && !fclose(out));
    free(head);
    capp_file cut = {0};
    assert(capp_file_open(&cut, "cappend-cut.dta") == 0);
    assert(!capp_records_complete(&s, w, cut.size));
    capp_file_close(&cut);
    assert(capp_file_open(&cut, "no-such-file.dta") == 601);
    capp_file_close(&cut);

    ctools_dta_schema_free(&s);
    for (size_t i = 0; i < ROWS; i++)
        free(str[i]);
    remove(path);
    remove("cappend-cut.dta");
    puts("PASS cappend record reader");
    return 0;
}
