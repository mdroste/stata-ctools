/* ReadStat with one failing allocation: every write and read of the SAS, SPSS
 * and XPORT formats must report the failure, or give the result it gives
 * without one. The library is compiled with its allocators renamed to those
 * defined here. The argument is a directory for the files. */
/* ctools-test: own-includes. */
#undef malloc
#undef calloc
#undef realloc
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "readstat.h"

static long calls, fail_at;
static int refuse(void) { return ++calls == fail_at; }
void *test_malloc(size_t n) { return refuse() ? NULL : malloc(n); }
void *test_calloc(size_t n, size_t size) { return refuse() ? NULL : calloc(n, size); }
void *test_realloc(void *p, size_t n) { return refuse() ? NULL : realloc(p, n); }

typedef struct { unsigned char bytes[1 << 20]; size_t n; } buffer;
static buffer output, expected;

static ssize_t sink(const void *data, size_t n, void *ctx)
{
    buffer *b = ctx;
    assert(b->n + n <= sizeof(b->bytes));
    memcpy(b->bytes + b->n, data, n);
    b->n += n;
    return (ssize_t)n;
}

enum { VARS = 60, ROWS = 3, LABELS = 12 };

static readstat_error_t write_file(const char *kind, buffer *b)
{
    b->n = 0;
    readstat_writer_t *w = readstat_writer_init();
    if (!w)
        return READSTAT_ERROR_MALLOC;
    readstat_error_t e = READSTAT_ERROR_MALLOC;
    readstat_variable_t *vars[VARS];
    const int spss = !strcmp(kind, "sav");
    const int v5 = !strcmp(kind, "xpt5");
    readstat_set_data_writer(w, sink);
    readstat_writer_set_file_timestamp(w, 1000000000);
    readstat_writer_set_file_label(w, "file label");
    if (!strncmp(kind, "xpt", 3))
        readstat_writer_set_file_format_version(w, v5 ? 5 : 8);
    if (spss)
        readstat_writer_set_compression(w, READSTAT_COMPRESS_ROWS);
    for (int j = 0; j < VARS; j++)
    {
        char name[40];
        snprintf(name, sizeof(name), v5 ? "V%d" : "a_long_name_%d", j);
        vars[j] = j == 5 ? readstat_add_variable(w, name, READSTAT_TYPE_STRING, v5 ? 100 : 300)
                         : readstat_add_variable(w, name, READSTAT_TYPE_DOUBLE, 0);
        if (!vars[j])
            goto done;
        readstat_variable_set_label(vars[j], "a variable label");
    }
    if (spss)
        for (int s = 0; s < 52; s++)
        {
            char name[40], text[40];
            snprintf(name, sizeof(name), "set%d", s);
            readstat_label_set_t *set = readstat_add_label_set(w, READSTAT_TYPE_DOUBLE, name);
            if (!set)
                goto done;
            for (int k = 0; k < LABELS; k++)
            {
                snprintf(text, sizeof(text), "label %d", k);
                readstat_label_double_value(set, k, text);
            }
            readstat_variable_set_label_set(vars[6 + s], set);
            if (!s)
                for (int j = 0; j < 5; j++)
                    readstat_variable_set_label_set(vars[j], set);
        }
    e = !strcmp(kind, "sas") ? readstat_begin_writing_sas7bdat(w, b, ROWS)
        : spss               ? readstat_begin_writing_sav(w, b, ROWS)
                             : readstat_begin_writing_xport(w, b, ROWS);
    for (int i = 0; e == READSTAT_OK && i < ROWS; i++)
    {
        e = readstat_begin_row(w);
        for (int j = 0; e == READSTAT_OK && j < VARS; j++)
            e = j == 5 ? readstat_insert_string_value(w, vars[j], "text")
                       : readstat_insert_double_value(w, vars[j], i * 100 + j);
        if (e == READSTAT_OK)
            e = readstat_end_row(w);
    }
    if (e == READSTAT_OK)
        e = readstat_end_writing(w);
done:
    readstat_writer_free(w);
    return e;
}

typedef struct { long variables, labels, values; double sum; } totals;

static int on_variable(int i, readstat_variable_t *v, const char *set, void *ctx)
{
    (void)i; (void)set;
    ((totals *)ctx)->variables += (long)strlen(readstat_variable_get_name(v));
    return READSTAT_HANDLER_OK;
}
static int on_label(const char *set, readstat_value_t value, const char *label, void *ctx)
{
    (void)set; (void)value;
    ((totals *)ctx)->labels += (long)strlen(label);
    return READSTAT_HANDLER_OK;
}
static int on_value(int i, readstat_variable_t *v, readstat_value_t value, void *ctx)
{
    totals *t = ctx;
    (void)i; (void)v;
    t->values++;
    if (readstat_value_type(value) == READSTAT_TYPE_DOUBLE)
        t->sum += readstat_double_value(value);
    else
        t->sum += (double)strlen(readstat_string_value(value));
    return READSTAT_HANDLER_OK;
}

static readstat_error_t read_file(const char *kind, const char *path, totals *t)
{
    memset(t, 0, sizeof(*t));
    readstat_parser_t *p = readstat_parser_init();
    if (!p)
        return READSTAT_ERROR_MALLOC;
    readstat_set_variable_handler(p, on_variable);
    readstat_set_value_label_handler(p, on_label);
    readstat_set_value_handler(p, on_value);
    readstat_error_t e = !strcmp(kind, "sas")   ? readstat_parse_sas7bdat(p, path, t)
                         : !strcmp(kind, "sav") ? readstat_parse_sav(p, path, t)
                                                : readstat_parse_xport(p, path, t);
    readstat_parser_free(p);
    return e;
}

int main(int argc, char **argv)
{
    static const char *const kinds[] = {"sas", "sav", "xpt5", "xpt8"};
    assert(argc == 2);
    for (size_t k = 0; k < sizeof(kinds) / sizeof(*kinds); k++)
    {
        fail_at = 0;
        assert(write_file(kinds[k], &expected) == READSTAT_OK);
        char path[4096];
        snprintf(path, sizeof(path), "%s/%s", argv[1], kinds[k]);
        FILE *f = fopen(path, "wb");
        assert(f && fwrite(expected.bytes, 1, expected.n, f) == expected.n && !fclose(f));
        long failed = 0;
        for (fail_at = 1;; fail_at++)
        {
            calls = 0;
            readstat_error_t e = write_file(kinds[k], &output);
            if (e == READSTAT_OK)
                assert(output.n == expected.n && !memcmp(output.bytes, expected.bytes, output.n));
            else
                failed++;
            if (calls < fail_at)
                break;
        }
        const long writes = fail_at - 1;
        assert(failed);
        totals want, got;
        fail_at = 0;
        assert(read_file(kinds[k], path, &want) == READSTAT_OK);
        assert(want.values == VARS * ROWS);
        for (fail_at = 1;; fail_at++)
        {
            calls = 0;
            if (read_file(kinds[k], path, &got) == READSTAT_OK)
                assert(!memcmp(&got, &want, sizeof(got)));
            if (calls < fail_at)
                break;
        }
        printf("%s: %ld allocations writing, %ld reading\n", kinds[k], writes, fail_at - 1);
    }
    return 0;
}
