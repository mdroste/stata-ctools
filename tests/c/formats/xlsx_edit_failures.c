/* An .xlsx edit under allocation failures: an error, or the workbook that the
 * undisturbed edit writes. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include "stplugin.h"
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static ST_plugin mock;
ST_plugin *_stata_ = &mock;
#include "../support/alloc.h"
static char *ts(const char *text, const char *file, int line) {
    size_t size = strlen(text) + 1;
    char *copy = tm(size, file, line);
    if (copy)
        memcpy(copy, text, size);
    return copy;
}
#undef strdup
#define strdup(text) ts(text, __FILE__, __LINE__)
#include "cexport/cexport_xlsx.c"
#include "ctools_text.c"
#include "formats/excel_address.c"
static ST_boolean missing(ST_double z) { return z >= 8.98846567431158e307; }

static ST_retcode save(char *name, char *value) { (void)name; (void)value; return 0; }

/* Names and checksums of every part. */
static unsigned long long parts(const char *path) {
    mz_zip_archive zip = {0};
    unsigned long long h = 0;
    assert(mz_zip_reader_init_file(&zip, path, 0));
    for (mz_uint i = 0; i < mz_zip_reader_get_num_files(&zip); i++) {
        mz_zip_archive_file_stat stat;
        assert(mz_zip_reader_file_stat(&zip, i, &stat));
        unsigned long long part = 1469598103934665603ULL;
        for (const char *c = stat.m_filename; *c; c++)
            part = (part ^ (unsigned char)*c) * 1099511628211ULL;
        h += (part ^ stat.m_crc32) * 1099511628211ULL;
    }
    mz_zip_reader_end(&zip);
    return h;
}
int main(int argc, char **argv) {
    assert(argc == 2);
    mock.ismissing = missing;
    mock.macresave = save;
    char base[1024], edited[1024];
    snprintf(base, sizeof(base), "%s/base.xlsx", argv[1]);
    snprintf(edited, sizeof(edited), "%s/edited.xlsx", argv[1]);
    char *names[2] = {"x", "day"};
    int types[2] = {5, 5};
    unsigned char codes[2] = {0, 1};
    double x[3] = {1.5, 2, 3}, day[3] = {22000, 22001, 22002};
    stata_variable vars[2];
    memset(vars, 0, sizeof(vars));
    vars[0].nobs = vars[1].nobs = 3;
    vars[0].data.dbl = x;
    vars[1].data.dbl = day;
    ctools_filtered_data data;
    memset(&data, 0, sizeof(data));
    data.data.nobs = 3;
    data.data.nvars = 2;
    data.data.vars = vars;
    int total = 0, silent = 0;
    unsigned long long expected = 0;
    for (int step = -1; step <= total; step++) {
        XLSXExportContext ctx;
        xlsx_context_init(&ctx);
        ctx.nvars = 2;
        ctx.nobs = 3;
        ctx.varnames = names;
        ctx.vartypes = types;
        ctx.date_cols = codes;
        ctx.sheet_specified = true;
        snprintf(ctx.sheet_name, sizeof(ctx.sheet_name), "Data");
        snprintf(ctx.filename, sizeof(ctx.filename), "%s", step < 0 ? base : edited);
        calls = fail_at = 0;
        if (step < 0) {
            assert(!xlsx_write_file(&ctx, &data));
        } else {
            remove(edited);
            snprintf(ctx.input_filename, sizeof(ctx.input_filename), "%s", base);
            ctx.sheet_action = 1;
            ctx.start_row = 3;
            ctx.keepcellfmt = true;
            fail_at = step;
            ST_retcode rc = xlsx_edit_file(&ctx, &data);
            fail_at = 0;
            if (!step) {
                assert(!rc);
                total = calls;
                assert(total > 40);
                expected = parts(edited);
            } else if (!rc) {
                silent += parts(edited) != expected;
            } else {
                assert(rc == 920 || rc == 610);
                assert(ctx.error_message[0]);
            }
        }
        assert(!alive);
    }
    printf("%d failed allocations, %d wrong workbooks\n", total, silent);
    assert(!silent);
    return 0;
}
