/* .xls reading under allocation failures: every one is LIBXLS_ERROR_MALLOC, and
 * nothing stays allocated. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include "stplugin.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
ST_plugin mock;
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
#include "vendor/libxls/src/ole.c"
#include "vendor/libxls/src/endian.c"
#include "vendor/libxls/src/locale.c"
#include "vendor/libxls/src/xlstool.c"
#include "vendor/libxls/src/xls.c"

static xls_error_t scan(const char *path) {
    xls_error_t error = LIBXLS_OK;
    xlsWorkBook *book = xls_open_file(path, "UTF-8", &error);
    if (!book)
        return error;
    for (unsigned s = 0; !error && s < book->sheets.count; s++) {
        xlsWorkSheet *sheet = xls_getWorkSheet(book, (int)s);
        error = sheet ? xls_parseWorkSheet(sheet) : LIBXLS_ERROR_MALLOC;
        xls_close_WS(sheet);
    }
    xls_close_WB(book);
    return error;
}
int main(int argc, char **argv) {
    assert(argc > 1);
    for (int file = 1; file < argc; file++) {
        fail_at = calls = 0;
        assert(scan(argv[file]) == LIBXLS_OK && !alive);
        int total = calls;
        assert(total > 20);
        for (fail_at = 1; fail_at <= total; fail_at++) {
            calls = 0;
            xls_error_t error = scan(argv[file]);
            assert(error == LIBXLS_ERROR_MALLOC);
            assert(!alive);
        }
        printf("%s: %d failed allocations\n", argv[file], total);
    }
    return 0;
}
