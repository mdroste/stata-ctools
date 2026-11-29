/* cexport's mapped writer must not map blocks it could not reserve (a full
 * disk would fault with SIGBUS); positioned writes extend past the pre-size. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include <assert.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
static int reserve_error;
static int test_reserve(int fd, size_t size) { (void)fd; (void)size; return reserve_error; }
#define CEXPORT_IO_TEST_RESERVE test_reserve
#include "cexport/cexport_io.c"
static void contents(const char *path, const char *expected, size_t n)
{
    char *buf = malloc(n + 1);
    FILE *fp = fopen(path, "rb");
    assert(buf && fp);
    assert(fread(buf, 1, n + 1, fp) == n);
    fclose(fp);
    assert(!memcmp(buf, expected, n));
    free(buf);
}
int main(void)
{
    char path[] = "/tmp/ctools-io-export-XXXXXX";
    int fd = mkstemp(path);
    assert(fd >= 0);
    close(fd);
    cexport_io_file file;
    reserve_error = ENOSPC;
    assert(!cexport_io_open(&file, path, CEXPORT_IO_MMAP, CEXPORT_IO_FLAG_NONE));
    assert(cexport_io_presize(&file, 1 << 20) == CEXPORT_IO_UNRESERVED);
    assert(file.mapped_data == NULL && strstr(file.error_message, "cannot reserve"));
    assert(!cexport_io_close(&file, 0));
    reserve_error = 0;
    assert(!cexport_io_open(&file, path, CEXPORT_IO_MMAP, CEXPORT_IO_FLAG_NONE));
    assert(!cexport_io_presize(&file, 4096) && file.mapped_data != NULL);
    assert(cexport_io_write_at(&file, "mapped", 6, 0) == 6);
    assert(cexport_io_write_at(&file, "x", 1, 4096) == -1);
    assert(!cexport_io_close(&file, 6));
    contents(path, "mapped", 6);
    char rows[6500];
    cexport_io_batch_entry entries[65];
    for (int i = 0; i < 65; i++) {
        memset(rows + 100 * i, 'a' + i % 26, 100);
        entries[i].buf = rows + 100 * i;
        entries[i].len = 100;
        entries[i].offset = 100 * (size_t)i;
    }
    assert(!cexport_io_open(&file, path, CEXPORT_IO_PWRITE, CEXPORT_IO_FLAG_NONE));
    assert(!cexport_io_presize(&file, 1024));
    assert(cexport_io_write_batch(&file, entries, 65) == 6500);
    assert(cexport_io_write_at(&file, "!", 1, 6500) == 1);
    assert(!cexport_io_close(&file, 6501));
    char expected[6501];
    memcpy(expected, rows, 6500);
    expected[6500] = '!';
    contents(path, expected, 6501);
    unlink(path);
    puts("PASS cexport I/O reservation fallback and growth past the pre-size");
    return 0;
}
