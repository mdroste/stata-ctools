/* Temporary strL file shared by the CSV and binary-format importers.
 * See _cimport_read_blobs in cimport.ado and the block layout documented
 * in cimport_impl.c. A NULL source sends the values as bytes. */
#ifndef CTOOLS_CIMPORT_BLOB_H
#define CTOOLS_CIMPORT_BLOB_H

#include "ctools_file.h"

#define CIMPORT_BLOB_VERSION 3
#ifndef CIMPORT_BLOB_BLOCK_ROWS
#define CIMPORT_BLOB_BLOCK_ROWS 65536
#endif
#ifndef CIMPORT_BLOB_BLOCK_BYTES
#define CIMPORT_BLOB_BLOCK_BYTES ((uint64_t)64 << 20)
#endif

/* On Windows ask the cache manager to keep this short-lived file in memory.
 * The ado erases it once read. */
static inline FILE *cimport_open_temporary(const char *path)
{
#ifdef _WIN32
    HANDLE h = ctools_create_file(path, GENERIC_WRITE, FILE_SHARE_READ, CREATE_ALWAYS,
                                  FILE_ATTRIBUTE_TEMPORARY);
    if (h == INVALID_HANDLE_VALUE)
        return NULL;
    int fd = _open_osfhandle((intptr_t)h, _O_WRONLY | _O_BINARY);
    if (fd < 0)
    {
        CloseHandle(h);
        return NULL;
    }
    FILE *f = _fdopen(fd, "wb");
    if (!f)
        _close(fd);
    return f;
#else
    return ctools_fopen(path, "wb");
#endif
}

static inline int cimport_blob_header(FILE *out, uint32_t ncols, const char *source, size_t size)
{
    uint32_t head[3] = {CIMPORT_BLOB_VERSION, ncols, source ? 1u : 0u};
    double bytes = source ? (double)size : 0;
    uint32_t plen = source ? (uint32_t)strlen(source) : 0;
    if (fwrite(head, sizeof(head), 1, out) != 1 || fwrite(&bytes, sizeof(bytes), 1, out) != 1 ||
        fwrite(&plen, sizeof(plen), 1, out) != 1 || (plen && fwrite(source, 1, plen, out) != plen))
        return 693;
    return 0;
}

#endif
