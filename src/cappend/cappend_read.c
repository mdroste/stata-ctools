/*
 * cappend_read.c - the record layout of a .dta file and positional reads
 * of it, without the SPI (see cappend_internal.h).
 */
#if defined(__linux__) && !defined(_GNU_SOURCE)
#define _GNU_SOURCE /* pread */
#endif
#include <limits.h>
#include <stdlib.h>
#include "cappend_internal.h"
#include "ctools_file.h"
#ifndef _WIN32
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

int capp_layout(const ctools_dta_schema *s, size_t *offsets, size_t *width)
{
    size_t w = 0;
    for (size_t k = 0; k < s->nvars; k++)
    {
        size_t bytes = capp_type_bytes(s->vars[k].type);
        if (!bytes)
            return 1;
        offsets[k] = w;
        w += bytes;
    }
    *width = w;
    return 0;
}

int capp_records_complete(const ctools_dta_schema *s, size_t width, uint64_t file_size)
{
    const uint64_t tail = 7; /* </data> */
    if (s->data_offset > file_size || s->strls_offset > file_size)
        return 0;
    if (width && s->nobs > (file_size - s->data_offset) / width)
        return 0;
    return s->data_offset + s->nobs * (uint64_t)width + tail == s->strls_offset;
}

int capp_file_open(capp_file *f, const char *path)
{
    memset(f, 0, sizeof(*f));
#ifdef _WIN32
    HANDLE h = ctools_create_file(path, GENERIC_READ, FILE_SHARE_READ | FILE_SHARE_WRITE,
                                  OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL);
    if (h == INVALID_HANDLE_VALUE)
        return 601;
    LARGE_INTEGER size;
    if (!GetFileSizeEx(h, &size))
    {
        CloseHandle(h);
        return 601;
    }
    f->handle = h;
    f->size = (uint64_t)size.QuadPart;
#else
    int fd = open(path, O_RDONLY | O_CLOEXEC);
    if (fd < 0)
        return 601;
    struct stat st;
    if (fstat(fd, &st) != 0 || st.st_size < 0)
    {
        close(fd);
        return 601;
    }
    f->fd = fd;
    f->size = (uint64_t)st.st_size;
#endif
    f->open = 1;
    return 0;
}

int capp_file_read(const capp_file *f, void *buf, size_t n, uint64_t offset)
{
    unsigned char *at = (unsigned char *)buf;
    while (n)
    {
#ifdef _WIN32
        DWORD piece = n > (1u << 30) ? (1u << 30) : (DWORD)n, got = 0;
        OVERLAPPED ov;
        memset(&ov, 0, sizeof(ov));
        ov.Offset = (DWORD)(offset & 0xFFFFFFFFu);
        ov.OffsetHigh = (DWORD)(offset >> 32);
        if (!ReadFile((HANDLE)f->handle, at, piece, &got, &ov) || got == 0)
            return 692;
#else
        size_t piece = n > ((size_t)1 << 30) ? ((size_t)1 << 30) : n;
        ssize_t got = pread(f->fd, at, piece, (off_t)offset);
        if (got < 0 && errno == EINTR)
            continue;
        if (got <= 0)
            return 692;
#endif
        at += (size_t)got;
        n -= (size_t)got;
        offset += (uint64_t)got;
    }
    return 0;
}

void capp_file_close(capp_file *f)
{
    if (!f || !f->open)
        return;
#ifdef _WIN32
    CloseHandle((HANDLE)f->handle);
#else
    close(f->fd);
#endif
    memset(f, 0, sizeof(*f));
}
