/* ctools: failed allocations in libxls. Include after every system header.
 *
 * Many callers here treat a NULL string as "absent", so each failure also sets
 * a flag. xls_open_file(), xls_open_buffer() and xls_parseWorkSheet() clear it
 * on entry and return LIBXLS_ERROR_MALLOC when it is set on exit: no cell,
 * name or format is lost without an error. */
#ifndef XLS_ALLOC_H
#define XLS_ALLOC_H

#include <stdlib.h>
#include <string.h>

extern _Thread_local int xls_alloc_failed; /* xlstool.c */

static inline void *xls_checked(void *block) {
    if (!block)
        xls_alloc_failed = 1;
    return block;
}
static inline void *xls_checked_malloc(size_t size) {
    return xls_checked(malloc(size ? size : 1));
}
static inline void *xls_checked_calloc(size_t count, size_t size) {
    return xls_checked(count && size ? calloc(count, size) : calloc(1, 1));
}
static inline void *xls_checked_realloc(void *block, size_t size) {
    return xls_checked(realloc(block, size ? size : 1));
}
static inline char *xls_checked_strdup(const char *text) {
    return xls_checked(strdup(text));
}

#undef malloc
#undef calloc
#undef realloc
#undef strdup
#define malloc(size) xls_checked_malloc(size)
#define calloc(count, size) xls_checked_calloc(count, size)
#define realloc(block, size) xls_checked_realloc(block, size)
#define strdup(text) xls_checked_strdup(text)

#endif
