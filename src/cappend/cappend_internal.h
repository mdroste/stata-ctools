#ifndef CAPPEND_INTERNAL_H
#define CAPPEND_INTERNAL_H
/*
 * cappend: reading the observations of a .dta file (format 118 or 119,
 * little-endian) without the SPI.
 *
 * A record holds the variables in file order, packed without alignment:
 * byte 1, int 2, long 4, float 4 and double 8 bytes, str# its width
 * (NUL-padded; a value of full width has no terminator) and strL 8 bytes.
 * Each value is decoded to the double the SPI takes, with the 27 missing
 * values . and .a to .z as Stata's double missing values (see
 * docs/development/DTA_WRITER.md for the encodings). The functions here do
 * not call the SPI, so the native tests run them on files the .dta writer
 * produced.
 *
 * Column indices are zero-based positions in the file's variables.
 */
#include <stddef.h>
#include <stdint.h>
#include <string.h>
#include "formats/ctools_dta_schema.h"

typedef enum
{
    CAPP_SKIP = 0, /* nothing to write (a string/numeric mismatch under force) */
    CAPP_BYTE,
    CAPP_INT,
    CAPP_LONG,
    CAPP_FLOAT,
    CAPP_DOUBLE,
    CAPP_STR,  /* str#: width bytes */
    CAPP_STRL, /* strL: the plugin cannot write these */
    CAPP_BAD   /* not a storage type */
} capp_kind;

static inline capp_kind capp_kind_of(uint16_t type)
{
    if (type >= 1 && type <= CTOOLS_DTA_CODE_STR_MAX)
        return CAPP_STR;
    switch (type)
    {
    case CTOOLS_DTA_CODE_BYTE:
        return CAPP_BYTE;
    case CTOOLS_DTA_CODE_INT:
        return CAPP_INT;
    case CTOOLS_DTA_CODE_LONG:
        return CAPP_LONG;
    case CTOOLS_DTA_CODE_FLOAT:
        return CAPP_FLOAT;
    case CTOOLS_DTA_CODE_DOUBLE:
        return CAPP_DOUBLE;
    case CTOOLS_DTA_CODE_STRL:
        return CAPP_STRL;
    default:
        return CAPP_BAD;
    }
}

/* Bytes of a value of this storage type in a record (0: not a type). */
static inline size_t capp_type_bytes(uint16_t type)
{
    switch (capp_kind_of(type))
    {
    case CAPP_BYTE:
        return 1;
    case CAPP_INT:
        return 2;
    case CAPP_LONG:
    case CAPP_FLOAT:
        return 4;
    case CAPP_DOUBLE:
    case CAPP_STRL:
        return 8;
    case CAPP_STR:
        return type;
    default:
        return 0;
    }
}

/* Stata's double missing value number m: 0 is ., 1..26 are .a to .z. */
static inline double capp_missing(unsigned m)
{
    uint64_t bits = 0x7FE0000000000000ULL + ((uint64_t)m << 40);
    double d;
    memcpy(&d, &bits, sizeof(d));
    return d;
}

/* The files are little-endian, as every platform ctools builds for. */
static inline double capp_byte(const unsigned char *p)
{
    int v = (int)(signed char)p[0];
    return v <= 100 ? (double)v : capp_missing((unsigned)(v - 101));
}

static inline double capp_int(const unsigned char *p)
{
    int16_t v;
    memcpy(&v, p, sizeof(v));
    return v <= 32740 ? (double)v : capp_missing((unsigned)(v - 32741));
}

static inline double capp_long(const unsigned char *p)
{
    int32_t v;
    memcpy(&v, p, sizeof(v));
    return v <= 2147483620 ? (double)v : capp_missing((unsigned)(v - 2147483621));
}

static inline double capp_float(const unsigned char *p)
{
    uint32_t bits;
    memcpy(&bits, p, sizeof(bits));
    /* positive patterns from 0x7F000000 on are missing; .a to .z step 0x800 */
    if (bits >= 0x7F000000u && bits < 0x80000000u)
    {
        uint32_t m = (bits - 0x7F000000u) >> 11;
        return capp_missing(m <= 26 && !(bits & 0x7FFu) ? m : 0);
    }
    float f;
    memcpy(&f, p, sizeof(f));
    return (double)f;
}

static inline double capp_double(const unsigned char *p)
{
    double d;
    memcpy(&d, p, sizeof(d));
    return d;
}

/* The value of a numeric cell (kind CAPP_BYTE .. CAPP_DOUBLE). */
static inline double capp_numeric(capp_kind kind, const unsigned char *p)
{
    switch (kind)
    {
    case CAPP_BYTE:
        return capp_byte(p);
    case CAPP_INT:
        return capp_int(p);
    case CAPP_LONG:
        return capp_long(p);
    case CAPP_FLOAT:
        return capp_float(p);
    default:
        return capp_double(p);
    }
}

/* A str# cell of width bytes into out[width + 1], NUL-terminated; returns
 * its length. */
static inline size_t capp_string(const unsigned char *p, size_t width, char *out)
{
    const unsigned char *nul = (const unsigned char *)memchr(p, 0, width);
    size_t n = nul ? (size_t)(nul - p) : width;
    memcpy(out, p, n);
    out[n] = '\0';
    return n;
}

/* The record layout of a file: offsets[k] of each of its nvars columns and
 * the record width. Returns 0, or 1 when a variable has no storage type
 * this reader knows. */
int capp_layout(const ctools_dta_schema *s, size_t *offsets, size_t *width);

/* 1 when the file of file_size bytes holds every record the description
 * announces, ending exactly at </data> before the strls section. */
int capp_records_complete(const ctools_dta_schema *s, size_t width, uint64_t file_size);

/* Positional reads that several threads may issue at once. */
typedef struct
{
#ifdef _WIN32
    void *handle;
#else
    int fd;
#endif
    uint64_t size;
    int open;
} capp_file;

/* Returns 0, or 601 when the file cannot be opened or measured. A zeroed
 * capp_file, or one that failed to open, may be closed. */
int capp_file_open(capp_file *f, const char *path);
/* Reads exactly n bytes at offset into buf; returns 0, or 692. */
int capp_file_read(const capp_file *f, void *buf, size_t n, uint64_t offset);
void capp_file_close(capp_file *f); /* idempotent */

#endif /* CAPPEND_INTERNAL_H */
