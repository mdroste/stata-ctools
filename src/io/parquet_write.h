/* Native Parquet writer for cexport parquet.
 *
 * Two layers, neither of which calls Stata:
 *
 *   parquet_encode.c  byte buffers, the Thrift compact protocol (writing),
 *                     the RLE/bit-packed hybrid, Snappy and Gzip compression
 *   parquet_writer.c  a file of flat columns: a row group is added column by
 *                     column, each column chunk split into pages that are
 *                     encoded and compressed in parallel, then written in
 *                     order; the footer (FileMetaData) is written on close
 *
 * The Stata side (parquet_export.c) loads the data and hands columns over.
 *
 * Files follow the Apache Parquet format: version 2 metadata, data pages v1,
 * PLAIN values, RLE definition levels, and dictionary pages (PLAIN) with
 * RLE_DICTIONARY data pages for text columns that repeat. Statistics (min,
 * max and null count) are written for every column chunk, with the column
 * orders that let readers use them. */
#ifndef CTOOLS_PARQUET_WRITE_H
#define CTOOLS_PARQUET_WRITE_H

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

/* ---------------------------------------------------------------------------
   Byte buffers
   --------------------------------------------------------------------------- */
typedef struct
{
    uint8_t *p;
    size_t n, cap;
    int failed; /* an allocation failed: every later append is a no-op */
} pqw_buf;

int pqw_reserve(pqw_buf *b, size_t extra);
void pqw_put(pqw_buf *b, const void *src, size_t n);
void pqw_byte(pqw_buf *b, uint8_t v);
void pqw_u32le(pqw_buf *b, uint32_t v);
void pqw_varint(pqw_buf *b, uint64_t v);
void pqw_buf_free(pqw_buf *b);

/* ---------------------------------------------------------------------------
   Thrift compact protocol (writing). Fields are written in increasing id
   order within a struct; structs nest up to PQW_THRIFT_DEPTH deep.
   --------------------------------------------------------------------------- */
#define PQW_THRIFT_DEPTH 16
typedef struct
{
    pqw_buf *b;
    int16_t last[PQW_THRIFT_DEPTH];
    int depth;
} pqw_thrift;

enum
{
    PQW_T_TRUE = 1,
    PQW_T_FALSE = 2,
    PQW_T_BYTE = 3,
    PQW_T_I16 = 4,
    PQW_T_I32 = 5,
    PQW_T_I64 = 6,
    PQW_T_DOUBLE = 7,
    PQW_T_BINARY = 8,
    PQW_T_LIST = 9,
    PQW_T_STRUCT = 12
};

void pqw_thrift_init(pqw_thrift *t, pqw_buf *b);
void pqw_field_i32(pqw_thrift *t, int id, int32_t v);
void pqw_field_i64(pqw_thrift *t, int id, int64_t v);
void pqw_field_bool(pqw_thrift *t, int id, int v);
void pqw_field_i8(pqw_thrift *t, int id, int8_t v);
void pqw_field_i16(pqw_thrift *t, int id, int16_t v);
void pqw_field_binary(pqw_thrift *t, int id, const void *s, size_t n);
void pqw_field_string(pqw_thrift *t, int id, const char *s);
/* A struct field: begin, its fields, end. */
void pqw_struct_begin(pqw_thrift *t, int id);
void pqw_struct_end(pqw_thrift *t);
/* A list field of n elements of type etype; elements follow: plain values
   with the pqw_elem_* calls, structs with pqw_elem_struct_begin/end. */
void pqw_list_begin(pqw_thrift *t, int id, int etype, size_t n);
void pqw_elem_i32(pqw_thrift *t, int32_t v);
void pqw_elem_string(pqw_thrift *t, const char *s);
void pqw_elem_struct_begin(pqw_thrift *t);
/* The top-level struct is ended with pqw_stop. */
void pqw_stop(pqw_thrift *t);

/* ---------------------------------------------------------------------------
   Encoders
   --------------------------------------------------------------------------- */
/* RLE/bit-packed hybrid of n values of bit width w (1..32), without the
   length prefix. */
void pqw_rle(pqw_buf *b, const uint32_t *v, size_t n, int w);
/* Definition levels (max level 1) from validity bytes, as RLE runs of one bit:
   the 4-byte length prefix and the runs. */
void pqw_def_levels(pqw_buf *b, const uint8_t *valid, size_t n);

/* Snappy (raw block format). Bound: the most bytes n bytes can take. */
size_t pqw_snappy_bound(size_t n);
size_t pqw_snappy_compress(const uint8_t *src, size_t n, uint8_t *dst);
/* Gzip member (RFC 1952) of n bytes at level 1..9; 0 or an error. */
int pqw_gzip_compress(const uint8_t *src, size_t n, int level, pqw_buf *out);

/* ---------------------------------------------------------------------------
   Writer
   --------------------------------------------------------------------------- */
typedef enum
{
    PQW_INT8,      /* INT32 annotated INT(8, signed): Stata byte */
    PQW_INT16,     /* INT32 annotated INT(16, signed): Stata int */
    PQW_INT32,     /* INT32: Stata long */
    PQW_FLOAT,     /* FLOAT */
    PQW_DOUBLE,    /* DOUBLE */
    PQW_DATE,      /* INT32 DATE, days since 1970-01-01 (Stata %td) */
    PQW_TIMESTAMP, /* INT64 TIMESTAMP(MILLIS, not adjusted to UTC) (Stata %tc) */
    PQW_STRING     /* BYTE_ARRAY STRING (UTF-8), required: never null */
} pqw_kind;

enum
{
    PQW_CODEC_NONE = 0,
    PQW_CODEC_SNAPPY = 1,
    PQW_CODEC_GZIP = 2
};

/* One column of the rows of a row group, as Stata's data arrive: doubles
   (Stata's missing values, at or above 8.988e307, are written as nulls) or
   NUL-terminated text. Values are converted to the column's kind: dates
   shifted to 1970, %tc milliseconds to 1970. */
typedef struct
{
    const double *dbl;
    char *const *str;
    const uint32_t *len; /* text: each value's bytes, or NULL for NUL-terminated
                            values; with lengths, values may hold NUL bytes */
} pqw_column_data;

typedef struct pqw_writer pqw_writer;

/* Opens path for writing (it is created or truncated). Columns are named and
   typed up front; names are copied. codec PQW_CODEC_*, level for gzip.
   Returns NULL and a message in err on failure. */
pqw_writer *pqw_open(const char *path, int ncols, const char *const *names, const pqw_kind *kinds,
                     int codec, int level, char *err, size_t errcap);
/* Rows in the next row group (at least one), then each column of it, in
   column order (a column may be added in several calls of consecutive
   columns). Columns are encoded with up to threads OpenMP threads. */
int pqw_rowgroup_begin(pqw_writer *w, size_t nrows);
int pqw_add_columns(pqw_writer *w, int first, int count, const pqw_column_data *cols, int threads);
/* After 459 from pqw_add_columns: the column holding text that is not UTF-8,
 * or a date beyond Parquet's range (-1: none) */
int pqw_bad_column(const pqw_writer *w);
int pqw_rowgroup_end(pqw_writer *w);
/* File key-value metadata, written in the footer: copied. */
int pqw_add_kv(pqw_writer *w, const char *key, const char *value, size_t vlen);
/* Writes the footer and closes the file: 0 or an error (message in err). The
   writer is freed either way. */
int pqw_close(pqw_writer *w, char *err, size_t errcap);
/* A function the encoding threads poll; nonzero stops with PQW_ERR_CANCEL. */
void pqw_set_cancel(pqw_writer *w, int (*fn)(void));
/* Frees the writer without writing a footer (the caller removes the file). */
void pqw_abort(pqw_writer *w);
/* Bytes written so far and row groups finished. */
int64_t pqw_bytes(const pqw_writer *w);
int pqw_rowgroups(const pqw_writer *w);
/* Seconds spent encoding and writing (summed over calls). Pages are written
   by a helper thread while the caller goes on, so writing overlaps the
   caller's work; pqw_wait_time is how long the caller waited for it. */
void pqw_times(const pqw_writer *w, double *encode, double *write);
double pqw_wait_time(const pqw_writer *w);
/* Waits until every queued page is written: 0 or the write error. */
int pqw_finish(pqw_writer *w);

/* Error codes: Stata return codes */
#define PQW_ERR_MEMORY 920
#define PQW_ERR_WRITE 693
#define PQW_ERR_OPEN 603
#define PQW_ERR_ARG 198
#define PQW_ERR_CANCEL 1

#endif
