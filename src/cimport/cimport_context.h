/*
 * cimport_context.h
 * Internal context structure for cimport
 *
 * Contains the main CImportContext struct and related types.
 * This header is shared between cimport_impl.c and helper modules.
 */

#ifndef CIMPORT_CONTEXT_H
#define CIMPORT_CONTEXT_H

#include <stdlib.h>
#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>
#include <stdatomic.h>
#include <pthread.h>

#include "../ctools_arena.h"
#include "cimport_parse.h"
#include "cimport_encoding.h"
#include "cimport_cache.h"

#ifdef _WIN32
#include <windows.h>
#define CIMPORT_WINDOWS 1
#endif

/* Warning tracking for malformed data */
#define CIMPORT_MAX_WARNINGS 10

/* Maximum variable name length (from ctools_config.h) */
#ifndef CTOOLS_MAX_VARNAME_LEN
#define CTOOLS_MAX_VARNAME_LEN 128
#endif

/* ============================================================================
 * Type Definitions
 * ============================================================================ */

typedef enum {
    CIMPORT_COL_UNKNOWN = 0,
    CIMPORT_COL_NUMERIC,
    CIMPORT_COL_STRING
} CImportColumnType;

typedef enum {
    CIMPORT_NUM_DOUBLE = 0,
    CIMPORT_NUM_FLOAT,
    CIMPORT_NUM_LONG,
    CIMPORT_NUM_INT,
    CIMPORT_NUM_BYTE
} CImportNumericSubtype;

typedef struct {
    char name[CTOOLS_MAX_VARNAME_LEN + 1];
    CImportColumnType type;
    int max_strlen;
    int inference_width;
    uint64_t pre_range_bytes; /* text bytes of the rows between an explicit header and rowrange() */
    int pre_range_width;      /* the widest of those rows' values */
    bool use_strl;
    CImportNumericSubtype num_subtype;
    bool is_integer;
    double min_value;
    double max_value;
    double int_min_value;    /* Extrema over the integer-valued entries */
    double int_max_value;
    bool column_has_quotes;  /* Aggregated from all chunks: any quotes in this column */
} CImportColumnInfo;

typedef struct {
    bool seen_string;
    int max_field_len;
    bool has_quotes;      /* Any quotes seen in this column's fields */
    bool num_nonint;      /* A parsed numeric value was not an integer */
    int max_decoded_len;  /* Longest value after quote/line-ending decoding */
    uint64_t decoded_bytes;  /* Sum of decoded lengths (strL width heuristic) */
    double num_min;       /* Numeric extrema over parsed values */
    double num_max;
    double int_min;       /* Extrema over integer-valued parsed values */
    double int_max;
} CImportColumnParseStats;

typedef struct {
    CImportParsedRow **rows;
    size_t file_start, file_end; /* Byte range for bounded-memory reparsing */
    CImportCachedBlock *cache, *cache_tail;
    size_t cached_rows;
    uint64_t uncached_start; /* End of cached prefix; suffix is reparsed on load */
    size_t num_rows;
    size_t capacity;
    ctools_arena arena;
    CImportColumnParseStats *col_stats;
    int num_col_stats;
    int max_fields_in_chunk;
} CImportParsedChunk;

typedef struct {
    double *numeric_data;
    char **string_data;
    ctools_arena string_arena;
    size_t count;
} CImportColumnCache;

/* Numeric type forcing mode */
typedef enum {
    CIMPORT_NUMTYPE_AUTO = 0,   /* Auto-detect optimal type */
    CIMPORT_NUMTYPE_FLOAT,      /* Force all numerics to float */
    CIMPORT_NUMTYPE_DOUBLE      /* Force all numerics to double */
} CImportNumericTypeMode;

/* Empty line handling mode */
typedef enum {
    CIMPORT_EMPTYLINES_SKIP = 0,  /* Skip empty lines (default) */
    CIMPORT_EMPTYLINES_FILL       /* Include empty lines as missing */
} CImportEmptyLinesMode;

/* Column type overrides, resolved once per column before parsing */
enum { CIMPORT_FORCE_NONE = 0, CIMPORT_FORCE_NUMERIC = 1, CIMPORT_FORCE_STRING = 2 };

/* Main context structure */
typedef struct CImportContext {
    char *file_data;
    size_t file_size;
    char *mmap_data;      /* Original mmap pointer (for munmap) */
    size_t mmap_size;     /* Original mmap size (for munmap) */
    /* The mapped file's identity when mapped: the load re-checks it. */
    long long source_size, source_mtime;
    unsigned long long source_ino;
    char *filename;
    CImportColumnInfo *columns;
    int num_columns;
    size_t total_rows;
    char delimiter;
    char quote_char;
    bool has_header;
    size_t first_line, last_line; /* rowrange(): physical file lines, 0 for an open bound */
    size_t pre_range_rows;  /* rows between an explicit header and rowrange(): in native's mean width */
    int header_row;         /* 1-based row number for header (1 = first row, 0 = no header) */
    int skip_rows;          /* Number of rows to skip at start of file */
    size_t first_row_offset; /* File offset of the first row read: header or first data row */
    CImportBindQuotesMode bindquotes;
    bool retain_quotes;
    bool strip_quotes_all;
    CImportParsedChunk *chunks;
    int num_chunks;
    CImportColumnCache *col_cache;
    int num_threads;
    atomic_int error_code;
    char error_message[256];
    bool is_loaded;
    bool cache_ready;
    bool stream_rows; /* Only the header is retained; data rows are reparsed on load */
    bool compact_rows; /* Typed blocks, with a bounded uncached suffix per chunk */
    CImportCacheBudget cache_budget;
    bool verbose;
    int max_fields_seen;
    double time_mmap;
    double time_parse;
    double time_type_infer;
    double time_cache;

    /* New options */
    CImportNumericTypeMode numeric_type_mode;  /* asfloat/asdouble */
    char decimal_separator;      /* decimalseparator (default '.') */
    char group_separator;        /* groupseparator (default '\0' = none) */
    CImportEmptyLinesMode emptylines_mode;  /* emptylines handling */
    int max_quoted_rows;         /* maxquotedrows for type inference */

    /* Column type overrides (NULL = no override) */
    int *force_numeric_cols;     /* Array of 1-based column indices to force numeric */
    int num_force_numeric;
    int *force_string_cols;      /* Array of 1-based column indices to force string */
    int num_force_string;
    unsigned char *col_force;    /* Per column: CIMPORT_FORCE_* */
    /* colrange(): file columns [col_first, col_last) become variables 1.. in
     * order (col_last 0 = through the last column). Header detection,
     * generated names and the numericcols()/stringcols() numbers refer to
     * the selected columns only, as in native. */
    int col_first;
    int col_last;
    bool plain_numbers;          /* Default grammar: single-pass plain number parser applies */
    bool quoted_rows_in_parse;   /* maxquotedrows() is checked by the chunk parse */
    uint64_t strl_bytes;         /* Decoded text of the selected strL columns */
    void *blobmem;               /* In-memory strL transfer (CImportBlobMem blocks) */
    size_t nblobmem;
    int nblobcols;

    /* Encoding support */
    CImportEncoding encoding;           /* Detected or specified encoding */
    CImportEncoding requested_encoding; /* User-requested encoding (0 = auto) */
    char reported_encoding[256];        /* Native r(encoding), before UTF-8 conversion */
    char *converted_data;               /* UTF-8 converted data (NULL if no conversion) */
    size_t converted_size;              /* Size of converted data */
    bool quoted_cr;                     /* A strict quoted field holds a lone CR, which ends a line */
    double time_encoding;               /* Time spent on encoding detection/conversion */

    /* Warning tracking for unmatched quotes */
    size_t unmatched_quote_rows[CIMPORT_MAX_WARNINGS]; /* row start offsets, ascending */
    int num_unmatched_quote_warnings;
    pthread_mutex_t warning_mutex;
#ifdef CIMPORT_WINDOWS
    HANDLE file_handle;
    HANDLE mapping_handle;
#endif
} CImportContext;

#endif /* CIMPORT_CONTEXT_H */
