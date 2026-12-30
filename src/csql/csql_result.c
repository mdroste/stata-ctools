/*
 * csql_result.c - the rows of a query, to a .dta file or to the screen.
 *
 * The rows arrive as DuckDB chunks (up to 2,048 rows each). They are kept
 * as they are: one pass over them, split across threads, measures what each
 * column needs (integer range, longest string, NUL bytes, ENUM dictionary),
 * which decides the Stata storage type as compress would; then ctools' .dta
 * writer pulls row groups of chunks through its producer interface on its
 * worker threads and the ado loads the file with use. Numeric NULL, NaN and
 * infinities become missing (.); string NULL becomes "".
 *
 * Storage: BOOLEAN byte; integers the narrowest of byte/int/long that holds
 * every value, else double; FLOAT float; DOUBLE and DECIMAL double; DATE long
 * %td; TIMESTAMP (any precision or zone, as UTC) double %tc; TIME double
 * %tcHH:MM:SS; VARCHAR str# up to 2,045 bytes, else strL; BLOB strL; ENUM
 * integer codes 1, 2, ... with a value label of the same name (name_1, ...
 * when an inherited label has that name). FLOAT past Stata's float range
 * (2^127) is missing, as DOUBLE past 2^1023 is.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "stplugin.h"
#include "csql/csql_internal.h"
#include "csql/csql_json.h"
#include "formats/ctools_dta.h"
#include "ctools_config.h"
#include "ctools_alloc.h"
#include "ctools_runtime.h"
#include "ctools_cancel.h"
#include "ctools_file.h"

/* ------------------------------------------------------------ columns */

typedef enum
{
    K_BOOL = 1,
    K_INT,     /* signed integers up to 64 bits */
    K_UINT,    /* unsigned up to 64 bits */
    K_HUGE,    /* HUGEINT */
    K_UHUGE,   /* UHUGEINT */
    K_FLOAT,
    K_DOUBLE,
    K_DECIMAL,
    K_DATE,
    K_TS,      /* timestamps: micros (scale to ms via div) */
    K_TIME,
    K_STRING,
    K_BLOB,
    K_ENUM,
    K_NULL,
    K_OTHER
} col_kind;

typedef struct
{
    char name[CSQL_NAME_BYTES];
    char *orig;      /* DuckDB's column name */
    int renamed;
    duckdb_type type;
    col_kind kind;
    int bytes;       /* K_INT/K_UINT: 1, 2, 4, 8 */
    double div;      /* K_TS: units per millisecond; K_TIME: units per ms; K_DECIMAL: 10^scale */
    duckdb_type internal; /* K_DECIMAL, K_ENUM storage */
    int scale;
    /* stats */
    int64_t imin, imax; /* exact for 64-bit kinds */
    double dmin, dmax;  /* K_HUGE, K_UHUGE, K_UINT above INT64_MAX */
    int any;
    size_t maxlen;
    int has_nul;
    uint64_t imprecise; /* integers beyond 2^53 stored as double */
    uint64_t nonfinite; /* NaN, infinities, out of Stata's range */
    int double_nulls; /* DOUBLE needs NULLs converted to Stata missing */
    /* enum */
    size_t ndict;
    char **dict;
    /* decision */
    ctools_dta_type stype;
    int width;
    char format[CSQL_FORMAT_BYTES];
    char vlabel[CSQL_NAME_BYTES];
    char label[CSQL_LABEL_BYTES];
    char period; /* K_DATE stored as a %tm, %tq, %th or %tw period: 'm', ... */
    /* the source variable the column takes its description from */
    const csql_source *vsrc;
    const csql_meta_var *vmeta;
} res_col;

/* The rows: chunks held here (fetched from a streaming result), or, with
 * random set, read by index from the materialized result whenever they are
 * needed, so that DuckDB's copy is the only one. */
typedef struct
{
    duckdb_data_chunk *chunks;
    uint64_t *starts; /* nchunks + 1 */
    size_t nchunks, cap;
    uint64_t nrows;
    int random;
    duckdb_result *res;
} res_rows;

/* A value label's value as text: .dta's integer codes 2147483621 + k are the
 * missing values . (k = 0) and .a-.z (k = 1..26), which Stata's own readers
 * (strtoreal in the plan, parqit's vallabs) take as text */
static void vlabel_value_text(char *buf, size_t cap, long v)
{
    if (v >= 2147483621L && v <= 2147483647L) {
        const long k = v - 2147483621L;
        if (k == 0) snprintf(buf, cap, ".");
        else snprintf(buf, cap, ".%c", (char)('a' + k - 1));
    } else {
        snprintf(buf, cap, "%ld", v);
    }
}

static col_kind kind_of(duckdb_logical_type lt, res_col *c)
{
    duckdb_type t = DK(get_type_id)(lt);
    c->type = t;
    c->div = 1;
    switch (t) {
    case DUCKDB_TYPE_BOOLEAN: return K_BOOL;
    case DUCKDB_TYPE_TINYINT: c->bytes = 1; return K_INT;
    case DUCKDB_TYPE_SMALLINT: c->bytes = 2; return K_INT;
    case DUCKDB_TYPE_INTEGER: c->bytes = 4; return K_INT;
    case DUCKDB_TYPE_BIGINT: c->bytes = 8; return K_INT;
    case DUCKDB_TYPE_UTINYINT: c->bytes = 1; return K_UINT;
    case DUCKDB_TYPE_USMALLINT: c->bytes = 2; return K_UINT;
    case DUCKDB_TYPE_UINTEGER: c->bytes = 4; return K_UINT;
    case DUCKDB_TYPE_UBIGINT: c->bytes = 8; return K_UINT;
    case DUCKDB_TYPE_HUGEINT: return K_HUGE;
    case DUCKDB_TYPE_UHUGEINT: return K_UHUGE;
    case DUCKDB_TYPE_FLOAT: return K_FLOAT;
    case DUCKDB_TYPE_DOUBLE: return K_DOUBLE;
    case DUCKDB_TYPE_DECIMAL:
        c->scale = DK(decimal_scale)(lt);
        c->internal = DK(decimal_internal_type)(lt);
        c->div = pow(10.0, c->scale);
        return K_DECIMAL;
    case DUCKDB_TYPE_DATE: return K_DATE;
    case DUCKDB_TYPE_TIMESTAMP:
    case DUCKDB_TYPE_TIMESTAMP_TZ: c->div = 1000; return K_TS;
    case DUCKDB_TYPE_TIMESTAMP_S: c->div = 0.001; return K_TS;
    case DUCKDB_TYPE_TIMESTAMP_MS: c->div = 1; return K_TS;
    case DUCKDB_TYPE_TIMESTAMP_NS:
    case DUCKDB_TYPE_TIMESTAMP_TZ_NS: c->div = 1000000; return K_TS;
    case DUCKDB_TYPE_TIME: c->div = 1000; return K_TIME;
    case DUCKDB_TYPE_TIME_NS: c->div = 1000000; return K_TIME;
    case DUCKDB_TYPE_VARCHAR: return K_STRING;
    case DUCKDB_TYPE_BLOB: return K_BLOB;
    case DUCKDB_TYPE_ENUM: {
        c->internal = DK(enum_internal_type)(lt);
        c->ndict = DK(enum_dictionary_size)(lt);
        c->dict = calloc(c->ndict ? c->ndict : 1, sizeof(char *));
        for (size_t k = 0; c->dict && k < c->ndict; k++) c->dict[k] = DK(enum_dictionary_value)(lt, (idx_t)k);
        return K_ENUM;
    }
    case DUCKDB_TYPE_SQLNULL: return K_NULL;
    default: return K_OTHER;
    }
}

/* Types csql stores directly; the others are cast to VARCHAR in SQL. */
int csql_type_supported(duckdb_type t)
{
    switch (t) {
    case DUCKDB_TYPE_BOOLEAN: case DUCKDB_TYPE_TINYINT: case DUCKDB_TYPE_SMALLINT:
    case DUCKDB_TYPE_INTEGER: case DUCKDB_TYPE_BIGINT: case DUCKDB_TYPE_UTINYINT:
    case DUCKDB_TYPE_USMALLINT: case DUCKDB_TYPE_UINTEGER: case DUCKDB_TYPE_UBIGINT:
    case DUCKDB_TYPE_HUGEINT: case DUCKDB_TYPE_UHUGEINT: case DUCKDB_TYPE_FLOAT:
    case DUCKDB_TYPE_DOUBLE: case DUCKDB_TYPE_DECIMAL: case DUCKDB_TYPE_DATE:
    case DUCKDB_TYPE_TIMESTAMP: case DUCKDB_TYPE_TIMESTAMP_TZ: case DUCKDB_TYPE_TIMESTAMP_S:
    case DUCKDB_TYPE_TIMESTAMP_MS: case DUCKDB_TYPE_TIMESTAMP_NS: case DUCKDB_TYPE_TIMESTAMP_TZ_NS:
    case DUCKDB_TYPE_TIME: case DUCKDB_TYPE_TIME_NS: case DUCKDB_TYPE_VARCHAR: case DUCKDB_TYPE_BLOB:
    case DUCKDB_TYPE_ENUM: case DUCKDB_TYPE_SQLNULL:
        return 1;
    default: return 0;
    }
}

static inline int row_valid(const uint64_t *valid, size_t i)
{
    return !valid || ((valid[i >> 6] >> (i & 63)) & 1);
}

/* A writable DuckDB validity mask can still describe a full vector. */
static inline int all_valid(const uint64_t *valid, size_t n)
{
    if (!valid) return 1;
    for (size_t i = 0; i < n / 64; i++)
        if (valid[i] != UINT64_MAX) return 0;
    return !(n % 64) || !(~valid[n / 64] & ((UINT64_C(1) << (n % 64)) - 1));
}

/* The 128-bit unsigned hi * 2^64 + lo, rounded once to the nearest double
 * (ties to even): the top 64 bits, with every lower bit folded into the
 * last one as a sticky bit, round as the whole number would. */
static double u128_to_double(uint64_t hi, uint64_t lo)
{
    if (!hi) return (double)lo;
    int lz = __builtin_clzll(hi);
    int shift = 64 - lz; /* bits below the top 64 */
    uint64_t top, sticky;
    if (lz == 0) {
        top = hi;
        sticky = lo != 0;
    } else {
        top = (hi << lz) | (lo >> shift);
        sticky = (lo & ((UINT64_C(1) << shift) - 1)) != 0;
    }
    return ldexp((double)(top | sticky), shift);
}

/* HUGEINT is two's complement: a negative value converts as its magnitude. */
static inline double huge_to_double(duckdb_hugeint h)
{
    if (h.upper >= 0) return u128_to_double((uint64_t)h.upper, h.lower);
    uint64_t lo = ~h.lower + 1, hi = ~(uint64_t)h.upper + (lo == 0);
    return -u128_to_double(hi, lo);
}

static inline double uhuge_to_double(duckdb_uhugeint h)
{
    return u128_to_double(h.upper, h.lower);
}

/* Signed integer value i of a vector of width bytes. */
static inline int64_t int_at(const void *d, int bytes, size_t i)
{
    switch (bytes) {
    case 1: return ((const int8_t *)d)[i];
    case 2: return ((const int16_t *)d)[i];
    case 4: return ((const int32_t *)d)[i];
    default: return ((const int64_t *)d)[i];
    }
}

static inline uint64_t uint_at(const void *d, int bytes, size_t i)
{
    switch (bytes) {
    case 1: return ((const uint8_t *)d)[i];
    case 2: return ((const uint16_t *)d)[i];
    case 4: return ((const uint32_t *)d)[i];
    default: return ((const uint64_t *)d)[i];
    }
}

static inline uint32_t enum_at(const void *d, duckdb_type internal, size_t i)
{
    switch (internal) {
    case DUCKDB_TYPE_UTINYINT: return ((const uint8_t *)d)[i];
    case DUCKDB_TYPE_USMALLINT: return ((const uint16_t *)d)[i];
    default: return ((const uint32_t *)d)[i];
    }
}

/* DECIMAL has at most 38 digits. Retain its integer coefficient until
 * after checking an observation number or formatting an exact local(). */
static inline __int128 decimal_coefficient(const res_col *c, const void *d, size_t i)
{
    switch (c->internal) {
    case DUCKDB_TYPE_SMALLINT: return ((const int16_t *)d)[i];
    case DUCKDB_TYPE_INTEGER: return ((const int32_t *)d)[i];
    case DUCKDB_TYPE_BIGINT: return ((const int64_t *)d)[i];
    default: {
        duckdb_hugeint h = ((const duckdb_hugeint *)d)[i];
        return (__int128)h.upper * ((__int128)1 << 64) + h.lower;
    }
    }
}

/* At most a sign, 0., 38 digits and the terminator. */
static void decimal_text(__int128 value, int scale, char *text)
{
    char reverse[40];
    int n = 0;
    if (value < 0) {
        *text++ = '-';
        value = -value;
    }
    do {
        reverse[n++] = '0' + (char)(value % 10);
        value /= 10;
    } while (value || n <= scale);
    while (n) {
        if (n == scale) *text++ = '.';
        *text++ = reverse[--n];
    }
    *text = 0;
}

static inline double decimal_at(const res_col *c, const void *d, size_t i)
{
    __int128 v = decimal_coefficient(c, d, i);
    /* If both operands are exact doubles, division rounds only once.
     * Wider coefficients and scales go through the exact decimal string. */
    if (!c->scale) return (double)v;
    if (c->scale <= 22 && v >= -INT64_C(9007199254740992) && v <= INT64_C(9007199254740992))
        return (double)v / c->div;
    char text[48];
    decimal_text(v, 0, text);
    /* A decimal exponent avoids dependence on the locale's radix point. */
    size_t n = strlen(text);
    snprintf(text + n, sizeof(text) - n, "e-%d", c->scale);
    return strtod(text, NULL);
}

static inline void string_at(const void *d, size_t i, const char **p, size_t *len)
{
    const duckdb_string_t *s = (const duckdb_string_t *)d + i;
    uint32_t n = s->value.inlined.length;
    *len = n;
    *p = n <= 12 ? s->value.inlined.inlined : s->value.pointer.ptr;
}

/* The value of row i as a Stata double (numeric kinds). */
static double value_at(const res_col *c, const void *d, size_t i)
{
    switch (c->kind) {
    case K_BOOL: return ((const bool *)d)[i] ? 1.0 : 0.0;
    case K_INT: return (double)int_at(d, c->bytes, i);
    case K_UINT: return (double)uint_at(d, c->bytes, i);
    case K_HUGE: return huge_to_double(((const duckdb_hugeint *)d)[i]);
    case K_UHUGE: return uhuge_to_double(((const duckdb_uhugeint *)d)[i]);
    case K_FLOAT: return (double)((const float *)d)[i];
    case K_DOUBLE: return ((const double *)d)[i];
    case K_DECIMAL: return decimal_at(c, d, i);
    case K_DATE: {
        int32_t days = ((const duckdb_date *)d)[i].days;
        /* +-infinity dates */
        if (days == INT32_MAX || days == -INT32_MAX) return csql_missing();
        if (c->period == 'c') return ((double)days + CSQL_DAYS_1960_1970) * 86400000.0;
        if (c->period) return (double)csql_period_of_day((int64_t)days + CSQL_DAYS_1960_1970, c->period);
        return (double)days + CSQL_DAYS_1960_1970;
    }
    case K_TS: {
        int64_t v = ((const int64_t *)d)[i];
        if (v == INT64_MAX || v == -INT64_MAX) return csql_missing();
        double ms = c->div == 1 ? (double)v : c->div < 1 ? (double)v * 1000.0
                                                         : (double)(v / (int64_t)c->div) +
                                                               (double)(v % (int64_t)c->div) / c->div;
        ms += (double)CSQL_MS_1960_1970;
        if (c->period == 'd') return floor(ms / 86400000.0);
        if (c->period) return (double)csql_period_of_day((int64_t)floor(ms / 86400000.0), c->period);
        return ms;
    }
    case K_TIME: {
        int64_t v = ((const int64_t *)d)[i];
        return (double)(v / (int64_t)c->div) + (double)(v % (int64_t)c->div) / c->div;
    }
    case K_ENUM: return (double)enum_at(d, c->internal, i) + 1.0;
    default: return csql_missing();
    }
}

/* Validation and both write paths use the same exact row conversion.
 * A nonzero remainder cannot be rounded into a neighboring observation. */
static inline double observation_at(const res_col *c, const void *d, size_t i)
{
    if (c->kind != K_DECIMAL) return value_at(c, d, i);
    __int128 v = decimal_coefficient(c, d, i);
    __int128 divisor = 1;
    for (int n = 0; n < c->scale; n++) divisor *= 10;
    return v % divisor ? NAN : (double)(v / divisor);
}

/* ------------------------------------------------------------ stats */

typedef struct
{
    int64_t imin, imax;
    double dmin, dmax;
    int any;
    size_t maxlen;
    int has_nul;
    uint64_t imprecise, nonfinite;
    int double_nulls;
} col_stats;

static void stats_merge(col_stats *a, const col_stats *b)
{
    if (b->any) {
        if (!a->any) {
            a->imin = b->imin, a->imax = b->imax, a->dmin = b->dmin, a->dmax = b->dmax;
        } else {
            if (b->imin < a->imin) a->imin = b->imin;
            if (b->imax > a->imax) a->imax = b->imax;
            if (b->dmin < a->dmin) a->dmin = b->dmin;
            if (b->dmax > a->dmax) a->dmax = b->dmax;
        }
        a->any = 1;
    }
    if (b->maxlen > a->maxlen) a->maxlen = b->maxlen;
    a->has_nul |= b->has_nul;
    a->imprecise += b->imprecise;
    a->nonfinite += b->nonfinite;
    a->double_nulls |= b->double_nulls;
}

static void stats_chunk(const res_col *c, duckdb_vector vec, size_t n, col_stats *s)
{
    /* Only whole decimals can narrow to integers. Scaled decimals can
     * require decimal text conversion, which belongs in the write pass. */
    if (c->kind == K_BOOL || c->kind == K_ENUM || c->kind == K_DATE || c->kind == K_TS ||
        c->kind == K_TIME || c->kind == K_NULL || (c->kind == K_DECIMAL && c->scale)) return;
    const void *d = DK(vector_get_data)(vec);
    const uint64_t *valid = DK(vector_get_validity)(vec);
    if (c->kind == K_INT && n && all_valid(valid, n)) {
        int64_t lo = INT64_MAX, hi = INT64_MIN;
        uint64_t imprecise = 0;
        for (size_t i = 0; i < n; i++) {
            int64_t v = int_at(d, c->bytes, i);
            if (v < lo) lo = v;
            if (v > hi) hi = v;
            imprecise += v > (INT64_C(1) << 53) || v < -(INT64_C(1) << 53);
        }
        if (!s->any || lo < s->imin) s->imin = lo;
        if (!s->any || hi > s->imax) s->imax = hi;
        s->any = 1;
        s->imprecise += imprecise;
        return;
    }
    /* Stata's ranges end below 2^127 for float and 2^1023 for double.
     * Test only the populated slots. An unordered comparison (NaN)
     * counts as a value Stata cannot store. */
    if (c->kind == K_DOUBLE || c->kind == K_FLOAT) {
        uint64_t bad = 0;
        int full = all_valid(valid, n);
        if (c->kind == K_DOUBLE) {
            const double *x = d;
            if (full) {
                for (size_t i = 0; i < n; i++) bad += !(fabs(x[i]) < 0x1p1023);
            } else {
                s->double_nulls = 1;
                for (size_t i = 0; i < n; i++) bad += row_valid(valid, i) && !(fabs(x[i]) < 0x1p1023);
            }
        } else {
            const float *x = d;
            if (full) {
                for (size_t i = 0; i < n; i++) bad += !(fabsf(x[i]) < 0x1p127f);
            } else {
                for (size_t i = 0; i < n; i++) bad += row_valid(valid, i) && !(fabsf(x[i]) < 0x1p127f);
            }
        }
        s->nonfinite += bad;
        return;
    }
    for (size_t i = 0; i < n; i++) {
        if (!row_valid(valid, i)) continue;
        switch (c->kind) {
        case K_INT: {
            int64_t v = int_at(d, c->bytes, i);
            if (!s->any) s->imin = s->imax = v, s->any = 1;
            else {
                if (v < s->imin) s->imin = v;
                if (v > s->imax) s->imax = v;
            }
            if (v > (INT64_C(1) << 53) || v < -(INT64_C(1) << 53)) s->imprecise++;
            break;
        }
        case K_UINT: {
            uint64_t u = uint_at(d, c->bytes, i);
            int64_t v = u > (uint64_t)INT64_MAX ? INT64_MAX : (int64_t)u;
            if (!s->any) s->imin = s->imax = v, s->any = 1;
            else {
                if (v < s->imin) s->imin = v;
                if (v > s->imax) s->imax = v;
            }
            if (u > (UINT64_C(1) << 53)) s->imprecise++;
            break;
        }
        case K_HUGE: case K_UHUGE: case K_DECIMAL: {
            double v = value_at(c, d, i);
            int64_t iv = v >= 9.2e18 ? INT64_MAX : v <= -9.2e18 ? INT64_MIN : (int64_t)v;
            if (!s->any) s->imin = s->imax = iv, s->any = 1;
            else {
                if (iv < s->imin) s->imin = iv;
                if (iv > s->imax) s->imax = iv;
            }
            if (fabs(v) > 9007199254740992.0) s->imprecise++;
            break;
        }
        case K_STRING: case K_BLOB: {
            const char *p;
            size_t len;
            string_at(d, i, &p, &len);
            if (len > s->maxlen) s->maxlen = len;
            if (!s->has_nul && len && memchr(p, 0, len)) s->has_nul = 1;
            break;
        }
        default: break;
        }
    }
}

/* ------------------------------------------------------------ decisions */

static void decide(res_col *c, int strl_min)
{
    c->format[0] = '\0';
    switch (c->kind) {
    case K_BOOL: c->stype = CTOOLS_DTA_BYTE; break;
    case K_NULL: c->stype = CTOOLS_DTA_BYTE; break;
    case K_INT: case K_UINT: case K_HUGE: case K_UHUGE: case K_DECIMAL:
        if (c->kind == K_DECIMAL && c->scale) {
            c->stype = CTOOLS_DTA_DOUBLE;
            break;
        }
        if (!c->any || (c->imin >= -127 && c->imax <= 100)) c->stype = CTOOLS_DTA_BYTE;
        else if (c->imin >= -32767 && c->imax <= 32740) c->stype = CTOOLS_DTA_INT;
        else if (c->imin >= -2147483647 && c->imax <= 2147483620) c->stype = CTOOLS_DTA_LONG;
        else {
            /* whole numbers past long: show every digit */
            c->stype = CTOOLS_DTA_DOUBLE;
            snprintf(c->format, sizeof(c->format), "%%20.0g");
        }
        break;
    case K_FLOAT: c->stype = CTOOLS_DTA_FLOAT; break;
    case K_DOUBLE: c->stype = CTOOLS_DTA_DOUBLE; break;
    case K_DATE:
        c->stype = CTOOLS_DTA_LONG;
        snprintf(c->format, sizeof(c->format), "%%td");
        break;
    case K_TS:
        c->stype = CTOOLS_DTA_DOUBLE;
        snprintf(c->format, sizeof(c->format), "%%tc");
        break;
    case K_TIME:
        c->stype = CTOOLS_DTA_DOUBLE;
        snprintf(c->format, sizeof(c->format), "%%tcHH:MM:SS");
        break;
    case K_ENUM:
        c->stype = c->ndict <= 100 ? CTOOLS_DTA_BYTE : c->ndict <= 32740 ? CTOOLS_DTA_INT : CTOOLS_DTA_LONG;
        break;
    case K_STRING: case K_BLOB:
        if (c->kind == K_BLOB || c->has_nul || c->maxlen > (size_t)strl_min) {
            c->stype = CTOOLS_DTA_STRL;
        } else {
            c->stype = CTOOLS_DTA_STR;
            c->width = c->maxlen ? (int)c->maxlen : 1;
        }
        break;
    default: c->stype = CTOOLS_DTA_STRL; break;
    }
}

static int numeric_stype(ctools_dta_type t)
{
    return t != CTOOLS_DTA_STR && t != CTOOLS_DTA_STRL;
}

/* As dta_format_ok() in formats/ctools_dta.c */
static int format_ok(const char *f, int string)
{
    size_t n = strlen(f);
    if (n < 2 || n > 56 || f[0] != '%') return 0;
    for (size_t i = 0; i < n; i++)
        if ((unsigned char)f[i] < 0x20 || (unsigned char)f[i] > 0x7e) return 0;
    const char kind = f[1] == '-' ? f[2] : f[1];
    return string ? f[n - 1] == 's' && kind != 't' : f[n - 1] != 's' || kind == 't';
}

static int fmt_kind(const char *f, const char *code)
{
    if (f[0] != '%') return 0;
    f++;
    if (*f == '-') f++;
    if (!strcmp(code, "td") && f[0] == 'd') return 1;
    return !strncmp(f, code, strlen(code));
}

/* Cut text to at most 80 characters (whole UTF-8 characters). */
static void label_copy(char *dst, const char *src)
{
    size_t o = 0;
    int chars = 0;
    while (*src && chars < 80 && o < CSQL_LABEL_BYTES - 5) {
        unsigned char ch = (unsigned char)*src;
        int len = ch < 0x80 ? 1 : (ch >> 5) == 6 ? 2 : (ch >> 4) == 14 ? 3 : (ch >> 3) == 30 ? 4 : 1;
        int k = 0;
        for (; k < len && src[k]; k++) dst[o++] = src[k];
        src += k;
        chars++;
    }
    dst[o] = '\0';
}

/* The first source read that has the column's variable, and the variable
 * (NULL: none has it). */
static const csql_meta_var *source_var(const csql_ctx *ctx, const res_col *c, const csql_source **src)
{
    const csql_source *best = NULL;
    const csql_meta_var *bv = NULL;
    const char *want = c->orig ? c->orig : c->name;
    /* the column as SQL named it; an exact match first, then one that
     * differs only in case (SELECT PRICE reads price) */
    for (int pass = 0; pass < 2 && !bv; pass++)
        for (int list = 0; list < 3; list++)
            for (const csql_source *s = list == 0 ? ctx->sources : list == 1 ? ctx->files : ctx->frames; s;
                 s = s->next) {
                if (!s->used) continue;
                for (size_t j = 0; j < s->nvars; j++)
                    if (pass ? csql_name_eq_ci(s->vars[j].sqlname, want) : !strcmp(s->vars[j].sqlname, want)) {
                        if (!best || s->order < best->order) best = s, bv = &s->vars[j];
                        break;
                    }
            }
    *src = best;
    return bv;
}

/* The period a DATE column is stored as: a DATE named like a %tm (%tq, %th,
 * %tw) source is that period; 0 for a day. */
static char source_period(const csql_ctx *ctx, const res_col *c)
{
    const csql_source *src;
    if (c->kind != K_DATE || !ctx->datetime) return 0;
    const csql_meta_var *bv = source_var(ctx, c, &src);
    if (!bv || bv->type == CTOOLS_DTA_CODE_STRL || bv->type <= CSQL_STR_MAX || !format_ok(bv->format, 0)) return 0;
    return csql_period_format(bv->format);
}

/* The display format of a string column from its source variable's. The
 * source's own format is kept while it is as wide as the strings need;
 * Stata's default for its width ([-]max(9, width)s) becomes the default for
 * the width of the result, as compress and recast do. A width not known yet
 * (Parquet metadata) is 0. */
static void inherit_string_format(res_col *c, const csql_meta_var *v)
{
    const char *f = v->format, *digits = f + 1 + (f[1] == '-' || f[1] == '~');
    int src = v->type <= CSQL_STR_MAX ? v->type : 0, wide = atoi(digits);
    if (format_ok(f, 1) && (f[1] == '~' || wide != (src < 9 ? 9 : src)) &&
        (c->width <= src || wide >= c->width))
        snprintf(c->format, sizeof(c->format), "%s", f);
    else if (f[1] == '-')
        snprintf(c->format, sizeof(c->format), "%%-%ds", c->width < 9 ? 9 : c->width);
}

/* Labels and formats from the first source read that has the variable. */
static void inherit(csql_ctx *ctx, res_col *c, int labels, const csql_source **label_src)
{
    const csql_source *best;
    const csql_meta_var *bv = source_var(ctx, c, &best);
    *label_src = NULL;
    if (bv) {
        int src_string = bv->type == CTOOLS_DTA_CODE_STRL || bv->type <= CSQL_STR_MAX;
        int dst_string = !numeric_stype(c->stype);
        c->vsrc = best;
        c->vmeta = bv;
        if (labels && bv->label[0]) label_copy(c->label, bv->label);
        if (!src_string && !dst_string && format_ok(bv->format, 0)) {
            /* a date keeps its date format, a plain number its number format;
             * a %td or %tc source read as DATE or TIMESTAMP gives no format to
             * a plain number of the same name (year(date) AS date, say); a
             * DATE named like a %tm (%tq, %th, %tw) source is that period */
            int src_date = fmt_kind(bv->format, "td"), src_tc = fmt_kind(bv->format, "tc");
            char per = ctx->datetime ? csql_period_format(bv->format) : 0;
            int copy;
            if (c->kind == K_DATE && per) {
                copy = 1;
                c->period = per;
            } else if (c->kind == K_DATE) copy = src_date;
            else if (c->kind == K_TS) copy = src_tc;
            else if (c->kind == K_TIME || c->kind == K_ENUM || c->kind == K_BOOL) copy = 0;
            else {
                /* Parquet metadata may describe numeric period counts;
                 * DuckDB has not mapped those integers to DATE. */
                int parquet = strstr(best->origin, ".parquet") != NULL || strstr(best->origin, ".parq") != NULL;
                copy = !(ctx->datetime && (src_date || src_tc || per)) || (parquet && per);
            }
            if (copy) snprintf(c->format, sizeof(c->format), "%s", bv->format);
        }
        if (src_string && dst_string && c->stype == CTOOLS_DTA_STR) inherit_string_format(c, bv);
        if (labels && bv->vlabel[0] && !dst_string && c->kind != K_ENUM && c->kind != K_DATE &&
            c->kind != K_TS && c->kind != K_TIME &&
            (c->stype == CTOOLS_DTA_BYTE || c->stype == CTOOLS_DTA_INT || c->stype == CTOOLS_DTA_LONG) &&
            csql_source_label(best, bv->vlabel)) {
            snprintf(c->vlabel, sizeof(c->vlabel), "%s", bv->vlabel);
            *label_src = best;
        }
    }
    if (c->renamed && !c->label[0] && c->orig) label_copy(c->label, c->orig);
}

/* Whether a label written already holds the values and texts of vl. */
static int label_same(const ctools_dta_value_label *a, const csql_vlabel *vl)
{
    if (a->n != vl->n) return 0;
    for (size_t k = 0; k < vl->n; k++)
        if (a->values[k] != vl->values[k] || strcmp(a->texts[k], vl->texts[k])) return 0;
    return 1;
}

/* A value label name for base: base itself when no label written or
 * inherited by a column has it, else base_1, base_2, ... (base cut to whole
 * characters so that the name stays within 32 characters). */
static void label_name_free(char out[CSQL_NAME_BYTES], const char *base, const res_col *cols,
                            const csql_source *const *col_src, size_t ncols,
                            const ctools_dta_value_label *labs, size_t nlabs)
{
    snprintf(out, CSQL_NAME_BYTES, "%s", base);
    for (int k = 1;; k++) {
        int taken = 0;
        for (size_t l = 0; l < nlabs && !taken; l++) taken = !strcmp(labs[l].name, out);
        for (size_t j = 0; j < ncols && !taken; j++)
            taken = col_src[j] && cols[j].kind != K_ENUM && cols[j].vlabel[0] && !strcmp(cols[j].vlabel, out);
        if (!taken) return;
        char suffix[16];
        int sl = snprintf(suffix, sizeof(suffix), "_%d", k);
        size_t o = 0, chars = 0;
        for (const char *p = base; *p;) {
            size_t len = 1;
            while (p[len] && ((unsigned char)p[len] & 0xC0) == 0x80) len++;
            if (chars + 1 + (size_t)sl > 32 || o + len + (size_t)sl >= CSQL_NAME_BYTES) break;
            memcpy(out + o, p, len);
            o += len, p += len, chars++;
        }
        memcpy(out + o, suffix, (size_t)sl + 1);
    }
}

/* ------------------------------------------------------------ producer */

typedef struct
{
    const res_col *cols;
    size_t ncols;
    const res_rows *rows;
    size_t chunks_per_group;
    size_t bytes, strl_bytes; /* scratch per row, by writer pass */
    int retain; /* the writer reads directly from the chunks */
} prod_ctx;

static int borrow_double(const prod_ctx *p, const res_col *c)
{
    return p->chunks_per_group == 1 && c->kind == K_DOUBLE && !c->nonfinite && !c->double_nulls;
}

static prod_ctx prod_layout(const res_col *cols, size_t ncols, const res_rows *rows)
{
    /* benchmarks/csql.do rows, 1M rows and 12 threads: eight chunks
     * per write took 7.1 ms vs 8.3 for one on a single column. On 11
     * numeric columns, one chunk lets the writer borrow complete DOUBLE
     * vectors and took 26.6 ms vs 33.8. */
    prod_ctx p = {.cols = cols, .ncols = ncols, .rows = rows, .chunks_per_group = ncols < 8 ? 8 : 1};
    for (size_t j = 0; j < ncols; j++) {
        const res_col *c = &cols[j];
        if (borrow_double(&p, c)) p.retain = 1;
        else if (numeric_stype(c->stype)) p.bytes += sizeof(double);
        else {
            p.retain = 1;
            p.bytes += sizeof(ctools_dta_span);
            if (c->stype == CTOOLS_DTA_STRL) p.strl_bytes += sizeof(ctools_dta_span);
        }
    }
    return p;
}

typedef struct
{
    void *values; /* numeric vectors and string spans in column order */
    size_t nowned;
    duckdb_data_chunk owned[];
} prod_group;

static void prod_group_free(prod_group *g)
{
    if (!g) return;
    for (size_t k = 0; k < g->nowned; k++) DK(destroy_data_chunk)(&g->owned[k]);
    free(g->values);
    free(g);
}

/* Chunk ch of the rows: held, or fetched from the materialized result
 * (*owned set: the caller destroys it). */
static duckdb_data_chunk rows_chunk(const res_rows *r, size_t ch, int *owned)
{
    *owned = r->random;
    return r->random ? DK(result_get_chunk)(*r->res, (idx_t)ch) : r->chunks[ch];
}

static int prod_fill(void *arg, size_t group, int phase, ctools_dta_group *out)
{
    const prod_ctx *p = arg;
    const res_rows *r = p->rows;
    size_t c0 = group * p->chunks_per_group, c1 = c0 + p->chunks_per_group;
    if (c1 > r->nchunks) c1 = r->nchunks;
    uint64_t n = r->starts[c1] - r->starts[c0];
    size_t bytes = phase == CTOOLS_DTA_PHASE_STRLS ? p->strl_bytes : p->bytes;
    size_t keep = p->retain && r->random ? c1 - c0 : 0;
    prod_group *g = calloc(1, sizeof(*g) + keep * sizeof(duckdb_data_chunk));
    if (!g || (bytes && !(g->values = ctools_safe_malloc2(n ? n : 1, bytes)))) {
        prod_group_free(g);
        return 920;
    }
    unsigned char *next = g->values;
    const double miss = csql_missing();
    size_t at = 0;
    for (size_t ch = c0; ch < c1; ch++) {
        int owned;
        duckdb_data_chunk chunk = rows_chunk(r, ch, &owned);
        size_t m = (size_t)(r->starts[ch + 1] - r->starts[ch]);
        if (!chunk) {
            prod_group_free(g);
            return 920;
        }
        for (size_t j = 0; j < p->ncols; j++) {
            const res_col *c = &p->cols[j];
            int string = !numeric_stype(c->stype);
            if (phase == CTOOLS_DTA_PHASE_STRLS && c->stype != CTOOLS_DTA_STRL) continue;
            duckdb_vector vec = DK(data_chunk_get_vector)(chunk, (idx_t)j);
            if (borrow_double(p, c)) {
                out->columns[j] = DK(vector_get_data)(vec);
                continue;
            }
            if (ch == c0) {
                out->columns[j] = next;
                next += n * (string ? sizeof(ctools_dta_span) : sizeof(double));
            }
            void *col = out->columns[j];
            const void *d = DK(vector_get_data)(vec);
            const uint64_t *valid = DK(vector_get_validity)(vec);
            if (string) {
                ctools_dta_span *sp = (ctools_dta_span *)col + at;
                int binary = c->kind == K_BLOB;
                for (size_t i = 0; i < m; i++) {
                    if (c->kind != K_STRING && c->kind != K_BLOB) {
                        sp[i] = (ctools_dta_span){"", 0, 0};
                        continue;
                    }
                    if (!row_valid(valid, i)) {
                        sp[i] = (ctools_dta_span){"", 0, 0};
                        continue;
                    }
                    const char *s;
                    size_t len;
                    string_at(d, i, &s, &len);
                    sp[i] = (ctools_dta_span){s, len, binary};
                }
            } else {
                double *x = (double *)col + at;
                if (c->kind == K_DOUBLE && !c->nonfinite) {
                    if (!c->double_nulls || all_valid(valid, m)) memcpy(x, d, m * sizeof(*x));
                    else {
                        const double *v = d;
                        for (size_t i = 0; i < m; i++) x[i] = row_valid(valid, i) ? v[i] : miss;
                    }
                    continue;
                }
                if (c->kind == K_INT && all_valid(valid, m)) {
                    for (size_t i = 0; i < m; i++) x[i] = (double)int_at(d, c->bytes, i);
                    continue;
                }
                double lim = c->kind == K_FLOAT ? 0x1p127 : 0x1p1023; /* as in stats_chunk */
                for (size_t i = 0; i < m; i++) {
                    if (c->kind == K_NULL || !row_valid(valid, i)) {
                        x[i] = miss;
                        continue;
                    }
                    double v = value_at(c, d, i);
                    if (!(v < lim && v > -lim)) v = miss;
                    x[i] = v;
                }
            }
        }
        at += m;
        /* Keep chunks referenced by string spans or borrowed vectors. */
        if (owned) {
            if (keep) g->owned[g->nowned++] = chunk;
            else DK(destroy_data_chunk)(&chunk);
        }
    }
    out->state = g;
    return 0;
}

static void prod_release(void *arg, ctools_dta_group *group)
{
    (void)arg;
    prod_group_free(group->state);
    group->state = NULL;
}

/* ------------------------------------------------------------ display */

static void civil_from_days(int64_t z, int *y, unsigned *m, unsigned *d)
{
    z += 719468;
    int64_t era = (z >= 0 ? z : z - 146096) / 146097;
    unsigned doe = (unsigned)(z - era * 146097);
    unsigned yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    int64_t yy = (int64_t)yoe + era * 400;
    unsigned doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    unsigned mp = (5 * doy + 2) / 153;
    *d = doy - (153 * mp + 2) / 5 + 1;
    *m = mp < 10 ? mp + 3 : mp - 9;
    *y = (int)(yy + (*m <= 2));
}

/* Text of one cell for the listing; returns 1 for right alignment. */
static int cell_text(const res_col *c, duckdb_vector vec, size_t i, char *buf, size_t cap)
{
    const void *d = DK(vector_get_data)(vec);
    const uint64_t *valid = DK(vector_get_validity)(vec);
    int numeric = c->kind != K_STRING && c->kind != K_BLOB && c->kind != K_ENUM && c->kind != K_OTHER;
    if (!row_valid(valid, i) || c->kind == K_NULL) {
        snprintf(buf, cap, numeric ? "." : "");
        return numeric;
    }
    switch (c->kind) {
    case K_BOOL: snprintf(buf, cap, "%s", ((const bool *)d)[i] ? "true" : "false"); return 1;
    case K_INT: snprintf(buf, cap, "%lld", (long long)int_at(d, c->bytes, i)); return 1;
    case K_UINT: snprintf(buf, cap, "%llu", (unsigned long long)uint_at(d, c->bytes, i)); return 1;
    case K_HUGE: case K_UHUGE: snprintf(buf, cap, "%.0f", value_at(c, d, i)); return 1;
    case K_FLOAT: snprintf(buf, cap, "%.7g", value_at(c, d, i)); return 1;
    case K_DOUBLE: case K_DECIMAL: {
        double v = value_at(c, d, i);
        if (c->kind == K_DECIMAL && c->scale <= 9) snprintf(buf, cap, "%.*f", c->scale, v);
        else snprintf(buf, cap, "%.9g", v);
        return 1;
    }
    case K_DATE: {
        int32_t days = ((const duckdb_date *)d)[i].days;
        int y;
        unsigned m, dd;
        civil_from_days(days, &y, &m, &dd);
        snprintf(buf, cap, "%04d-%02u-%02u", y, m, dd);
        return 1;
    }
    case K_TS: case K_TIME: {
        int64_t v = ((const int64_t *)d)[i];
        double per_s = c->div * 1000.0; /* units per second */
        int64_t ups = (int64_t)per_s;
        int64_t secs = ups > 0 ? (v >= 0 ? v / ups : -((-v + ups - 1) / ups)) : v * 1000;
        int64_t frac = ups > 0 ? v - secs * ups : 0;
        int64_t days = secs >= 0 ? secs / 86400 : -((-secs + 86399) / 86400);
        int64_t sod = secs - days * 86400;
        char tail[32] = "";
        if (frac) {
            int digits = ups == 1000 ? 3 : ups == 1000000 ? 6 : 9;
            snprintf(tail, sizeof(tail), ".%0*lld", digits, (long long)frac);
        }
        if (c->kind == K_TIME)
            snprintf(buf, cap, "%02lld:%02lld:%02lld%s", (long long)(sod / 3600), (long long)(sod / 60 % 60),
                     (long long)(sod % 60), tail);
        else {
            int y;
            unsigned m, dd;
            civil_from_days(days, &y, &m, &dd);
            snprintf(buf, cap, "%04d-%02u-%02u %02lld:%02lld:%02lld%s", y, m, dd, (long long)(sod / 3600),
                     (long long)(sod / 60 % 60), (long long)(sod % 60), tail);
        }
        return 1;
    }
    case K_ENUM: {
        uint32_t k = enum_at(d, c->internal, i);
        snprintf(buf, cap, "%s", c->dict && k < c->ndict && c->dict[k] ? c->dict[k] : "");
        return 0;
    }
    case K_STRING: case K_BLOB: {
        const char *s;
        size_t len;
        string_at(d, i, &s, &len);
        size_t o = 0;
        for (size_t k = 0; k < len && o + 1 < cap; k++) {
            unsigned char ch = (unsigned char)s[k];
            buf[o++] = ch < 0x20 || ch == 0x7f ? ' ' : (char)ch;
        }
        buf[o] = '\0';
        return 0;
    }
    default: snprintf(buf, cap, "?"); return 0;
    }
}

static size_t utf8_width(const char *s)
{
    size_t w = 0;
    for (; *s; s++)
        if (((unsigned char)*s & 0xC0) != 0x80) w++;
    return w;
}

/* Cut s to at most w characters, marking the cut with "~". */
static void utf8_cut(char *s, size_t w)
{
    size_t chars = 0;
    for (char *p = s; *p; p++) {
        if (((unsigned char)*p & 0xC0) != 0x80) {
            if (chars == w - 1 && utf8_width(p) > 1) {
                p[0] = '~';
                p[1] = '\0';
                return;
            }
            chars++;
        }
    }
}

/* SMCL-safe copy: braces become {c -(} and {c )-}. */
static void smcl_add(csql_buf *b, const char *s)
{
    for (; *s; s++) {
        if (*s == '{') csql_buf_str(b, "{c -(}");
        else if (*s == '}') csql_buf_str(b, "{c )-}");
        else csql_buf_add(b, s, 1);
    }
}

static void pad(csql_buf *b, size_t n)
{
    for (size_t i = 0; i < n; i++) csql_buf_add(b, " ", 1);
}

static int display_rows(res_col *cols, size_t ncols, const res_rows *r, uint64_t shown, uint64_t total,
                        int linesize)
{
    enum { CELL = 128, MAXW = 30 };
    size_t *width = calloc(ncols ? ncols : 1, sizeof(size_t));
    char *cells = calloc((size_t)(shown ? shown : 1) * (ncols ? ncols : 1), CELL);
    unsigned char *right = calloc((size_t)(shown ? shown : 1) * (ncols ? ncols : 1), 1);
    if (!width || !cells || !right) {
        free(width), free(cells), free(right);
        return 920;
    }
    uint64_t row = 0;
    for (size_t ch = 0; ch < r->nchunks && row < shown; ch++) {
        size_t m = (size_t)(r->starts[ch + 1] - r->starts[ch]);
        for (size_t i = 0; i < m && row < shown; i++, row++)
            for (size_t j = 0; j < ncols; j++) {
                char *cell = cells + ((size_t)row * ncols + j) * CELL;
                duckdb_vector vec = DK(data_chunk_get_vector)(r->chunks[ch], (idx_t)j);
                right[(size_t)row * ncols + j] = (unsigned char)cell_text(&cols[j], vec, i, cell, CELL);
                if (utf8_width(cell) > MAXW) utf8_cut(cell, MAXW);
            }
    }
    for (size_t j = 0; j < ncols; j++) {
        width[j] = utf8_width(cols[j].orig ? cols[j].orig : cols[j].name);
        if (width[j] > MAXW) width[j] = MAXW;
        for (uint64_t k = 0; k < shown; k++) {
            size_t w = utf8_width(cells + ((size_t)k * ncols + j) * CELL);
            if (w > width[j]) width[j] = w;
        }
    }
    char num[32];
    int rw = snprintf(num, sizeof(num), "%llu", (unsigned long long)(shown ? shown : 1));
    size_t lead = (size_t)rw + 2;
    if (linesize < 40) linesize = 40;
    csql_buf b = {0};
    SF_display("\n");
    for (size_t j0 = 0; j0 < ncols;) {
        size_t used = lead, j1 = j0;
        while (j1 < ncols && (j1 == j0 || used + 3 + width[j1] <= (size_t)linesize)) used += 3 + width[j1++];
        /* header */
        b.len = 0;
        csql_buf_str(&b, "{txt}");
        pad(&b, lead);
        for (size_t j = j0; j < j1; j++) {
            char name[CELL];
            snprintf(name, sizeof(name), "%s", cols[j].orig ? cols[j].orig : cols[j].name);
            if (utf8_width(name) > width[j]) utf8_cut(name, width[j]);
            size_t w = utf8_width(name);
            int numeric = numeric_stype(cols[j].stype) && cols[j].kind != K_ENUM;
            pad(&b, 3);
            if (numeric) pad(&b, width[j] - w);
            smcl_add(&b, name);
            if (!numeric) pad(&b, width[j] - w);
        }
        csql_buf_str(&b, "\n");
        if (!b.p) break;
        SF_display(b.p);
        b.len = 0;
        csql_buf_str(&b, "{txt}");
        pad(&b, lead);
        for (size_t j = j0; j < j1; j++) {
            pad(&b, 3);
            char rule[64];
            snprintf(rule, sizeof(rule), "{hline %zu}", width[j]);
            csql_buf_str(&b, rule);
        }
        csql_buf_str(&b, "\n");
        if (!b.p) break;
        SF_display(b.p);
        for (uint64_t k = 0; k < shown; k++) {
            b.len = 0;
            snprintf(num, sizeof(num), "%*llu.", rw, (unsigned long long)(k + 1));
            csql_buf_str(&b, "{txt}");
            pad(&b, 1);
            csql_buf_str(&b, num);
            csql_buf_str(&b, "{res}");
            for (size_t j = j0; j < j1; j++) {
                const char *cell = cells + ((size_t)k * ncols + j) * CELL;
                size_t w = utf8_width(cell);
                pad(&b, 3);
                if (right[(size_t)k * ncols + j]) pad(&b, width[j] - w);
                smcl_add(&b, cell);
                if (!right[(size_t)k * ncols + j]) pad(&b, width[j] - w);
            }
            csql_buf_str(&b, "\n");
            if (!b.p) break;
            SF_display(b.p);
        }
        if (!b.p) break;
        SF_display("\n");
        j0 = j1;
    }
    const int rc = b.failed ? 920 : 0;
    char foot[160];
    if (shown < total)
        snprintf(foot, sizeof(foot), "{txt}(%llu rows, %zu columns; first %llu shown)\n",
                 (unsigned long long)total, ncols, (unsigned long long)shown);
    else
        snprintf(foot, sizeof(foot), "{txt}(%llu row%s, %zu column%s)\n", (unsigned long long)total,
                 total == 1 ? "" : "s", ncols, ncols == 1 ? "" : "s");
    if (!rc) SF_display(foot);
    csql_buf_free(&b);
    free(width), free(cells), free(right);
    return rc;
}

/* ------------------------------------------------------------ description */

/* Characteristics for the result (pointers into sources and the query). */
typedef struct
{
    ctools_dta_char *v;
    size_t n, cap;
} char_list;

static int chars_add(char_list *l, const char *owner, const char *name, const char *text)
{
    if (l->n == l->cap) {
        size_t cap = l->cap ? l->cap * 2 : 16;
        ctools_dta_char *x = realloc(l->v, cap * sizeof(*x));
        if (!x) return 920;
        l->v = x, l->cap = cap;
    }
    l->v[l->n++] = (ctools_dta_char){owner, name, text};
    return 0;
}

/* Stata's own (label languages) and csql's provenance (written anew). */
static int char_skipped(const char *name)
{
    return !strncmp(name, "_lang", 5) || !strcmp(name, "csql_query") || !strcmp(name, "csql_duckdb");
}

/* The first source the statements read: the used one first in order. */
static const csql_source *first_source(const csql_ctx *ctx)
{
    const csql_source *best = NULL;
    for (int list = 0; list < 3; list++)
        for (const csql_source *s = list == 0 ? ctx->sources : list == 1 ? ctx->files : ctx->frames; s; s = s->next)
            if (s->used && (!best || s->order < best->order)) best = s;
    return best;
}

/* The query text for the csql_query characteristic: at most 67,783 bytes
 * (Stata's limit), cut at a character. Allocated; NULL without a query, and
 * with *rc 920 when memory runs out. */
static char *query_char_text(const csql_ctx *ctx, int *rc)
{
    if (!ctx->query_text || !ctx->query_len) return NULL;
    size_t n = ctx->query_len;
    if (n > 67783) {
        n = 67783;
        while (n && ((unsigned char)ctx->query_text[n] & 0xC0) == 0x80) n--;
    }
    char *t = malloc(n + 1);
    if (!t) {
        *rc = 920;
        return NULL;
    }
    memcpy(t, ctx->query_text, n);
    t[n] = '\0';
    return t;
}

/* The result's characteristics: the dataset's (_dta) of the first source
 * read, each column's from its source variable, and csql_query and
 * csql_duckdb. */
static int result_chars(const csql_ctx *ctx, const res_col *cols, size_t ncols, int labels, char_list *out,
                        const char *query, const char *version)
{
    const csql_source *first = labels ? first_source(ctx) : NULL;
    int rc = 0;
    for (size_t i = 0; first && i < first->nchars && !rc; i++)
        if (!strcmp(first->chars[i].owner, "_dta") && !char_skipped(first->chars[i].name))
            rc = chars_add(out, "_dta", first->chars[i].name, first->chars[i].text);
    for (size_t j = 0; labels && j < ncols && !rc; j++) {
        const res_col *c = &cols[j];
        if (!c->vsrc || !c->vmeta) continue;
        for (size_t i = 0; i < c->vsrc->nchars && !rc; i++)
            if (!strcmp(c->vsrc->chars[i].owner, c->vmeta->name) && !char_skipped(c->vsrc->chars[i].name))
                rc = chars_add(out, c->name, c->vsrc->chars[i].name, c->vsrc->chars[i].text);
    }
    if (!rc && query) rc = chars_add(out, "_dta", "csql_query", query);
    if (!rc && version) rc = chars_add(out, "_dta", "csql_duckdb", version);
    return rc;
}

/* ------------------------------------------------------------ first row */

/* The first row, for r() (one row), scalar() and local(): numbers in
 * scalars __csql_v<j>, every value as text in locals _csql_t<j>, the
 * names in _csql_vnames and kinds in _csql_vkinds: n for numbers, s for
 * text and b for bytes that cannot be represented in a Stata macro. */
#define CSQL_FIRSTROW_MAX 500

static void number_text(double v, char *buf, size_t cap)
{
    if (csql_is_missing(v)) {
        snprintf(buf, cap, ".");
        return;
    }
    for (int p = 15; p <= 17; p++) {
        snprintf(buf, cap, "%.*g", p, v);
        if (strtod(buf, NULL) == v) return;
    }
}

static int save_first_row(const res_col *cols, size_t ncols, duckdb_data_chunk chunk)
{
    csql_buf names = {0}, kinds = {0};
    char mname[48], text[64];
    int rc = 0;
    char limit[32] = {0};
    size_t max_bytes = 0;
    if (!SF_macro_use("___csql_macrolen", limit, (int)sizeof(limit)))
        max_bytes = (size_t)strtoull(limit, NULL, 10);
    size_t n = ncols < CSQL_FIRSTROW_MAX ? ncols : CSQL_FIRSTROW_MAX;
    for (size_t j = 0; !rc && j < n; j++) {
        const res_col *c = &cols[j];
        duckdb_vector vec = DK(data_chunk_get_vector)(chunk, (idx_t)j);
        const void *d = DK(vector_get_data)(vec);
        const uint64_t *valid = DK(vector_get_validity)(vec);
        int ok = row_valid(valid, 0);
        int str = c->kind == K_STRING || c->kind == K_BLOB || c->kind == K_ENUM || c->kind == K_OTHER;
        csql_buf_str(&names, j ? " " : "");
        csql_buf_str(&names, c->name);
        csql_buf_str(&kinds, j ? " " : "");

        snprintf(mname, sizeof(mname), "_csql_t%llu", (unsigned long long)j + 1);
        if (str) {
            const char *s = "";
            size_t len = 0;
            if (ok && (c->kind == K_STRING || c->kind == K_BLOB)) string_at(d, 0, &s, &len);
            else if (ok && c->kind == K_ENUM) {
                uint32_t k = enum_at(d, c->internal, 0);
                s = c->dict && k < c->ndict && c->dict[k] ? c->dict[k] : "";
                len = strlen(s);
            }
            if ((max_bytes && len >= max_bytes) || memchr(s, 0, len)) {
                csql_buf_str(&kinds, "b");
                continue;
            }
            csql_buf_str(&kinds, "s");
            char *t = malloc(len + 1);
            if (t) {
                memcpy(t, s, len);
                t[len] = '\0';
                rc = SF_macro_save(mname, t);
                free(t);
            } else {
                rc = 920;
            }
        } else {
            csql_buf_str(&kinds, "n");
            double v = csql_missing();
            if (ok && c->kind != K_NULL) {
                v = value_at(c, d, 0);
                double lim = c->kind == K_FLOAT ? 0x1p127 : 0x1p1023;
                if (!(v < lim && v > -lim)) v = csql_missing();
            }
            char sname[48];
            snprintf(sname, sizeof(sname), "__csql_v%llu", (unsigned long long)j + 1);
            rc = SF_scal_save(sname, v);
            if (rc) break;
            number_text(v, text, sizeof(text));
            if (ok && c->kind == K_DECIMAL)
                decimal_text(decimal_coefficient(c, d, 0), c->scale, text);
            else if (ok && c->kind == K_INT)
                snprintf(text, sizeof(text), "%lld", (long long)int_at(d, c->bytes, 0));
            else if (ok && c->kind == K_UINT)
                snprintf(text, sizeof(text), "%llu", (unsigned long long)uint_at(d, c->bytes, 0));
            else if (ok && (c->kind == K_HUGE || c->kind == K_UHUGE)) {
                duckdb_uhugeint h;
                memcpy(&h, d, sizeof(h));
                unsigned __int128 bits = ((unsigned __int128)h.upper << 64) | h.lower;
                int negative = c->kind == K_HUGE && (h.upper >> 63);
                if (negative) bits = (~bits) + 1;
                char reversed[40];
                size_t len = 0, pos = 0;
                do { reversed[len++] = '0' + (char)(bits % 10); bits /= 10; } while (bits);
                if (negative) text[pos++] = '-';
                while (len) text[pos++] = reversed[--len];
                text[pos] = 0;
            }
            if (ok && ((c->kind == K_INT && (int_at(d, c->bytes, 0) > INT64_C(9007199254740992) || int_at(d, c->bytes, 0) < -INT64_C(9007199254740992))) ||
                       (c->kind == K_UINT && uint_at(d, c->bytes, 0) > UINT64_C(9007199254740992)) ||
                       ((c->kind == K_HUGE || c->kind == K_UHUGE) && fabs(v) >= 9007199254740992.0)))
                ctools_msg("", "{txt}note: %s exceeds exact scalar integer precision; use local() for integer text", c->name);
            rc = SF_macro_save(mname, text);
        }
    }
    if (!rc) rc = SF_macro_save("_csql_vnames", names.p ? names.p : "");
    if (!rc) rc = SF_macro_save("_csql_vkinds", kinds.p ? kinds.p : "");
    if (names.failed || kinds.failed) rc = 920;
    csql_buf_free(&names);
    csql_buf_free(&kinds);
    return rc;
}

/* ------------------------------------------------------------ matrix */

/* matrix(): every row, numbers only, to a file the ado reads with Mata:
 * uint32 rows, uint32 columns, then the doubles row by row (little-endian,
 * as on every host ctools builds for; missing as Stata's .). */
static int write_matrix(csql_ctx *ctx, const res_col *cols, size_t ncols, const res_rows *rows,
                        const csql_out_opts *opts)
{
    for (size_t j = 0; j < ncols; j++)
        if (cols[j].kind == K_STRING || cols[j].kind == K_BLOB || cols[j].kind == K_OTHER) {
            snprintf(ctx->error, sizeof(ctx->error), "matrix(): column %s holds text; a matrix holds numbers",
                     cols[j].orig ? cols[j].orig : cols[j].name);
            return 109;
        }
    if (rows->nrows > (uint64_t)opts->maxrows || ncols > (size_t)opts->maxrows) {
        snprintf(ctx->error, sizeof(ctx->error),
                 "matrix(): the result has %llu rows and %llu columns; a Stata matrix holds at most %lld of either",
                 (unsigned long long)rows->nrows, (unsigned long long)ncols, (long long)opts->maxrows);
        return 908;
    }
    FILE *f = ctools_fopen(opts->path, "wb");
    if (!f) {
        snprintf(ctx->error, sizeof(ctx->error), "could not write %s", opts->path);
        return 603;
    }
    unsigned char hdr[8];
    uint32_t r = (uint32_t)rows->nrows, k = (uint32_t)ncols;
    for (int b = 0; b < 4; b++) hdr[b] = (unsigned char)(r >> (8 * b)), hdr[4 + b] = (unsigned char)(k >> (8 * b));
    int rc = fwrite(hdr, 1, 8, f) == 8 ? 0 : 693;
    double *line = malloc((ncols ? ncols : 1) * sizeof(double));
    if (!line) rc = 920;
    for (size_t ch = 0; !rc && ch < rows->nchunks; ch++) {
        size_t m = (size_t)(rows->starts[ch + 1] - rows->starts[ch]);
        for (size_t i = 0; i < m && !rc; i++) {
            for (size_t j = 0; j < ncols; j++) {
                const res_col *c = &cols[j];
                duckdb_vector vec = DK(data_chunk_get_vector)(rows->chunks[ch], (idx_t)j);
                double v = csql_missing();
                if (c->kind != K_NULL && row_valid(DK(vector_get_validity)(vec), i)) {
                    v = value_at(c, DK(vector_get_data)(vec), i);
                    double lim = c->kind == K_FLOAT ? 0x1p127 : 0x1p1023;
                    if (!(v < lim && v > -lim)) v = csql_missing();
                }
                line[j] = v;
            }
            if (fwrite(line, sizeof(double), ncols, f) != ncols) rc = 693;
        }
    }
    free(line);
    if (fclose(f) != 0 && !rc) rc = 693;
    if (rc) snprintf(ctx->error, sizeof(ctx->error), rc == 920 ? "out of memory" : "could not write %s", opts->path);
    return rc;
}

/* ------------------------------------------------------------ store */

/*
 * generate and replace: the rows of the last statement go into the data in
 * memory, row by row into the observation its _n column names. The run
 * measures the columns as for a .dta, checks _n (a whole number from 1 to
 * _N, each at most once), decides each target variable's type (a new one as
 * for clear; an existing one promoted, never demoted, to hold the new
 * values), and writes a plan for the ado, which creates the variables,
 * defines their value labels and widens the existing ones. The result stays
 * in the session until the store call puts the values in, through the SPI
 * on every thread (strL values go to a file that the ado stores through
 * Mata: the SPI cannot write strL).
 */
typedef struct
{
    int active;
    duckdb_result res;
    size_t nchunks;
    int64_t nobs;
    res_col ncol;            /* the _n column */
    size_t jn;               /* its index */
    size_t ntargets;
    res_col *tcol;           /* per target: the column (kind, conversion) */
    size_t *tsrc;            /* per target: its column in the result */
    ctools_dta_type *ttype;  /* per target: the variable's storage type */
    unsigned char *tnew;     /* per target: a new variable */
} store_state;

static store_state g_store;

int csql_store_pending(void)
{
    return g_store.active;
}

void csql_store_free(void)
{
    if (g_store.active) DK(destroy_result)(&g_store.res);
    free(g_store.tcol);
    free(g_store.tsrc);
    free(g_store.ttype);
    free(g_store.tnew);
    memset(&g_store, 0, sizeof(g_store));
}

/* A storage type code of the data in memory as a writer type (and width). */
static ctools_dta_type code_type(uint16_t code, int *width)
{
    *width = 0;
    if (code >= 1 && code <= CSQL_STR_MAX) {
        *width = code;
        return CTOOLS_DTA_STR;
    }
    switch (code) {
    case CTOOLS_DTA_CODE_STRL: return CTOOLS_DTA_STRL;
    case CTOOLS_DTA_CODE_BYTE: return CTOOLS_DTA_BYTE;
    case CTOOLS_DTA_CODE_INT: return CTOOLS_DTA_INT;
    case CTOOLS_DTA_CODE_LONG: return CTOOLS_DTA_LONG;
    case CTOOLS_DTA_CODE_FLOAT: return CTOOLS_DTA_FLOAT;
    default: return CTOOLS_DTA_DOUBLE;
    }
}

/* The narrowest numeric type that holds the values of both a and b. */
static ctools_dta_type promote(ctools_dta_type a, ctools_dta_type b)
{
    if (a == b) return a;
    if (a == CTOOLS_DTA_DOUBLE || b == CTOOLS_DTA_DOUBLE) return CTOOLS_DTA_DOUBLE;
    if (a == CTOOLS_DTA_FLOAT || b == CTOOLS_DTA_FLOAT) {
        ctools_dta_type o = a == CTOOLS_DTA_FLOAT ? b : a;
        return o == CTOOLS_DTA_LONG ? CTOOLS_DTA_DOUBLE : CTOOLS_DTA_FLOAT;
    }
    return a > b ? a : b; /* byte < int < long */
}

static void type_text(ctools_dta_type t, int width, char *buf, size_t cap)
{
    switch (t) {
    case CTOOLS_DTA_BYTE: snprintf(buf, cap, "byte"); break;
    case CTOOLS_DTA_INT: snprintf(buf, cap, "int"); break;
    case CTOOLS_DTA_LONG: snprintf(buf, cap, "long"); break;
    case CTOOLS_DTA_FLOAT: snprintf(buf, cap, "float"); break;
    case CTOOLS_DTA_DOUBLE: snprintf(buf, cap, "double"); break;
    case CTOOLS_DTA_STR: snprintf(buf, cap, "str%d", width > 0 ? width : 1); break;
    default: snprintf(buf, cap, "strL"); break;
    }
}

static void plan_field(FILE *f, const char *s)
{
    size_t n = s ? strlen(s) : 0;
    fprintf(f, "%llu:", (unsigned long long)n);
    if (n) fwrite(s, 1, n, f);
}

/* Value labels the plan defines for new variables. */
typedef struct
{
    char name[CSQL_NAME_BYTES];
    const csql_source *src; /* the source it comes from; NULL for an ENUM's */
    const char *orig;       /* its name there */
    size_t n;
    const int32_t *values;
    char *const *texts;
} plan_label;

typedef struct
{
    char (*mem)[CSQL_NAME_BYTES]; /* labels in memory */
    size_t nmem;
    plan_label *labs;
    size_t nlabs;
} plan_labels;

static int plan_name_taken(const plan_labels *p, const char *name)
{
    for (size_t i = 0; i < p->nmem; i++)
        if (!strcmp(p->mem[i], name)) return 1;
    for (size_t i = 0; i < p->nlabs; i++)
        if (!strcmp(p->labs[i].name, name)) return 1;
    return 0;
}

/* base, or base_1, base_2, ... (cut to whole characters within 32) when a
 * label in memory or of the plan has that name. */
static void plan_name_free(const plan_labels *p, const char *base, char out[CSQL_NAME_BYTES])
{
    snprintf(out, CSQL_NAME_BYTES, "%s", base);
    for (int k = 1; plan_name_taken(p, out); k++) {
        char suffix[16];
        int sl = snprintf(suffix, sizeof(suffix), "_%d", k);
        size_t o = 0, chars = 0;
        for (const char *q = base; *q;) {
            size_t len = 1;
            while (q[len] && ((unsigned char)q[len] & 0xC0) == 0x80) len++;
            if (chars + 1 + (size_t)sl > 32 || o + len + (size_t)sl >= CSQL_NAME_BYTES) break;
            memcpy(out + o, q, len);
            o += len, q += len, chars++;
        }
        memcpy(out + o, suffix, (size_t)sl + 1);
    }
}

static int vlabel_same(const csql_vlabel *a, const plan_label *b)
{
    if (a->n != b->n) return 0;
    for (size_t k = 0; k < a->n; k++)
        if (a->values[k] != b->values[k] || strcmp(a->texts[k], b->texts[k])) return 0;
    return 1;
}

/* A strictly ordered BIGINT _n needs no per-row atomic bitmap. Check each
 * chunk during measurement, then check that the intervals are disjoint.
 * A zero lower bound sends the whole result through the full check. */
typedef struct
{
    int64_t lo, hi;
} obs_range;

static obs_range measure_obs(duckdb_vector vec, size_t n)
{
    const int64_t *v = DK(vector_get_data)(vec);
    if (!n || !all_valid(DK(vector_get_validity)(vec), n)) return (obs_range){0};
    int unordered = 0;
    if (v[0] > v[n - 1]) {
        for (size_t i = 1; i < n; i++) unordered |= v[i] >= v[i - 1];
        return (obs_range){unordered ? 0 : v[n - 1], v[0]};
    }
    for (size_t i = 1; i < n; i++) unordered |= v[i] <= v[i - 1];
    return (obs_range){unordered ? 0 : v[0], v[n - 1]};
}

static int ordered_obs(const obs_range *ranges, size_t nchunks, int64_t nobs)
{
    if (!ranges) return 0;
    int ascending = 1, descending = 1;
    for (size_t i = 0; i < nchunks; i++) {
        if (ranges[i].lo < 1 || ranges[i].hi > nobs) return 0;
        if (i) {
            ascending &= ranges[i - 1].hi < ranges[i].lo;
            descending &= ranges[i - 1].lo > ranges[i].hi;
            if (!ascending && !descending) return 0;
        }
    }
    return 1;
}

static int store_plan(csql_ctx *ctx, duckdb_result *res, const csql_out_opts *opts, res_col *cols, size_t ncols,
                      size_t nchunks, uint64_t total, const obs_range *ranges)
{
    const csql_source *mem = ctx->stata;
    int64_t nobs = ctx->stata_N; /* _N: _n names any observation */
    size_t jn = ncols;
    int rc = 0;
    if (!mem || !mem->nvars) {
        snprintf(ctx->error, sizeof(ctx->error), "there are no data in memory to store the result into");
        return 198;
    }
    for (size_t j = 0; j < ncols; j++)
        if (cols[j].orig && csql_name_eq_ci(cols[j].orig, "_n")) {
            if (jn < ncols) {
                snprintf(ctx->error, sizeof(ctx->error), "the result has more than one column named _n");
                return 198;
            }
            jn = j;
        }
    if (jn == ncols) {
        snprintf(ctx->error, sizeof(ctx->error),
                 "the result needs the observation number _n to store its rows: select it from stata_n "
                 "(SELECT _n, ... FROM stata_n)");
        return 198;
    }
    col_kind nk = cols[jn].kind;
    if (nk != K_INT && nk != K_UINT && nk != K_HUGE && nk != K_UHUGE && nk != K_DECIMAL && nk != K_DOUBLE &&
        nk != K_FLOAT) {
        snprintf(ctx->error, sizeof(ctx->error), "_n must be a number: the observation of each row");
        return 109;
    }

    /* every row names one observation, and no observation twice */
    if (!ordered_obs(ranges, nchunks, nobs)) {
        uint64_t words = ((uint64_t)(nobs > 0 ? nobs : 0) + 63) / 64;
        uint64_t *seen = calloc(words ? words : 1, sizeof(uint64_t));
        int bad = 0;
        double badv = 0;
        int nt = ctx->threads > 0 ? ctx->threads : 1;
        if (nt > (int)nchunks) nt = nchunks ? (int)nchunks : 1;
        if (!seen) return 920;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nt) schedule(dynamic, 8)
#endif
        for (long ch = 0; ch < (long)nchunks; ch++) {
            int stop;
#ifdef _OPENMP
#pragma omp atomic read
#endif
            stop = bad;
            if (stop) continue;
            duckdb_data_chunk chunk = DK(result_get_chunk)(*res, (idx_t)ch);
            if (!chunk) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
                bad = 4;
                continue;
            }
            size_t m = (size_t)DK(data_chunk_get_size)(chunk);
            duckdb_vector vec = DK(data_chunk_get_vector)(chunk, (idx_t)jn);
            const void *d = DK(vector_get_data)(vec);
            const uint64_t *valid = DK(vector_get_validity)(vec);
            for (size_t i = 0; i < m; i++) {
                int why = 0;
                double v = 0;
                if (!row_valid(valid, i)) why = 1;
                else {
                    v = observation_at(&cols[jn], d, i);
                    if (!(v >= 1 && v <= (double)nobs) || v != floor(v)) why = 2;
                    else {
                        uint64_t o = (uint64_t)v - 1, bit = UINT64_C(1) << (o & 63);
                        uint64_t old = __atomic_fetch_or(&seen[o >> 6], bit, __ATOMIC_RELAXED);
                        if (old & bit) why = 3;
                    }
                }
                if (why) {
#ifdef _OPENMP
#pragma omp critical(csql_store_bad)
#endif
                    {
                        if (!bad) bad = why, badv = v;
                    }
                    break;
                }
            }
            DK(destroy_data_chunk)(&chunk);
        }
        free(seen);
        if (bad == 4) return 920;
        if (bad == 1) {
            snprintf(ctx->error, sizeof(ctx->error), "_n is NULL in a row of the result: each row needs the observation it goes to");
            return 459;
        }
        if (bad == 2 && nk == K_DECIMAL && isnan(badv)) {
            snprintf(ctx->error, sizeof(ctx->error), "_n must be a whole number in every row");
            return 459;
        }
        if (bad == 2) {
            snprintf(ctx->error, sizeof(ctx->error), "_n = %.17g is not an observation of the data in memory (1 to %lld)",
                     badv, (long long)nobs);
            return 459;
        }
        if (bad == 3) {
            snprintf(ctx->error, sizeof(ctx->error),
                     "observation %.0f appears in more than one row of the result; each observation takes at most one",
                     badv);
            return 459;
        }
    }

    /* the targets: every other column, a new variable or (replace) an
     * existing one */
    size_t ntg = ncols - 1;
    res_col *tcol = calloc(ntg ? ntg : 1, sizeof(*tcol));
    size_t *tsrc = calloc(ntg ? ntg : 1, sizeof(*tsrc));
    ctools_dta_type *ttype = calloc(ntg ? ntg : 1, sizeof(*ttype));
    int *twidth = calloc(ntg ? ntg : 1, sizeof(*twidth));
    unsigned char *tnew = calloc(ntg ? ntg : 1, 1);
    unsigned char *recast = calloc(ntg ? ntg : 1, 1);
    const csql_source **csrc = calloc(ntg ? ntg : 1, sizeof(*csrc));
    int32_t **enum_vals = calloc(ntg ? ntg : 1, sizeof(*enum_vals));
    plan_labels pl = {0};
    if (!tcol || !tsrc || !ttype || !twidth || !tnew || !recast || !csrc || !enum_vals) rc = 920;
    int strl_min = opts->strl_min > 0 && opts->strl_min < CSQL_STR_MAX ? opts->strl_min : CSQL_STR_MAX;
    for (size_t j = 0, t = 0; !rc && j < ncols; j++) {
        if (j == jn) continue;
        res_col *c = &cols[j];
        const csql_meta_var *ev = NULL;
        if (opts->replace && c->orig && strcmp(c->orig, c->name)) {
            snprintf(ctx->error, sizeof(ctx->error), "replace requires unique, valid Stata column names: %s", c->orig);
            rc = 198;
            break;
        }
        for (size_t v = 0; v < mem->nvars && !ev; v++)
            if (!strcmp(mem->vars[v].name, c->name)) ev = &mem->vars[v];
        if (ev && !opts->replace) {
            snprintf(ctx->error, sizeof(ctx->error), "variable %s already defined (replace overwrites it)", c->name);
            rc = 110;
            break;
        }
        decide(c, strl_min);
        tsrc[t] = j;
        if (ev) {
            int ew;
            ctools_dta_type et = code_type(ev->type, &ew);
            /* a DATE into a %tm (%tq, %th, %tw) variable: its periods */
            if (c->kind == K_DATE && ctx->datetime) c->period = csql_period_format(ev->format);
            if (c->kind == K_DATE && ctx->datetime && fmt_kind(ev->format, "tc")) {
                /* value_at() stores milliseconds here, rather than day counts. */
                c->period = 'c';
                c->stype = CTOOLS_DTA_DOUBLE;
            }
            if (c->kind == K_TS && ctx->datetime) {
                c->period = csql_period_format(ev->format);
                if (fmt_kind(ev->format, "td") || (ev->format[0] == '%' && ev->format[1] == 'd')) c->period = 'd';
            }
            int estr = !numeric_stype(et), cstr = !numeric_stype(c->stype);
            if (c->kind == K_NULL) {
                /* NULL clears a variable of either kind */
                ttype[t] = et, twidth[t] = ew;
            } else if (c->kind == K_ENUM && !estr) {
                /* its codes would land under the variable's own value
                   label, and the ENUM's texts would be lost */
                snprintf(ctx->error, sizeof(ctx->error),
                         "replace cannot store the ENUM column %s in the existing numeric variable; "
                         "CAST it to VARCHAR, or store it as a new variable", c->name);
                rc = 109;
                break;
            } else if (estr != cstr) {
                snprintf(ctx->error, sizeof(ctx->error), "type mismatch: %s is a %s variable, and its column holds %s",
                         c->name, estr ? "string" : "numeric", cstr ? "text" : "numbers");
                rc = 109;
                break;
            } else if (!estr) {
                ttype[t] = promote(et, c->stype);
            } else if (et == CTOOLS_DTA_STRL || c->stype == CTOOLS_DTA_STRL) {
                ttype[t] = CTOOLS_DTA_STRL;
            } else {
                ttype[t] = CTOOLS_DTA_STR;
                twidth[t] = ew > c->width ? ew : c->width;
            }
            recast[t] = ttype[t] != et || (ttype[t] == CTOOLS_DTA_STR && twidth[t] != ew);
        } else {
            tnew[t] = 1;
            inherit(ctx, c, opts->labels, &csrc[t]);
            ttype[t] = c->stype;
            twidth[t] = c->stype == CTOOLS_DTA_STR ? c->width : 0;
        }
        tcol[t] = *c;
        tcol[t].dict = NULL;
        tcol[t].ndict = 0;
        t++;
    }

    /* value labels of new variables: an ENUM's codes, or the label of the
     * source the variable takes its description from; a name already in
     * memory (with other contents) or in the plan gets _1, _2, ... */
    if (!rc) {
        size_t nm = 0;
        const char *p = opts->vlnames ? opts->vlnames : "";
        for (const char *q = p; *q;) {
            while (*q == ' ') q++;
            if (!*q) break;
            nm++;
            while (*q && *q != ' ') q++;
        }
        pl.mem = calloc(nm ? nm : 1, CSQL_NAME_BYTES);
        pl.labs = calloc(ntg ? ntg : 1, sizeof(*pl.labs));
        if (!pl.mem || !pl.labs) rc = 920;
        for (const char *q = p; !rc && *q;) {
            while (*q == ' ') q++;
            if (!*q) break;
            const char *e = q;
            while (*e && *e != ' ') e++;
            snprintf(pl.mem[pl.nmem++], CSQL_NAME_BYTES, "%.*s", (int)(e - q), q);
            q = e;
        }
    }
    for (size_t t = 0; !rc && t < ntg; t++) {
        res_col *c = &tcol[t];
        const res_col *full = &cols[tsrc[t]];
        if (!tnew[t]) continue;
        if (c->kind == K_ENUM && full->ndict) {
            plan_label *L = &pl.labs[pl.nlabs];
            plan_name_free(&pl, c->name, L->name);
            enum_vals[t] = malloc(full->ndict * sizeof(int32_t));
            if (!enum_vals[t]) {
                rc = 920;
                break;
            }
            for (size_t k = 0; k < full->ndict; k++) enum_vals[t][k] = (int32_t)(k + 1);
            L->src = NULL, L->orig = NULL;
            L->n = full->ndict, L->values = enum_vals[t], L->texts = full->dict;
            snprintf(c->vlabel, sizeof(c->vlabel), "%s", L->name);
            pl.nlabs++;
        } else if (c->vlabel[0] && csrc[t]) {
            const csql_source *lsrc = csrc[t];
            if (lsrc == mem) continue; /* the label in memory itself */
            const csql_vlabel *vl = csql_source_label(lsrc, c->vlabel);
            if (!vl) {
                c->vlabel[0] = '\0';
                continue;
            }
            size_t l = 0;
            /* the same label of the same source, in the plan already */
            for (; l < pl.nlabs; l++)
                if (pl.labs[l].src == lsrc && !strcmp(pl.labs[l].orig, vl->name)) break;
            /* one of the same name and contents, in the plan */
            if (l == pl.nlabs)
                for (l = 0; l < pl.nlabs; l++)
                    if (!strcmp(pl.labs[l].name, vl->name)) {
                        if (!vlabel_same(vl, &pl.labs[l])) l = pl.nlabs;
                        break;
                    }
            if (l < pl.nlabs) {
                snprintf(c->vlabel, sizeof(c->vlabel), "%s", pl.labs[l].name);
                continue;
            }
            /* one of the same name and contents, in memory */
            const csql_vlabel *ml = csql_source_label(mem, vl->name);
            if (ml) {
                plan_label probe = {{0}, NULL, NULL, vl->n, vl->values, vl->texts};
                if (vlabel_same(ml, &probe)) {
                    snprintf(c->vlabel, sizeof(c->vlabel), "%s", vl->name);
                    continue;
                }
            }
            plan_label *L = &pl.labs[pl.nlabs];
            plan_name_free(&pl, vl->name, L->name);
            L->src = lsrc, L->orig = vl->name;
            L->n = vl->n, L->values = vl->values, L->texts = vl->texts;
            snprintf(c->vlabel, sizeof(c->vlabel), "%s", L->name);
            pl.nlabs++;
        }
    }

    /* notes the user should see */
    for (size_t t = 0; !rc && t < ntg; t++) {
        const res_col *c = &tcol[t];
        if (c->imprecise)
            ctools_msg("", "{txt}note: %s has %llu integer value%s beyond 2^53, stored as double and rounded", c->name,
                       (unsigned long long)c->imprecise, c->imprecise == 1 ? "" : "s");
        if (c->nonfinite)
            ctools_msg("", "{txt}note: %s has %llu value%s that Stata cannot hold (NaN, infinite or too large), "
                       "stored as missing", c->name, (unsigned long long)c->nonfinite, c->nonfinite == 1 ? "" : "s");
    }

    /* the plan */
    if (!rc) {
        FILE *f = ctools_fopen(opts->path, "wb");
        char num[64], type[32];
        if (!f) {
            snprintf(ctx->error, sizeof(ctx->error), "could not write %s", opts->path);
            rc = 603;
        } else {
            fputs("N ", f);
            snprintf(num, sizeof(num), "%llu", (unsigned long long)total);
            plan_field(f, num);
            snprintf(num, sizeof(num), "%lld", (long long)nobs);
            plan_field(f, num);
            fputc('\n', f);
            for (size_t t = 0; t < ntg; t++) {
                const res_col *c = &tcol[t];
                type_text(ttype[t], twidth[t], type, sizeof(type));
                fputs("T ", f);
                plan_field(f, c->name);
                plan_field(f, tnew[t] ? "new" : recast[t] ? "recast" : "old");
                plan_field(f, type);
                plan_field(f, tnew[t] ? c->format : "");
                plan_field(f, tnew[t] ? c->vlabel : "");
                plan_field(f, tnew[t] ? c->label : "");
                fputc('\n', f);
            }
            /* characteristics of new variables, from their source variables */
            for (size_t t2 = 0; opts->labels && t2 < ntg; t2++) {
                const res_col *c = &tcol[t2];
                if (!tnew[t2] || !c->vsrc || !c->vmeta) continue;
                for (size_t i = 0; i < c->vsrc->nchars; i++) {
                    const csql_char *ch = &c->vsrc->chars[i];
                    if (strcmp(ch->owner, c->vmeta->name) || char_skipped(ch->name)) continue;
                    fputs("C ", f);
                    plan_field(f, c->name);
                    plan_field(f, ch->name);
                    plan_field(f, ch->text);
                    fputc('\n', f);
                }
            }
            for (size_t l = 0; l < pl.nlabs; l++)
                for (size_t k = 0; k < pl.labs[l].n; k++) {
                    fputs("L ", f);
                    plan_field(f, pl.labs[l].name);
                    vlabel_value_text(num, sizeof(num), (long)pl.labs[l].values[k]);
                    plan_field(f, num);
                    plan_field(f, pl.labs[l].texts[k] ? pl.labs[l].texts[k] : "");
                    fputc('\n', f);
                }
            if (fclose(f) != 0) {
                snprintf(ctx->error, sizeof(ctx->error), "could not write %s", opts->path);
                rc = 603;
            }
        }
    }

    for (size_t t = 0; enum_vals && t < ntg; t++) free(enum_vals[t]);
    free(enum_vals);
    free(pl.mem);
    free(pl.labs);
    free(csrc);
    free(recast);
    free(twidth);
    if (rc) {
        free(tcol), free(tsrc), free(ttype), free(tnew);
        return rc;
    }
    csql_store_free();
    g_store.active = 1;
    g_store.res = *res;
    g_store.nchunks = nchunks;
    g_store.nobs = nobs;
    g_store.ncol = cols[jn];
    g_store.ncol.dict = NULL;
    g_store.ncol.ndict = 0;
    g_store.jn = jn;
    g_store.ntargets = ntg;
    g_store.tcol = tcol;
    g_store.tsrc = tsrc;
    g_store.ttype = ttype;
    g_store.tnew = tnew;
    return 0;
}

static void put_u32(unsigned char *p, uint32_t v)
{
    p[0] = (unsigned char)v, p[1] = (unsigned char)(v >> 8), p[2] = (unsigned char)(v >> 16),
    p[3] = (unsigned char)(v >> 24);
}

int csql_store_values(csql_ctx *ctx, const char *strl_path, int *nstrl)
{
    store_state *g = &g_store;
    int err = 0, nt = ctx->threads > 0 ? ctx->threads : 1, any_strl = 0;
    *nstrl = 0;
    if (!g->active) return 198;
    if (SF_nvars() != (ST_int)g->ntargets || (int64_t)SF_nobs() != g->nobs) {
        snprintf(ctx->error, sizeof(ctx->error), "the data in memory changed between the query and the store");
        return 198;
    }
    for (size_t k = 0; k < g->ntargets; k++) {
        int str = !numeric_stype(g->ttype[k]), strl = g->ttype[k] == CTOOLS_DTA_STRL;
        if ((SF_var_is_string((ST_int)k + 1) != 0) != str || (str && (SF_var_is_strl((ST_int)k + 1) != 0) != strl)) {
            snprintf(ctx->error, sizeof(ctx->error), "variable %s does not have the planned type", g->tcol[k].name);
            return 198;
        }
        any_strl |= strl;
    }
    if (nt > (int)g->nchunks) nt = g->nchunks ? (int)g->nchunks : 1;
    const ST_IIID vstore = (_stata_)->safestore;
    const ST_IIIS sstore = (_stata_)->sstore;
    const double miss = csql_missing();
#ifdef _OPENMP
#pragma omp parallel for num_threads(nt) schedule(dynamic, 4)
#endif
    for (long ch = 0; ch < (long)g->nchunks; ch++) {
        int stop;
#ifdef _OPENMP
#pragma omp atomic read
#endif
        stop = err;
        if (stop) continue;
        duckdb_data_chunk chunk = DK(result_get_chunk)(g->res, (idx_t)ch);
        size_t m = chunk ? (size_t)DK(data_chunk_get_size)(chunk) : 0;
        const int64_t *ids = NULL;
        int64_t *converted = NULL;
        int e = chunk ? 0 : 920;
        if (!e) {
            duckdb_vector nv = DK(data_chunk_get_vector)(chunk, (idx_t)g->jn);
            const void *nd = DK(vector_get_data)(nv);
            /* stata_n already supplies checked BIGINT observation numbers.
             * Other expressions need conversion only once per chunk. */
            if (g->ncol.type == DUCKDB_TYPE_BIGINT) ids = nd;
            else if (m) {
                converted = ctools_safe_malloc2(m, sizeof(*converted));
                if (!converted) e = 920;
                else {
                    for (size_t i = 0; i < m; i++) converted[i] = (int64_t)observation_at(&g->ncol, nd, i);
                    ids = converted;
                }
            }
        }
        for (size_t k = 0; !e && k < g->ntargets; k++) {
            if (g->ttype[k] == CTOOLS_DTA_STRL) continue;
            const res_col *c = &g->tcol[k];
            duckdb_vector vec = DK(data_chunk_get_vector)(chunk, (idx_t)g->tsrc[k]);
            const void *d = DK(vector_get_data)(vec);
            const uint64_t *valid = DK(vector_get_validity)(vec);
            ST_int var = (ST_int)k + 1;
            if (c->kind == K_DOUBLE && !c->nonfinite) {
                const double *x = d;
                for (size_t i = 0; i < m; i++) {
                    if (vstore(var, (ST_int)ids[i], row_valid(valid, i) ? x[i] : miss)) {
                        e = 198;
                        break;
                    }
                }
            } else if (numeric_stype(g->ttype[k])) {
                double lim = c->kind == K_FLOAT ? 0x1p127 : 0x1p1023;
                for (size_t i = 0; i < m; i++) {
                    double v = miss;
                    if (c->kind != K_NULL && row_valid(valid, i)) {
                        v = value_at(c, d, i);
                        if (!(v < lim && v > -lim)) v = miss;
                    }
                    if (vstore(var, (ST_int)ids[i], v)) {
                        e = 198;
                        break;
                    }
                }
            } else {
                char sbuf[CSQL_STR_MAX + 1];
                for (size_t i = 0; i < m; i++) {
                    size_t len = 0;
                    const char *s = "";
                    if ((c->kind == K_STRING || c->kind == K_BLOB) && row_valid(valid, i)) string_at(d, i, &s, &len);
                    if (len > CSQL_STR_MAX) len = CSQL_STR_MAX;
                    memcpy(sbuf, s, len);
                    sbuf[len] = '\0';
                    if (sstore(var, (ST_int)ids[i], sbuf)) {
                        e = 198;
                        break;
                    }
                }
            }
        }
        free(converted);
        if (chunk) DK(destroy_data_chunk)(&chunk);
        if (e) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            err = e;
        }
    }
    if (err) {
        if (!ctx->error[0])
            snprintf(ctx->error, sizeof(ctx->error), err == 920 ? "out of memory" : "could not store a value");
        return err;
    }

    /* strL values, for the ado: per strL target its 1-based index, then
     * (observation, length, bytes) records, ending with (0, 0); integers
     * are 4-byte little-endian */
    if (any_strl) {
        FILE *f = ctools_fopen(strl_path, "wb");
        unsigned char hdr[8];
        if (!f) {
            snprintf(ctx->error, sizeof(ctx->error), "could not write %s", strl_path);
            return 603;
        }
        for (size_t k = 0; !err && k < g->ntargets; k++) {
            if (g->ttype[k] != CTOOLS_DTA_STRL) continue;
            const res_col *c = &g->tcol[k];
            put_u32(hdr, (uint32_t)(k + 1));
            fwrite(hdr, 1, 4, f);
            (*nstrl)++;
            for (size_t ch = 0; !err && ch < g->nchunks; ch++) {
                duckdb_data_chunk chunk = DK(result_get_chunk)(g->res, (idx_t)ch);
                if (!chunk) {
                    err = 920;
                    break;
                }
                size_t m = (size_t)DK(data_chunk_get_size)(chunk);
                duckdb_vector nv = DK(data_chunk_get_vector)(chunk, (idx_t)g->jn);
                const void *nd = DK(vector_get_data)(nv);
                duckdb_vector vec = DK(data_chunk_get_vector)(chunk, (idx_t)g->tsrc[k]);
                const void *d = DK(vector_get_data)(vec);
                const uint64_t *valid = DK(vector_get_validity)(vec);
                for (size_t i = 0; i < m; i++) {
                    size_t len = 0;
                    const char *s = "";
                    if ((c->kind == K_STRING || c->kind == K_BLOB) && row_valid(valid, i)) string_at(d, i, &s, &len);
                    /* a new variable is "" already */
                    if (!len && g->tnew[k]) continue;
                    put_u32(hdr, (uint32_t)observation_at(&g->ncol, nd, i));
                    put_u32(hdr + 4, (uint32_t)len);
                    if (fwrite(hdr, 1, 8, f) != 8 || (len && fwrite(s, 1, len, f) != len)) err = 603;
                }
                DK(destroy_data_chunk)(&chunk);
            }
            memset(hdr, 0, sizeof(hdr));
            fwrite(hdr, 1, 8, f);
        }
        if (fclose(f) != 0 && !err) err = 603;
        if (err) {
            snprintf(ctx->error, sizeof(ctx->error), err == 920 ? "out of memory" : "could not write %s", strl_path);
            return err;
        }
    }
    return 0;
}

/* ------------------------------------------------------------ output */

static int rows_push(res_rows *r, duckdb_data_chunk chunk, size_t n)
{
    if (r->nchunks + 1 >= r->cap) {
        size_t cap = r->cap ? r->cap * 2 : 256;
        duckdb_data_chunk *c = realloc(r->chunks, cap * sizeof(*c));
        if (!c) return 920;
        r->chunks = c;
        uint64_t *s = realloc(r->starts, (cap + 1) * sizeof(*s));
        if (!s) return 920;
        r->starts = s;
        r->cap = cap;
    }
    if (!r->nchunks) r->starts[0] = 0;
    r->chunks[r->nchunks++] = chunk;
    r->nrows += n;
    r->starts[r->nchunks] = r->nrows;
    return 0;
}

static void rows_free(res_rows *r)
{
    for (size_t i = 0; r->chunks && i < r->nchunks; i++) DK(destroy_data_chunk)(&r->chunks[i]);
    free(r->chunks);
    free(r->starts);
    memset(r, 0, sizeof(*r));
}

static void cols_free(res_col *cols, size_t n)
{
    for (size_t j = 0; cols && j < n; j++) {
        for (size_t k = 0; cols[j].dict && k < cols[j].ndict; k++) DK(free)(cols[j].dict[k]);
        free(cols[j].dict);
    }
    free(cols);
}

/* The first row of a materialized result, for scalar(), local() and r(). */
static int first_row_of(duckdb_result *res, const csql_out_opts *opts, const res_col *cols, size_t ncols,
                        uint64_t total)
{
    if (!total || (!opts->firstrow && total != 1)) return 0;
    duckdb_data_chunk c0 = DK(result_get_chunk)(*res, 0);
    if (!c0) return 920;
    int rc = save_first_row(cols, ncols, c0);
    DK(destroy_data_chunk)(&c0);
    return rc;
}

int csql_result_output(csql_ctx *ctx, duckdb_result *res, int streaming, const csql_out_opts *opts,
                       int64_t *nrows_out, int64_t *ncols_out)
{
    (void)streaming;
    size_t ncols = (size_t)DK(column_count)(res);
    res_col *cols = calloc(ncols ? ncols : 1, sizeof(*cols));
    res_rows rows = {0};
    int rc = 0;
    double t0 = ctools_timer_seconds();
    if (!cols) return 920;
    char (*names)[CSQL_NAME_BYTES] = calloc(ncols ? ncols : 1, CSQL_NAME_BYTES);
    if (!names) {
        free(cols);
        return 920;
    }
    for (size_t j = 0; j < ncols; j++) {
        res_col *c = &cols[j];
        duckdb_logical_type lt = DK(column_logical_type)(res, (idx_t)j);
        c->kind = kind_of(lt, c);
        DK(destroy_logical_type)(&lt);
        const char *nm = DK(column_name)(res, (idx_t)j);
        c->orig = (char *)nm;
        c->renamed = csql_stata_name(nm ? nm : "", c->name, names, j);
        memcpy(names[j], c->name, CSQL_NAME_BYTES);
        if (c->kind == K_OTHER && opts->mode != CSQL_OUT_DISPLAY) {
            snprintf(ctx->error, sizeof(ctx->error),
                     "column %s has a type csql cannot store in Stata; cast it in the query "
                     "(for example CAST(%s AS VARCHAR))",
                     nm ? nm : "", nm ? nm : "");
            rc = 459;
        }
    }
    free(names);
    /* before any output: scalar(), local(), r() and matrix() return the
     * values the variables would hold */
    for (size_t j = 0; j < ncols; j++) cols[j].period = source_period(ctx, &cols[j]);

    /* rows */
    uint64_t limit = opts->mode == CSQL_OUT_DISPLAY ? (uint64_t)(opts->rows > 0 ? opts->rows : 0) : UINT64_MAX;
    uint64_t total = 0;
    int random = (opts->mode == CSQL_OUT_DTA || opts->mode == CSQL_OUT_STORE) && !streaming && DK(result_get_chunk) &&
                 DK(result_chunk_count);
    if (!rc && random) {
        rows.random = 1;
        rows.res = res;
        rows.nchunks = (size_t)DK(result_chunk_count)(*res);
        rows.starts = calloc(rows.nchunks + 1, sizeof(uint64_t));
        if (!rows.starts) rc = 920;
    }
    while (!rc && !random) {
        duckdb_data_chunk chunk = DK(fetch_chunk)(*res);
        if (!chunk) break;
        size_t n = (size_t)DK(data_chunk_get_size)(chunk);
        if (n == 0) {
            DK(destroy_data_chunk)(&chunk);
            continue;
        }
        total += n;
        /* a listing keeps the rows it shows (and the first, for r()) */
        if (opts->mode == CSQL_OUT_DISPLAY && rows.nrows >= (limit ? limit : 1)) {
            DK(destroy_data_chunk)(&chunk);
        } else if ((rc = rows_push(&rows, chunk, n)) != 0) {
            DK(destroy_data_chunk)(&chunk);
        }
        if (!rc && !ctx->no_cancel && csql_break_requested(ctx)) {
            atomic_store(&ctx->cancelled, 1);
            DK(interrupt)(ctx->con);
            rc = 1;
        }
    }
    if (!rc) {
        const char *err = DK(result_error)(res);
        if (err && *err) {
            snprintf(ctx->error, sizeof(ctx->error), "%s", err);
            rc = 198;
        }
    }
    double t_fetch = ctools_timer_seconds();

    if (!rc && (opts->firstrow || total == 1) && rows.nchunks && !random &&
        (opts->mode == CSQL_OUT_DISPLAY || opts->mode == CSQL_OUT_MATRIX))
        rc = save_first_row(cols, ncols, rows.chunks[0]);
    if (!rc && opts->mode == CSQL_OUT_MATRIX) {
        rc = write_matrix(ctx, cols, ncols, &rows, opts);
    } else if (!rc && opts->mode == CSQL_OUT_DISPLAY) {
        for (size_t j = 0; j < ncols; j++) decide(&cols[j], CSQL_STR_MAX);
        uint64_t shown = rows.nrows < limit ? rows.nrows : limit;
        if (ncols) rc = display_rows(cols, ncols, &rows, shown, total, opts->linesize);
        if (ctx->verbose) {
            ctx->t_fetch += t_fetch - t0;
            ctx->t_display += ctools_timer_seconds() - t_fetch;
        }
    } else if (!rc) {
        /* measure, in parallel over chunks */
        col_stats *part = NULL;
        obs_range *ranges = NULL;
        size_t jn = ncols;
        if (opts->mode == CSQL_OUT_STORE && random && rows.nchunks) {
            for (size_t j = 0; j < ncols; j++) {
                if (cols[j].type != DUCKDB_TYPE_BIGINT || !cols[j].orig || !csql_name_eq_ci(cols[j].orig, "_n"))
                    continue;
                ranges = calloc(rows.nchunks, sizeof(*ranges));
                jn = j;
                break;
            }
        }
        int nt = ctx->threads > 0 ? ctx->threads : 1;
        if (nt > (int)rows.nchunks) nt = rows.nchunks ? (int)rows.nchunks : 1;
        part = calloc((size_t)nt * (ncols ? ncols : 1), sizeof(col_stats));
        if (!part) rc = 920;
        if (!rc) {
            int failed = 0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nt) schedule(dynamic, 8)
#endif
            for (long ch = 0; ch < (long)rows.nchunks; ch++) {
#ifdef _OPENMP
                int tid = omp_get_thread_num();
#else
                int tid = 0;
#endif
                int owned;
                duckdb_data_chunk chunk = rows_chunk(&rows, (size_t)ch, &owned);
                if (!chunk) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
                    failed = 1;
                    continue;
                }
                size_t m = owned ? (size_t)DK(data_chunk_get_size)(chunk)
                                 : (size_t)(rows.starts[ch + 1] - rows.starts[ch]);
                if (owned) rows.starts[ch + 1] = m; /* sizes; summed below */
                for (size_t j = 0; j < ncols; j++) {
                    duckdb_vector vec = DK(data_chunk_get_vector)(chunk, (idx_t)j);
                    if (j == jn && ranges) ranges[ch] = measure_obs(vec, m);
                    else stats_chunk(&cols[j], vec, m, &part[(size_t)tid * ncols + j]);
                }
                if (owned) DK(destroy_data_chunk)(&chunk);
            }
            if (failed) rc = 920;
            if (random) {
                rows.starts[0] = 0;
                for (size_t ch = 0; ch < rows.nchunks; ch++) rows.starts[ch + 1] += rows.starts[ch];
                rows.nrows = total = rows.starts[rows.nchunks];
            }
            for (size_t j = 0; j < ncols; j++) {
                col_stats s = {0};
                for (int t = 0; t < nt; t++) stats_merge(&s, &part[(size_t)t * ncols + j]);
                cols[j].imin = s.imin, cols[j].imax = s.imax, cols[j].dmin = s.dmin, cols[j].dmax = s.dmax;
                cols[j].any = s.any, cols[j].maxlen = s.maxlen, cols[j].has_nul = s.has_nul;
                cols[j].imprecise = s.imprecise, cols[j].nonfinite = s.nonfinite;
                cols[j].double_nulls = s.double_nulls;
            }
        }
        free(part);
        double t_stats = ctools_timer_seconds();
        /* a store first settles the periods: the variables stored into say */
        if (opts->mode == CSQL_OUT_STORE) {
            if (!rc && !random) rc = 198;
            if (!rc) rc = store_plan(ctx, res, opts, cols, ncols, rows.nchunks, total, ranges);
            free(ranges);
            if (!rc) rc = first_row_of(res, opts, cols, ncols, total);
            if (ctx->verbose && !rc) {
                ctx->t_fetch += t_fetch - t0;
                ctx->t_types += ctools_timer_seconds() - t_fetch;
            }
            goto store_done;
        }
        if (!rc) rc = first_row_of(res, opts, cols, ncols, total);

        /* the dataset's description */
        ctools_dta_column *dcols = calloc(ncols ? ncols : 1, sizeof(*dcols));
        ctools_dta_value_label *labs = calloc(ncols ? ncols : 1, sizeof(*labs));
        size_t nlabs = 0;
        int32_t **enum_vals = calloc(ncols ? ncols : 1, sizeof(int32_t *));
        /* per label written: the source it came from (NULL for an ENUM) and
         * its name there */
        const csql_source **lab_src = calloc(ncols ? ncols : 1, sizeof(*lab_src));
        const char **lab_orig = calloc(ncols ? ncols : 1, sizeof(*lab_orig));
        const csql_source **col_src = calloc(ncols ? ncols : 1, sizeof(*col_src));
        if (!dcols || !labs || !enum_vals || !lab_src || !lab_orig || !col_src) rc = rc ? rc : 920;
        for (size_t j = 0; !rc && j < ncols; j++) {
            decide(&cols[j], opts->strl_min > 0 && opts->strl_min < CSQL_STR_MAX ? opts->strl_min : CSQL_STR_MAX);
            inherit(ctx, &cols[j], opts->labels, &col_src[j]);
        }
        /* Value label names: an inherited label keeps its name; another
         * label of that name (an ENUM's, or one from another source with
         * different contents) gets name_1, name_2, ..., a name no label
         * written or inherited has. */
        for (size_t j = 0; !rc && j < ncols; j++) {
            res_col *c = &cols[j];
            const csql_source *lsrc = col_src[j];
            if (c->kind == K_ENUM && c->ndict) {
                char lname[CSQL_NAME_BYTES];
                label_name_free(lname, c->name, cols, col_src, ncols, labs, nlabs);
                enum_vals[j] = malloc(c->ndict * sizeof(int32_t));
                if (!enum_vals[j]) {
                    rc = 920;
                    break;
                }
                for (size_t k = 0; k < c->ndict; k++) enum_vals[j][k] = (int32_t)(k + 1);
                snprintf(c->vlabel, sizeof(c->vlabel), "%s", lname);
                lab_src[nlabs] = NULL, lab_orig[nlabs] = NULL;
                labs[nlabs++] = (ctools_dta_value_label){c->vlabel, c->ndict, enum_vals[j],
                                                         (const char *const *)c->dict};
            } else if (c->vlabel[0] && lsrc) {
                const csql_vlabel *vl = csql_source_label(lsrc, c->vlabel);
                size_t l = 0;
                /* the same label of the same source, written already */
                for (; l < nlabs; l++)
                    if (lab_src[l] == lsrc && !strcmp(lab_orig[l], vl->name)) break;
                /* else one of the same name: shared when it says the same */
                if (l == nlabs)
                    for (l = 0; l < nlabs; l++)
                        if (!strcmp(labs[l].name, vl->name)) {
                            if (!label_same(&labs[l], vl)) l = nlabs;
                            break;
                        }
                if (l < nlabs) {
                    if (strcmp(labs[l].name, c->vlabel)) snprintf(c->vlabel, sizeof(c->vlabel), "%s", labs[l].name);
                } else {
                    int clash = 0;
                    for (size_t k = 0; k < nlabs && !clash; k++) clash = !strcmp(labs[k].name, vl->name);
                    if (clash) {
                        char lname[CSQL_NAME_BYTES];
                        label_name_free(lname, vl->name, cols, col_src, ncols, labs, nlabs);
                        snprintf(c->vlabel, sizeof(c->vlabel), "%s", lname);
                    }
                    lab_src[nlabs] = lsrc, lab_orig[nlabs] = vl->name;
                    labs[nlabs++] = (ctools_dta_value_label){clash ? c->vlabel : vl->name, vl->n, vl->values,
                                                             (const char *const *)vl->texts};
                }
            }
            dcols[j] = (ctools_dta_column){.name = c->name,
                                           .type = c->stype,
                                           .width = c->stype == CTOOLS_DTA_STR ? c->width : 0,
                                           .format = c->format[0] ? c->format : NULL,
                                           .label = c->label[0] ? c->label : NULL,
                                           .value_label = c->vlabel[0] ? c->vlabel : NULL,
                                           .source = CTOOLS_DTA_SRC_PRODUCER,
                                           .flags = c->kind == K_STRING && !c->has_nul ? CTOOLS_DTA_COL_TEXT : 0};
        }
        /* notes the user should see */
        for (size_t j = 0; !rc && j < ncols; j++) {
            if (cols[j].imprecise)
                ctools_msg("", "{txt}note: %s has %llu integer value%s beyond 2^53, stored as double "
                           "and rounded", cols[j].name, (unsigned long long)cols[j].imprecise,
                           cols[j].imprecise == 1 ? "" : "s");
            if (cols[j].nonfinite)
                ctools_msg("", "{txt}note: %s has %llu value%s that Stata cannot hold (NaN, infinite or "
                           "too large), stored as missing", cols[j].name,
                           (unsigned long long)cols[j].nonfinite, cols[j].nonfinite == 1 ? "" : "s");
        }

        if (!rc) {
            prod_ctx pc = prod_layout(cols, ncols, &rows);
            size_t per = pc.chunks_per_group;
            size_t ngroups = (rows.nchunks + per - 1) / per;
            uint64_t *starts = malloc((ngroups + 1) * sizeof(uint64_t));
            if (!starts) rc = 920;
            for (size_t g = 0; !rc && g <= ngroups; g++) {
                size_t ch = g * per < rows.nchunks ? g * per : rows.nchunks;
                starts[g] = rows.nchunks ? rows.starts[ch] : 0;
            }
            ctools_dta_producer pr = {ngroups, starts, NULL, &pc, prod_fill, prod_release};
            ctools_dta_spec spec;
            ctools_dta_result wres;
            ctools_dta_spec_init(&spec);
            spec.nobs = rows.nrows;
            spec.ncols = ncols;
            spec.cols = dcols;
            spec.labels = labs;
            spec.nlabels = nlabs;
            spec.producer = &pr;
            /* the description beyond the variables, and csql's provenance */
            char_list chl = {0};
            char *qtext = query_char_text(ctx, &rc);
            char version[96];
            snprintf(version, sizeof(version), "DuckDB %s", csql_db.version);
            const csql_source *first = opts->labels ? first_source(ctx) : NULL;
            if (result_chars(ctx, cols, ncols, opts->labels, &chl, qtext, version)) rc = 920;
            spec.chars = chl.v;
            spec.nchars = chl.n;
            spec.data_label = first && first->datalabel ? first->datalabel : NULL;
            spec.threads = ctx->threads;
            spec.temporary = opts->temporary;
            if (!rc) {
                memset(&wres, 0, sizeof(wres));
                rc = ctools_dta_write(opts->path, &spec, &wres);
                if (rc) snprintf(ctx->error, sizeof(ctx->error), "%s", wres.message[0] ? wres.message : "could not write the result");
            }
            free(starts);
            free(chl.v);
            free(qtext);
            if (ctx->verbose && !rc) {
                ctx->t_fetch += t_fetch - t0;
                ctx->t_types += t_stats - t_fetch;
                ctx->t_write += ctools_timer_seconds() - t_stats;
                ctx->dta_bytes += (double)wres.file_bytes;
            }
        }
        for (size_t j = 0; enum_vals && j < ncols; j++) free(enum_vals[j]);
        free(enum_vals);
        free(dcols);
        free(labs);
        free(lab_src);
        free(lab_orig);
        free(col_src);
    }
store_done:
    if (!rc) {
        int store = opts->mode == CSQL_OUT_STORE;
        *nrows_out = (int64_t)total;
        *ncols_out = (int64_t)ncols - (store ? 1 : 0);
        /* renamed columns, for the ado's report */
        csql_buf b = {0};
        for (size_t j = 0; j < ncols; j++)
            if (cols[j].renamed && opts->mode != CSQL_OUT_DISPLAY &&
                !(store && cols[j].orig && csql_name_eq_ci(cols[j].orig, "_n"))) {
                csql_buf_str(&b, b.len ? " " : "");
                csql_buf_str(&b, cols[j].name);
            }
        SF_macro_save("_csql_renamed", b.p ? b.p : "");
        csql_buf_free(&b);
    }
    rows_free(&rows);
    cols_free(cols, ncols);
    return rc;
}

/* ------------------------------------------------------------ Parquet metadata */

/* The kind and a Stata storage type of a column from its DuckDB type, for
 * the description a Parquet file gets (its values are not measured). */
static void kind_from_type(duckdb_type t, res_col *c)
{
    c->stype = CTOOLS_DTA_DOUBLE;
    switch (t) {
    case DUCKDB_TYPE_BOOLEAN: c->kind = K_BOOL, c->stype = CTOOLS_DTA_BYTE; break;
    case DUCKDB_TYPE_TINYINT: c->kind = K_INT, c->bytes = 1, c->stype = CTOOLS_DTA_BYTE; break;
    case DUCKDB_TYPE_SMALLINT: c->kind = K_INT, c->bytes = 2, c->stype = CTOOLS_DTA_INT; break;
    case DUCKDB_TYPE_INTEGER: c->kind = K_INT, c->bytes = 4, c->stype = CTOOLS_DTA_LONG; break;
    case DUCKDB_TYPE_BIGINT: c->kind = K_INT, c->bytes = 8; break;
    case DUCKDB_TYPE_UTINYINT: c->kind = K_UINT, c->bytes = 1, c->stype = CTOOLS_DTA_INT; break;
    case DUCKDB_TYPE_USMALLINT: c->kind = K_UINT, c->bytes = 2, c->stype = CTOOLS_DTA_LONG; break;
    case DUCKDB_TYPE_UINTEGER: case DUCKDB_TYPE_UBIGINT: c->kind = K_UINT, c->bytes = 8; break;
    case DUCKDB_TYPE_HUGEINT: case DUCKDB_TYPE_UHUGEINT: c->kind = K_HUGE; break;
    case DUCKDB_TYPE_FLOAT: c->kind = K_FLOAT, c->stype = CTOOLS_DTA_FLOAT; break;
    case DUCKDB_TYPE_DOUBLE: case DUCKDB_TYPE_DECIMAL: c->kind = K_DOUBLE; break;
    case DUCKDB_TYPE_DATE: c->kind = K_DATE, c->stype = CTOOLS_DTA_LONG; break;
    case DUCKDB_TYPE_TIMESTAMP: case DUCKDB_TYPE_TIMESTAMP_TZ: case DUCKDB_TYPE_TIMESTAMP_S:
    case DUCKDB_TYPE_TIMESTAMP_MS: case DUCKDB_TYPE_TIMESTAMP_NS: case DUCKDB_TYPE_TIMESTAMP_TZ_NS:
        c->kind = K_TS; break;
    case DUCKDB_TYPE_TIME: case DUCKDB_TYPE_TIME_NS: c->kind = K_TIME; break;
    case DUCKDB_TYPE_VARCHAR: case DUCKDB_TYPE_ENUM: c->kind = K_STRING, c->stype = CTOOLS_DTA_STR, c->width = 1; break;
    case DUCKDB_TYPE_BLOB: c->kind = K_BLOB, c->stype = CTOOLS_DTA_STRL; break;
    default: c->kind = K_OTHER, c->stype = CTOOLS_DTA_STRL; break;
    }
}

typedef struct
{
    const csql_source *src;
    const csql_vlabel *vl;
    char name[CSQL_NAME_BYTES];
} kv_label;

static int kv_label_taken(const kv_label *labs, size_t n, const char *name)
{
    for (size_t i = 0; i < n; i++)
        if (!strcmp(labs[i].name, name)) return 1;
    return 0;
}

static int vl_same(const csql_vlabel *a, const csql_vlabel *b)
{
    if (a->n != b->n) return 0;
    for (size_t k = 0; k < a->n; k++)
        if (a->values[k] != b->values[k] || strcmp(a->texts[k], b->texts[k])) return 0;
    return 1;
}

/* the JSON text b as an SQL string literal */
static int kv_entry(csql_buf *kv, const char *key, const csql_buf *json, int first)
{
    int rc = csql_buf_str(kv, first ? "'" : ", '");
    rc = rc ? rc : csql_buf_str(kv, key);
    rc = rc ? rc : csql_buf_str(kv, "': ");
    return rc ? rc : csql_buf_literal(kv, json->p ? json->p : "");
}

int csql_parquet_kv(csql_ctx *ctx, duckdb_prepared_statement stmt, int labels, csql_buf *kv)
{
    if (!DK(prepared_statement_column_count) || !DK(prepared_statement_column_type) ||
        !DK(prepared_statement_column_name))
        return 0;
    /* parameters leave the columns unknown until bound: no description */
    if (DK(nparams) && DK(nparams)(stmt) > 0) return 0;
    size_t n = (size_t)DK(prepared_statement_column_count)(stmt);
    res_col *cols = calloc(n ? n : 1, sizeof(*cols));
    char (*taken)[CSQL_NAME_BYTES] = calloc(n ? n : 1, CSQL_NAME_BYTES);
    const csql_source **lsrc = calloc(n ? n : 1, sizeof(*lsrc));
    kv_label *labs = calloc(n ? n : 1, sizeof(*labs));
    size_t nlabs = 0;
    csql_buf schema = {0}, vallabs = {0}, chars = {0}, dlab = {0};
    int rc = !cols || !taken || !lsrc || !labs ? 920 : 0;

    for (size_t j = 0; !rc && j < n; j++) {
        res_col *c = &cols[j];
        const char *nm = DK(prepared_statement_column_name)(stmt, (idx_t)j);
        c->orig = strdup(nm ? nm : "");
        if (nm) DK(free)((void *)nm);
        if (!c->orig) {
            rc = 920;
            break;
        }
        kind_from_type(DK(prepared_statement_column_type)(stmt, (idx_t)j), c);
        c->renamed = csql_stata_name(c->orig, c->name, taken, j);
        memcpy(taken[j], c->name, CSQL_NAME_BYTES);
        inherit(ctx, c, labels, &lsrc[j]);
        /* value labels: one per source and name; a name another source's
         * different label has gets _1, _2, ... */
        if (c->vlabel[0] && lsrc[j]) {
            const csql_vlabel *vl = csql_source_label(lsrc[j], c->vlabel);
            size_t l = 0;
            for (; l < nlabs; l++)
                if (labs[l].src == lsrc[j] && labs[l].vl == vl) break;
            if (l == nlabs)
                for (l = 0; l < nlabs; l++)
                    if (!strcmp(labs[l].vl->name, vl->name) && vl_same(labs[l].vl, vl)) break;
            if (l < nlabs) {
                snprintf(c->vlabel, sizeof(c->vlabel), "%s", labs[l].name);
            } else {
                kv_label *L = &labs[nlabs++];
                L->src = lsrc[j], L->vl = vl;
                snprintf(L->name, sizeof(L->name), "%s", vl->name);
                for (int k = 1; kv_label_taken(labs, nlabs - 1, L->name); k++)
                    snprintf(L->name, sizeof(L->name), "%.24s_%d", vl->name, k);
                snprintf(c->vlabel, sizeof(c->vlabel), "%s", L->name);
            }
        }
    }

    /* parqit.schema */
    if (!rc) {
        rc = csql_buf_str(&schema, "{\"version\":1,\"vars\":[");
        for (size_t j = 0; !rc && j < n; j++) {
            const res_col *c = &cols[j];
            rc = csql_buf_str(&schema, j ? ",{\"name\":" : "{\"name\":");
            rc = rc ? rc : csql_json_put_string(&schema, c->name, strlen(c->name));
            rc = rc ? rc : csql_buf_str(&schema, ",\"src\":");
            rc = rc ? rc : csql_json_put_string(&schema, c->orig, strlen(c->orig));
            rc = rc ? rc : csql_buf_str(&schema, ",\"fmt\":");
            rc = rc ? rc : csql_json_put_string(&schema, c->format, strlen(c->format));
            rc = rc ? rc : csql_buf_str(&schema, ",\"varlab\":");
            rc = rc ? rc : csql_json_put_string(&schema, c->label, strlen(c->label));
            rc = rc ? rc : csql_buf_str(&schema, ",\"vallab\":");
            rc = rc ? rc : csql_json_put_string(&schema, c->vlabel, strlen(c->vlabel));
            rc = rc ? rc : csql_buf_str(&schema, "}");
        }
        rc = rc ? rc : csql_buf_str(&schema, "],\"sortedby\":[]}");
    }
    /* parqit.vallabs */
    if (!rc) {
        rc = csql_buf_str(&vallabs, "{");
        for (size_t l = 0; !rc && l < nlabs; l++) {
            const csql_vlabel *vl = labs[l].vl;
            rc = csql_buf_str(&vallabs, l ? "," : "");
            rc = rc ? rc : csql_json_put_string(&vallabs, labs[l].name, strlen(labs[l].name));
            rc = rc ? rc : csql_buf_str(&vallabs, ":{\"entries\":[");
            for (size_t k = 0; !rc && k < vl->n; k++) {
                char num[24];
                vlabel_value_text(num, sizeof(num), (long)vl->values[k]);
                rc = csql_buf_str(&vallabs, k ? ",[" : "[");
                rc = rc ? rc : csql_json_put_string(&vallabs, num, strlen(num));
                rc = rc ? rc : csql_buf_str(&vallabs, ",");
                rc = rc ? rc : csql_json_put_string(&vallabs, vl->texts[k], strlen(vl->texts[k]));
                rc = rc ? rc : csql_buf_str(&vallabs, "]");
            }
            rc = rc ? rc : csql_buf_str(&vallabs, "]}");
        }
        rc = rc ? rc : csql_buf_str(&vallabs, "}");
    }
    /* parqit.chars: the dataset's (with csql's provenance), then each
     * variable's, grouped by owner */
    if (!rc) {
        char_list chl = {0};
        char *qtext = query_char_text(ctx, &rc);
        char version[96];
        snprintf(version, sizeof(version), "DuckDB %s", csql_db.version);
        rc = rc ? rc : result_chars(ctx, cols, n, labels, &chl, qtext, version);
        rc = rc ? rc : csql_buf_str(&chars, "{");
        int first_owner = 1;
        for (size_t i = 0; !rc && i < chl.n; i++) {
            /* owners in first-seen order; each written once */
            size_t k = 0;
            while (k < i && strcmp(chl.v[k].owner, chl.v[i].owner)) k++;
            if (k < i) continue;
            rc = csql_buf_str(&chars, first_owner ? "" : ",");
            first_owner = 0;
            rc = rc ? rc : csql_json_put_string(&chars, chl.v[i].owner, strlen(chl.v[i].owner));
            rc = rc ? rc : csql_buf_str(&chars, ":{");
            int first_name = 1;
            for (size_t m = i; !rc && m < chl.n; m++) {
                if (strcmp(chl.v[m].owner, chl.v[i].owner)) continue;
                rc = csql_buf_str(&chars, first_name ? "" : ",");
                first_name = 0;
                rc = rc ? rc : csql_json_put_string(&chars, chl.v[m].name, strlen(chl.v[m].name));
                rc = rc ? rc : csql_buf_str(&chars, ":");
                rc = rc ? rc : csql_json_put_string(&chars, chl.v[m].text, strlen(chl.v[m].text));
            }
            rc = rc ? rc : csql_buf_str(&chars, "}");
        }
        rc = rc ? rc : csql_buf_str(&chars, "}");
        free(chl.v);
        free(qtext);
    }
    /* parqit.dtalabel */
    if (!rc) {
        const csql_source *first = labels ? first_source(ctx) : NULL;
        const char *d = first && first->datalabel ? first->datalabel : "";
        rc = csql_json_put_string(&dlab, d, strlen(d));
    }
    if (!rc) {
        rc = csql_buf_str(kv, "KV_METADATA {");
        rc = rc ? rc : kv_entry(kv, "parqit.schema", &schema, 1);
        rc = rc ? rc : kv_entry(kv, "parqit.vallabs", &vallabs, 0);
        rc = rc ? rc : kv_entry(kv, "parqit.chars", &chars, 0);
        rc = rc ? rc : kv_entry(kv, "parqit.dtalabel", &dlab, 0);
        rc = rc ? rc : csql_buf_str(kv, "}");
    }
    for (size_t j = 0; cols && j < n; j++) free(cols[j].orig);
    free(cols);
    free(taken);
    free(lsrc);
    free(labs);
    csql_buf_free(&schema);
    csql_buf_free(&vallabs);
    csql_buf_free(&chars);
    csql_buf_free(&dlab);
    return rc;
}
