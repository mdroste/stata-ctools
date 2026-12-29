/*
 * cimport_parse.c
 * CSV parsing functions for cimport
 */

#include <string.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <ctype.h>
#include <stdatomic.h>
#include "cimport_parse.h"
#include "../ctools_types.h"
#include "stplugin.h"

#include "../ctools_simd.h"

#include "cimport_locale.inc"

/* ============================================================================
 * Utility Functions
 * ============================================================================ */

bool cimport_is_whitespace(char c)
{
    return c == ' ' || c == '\t' || c == '\r';
}

/* ============================================================================
 * SIMD-Accelerated Scanning
 * ============================================================================ */

#if CTOOLS_HAS_AVX2
static const char *cimport_find_delim_or_newline_simd(const char *ptr, const char *end, char delim)
{
    const __m256i v_newline = _mm256_set1_epi8('\n');
    const __m256i v_delim = _mm256_set1_epi8(delim);
    const __m256i v_quote = _mm256_set1_epi8('"');

    /* AVX2: Process 32 bytes at a time */
    while (ptr + 32 <= end) {
        __m256i chunk = _mm256_loadu_si256((const __m256i *)ptr);
        __m256i cmp_nl = _mm256_cmpeq_epi8(chunk, v_newline);
        __m256i cmp_delim = _mm256_cmpeq_epi8(chunk, v_delim);
        __m256i cmp_quote = _mm256_cmpeq_epi8(chunk, v_quote);
        __m256i cmp = _mm256_or_si256(_mm256_or_si256(cmp_nl, cmp_delim), cmp_quote);
        int mask = _mm256_movemask_epi8(cmp);

        if (mask) {
            int pos = __builtin_ctz(mask);
            return ptr + pos;
        }
        ptr += 32;
    }

    /* SSE2: Handle 16-31 byte remainder */
    if (ptr + 16 <= end) {
        __m128i v_newline_128 = _mm_set1_epi8('\n');
        __m128i v_delim_128 = _mm_set1_epi8(delim);
        __m128i v_quote_128 = _mm_set1_epi8('"');

        __m128i chunk = _mm_loadu_si128((const __m128i *)ptr);
        __m128i cmp_nl = _mm_cmpeq_epi8(chunk, v_newline_128);
        __m128i cmp_delim = _mm_cmpeq_epi8(chunk, v_delim_128);
        __m128i cmp_quote = _mm_cmpeq_epi8(chunk, v_quote_128);
        __m128i cmp = _mm_or_si128(_mm_or_si128(cmp_nl, cmp_delim), cmp_quote);
        int mask = _mm_movemask_epi8(cmp);

        if (mask) {
            int pos = __builtin_ctz(mask);
            return ptr + pos;
        }
        ptr += 16;
    }

    /* Scalar tail for <16 bytes */
    while (ptr < end) {
        char c = *ptr;
        if (c == '\n' || c == delim || c == '"') return ptr;
        ptr++;
    }
    return end;
}

#elif CTOOLS_HAS_SSE2
static const char *cimport_find_delim_or_newline_simd(const char *ptr, const char *end, char delim)
{
    const __m128i v_newline = _mm_set1_epi8('\n');
    const __m128i v_delim = _mm_set1_epi8(delim);
    const __m128i v_quote = _mm_set1_epi8('"');

    while (ptr + 16 <= end) {
        __m128i chunk = _mm_loadu_si128((const __m128i *)ptr);
        __m128i cmp_nl = _mm_cmpeq_epi8(chunk, v_newline);
        __m128i cmp_delim = _mm_cmpeq_epi8(chunk, v_delim);
        __m128i cmp_quote = _mm_cmpeq_epi8(chunk, v_quote);
        __m128i cmp = _mm_or_si128(_mm_or_si128(cmp_nl, cmp_delim), cmp_quote);
        int mask = _mm_movemask_epi8(cmp);

        if (mask) {
            int pos = __builtin_ctz(mask);
            return ptr + pos;
        }
        ptr += 16;
    }

    while (ptr < end) {
        char c = *ptr;
        if (c == '\n' || c == delim || c == '"') return ptr;
        ptr++;
    }
    return end;
}

#elif CTOOLS_HAS_NEON
static const char *cimport_find_delim_or_newline_simd(const char *ptr, const char *end, char delim)
{
    const uint8x16_t v_newline = vdupq_n_u8('\n');
    const uint8x16_t v_delim = vdupq_n_u8(delim);
    const uint8x16_t v_quote = vdupq_n_u8('"');

    while (ptr + 16 <= end) {
        uint8x16_t chunk = vld1q_u8((const uint8_t *)ptr);
        uint8x16_t cmp_nl = vceqq_u8(chunk, v_newline);
        uint8x16_t cmp_delim = vceqq_u8(chunk, v_delim);
        uint8x16_t cmp_quote = vceqq_u8(chunk, v_quote);
        uint8x16_t cmp = vorrq_u8(vorrq_u8(cmp_nl, cmp_delim), cmp_quote);

        /* Use ctzll to find first matching byte position directly,
         * matching the technique used in find_next_row_loose NEON */
        uint64x2_t cmp64 = vreinterpretq_u64_u8(cmp);
        uint64_t lo = vgetq_lane_u64(cmp64, 0);
        uint64_t hi = vgetq_lane_u64(cmp64, 1);
        if (lo) {
            return ptr + (__builtin_ctzll(lo) >> 3);
        }
        if (hi) {
            return ptr + 8 + (__builtin_ctzll(hi) >> 3);
        }
        ptr += 16;
    }

    while (ptr < end) {
        char c = *ptr;
        if (c == '\n' || c == delim || c == '"') return ptr;
        ptr++;
    }
    return end;
}

#else
/* Scalar fallback */
static const char *cimport_find_delim_or_newline_simd(const char *ptr, const char *end, char delim)
{
    while (ptr < end) {
        char c = *ptr;
        if (c == '\n' || c == delim || c == '"') return ptr;
        ptr++;
    }
    return end;
}
#endif

/* The first quote or line end in [ptr, end), or end. */
static const char *cimport_find_quote_or_newline(const char *ptr, const char *end, char quote)
{
    if (quote == '"') return cimport_find_delim_or_newline_simd(ptr, end, '"');
    while (ptr < end && *ptr != quote && *ptr != '\n') ptr++;
    return ptr;
}

/* ============================================================================
 * Row Boundary Detection
 * ============================================================================ */

static const char *cimport_find_next_row_loose(const char *ptr, const char *end)
{
#if CTOOLS_HAS_AVX2
    {
        const __m256i v_newline = _mm256_set1_epi8('\n');
        while (ptr + 32 <= end) {
            __m256i chunk = _mm256_loadu_si256((const __m256i *)ptr);
            __m256i cmp = _mm256_cmpeq_epi8(chunk, v_newline);
            int mask = _mm256_movemask_epi8(cmp);
            if (mask) {
                return ptr + __builtin_ctz(mask) + 1;
            }
            ptr += 32;
        }
        /* SSE2 tail for 16-31 byte remainder */
        if (ptr + 16 <= end) {
            __m128i v_nl = _mm_set1_epi8('\n');
            __m128i chunk = _mm_loadu_si128((const __m128i *)ptr);
            __m128i cmp = _mm_cmpeq_epi8(chunk, v_nl);
            int mask = _mm_movemask_epi8(cmp);
            if (mask) {
                return ptr + __builtin_ctz(mask) + 1;
            }
            ptr += 16;
        }
    }
#elif CTOOLS_HAS_SSE2
    {
        const __m128i v_newline = _mm_set1_epi8('\n');
        while (ptr + 16 <= end) {
            __m128i chunk = _mm_loadu_si128((const __m128i *)ptr);
            __m128i cmp = _mm_cmpeq_epi8(chunk, v_newline);
            int mask = _mm_movemask_epi8(cmp);
            if (mask) {
                return ptr + __builtin_ctz(mask) + 1;
            }
            ptr += 16;
        }
    }
#elif CTOOLS_HAS_NEON
    {
        const uint8x16_t v_newline = vdupq_n_u8('\n');
        while (ptr + 16 <= end) {
            uint8x16_t chunk = vld1q_u8((const uint8_t *)ptr);
            uint8x16_t cmp = vceqq_u8(chunk, v_newline);
            uint64x2_t cmp64 = vreinterpretq_u64_u8(cmp);
            uint64_t lo = vgetq_lane_u64(cmp64, 0);
            uint64_t hi = vgetq_lane_u64(cmp64, 1);
            if (lo) {
                return ptr + (__builtin_ctzll(lo) >> 3) + 1;
            }
            if (hi) {
                return ptr + 8 + (__builtin_ctzll(hi) >> 3) + 1;
            }
            ptr += 16;
        }
    }
#endif
    /* Scalar tail */
    while (ptr < end) {
        if (*ptr == '\n') {
            return ptr + 1;
        }
        ptr++;
    }
    return end;
}

/*
 * Strict-mode row boundary: the first newline outside quotes. The quote state
 * toggles on every quote byte, exactly as cimport_parse_row_fast does (an
 * escaped "" inside a quoted field toggles twice), so in_quotes gives the state
 * at ptr. Only boundary searches, header detection and skipped rows use this,
 * so a memchr scan is fast enough; block-wise quote counting must not skip a
 * newline between a closing quote and a later opening quote.
 */
const char *cimport_find_next_row_strict_from(const char *ptr, const char *end,
                                              char quote, bool in_quotes)
{
    const char *nl = NULL;   /* next newline at or after ptr; end if none */
    while (ptr < end) {
        if (in_quotes) {
            const char *q = memchr(ptr, quote, (size_t)(end - ptr));
            if (!q) return end;
            ptr = q + 1;
            in_quotes = false;
            continue;
        }
        if (nl == NULL || nl < ptr) {
            nl = memchr(ptr, '\n', (size_t)(end - ptr));
            if (!nl) nl = end;
        }
        const char *q = memchr(ptr, quote, (size_t)(nl - ptr));
        if (q) {
            ptr = q + 1;
            in_quotes = true;
            continue;
        }
        return nl < end ? nl + 1 : end;
    }
    return end;
}

const char *cimport_find_next_row_strict(const char *ptr, const char *end, char quote)
{
    return cimport_find_next_row_strict_from(ptr, end, quote, false);
}

const char *cimport_find_next_row(const char *ptr, const char *end, char quote, CImportBindQuotesMode bindquotes)
{
    if (bindquotes == CIMPORT_BINDQUOTES_STRICT) {
        return cimport_find_next_row_strict(ptr, end, quote);
    } else {
        return cimport_find_next_row_loose(ptr, end);
    }
}

/* ============================================================================
 * Field Parsing
 * ============================================================================ */

#if CTOOLS_HAS_NEON
static inline uint8x16_t cimport_hits(const char *p, char delim)
{
    uint8x16_t x = vld1q_u8((const uint8_t *)p);
    uint8x16_t hit = vorrq_u8(vceqq_u8(x, vdupq_n_u8((uint8_t)delim)),
        vorrq_u8(vceqq_u8(x, vdupq_n_u8('\n')), vceqq_u8(x, vdupq_n_u8('"'))));
    /* Each lane contributes a distinct bit within its group of eight. */
    const uint8x16_t bits = {1,2,4,8,16,32,64,128,1,2,4,8,16,32,64,128};
    return vandq_u8(hit, bits);
}
#endif

/* Produce one bit per delimiter, quote or newline, earliest byte first.
 * Draining a 64-byte mask on arm64 cut field scanning from 5.0 to 2.2 ns
 * per field on the benchmarks/profiles.do panel at 200k rows. */
#if CTOOLS_HAS_AVX2 || CTOOLS_HAS_SSE2 || CTOOLS_HAS_NEON
#if CTOOLS_HAS_NEON
#define CIMPORT_SCAN_BYTES 64
#elif CTOOLS_HAS_AVX2
#define CIMPORT_SCAN_BYTES 32
#else
#define CIMPORT_SCAN_BYTES 16
#endif

static inline uint64_t cimport_structural_mask(const char *p, char delim)
{
#if CTOOLS_HAS_NEON
    uint8x16_t ab = vpaddq_u8(cimport_hits(p, delim), cimport_hits(p + 16, delim));
    uint8x16_t cd = vpaddq_u8(cimport_hits(p + 32, delim), cimport_hits(p + 48, delim));
    uint8x16_t pairs = vpaddq_u8(ab, cd);
    uint8x8_t mask = vpadd_u8(vget_low_u8(pairs), vget_high_u8(pairs));
    return vget_lane_u64(vreinterpret_u64_u8(mask), 0);
#elif CTOOLS_HAS_AVX2
    __m256i x = _mm256_loadu_si256((const __m256i *)p);
    return (uint32_t)_mm256_movemask_epi8(_mm256_or_si256(
        _mm256_cmpeq_epi8(x, _mm256_set1_epi8(delim)), _mm256_or_si256(
        _mm256_cmpeq_epi8(x, _mm256_set1_epi8('\n')),
        _mm256_cmpeq_epi8(x, _mm256_set1_epi8('"')))));
#else
    __m128i x = _mm_loadu_si128((const __m128i *)p);
    return (uint32_t)_mm_movemask_epi8(_mm_or_si128(
        _mm_cmpeq_epi8(x, _mm_set1_epi8(delim)), _mm_or_si128(
        _mm_cmpeq_epi8(x, _mm_set1_epi8('\n')),
        _mm_cmpeq_epi8(x, _mm_set1_epi8('"')))));
#endif
}
#endif

int cimport_parse_row_fast(const char *start, const char *end, char delim, char quote,
                           CImportFieldRef *fields, int max_fields, const char *file_base,
                           CImportBindQuotesMode bindquotes,
                           const char **next_row_out, bool *had_unmatched_quote)
{
#ifdef CIMPORT_SCAN_BYTES
    const char *scan = start;
    uint64_t mask = 0;
#endif
    int field_count = 0;
    const char *ptr = start;
    const char *field_start = start;
    bool in_quotes = false;
    bool current_field_has_quote = false;

    while (ptr < end && field_count < max_fields) {
        if (!in_quotes) {
            const char *found;
#ifdef CIMPORT_SCAN_BYTES
            /* A quote handler can jump past pending matches. */
            if (current_field_has_quote) {
                if (ptr >= scan) { mask = 0; scan = ptr; }
                else mask &= UINT64_MAX << (unsigned)(CIMPORT_SCAN_BYTES - (scan - ptr));
            }
            while (!mask && end - scan >= CIMPORT_SCAN_BYTES) {
                mask = cimport_structural_mask(scan, delim);
                scan += CIMPORT_SCAN_BYTES;
            }
            if (mask) {
                /* Drain a run of plain fields without re-entering the quote
                 * state machine. Leave quotes and record ends to it. */
                do {
                    found = scan - CIMPORT_SCAN_BYTES + __builtin_ctzll(mask);
                    if (*found == '"' || *found == '\n' || current_field_has_quote) break;
                    if ((size_t)(found - field_start) > CIMPORT_FIELD_MAX_LENGTH)
                        return CIMPORT_FIELD_TOO_LONG;
                    fields[field_count++] = (CImportFieldRef){(uint64_t)(field_start - file_base),
                                                              (uint32_t)(found - field_start)};
                    ptr = field_start = found + 1;
                    mask &= mask - 1;
                    if (field_count == max_fields) break;
                } while (mask);
                if (!mask || field_count == max_fields) continue;
                mask &= mask - 1;
            } else {
                found = cimport_find_delim_or_newline_simd(scan, end, delim);
                scan = found < end ? found + 1 : end;
            }
#else
            found = cimport_find_delim_or_newline_simd(ptr, end, delim);
#endif

            if (found < end) {
                char c = *found;

                if (c == '"' && bindquotes == CIMPORT_BINDQUOTES_NOBIND) {
                    current_field_has_quote = true;
                    ptr = found + 1;
                    continue;
                }
                if (c == '"') {
                    in_quotes = true;
                    current_field_has_quote = true;
                    ptr = found + 1;
                    continue;
                }

                if ((size_t)(found - field_start) > CIMPORT_FIELD_MAX_LENGTH)
                    return CIMPORT_FIELD_TOO_LONG;
                fields[field_count].offset = (uint64_t)(field_start - file_base);
                fields[field_count].length = (uint32_t)(found - field_start)
                    | (current_field_has_quote ? CIMPORT_FIELD_QUOTED_FLAG : 0);
                field_count++;
                current_field_has_quote = false;

                if (c == '\n') {
                    /* Row complete — newline found outside quotes */
                    if (next_row_out) *next_row_out = found + 1;
                    if (had_unmatched_quote) *had_unmatched_quote = false;
                    return field_count;
                }

                field_start = found + 1;
                ptr = field_start;
                continue;
            }
            ptr = end;
        } else {
            /* Inside quotes only a quote matters, and a line end unless
             * binding is strict: skip to the next one. */
            if (bindquotes == CIMPORT_BINDQUOTES_STRICT) {
                const char *q = memchr(ptr, quote, (size_t)(end - ptr));
                ptr = q ? q : end;
            } else {
                ptr = cimport_find_quote_or_newline(ptr, end, quote);
            }
            if (ptr >= end) continue;
            char c = *ptr;
            if (c == '\n' && bindquotes != CIMPORT_BINDQUOTES_STRICT) {
                /* LOOSE mode: newline always terminates row, even inside quotes.
                 * Record current field up to the newline. */
                if ((size_t)(ptr - field_start) > CIMPORT_FIELD_MAX_LENGTH)
                    return CIMPORT_FIELD_TOO_LONG;
                fields[field_count].offset = (uint64_t)(field_start - file_base);
                fields[field_count].length = (uint32_t)(ptr - field_start)
                    | (current_field_has_quote ? CIMPORT_FIELD_QUOTED_FLAG : 0);
                field_count++;
                if (next_row_out) *next_row_out = ptr + 1;
                if (had_unmatched_quote) *had_unmatched_quote = true;
                return field_count;
            }
            if (c == quote) {
                if (ptr + 1 < end && *(ptr + 1) == quote) {
                    ptr += 2;
                    continue;
                }
                in_quotes = false;
            }
            ptr++;
        }
    }

    /* Trailing field: reached end of buffer or max_fields. After a delimiter
     * (field_count > 0) the last field is present even when empty, as with a
     * line end and as natively: a last line "," has two fields, not one. */
    if ((field_start < end || field_count > 0) && field_count < max_fields) {
        const char *field_end = end;
        /* A strict quote still open at the end of the file keeps its line
         * ends, as native does. */
        while (!(in_quotes && bindquotes == CIMPORT_BINDQUOTES_STRICT) &&
               field_end > field_start && (field_end[-1] == '\r' || field_end[-1] == '\n')) {
            field_end--;
        }
        if (field_end > field_start || field_count > 0) {
            if ((size_t)(field_end - field_start) > CIMPORT_FIELD_MAX_LENGTH)
                return CIMPORT_FIELD_TOO_LONG;
            fields[field_count].offset = (uint64_t)(field_start - file_base);
            fields[field_count].length = (uint32_t)(field_end - field_start)
                | (current_field_has_quote ? CIMPORT_FIELD_QUOTED_FLAG : 0);
            field_count++;
        }
    }

    /* Set fused-mode outputs */
    if (next_row_out) {
        if (field_count >= max_fields && ptr < end) {
            /* Stopped due to max_fields (outside quotes): skip the rest of
             * the row. Strict mode keeps quoted newlines inside the row, as
             * the chunk-boundary search assumes. */
            if (bindquotes == CIMPORT_BINDQUOTES_STRICT) {
                *next_row_out = cimport_find_next_row_strict_from(ptr, end, quote, false);
            } else {
                while (ptr < end && *ptr != '\n') ptr++;
                *next_row_out = (ptr < end) ? ptr + 1 : end;
            }
        } else {
            *next_row_out = end;
        }
    }
    if (had_unmatched_quote) *had_unmatched_quote = in_quotes;

    return field_count;
}

/* Discover field boundaries while collecting the decimal significand. Only
 * successful complete rows are used; all other syntax keeps the general path. */
int cimport_parse_numeric_row(const char *start, const char *end, char delim,
    CImportFieldRef *fields, double *values, int capacity, const char *base,
    const char **next)
{
    if ((delim >= '0' && delim <= '9') || delim == '.' || delim == '-' ||
        delim == '+' || delim == 'e' || delim == 'E' || delim == '"' ||
        delim == '\r' || delim == '\n') return 0;
    const char *p = start;
    int count = 0;
    while (p < end && count < capacity) {
        const char *begin = p;
        bool negative = *p == '-';
        if (negative) p++;
        uint64_t mantissa = 0;
        int digits = 0, frac = -1, exponent = 0;
        bool scientific = false;
        for (; p < end; p++) {
            unsigned d = (unsigned)(unsigned char)*p - '0';
            if (d < 10) {
                if (digits == 19) return 0;
                mantissa = mantissa * 10 + d;
                digits++;
                if (frac >= 0) frac++;
            } else if (*p == '.' && frac < 0) {
                frac = 0;
                uint32_t group;
                while (end - p > 8 && cimport_digits8(cimport_load8(p + 1), &group)) {
                    if (digits > 11) return 0;
                    mantissa = mantissa * 100000000 + group;
                    digits += 8;
                    frac += 8;
                    p += 8;
                }
            } else if ((*p == 'e' || *p == 'E') && digits) {
                p++;
                bool down = p < end && *p == '-';
                if (p < end && (*p == '-' || *p == '+')) p++;
                int ndig = 0;
                while (p < end && (unsigned)(unsigned char)*p - '0' < 10) {
                    if (ndig++ == 4) return 0;
                    exponent = exponent * 10 + *p++ - '0';
                }
                if (!ndig) return 0;
                if (down) exponent = -exponent;
                scientific = true;
                break;
            } else break;
        }
        if (!digits || digits > 19) return 0;
        const char *before_cr = p;
        if (p < end && *p == '\r') p++;
        if (p < end && *p != delim && *p != '\n') return 0;
        /* EOF trims CR; a field ending at a delimiter/LF retains it. */
        size_t length = (size_t)((p == end ? before_cr : p) - begin);
        if (length > CIMPORT_FIELD_MAX_LENGTH) return 0;
        double value;
        if (!eisel_lemire_compute(mantissa, exponent - (frac > 0 ? frac : 0), negative, &value) ||
            (scientific && !(value > -1e300 && value < 1e300))) return 0;
        fields[count] = (CImportFieldRef){(uint64_t)(begin - base), (uint32_t)length};
        values[count++] = value;
        if (p == end || *p == '\n') { *next = p < end ? p + 1 : p; return count; }
        p++;
    }
    return 0; /* Empty final field or wider row: retain the original grammar. */
}

int cimport_extract_field_fast(const char *file_base, CImportFieldRef *field,
                                char *output, int max_len, char quote)
{
    const char *src = file_base + field->offset;
    int src_len = CIMPORT_FIELD_LENGTH(*field);
    int out_len = 0;
    bool strip_all = quote == '\1';
    /* output == NULL counts the decoded length (no buffer bound). */
    char discard;
    const bool count_only = output == NULL;
    if (count_only) { output = &discard; max_len = INT_MAX; }
#define CIMPORT_PUT(c) do { if (!count_only) output[out_len] = (c); out_len++; } while (0)
    if (strip_all) quote = '"';

    /* Only strip trailing CR/LF (not spaces/tabs - those are preserved like
     * Stata). A field still ending in LF is a strict quote open at the end of
     * the file (no other field keeps one): native keeps its line ends. */
    while (!(src_len > 0 && src[src_len-1] == '\n') &&
           src_len > 0 && (src[src_len-1] == '\r' || src[src_len-1] == '\n')) {
        src_len--;
    }
    if(strip_all || quote=='\2') {
        for(int i=0;i<src_len && out_len<max_len-1;i++) {
            if(strip_all && src[i]=='"')continue;
            if(src[i]=='\n' && i>0 && src[i-1]=='\r')continue; /* CRLF in quotes: CR */
            CIMPORT_PUT(src[i]);
            /* Without binding, native reads a run of quotes as one. */
            while(quote=='\2' && src[i]=='"' && i+1<src_len && src[i+1]=='"')i++;
        }
        if (!count_only) output[out_len]=0;
        return out_len;
    }

    /* Native reads the field with a quote state: a quote at the first byte
     * opens it and is dropped, and a field opened that way also drops a
     * quote in its last byte. Inside quotes "" is one quote and a lone quote
     * closes them; outside, a quote opens them. Other quotes are kept, so
     * ` "a""b"` reads ` "a"b"` and x""""y reads x"""y. A CRLF inside quotes
     * (bindquotes(strict)) keeps only the CR, as in native. */
    if (!quote) {
        for (int i = 0; i < src_len && out_len < max_len - 1; i++)
            if (!(src[i] == '\n' && i > 0 && src[i - 1] == '\r')) CIMPORT_PUT(src[i]);
        if (!count_only) output[out_len] = '\0';
        return out_len;
    }
    bool lead = src_len > 0 && src[0] == quote;
    bool in_quotes = lead;
    for (int i = lead ? 1 : 0; i < src_len && out_len < max_len - 1;) {
        /* Bytes other than a quote or a line end are copied a run at a time. */
        const char *hit = cimport_find_quote_or_newline(src + i, src + src_len, quote);
        int run = (int)(hit - (src + i));
        if (run > max_len - 1 - out_len) run = max_len - 1 - out_len;
        if (run) {
            if (!count_only) memcpy(output + out_len, src + i, (size_t)run);
            out_len += run;
            i += run;
            if (i == src_len || out_len == max_len - 1) break;
        }
        char c = src[i];
        if (c != quote) {
            if (!(c == '\n' && in_quotes && i > 0 && src[i - 1] == '\r')) CIMPORT_PUT(c);
            i++;
            continue;
        }
        if (in_quotes && i + 1 < src_len && src[i + 1] == quote) {
            CIMPORT_PUT(quote);
            i += 2;
            continue;
        }
        in_quotes = !in_quotes;
        if (!(lead && i == src_len - 1)) CIMPORT_PUT(quote);
        i++;
    }

    if (!count_only) output[out_len] = '\0';
    return out_len;
#undef CIMPORT_PUT
}

/* ============================================================================
 * Type Detection
 * ============================================================================ */

/* Native reads NaN and Infinity, with an optional sign and in this exact
 * case only, as missing values. */
static bool cimport_is_nan_or_infinity(const char *src, int len)
{
    if (len > 0 && (*src == '-' || *src == '+')) { src++; len--; }
    return (len == 3 && memcmp(src, "NaN", 3) == 0) || (len == 8 && memcmp(src, "Infinity", 8) == 0);
}

bool cimport_field_looks_numeric_sep(const char *src, int len, char dec_sep, char grp_sep)
{
    while (len > 0 && (*src == ' ' || *src == '\t')) { src++; len--; }
    if (len >= 2 && src[0] == '"' && src[len-1] == '"') { src++; len-=2; }
    return cimport_field_looks_unquoted_numeric_sep(src,len,dec_sep,grp_sep);
}

/* Native also trims the other control characters (0x01-0x1F: a DOS end-of-file
 * mark, a form feed) around a number. Tried only once a field has failed as it
 * stands, so ordinary fields pay nothing. False when there is none to trim or
 * nothing else in the field, which is then text. */
static inline bool cimport_trim_controls(const char **src, int *len)
{
    const char *s = *src;
    int n = *len;
    while (n > 0 && *s && (unsigned char)*s <= ' ') { s++; n--; }
    while (n > 0 && s[n-1] && (unsigned char)s[n-1] <= ' ') n--;
    if (n == 0 || n == *len) return false;
    *src = s;
    *len = n;
    return true;
}

static bool cimport_text_looks_numeric(const char *src, int len, char dec_sep, char grp_sep);

bool cimport_field_looks_unquoted_numeric_sep(const char *src, int len, char dec_sep, char grp_sep)
{
    return cimport_text_looks_numeric(src, len, dec_sep, grp_sep) ||
           (cimport_trim_controls(&src, &len) &&
            cimport_text_looks_numeric(src, len, dec_sep, grp_sep));
}

static bool cimport_text_looks_numeric(const char *src, int len, char dec_sep, char grp_sep)
{
    /* Line-ending bytes are not field content; an empty field is missing.
     * Native import reads a field of only spaces/tabs as text. */
    while (len > 0 && (src[len-1] == '\r' || src[len-1] == '\n')) len--;
    if (len == 0) return true;
    while (len > 0 && (*src == ' ' || *src == '\t')) { src++; len--; }
    if (len == 0) return false;

    /* Skip trailing whitespace */
    while (len > 0 && (src[len-1] == ' ' || src[len-1] == '\t' ||
                       src[len-1] == '\r' || src[len-1] == '\n')) { len--; }
    if (len == 0) return true;

    /* Stata extended missing values remain numeric; NA, nan and NAN are
     * strings, while NaN and Infinity (signed or not) are missing. */
    if (len == 1 && *src == '.') return true;
    if (len == 2 && src[0] == '.' && src[1] >= 'a' && src[1] <= 'z') return true;
    if (cimport_is_nan_or_infinity(src, len)) return true;

    if(cimport_locale_enabled) {
        double value;return cimport_locale_number(src,len,&value,SV_missval);
    }

    /* Scan the ENTIRE field to validate numeric format */
    const char *p = src;
    const char *end = src + len;
    bool has_decimal = false;
    bool has_digits = false;

    /* Optional leading sign */
    if (p < end && (*p == '-' || *p == '+')) p++;

    /* Must have at least one character left */
    if (p >= end) return false;

    /* Scan digits, optional decimal, and optional group separators */
    while (p < end) {
        char c = *p;
        if (c >= '0' && c <= '9') {
            has_digits = true;
            p++;
        } else if (c == dec_sep && !has_decimal) {
            has_decimal = true;
            p++;
        } else if (grp_sep != '\0' && c == grp_sep) {
            /* Group separator (e.g., thousand separator) - skip it */
            p++;
        } else if (c == 'e' || c == 'E' || c == 'd' || c == 'D') {
            /* Scientific notation (native also reads a d/D exponent) */
            if (!has_digits) return false;  /* Need digits before E */
            p++;
            if (p < end && (*p == '-' || *p == '+')) p++;
            if (p >= end || *p < '0' || *p > '9') return false;  /* Need exponent digits */
            while (p < end && *p >= '0' && *p <= '9') p++;
            break;  /* End of number */
        } else {
            /* Invalid character - not numeric */
            return false;
        }
    }

    /* Must have consumed all input and seen at least one digit */
    return (p == end) && has_digits;
}

bool cimport_parse_number(const char *src, int len, double *value, double missing,
                          char decimal, char group)
{
    while (len && (*src == ' ' || *src == '\t')) { src++; len--; }
    while (len && (src[len-1] == ' ' || src[len-1] == '\t' || src[len-1] == '\r' || src[len-1] == '\n')) len--;
    if (len >= 2 && src[0] == '"' && src[len-1] == '"') { src++; len -= 2; }
    return cimport_parse_unquoted_number(src,len,value,missing,decimal,group);
}

_Thread_local bool cimport_parse_out_of_memory = false;

static bool cimport_parse_text_number(const char *src, int len, double *value, double missing,
                                      char decimal, char group);

bool cimport_parse_unquoted_number(const char *src, int len, double *value, double missing,
                                   char decimal, char group)
{
    if (cimport_parse_text_number(src, len, value, missing, decimal, group)) return true;
    if (cimport_parse_out_of_memory || !cimport_trim_controls(&src, &len)) return false;
    /* A padded .a is system missing, as below */
    if (len == 2 && src[0] == '.' && src[1] >= 'a' && src[1] <= 'z') { *value = missing; return true; }
    return cimport_parse_text_number(src, len, value, missing, decimal, group);
}

static bool cimport_parse_text_number(const char *src, int len, double *value, double missing,
                                      char decimal, char group)
{
    while (len && (src[len-1] == '\r' || src[len-1] == '\n')) len--;
    int unpadded = len;
    while (len && (*src == ' ' || *src == '\t')) { src++; len--; }
    while (len && (src[len-1] == ' ' || src[len-1] == '\t')) len--;
    if (!len || (len == 1 && src[0] == '.')) { *value = missing; return true; }
    /* Native keeps .a-.z only when unpadded; " .a" is system missing. */
    if (len == 2 && src[0] == '.' && src[1] >= 'a' && src[1] <= 'z' && len != unpadded) {
        *value = missing;
        return true;
    }
    if (len == 2 && src[0] == '.' && src[1] >= 'a' && src[1] <= 'z') {
        uint64_t bits;
        memcpy(&bits, &missing, sizeof(bits));
        bits += (uint64_t)(src[1] - 'a' + 1) << 40;
        memcpy(value, &bits, sizeof(bits));
        return true;
    }
    if (cimport_is_nan_or_infinity(src, len)) { *value = missing; return true; }
    if(cimport_locale_enabled)return cimport_locale_number(src,len,value,missing);
    /* A d/D exponent reads as e (the numeric test admits it only there). */
    const char *dexp = NULL;
    for (int i = 0; i < len; i++) {
        if (src[i] == 'd' || src[i] == 'D') { dexp = src + i; break; }
    }
    if (dexp) {
        char small[128];
        char *text = len < (int)sizeof(small) ? small : malloc((size_t)len);
        if (!text) { cimport_parse_out_of_memory = true; return false; }
        memcpy(text, src, (size_t)len);
        text[dexp - src] = 'e';
        bool ok = ctools_parse_double_with_separators(text, len, value, missing, decimal, group);
        if (text != small) free(text);
        return ok;
    }
    return ctools_parse_double_with_separators(src, len, value, missing, decimal, group);
}

bool cimport_analyze_numeric_with_sep(const char *file_base, CImportFieldRef *field, char quote,
                                       char dec_sep, char grp_sep,
                                       double *out_value, bool *out_is_integer)
{
    const char *src = file_base + field->offset;
    int len = CIMPORT_FIELD_LENGTH(*field);

    while (len > 0 && (*src == ' ' || *src == '\t' || *src == quote)) { src++; len--; }
    while (len > 0 && (src[len-1] == ' ' || src[len-1] == '\t' || src[len-1] == quote ||
                       src[len-1] == '\r' || src[len-1] == '\n')) { len--; }

    if (len == 0) return false;

    /* Single decimal separator = missing */
    if (len == 1 && *src == dec_sep) return false;
    if (len == 2 && (src[0] == 'N' || src[0] == 'n') && (src[1] == 'A' || src[1] == 'a')) return false;
    if (len == 3 && (src[0] == 'N' || src[0] == 'n') && (src[1] == 'a' || src[1] == 'A') &&
        (src[2] == 'N' || src[2] == 'n')) return false;

    double val;
    if (!cimport_parse_number(src, len, &val, SV_missval, dec_sep, grp_sep)) return false;

    if (!isfinite(val) || val >= SV_missval) return false;
    *out_value = val;
    *out_is_integer = cimport_integral(val);

    return true;
}

bool cimport_locale_active(void)
{
    return cimport_locale_enabled;
}
