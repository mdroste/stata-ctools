/*
 * cimport_encoding.c
 * Character encoding detection and conversion for cimport
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <errno.h>
#include <math.h>
#ifdef _WIN32
#include "../io/cio_iconv_win.h"
#else
#include <iconv.h>
#endif
#include "cimport_encoding.h"
#include "cimport_charset.inc"
#include "cimport_java_charsets.inc"

/* The cimport_java_charsets entry for a charset name or alias, which Java
   matches ignoring case; -1 when Java has no charset of that name. */
static long cimport_java_lookup(const char *name)
{
    char key[96];
    size_t n = strlen(name);
    if (!n || n >= sizeof(key)) return -1;
    for (size_t i = 0; i <= n; i++) key[i] = (char)tolower((unsigned char)name[i]);
    size_t lo = 0, hi = sizeof(cimport_java_charsets) / sizeof(*cimport_java_charsets);
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        int c = strcmp(key, cimport_java_charsets[mid].alias);
        if (!c) return (long)mid;
        if (c < 0) hi = mid;
        else lo = mid + 1;
    }
    return -1;
}

const char *cimport_java_charset(const char *name)
{
    long k = cimport_java_lookup(name);
    return k < 0 ? NULL : cimport_java_charsets[k].java;
}

/* A Java charset that the table leaves out because no converter decodes
   it identically; import goes to native import delimited instead. */
bool cimport_charset_native_only(const char *name)
{
    static const char iscii[] = "x-iscii91";
    size_t n = strlen(name);
    if (n != sizeof(iscii) - 1) return false;
    for (size_t i = 0; i < n; i++)
        if ((char)tolower((unsigned char)name[i]) != iscii[i]) return false;
    return true;
}

const char *cimport_charset_converter(const char *name)
{
    long k = cimport_java_lookup(name);
    return k < 0 ? name : cimport_java_charsets[k].converter;
}

/* Length of the well-formed UTF-8 sequence (RFC 3629: no overlong forms,
   surrogates or code points above U+10FFFF) at s[0..n), 0 if none. */
static size_t cimport_utf8_sequence(const unsigned char *s, size_t n)
{
    unsigned char c = s[0], lo = 0x80, hi = 0xbf;
    size_t need;
    if (c < 0x80) return 1;
    if (c >= 0xc2 && c <= 0xdf) need = 1;
    else if (c >= 0xe0 && c <= 0xef) {
        need = 2;
        if (c == 0xe0) lo = 0xa0;
        else if (c == 0xed) hi = 0x9f;
    } else if (c >= 0xf0 && c <= 0xf4) {
        need = 3;
        if (c == 0xf0) lo = 0x90;
        else if (c == 0xf4) hi = 0x8f;
    } else return 0;
    if (n <= need || s[1] < lo || s[1] > hi) return 0;
    for (size_t k = 2; k <= need; k++)
        if ((s[k] & 0xc0) != 0x80) return 0;
    return need + 1;
}

/* UTF-8 with malformed bytes: as Java's decoder in native import delimited,
   each malformed byte is dropped and well-formed text is kept; a leading
   BOM is dropped too. */
static int cimport_utf8_drop_malformed(const char *data, size_t size, char **out_data,
                                       size_t *out_size)
{
    const unsigned char *s = (const unsigned char *)data;
    char *out = malloc(size + 1);
    if (!out) return 920;
    size_t used = 0, i = size >= 3 && !memcmp(data, "\xef\xbb\xbf", 3) ? 3 : 0;
    while (i < size) {
        size_t n = cimport_utf8_sequence(s + i, size - i);
        if (!n) { i++; continue; }
        memcpy(out + used, s + i, n);
        used += n;
        i += n;
    }
    out[used] = 0;
    *out_data = out;
    *out_size = used;
    return 0;
}

/* A single-byte Java charset is decoded from Java's own table, the same on
   every platform: each byte is one character, and a byte Java does not map
   is dropped, as native import delimited drops undecodable input. */
static int cimport_decode_java_sbcs(const uint16_t *table, const char *data, size_t size,
                                    char **out_data, size_t *out_size)
{
    if (size > (SIZE_MAX - 1) / 3) return 920;
    char *out = malloc(size * 3 + 1);
    if (!out) return 920;
    size_t used = 0;
    for (size_t i = 0; i < size; i++) {
        unsigned u = table[(unsigned char)data[i]];
        if (u == 0xFFFD) continue;
        if (u < 0x80) out[used++] = (char)u;
        else if (u < 0x800) {
            out[used++] = (char)(0xC0 | (u >> 6));
            out[used++] = (char)(0x80 | (u & 0x3F));
        } else {
            out[used++] = (char)(0xE0 | (u >> 12));
            out[used++] = (char)(0x80 | ((u >> 6) & 0x3F));
            out[used++] = (char)(0x80 | (u & 0x3F));
        }
    }
    out[used] = 0;
    *out_data = out;
    *out_size = used;
    return 0;
}

/* ============================================================================
 * Windows-1252 to Unicode mapping for bytes 0x80-0x9F
 * (these differ from ISO-8859-1)
 * ============================================================================ */

static const uint32_t cp1252_special[32] = {
    0x20AC, /* 0x80: Euro sign */
    0x0081, /* 0x81: undefined, use as-is */
    0x201A, /* 0x82: Single low-9 quotation mark */
    0x0192, /* 0x83: Latin small letter f with hook */
    0x201E, /* 0x84: Double low-9 quotation mark */
    0x2026, /* 0x85: Horizontal ellipsis */
    0x2020, /* 0x86: Dagger */
    0x2021, /* 0x87: Double dagger */
    0x02C6, /* 0x88: Modifier letter circumflex accent */
    0x2030, /* 0x89: Per mille sign */
    0x0160, /* 0x8A: Latin capital letter S with caron */
    0x2039, /* 0x8B: Single left-pointing angle quotation */
    0x0152, /* 0x8C: Latin capital ligature OE */
    0x008D, /* 0x8D: undefined */
    0x017D, /* 0x8E: Latin capital letter Z with caron */
    0x008F, /* 0x8F: undefined */
    0x0090, /* 0x90: undefined */
    0x2018, /* 0x91: Left single quotation mark */
    0x2019, /* 0x92: Right single quotation mark */
    0x201C, /* 0x93: Left double quotation mark */
    0x201D, /* 0x94: Right double quotation mark */
    0x2022, /* 0x95: Bullet */
    0x2013, /* 0x96: En dash */
    0x2014, /* 0x97: Em dash */
    0x02DC, /* 0x98: Small tilde */
    0x2122, /* 0x99: Trade mark sign */
    0x0161, /* 0x9A: Latin small letter s with caron */
    0x203A, /* 0x9B: Single right-pointing angle quotation */
    0x0153, /* 0x9C: Latin small ligature oe */
    0x009D, /* 0x9D: undefined */
    0x017E, /* 0x9E: Latin small letter z with caron */
    0x0178, /* 0x9F: Latin capital letter Y with diaeresis */
};

/* ISO-8859-15 (Latin-9) differences from ISO-8859-1 */
static const uint32_t latin9_special[8][2] = {
    {0xA4, 0x20AC}, /* Euro sign (replaces currency sign) */
    {0xA6, 0x0160}, /* S with caron */
    {0xA8, 0x0161}, /* s with caron */
    {0xB4, 0x017D}, /* Z with caron */
    {0xB8, 0x017E}, /* z with caron */
    {0xBC, 0x0152}, /* OE ligature */
    {0xBD, 0x0153}, /* oe ligature */
    {0xBE, 0x0178}, /* Y with diaeresis */
};

/* ============================================================================
 * Helper: Encode Unicode codepoint as UTF-8
 * ============================================================================ */

static int codepoint_to_utf8(uint32_t cp, char *out)
{
    if (cp < 0x80) {
        out[0] = (char)cp;
        return 1;
    } else if (cp < 0x800) {
        out[0] = (char)(0xC0 | (cp >> 6));
        out[1] = (char)(0x80 | (cp & 0x3F));
        return 2;
    } else if (cp < 0x10000) {
        out[0] = (char)(0xE0 | (cp >> 12));
        out[1] = (char)(0x80 | ((cp >> 6) & 0x3F));
        out[2] = (char)(0x80 | (cp & 0x3F));
        return 3;
    } else if (cp < 0x110000) {
        out[0] = (char)(0xF0 | (cp >> 18));
        out[1] = (char)(0x80 | ((cp >> 12) & 0x3F));
        out[2] = (char)(0x80 | ((cp >> 6) & 0x3F));
        out[3] = (char)(0x80 | (cp & 0x3F));
        return 4;
    }
    /* Invalid codepoint, use replacement character */
    out[0] = (char)0xEF;
    out[1] = (char)0xBF;
    out[2] = (char)0xBD;
    return 3;
}

/* ============================================================================
 * Encoding Detection
 * ============================================================================ */

CImportEncodingDetection cimport_detect_encoding(const char *data, size_t size)
{
    CImportEncodingDetection result = {CIMPORT_ENC_UTF8, 0, 0.5f};

    if (size < 2) {
        result.encoding = CIMPORT_ENC_ASCII;
        result.confidence = 0.3f;
        return result;
    }

    const unsigned char *bytes = (const unsigned char *)data;

    /* Check for BOM (Byte Order Mark) */
    if (size >= 3 && bytes[0] == 0xEF && bytes[1] == 0xBB && bytes[2] == 0xBF) {
        result.encoding = CIMPORT_ENC_UTF8_BOM;
        result.bom_length = 3;
        result.confidence = 1.0f;
        return result;
    }

    if (size >= 4 && ((bytes[0] == 0xFF && bytes[1] == 0xFE && bytes[2] == 0 && bytes[3] == 0) ||
                      (bytes[0] == 0 && bytes[1] == 0 && bytes[2] == 0xFE && bytes[3] == 0xFF))) {
        result.encoding = bytes[0] == 0xFF ? CIMPORT_ENC_UTF32LE : CIMPORT_ENC_UTF32BE;
        result.bom_length = 4;
        result.confidence = 1.0f;
        return result;
    }
    if (size >= 2 && bytes[0] == 0xFF && bytes[1] == 0xFE) {
        result.encoding = CIMPORT_ENC_UTF16LE;
        result.bom_length = 2;
        result.confidence = 1.0f;
        return result;
    }

    if (size >= 2 && bytes[0] == 0xFE && bytes[1] == 0xFF) {
        result.encoding = CIMPORT_ENC_UTF16BE;
        result.bom_length = 2;
        result.confidence = 1.0f;
        return result;
    }

    /* No BOM - use heuristics */

    /* Check for null bytes (indicates UTF-16 without BOM) */
    size_t null_count = 0;
    size_t null_even = 0;
    size_t null_odd = 0;
    size_t check_size = size > 4096 ? 4096 : size;

    for (size_t i = 0; i < check_size; i++) {
        if (bytes[i] == 0x00) {
            null_count++;
            if (i % 2 == 0) null_even++;
            else null_odd++;
        }
    }

    /* If many nulls in alternating positions, likely UTF-16 */
    if (null_count > check_size / 8) {
        if (null_odd > null_even * 2) {
            result.encoding = CIMPORT_ENC_UTF16LE;
            result.confidence = 0.7f;
            return result;
        } else if (null_even > null_odd * 2) {
            result.encoding = CIMPORT_ENC_UTF16BE;
            result.confidence = 0.7f;
            return result;
        }
    }

    /* Check UTF-8 validity and high-byte patterns */
    int utf8_valid = 1;
    int high_bytes = 0;
    int utf8_multibyte_sequences = 0;

    for (size_t i = 0; i < check_size && utf8_valid; i++) {
        unsigned char c = bytes[i];

        if (c >= 0x80) {
            high_bytes++;

            /* Validate UTF-8 sequence */
            if ((c & 0xE0) == 0xC0) {
                /* 2-byte sequence */
                if (i + 1 < check_size && (bytes[i+1] & 0xC0) == 0x80) {
                    utf8_multibyte_sequences++;
                    i++;
                } else {
                    utf8_valid = 0;
                }
            } else if ((c & 0xF0) == 0xE0) {
                /* 3-byte sequence */
                if (i + 2 < check_size &&
                    (bytes[i+1] & 0xC0) == 0x80 &&
                    (bytes[i+2] & 0xC0) == 0x80) {
                    utf8_multibyte_sequences++;
                    i += 2;
                } else {
                    utf8_valid = 0;
                }
            } else if ((c & 0xF8) == 0xF0) {
                /* 4-byte sequence */
                if (i + 3 < check_size &&
                    (bytes[i+1] & 0xC0) == 0x80 &&
                    (bytes[i+2] & 0xC0) == 0x80 &&
                    (bytes[i+3] & 0xC0) == 0x80) {
                    utf8_multibyte_sequences++;
                    i += 3;
                } else {
                    utf8_valid = 0;
                }
            } else if ((c & 0xC0) == 0x80) {
                /* Unexpected continuation byte */
                utf8_valid = 0;
            } else {
                /* Invalid UTF-8 lead byte (0xFE, 0xFF) */
                utf8_valid = 0;
            }
        }
    }

    /* Determine encoding based on analysis */
    if (high_bytes == 0) {
        result.encoding = CIMPORT_ENC_ASCII;
        result.confidence = 0.95f;
        return result;
    }

    if (utf8_valid && utf8_multibyte_sequences > 0) {
        result.encoding = CIMPORT_ENC_UTF8;
        result.confidence = 0.9f;
        return result;
    }

    if (!utf8_valid) {
        /* Not valid UTF-8 - default to UTF-8 anyway (matching Stata behavior).
         * Invalid sequences will be stripped during parsing. */
        result.encoding = CIMPORT_ENC_UTF8;
        result.confidence = 0.5f;
        return result;
    }

    /* Default to UTF-8 */
    result.encoding = CIMPORT_ENC_UTF8;
    result.confidence = 0.6f;
    return result;
}

/* ============================================================================
 * Encoding Name Parsing
 * ============================================================================ */

CImportEncoding cimport_parse_encoding_name(const char *name)
{
    if (!name || !*name) return CIMPORT_ENC_UNKNOWN;

    /* Normalize: lowercase, remove hyphens/underscores */
    char normalized[64];
    int j = 0;
    for (int i = 0; name[i] && j < 63; i++) {
        char c = name[i];
        if (c != '-' && c != '_' && c != ' ') {
            normalized[j++] = (c >= 'A' && c <= 'Z') ? c + 32 : c;
        }
    }
    normalized[j] = '\0';

    /* Match against known encodings */
    if (strcmp(normalized, "utf8") == 0 ||
        strcmp(normalized, "utf8bom") == 0) {
        return CIMPORT_ENC_UTF8;
    }

    if (strcmp(normalized, "utf16le") == 0 ||
        strcmp(normalized, "utf16") == 0 ||
        strcmp(normalized, "unicode") == 0) {
        return CIMPORT_ENC_UTF16LE;
    }

    if (strcmp(normalized, "utf16be") == 0) {
        return CIMPORT_ENC_UTF16BE;
    }
    if (!strcmp(normalized, "utf32le")) return CIMPORT_ENC_UTF32LE;
    if (!strcmp(normalized, "utf32be") || !strcmp(normalized, "utf32"))
        return CIMPORT_ENC_UTF32BE;

    if (strcmp(normalized, "iso88591") == 0 ||
        strcmp(normalized, "latin1") == 0 ||
        strcmp(normalized, "l1") == 0) {
        return CIMPORT_ENC_ISO_8859_1;
    }

    if (strcmp(normalized, "iso885915") == 0 ||
        strcmp(normalized, "latin9") == 0 ||
        strcmp(normalized, "l9") == 0) {
        return CIMPORT_ENC_ISO_8859_15;
    }

    if (strcmp(normalized, "windows1252") == 0 ||
        strcmp(normalized, "cp1252") == 0 ||
        strcmp(normalized, "win1252") == 0) {
        return CIMPORT_ENC_WINDOWS_1252;
    }

    if (strcmp(normalized, "ascii") == 0 ||
        strcmp(normalized, "usascii") == 0) {
        return CIMPORT_ENC_ASCII;
    }

    if (strcmp(normalized, "macroman") == 0 ||
        strcmp(normalized, "macintosh") == 0 ||
        strcmp(normalized, "xmacroman") == 0) {
        return CIMPORT_ENC_MACROMAN;
    }

    return CIMPORT_ENC_UNKNOWN;
}

const char *cimport_encoding_name(CImportEncoding enc)
{
    switch (enc) {
        case CIMPORT_ENC_UTF8:       return "UTF-8";
        case CIMPORT_ENC_UTF8_BOM:   return "UTF-8 (BOM)";
        case CIMPORT_ENC_UTF16LE:    return "UTF-16LE";
        case CIMPORT_ENC_UTF16BE:    return "UTF-16BE";
        case CIMPORT_ENC_ISO_8859_1: return "ISO-8859-1";
        case CIMPORT_ENC_ISO_8859_15: return "ISO-8859-15";
        case CIMPORT_ENC_WINDOWS_1252: return "Windows-1252";
        case CIMPORT_ENC_ASCII:      return "ASCII";
        case CIMPORT_ENC_MACROMAN:   return "MacRoman";
        case CIMPORT_ENC_UTF32LE:    return "UTF-32LE";
        case CIMPORT_ENC_UTF32BE:    return "UTF-32BE";
        default:                     return "Unknown";
    }
}

/* ============================================================================
 * Single-byte to UTF-8 Converters
 * ============================================================================ */

static int cimport_latin1_to_utf8(unsigned char byte, char *out)
{
    if (byte < 0x80) {
        out[0] = (char)byte;
        return 1;
    }
    /* ISO-8859-1 bytes 0x80-0xFF map directly to Unicode codepoints 0x80-0xFF */
    out[0] = (char)(0xC0 | (byte >> 6));
    out[1] = (char)(0x80 | (byte & 0x3F));
    return 2;
}

static int cimport_cp1252_to_utf8(unsigned char byte, char *out)
{
    if (byte < 0x80) {
        out[0] = (char)byte;
        return 1;
    }

    uint32_t codepoint;
    if (byte >= 0x80 && byte <= 0x9F) {
        /* Special Windows-1252 characters */
        codepoint = cp1252_special[byte - 0x80];
    } else {
        /* Same as ISO-8859-1 for 0xA0-0xFF */
        codepoint = byte;
    }

    return codepoint_to_utf8(codepoint, out);
}

static int cimport_latin9_to_utf8(unsigned char byte, char *out)
{
    if (byte < 0x80) {
        out[0] = (char)byte;
        return 1;
    }

    /* Check for Latin-9 specific characters */
    for (int i = 0; i < 8; i++) {
        if (byte == latin9_special[i][0]) {
            return codepoint_to_utf8(latin9_special[i][1], out);
        }
    }

    /* Same as ISO-8859-1 for other characters */
    return cimport_latin1_to_utf8(byte, out);
}

/* Mac Roman to Unicode mapping (selected characters that differ from Latin-1) */
static const uint32_t macroman_to_unicode[128] = {
    0x00C4, 0x00C5, 0x00C7, 0x00C9, 0x00D1, 0x00D6, 0x00DC, 0x00E1,
    0x00E0, 0x00E2, 0x00E4, 0x00E3, 0x00E5, 0x00E7, 0x00E9, 0x00E8,
    0x00EA, 0x00EB, 0x00ED, 0x00EC, 0x00EE, 0x00EF, 0x00F1, 0x00F3,
    0x00F2, 0x00F4, 0x00F6, 0x00F5, 0x00FA, 0x00F9, 0x00FB, 0x00FC,
    0x2020, 0x00B0, 0x00A2, 0x00A3, 0x00A7, 0x2022, 0x00B6, 0x00DF,
    0x00AE, 0x00A9, 0x2122, 0x00B4, 0x00A8, 0x2260, 0x00C6, 0x00D8,
    0x221E, 0x00B1, 0x2264, 0x2265, 0x00A5, 0x00B5, 0x2202, 0x2211,
    0x220F, 0x03C0, 0x222B, 0x00AA, 0x00BA, 0x03A9, 0x00E6, 0x00F8,
    0x00BF, 0x00A1, 0x00AC, 0x221A, 0x0192, 0x2248, 0x2206, 0x00AB,
    0x00BB, 0x2026, 0x00A0, 0x00C0, 0x00C3, 0x00D5, 0x0152, 0x0153,
    0x2013, 0x2014, 0x201C, 0x201D, 0x2018, 0x2019, 0x00F7, 0x25CA,
    0x00FF, 0x0178, 0x2044, 0x20AC, 0x2039, 0x203A, 0xFB01, 0xFB02,
    0x2021, 0x00B7, 0x201A, 0x201E, 0x2030, 0x00C2, 0x00CA, 0x00C1,
    0x00CB, 0x00C8, 0x00CD, 0x00CE, 0x00CF, 0x00CC, 0x00D3, 0x00D4,
    0xF8FF, 0x00D2, 0x00DA, 0x00DB, 0x00D9, 0x0131, 0x02C6, 0x02DC,
    0x00AF, 0x02D8, 0x02D9, 0x02DA, 0x00B8, 0x02DD, 0x02DB, 0x02C7,
};

static int cimport_macroman_to_utf8(unsigned char byte, char *out)
{
    if (byte < 0x80) {
        out[0] = (char)byte;
        return 1;
    }
    return codepoint_to_utf8(macroman_to_unicode[byte - 0x80], out);
}

/* ============================================================================
 * UTF-16 to UTF-8 Conversion
 * ============================================================================ */

static int cimport_utf16_to_utf8(const char *data, size_t size, bool is_little_endian,
                                 char **out_data, size_t *out_size)
{
    const unsigned char *bytes = (const unsigned char *)data;

    /* Allocate output buffer (worst case: each UTF-16 unit -> 3 UTF-8 bytes) */
    /* Overflow check: (size/2) * 3 + 1 */
    size_t units = size / 2;
    if (units > (SIZE_MAX - 1) / 3) {
        return -1;  /* Overflow */
    }
    size_t max_out = units * 3 + 1;
    char *output = malloc(max_out);
    if (!output) return -1;

    size_t out_pos = 0;
    size_t i = 0;

    while (i + 1 < size) {
        uint32_t unit;
        if (is_little_endian) {
            unit = bytes[i] | ((uint32_t)bytes[i+1] << 8);
        } else {
            unit = ((uint32_t)bytes[i] << 8) | bytes[i+1];
        }
        i += 2;

        uint32_t codepoint;

        /* Check for surrogate pair */
        if (unit >= 0xD800 && unit <= 0xDBFF) {
            /* High surrogate - need low surrogate */
            if (i + 1 < size) {
                uint32_t low;
                if (is_little_endian) {
                    low = bytes[i] | ((uint32_t)bytes[i+1] << 8);
                } else {
                    low = ((uint32_t)bytes[i] << 8) | bytes[i+1];
                }

                if (low >= 0xDC00 && low <= 0xDFFF) {
                    /* Valid surrogate pair */
                    codepoint = 0x10000 + ((unit - 0xD800) << 10) + (low - 0xDC00);
                    i += 2;
                } else {
                    /* Invalid - use replacement character */
                    codepoint = 0xFFFD;
                }
            } else {
                codepoint = 0xFFFD;
            }
        } else if (unit >= 0xDC00 && unit <= 0xDFFF) {
            /* Unexpected low surrogate */
            codepoint = 0xFFFD;
        } else {
            codepoint = unit;
        }

        /* Encode to UTF-8 */
        out_pos += codepoint_to_utf8(codepoint, output + out_pos);
    }

    output[out_pos] = '\0';
    *out_data = output;
    *out_size = out_pos;
    return 0;
}

/* ============================================================================
 * Main Conversion Function
 * ============================================================================ */

int cimport_convert_to_utf8(const char *data, size_t size, CImportEncoding encoding,
                            int bom_skip, char **out_data, size_t *out_size)
{
    /* Skip BOM if present */
    if (bom_skip < 0 || (size_t)bom_skip > size) return -1;
    data += bom_skip;
    size -= bom_skip;

    if (encoding == CIMPORT_ENC_UTF32LE || encoding == CIMPORT_ENC_UTF32BE) {
        size_t units = size / 4;
        if (units > (SIZE_MAX-1)/4) return -1;
        char *out = malloc(units*4+1);
        if (!out) return -1;
        size_t used = 0;
        for (size_t i=0;i<units;i++) {
            const unsigned char *b=(const unsigned char*)data+4*i;
            uint32_t cp=encoding==CIMPORT_ENC_UTF32LE
                ? (uint32_t)b[0]|((uint32_t)b[1]<<8)|((uint32_t)b[2]<<16)|((uint32_t)b[3]<<24)
                : (uint32_t)b[3]|((uint32_t)b[2]<<8)|((uint32_t)b[1]<<16)|((uint32_t)b[0]<<24);
            /* Stata's UTF-32 reader discards an out-of-range word and
             * writes '?' for a surrogate. Never consume the next word,
             * which may be the field separator. Keep real U+FFFD intact. */
            if (cp > 0x10ffff) continue;
            if (cp >= 0xd800 && cp <= 0xdfff) cp = '?';
            used+=(size_t)codepoint_to_utf8(cp,out+used);
        }
        out[used]=0;*out_data=out;*out_size=used;return 0;
    }

    /* Handle UTF-16 separately */
    if (encoding == CIMPORT_ENC_UTF16LE) {
        return cimport_utf16_to_utf8(data, size, true, out_data, out_size);
    }
    if (encoding == CIMPORT_ENC_UTF16BE) {
        return cimport_utf16_to_utf8(data, size, false, out_data, out_size);
    }

    /* Single-byte encodings: allocate worst-case buffer */
    /* ISO-8859-1/Windows-1252: each byte can become up to 3 UTF-8 bytes */
    /* Overflow check: size * 3 + 1 */
    if (size > (SIZE_MAX - 1) / 3) {
        return -1;  /* Overflow */
    }
    size_t max_out = size * 3 + 1;
    char *output = malloc(max_out);
    if (!output) return -1;

    const unsigned char *src = (const unsigned char *)data;
    size_t out_pos = 0;

    for (size_t i = 0; i < size; i++) {
        unsigned char c = src[i];
        int bytes_written;

        switch (encoding) {
            case CIMPORT_ENC_ISO_8859_1:
                bytes_written = cimport_latin1_to_utf8(c, output + out_pos);
                break;

            case CIMPORT_ENC_ISO_8859_15:
                bytes_written = cimport_latin9_to_utf8(c, output + out_pos);
                break;

            case CIMPORT_ENC_WINDOWS_1252:
                bytes_written = cimport_cp1252_to_utf8(c, output + out_pos);
                break;

            case CIMPORT_ENC_MACROMAN:
                bytes_written = cimport_macroman_to_utf8(c, output + out_pos);
                break;

            default:
                /* ASCII or UTF-8 - copy as-is */
                output[out_pos] = (char)c;
                bytes_written = 1;
                break;
        }

        out_pos += bytes_written;
    }

    output[out_pos] = '\0';
    *out_data = output;
    *out_size = out_pos;
    return 0;
}

int cimport_convert_named_to_utf8(const char *data, size_t size, const char *name,
                                 char **out_data, size_t *out_size) {
    char canonical[128];
    /* A name or alias of a Java charset, as native import delimited takes
       them (latin1, cyrillic, x-MacCyrillic...): a single-byte charset is
       decoded from Java's table, a multi-byte one goes to the converter by
       its converter name. */
    long java = cimport_java_lookup(name);
    if (java >= 0 && cimport_java_charsets[java].table >= 0)
        return cimport_decode_java_sbcs(cimport_java_sbcs[cimport_java_charsets[java].table],
                                        data, size, out_data, out_size);
    if (java >= 0 && !strcmp(cimport_java_charsets[java].converter, "UTF-8"))
        return cimport_utf8_drop_malformed(data, size, out_data, out_size);
    if (java >= 0) name = cimport_java_charsets[java].converter;
    if (strlen(name)>=sizeof(canonical)) return 198;
    for (size_t i=0;i<=strlen(name);i++) canonical[i]=(char)tolower((unsigned char)name[i]);
    /* Java's stateful ISCII decoder has no exact converter in our table.
     * It must not be approximated with a single Indian Windows codepage. */
    if (cimport_charset_native_only(canonical)) return CIMPORT_NATIVE_ENCODING;
    /* ICU's UTF aliases have a big-endian default without a BOM. */
    if (!strcmp(canonical,"utf16") || !strcmp(canonical,"utf-16") ||
        !strcmp(canonical,"unicode")) {
        CImportEncodingDetection detected=cimport_detect_encoding(data,size);
        strcpy(canonical,detected.bom_length==2 && detected.encoding==CIMPORT_ENC_UTF16LE
            ? "UTF-16LE" : "UTF-16BE");
    }
    if (!strcmp(canonical,"utf-32")) {
        CImportEncodingDetection detected=cimport_detect_encoding(data,size);
        strcpy(canonical,detected.bom_length==4 && detected.encoding==CIMPORT_ENC_UTF32LE
            ? "utf-32le" : "utf-32be");
    }
    if (!strcmp(canonical,"utf32le") || !strcmp(canonical,"utf32be") ||
        !strcmp(canonical,"utf16be")) return 198;
    /* A malformed UTF-16 surrogate can make the platform decoder consume
       the following delimiter. Reject it before conversion rather than
       silently changing the records or substituting an unrequested value. */
    if (!strcmp(canonical,"utf-16le") || !strcmp(canonical,"UTF-16LE") ||
        !strcmp(canonical,"utf-16be") || !strcmp(canonical,"UTF-16BE")) {
        int little = canonical[strlen(canonical)-2] == 'l' || canonical[strlen(canonical)-2] == 'L';
        const unsigned char *b = (const unsigned char *)data;
        if (size & 1) return 459;
        for (size_t i=0; i<size; i+=2) {
            unsigned u = little ? b[i] | (unsigned)b[i+1]<<8 : (unsigned)b[i]<<8 | b[i+1];
            if (u >= 0xdc00 && u <= 0xdfff) return 459;
            if (u >= 0xd800 && u <= 0xdbff) {
                if (i+3 >= size) return 459;
                unsigned v = little ? b[i+2] | (unsigned)b[i+3]<<8 : (unsigned)b[i+2]<<8 | b[i+3];
                if (v < 0xdc00 || v > 0xdfff) return 459;
                i += 2;
            }
        }
    }
    if (!strcmp(canonical,"utf-32le") || !strcmp(canonical,"utf-32be")) {
        CImportEncoding enc=!strcmp(canonical,"utf-32le") ? CIMPORT_ENC_UTF32LE : CIMPORT_ENC_UTF32BE;
        CImportEncodingDetection detected=cimport_detect_encoding(data,size);
        int skip=detected.bom_length==4 ? 4 : 0;
        return cimport_convert_to_utf8(data,size,enc,skip,out_data,out_size) ? 920 : 0;
    }
    if (!strcmp(canonical,"latin2")) strcpy(canonical,"ISO-8859-2");
    if (!strcmp(canonical,"latin9")) strcpy(canonical,"ISO-8859-15");
    iconv_t converter=iconv_open("UTF-8",canonical);
    if (converter==(iconv_t)-1)
        return errno==ENOMEM ? 920 : (java >= 0 ? CIMPORT_NATIVE_ENCODING : 198);
    if (size>(SIZE_MAX-32)/4) { iconv_close(converter);return 920; }
    size_t capacity=size*4+32,remaining=size,space=capacity-1;
    char *out=malloc(capacity),*input=(char*)data,*cursor=out;
    if (!out) { iconv_close(converter);return 920; }
    while (remaining) {
        size_t chunk = remaining;
#ifdef __APPLE__
        /* Apple's EUC-KR converter also accepts some ASCII bytes as the
         * second byte of a Korean character. Java preserves that ASCII
         * byte (including CSV quotes and delimiters) and drops the lead. */
        if (!strcmp(canonical, "euc-kr")) {
            const unsigned char *p = (const unsigned char *)input;
            chunk = 0;
            while (chunk < remaining) {
                if (p[chunk] < 0x80) { chunk++; continue; }
                if (p[chunk] < 0xa1 || p[chunk] > 0xfe || chunk + 1 == remaining ||
                    p[chunk + 1] < 0xa1 || p[chunk + 1] > 0xfe) break;
                chunk += 2;
            }
        }
#endif
        remaining -= chunk;
        while (chunk) {
            if (iconv(converter, &input, &chunk, &cursor, &space) != (size_t)-1) break;
            if (errno != EILSEQ && errno != EINVAL) {
                free(out); iconv_close(converter); return 198;
            }
            input++;
            chunk--;
        }
        if (remaining) { input++; remaining--; }
    }
    iconv_close(converter);
    size_t used=(size_t)(cursor-out);
    if (used>=3 && !memcmp(out,"\xef\xbb\xbf",3)) {
        used-=3;memmove(out,out+3,used);
    }
    out[used]=0;*out_data=out;*out_size=used;return 0;
}

/* ============================================================================
 * UTF-8 Validation and Stripping
 * ============================================================================ */

/* Well-formed UTF-8 as RFC 3629 defines it: no overlong forms, surrogates,
 * code points above U+10FFFF or truncated sequences. Both converters behind
 * cimport_convert_named_to_utf8 (iconv, and Windows' code-page API) return
 * such input unchanged apart from a leading BOM, so it need not be copied.
 * *has_high reports a byte above 0x7f before the scan ended (so for valid
 * input, whether it is not ASCII). ASCII runs are skipped eight bytes at a
 * time. */
bool cimport_scan_utf8(const char *data, size_t size, bool *has_high)
{
    const unsigned char *s = (const unsigned char *)data;
    size_t i = 0;
    *has_high = false;
    while (i < size) {
        while (i + 32 <= size) {
            uint64_t a, b, c, d;
            memcpy(&a, s + i, 8); memcpy(&b, s + i + 8, 8);
            memcpy(&c, s + i + 16, 8); memcpy(&d, s + i + 24, 8);
            const uint64_t high = UINT64_C(0x8080808080808080);
            if ((a | b | c | d) & high) {
                /* Skip the entire ASCII prefix even when each group of
                 * 32 bytes contains an accented character. */
                if (!(a & high)) {
                    i += 8;
                    if (!(b & high)) {
                        i += 8;
                        if (!(c & high)) i += 8;
                    }
                }
                break;
            }
            i += 32;
        }
        while (i < size && s[i] < 0x80) i++;
        if (i >= size) break;
        unsigned char c = s[i];
        *has_high = true;
        size_t need;
        unsigned char lo = 0x80, hi = 0xbf;
        if (c >= 0xc2 && c <= 0xdf) need = 1;
        else if (c >= 0xe0 && c <= 0xef) {
            need = 2;
            if (c == 0xe0) lo = 0xa0;
            else if (c == 0xed) hi = 0x9f;
        } else if (c >= 0xf0 && c <= 0xf4) {
            need = 3;
            if (c == 0xf0) lo = 0x90;
            else if (c == 0xf4) hi = 0x8f;
        } else return false;
        if (size - i <= need) return false;
        if (s[i + 1] < lo || s[i + 1] > hi) return false;
        for (size_t k = 2; k <= need; k++)
            if ((s[i + k] & 0xc0) != 0x80) return false;
        i += need + 1;
    }
    return true;
}
