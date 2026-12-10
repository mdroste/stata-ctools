/*
 * cimport_encoding.h
 * Character encoding detection and conversion for cimport
 *
 * Supports encodings compatible with Stata's import delimited:
 * - UTF-8 (default)
 * - UTF-16LE, UTF-16BE
 * - ISO-8859-1 (Latin-1)
 * - Windows-1252 (CP1252)
 * - ISO-8859-15 (Latin-9)
 * - ASCII
 */

#ifndef CIMPORT_ENCODING_H
#define CIMPORT_ENCODING_H

#include <stddef.h>
#include <stdbool.h>
#include <stdint.h>

/* Internal status: Java recognizes the charset but this platform has no
 * converter. The ado may delegate the import before changing the data. */
#define CIMPORT_NATIVE_ENCODING (-2)

/* Supported encodings */
typedef enum {
    CIMPORT_ENC_UNKNOWN = 0,
    CIMPORT_ENC_UTF8,
    CIMPORT_ENC_UTF8_BOM,
    CIMPORT_ENC_UTF16LE,
    CIMPORT_ENC_UTF16BE,
    CIMPORT_ENC_ISO_8859_1,     /* Latin-1 */
    CIMPORT_ENC_ISO_8859_15,    /* Latin-9 (with Euro sign) */
    CIMPORT_ENC_WINDOWS_1252,   /* CP1252 */
    CIMPORT_ENC_ASCII,
    CIMPORT_ENC_MACROMAN,       /* Mac OS Roman */
    CIMPORT_ENC_UTF32LE,
    CIMPORT_ENC_UTF32BE,
    CIMPORT_ENC_COUNT
} CImportEncoding;

/* Encoding detection result */
typedef struct {
    CImportEncoding encoding;
    int bom_length;             /* Length of BOM to skip (0 if none) */
    float confidence;           /* Detection confidence (0.0 - 1.0) */
} CImportEncodingDetection;

/*
 * Detect encoding from file data.
 * Uses BOM detection first, then heuristics if no BOM found.
 *
 * @param data      File data buffer
 * @param size      Size of data buffer
 * @return          Detection result with encoding and BOM length
 */
CImportEncodingDetection cimport_detect_encoding(const char *data, size_t size);
/* ICU-compatible statistical recognizer, including regional single-byte data. */
const char *cimport_detect_charset(const char *data, size_t size);

/*
 * Parse encoding name string to enum.
 * Accepts various formats: "utf-8", "UTF8", "utf8", "ISO-8859-1", "latin1", etc.
 *
 * @param name      Encoding name string
 * @return          Encoding enum value, or CIMPORT_ENC_UNKNOWN if not recognized
 */
CImportEncoding cimport_parse_encoding_name(const char *name);

/*
 * Get canonical name for encoding (for display/logging).
 *
 * @param enc       Encoding enum value
 * @return          Canonical name string (e.g., "UTF-8", "ISO-8859-1")
 */
const char *cimport_encoding_name(CImportEncoding enc);

/*
 * Convert data from source encoding to UTF-8.
 * Allocates new buffer for converted data.
 *
 * @param data          Source data buffer
 * @param size          Size of source data
 * @param encoding      Source encoding
 * @param bom_skip      Bytes to skip at start (BOM)
 * @param out_data      Output: pointer to converted data (caller must free)
 * @param out_size      Output: size of converted data
 * @return              0 on success, -1 on error
 */
int cimport_convert_to_utf8(const char *data, size_t size, CImportEncoding encoding,
                            int bom_skip, char **out_data, size_t *out_size);
/* Explicit charset conversion through system iconv/code pages. Returns Stata's
   unsupported-encoding code 198 or allocation code 920 on failure. */
/* The Java charset a name or alias denotes (e.g. "ISO-8859-1" for latin1),
   NULL if none; and the converter (iconv) name for it, else the name. */
const char *cimport_java_charset(const char *name);
const char *cimport_charset_converter(const char *name);
bool cimport_charset_native_only(const char *name);

int cimport_convert_named_to_utf8(const char *data, size_t size, const char *name,
                                 char **out_data, size_t *out_size);

/* True when data is well-formed UTF-8 (RFC 3629), which the UTF-8 converter
   would return unchanged apart from a leading BOM; *has_high reports whether
   a byte above 0x7f was seen before the scan ended. */
bool cimport_scan_utf8(const char *data, size_t size, bool *has_high);

#endif /* CIMPORT_ENCODING_H */
