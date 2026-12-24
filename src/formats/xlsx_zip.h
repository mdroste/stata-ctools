/*
 * xlsx_zip.h
 * ZIP archive interface for XLSX files
 *
 * Provides simple wrappers around miniz for XLSX file extraction.
 * XLSX files are ZIP archives containing XML files.
 */

#ifndef CIMPORT_XLSX_ZIP_H
#define CIMPORT_XLSX_ZIP_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

/* Forward declaration - actual type is miniz's mz_zip_archive */
typedef struct xlsx_zip_archive xlsx_zip_archive;

/* ============================================================================
 * ZIP Archive Operations
 * ============================================================================ */

/*
 * Open a ZIP archive from a file path.
 * Returns NULL on failure.
 */
xlsx_zip_archive *xlsx_zip_open_file(const char *filename);

/* The same; *no_memory tells a failed allocation from an unusable file. */
xlsx_zip_archive *xlsx_zip_open_checked(const char *filename, bool *no_memory);

/*
 * Close a ZIP archive and free resources.
 */
void xlsx_zip_close(xlsx_zip_archive *archive);

/* Refuse parts declaring more than limit bytes (0 = no limit), or a size
 * their compressed data cannot inflate to; xlsx_zip_refused() then reports
 * why the last extraction failed (XLSX_ZIP_SIZE_OK if not by size). */
enum { XLSX_ZIP_SIZE_OK = 0, XLSX_ZIP_SIZE_FALSE, XLSX_ZIP_SIZE_MEMORY };
void xlsx_zip_set_entry_limit(xlsx_zip_archive *archive, uint64_t limit);
int xlsx_zip_refused(const xlsx_zip_archive *archive);

/*
 * Find a file by name in the archive.
 * Returns file index, or (size_t)-1 if not found.
 */
size_t xlsx_zip_locate_file(xlsx_zip_archive *archive, const char *filename);

/*
 * Extract a file to a newly allocated buffer.
 * Caller is responsible for freeing the returned buffer.
 * Sets *out_size to the extracted size.
 * Returns NULL on failure.
 */
void *xlsx_zip_extract_to_heap(xlsx_zip_archive *archive, size_t file_index, size_t *out_size);

/*
 * Extract a file by name to a newly allocated buffer.
 * Convenience function combining locate + extract.
 * Returns NULL on failure.
 */
void *xlsx_zip_extract_file(xlsx_zip_archive *archive, const char *filename, size_t *out_size);

/* ============================================================================
 * Streaming Extraction (for large files like worksheets)
 * ============================================================================ */

/*
 * Opaque streaming reader handle.
 * Wraps miniz's iterative extraction API for chunk-by-chunk decompression.
 */
typedef struct xlsx_zip_stream xlsx_zip_stream;

/*
 * Direct extraction: reads compressed data at computed file offset via miniz
 * I/O callback, then inflates with libdeflate. Avoids the intermediate
 * heap allocation + copy of xlsx_zip_extract_fast().
 * Falls back to xlsx_zip_extract_fast() on any error.
 */
void *xlsx_zip_extract_direct(xlsx_zip_archive *archive, size_t file_index, size_t *out_size);

/* ============================================================================
 * Common XLSX Archive Paths
 * ============================================================================ */

/* Core XLSX file paths within the archive */
#define XLSX_PATH_WORKBOOK "xl/workbook.xml"
#define XLSX_PATH_SHARED_STRINGS "xl/sharedStrings.xml"
#define XLSX_PATH_STYLES "xl/styles.xml"

/* Worksheet path template (sheet1.xml, sheet2.xml, etc.) */
#define XLSX_WORKSHEET_FMT "xl/worksheets/sheet%d.xml"

#endif /* CIMPORT_XLSX_ZIP_H */
