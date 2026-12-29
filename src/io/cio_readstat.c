#include "ctools_file.h"
#include "cio_internal.h"
#include "cimport/cimport_encoding.h"
#include "ctools_cancel.h"
#include "vendor/readstat/readstat_iconv.h"
#include "vendor/readstat/readstat_writer.h"
#include "vendor/readstat/spss/readstat_sav_compress.h"
#include <stdatomic.h>

int cio_metadata_cb(readstat_metadata_t *m, void *ctx)
{
    cio_dataset *d = ctx;
    d->nvar = readstat_get_var_count(m);
    /* as native, within c(maxvar) (Stata/MP allows more than 32,767) */
    const int limit = d->maxvar > 0 ? d->maxvar : 32767;
    if (d->nvar < 0 || d->nvar > 120000)
    {
        d->error = 103;
        return READSTAT_HANDLER_ABORT;
    }
    /* With a namelist only the selected variables count (checked after the
     * read, as native creates only those). */
    if (d->nvar > limit && !d->select)
    {
        d->error = 900;
        return READSTAT_HANDLER_ABORT;
    }
    d->cols = calloc((size_t)d->nvar, sizeof(cio_column));
    if (!d->cols && d->nvar)
    {
        d->error = 909;
        return READSTAT_HANDLER_ABORT;
    }
    cio_copy_text(d->datalabel, sizeof(d->datalabel), readstat_get_file_label(m));
    return READSTAT_HANDLER_OK;
}

/* Date and time formats of SPSS variables: native picks one by name, width and
 * decimals. A width it does not list leaves %10.0g, though the value of every
 * name but MOYR, QYR and WKYR is still converted to Stata milliseconds. */
static int cio_spss_date_format(cio_column *c, const char *code, int width, int decimals)
{
    enum { ANY = -1, NOT2 = -2 };
    static const struct { const char *code; int width, decimals; const char *format; } formats[] = {
        {"ADATE", 8, ANY, "%tcNN/DD/YY"}, {"ADATE", 10, ANY, "%tcNN/DD/CCYY"},
        {"EDATE", 8, ANY, "%tcDD.NN.YY"}, {"EDATE", 10, ANY, "%tcDD.NN.CCYY"},
        {"SDATE", 8, ANY, "%tcYY/NN/DD"}, {"SDATE", 10, ANY, "%tcCCYY/NN/DD"},
        {"JDATE", 5, ANY, "%tcYYJJJ"}, {"JDATE", 7, ANY, "%tcCCYYJJJ"},
        {"MOYR", 6, ANY, "%tcMon_YY"}, {"MOYR", 8, ANY, "%tcMon_CCYY"},
        {"QYR", 6, ANY, "%tcq_!Q_YY"}, {"QYR", 8, ANY, "%tcq_!Q_CCYY"},
        {"WKYR", 8, ANY, "%tcww_!W!K_YY"}, {"WKYR", 10, ANY, "%tcww_!W!K_CCYY"},
        {"DATETIME", 16, ANY, "%tcCCYY-NN-DD_HH:MM"},
        {"DATETIME", 17, ANY, "%tcdd-Mon-CCYY_HH:MM"},
        {"DATETIME", 19, ANY, "%tcCCYY-NN-DD_HH:MM:SS"},
        {"DATETIME", 20, ANY, "%tcdd-Mon-CCYY_HH:MM:SS"},
        {"DATETIME", 22, 2, "%tcCCYY-NN-DD_HH:MM:SS.ss"},
        {"DATETIME", 23, 2, "%tcdd-Mon-CCYY_HH:MM:SS.ss"},
        {"DTIME", 9, ANY, "%tcjjj_HH:MM"}, {"DTIME", 12, ANY, "%tcjjj_HH:MM:SS"},
        {"DTIME", 15, 2, "%tcjjj_HH:MM:SS.ss"}};
    /* The formats shared by TIME, MTIME, DTIME and DATETIME */
    static const struct { int width, decimals; const char *format; } times[] = {
        {5, ANY, "%tcmm:SS"}, {8, NOT2, "%tchH:MM:SS"},
        {8, 2, "%tcmm:SS.ss"}, {11, 2, "%tchH:MM:SS.ss"}};
#define CIO_FORMAT_FITS(f) ((f).width == width && ((f).decimals == ANY || \
        ((f).decimals == NOT2 ? decimals != 2 : (f).decimals == decimals)))
    const char *found = NULL;
    int known = 0;
    for (size_t i = 0; i < sizeof(formats) / sizeof(*formats); i++)
        if (!strcmp(code, formats[i].code))
        {
            known = 1;
            if (CIO_FORMAT_FITS(formats[i]))
                found = formats[i].format;
        }
    const int period = !strcmp(code, "MOYR") || !strcmp(code, "QYR") || !strcmp(code, "WKYR");
    const int timed = !strcmp(code, "TIME") || !strcmp(code, "MTIME") || !strcmp(code, "DTIME") ||
                      !strcmp(code, "DATETIME");
    if (timed)
    {
        known = 1;
        for (size_t i = 0; i < sizeof(times) / sizeof(*times) && !found; i++)
            if (CIO_FORMAT_FITS(times[i]))
                found = times[i].format;
    }
    else if (!strcmp(code, "DATE") || (known && !period && !found))
    {
        /* Widths 9 and 11 are DATE's, whatever the date's own order */
        known = 1;
        found = width == 9 ? "%tcDD-Mon-YY" : width == 11 ? "%tcDD-Mon-CCYY" : NULL;
    }
#undef CIO_FORMAT_FITS
    if (!known)
        return 0;
    if (found || !period)
        c->date_kind = !strcmp(code, "DTIME") ? 3 : 2;
    if (found)
        cio_copy_text(c->format, sizeof(c->format), found);
    return 1;
}

void cio_import_format(cio_column *c, const char *kind)
{
    const char *f = c->source_format;
    if (c->is_string)
    {
        snprintf(c->format, sizeof(c->format), "%%%ds",
                 c->width > 2045 ? 9
                 : c->width > 9  ? c->width
                                 : 9);
        return;
    }
    cio_copy_text(c->format, sizeof(c->format), "%10.0g");
    if (!strcmp(kind, "spss"))
    {
        char code[40];
        int width = 0, decimals = 0;
        size_t k = 0;
        while (isalpha((unsigned char)f[k]) && k < sizeof(code) - 1)
        {
            code[k] = f[k];
            k++;
        }
        code[k] = 0;
        if (sscanf(f + k, "%d.%d", &width, &decimals) < 1)
            width = 9;
        if (cio_spss_date_format(c, code, width, decimals))
            return;
        if (!strcmp(code, "COMMA"))
            snprintf(c->format, sizeof(c->format), "%%%d.%dfc", width, decimals);
        else if (!strcmp(code, "E"))
            snprintf(c->format, sizeof(c->format), "%%%d.%de", width, decimals);
        /* Native assigns Z's string display format to numeric cio_storage, which
           Stata's public metadata interface rejects. Retain the numeric default. */
        else if (!strcmp(code, "F") || !strcmp(code, "DOT") || !strcmp(code, "PCT"))
            snprintf(c->format, sizeof(c->format), "%%%d.%df", width, decimals);
        else if (!strcmp(code, "DOLLAR") &&
                 (width == 6 || width == 8 || width == 12 || width == 16))
            snprintf(c->format, sizeof(c->format), "%%%d.0fc", width);
        else if ((!strcmp(code, "WKDAY") || !strcmp(code, "MONTH")) &&
                 (width == 3 || width == 9))
            cio_copy_text(c->format, sizeof(c->format), code[0] == 'W' ? "%1.0f" : "%2.0f");
    }
    else if (!strcmp(kind, "sas"))
    {
        /* SAS7BDAT stores format names separately from widths. Prefix matching
           misclassifies user formats such as DATEAMPM and DATE9. */
        const char *datefmt = !strcmp(f, "DATE")       ? "%td"
                              : !strcmp(f, "YYMMDD")   ? "%tdYYNNDD"
                              : !strcmp(f, "MMDDYY")   ? "%tdNN/DD/YY"
                              : !strcmp(f, "DDMMYY")   ? "%tdDD/NN/YY"
                              : !strcmp(f, "MONYY")    ? "%tdMonthCCYY"
                              : !strcmp(f, "YEAR")     ? "%tdCCYY"
                              : !strcmp(f, "WEEKDATE") ? "%td_DAYNAME,_Month_DD,_CCYY"
                                                       : NULL;
        if (datefmt)
        {
            c->date_kind = 1;
            cio_copy_text(c->format, sizeof(c->format), datefmt);
        }
        else if (!strcmp(f, "JULIAN"))
        {
            cio_copy_text(c->format, sizeof(c->format), "%8.0f");
        }
        else if (!strcmp(f, "DATETIME"))
        {
            c->date_kind = 2;
            cio_copy_text(c->format, sizeof(c->format), "%tc");
        }
        else if (!strcmp(f, "TIME") || !strcmp(f, "TOD") || !strcmp(f, "HHMM"))
        {
            c->date_kind = 3;
            cio_copy_text(c->format, sizeof(c->format),
                          !strcmp(f, "HHMM") ? "%tcHH:MM" : "%tcHH:MM:SS");
        }
    }
    else
    {
        /* XPORT names carry their width. Values keep their original units, as
           in native: a SAS file's days suit %td, but its seconds suit no clock
           format, so only Stata's own width-less DATETIME and TIME, which hold
           milliseconds, are clocks. */
        char code[16];
        size_t n = strlen(f);
        while (n && (isdigit((unsigned char)f[n - 1]) || f[n - 1] == '.'))
            n--;
        const int width = f[n] != 0;
        snprintf(code, sizeof(code), "%.*s", (int)(n < sizeof(code) ? n : 0), f);
        /* Names without a width, as export sasxport8 writes them, have these
         * formats in native. */
        static const struct
        {
            const char *name, *format;
            int date;
        } bare[] = {{"D", "%15.4g", 0},
                    {"E", "%15.4e", 0},
                    {"COMMA", "%20.0gc", 0},
                    {"COMMAX", "%20.0gc", 0},
                    {"DOLLAR", "%10.2gc", 0},
                    {"PERCENT", "%10.2g", 0},
                    {"JULIAN", "%8.0f", 0},
                    {"MONTH", "%tdnn", 1},
                    {"QTR", "%tdq", 1},
                    {"MONYY", "%tdMonthCCYY", 1},
                    {"YEAR", "%tdCCYY", 1},
                    {"YYMMDD", "%tdYYNNDD", 1},
                    {"MMDDYY", "%tdNN/DD/YY", 1},
                    {"DDMMYY", "%tdDD/NN/YY", 1},
                    {"WEEKDATE", "%td_DAYNAME,_Month_DD,_CCYY", 1}};
        for (size_t k = 0; !width && k < sizeof(bare) / sizeof(*bare); k++)
            if (!strcmp(code, bare[k].name))
            {
                c->date_kind = bare[k].date;
                cio_copy_text(c->format, sizeof(c->format), bare[k].format);
                return;
            }
        if (!width && !strcmp(code, "DATETIME"))
        {
            c->date_kind = 2;
            cio_copy_text(c->format, sizeof(c->format), "%tc");
        }
        else if (!width && !strcmp(code, "TIME"))
        {
            c->date_kind = 3;
            cio_copy_text(c->format, sizeof(c->format), "%tcHH:MM:SS");
        }
        else
        {
            /* YYMMDD, MMDDYY and DDMMYY may name their separator (YYMMDDN8.) */
            if (n == 7 && strchr("BCDNPS", code[6]))
                code[6] = 0;
            if (!strcmp(code, "DATE") || !strcmp(code, "YYMMDD") || !strcmp(code, "MMDDYY") ||
                !strcmp(code, "DDMMYY") || !strcmp(code, "JULIAN"))
            {
                c->date_kind = 1;
                cio_copy_text(c->format, sizeof(c->format), "%td");
            }
        }
    }
}

int cio_variable_cb(int index, readstat_variable_t *v, const char *set, void *ctx)
{
    cio_dataset *d = ctx;
    if (index < 0 || index >= d->nvar)
    {
        d->error = 610;
        return READSTAT_HANDLER_ABORT;
    }
    cio_column *c = &d->cols[index];
    cio_copy_text(c->name, sizeof(c->name), readstat_variable_get_name(v));
    cio_copy_text(c->label, sizeof(c->label), readstat_variable_get_label(v));
    cio_copy_text(c->source_format, sizeof(c->source_format), readstat_variable_get_format(v));
    cio_copy_text(c->labelset, sizeof(c->labelset), set);
    c->is_string = readstat_variable_get_type_class(v) == READSTAT_TYPE_CLASS_STRING;
    c->width = 1;
    if ((!strcmp(d->kind, "sasxport5") || d->raw_storage) && c->is_string)
        c->width = (int)readstat_variable_get_storage_width(v);
    if (d->raw_storage && !c->is_string)
        c->force_double = 1;
    cio_import_format(c, d->kind);
    if (!strcmp(d->kind, "sasxport5"))
    {
        /* Native names a value label after the format name alone (ReadStat
         * appends the width and decimals; SAS names never end in a digit),
         * except for the SAS numeric and date formats it knows. */
        static const char *const dates[] = {"DATE", "MMDDYY", "DDMMYY", "YYMMDD", "JULIAN", "MONYY",
                                            "YEAR", "QTR", "WEEKDATE", "DOWNAME", "MONNAME", "JULDAY",
                                            "WEEKDAY", "DAY", "MONTH", "NENGO"};
        static const char *const plain[] = {"BEST", "COMMA", "COMMAX", "D", "DOLLAR", "DOLLARX", "E",
                                            "FRACT", "HEX", "NEGPAREN", "NUMX", "OCTAL", "PERCENT",
                                            "PVALUE", "ROMAN", "SSN", "WORDS", "WORDF", "YEN", "Z",
                                            "BINARY", "HHMM", "MMSS", "TOD", "TIME", "DATETIME", "HOUR"};
        char name[sizeof(c->source_format)];
        cio_copy_text(name, sizeof(name), c->source_format);
        size_t n = strlen(name);
        while (n && ((name[n - 1] >= '0' && name[n - 1] <= '9') || name[n - 1] == '.'))
            n--;
        name[n] = 0;
        for (size_t i = 0; i < n; i++)
            if (name[i] >= 'a' && name[i] <= 'z')
                name[i] = (char)(name[i] - 'a' + 'A');
        int known_date = 0, known = 0;
        for (size_t i = 0; i < sizeof(dates) / sizeof(*dates); i++)
            known_date |= !strcmp(name, dates[i]);
        for (size_t i = 0; i < sizeof(plain) / sizeof(*plain); i++)
            known |= !strcmp(name, plain[i]);
        if (!c->is_string)
            c->date_kind = known_date ? 1 : 0;
        cio_copy_text(c->labelset, sizeof(c->labelset), known || known_date ? "" : name);
        if (c->date_kind == 1)
            cio_copy_text(c->format, sizeof(c->format), "%d");
        else if (!c->is_string)
            cio_copy_text(c->format, sizeof(c->format), "%10.0g");
        c->date_kind = 0;
    }
    return READSTAT_HANDLER_OK;
}

/* Native import sas/spss reads a namelist as a set of exact names
 * (case-sensitive; a hyphen separates names as a blank does, so a-b is a and
 * b): file variables not named are skipped, names the file lacks are
 * ignored, and with no match at all the import fails. */
void cio_select_resolve(cio_dataset *d)
{
    if (d->select_done)
        return;
    d->select_done = 1;
    if (!d->select)
        return;
    for (int j = 0; j < d->nvar; j++)
    {
        cio_column *c = &d->cols[j];
        int found = 0;
        size_t n = strlen(c->name);
        for (const char *p = d->select; *p && !found;)
        {
            while (*p == ' ')
                p++;
            const char *e = p;
            while (*e && *e != ' ')
                e++;
            found = e > p && (size_t)(e - p) == n && !memcmp(p, c->name, n);
            p = e;
        }
        c->skip = !found;
        d->select_matched += found;
    }
}

/* After the read: refuse a namelist that matched nothing and an in range
 * past the file's observations (both as native), then drop the skipped
 * columns, which hold no values. */
int cio_select_finish(cio_dataset *d)
{
    cio_select_resolve(d);
    if (d->select && !d->select_matched)
    {
        SF_error("no matching names found in data\n");
        return 111;
    }
    if (d->row_last && d->rows_seen < (d->row_last == SIZE_MAX ? d->row_first : d->row_last))
    {
        SF_error("observation numbers out of range\n");
        return 198;
    }
    if (!d->select)
        return 0;
    int kept = 0;
    for (int j = 0; j < d->nvar; j++)
    {
        cio_column *c = &d->cols[j];
        if (c->skip)
        {
            free(c->strings);
            free(c->numbers);
            continue;
        }
        if (kept != j)
            d->cols[kept] = *c;
        kept++;
    }
    d->nvar = kept;
    return 0;
}

/* The text cio keeps for a string value */
static const char *cio_cell_string(const cio_dataset *d, readstat_value_t value,
                                   readstat_variable_t *v)
{
    const char *s = readstat_string_value(value);
    if (!strcmp(d->kind, "spss") && readstat_value_is_defined_missing(value, v))
        s = "";
    return s ? s : "";
}

/* The number cio keeps for a numeric value */
static double cio_cell_number(const cio_dataset *d, const cio_column *c, readstat_value_t value,
                              readstat_variable_t *v)
{
    double x = cio_number_value(value);
    if (!strcmp(d->kind, "spss") && readstat_value_is_defined_missing(value, v))
        x = SV_missval;
    /* Native XPORT import collapses SAS special missings. */
    if (strcmp(d->kind, "sasxport5") && SF_is_missing(x))
        x = SV_missval;
    if (!SF_is_missing(x) && c->date_kind)
    {
        if (!strcmp(d->kind, "spss"))
            x = c->date_kind == 3 ? x * 1000 : x * 1000 - 11903760000000.0;
        else if (!strncmp(d->kind, "sasxport", 8))
        { /* Native transport values retain their original
             units. */
        }
        else if (c->date_kind >= 2)
            x *= 1000;
    }
    return x;
}

int cio_value_cb(int row, readstat_variable_t *v, readstat_value_t value, void *ctx)
{
    cio_dataset *d = ctx;
    int j = readstat_variable_get_index(v);
    if (row < 0 || j < 0 || j >= d->nvar)
    {
        d->error = 610;
        return READSTAT_HANDLER_ABORT;
    }
    /* Every variable is known before the first value. */
    cio_select_resolve(d);
    if ((size_t)row + 1 > d->rows_seen)
        d->rows_seen = (size_t)row + 1;
    if (d->row_last)
    {
        if ((size_t)row + 1 < d->row_first || (size_t)row + 1 > d->row_last)
            return READSTAT_HANDLER_OK;
        row -= (int)(d->row_first - 1);
    }
    if (d->cols[j].skip)
        return READSTAT_HANDLER_OK;
    int rc = cio_reserve_rows(d, (size_t)row + 1);
    if (rc)
    {
        d->error = rc;
        return READSTAT_HANDLER_ABORT;
    }
    if ((size_t)row >= d->nobs)
        d->nobs = (size_t)row + 1;
    cio_column *c = &d->cols[j];
    if (c->is_string)
    {
        const char *s = cio_cell_string(d, value, v);
        size_t len = strlen(s);
        if (len > INT_MAX)
        {
            d->error = 109;
            return READSTAT_HANDLER_ABORT;
        }
        char *p = malloc(len + 1);
        if (!p)
        {
            d->error = 909;
            return READSTAT_HANDLER_ABORT;
        }
        memcpy(p, s, len + 1);
        free(c->strings[row]);
        c->strings[row] = p;
        if ((int)len > c->width)
            c->width = (int)len;
    }
    else
        c->numbers[row] = cio_cell_number(d, c, value, v);
    return READSTAT_HANDLER_OK;
}

/* Rows per unit of the parallel row decoder */
#define CIO_TAKE_ROWS 4096

/* One thread of the parallel row decoder. Rows first..first+count-1 (the
 * in range) are kept, at index - first. */
typedef struct
{
    cio_dataset *d;
    size_t first, count;
    int *width;
    cio_arena *arena;
    int failed;
} cio_taker;

static int cio_take_value(int row, readstat_variable_t *v, readstat_value_t value, void *ctx)
{
    cio_taker *t = ctx;
    cio_dataset *d = t->d;
    int j = readstat_variable_get_index(v);
    if (row < 0 || j < 0 || j >= d->nvar)
        goto failed;
    if ((size_t)row < t->first || (size_t)row - t->first >= t->count)
        return READSTAT_HANDLER_OK;
    size_t i = (size_t)row - t->first;
    cio_column *c = &d->cols[j];
    if (c->skip)
        return READSTAT_HANDLER_OK;
    if (c->is_string)
    {
        const char *s = cio_cell_string(d, value, v);
        size_t len = strlen(s);
        if (len > INT_MAX)
            goto failed;
        char *p = c->arena ? cio_arena_alloc(&t->arena, len + 1) : malloc(len + 1);
        if (!p)
            goto failed;
        memcpy(p, s, len + 1);
        if (!c->arena)
            free(c->strings[i]);
        c->strings[i] = p;
        if ((int)len > t->width[j])
            t->width[j] = (int)len;
    }
    else if (value.type == READSTAT_TYPE_DOUBLE && !c->date_kind &&
             !readstat_variable_get_missing_ranges_count(v))
    {
        /* This reader excludes XPORT5. All other formats collapse tagged
         * and system missings, and ordinary doubles need no conversion. */
        double x = value.is_system_missing || value.is_tagged_missing ? SV_missval
                                                                      : value.v.double_value;
        c->numbers[i] = SF_is_missing(x) ? SV_missval : x;
    }
    else
        c->numbers[i] = cio_cell_number(d, c, value, v);
    return READSTAT_HANDLER_OK;
failed:
    t->failed = 1;
    return READSTAT_HANDLER_ABORT;
}

/* Where a row of SPSS's compressed stream starts: the current block of eight
 * command bytes, the next command in it (8: a new block starts at next) and
 * the next value stored after a block. */
typedef struct
{
    size_t block, next;
    int command;
} cio_sav_at;

/* The high bit of every zero byte of x */
static inline uint64_t cio_zero_bytes(uint64_t x)
{
    const uint64_t low = UINT64_C(0x7F7F7F7F7F7F7F7F);
    return ~(((x & low) + low) | x | low);
}

/* Sum up to eight one-bit flags without a vector reduction. After
 * shifting, each byte is 0 or 1, so the prefix sums cannot carry.
 * Counting between worker boundaries this way took 18 vs 27 ms for
 * the index in benchmarks/profiles.do import_spss (1M rows, arm64). */
static inline size_t cio_count_flags(uint64_t flags)
{
    return (size_t)(((flags >> 7) * UINT64_C(0x0101010101010101)) >> 56);
}

/* Records where every step'th row starts, walking the command bytes only.
 * Returns 0 when the stream does not hold nrows rows of `elements` values. */
static int cio_sav_starts(const unsigned char *data, size_t size, size_t start, size_t elements,
                          size_t nrows, size_t step, cio_sav_at *at)
{
    cio_sav_at p = {start, start, 8};
    /* Count elements between worker boundaries. An eight-command block
     * can cross any number of rows, and zero padding consumes no element. */
    for (size_t r = 0; r < nrows; r += step)
    {
        at[r / step] = p;
        const size_t count = nrows - r < step ? nrows - r : step;
        if (elements > SIZE_MAX / count)
            return 0;
        size_t need = count * elements;
        while (need)
        {
            if (p.command == 8)
            {
                if (p.next > size || size - p.next < 8)
                    return 0;
                p.block = p.next;
                p.next += 8;
                p.command = 0;
                uint64_t x;
                memcpy(&x, data + p.block, 8);
                /* Consume the whole block unless it crosses the boundary
                 * or contains an end mark. */
                size_t used = 8 - cio_count_flags(cio_zero_bytes(x));
                if (used <= need && !cio_zero_bytes(x ^ UINT64_C(0xFCFCFCFCFCFCFCFC)))
                {
                    need -= used;
                    uint64_t literals = cio_zero_bytes(x ^ UINT64_C(0xFDFDFDFDFDFDFDFD));
                    p.next += 8 * cio_count_flags(literals);
                    p.command = 8;
                    if (p.next > size)
                        return 0;
                    continue;
                }
            }
            unsigned char code = data[p.block + (size_t)p.command++];
            if (!code)
                continue;
            if (code == 252)
                return 0;
            if (code == 253)
            {
                if (size - p.next < 8)
                    return 0;
                p.next += 8;
            }
            need--;
        }
    }
    return 1;
}

/* Decodes a reader's data rows in parallel. Anything unexpected returns -1,
 * and cio_scan() reads the file again the ordinary way, which reports it. */
static int cio_take_rows(const readstat_ctools_rows_t *rows, void *ctx)
{
    cio_dataset *d = ctx;
    const int sas = rows->row_offsets != NULL;
    const int xport = !strncmp(d->kind, "sasxport", 8);
    const int packed = !sas && !xport && rows->compression == READSTAT_COMPRESS_ROWS;
    /* SAS rows were recorded without being read: they cannot be declined */
    const int declined = sas ? -1 : 0;
    const size_t length = rows->row_length;
    if (!d->rows_path || !length || d->nvar < 1)
        return declined;
    if (rows->converts && rows->input_encoding &&
        (strstr(rows->input_encoding, "2022") || strstr(rows->input_encoding, "UTF-7") ||
         strstr(rows->input_encoding, "HZ")))
        return declined; /* a converter with state that spans rows */
    cio_map map;
    if (d->rows_map)
        map = *d->rows_map;
    else if (cio_map_open(&map, d->rows_path))
        return declined;
    cio_sav_at *starts = NULL;
    int taken = declined;
    size_t nrows, offset = sas ? 0 : (size_t)rows->data_offset;
    if (offset > map.size)
        goto done;
    if (sas)
        nrows = (size_t)rows->row_count;
    else if (xport)
    {
        /* Rows to the last one that is not all blanks, as ReadStat reads */
        nrows = (map.size - offset) / length;
        while (nrows)
        {
            const unsigned char *last = map.data + offset + (nrows - 1) * length;
            size_t i = 0;
            while (i < length && last[i] == ' ')
                i++;
            if (i < length)
                break;
            nrows--;
        }
    }
    else
    {
        if (rows->row_count <= 0)
            goto done;
        nrows = (size_t)rows->row_count;
        if (!packed && nrows > (map.size - offset) / length)
            goto done;
    }
    if (!nrows || nrows > INT_MAX)
        goto done;
    const size_t units = (nrows + CIO_TAKE_ROWS - 1) / CIO_TAKE_ROWS;
    if (packed)
    {
        if ((map.size - offset) % 8 || length % 8)
            goto done;
        starts = malloc(units * sizeof(*starts));
        if (!starts || !cio_sav_starts(map.data, map.size, offset, length / 8, nrows,
                                       CIO_TAKE_ROWS, starts))
            goto done;
    }

    cio_select_resolve(d);
    const size_t first = d->row_last ? d->row_first - 1 : 0;
    const size_t last = d->row_last && d->row_last < nrows ? d->row_last : nrows;
    const size_t count = last > first ? last - first : 0;
    int kept = 0;
    for (int j = 0; j < d->nvar; j++)
        kept |= !d->cols[j].skip;
    /* Rows SAS decompressed are already in place, in arrays of their own */
    const int fresh = d->capacity == 0;
    if (count && kept && fresh)
    {
        for (int j = 0; j < d->nvar; j++)
        {
            cio_column *c = &d->cols[j];
            if (c->skip)
                continue;
            if (c->is_string)
            {
                c->strings = cio_realloc(NULL, count, sizeof(char *));
                c->arena = 1;
            }
            if (!c->is_string || c->format_numbers)
                c->numbers = cio_realloc(NULL, count, sizeof(double));
            if ((c->is_string && !c->strings) ||
                ((!c->is_string || c->format_numbers) && !c->numbers))
            {
                /* nothing was filled: drop the columns' arrays */
                for (int k = 0; k <= j; k++)
                {
                    free(d->cols[k].strings);
                    free(d->cols[k].numbers);
                    d->cols[k].strings = NULL;
                    d->cols[k].numbers = NULL;
                    d->cols[k].arena = 0;
                }
                d->error = 909;
                taken = -1;
                goto done;
            }
        }
        d->capacity = count;
    }
    else if (count && kept && cio_reserve_rows(d, count))
    {
        d->error = 909;
        taken = -1;
        goto done;
    }

    atomic_int failed = 0;
    ctools_cancel_team team = {0};
    const int threads = cio_threads(units);
#pragma omp parallel num_threads(threads) if (threads > 1)
    {
        cio_taker t = {d, first, kept ? count : 0, calloc((size_t)d->nvar, sizeof(int)), NULL, 0};
        void *scratch = malloc(rows->scratch_size ? rows->scratch_size : 1);
        unsigned char *row_bytes = packed ? malloc(length) : NULL;
        iconv_t converter = NULL;
        int ready = t.width && scratch && (!packed || row_bytes);
        if (ready && rows->converts)
        {
            converter = iconv_open(rows->output_encoding, rows->input_encoding);
            if (converter == (iconv_t)-1)
            {
                converter = NULL;
                ready = 0;
            }
        }
        if (!ready)
            atomic_store(&failed, 1);
#pragma omp for schedule(dynamic, 1) nowait
        for (size_t u = 0; u < units; u++)
        {
            if (!ready || atomic_load(&failed) || ctools_cancel_requested())
                continue;
            const size_t r0 = u * CIO_TAKE_ROWS;
            const size_t r1 = r0 + CIO_TAKE_ROWS < nrows ? r0 + CIO_TAKE_ROWS : nrows;
            if (fresh && t.count)
            {
                const size_t i0 = r0 > first ? r0 - first : 0;
                const size_t i1 = r1 > first ? (r1 - first < count ? r1 - first : count) : 0;
                for (int j = 0; j < d->nvar; j++)
                {
                    cio_column *c = &d->cols[j];
                    if (c->skip)
                        continue;
                    for (size_t i = i0; c->is_string && i < i1; i++)
                        c->strings[i] = NULL;
                    for (size_t i = i0; c->numbers && i < i1; i++)
                        c->numbers[i] = SV_missval;
                }
            }
            struct sav_row_stream_s stream;
            if (packed)
            {
                memset(&stream, 0, sizeof(stream));
                stream.missing_value = rows->missing_value;
                stream.bias = rows->bias;
                stream.bswap = rows->bswap;
                if (starts[u].command < 8)
                    memcpy(stream.chunk, map.data + starts[u].block, 8);
                stream.i = 8 - starts[u].command;
                stream.next_in = map.data + starts[u].next;
                stream.avail_in = map.size - starts[u].next;
            }
            for (size_t r = r0; r < r1; r++)
            {
                const unsigned char *raw;
                if (sas)
                {
                    int64_t at = rows->row_offsets[r];
                    if (at < 0)
                        continue;
                    if ((size_t)at > map.size || map.size - (size_t)at < length)
                    {
                        atomic_store(&failed, 1);
                        break;
                    }
                    raw = map.data + at;
                }
                else if (packed)
                {
                    stream.next_out = row_bytes;
                    stream.avail_out = length;
                    sav_decompress_row(&stream);
                    if (stream.status != SAV_ROW_STREAM_FINISHED_ROW)
                    {
                        atomic_store(&failed, 1);
                        break;
                    }
                    raw = row_bytes;
                }
                else
                    raw = map.data + offset + r * length;
                if (rows->decode(rows->reader, raw, (long)r, scratch, converter, cio_take_value,
                                 &t) != READSTAT_OK ||
                    t.failed)
                {
                    atomic_store(&failed, 1);
                    break;
                }
            }
        }
#pragma omp critical(cio_take_merge)
        {
            for (int j = 0; t.width && j < d->nvar; j++)
                if (t.width[j] > d->cols[j].width)
                    d->cols[j].width = t.width[j];
            cio_arena_join(d, t.arena);
        }
        free(t.width);
        free(scratch);
        free(row_bytes);
        if (converter)
            iconv_close(converter);
        ctools_cancel_wait(&team);
    }
    /* The columns hold count rows from here on, whatever happened */
    if (kept && count > d->nobs)
        d->nobs = count;
    if (nrows > d->rows_seen)
        d->rows_seen = nrows;
    if (ctools_cancel_requested())
    {
        d->error = 1;
        taken = -1;
    }
    else
        taken = atomic_load(&failed) ? -1 : 1;
done:
    free(starts);
    if (!d->rows_map)
        cio_map_close(&map);
    return taken;
}

int cio_label_cb(const char *set, readstat_value_t value, const char *text, void *ctx)
{
    cio_dataset *d = ctx;
    if (readstat_value_type_class(value) == READSTAT_TYPE_CLASS_STRING)
        return READSTAT_HANDLER_OK;
    cio_label *p = cio_realloc(d->labels, d->nlabels + 1, sizeof(cio_label));
    if (!p)
    {
        d->error = 909;
        return READSTAT_HANDLER_ABORT;
    }
    d->labels = p;
    cio_label *l = &p[d->nlabels];
    memset(l, 0, sizeof(*l));
    l->set = strdup(set ? set : "");
    l->text = strdup(text ? text : "");
    l->value = cio_number_value(value);
    d->nlabels++;
    if (!l->set || !l->text)
    {
        d->error = 909;
        return READSTAT_HANDLER_ABORT;
    }
    return READSTAT_HANDLER_OK;
}

void cio_error_cb(const char *msg, void *ctx)
{
    (void)ctx;
    ctools_error("cio", "%s", msg);
}

int cio_progress_cb(double progress, void *ctx)
{
    (void)progress;
    (void)ctx;
    return SF_poll() ? READSTAT_HANDLER_ABORT : READSTAT_HANDLER_OK;
}

int cio_read_xpf(cio_dataset *dataset, const char *path)
{
    cio_dataset labels;
    memset(&labels, 0, sizeof(labels));
    cio_copy_text(labels.kind, sizeof(labels.kind), "labels");
    readstat_parser_t *p = readstat_parser_init();
    if (!p)
        return 909;
    readstat_set_metadata_handler(p, cio_metadata_cb);
    readstat_set_variable_handler(p, cio_variable_cb);
    readstat_set_value_handler(p, cio_value_cb);
    readstat_error_t err = readstat_parse_xport(p, path, &labels);
    readstat_parser_free(p);
    int rc = err == READSTAT_OK ? 0 : 610, fmt = -1, start = -1, text = -1;
    if (!rc)
    {
        for (int j = 0; j < labels.nvar; j++)
        {
            char name[301];
            cio_copy_text(name, sizeof(name), labels.cols[j].name);
            for (char *c = name; *c; c++)
                *c = (char)toupper((unsigned char)*c);
            if (!strcmp(name, "FMTNAME"))
                fmt = j;
            else if (!strcmp(name, "START"))
                start = j;
            else if (!strcmp(name, "LABEL"))
                text = j;
        }
        if (fmt < 0 || start < 0 || text < 0 || !labels.cols[fmt].is_string ||
            !labels.cols[text].is_string)
            rc = 610;
    }
    for (size_t i = 0; !rc && i < labels.nobs; i++)
    {
        char *set = labels.cols[fmt].strings[i], *label = labels.cols[text].strings[i];
        double val;
        if (labels.cols[start].is_string)
        {
            const char *str = labels.cols[start].strings[i];
            if (!str)
                continue;
            if (str[0] == '.')
                val = cio_tagged_missing(str[1]);
            else
            {
                char *end;
                val = strtod(str, &end);
                if (end == str || *end)
                    continue;
            }
        }
        else
            val = labels.cols[start].numbers[i];
        cio_label *all = cio_realloc(dataset->labels, dataset->nlabels + 1, sizeof(cio_label));
        if (!all)
        {
            rc = 909;
            break;
        }
        dataset->labels = all;
        cio_label *l = &all[dataset->nlabels++];
        memset(l, 0, sizeof(*l));
        l->set = strdup(set ? set : "");
        l->text = strdup(label ? label : "");
        l->value = val;
        if (!l->set || !l->text)
            rc = 909;
    }
    cio_dataset_free(&labels);
    return rc;
}

/* The namelist from local __cio_select, read at its full length. */
static int cio_select_locals(cio_dataset *d)
{
    enum { CAP = 1 << 20 };
    char *text = malloc(CAP);
    if (!text)
        return 909;
    text[0] = 0;
    if (SF_macro_use("___cio_select", text, CAP - 1))
        text[0] = 0;
    text[CAP - 1] = 0;
    const char *p = text;
    while (*p == ' ')
        p++;
    if (!*p)
    {
        free(text);
        return 0;
    }
    d->select = strdup(text);
    free(text);
    return d->select ? 0 : 909;
}

/* cio_scan_once() asks for the ordinary read: a fast one met something it
 * could not take */
#define CIO_RETRY (-1)

/* The fast attempt says nothing; a message makes cio_scan() read again, so
 * that it is shown */
static int cio_quiet_errors;
static void cio_quiet_error_cb(const char *msg, void *ctx)
{
    (void)msg;
    (void)ctx;
    cio_quiet_errors = 1;
}

static int cio_scan_once(cio_dataset *dataset, const char *kind, int fast)
{
    char path[4096], encoding[128], catalog[4096], xpf[4096], raw_storage[16];
    cio_local_text("__cio_filename", path, sizeof(path));
    cio_local_text("__cio_encoding", encoding, sizeof(encoding));
    cio_local_text("__cio_bcat", catalog, sizeof(catalog));
    cio_local_text("__cio_xpf", xpf, sizeof(xpf));
    cio_local_text("__cio_rawstorage", raw_storage, sizeof(raw_storage));
    cio_dataset_free(dataset);
    cio_copy_text(dataset->kind, sizeof(dataset->kind), kind);
    dataset->raw_storage = !strcmp(kind, "sasxport8") && atoi(raw_storage) != 0;
    {
        char maxvar[40];
        cio_local_text("__cio_maxvar", maxvar, sizeof(maxvar));
        dataset->maxvar = atoi(maxvar);
    }
    if (!strcmp(kind, "sas") || !strcmp(kind, "spss"))
    {
        /* The namelist and in range the ado passes (both optional). */
        char number[32];
        int rc = cio_select_locals(dataset);
        if (rc)
            return rc;
        cio_local_text("__cio_rowfirst", number, sizeof(number));
        dataset->row_first = (size_t)strtoull(number, NULL, 10);
        cio_local_text("__cio_rowlast", number, sizeof(number));
        /* "in start/l" has no upper bound, even on streams whose header
         * omits the row count. Both readers restrict rows before Stata's if. */
        dataset->row_last = !strcmp(number, "l") ? SIZE_MAX : (size_t)strtoull(number, NULL, 10);
        if (!dataset->row_first || dataset->row_last < dataset->row_first)
            dataset->row_first = dataset->row_last = 0;
    }
    if (!strcmp(kind, "dbase") || !strcmp(kind, "xls") || !strcmp(kind, "xlsx") ||
        !strcmp(kind, "shp"))
    {
        if (!strcmp(kind, "xls") || !strcmp(kind, "xlsx"))
        {
            char defer[8];
            cio_local_text("__cio_defernums", defer, sizeof(defer));
            dataset->defer_excel_text = !strcmp(defer, "1");
        }
        int rc = !strcmp(kind, "xlsx")  ? cio_scan_xlsx(dataset, path)
                 : !strcmp(kind, "xls") ? cio_scan_xls(dataset, path)
                 : !strcmp(kind, "shp") ? cio_scan_shp(dataset, path)
                                        : cio_scan_dbf(dataset, path);
        if (rc)
        {
            cio_dataset_free(dataset);
            return rc;
        }
        if ((rc = cio_save_number("__cio_nobs", dataset->nobs)))
            return rc;
        if ((rc = cio_save_number("__cio_nvar", (size_t)dataset->nvar)))
            return rc;
        if ((rc = cio_save_number("__cio_nlabels", 0)))
            return rc;
        return cio_save("__cio_datalabel", "");
    }
    readstat_parser_t *p = readstat_parser_init();
    if (!p)
        return 909;
    readstat_set_metadata_handler(p, cio_metadata_cb);
    readstat_set_variable_handler(p, cio_variable_cb);
    readstat_set_value_handler(p, cio_value_cb);
    readstat_set_value_label_handler(p, cio_label_cb);
    readstat_set_error_handler(p, cio_error_cb);
    readstat_set_progress_handler(p, cio_progress_cb);
    /* Version 5 XPORT reads one member through a view, which the parallel
     * decoder does not map */
    fast = fast && strcmp(kind, "sasxport5");
    cio_map view_map;
    memset(&view_map, 0, sizeof(view_map));
    if (fast)
    {
        cio_quiet_errors = 0;
        readstat_set_error_handler(p, cio_quiet_error_cb);
        readstat_set_ctools_rows_handler(p, cio_take_rows);
        dataset->rows_path = path;
        /* SAS pages copied from a mapping, not read one system call each */
        if (!strcmp(kind, "sas") && !cio_map_open(&view_map, path))
        {
            readstat_set_ctools_view(p, view_map.data, view_map.size);
            dataset->rows_map = &view_map;
        }
    }
    /* Java charset names and aliases (latin1, x-MacCyrillic...) as for
       import delimited go to the converter by its own name. */
    if (*encoding)
        readstat_set_file_character_encoding(p, cimport_charset_converter(encoding));
    readstat_set_handler_character_encoding(p, "UTF-8");
    readstat_error_t err;
    cio_xport_view view;
    memset(&view, 0, sizeof(view));
    if (!strcmp(kind, "sasxport5"))
    {
        char member[301];
        cio_local_text("__cio_member", member, sizeof(member));
        int rc = cio_xport_select(path, member, p, &view);
        if (rc)
        {
            readstat_parser_free(p);
            cio_map_close(&view_map);
            cio_dataset_free(dataset);
            return rc;
        }
    }
    if (!strcmp(kind, "sas"))
        err = readstat_parse_sas7bdat(p, path, dataset);
    else if (!strcmp(kind, "spss"))
        err = readstat_parse_sav(p, path, dataset);
    else
        err = readstat_parse_xport(p, path, dataset);
    if (err == READSTAT_OK && *catalog)
    {
        readstat_set_metadata_handler(p, NULL);
        readstat_set_variable_handler(p, NULL);
        readstat_set_value_handler(p, NULL);
        err = readstat_parse_sas7bcat(p, catalog, dataset);
    }
    readstat_parser_free(p);
    dataset->rows_path = NULL;
    dataset->rows_map = NULL;
    cio_map_close(&view_map);
    /* A failed fast read, or one with something to say, is read again (not
     * after Break) */
    if (fast && (err != READSTAT_OK || cio_quiet_errors) && dataset->error != 1 && !SF_poll())
    {
        cio_dataset_free(dataset);
        return CIO_RETRY;
    }
    if (err == READSTAT_OK && (!strcmp(kind, "sas") || !strcmp(kind, "spss")))
    {
        int rc = cio_select_finish(dataset);
        if (!rc && dataset->select && dataset->nvar > (dataset->maxvar > 0 ? dataset->maxvar : 32767))
        {
            SF_error("no room to add more variables\n    Up to the current maxvar variables are "
                     "allowed, although you could reset the\n    maximum using set maxvar; see "
                     "help memory.\n");
            rc = 900;
        }
        if (rc)
        {
            cio_dataset_free(dataset);
            return rc;
        }
    }
    if (err != READSTAT_OK)
    {
        int rc = dataset->error ? dataset->error : !strcmp(kind, "sasxport5") ? 459 : 692;
        if (!dataset->error && err == READSTAT_ERROR_OPEN)
            rc = 601;
        if (!dataset->error && err == READSTAT_ERROR_MALLOC)
            rc = 909;
        if (dataset->error == 900)
            SF_error("no room to add more variables\n    Up to the current maxvar variables are "
                     "allowed, although you could reset the\n    maximum using set maxvar; see "
                     "help memory.\n");
        else
            ctools_error("cimport", "%s", readstat_error_message(err));
        cio_dataset_free(dataset);
        return rc;
    }
    if (!strcmp(kind, "sasxport5") && *xpf)
    {
        int rc = cio_read_xpf(dataset, xpf);
        if (rc)
        {
            cio_dataset_free(dataset);
            return rc;
        }
    }
    /* The selected columns and their final widths are now known. Report
     * unusable formats without passing file-supplied text to the console. */
    for (int j = 0; j < dataset->nvar; j++)
    {
        cio_column *c = &dataset->cols[j];
        if (c->is_string)
        {
            cio_import_format(c, kind);
            if (c->width > 2045 && (!strcmp(kind, "spss") || !strcmp(kind, "sas")))
            {
                char note[160];
                snprintf(note, sizeof(note), "note: %s column %d uses strL with %%9s because "
                         "%%%ds exceeds the display width limit\n", kind, j + 1, c->width);
                SF_display(note);
            }
        }
        else if (c->source_format[0] == 'Z' && !strcmp(kind, "spss"))
        {
            char note[160];
            snprintf(note, sizeof(note), "note: SPSS column %d with Z format remains numeric "
                     "with %%10.0g\n", j + 1);
            SF_display(note);
        }
    }
    /* Stata labels only integers within +-2,147,483,647. Like native, skip
     * other values rather than letting a truncated one replace an integer
     * code's label. */
    size_t kept = 0;
    for (size_t i = 0; i < dataset->nlabels; i++)
    {
        cio_label *l = &dataset->labels[i];
        if (!SF_is_missing(l->value) &&
            (l->value != floor(l->value) || fabs(l->value) > 2147483647.0))
        {
            char note[400];
            snprintf(note, sizeof(note), "note: may not label %.17g in value label %s; skipped\n",
                     l->value, l->set);
            SF_display(note);
            free(l->set);
            free(l->text);
            continue;
        }
        dataset->labels[kept++] = *l;
    }
    dataset->nlabels = kept;
    int rc = cio_save_number("__cio_nobs", dataset->nobs);
    if (!rc)
        rc = cio_save_number("__cio_nvar", (size_t)dataset->nvar);
    if (!rc)
        rc = cio_save_number("__cio_nlabels", dataset->nlabels);
    if (!rc)
        rc = cio_save("__cio_datalabel", dataset->datalabel);
    if (!rc && !strcmp(kind, "sasxport5"))
    {
        size_t width = 4;
        for (int j = 0; j < dataset->nvar; j++)
            width += dataset->cols[j].is_string ? (size_t)dataset->cols[j].width : 8;
        if (dataset->nobs && width > SIZE_MAX / dataset->nobs)
            rc = 920;
        else
            rc = cio_save_number("__cio_size", width * dataset->nobs);
    }
    return rc;
}

int cio_scan(cio_dataset *dataset, const char *kind)
{
    int rc = cio_scan_once(dataset, kind, 1);
    return rc == CIO_RETRY ? cio_scan_once(dataset, kind, 0) : rc;
}

ssize_t cio_write_cb(const void *data, size_t len, void *ctx)
{
    FILE *f = ctx;
    /* readstat_write_bytes compares the returned size as an unsigned count. */
    return (ssize_t)fwrite(data, 1, len, f);
}

/* SAS format names that export sasxport5 will not give a value label (as
   probed: the SAS 6 built-in formats); such a label becomes USER. */
static int cio_xport_reserved(const char *name)
{
    static const char *const reserved[] = {
        "BEST", "BINARY", "COMMA", "COMMAX", "D", "DATE", "DATEAMPM", "DATETIME", "DAY",
        "DDMMYY", "DOLLAR", "DOLLARX", "DOWNAME", "E", "FLOAT", "FRACT", "HEX", "HHMM",
        "HOUR", "IB", "IBR", "IEEE", "JULDAY", "JULIAN", "MINGUO", "MMDDYY", "MMSS", "MMYY",
        "MONNAME", "MONTH", "MONYY", "NEGPAREN", "NENGO", "NUMX", "OCTAL", "PD", "PDJULG",
        "PDJULI", "PERCENT", "PIB", "PIBR", "PK", "PVALUE", "QTR", "QTRR", "RB", "ROMAN",
        "S370FF", "S370FIB", "S370FIBU", "S370FPD", "S370FPDU", "S370FPIB", "S370FRB",
        "S370FZD", "S370FZDL", "S370FZDS", "S370FZDT", "S370FZDU", "SSN", "TIME", "TIMEAMPM",
        "TOD", "WEEKDATE", "WEEKDATX", "WEEKDAY", "WORDDATE", "WORDDATX", "WORDF", "WORDS",
        "YEAR", "YEN", "YYMM", "YYMMDD", "YYMON", "YYQ", "YYQR", "Z", "ZD"};
    for (size_t i = 0; i < sizeof(reserved) / sizeof(reserved[0]); i++)
        if (!strcmp(name, reserved[i]))
            return 1;
    return 0;
}

static void cio_xport_print(int rename, const char *text)
{
    if (rename)
        SF_display((char *)text);
    else
        SF_error((char *)text);
}

/* Print export sasxport5's list of names that change (original -> new). */
static void cio_xport_report(int field, int rename, int nvar, char (*original)[301],
                             char (*final)[301], const unsigned char *changed)
{
    /* One line per call: Stata shows at most 80 bytes of each */
    char line[700];
    const char *what = field ? "value label(s)" : "variable(s)";
    if (rename)
        snprintf(line, sizeof(line), "the following %s were renamed in the output file:\n", what);
    else
    {
        snprintf(line, sizeof(line),
                 "the following %s have names that must be changed to fit into .xpt\n", what);
        cio_xport_print(rename, line);
        snprintf(line, sizeof(line), "format:  (suggested renamings shown):\n");
    }
    cio_xport_print(rename, line);
    cio_xport_print(rename, "\n");
    for (int j = 0; j < nvar; j++)
        if (changed[j])
        {
            snprintf(line, sizeof(line), "%32s -> %s\n", original[j], final[j]);
            cio_xport_print(rename, line);
        }
    cio_xport_print(rename, "\n");
    if (!rename)
        cio_xport_print(rename, "specify option rename to save .xpt file with suggested names\n");
}

/* Names as export sasxport5 writes them: upper case and eight bytes. A
   variable that collides takes a numeric suffix (ABCDEFG2); a value-label
   name also loses trailing digits, as a SAS format name cannot end in one
   (LAB1 is LAB), and one that collides takes a letter suffix counting with
   A-J as digits (A, B, ..., J, BA, BB, ...), while a SAS format name becomes
   USER. Without rename, any change other than case and those digits fails
   r(110), variables first, with native's list. */
int cio_xport_names(int nvar, char (*names)[301], char (*sets)[301], int rename)
{
    char (*original)[301] = calloc((size_t)nvar, 301);
    unsigned char *changed = calloc((size_t)nvar, 1);
    if (!original || !changed)
    {
        free(original);
        free(changed);
        return 909;
    }
    int rc = 0;
    for (int field = 0; field < 2 && !rc; field++)
    {
        int nchanged = 0;
        memset(changed, 0, (size_t)nvar);
        for (int j = 0; j < nvar; j++)
        {
            char base[301];
            cio_export_meta(j + 1, field ? "labelset" : "name", original[j], 301);
            char *out = field ? sets[j] : names[j];
            if (field)
            {
                int previous = -1;
                for (int k = 0; k < j; k++)
                    if (!strcmp(original[j], original[k]))
                    {
                        previous = k;
                        break;
                    }
                if (previous >= 0)
                {
                    cio_copy_text(out, 301, sets[previous]);
                    continue;
                }
            }
            if (!*original[j])
            {
                out[0] = 0;
                continue;
            }
            cio_copy_text(base, sizeof(base), original[j]);
            for (char *p = base; *p; p++)
                *p = (char)toupper((unsigned char)*p);
            int change = strlen(base) > 8;
            base[8] = 0;
            for (size_t n = strlen(base); field && n > 1 && isdigit((unsigned char)base[n - 1]);)
                base[--n] = 0;
            cio_copy_text(out, 301, base);
            for (unsigned counter = 0, suffix = 2;;)
            {
                if (field && cio_xport_reserved(out))
                {
                    cio_copy_text(base, sizeof(base), "USER");
                    cio_copy_text(out, 301, base);
                    counter = 0;
                    change = 1;
                    continue;
                }
                int collision = 0;
                for (int k = 0; k < j && !collision; k++)
                    collision = !strcmp(out, field ? sets[k] : names[k]);
                if (!collision)
                    break;
                change = 1;
                char code[24];
                if (field)
                {
                    snprintf(code, sizeof(code), "%u", counter++);
                    for (char *p = code; *p; p++)
                        *p = (char)('A' + (*p - '0'));
                }
                else
                    snprintf(code, sizeof(code), "%u", suffix++);
                snprintf(out, 301, "%.*s%s", (int)(8 - strlen(code)), base, code);
            }
            changed[j] = (unsigned char)change;
            nchanged += change;
        }
        if (nchanged)
        {
            cio_xport_report(field, rename, nvar, original, field ? sets : names, changed);
            if (!rename)
                rc = 110;
        }
    }
    free(original);
    free(changed);
    return rc;
}

/* An export at the variable limit cannot stage ordinary dates in extra
 * variables. Convert those cells as we encode each row. The leap-second
 * boundaries come from the host's Cofd(), in %tC milliseconds. */
typedef struct
{
    int n;
    double ends[256];
} cio_leaps;

static int cio_get_leaps(cio_leaps *leaps)
{
    char list[8192];
    cio_local_text("__cio_leaps", list, sizeof(list));
    char *p = list;
    while (*p)
    {
        char *end;
        double ms = strtod(p, &end);
        if (end == p || leaps->n >= 256 || !isfinite(ms) ||
            (leaps->n && ms <= leaps->ends[leaps->n - 1]))
            return 198;
        leaps->ends[leaps->n++] = ms;
        p = end;
    }
    return leaps->n ? 0 : 198;
}

static double cio_ordinary_date(int unit, double x, const cio_leaps *leaps)
{
    x = floor(x);
    if (unit == 2)
    {
        /* cofC() still converts numeric timestamps outside the calendar
         * display range. Only the period functions impose year bounds. */
        int n = leaps->n;
        while (n && x < leaps->ends[n - 1])
            n--;
        return x - 1000 * n;
    }
    const int periods = unit == 3 ? 12 : unit == 4 ? 4 : unit == 5 ? 52 : 2;
    if (!(x >= -1860 * periods && x < 8040 * periods))
        return SV_missval;
    int year = (int)floor(x / periods);
    int part = (int)x - year * periods;
    if (unit == 5)
        return cio_civil_days(1960 + year, 1, 1) + 7 * part;
    return cio_civil_days(1960 + year, (unsigned)(1 + part * (12 / periods)), 1);
}

/* What encoding a record needs; strings[j] is 1 for str#, 2 for strL */
typedef struct
{
    readstat_writer_t *w;
    readstat_variable_t **vars;
    const int *dates, *strings;
    int nvar, spss, xport, xport8;
    const cio_leaps *leaps;
    size_t stringcap;
} cio_row_writer;

/* Encodes observation i into row (the writer's row_len bytes) through the
 * format's own value writers, as readstat_insert_*() would. Returns a Stata
 * code, with *err the codec's. */
static int cio_encode_row(const cio_row_writer *e, unsigned char *row, int i, char *s, size_t cap,
                          readstat_error_t *err)
{
    const readstat_writer_callbacks_t *call = &e->w->callbacks;
    int rc;
    memset(row, 0, e->w->row_len);
    *err = READSTAT_OK;
    for (int j = 0; j < e->nvar; j++)
    {
        const readstat_variable_t *v = e->vars[j];
        unsigned char *at = row + v->offset;
        if (e->strings[j])
        {
            if (e->strings[j] == 2)
            {
                int length = SF_sdatalen(j + 1, i);
                if (length < 0 || (size_t)length >= cap)
                    return 109;
                if (SF_strldata(j + 1, i, s, (int)cap) != length)
                    return 609;
                s[length] = 0;
            }
            else if ((rc = SF_sdata(j + 1, i, s)))
                return rc;
            *err = call->write_string(at, v, s);
        }
        else
        {
            double x;
            if ((rc = (_stata_)->safevdata(j + 1, i, &x)))
                return rc;
            if (SF_is_missing(x))
            {
                uint64_t bits, base;
                double mv = SV_missval;
                memcpy(&bits, &x, 8);
                memcpy(&base, &mv, 8);
                int n = (int)((bits - base) >> 40);
                *err = n && !e->spss ? call->write_missing_tagged(at, v, (char)('A' + n - 1))
                                     : call->write_missing_number(at, v);
            }
            else
            {
                int date = e->dates[j];
                if (date < 0)
                {
                    date = -date;
                    x = cio_ordinary_date(date, x, e->leaps);
                    if (SF_is_missing(x))
                    {
                        *err = call->write_missing_number(at, v);
                        if (*err != READSTAT_OK)
                            return 0;
                        continue;
                    }
                }
                if (e->spss && date)
                    x = ((date != 2 ? x * 86400000 : x) + 11903760000000.0) / 1000;
                else if (e->xport8 && date && date != 2)
                    x *= 86400000;
                else if (e->xport)
                { /* Transport preserves Stata numeric units. */
                }
                else if (date >= 2)
                    x /= 1000;
                *err = call->write_double(at, v, x);
            }
        }
        if (*err != READSTAT_OK)
            return 0;
    }
    return 0;
}

/* Fixed-width records go straight into the output slot. SAV needs a
 * temporary uncompressed row and a private current_row for its end mark. */
static void cio_stat_encode(const void *writer, const cio_rows *rows, size_t first, size_t count,
                            cio_chunk *chunk)
{
    const cio_row_writer *e = writer;
    const size_t length = e->w->row_len;
    readstat_writer_t copy;
    if (e->spss)
        copy = *e->w;
    char *s = (char *)chunk->scratch + (e->spss ? length : 0);
    for (size_t r = 0; r < count; r++)
    {
        unsigned char *out = chunk->data + chunk->bytes;
        unsigned char *row = e->spss ? chunk->scratch : out;
        chunk->rc = cio_encode_row(e, row, cio_row(rows, first + r), s, e->stringcap, &chunk->err);
        if (chunk->rc || chunk->err != READSTAT_OK)
            return;
        if (e->spss)
        {
            copy.current_row = (int)(first + r);
            chunk->bytes += sav_compress_row(out, row, length, &copy);
        }
        else
            chunk->bytes += length;
    }
}

typedef struct
{
    readstat_writer_t *w;
    int sas;
    readstat_error_t err;
} cio_stat_output;

static int cio_stat_flush(void *out, const cio_chunk *chunk)
{
    cio_stat_output *file = out;
    readstat_writer_t *w = file->w;
    file->err = chunk->err;
    if (file->err == READSTAT_OK)
    {
        if (file->sas)
        {
            /* Only ReadStat knows the SAS7BDAT page boundaries. Advance
             * current_row after each successful write, as readstat_end_row. */
            for (size_t i = 0; i < chunk->bytes; i += w->row_len)
            {
                file->err = w->callbacks.write_row(w, chunk->data + i, w->row_len);
                if (file->err != READSTAT_OK)
                    break;
                w->current_row++;
            }
        }
        else
            file->err = readstat_write_bytes(w, chunk->data, chunk->bytes);
    }
    return file->err == READSTAT_OK ? 0 : 610;
}

int cio_do_export(const char *kind, const char *selection, int rawdates)
{
    if (!strcmp(kind, "shp"))
        return cio_shp_export();
    if (!strcmp(kind, "dbase"))
        return cio_export_dbf(selection);
    char path[4096], replace[10], label[1025];
    ctools_output companions[2] = {{0}};
    ctools_output output;
    memset(&output, 0, sizeof(output));
    cio_local_text("__cio_filename", path, sizeof(path));
    cio_local_text("__cio_replace", replace, sizeof(replace));
    int nvar = cio_export_nvar(selection), rc = 0;
    if (nvar < 1)
        return 102;
    cio_rows rows;
    if ((rc = cio_export_rows(&rows, selection)))
    {
        cio_rows_free(&rows);
        return rc;
    }
    size_t nobs = rows.n;
    if (!nobs && !strcmp(kind, "sasxport5"))
    {
        /* Do not prepare, replace or remove the destination or sidecars.
         * The wrapper handles both legacy zero counts and strict r(2000). */
        cio_rows_free(&rows);
        return cio_local_number("__cio_N", 0);
    }
    cio_leaps leaps = {0};
    readstat_writer_t *w = readstat_writer_init();
    if (!w)
    {
        cio_rows_free(&rows);
        return 909;
    }
    char metacount[40];
    cio_local_text("__cio_nmeta", metacount, sizeof(metacount));
    int nmeta = atoi(metacount);
    if (nmeta < nvar)
        nmeta = nvar;
    char (*names)[301] = calloc((size_t)nmeta, 301), (*sets)[301] = calloc((size_t)nmeta, 301);
    readstat_variable_t **vars = calloc((size_t)nvar, sizeof(*vars));
    int *dates = calloc((size_t)nvar, sizeof(int));
    char *s = NULL;
    int *strings = NULL;
    size_t stringcap = 0, stringneed = 0; /* stringcap is always the real size of s */
    FILE *fp = NULL;
    if (!vars || !dates || !names || !sets)
    {
        rc = 909;
        goto done;
    }
    if (!strcmp(kind, "sasxport5"))
    {
        char rename[8];
        cio_local_text("__cio_rename", rename, sizeof(rename));
        if ((rc = cio_xport_names(nmeta, names, sets, !strcmp(rename, "1"))))
            goto done;
    }
    if (strcmp(kind, "sasxport5"))
        for (int j = 0; j < nmeta; j++)
            cio_export_meta(j + 1, "labelset", sets[j], 301);
    readstat_writer_set_error_handler(w, cio_error_cb);
    readstat_set_data_writer(w, cio_write_cb);
    cio_local_text("__cio_datalabel", label, sizeof(label));
    readstat_writer_set_file_label(w, label);
    char table[40];
    cio_local_text("__cio_table", table, sizeof(table));
    /* Native names a version 5 member after the file and leaves a version 8
     * member as ReadStat's default, DATASET. */
    if (*table && strcmp(kind, "sasxport8"))
    {
        if (!strcmp(kind, "sasxport5"))
            table[8] = 0;
        readstat_writer_set_table_name(w, table);
    }
    if (!strncmp(kind, "sasxport", 8))
        readstat_writer_set_file_format_version(w, !strcmp(kind, "sasxport5") ? 5 : 8);
    else if (!strcmp(kind, "spss"))
        readstat_writer_set_compression(w, READSTAT_COMPRESS_ROWS);
    for (int j = 0; j < nvar; j++)
    {
        char name[301], type[40], format[257], set[301], count[40];
        cio_export_meta(j + 1, "name", name, sizeof(name));
        cio_export_meta(j + 1, "type", type, sizeof(type));
        cio_export_meta(j + 1, "format", format, sizeof(format));
        /* Left justification does not change the date unit. Native SPSS and
         * version 8 exports write the legacy %d format as a plain number, so
         * it is a date in version 5 only. */
        if (format[0] == '%' && format[1] == '-' && format[2] == 't')
            memmove(format + 1, format + 2, strlen(format + 2) + 1);
        cio_export_meta(j + 1, "label", label, sizeof(label));
        if (!strcmp(kind, "sasxport5"))
            cio_copy_text(name, sizeof(name), names[j]);
        int isstr = SF_var_is_string(j + 1), width = isstr ? atoi(type + 3) : 0;
        if (SF_var_is_strl(j + 1))
        {
            width = 1;
            for (size_t r = 0; r < rows.n; r++)
            {
                int i = cio_row(&rows, r);
                if (SF_var_is_binary(j + 1, i))
                {
                    rc = 109;
                    goto done;
                }
                int length = SF_sdatalen(j + 1, i);
                if (length < 0)
                {
                    rc = 109;
                    goto done;
                }
                size_t cap = (size_t)length + 1;
                if (cap > stringcap)
                {
                    char *tmp = realloc(s, cap);
                    if (!tmp)
                    {
                        rc = 909;
                        goto done;
                    }
                    s = tmp;
                    stringcap = cap;
                }
                if (SF_strldata(j + 1, i, s, (int)stringcap) != length)
                {
                    rc = 609;
                    goto done;
                }
                s[length] = 0;
                size_t logical = strlen(s) + (!strcmp(kind, "sasxport8") ? 1 : 0);
                if (logical > INT_MAX)
                {
                    rc = 109;
                    goto done;
                }
                if ((int)logical > width)
                    width = (int)logical;
            }
        }
        if (!strcmp(kind, "sasxport5")) {
            if (isstr && width > 200) {
                SF_error("cexport sasxport5: strings may not exceed 200 bytes\n");
                rc = 459;
                goto done;
            }
            if (!isstr) for (size_t r = 0; r < rows.n; r++) {
                double x;
                if ((rc = (_stata_)->safevdata(j + 1, cio_row(&rows, r), &x))) goto done;
                if (!SF_is_missing(x) && (!isfinite(x) || fabs(x) >= ldexp(1.0, 249) ||
                    (x != 0 && fabs(x) < ldexp(1.0, -260)))) {
                    SF_error("cexport sasxport5: numeric value outside SAS transport range\n");
                    rc = 459;
                    goto done;
                }
            }
        }
        vars[j] = readstat_add_variable(
            w, name, isstr ? READSTAT_TYPE_STRING : READSTAT_TYPE_DOUBLE, (size_t)width);
        if (!vars[j])
        {
            rc = 909;
            goto done;
        }
        readstat_variable_set_label(vars[j], label);
        if (isstr && !strcmp(kind, "sasxport8"))
        {
            char stringformat[80];
            int display = 0;
            sscanf(format, "%%%d", &display);
            if (SF_var_is_strl(j + 1))
                display = 8;
            snprintf(stringformat, sizeof(stringformat), "$%d", display > 0 ? display : 8);
            readstat_variable_set_format(vars[j], stringformat);
        }
        if (!isstr)
        {
            char fmt[80];
            if (!strncmp(format, "%tb", 3) && (!strcmp(kind, "spss") || !strcmp(kind, "sasxport8")))
            {
                char note[160];
                snprintf(note, sizeof(note), "note: %s column %d stores %%tb business dates as "
                         "numeric indexes without the calendar\n", kind, j + 1);
                SF_display(note);
            }
            if (!strncmp(format, "%td", 3) ||
                (!strcmp(kind, "sasxport5") && format[strspn(format, "%-")] == 'd'))
                dates[j] = 1;
            else if (!strncmp(format, "%tc", 3) || !strncmp(format, "%tC", 3))
                dates[j] = 2;
            /* _cio_export passes these periods as the date of their first
             * day; native gives them period formats in these two writers. */
            else if ((!strcmp(kind, "spss") || !strcmp(kind, "sasxport8")) && format[0] == '%' &&
                     format[1] == 't' && format[2] && strchr("mqwh", format[2]))
                dates[j] = format[2] == 'm' ? 3 : format[2] == 'q' ? 4 : format[2] == 'w' ? 5 : 6;
            if (!strcmp(kind, "spss"))
            {
                if (dates[j] == 1 || dates[j] == 6)
                    cio_copy_text(fmt, sizeof(fmt), "DATE11");
                else if (dates[j] == 2)
                    cio_copy_text(fmt, sizeof(fmt), "DATETIME23.2");
                else if (dates[j] >= 3)
                    cio_copy_text(fmt, sizeof(fmt), dates[j] == 3 ? "MOYR8" : dates[j] == 4 ? "QYR8" : "WKYR10");
                else
                {
                    /* Native export sizes from the width without its
                     * left-justification sign, and uses Stata's default
                     * width 9 when the format states none, as %d does. The
                     * decimals follow a period or a decimal comma; comma
                     * formats become COMMA and %e becomes E. */
                    int fw = 0, dec = 0;
                    char sep = 0;
                    sscanf(format + (format[1] == '-' ? 2 : 1), "%d%c%d", &fw, &sep, &dec);
                    if (sep != '.' && sep != ',')
                        dec = 0;
                    if (fw == 0)
                        fw = 9;
                    size_t n = strlen(format);
                    const char *type = n > 1 && format[n - 1] == 'c' ? "COMMA"
                                       : n && format[n - 1] == 'e'   ? "E"
                                                                     : "F";
                    snprintf(fmt, sizeof(fmt), "%s%d.%d", type, fw + 3, dec);
                }
            }
            else
            {
                if (dates[j] == 1 || dates[j] >= 5)
                    cio_copy_text(fmt, sizeof(fmt), "DATE");
                else if (dates[j] == 2)
                    cio_copy_text(fmt, sizeof(fmt), !strcmp(kind, "sasxport5") ? "" : "DATETIME");
                else if (dates[j] >= 3)
                    cio_copy_text(fmt, sizeof(fmt), dates[j] == 3 ? "MONTH" : "QTR");
                else if (!strcmp(kind, "sasxport8"))
                {
                    /* Native's names, without a width: COMMAX for %fc, D for
                     * %f and %gc, E for %e, and BEST for everything else */
                    const size_t n = strlen(format), at = strspn(format, "%-");
                    const char last = n > 1 ? format[n - 1] : 0, prior = n > 1 ? format[n - 2] : 0;
                    cio_copy_text(fmt, sizeof(fmt),
                                  format[at] == 't' || format[at] == 'd' ? "BEST"
                                  : last == 'c' && prior == 'f'          ? "COMMAX"
                                  : last == 'c' || last == 'f'           ? "D"
                                  : last == 'e'                          ? "E"
                                                                         : "BEST");
                }
                else
                    cio_copy_text(fmt, sizeof(fmt), "");
            }
            readstat_variable_set_format(vars[j], fmt);
            if (rawdates && (dates[j] >= 3 || (dates[j] == 2 && format[2] == 'C')))
            {
                if (dates[j] == 2 && !leaps.n && (rc = cio_get_leaps(&leaps)))
                    goto done;
                dates[j] = -dates[j];
            }
        }
        cio_export_meta(j + 1, "labelset", set, sizeof(set));
        cio_export_meta(j + 1, "lcount", count, sizeof(count));
        if (!strcmp(kind, "sasxport5"))
            cio_copy_text(set, sizeof(set), sets[j]);
        if (*set && !strcmp(kind, "sasxport5"))
        {
            for (char *p = set; *p; p++)
                *p = (char)toupper((unsigned char)*p);
            readstat_variable_set_format(vars[j], set);
        }
        if (*set && !strcmp(kind, "spss"))
        {
            readstat_label_set_t *ls = NULL;
            for (long k = 0; k < w->label_sets_count; k++)
                if (!strcmp(w->label_sets[k]->name, set))
                {
                    ls = w->label_sets[k];
                    break;
                }
            int new_set = !ls;
            if (!ls)
                ls = readstat_add_label_set(w, READSTAT_TYPE_DOUBLE, set);
            if (!ls)
            {
                rc = 909;
                goto done;
            }
            readstat_variable_set_label_set(vars[j], ls);
            int n = atoi(count);
            for (int k = 1; new_set && k <= n; k++)
            {
                char key[100], val[64], text[32768];
                snprintf(key, sizeof(key), "__cio_lv_%d_%d", j + 1, k);
                cio_local_text(key, val, sizeof(val));
                snprintf(key, sizeof(key), "__cio_lt_%d_%d", j + 1, k);
                cio_local_text(key, text, sizeof(text));
                if (*val != '.')
                    readstat_label_double_value(ls, strtod(val, NULL), text);
            }
        }
        if (isstr && (size_t)width + 1 > stringneed)
            stringneed = (size_t)width + 1;
    }
    if (stringneed > stringcap)
    {
        char *tmp = realloc(s, stringneed);
        if (!tmp)
        {
            rc = 909;
            goto done;
        }
        s = tmp;
        stringcap = stringneed;
    }
    /* Use a sibling temporary and atomic publish; failed writes never damage
       an existing destination. Never unlink the destination before writing. */
    rc = ctools_output_prepare(&output, path, !strcmp(replace, "1"));
    if (rc)
        goto done;
    fp = ctools_fopen(output.temporary, "wb");
    if (!fp)
    {
        rc = 603;
        goto done;
    }
    readstat_error_t err;
    if (!strcmp(kind, "sas"))
        err = readstat_begin_writing_sas7bdat(w, fp, (long)nobs);
    else if (!strcmp(kind, "spss"))
        err = readstat_begin_writing_sav(w, fp, (long)nobs);
    else
        err = readstat_begin_writing_xport(w, fp, (long)nobs);
    if (err != READSTAT_OK)
        goto codec_error;
    strings = calloc((size_t)nvar, sizeof(int));
    if (!strings)
    {
        rc = 909;
        goto done;
    }
    int strl = 0;
    for (int j = 0; j < nvar; j++)
    {
        strings[j] = !SF_var_is_string(j + 1) ? 0 : SF_var_is_strl(j + 1) ? 2 : 1;
        strl |= strings[j] == 2;
    }
    cio_row_writer encoder = {w, vars, dates, strings, nvar, !strcmp(kind, "spss"),
                              !strncmp(kind, "sasxport", 8), !strcmp(kind, "sasxport8"), &leaps,
                              stringneed ? stringneed : 1};
    /* strL callbacks must stay on the calling thread. */
    if (rows.n && !strl)
    {
        err = readstat_begin_row(w);
        if (err != READSTAT_OK)
            goto codec_error;
        size_t bound = encoder.spss ? sav_compressed_row_bound(w->row_len) : w->row_len;
        size_t scratch = (encoder.spss ? w->row_len : 0) + encoder.stringcap;
        /* The writer's byte and row offsets advance during parallel encoding.
         * Workers copy only this immutable snapshot for SAV compression. */
        readstat_writer_t snapshot = *w;
        encoder.w = &snapshot;
        cio_stat_output file = {w, !encoder.spss && !encoder.xport, READSTAT_OK};
        rc = cio_write_chunks(&rows, bound, scratch, &encoder, cio_stat_encode, &file, cio_stat_flush);
        if ((err = file.err) != READSTAT_OK)
            goto codec_error;
        if (rc)
            goto done;
        w->current_row = (int)rows.n;
    }
    else
        for (size_t r = 0; r < rows.n; r++)
        {
            int i = cio_row(&rows, r);
            if ((i & 4095) == 0 && SF_poll())
            {
                rc = 1;
                goto done;
            }
            if ((err = readstat_begin_row(w)) != READSTAT_OK)
                goto codec_error;
            rc = cio_encode_row(&encoder, w->row, i, s, stringcap, &err);
            if (err != READSTAT_OK)
                goto codec_error;
            if (rc)
                goto done;
            if ((err = readstat_end_row(w)) != READSTAT_OK)
                goto codec_error;
        }
    if ((err = readstat_end_writing(w)) != READSTAT_OK)
        goto codec_error;
    if (fclose(fp))
    {
        fp = NULL;
        rc = 603;
        goto done;
    }
    fp = NULL;
    if (!strcmp(kind, "sasxport5"))
    {
        char xpf[4096];
        cio_local_text("__cio_xpfoutput", xpf, sizeof(xpf));
        if (*xpf && (rc = cio_export_xpf(nmeta, xpf, !strcmp(replace, "1"), sets, &companions[0])))
            goto done;
    }
    char sascode[4096];
    cio_local_text("__cio_sascode", sascode, sizeof(sascode));
    if (*sascode && (rc = cio_export_sascode(nmeta, sets, sascode, kind, !strcmp(replace, "1"), &companions[1])))
        goto done;
    if ((rc = cio_local_number("__cio_N", nobs)))
        goto done;
    ctools_output *outputs[3] = {&output};
    size_t count = 1;
    for (int i = 0; i < 2; i++) if (companions[i].temporary) outputs[count++] = &companions[i];
    rc = ctools_output_commit_group(outputs, count);
    goto done;
codec_error:
    ctools_error("cexport", "%s", readstat_error_message(err));
    rc = err == READSTAT_ERROR_MALLOC ? 909 : 610;
done:
    if (fp)
        fclose(fp);
    ctools_output_cleanup(&output);
    for (int i = 0; i < 2; i++) ctools_output_cleanup(&companions[i]);
    free(s);
    free(strings);
    free(vars);
    free(dates);
    free(names);
    free(sets);
    readstat_writer_free(w);
    cio_rows_free(&rows);
    return rc;
}
