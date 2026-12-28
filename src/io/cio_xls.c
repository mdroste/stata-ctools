#include "cio_internal.h"

#include "formats/excel_address.h"
/* Legacy BIFF Excel input. libxls handles OLE chains, SST continuation, cached
   formula results and both BIFF5/BIFF8. Shared transfer logic stays in cio.c.
 */
#include "vendor/libxls/include/xls.h"
/* Cell records present in the used range (NUMBER, RK, MULRK, FORMULA, text). */
int cio_xls_nonempty(const xlsCell *c)
{
    return c && (c->id == 0x203 || c->id == 0x27e || c->id == 0xbd || c->id == 0x6 ||
                 c->id == 0x206 || (c->str && *c->str && c->id != 0x201));
}
/* A cell record of any kind, BLANK and MULBLANK (formatted blanks) included.
   libxls marks the cells it never read BLANK too, but with format 0, a style
   format that cell records do not use. */
static int cio_xls_present(const xlsCell *c)
{
    return cio_xls_nonempty(c) || (c && c->id == 0x201 && c->xf != 0);
}
/* The worksheet's used range, as native import excel takes it for both the
   import and describe: from the first row and column holding a cell record,
   formatted blanks included, through libxls's last row and column (which
   count ROW records too). *r1 is -1 for a worksheet without cell records. */
void cio_xls_used_range(xlsWorkSheet *ws, int *r0, int *c0, int *r1, int *c1)
{
    *r0 = 65536;
    *c0 = 256;
    *r1 = *c1 = -1;
    for (int r = 0; r <= ws->rows.lastrow; r++)
        for (int c = 0; c <= ws->rows.lastcol; c++)
            if (cio_xls_present(xls_cell(ws, (XLSWORD)r, (XLSWORD)c)))
            {
                if (r < *r0)
                    *r0 = r;
                if (c < *c0)
                    *c0 = c;
                *r1 = r;
            }
    if (*r1 >= 0)
    {
        *r1 = ws->rows.lastrow;
        *c1 = ws->rows.lastcol;
    }
}
/* libxls reports a non-numeric formula result only as text ("bool", "error",
   "" or the string), which cannot be told from a string result with the
   same text. Record each result type from the FORMULA record as it parses. */
typedef struct
{
    XLSWORD row, col;
    XLSBYTE type; /* 0 text, 1 boolean, 2 error, 3 empty text */
} xls_formula_result;
static struct
{
    xls_formula_result *items;
    size_t count, capacity;
    int failed;
} xls_results;
void cio_xls_formula_record(XLSWORD id, XLSWORD len, XLSBYTE *record)
{
    if ((id != XLS_RECORD_FORMULA && id != XLS_RECORD_FORMULA_ALT) || len < sizeof(FORMULA))
        return;
    const FORMULA *f = (const FORMULA *)record;
    if (f->res != 0xffff)
        return;
    if (xls_results.count == xls_results.capacity)
    {
        size_t capacity = xls_results.capacity ? 2 * xls_results.capacity : 256;
        xls_formula_result *items = cio_realloc(xls_results.items, capacity, sizeof(*items));
        if (!items)
        {
            xls_results.failed = 1;
            return;
        }
        xls_results.items = items;
        xls_results.capacity = capacity;
    }
    xls_formula_result *r = &xls_results.items[xls_results.count++];
    r->row = f->row;
    r->col = f->col;
    r->type = f->resid;
}
int cio_xls_result_order(const void *a, const void *b)
{
    const xls_formula_result *x = a, *y = b;
    if (x->row != y->row)
        return x->row < y->row ? -1 : 1;
    return x->col < y->col ? -1 : x->col > y->col;
}
void cio_xls_results_reset(void)
{
    free(xls_results.items);
    memset(&xls_results, 0, sizeof(xls_results));
}
enum
{
    XLS_EMPTY,
    XLS_NUMBER,
    XLS_BOOLEAN,
    XLS_STRING
};
/* Value class of a cell, as native import excel reads it: text formula
   results are strings, TRUE/FALSE are 1/0 (cell->d), and error or empty
   results are missing. */
int cio_xls_class(const xlsCell *c, const char **text)
{
    *text = "";
    if (!c || c->id == 0x201)
        return XLS_EMPTY;
    if (c->id == 0x203 || c->id == 0x27e || c->id == 0xbd || c->id == 0x206)
        return XLS_NUMBER;
    if (c->id == 0x205) /* BOOLERR */
        return c->str && !strcmp(c->str, "bool") ? XLS_BOOLEAN : XLS_EMPTY;
    if (c->id == 0x6 || c->id == 0x406)
    {
        if (c->l != 0xffff)
            return XLS_NUMBER;
        xls_formula_result key = {c->row, c->col, 0}, *found = NULL;
        if (xls_results.count)
            found = bsearch(&key, xls_results.items, xls_results.count, sizeof(key),
                            cio_xls_result_order);
        if (!found || found->type > 1)
            return XLS_EMPTY;
        if (found->type == 1)
            return XLS_BOOLEAN;
    }
    *text = c->str ? c->str : "";
    return **text ? XLS_STRING : XLS_EMPTY;
}
int cio_xls_ref(const char *s, int *row, int *col, const char **end)
{
    int c, r;
    if (!ctools_excel_address(s, 256, 65536, false, &c, &r, end))
        return 198;
    *row = r - 1;
    *col = c - 1;
    return 0;
}
void cio_xls_column_name(int index, char *name)
{
    char rev[12];
    int n = 0;
    index++;
    do
    {
        rev[n++] = (char)('A' + (index - 1) % 26);
        index = (index - 1) / 26;
    } while (index);
    for (int i = 0; i < n; i++)
        name[i] = rev[n - i - 1];
    name[n] = 0;
}
uint8_t cio_xls_native_format(xlsWorkBook *w, const xlsCell *cell)
{
    if (!cell || cell->xf >= w->xfs.count)
        return 0;
    int id = w->xfs.xf[cell->xf].format;
    uint8_t code = cio_excel_format_code(id, NULL);
    if (code)
        return code;
    for (unsigned j = 0; j < w->formats.count; j++)
        if (w->formats.format[j].index == id)
            return cio_excel_format_code(id, w->formats.format[j].value);
    return 0;
}
int cio_scan_xls(cio_dataset *dataset, const char *path)
{
    xls_error_t err;
    int rc = 0;
    char sheet[1024], range[100], first[8], allstring[8], allfmt[80];
    cio_local_text("__cio_sheet", sheet, sizeof(sheet));
    cio_local_text("__cio_cellrange", range, sizeof(range));
    cio_local_text("__cio_firstrow", first, sizeof(first));
    cio_local_text("__cio_allstring", allstring, sizeof(allstring));
    cio_local_text("__cio_allstringfmt", allfmt, sizeof(allfmt));
    xlsWorkBook *w = xls_open_file(path, "UTF-8", &err);
    if (!w)
    {
        ctools_error("cimport", "%s", xls_getError(err));
        return err == LIBXLS_ERROR_MALLOC ? 909 : 603;
    }
    xlsWorkSheet *ws = NULL;
    int which = 0;
    if (*sheet)
    {
        which = -1;
        for (unsigned j = 0; j < w->sheets.count; j++)
            if (!strcmp(sheet, cio_xls_sheet_name(w, j)))
            {
                which = (int)j;
                break;
            }
        if (which < 0)
        {
            rc = 601;
            goto done;
        }
        /* Chart, macro and module sheets hold no worksheet data. */
        if (!cio_xls_is_worksheet(w, (unsigned)which))
        {
            ctools_error("cimport", "%s is not a worksheet", sheet);
            rc = 601;
            goto done;
        }
    }
    else
    {
        /* Without sheet(), the first worksheet; only non-worksheets: no data. */
        while ((unsigned)which < w->sheets.count && !cio_xls_is_worksheet(w, (unsigned)which))
            which++;
        if (w->sheets.count && (unsigned)which == w->sheets.count)
            goto done;
        if (which > 0)
        {
            char firsttab[8];
            cio_local_text("__cio_firsttab", firsttab, sizeof(firsttab));
            if (*firsttab == '1')
                goto done;
            if ((rc = SF_macro_save("___cio_selected_sheet", (char *)cio_xls_sheet_name(w, which))))
                goto done;
        }
    }
    if (!w->sheets.count)
    {
        rc = 610;
        goto done;
    }
    ws = xls_getWorkSheet(w, which);
    if (!ws)
    {
        rc = 909;
        goto done;
    }
    cio_xls_results_reset();
    xls_set_formula_hander(cio_xls_formula_record);
    err = xls_parseWorkSheet(ws);
    xls_set_formula_hander(NULL);
    if (xls_results.failed)
    {
        rc = 909;
        goto done;
    }
    if (err != LIBXLS_OK)
    {
        rc = err == LIBXLS_ERROR_MALLOC ? 909 : 610;
        goto done;
    }
    if (xls_results.count)
        qsort(xls_results.items, xls_results.count, sizeof(xls_formula_result),
              cio_xls_result_order);
    int r0, c0, r1, c1;
    cio_xls_used_range(ws, &r0, &c0, &r1, &c1);
    int used_r1 = r1, used_r0 = r0, used_c0 = c0;
    if (*range)
    {
        const char *end;
        end = range;
        if (*end != ':' && (rc = cio_xls_ref(range, &r0, &c0, &end)))
            goto done;
        if (*end == ':')
        {
            end++;
            if (*end && (rc = cio_xls_ref(end, &r1, &c1, &end)))
                goto done;
        }
        if (*end || r1 < r0 || c1 < c0)
        {
            rc = 198;
            goto done;
        }
        /* Like native, the range must lie within the worksheet's data area. */
        int last_row = used_r1 < 0 ? -1 : ws->rows.lastrow, last_col = used_r1 < 0 ? -1 : ws->rows.lastcol;
        const char *outside = c0 < used_c0 ? "column range in option cellrange();\n    The upper left column is left of the data area in the worksheet."
                              : r0 < used_r0 ? "row range in option cellrange();\n    The upper left row is above the data area in the worksheet."
                              : c0 > last_col ? "column range in option cellrange();\n    The upper left column is right of the data area in the worksheet."
                              : c1 > last_col ? "column range in option cellrange();\n    The lower right column is right of the data area in the worksheet."
                              : r0 > last_row ? "row range in option cellrange();\n    The upper left row is after the data area in the worksheet."
                              : r1 > last_row ? "row range in option cellrange();\n    The lower right row is after the data area in the worksheet."
                                              : NULL;
        if (outside)
        {
            ctools_error("cimport", "invalid %s", outside);
            rc = 198;
            goto done;
        }
    }
    if (r1 < r0 || c1 < c0)
        goto done;
    dataset->nvar = c1 - c0 + 1;
    dataset->cols = calloc((size_t)dataset->nvar, sizeof(cio_column));
    if (!dataset->cols)
    {
        rc = 909;
        goto done;
    }
    int start = r0 + (!strcmp(first, "1"));
    for (int j = 0; j < dataset->nvar; j++)
    {
        cio_column *c = &dataset->cols[j];
        cio_xls_column_name(c0 + j, c->name);
        cio_copy_text(c->excel_column, sizeof(c->excel_column), c->name);
        c->width = 1;
        cio_copy_text(c->format, sizeof(c->format), "%10.0g");
        if (!strcmp(first, "1"))
        {
            xlsCell *h = xls_cell(ws, (XLSWORD)r0, (XLSWORD)(c0 + j));
            const char *text;
            int kind = cio_xls_class(h, &text);
            if (kind == XLS_STRING)
            {
                cio_copy_text(c->name, sizeof(c->name), text);
                cio_copy_text(c->label, sizeof(c->label), text);
            }
            else if (kind == XLS_BOOLEAN)
            {
                cio_copy_text(c->label, sizeof(c->label), h->d != 0 ? "1" : "0");
            }
            else if (kind == XLS_NUMBER && cio_excel_date_kind(cio_xls_native_format(w, h)))
            {
                /* A date-styled heading labels as its date text, as native. */
                char date[100];
                cio_excel_date_text(cio_excel_days(h->d, w->is1904), cio_xls_native_format(w, h), date,
                                    sizeof(date));
                cio_copy_text(c->label, sizeof(c->label), date);
            }
            else if (kind == XLS_NUMBER)
            {
                /* As the XLSX reader: the label is native's number text, not
                 * libxls's "%lf" spelling (formula results included). */
                snprintf(c->label, sizeof(c->label), "%.16g", h->d);
                c->label_numeric = 1;
                c->label_number = h->d;
            }
        }
        cio_excel_column numeric = {0};
        for (int r = start; r <= r1; r++)
        {
            xlsCell *cell = xls_cell(ws, (XLSWORD)r, (XLSWORD)(c0 + j));
            const char *text;
            int kind = cio_xls_class(cell, &text);
            if (kind == XLS_STRING)
                c->is_string = 1;
            else if (kind != XLS_EMPTY)
                cio_excel_column_add(&numeric, cio_xls_native_format(w, cell), kind == XLS_BOOLEAN);
        }
        c->date_kind = numeric.kind;
        cio_copy_text(c->format, sizeof(c->format), cio_excel_column_format(&numeric));
        if (!strcmp(allstring, "1"))
            c->is_string = 1;
        /* Numbers in a string column take allstring()'s format, else native's
           %18.0g text: the ado formats them from the raw values. */
        c->format_numbers = c->is_string && (*allfmt || numeric.count || numeric.booleans);
    }
    if (r1 >= start)
    {
        rc = cio_reserve_rows(dataset, (size_t)(r1 - start + 1));
        if (rc)
            goto done;
        dataset->nobs = (size_t)(r1 - start + 1);
    }
    for (int r = start; r <= r1; r++)
        for (int j = 0; j < dataset->nvar; j++)
        {
            cio_column *c = &dataset->cols[j];
            xlsCell *cell = xls_cell(ws, (XLSWORD)r, (XLSWORD)(c0 + j));
            size_t i = (size_t)(r - start);
            const char *text;
            int kind = cio_xls_class(cell, &text);
            if (c->is_string)
            {
                const char *s = text;
                char numeric[80];
                if (kind == XLS_NUMBER || kind == XLS_BOOLEAN)
                {
                    /* Text keeps each cell's own display format */
                    uint8_t code = cio_xls_native_format(w, cell);
                    int date = kind == XLS_NUMBER ? cio_excel_date_kind(code) : 0;
                    if (!date && cio_excel_number_text(c, i, cell->d, dataset->defer_excel_text))
                        continue;
                    if (date)
                        cio_excel_date_text(cio_excel_days(cell->d, w->is1904), code, numeric,
                                            sizeof(numeric));
                    else
                        snprintf(numeric, sizeof(numeric), "%.16g", cell->d);
                    if (!date && numeric[0] == '0' && numeric[1] == '.')
                        memmove(numeric, numeric + 1, strlen(numeric));
                    else if (!date && numeric[0] == '-' && numeric[1] == '0' && numeric[2] == '.')
                        memmove(numeric + 1, numeric + 2, strlen(numeric + 1));
                    s = numeric;
                }
                size_t n = strlen(s);
                if (n > INT_MAX)
                {
                    rc = 109;
                    goto done;
                }
                c->strings[i] = strdup(s);
                if (!c->strings[i])
                {
                    rc = 909;
                    goto done;
                }
                if ((int)n > c->width)
                    c->width = (int)n;
            }
            else if (kind == XLS_NUMBER || (kind == XLS_BOOLEAN && !c->date_kind))
            {
                /* One unit per column: General serials in a date column convert too;
                   TRUE/FALSE in a date column stay missing, as in native */
                c->numbers[i] = c->date_kind
                                    ? cio_excel_stata_value(cell->d, w->is1904, c->date_kind)
                                    : cell->d;
            }
        }
    for (int j = 0; j < dataset->nvar; j++)
    {
        /* Room for the %18.0g text that replaces each number */
        if (dataset->cols[j].format_numbers && !*allfmt && dataset->cols[j].width < 18)
            dataset->cols[j].width = 18;
        if (dataset->cols[j].is_string)
            cio_import_format(&dataset->cols[j], "xls");
    }
done:
    xls_set_formula_hander(NULL);
    cio_xls_results_reset();
    if (ws)
        xls_close_WS(ws);
    xls_close_WB(w);
    return rc;
}
