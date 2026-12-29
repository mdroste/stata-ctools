#include "cio_internal.h"
#include "cimport/cimport_blob.h"
#include "ctools_cancel.h"
#include <stdatomic.h>

/* The ado stores strL and binary columns. cio_load stores the others. */
static int cio_external(const cio_column *c)
{
    return c->binary || (c->is_string && c->width > 2045);
}

const char *cio_storage(cio_dataset *dataset, cio_column *c, char *out, size_t len)
{
    if (cio_external(c))
        return "strL";
    if (c->is_string)
    {
        snprintf(out, len, "str%d", c->width);
        return out;
    }
    if (c->force_double)
        return "double";
    if (!strcmp(dataset->kind, "sasxport5"))
        return "double";
    /* As native, non-integers are double, even when float holds them. */
    double low = 0, high = 0;
    for (size_t i = 0; i < dataset->nobs; i++)
    {
        double x = c->numbers[i];
        if (SF_is_missing(x))
            continue;
        if (floor(x) != x || x < -2147483647.0 || x > 2147483620.0)
            return "double";
        if (x < low)
            low = x;
        if (x > high)
            high = x;
    }
    if (low >= -127 && high <= 100)
        return "byte";
    if (low >= -32767 && high <= 32740)
        return "int";
    return "long";
}

/* Every column's storage type, side by side, the first time one is asked
 * for: the ado asks for each column in turn (an Excel column twice), and a
 * numeric column's type takes a pass over its values. Nothing changes a
 * scanned column, and a new scan makes new columns. */
static void cio_storage_all(cio_dataset *dataset)
{
    const int split = dataset->nvar > 1 && dataset->nobs >= 4096;
#pragma omp parallel for schedule(dynamic, 1) if (split)
    for (int j = 0; j < dataset->nvar; j++)
    {
        cio_column *c = &dataset->cols[j];
        char s[32];
        if (!c->storage[0])
            cio_copy_text(c->storage, sizeof(c->storage), cio_storage(dataset, c, s, sizeof(s)));
    }
}

int cio_column_info(cio_dataset *dataset, int index)
{
    if (index < 1 || index > dataset->nvar)
        return 198;
    cio_column *c = &dataset->cols[index - 1];
    int rc;
    if (!c->storage[0])
        cio_storage_all(dataset);
    if ((rc = cio_save_number("__cio_numerictext", c->format_numbers)))
        return rc;
    if ((rc = cio_save_number("__cio_external", cio_external(c))))
        return rc;
    if ((rc = cio_save("__cio_excel_column", c->excel_column)))
        return rc;
    if ((rc = cio_save("__cio_name", c->name)))
        return rc;
    if ((rc = cio_save("__cio_type", c->storage)))
        return rc;
    if ((rc = cio_save("__cio_label", c->label)))
        return rc;
    char number[40] = "";
    if (c->label_numeric)
        snprintf(number, sizeof(number), "%.17g", c->label_number);
    if ((rc = cio_save("__cio_labelnumber", number)))
        return rc;
    if ((rc = cio_save("__cio_format", c->format)))
        return rc;
    return cio_save("__cio_labelset", c->labelset);
}

int cio_label_info(cio_dataset *dataset, int index)
{
    if (index < 1 || (size_t)index > dataset->nlabels)
        return 198;
    cio_label *l = &dataset->labels[index - 1];
    char s[40];
    int rc;
    if (SF_is_missing(l->value))
    {
        uint64_t bits, base;
        double v = SV_missval;
        memcpy(&bits, &l->value, 8);
        memcpy(&base, &v, 8);
        int n = (int)((bits - base) >> 40);
        snprintf(s, sizeof(s), n ? ".%c" : ".", n ? 'a' + n - 1 : 0);
    }
    else
        snprintf(s, sizeof(s), "%.17g", l->value);
    if ((rc = cio_save("__cio_labelvalue", s)))
        return rc;
    if ((rc = cio_save("__cio_labeltext", l->text)))
        return rc;
    return cio_save("__cio_labelset", l->set);
}

/* One column of an _cimport_read_blobs block. The destination starts empty.
 * Sparse columns, particularly shape headers, need only their nonempty rows.
 * length is scratch and can be compacted in place. */
static int cio_blob_column(FILE *out, const cio_column *c, size_t start, uint32_t n,
                           uint32_t *length, uint32_t *rows)
{
    uint32_t m = 0;
    for (uint32_t i = 0; i < n; i++)
        if (length[i])
            rows[m++] = i + 1;
    uint32_t mode = !m ? 2 : m <= n / 2 ? 4 : 0;
    if (fwrite(&mode, sizeof(mode), 1, out) != 1)
        return 693;
    if (!m)
        return 0;
    if (mode == 4)
    {
        if (fwrite(&m, sizeof(m), 1, out) != 1 || fwrite(rows, sizeof(*rows), m, out) != m)
            return 693;
        for (uint32_t i = 0; i < m; i++)
            length[i] = length[rows[i] - 1];
        n = m;
    }
    if (fwrite(length, sizeof(*length), n, out) != n)
        return 693;
    for (uint32_t i = 0; i < n; i++)
    {
        if (!length[i])
            continue;
        size_t row = start + (mode == 4 ? rows[i] - 1 : i);
        if (fwrite(c->strings[row], 1, length[i], out) != length[i])
            return 693;
    }
    return 0;
}

/* Keep only a block of lengths and sparse row numbers. The values themselves
 * go straight from the scanner's buffers to the file, including binary NULs.
 * A single oversized row forms a block of its own. */
static int cio_blob_blocks(FILE *out, const cio_dataset *dataset, const cio_column **cols,
                           size_t k, size_t stride, uint32_t *length, uint32_t *rows)
{
    int rc = cimport_blob_header(out, (uint32_t)k, NULL, 0);
    const double region[2] = {0, 0};
    for (size_t start = 0; !rc && start < dataset->nobs;)
    {
        if (ctools_cancel_requested())
            return 1;
        uint64_t bytes = 0;
        uint32_t n = 0;
        while (n < stride && start + n < dataset->nobs)
        {
            for (size_t j = 0; j < k; j++)
            {
                size_t len = cio_blob_size(cols[j], start + n);
                if (len > INT_MAX)
                    return 109;
                length[j * stride + n] = (uint32_t)len;
                bytes += len;
            }
            if (n && bytes > CIMPORT_BLOB_BLOCK_BYTES)
                break;
            n++;
            if (bytes >= CIMPORT_BLOB_BLOCK_BYTES)
                break;
        }
        if (fwrite(&n, sizeof(n), 1, out) != 1 || fwrite(region, sizeof(region), 1, out) != 1)
            return 693;
        for (size_t j = 0; j < k && !rc; j++)
            rc = cio_blob_column(out, cols[j], start, n, length + j * stride, rows);
        start += n;
    }
    return rc;
}

/* A failed temporary file or scratch allocation leaves the cache intact for
 * the per-cell transfer. Break and data errors must reach the caller. */
int cio_blob_file(const cio_dataset *dataset)
{
    size_t k = 0;
    for (int j = 0; j < dataset->nvar; j++)
        k += cio_external(&dataset->cols[j]);
    if (!k || !dataset->nobs)
        return 198;
    char path[4096];
    if (cio_local_text("__cio_blobpath", path, sizeof(path)) || !*path ||
        strlen(path) == sizeof(path) - 1)
        return cio_local_number("__cio_batched", 0);

    /* Limit the length matrix to 1 MiB even for wide datasets. */
    size_t stride = (1u << 20) / sizeof(uint32_t) / k;
    if (stride < 1)
        stride = 1;
    if (stride > CIMPORT_BLOB_BLOCK_ROWS)
        stride = CIMPORT_BLOB_BLOCK_ROWS;
    if (stride > dataset->nobs)
        stride = dataset->nobs;
    const cio_column **cols = cio_realloc(NULL, k, sizeof(*cols));
    uint32_t *length = cio_realloc(NULL, k * stride, sizeof(*length));
    uint32_t *rows = cio_realloc(NULL, stride, sizeof(*rows));
    int rc = 909;
    if (cols && length && rows)
    {
        size_t col = 0;
        for (int j = 0; j < dataset->nvar; j++)
            if (cio_external(&dataset->cols[j]))
                cols[col++] = &dataset->cols[j];
        FILE *out = cimport_open_temporary(path);
        if (out)
        {
            setvbuf(out, NULL, _IOFBF, 1u << 20);
            rc = cio_blob_blocks(out, dataset, cols, k, stride, length, rows);
            if (fclose(out) && !rc)
                rc = 693;
            if (rc)
                ctools_remove(path);
        }
    }
    free(rows);
    free(length);
    free(cols);
    if (rc && rc != 909 && rc != 693)
        return rc;
    return cio_local_number("__cio_batched", !rc);
}

/* Rows per unit of the parallel store. A unit stores its rows of every
 * column in turn, so the rows' records in Stata's observation-major data
 * stay in cache while each column is written. On the 200k-row arm64
 * benchmarks/profiles.do import_spss case, 1024 vs 8192 rows reduced
 * the store from 5.5 to 4.7 ms. At 1M both took about 15 ms. */
#define CIO_STORE_ROWS 1024

int cio_load(cio_dataset *dataset)
{
    if (SF_nvars() != dataset->nvar || SF_nobs() < (int)dataset->nobs)
        return 198;
    for (int j = 0; j < dataset->nvar; j++)
    {
        const cio_column *c = &dataset->cols[j];
        if (!cio_external(c) &&
            (!!SF_var_is_string(j + 1) != c->is_string || SF_var_is_strl(j + 1)))
            return 109;
    }
    const size_t nobs = dataset->nobs, units = (nobs + CIO_STORE_ROWS - 1) / CIO_STORE_ROWS;
    atomic_int failed = 0;
    ctools_cancel_team team = {0};
#pragma omp parallel if (units > 1)
    {
#pragma omp for schedule(dynamic, 1) nowait
        for (size_t u = 0; u < units; u++)
        {
            if (atomic_load(&failed) || ctools_cancel_requested())
                continue;
            size_t i0 = u * CIO_STORE_ROWS;
            size_t i1 = i0 + CIO_STORE_ROWS < nobs ? i0 + CIO_STORE_ROWS : nobs;
            for (int j = 0; j < dataset->nvar; j++)
            {
                const cio_column *c = &dataset->cols[j];
                if (cio_external(c))
                    continue;
                int rc = 0;
                if (c->is_string)
                {
                    for (size_t i = i0; i < i1 && !rc; i++)
                    {
                        /* Deferred Excel slots are already empty after set obs. */
                        if (!c->strings[i] && dataset->defer_excel_text)
                            continue;
                        rc = SF_sstore(j + 1, (int)i + 1, c->strings[i] ? c->strings[i] : "");
                    }
                }
                else
                    for (size_t i = i0; i < i1 && !rc; i++)
                        rc = (_stata_)->safestore(j + 1, (int)i + 1, c->numbers[i]);
                if (rc)
                {
                    int none = 0;
                    atomic_compare_exchange_strong(&failed, &none, rc);
                    break;
                }
            }
        }
        ctools_cancel_wait(&team);
    }
    if (ctools_cancel_requested())
        return 1;
    return atomic_load(&failed);
}
