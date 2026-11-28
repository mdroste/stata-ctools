/*
    ctsfill_stage.c
    The staged copy of the dataset, each value at its storage width

    The staged route empties the dataset and writes it back from this copy,
    so the copy must hold every value exactly and is the command's largest
    allocation. Holding byte, int, long and float values at their own widths
    keeps it no larger than Stata's records (a dataset of byte variables would
    need eight times as much as doubles).

    Missing values keep their code. Stata reads every numeric as a double,
    with . = 2^1023 and .a .. .z above it in steps of 2^(1023-52+40); in a
    narrow slot they take the codes Stata uses for that storage type (byte
    101.., int 32741.., long 2147483621.., float 2^127 in steps of 2^(127-23+11)),
    and they are turned back into the double codes when written.

    Rows are filled a tile at a time: a worker reads one variable for a run
    of observations, then the next variable, so its Stata records and staged
    rows stay in cache.
*/
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "ctools_transport_internal.h"
#include "ctools_release.h"
#include "ctsfill_internal.h"

#define CTSF_STAGE_TILE_BYTES ((size_t)64 * 1024)
#define CTSF_STAGE_TILE_MAX_ROWS 256
#define CTSF_STAGE_TILE_MIN_ROWS 16
#define CTSF_STAGE_CELLS_PER_THREAD 65536

#define CTSF_MISS_D 0x7fe0000000000000ULL /* . as a double */
#define CTSF_MISS_F 0x7f000000u           /* . as a float */

void ctsf_stage_init(ctsf_stage *st)
{
    memset(st, 0, sizeof(*st));
}

void ctsf_stage_free(ctsf_stage *st)
{
    free(st->rows);
    free(st->type);
    free(st->width);
    free(st->offset);
    ctsf_stage_init(st);
}

void ctsf_stage_release(ctsf_stage *st)
{
    ctools_release_later(st->rows);
    st->rows = NULL;
    ctsf_stage_free(st);
}

int ctsf_parse_types(const char *list, size_t nvars, int *type, int *width)
{
    const char *p = list ? list : "";
    int unstageable = 0;
    for (size_t j = 0; j < nvars; j++)
    {
        while (*p == ' ')
            p++;
        const char *e = p;
        while (*e && *e != ' ')
            e++;
        size_t len = (size_t)(e - p);
        if (len == 0)
            return -1;
        width[j] = 0;
        if (len == 4 && !strncmp(p, "byte", 4))
            type[j] = CTSF_TYPE_BYTE;
        else if (len == 3 && !strncmp(p, "int", 3))
            type[j] = CTSF_TYPE_INT;
        else if (len == 4 && !strncmp(p, "long", 4))
            type[j] = CTSF_TYPE_LONG;
        else if (len == 5 && !strncmp(p, "float", 5))
            type[j] = CTSF_TYPE_FLOAT;
        else if (len == 6 && !strncmp(p, "double", 6))
            type[j] = CTSF_TYPE_DOUBLE;
        else if (len > 3 && len <= 7 && !strncmp(p, "str", 3) && p[3] >= '0' && p[3] <= '9')
        {
            int w = 0;
            for (const char *q = p + 3; q < e; q++)
            {
                if (*q < '0' || *q > '9')
                    return -1;
                w = w * 10 + (*q - '0');
            }
            type[j] = CTSF_TYPE_STR;
            width[j] = w;
            /* str2045 values may be longer than a direct read allows */
            if (w < 1 || w >= STATA_STR_MAXLEN)
                unstageable = 1;
        }
        else
        {
            /* strL, or a type this version does not know */
            type[j] = 0;
            unstageable = 1;
        }
        p = e;
    }
    while (*p == ' ')
        p++;
    return *p ? -1 : unstageable;
}

static size_t ctsf_type_bytes(int type, int width)
{
    switch (type)
    {
    case CTSF_TYPE_BYTE:
        return 1;
    case CTSF_TYPE_INT:
        return 2;
    case CTSF_TYPE_LONG:
    case CTSF_TYPE_FLOAT:
        return 4;
    case CTSF_TYPE_DOUBLE:
        return 8;
    default:
        return (size_t)width + 1;
    }
}

static inline int ctsf_miss_code(double d)
{
    uint64_t b;
    memcpy(&b, &d, sizeof(b));
    uint64_t k = b > CTSF_MISS_D ? (b - CTSF_MISS_D) >> 40 : 0;
    return k > 26 ? 26 : (int)k;
}

static inline double ctsf_miss_double(unsigned k)
{
    uint64_t b = CTSF_MISS_D + ((uint64_t)k << 40);
    double d;
    memcpy(&d, &b, sizeof(d));
    return d;
}

/* One numeric value into its slot */
static inline void ctsf_encode(char *slot, int type, double d)
{
    const int miss = !(d < SV_missval);
    switch (type)
    {
    case CTSF_TYPE_BYTE:
    {
        int8_t v = miss ? (int8_t)(101 + ctsf_miss_code(d)) : (int8_t)d;
        memcpy(slot, &v, 1);
        break;
    }
    case CTSF_TYPE_INT:
    {
        int16_t v = miss ? (int16_t)(32741 + ctsf_miss_code(d)) : (int16_t)d;
        memcpy(slot, &v, 2);
        break;
    }
    case CTSF_TYPE_LONG:
    {
        int32_t v = miss ? (int32_t)(2147483621 + ctsf_miss_code(d)) : (int32_t)d;
        memcpy(slot, &v, 4);
        break;
    }
    case CTSF_TYPE_FLOAT:
    {
        if (miss)
        {
            uint32_t b = CTSF_MISS_F + ((uint32_t)ctsf_miss_code(d) << 11);
            memcpy(slot, &b, 4);
        }
        else
        {
            float v = (float)d;
            memcpy(slot, &v, 4);
        }
        break;
    }
    default:
        memcpy(slot, &d, 8);
        break;
    }
}

/* The slot's value as Stata reads it */
static inline double ctsf_decode(const char *slot, int type)
{
    switch (type)
    {
    case CTSF_TYPE_BYTE:
    {
        int8_t v;
        memcpy(&v, slot, 1);
        return v > 100 ? ctsf_miss_double((unsigned)(v - 101)) : (double)v;
    }
    case CTSF_TYPE_INT:
    {
        int16_t v;
        memcpy(&v, slot, 2);
        return v > 32740 ? ctsf_miss_double((unsigned)(v - 32741)) : (double)v;
    }
    case CTSF_TYPE_LONG:
    {
        int32_t v;
        memcpy(&v, slot, 4);
        return v > 2147483620 ? ctsf_miss_double((unsigned)(v - 2147483621)) : (double)v;
    }
    case CTSF_TYPE_FLOAT:
    {
        uint32_t b;
        memcpy(&b, slot, 4);
        if (!(b & 0x80000000u) && b >= CTSF_MISS_F)
            return ctsf_miss_double((b - CTSF_MISS_F) >> 11);
        float v;
        memcpy(&v, slot, 4);
        return (double)v;
    }
    default:
    {
        double d;
        memcpy(&d, slot, 8);
        return d;
    }
    }
}

static size_t ctsf_tile_rows(size_t stride)
{
    size_t rows = CTSF_STAGE_TILE_BYTES / stride;
    if (rows > CTSF_STAGE_TILE_MAX_ROWS)
        rows = CTSF_STAGE_TILE_MAX_ROWS;
    if (rows < CTSF_STAGE_TILE_MIN_ROWS)
        rows = CTSF_STAGE_TILE_MIN_ROWS;
    return rows;
}

static int ctsf_io_threads(size_t nobs, size_t nvars)
{
#ifdef _OPENMP
    size_t cells;
    int threads = ctools_get_max_threads();
    if (threads < 1)
        threads = 1;
    if (ctools_safe_mul_size(nobs, nvars, &cells) == 0 &&
        cells / CTSF_STAGE_CELLS_PER_THREAD < (size_t)threads)
        threads = (int)(cells / CTSF_STAGE_CELLS_PER_THREAD);
    return threads < 1 ? 1 : threads;
#else
    (void)nobs;
    (void)nvars;
    return 1;
#endif
}

static void ctsf_io_share(size_t n, size_t team, size_t tid, size_t *start, size_t *end)
{
    size_t base = n / team, extra = n % team;
    *start = tid * base + (tid < extra ? tid : extra);
    *end = *start + base + (tid < extra);
}

stata_retcode ctsf_stage_load(ctsf_stage *st, const int *type, const int *width, size_t nvars,
                              size_t nobs)
{
    ctsf_stage_init(st);
    if (nvars == 0 || nobs == 0)
        return STATA_ERR_INVALID_INPUT;
    stata_retcode rc = ctools_io_validate_range(1, nobs);
    for (size_t j = 0; j < nvars && !rc; j++)
        rc = ctools_io_validate_variable((int)j + 1, type[j] == CTSF_TYPE_STR);
    if (rc)
        return rc;
    st->type = (int *)malloc(nvars * sizeof(int));
    st->width = (int *)malloc(nvars * sizeof(int));
    st->offset = (size_t *)malloc(nvars * sizeof(size_t));
    if (!st->type || !st->width || !st->offset)
    {
        ctsf_stage_free(st);
        return STATA_ERR_MEMORY;
    }
    /* Widest values first, so that every slot is aligned to its width */
    static const int by_width[] = {CTSF_TYPE_DOUBLE, CTSF_TYPE_LONG, CTSF_TYPE_FLOAT,
                                   CTSF_TYPE_INT, CTSF_TYPE_BYTE, CTSF_TYPE_STR};
    size_t stride = 0;
    for (size_t g = 0; g < sizeof(by_width) / sizeof(by_width[0]); g++)
        for (size_t j = 0; j < nvars; j++)
            if (type[j] == by_width[g])
            {
                st->offset[j] = stride;
                stride += ctsf_type_bytes(type[j], width[j]);
            }
    for (size_t j = 0; j < nvars; j++)
    {
        if (type[j] < CTSF_TYPE_BYTE || type[j] > CTSF_TYPE_STR ||
            (type[j] == CTSF_TYPE_STR && (width[j] < 1 || width[j] >= STATA_STR_MAXLEN)))
        {
            ctsf_stage_free(st);
            return STATA_ERR_UNSUPPORTED_TYPE;
        }
        st->type[j] = type[j];
        st->width[j] = width[j];
    }
    stride = (stride + 7) & ~(size_t)7;
    size_t bytes;
    if (ctools_safe_mul_size(nobs, stride, &bytes) != 0 || bytes > SIZE_MAX - IO_SLOT_GUARD)
    {
        ctsf_stage_free(st);
        return STATA_ERR_MEMORY;
    }
    st->rows = (char *)malloc(bytes + IO_SLOT_GUARD);
    if (!st->rows)
    {
        ctsf_stage_free(st);
        return STATA_ERR_MEMORY;
    }
    st->stride = stride;
    st->nobs = nobs;
    st->nvars = nvars;

    const size_t tile_rows = ctsf_tile_rows(stride);
    const int threads = ctsf_io_threads(nobs, nvars);
    atomic_int error = 0;
    (void)threads;
#pragma omp parallel num_threads(threads) if (threads > 1)
    {
        size_t team = 1, tid = 0, start, end;
#ifdef _OPENMP
        team = (size_t)omp_get_num_threads();
        tid = (size_t)omp_get_thread_num();
#endif
        ctsf_io_share(nobs, team, tid, &start, &end);
        /* a direct string read may run into the guard only at the very end */
        const char *safe_end = st->rows + end * stride + (end == nobs ? IO_SLOT_GUARD : 0);
        for (size_t tile = start; tile < end && !atomic_load(&error); tile += tile_rows)
        {
            const size_t count = end - tile < tile_rows ? end - tile : tile_rows;
            const ST_int obs = (ST_int)(1 + tile);
            for (size_t j = 0; j < nvars; j++)
            {
                const ST_int idx = (ST_int)(j + 1);
                char *slot = st->rows + tile * stride + st->offset[j];
                const int t = st->type[j];
                int io_rc = 0;
                if (t == CTSF_TYPE_STR)
                {
                    ST_IIIS read_fn = (_stata_)->sdata;
                    const size_t w = (size_t)st->width[j];
                    for (size_t i = 0; i < count && !io_rc; i++, slot += stride)
                        io_rc = ctools_io_read_string_slot_direct(read_fn, idx, obs + (ST_int)i,
                                                                  slot, w, safe_end);
                }
                else
                {
                    ST_IIIDp read_fn = IO_VDATA_FN;
                    for (size_t i = 0; i < count; i++, slot += stride)
                    {
                        double d;
                        int read_rc = read_fn(idx, obs + (ST_int)i, &d);
                        if (read_rc)
                        {
                            io_rc = ctools_spi_status(read_rc, STATA_ERR_STATA_READ);
                            break;
                        }
                        ctsf_encode(slot, t, d);
                    }
                }
                if (io_rc)
                {
                    ctools_io_record_io_error(&error, io_rc);
                    break;
                }
            }
        }
    }
    ctools_memory_barrier();
    rc = (stata_retcode)atomic_load(&error);
    if (rc)
    {
        ctsf_stage_free(st);
        return ctools_io_load_status(rc);
    }
    return STATA_OK;
}

stata_retcode ctsf_store_layout(const ctsf_stage *st, const ctsf_plan *plan, int tcol, int pcol,
                                int gen_var)
{
    if (!st || !st->rows || (plan && !plan->src) ||
        (plan && (tcol < 0 || (size_t)tcol >= st->nvars ||
                  st->type[tcol] == CTSF_TYPE_STR ||
                  (pcol >= 0 && ((size_t)pcol >= st->nvars ||
                                 st->type[pcol] == CTSF_TYPE_STR)))))
        return STATA_ERR_INVALID_INPUT;
    const size_t n_out = plan ? plan->nout : st->nobs, nvars = st->nvars, stride = st->stride;
    if (n_out == 0)
        return STATA_OK;
    stata_retcode rc = ctools_io_validate_range(1, n_out);
    for (size_t j = 0; j < nvars && !rc; j++)
        rc = ctools_io_validate_variable((int)j + 1, st->type[j] == CTSF_TYPE_STR);
    if (!rc && gen_var > 0)
        rc = ctools_io_validate_variable(gen_var, 0);
    if (rc)
        return rc;

    /* An added row: missing values (empty strings) but for panel and time,
     * which come from the plan */
    char *blank = NULL;
    if (plan)
    {
        blank = (char *)calloc(1, stride);
        if (!blank)
            return STATA_ERR_MEMORY;
        for (size_t j = 0; j < nvars; j++)
            if (st->type[j] != CTSF_TYPE_STR)
                ctsf_encode(blank + st->offset[j], st->type[j], SV_missval);
    }

    const size_t tile_rows = ctsf_tile_rows(stride);
    const int threads = ctsf_io_threads(n_out, nvars + (gen_var > 0));
    const uint32_t *src = plan ? plan->src : NULL;
    atomic_int error = 0;
    (void)threads;
#pragma omp parallel num_threads(threads) if (threads > 1)
    {
        size_t team = 1, tid = 0, start, end;
#ifdef _OPENMP
        team = (size_t)omp_get_num_threads();
        tid = (size_t)omp_get_thread_num();
#endif
        ctsf_io_share(n_out, team, tid, &start, &end);
        /* The restore writes the staged rows in place and allocates nothing,
         * so that it still works when memory has run out */
        char *buf = plan ? (char *)ctools_safe_malloc2(tile_rows, stride) : NULL;
        size_t *fillk = plan ? (size_t *)malloc(tile_rows * sizeof(size_t)) : NULL;
        if (plan && (!buf || !fillk))
            ctools_io_record_io_error(&error, STATA_ERR_MEMORY);
        for (size_t tile = start; (!plan || (buf && fillk)) && tile < end && !atomic_load(&error);
             tile += tile_rows)
        {
            const size_t count = end - tile < tile_rows ? end - tile : tile_rows;
            const char *base = plan ? buf : st->rows + tile * stride;
            for (size_t i = 0; plan && i < count; i++)
            {
                const uint32_t s = src[tile + i];
#if defined(__GNUC__) || defined(__clang__)
                if (tile + i + 8 < end)
                {
                    const uint32_t ahead = src[tile + i + 8];
                    if (!(ahead & CTSF_FILL_BIT))
                        __builtin_prefetch(st->rows + (size_t)ahead * stride, 0, 0);
                }
#endif
                if (s & CTSF_FILL_BIT)
                {
                    memcpy(buf + i * stride, blank, stride);
                    fillk[i] = s & ~CTSF_FILL_BIT;
                }
                else
                {
                    memcpy(buf + i * stride, st->rows + (size_t)s * stride, stride);
                    fillk[i] = SIZE_MAX;
                }
            }
            const ST_int obs = (ST_int)(1 + tile);
            for (size_t j = 0; j < nvars && !atomic_load(&error); j++)
            {
                const ST_int idx = (ST_int)(j + 1);
                const char *slot = base + st->offset[j];
                const int t = st->type[j];
                int io_rc = 0;
                if (t == CTSF_TYPE_STR)
                {
                    ST_IIIS store_fn = (_stata_)->sstore;
                    for (size_t i = 0; i < count && !io_rc; i++, slot += stride)
                        io_rc = store_fn(idx, obs + (ST_int)i, (char *)slot);
                }
                else
                {
                    ST_IIID store_fn = IO_VSTORE_FN;
                    const double *fill = !plan ? NULL
                                         : (int)j == tcol ? plan->fill_time
                                         : (int)j == pcol ? plan->fill_panel
                                                          : NULL;
                    for (size_t i = 0; i < count && !io_rc; i++, slot += stride)
                    {
                        double d = fill && fillk[i] != SIZE_MAX ? fill[fillk[i]]
                                                                : ctsf_decode(slot, t);
                        io_rc = store_fn(idx, obs + (ST_int)i, d);
                    }
                }
                if (io_rc)
                    ctools_io_record_io_error(&error,
                                              ctools_spi_status(io_rc, STATA_ERR_STATA_WRITE));
            }
            if (plan && gen_var > 0 && !atomic_load(&error))
            {
                ST_IIID store_fn = IO_VSTORE_FN;
                int io_rc = 0;
                for (size_t i = 0; i < count && !io_rc; i++)
                    io_rc = store_fn((ST_int)gen_var, obs + (ST_int)i,
                                     fillk[i] != SIZE_MAX ? 1.0 : 0.0);
                if (io_rc)
                    ctools_io_record_io_error(&error,
                                              ctools_spi_status(io_rc, STATA_ERR_STATA_WRITE));
            }
        }
        free(buf);
        free(fillk);
    }
    free(blank);
    ctools_memory_barrier();
    return ctools_io_store_status((int)atomic_load(&error));
}
