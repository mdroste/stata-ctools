/*
 * creshape_store.c - fill the reshaped dataset.
 *
 * Stata keeps one record per observation, so the cost of a store is set by
 * how often each record is fetched. The writers below follow the staged
 * transport (ctools_rowstage.c): each worker takes a chunk of 16 tiles
 * of result observations at a time and writes every variable of a tile before
 * moving on, so a record stays in cache for all of its variables. A tile
 * gathers its source rows first (one fetch per source row, prefetched),
 * then every pass over it runs at regular strides.
 *
 * Long: result observations (r, l), for source row r in order of i and
 * level l, are consecutive, so a tile is a run of source rows times the
 * levels. Wide: result observation g is one group of i; its cells name the
 * source row of each level.
 *
 * Numeric writes use the checked SPI store (see ctools_transport_internal.h:
 * unchecked stores from several threads corrupt columns).
 */
#include "ctools_transport_internal.h"
#include "ctools_rowstage.h"
#include "creshape_internal.h"
#ifdef _OPENMP
#include <omp.h>
#endif

/* Bytes of Stata records a tile should cover, and its bounds in result
 * observations (the staged transport's measured values). */
#define STORE_TILE_BYTES ((size_t)64 * 1024)
#define STORE_TILE_MAX_ROWS 256
/* Tiles a worker takes at a time as it finishes (cores differ in speed) */
#define STORE_CHUNK_TILES 16
#define STORE_TILE_MIN_ROWS 16
/* SPI calls a worker should have before another worker is worth waking. */
#define STORE_CELLS_PER_THREAD 65536
/* Bytes of a gathered source row fetched ahead of its use. */
#define STORE_PREFETCH_BYTES 2048

static int store_threads(size_t nobs, size_t nvars)
{
#ifdef _OPENMP
    size_t cells;
    int threads = ctools_get_max_threads();
    if (threads < 1)
        threads = 1;
    if (ctools_safe_mul_size(nobs, nvars, &cells) == 0 &&
        cells / STORE_CELLS_PER_THREAD < (size_t)threads)
        threads = (int)(cells / STORE_CELLS_PER_THREAD);
    return threads < 1 ? 1 : threads;
#else
    (void)nobs;
    (void)nvars;
    return 1;
#endif
}

/* Tiles a worker takes at a time: STORE_CHUNK_TILES, fewer when that would
 * leave less than eight chunks a thread (wide records have few tiles). */
static size_t store_chunk_tiles(size_t rows, size_t tile_rows, int threads)
{
    size_t chunk = (rows + tile_rows - 1) / tile_rows / ((size_t)threads * 8);
    return chunk < 1 ? 1 : chunk > STORE_CHUNK_TILES ? STORE_CHUNK_TILES : chunk;
}

/* Result observations per tile, from the width of a result record. */
static size_t store_tile_rows(const creshape_state *st)
{
    size_t bytes = 0;
    for (size_t v = 0; v < st->out_nvars; v++)
    {
        const creshape_out *o = &st->out[v];
        size_t width = 8;
        if (o->is_string)
        {
            width = 32;
            if (o->kind == CRESHAPE_OUT_COPY)
                width = (size_t)st->staged.width[o->col] + 1;
        }
        bytes += width;
    }
    size_t rows = STORE_TILE_BYTES / (bytes ? bytes : 1);
    if (rows > STORE_TILE_MAX_ROWS)
        rows = STORE_TILE_MAX_ROWS;
    if (rows < STORE_TILE_MIN_ROWS)
        rows = STORE_TILE_MIN_ROWS;
    return rows;
}

static inline void store_prefetch(const char *row, size_t stride)
{
#if defined(__GNUC__) || defined(__clang__)
    size_t bytes = stride < STORE_PREFETCH_BYTES ? stride : STORE_PREFETCH_BYTES;
    for (size_t at = 0; at < bytes; at += CACHE_LINE_SIZE)
        __builtin_prefetch(row + at, 0, 0);
#else
    (void)row;
    (void)stride;
#endif
}

/* ------------------------------------------------------------------------
 * Long
 * ------------------------------------------------------------------------ */

static stata_retcode store_long(const creshape_state *st)
{
    const ctools_rowstage *rs = &st->staged;
    const size_t nobs = st->nobs, nlevels = st->nlevels, nvars = st->out_nvars;
    const size_t stride = rs->stride;
    const perm_idx_t *order = st->order;
    size_t tile_in = store_tile_rows(st) / nlevels;
    if (tile_in < 1)
        tile_in = 1;
    const int threads = store_threads(st->out_nobs, nvars);
    const size_t chunk_tiles = store_chunk_tiles(nobs, tile_in, threads);
    const double missing = SV_missval;
    atomic_int error = 0;
    (void)threads;
#pragma omp parallel num_threads(threads) if (threads > 1)
    {
        const char *rows[STORE_TILE_MAX_ROWS];
        ST_IIID vstore = IO_VSTORE_FN;
        ST_IIIS sstore = (_stata_)->sstore;
        char empty[1] = "";
#pragma omp for schedule(dynamic, chunk_tiles)
        for (size_t tile = 0; tile < nobs; tile += tile_in)
        {
            if (atomic_load(&error))
                continue;
            const size_t count = nobs - tile < tile_in ? nobs - tile : tile_in;
            for (size_t i = 0; i < count; i++)
            {
                rows[i] = rs->rows + (order ? (size_t)order[tile + i] : tile + i) * stride;
                if (order)
                    store_prefetch(rows[i], stride);
            }
            const ST_int obs0 = (ST_int)(tile * nlevels) + 1;
            for (size_t v = 0; v < nvars; v++)
            {
                const creshape_out *o = &st->out[v];
                const ST_int idx = (ST_int)v + 1;
                ST_int obs = obs0;
                int io_rc = 0;
                if (o->kind == CRESHAPE_OUT_COPY)
                {
                    const size_t off = rs->offset[o->col];
                    if (!o->is_string)
                    {
                        for (size_t i = 0; i < count && !io_rc; i++)
                        {
                            const double value = *(const double *)(const void *)(rows[i] + off);
                            for (size_t l = 0; l < nlevels && !io_rc; l++)
                                io_rc = vstore(idx, obs++, value);
                        }
                    }
                    else
                    {
                        for (size_t i = 0; i < count && !io_rc; i++)
                            for (size_t l = 0; l < nlevels && !io_rc; l++)
                                io_rc = sstore(idx, obs++, (char *)(uintptr_t)(rows[i] + off));
                    }
                }
                else if (o->kind == CRESHAPE_OUT_J)
                {
                    const creshape_level *levels = st->levels;
                    for (size_t i = 0; i < count && !io_rc; i++)
                        for (size_t l = 0; l < nlevels && !io_rc; l++)
                            io_rc = o->is_string ? sstore(idx, obs++, levels[l].text)
                                                 : vstore(idx, obs++, levels[l].num);
                }
                else
                {
                    const int *cols = st->stubs[o->col].cols;
                    if (!o->is_string)
                    {
                        for (size_t i = 0; i < count && !io_rc; i++)
                            for (size_t l = 0; l < nlevels && !io_rc; l++)
                            {
                                const int c = cols[l];
                                io_rc = vstore(
                                    idx, obs++,
                                    c < 0
                                        ? missing
                                        : *(const double *)(const void *)(rows[i] + rs->offset[c]));
                            }
                    }
                    else
                    {
                        for (size_t i = 0; i < count && !io_rc; i++)
                            for (size_t l = 0; l < nlevels && !io_rc; l++)
                            {
                                const int c = cols[l];
                                io_rc = sstore(
                                    idx, obs++,
                                    c < 0 ? empty : (char *)(uintptr_t)(rows[i] + rs->offset[c]));
                            }
                    }
                }
                if (io_rc)
                {
                    ctools_io_record_io_error(&error,
                                              ctools_spi_status(io_rc, STATA_ERR_STATA_WRITE));
                    break;
                }
            }
        }
    }
    ctools_memory_barrier();
    return ctools_io_store_status((stata_retcode)atomic_load(&error));
}

/* ------------------------------------------------------------------------
 * Wide
 * ------------------------------------------------------------------------ */

static stata_retcode store_wide(const creshape_state *st)
{
    const ctools_rowstage *rs = &st->staged;
    const size_t ngroups = st->ngroups, nlevels = st->nlevels, nvars = st->out_nvars;
    const size_t stride = rs->stride;
    const perm_idx_t *order = st->order, *starts = st->group_start, *cell = st->cell;
    const perm_idx_t *group_row = st->group_row, *group_carry = st->group_carry;
    const int scattered = group_row || st->complete ? st->scattered : order != NULL;
    const size_t tile_rows = store_tile_rows(st);
    const int threads = store_threads(ngroups, nvars);
    const size_t chunk_tiles = store_chunk_tiles(ngroups, tile_rows, threads);
    const double missing = SV_missval;
    atomic_int error = 0;
    (void)threads;
#pragma omp parallel num_threads(threads) if (threads > 1)
    {
        const char *first[STORE_TILE_MAX_ROWS], *carried[STORE_TILE_MAX_ROWS];
        ST_IIID vstore = IO_VSTORE_FN;
        ST_IIIS sstore = (_stata_)->sstore;
        char empty[1] = "";
#pragma omp for schedule(dynamic, chunk_tiles)
        for (size_t tile = 0; tile < ngroups; tile += tile_rows)
        {
            if (atomic_load(&error))
                continue;
            const size_t count = ngroups - tile < tile_rows ? ngroups - tile : tile_rows;
            /* the first row of each group carries i and the constant
             * variables; fetch the rows of the tile's cells ahead */
            for (size_t i = 0; i < count; i++)
            {
                if (st->complete)
                    first[i] = rs->rows + (tile + i) * nlevels * stride;
                else if (group_row)
                    first[i] = rs->rows + (size_t)group_row[tile + i] * stride;
                else
                {
                    const size_t p = starts[tile + i];
                    first[i] = rs->rows + (order ? (size_t)order[p] : p) * stride;
                }
                if (scattered)
                {
                    const perm_idx_t *cells = cell + (tile + i) * nlevels;
                    for (size_t l = 0; l < nlevels; l++)
                        if (cells[l] != CTOOLS_ROW_NONE)
                            store_prefetch(rs->rows + (size_t)cells[l] * stride, stride);
                }
            }
            for (size_t i = 0; group_carry && i < count; i++)
                carried[i] = rs->rows2 + (size_t)group_carry[tile + i] * rs->stride2;
            const ST_int obs0 = (ST_int)tile + 1;
            for (size_t v = 0; v < nvars; v++)
            {
                const creshape_out *o = &st->out[v];
                const ST_int idx = (ST_int)v + 1;
                int io_rc = 0;
                if (o->kind == CRESHAPE_OUT_COPY)
                {
                    const size_t off = rs->offset[o->col];
                    const char *const *from = group_carry && rs->part2[o->col] ? carried : first;
                    if (!o->is_string)
                        for (size_t i = 0; i < count && !io_rc; i++)
                            io_rc = vstore(idx, obs0 + (ST_int)i,
                                           *(const double *)(const void *)(from[i] + off));
                    else
                        for (size_t i = 0; i < count && !io_rc; i++)
                            io_rc =
                                sstore(idx, obs0 + (ST_int)i, (char *)(uintptr_t)(from[i] + off));
                }
                else
                {
                    const size_t off = rs->offset[st->stubs[o->col].long_col];
                    const perm_idx_t *cells =
                        st->complete ? NULL : cell + tile * nlevels + (size_t)o->level;
                    if (st->complete)
                    {
                        const char *slot =
                            rs->rows + (tile * nlevels + (size_t)o->level) * stride + off;
                        for (size_t i = 0; i < count && !io_rc; i++, slot += nlevels * stride)
                            io_rc = o->is_string
                                        ? sstore(idx, obs0 + (ST_int)i, (char *)(uintptr_t)slot)
                                        : vstore(idx, obs0 + (ST_int)i,
                                                 *(const double *)(const void *)slot);
                    }
                    else if (!o->is_string)
                        for (size_t i = 0; i < count && !io_rc; i++, cells += nlevels)
                            io_rc = vstore(
                                idx, obs0 + (ST_int)i,
                                *cells == CTOOLS_ROW_NONE
                                    ? missing
                                    : *(const double *)(const void *)(rs->rows +
                                                                      (size_t)*cells * stride +
                                                                      off));
                    else
                        for (size_t i = 0; i < count && !io_rc; i++, cells += nlevels)
                            io_rc =
                                sstore(idx, obs0 + (ST_int)i,
                                       *cells == CTOOLS_ROW_NONE
                                           ? empty
                                           : (char *)(uintptr_t)(rs->rows +
                                                                 (size_t)*cells * stride + off));
                }
                if (io_rc)
                {
                    ctools_io_record_io_error(&error,
                                              ctools_spi_status(io_rc, STATA_ERR_STATA_WRITE));
                    break;
                }
            }
        }
    }
    ctools_memory_barrier();
    return ctools_io_store_status((stata_retcode)atomic_load(&error));
}

/* ------------------------------------------------------------------------
 * The original data
 * ------------------------------------------------------------------------ */

stata_retcode creshape_put_back(const creshape_state *st)
{
    const ctools_rowstage *rs = &st->staged;
    if (!rs->stride2)
        return ctools_rowstage_store(rs, NULL, st->nobs, 1);
    if (!rs->rows || !st->note)
        return STATA_ERR_INVALID_INPUT;
    stata_retcode rc = ctools_io_validate_range(1, st->nobs);
    for (size_t j = 0; j < rs->nvars && !rc; j++)
        rc = ctools_io_validate_variable(rs->var_idx[j], rs->width[j] > 0);
    if (rc)
        return rc;
    const size_t nobs = st->nobs, chunk_rows = st->chunk_rows;
    const int threads = store_threads(nobs, rs->nvars);
    atomic_int error = 0;
    (void)threads;
#pragma omp parallel num_threads(threads) if (threads > 1)
    {
        const char *part[STORE_TILE_MAX_ROWS]; /* each row's carried values */
        ST_IIID vstore = IO_VSTORE_FN;
        ST_IIIS sstore = (_stata_)->sstore;
#pragma omp for schedule(dynamic)
        for (size_t chunk = 0; chunk < nobs; chunk += chunk_rows)
        {
            const size_t end = nobs - chunk < chunk_rows ? nobs : chunk + chunk_rows;
            size_t next = chunk; /* the place of the next kept part */
            for (size_t tile = chunk; tile < end; tile += STORE_TILE_MAX_ROWS)
            {
                const size_t count =
                    end - tile < STORE_TILE_MAX_ROWS ? end - tile : STORE_TILE_MAX_ROWS;
                for (size_t i = 0; i < count; i++)
                {
                    next += (st->note[tile + i] & CRESHAPE_NOTE_KEPT) != 0;
                    part[i] = rs->rows2 + (next - 1) * rs->stride2;
                }
                for (size_t j = 0; j < rs->nvars && !atomic_load(&error); j++)
                {
                    const ST_int idx = (ST_int)rs->var_idx[j], obs = (ST_int)tile + 1;
                    const char *row = rs->rows + tile * rs->stride;
                    int io_rc = 0;
                    for (size_t i = 0; i < count && !io_rc; i++, row += rs->stride)
                    {
                        const char *slot = (rs->part2[j] ? part[i] : row) + rs->offset[j];
                        io_rc = rs->width[j]
                                    ? sstore(idx, obs + (ST_int)i, (char *)(uintptr_t)slot)
                                    : vstore(idx, obs + (ST_int)i,
                                             *(const double *)(const void *)slot);
                    }
                    if (io_rc)
                        ctools_io_record_io_error(&error,
                                                  ctools_spi_status(io_rc, STATA_ERR_STATA_WRITE));
                }
            }
        }
    }
    ctools_memory_barrier();
    return ctools_io_store_status((stata_retcode)atomic_load(&error));
}

stata_retcode creshape_store(const creshape_state *st)
{
    /* the dataset must be the one this plan described */
    if ((size_t)SF_nvars() != st->out_nvars || (size_t)SF_nobs() != st->out_nobs)
        return STATA_ERR_INVALID_INPUT;
    if (!st->out_nobs || !st->out_nvars)
        return STATA_OK;
    stata_retcode rc = ctools_io_validate_range(1, st->out_nobs);
    for (size_t v = 0; v < st->out_nvars && !rc; v++)
        rc = ctools_io_validate_variable((int)v + 1, st->out[v].is_string);
    if (rc)
        return rc;
    return st->dir == CRESHAPE_LONG ? store_long(st) : store_wide(st);
}
