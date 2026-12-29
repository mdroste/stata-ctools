#include "ctools_transport_internal.h"
#include "ctools_release.h"

/* A numeric column or a contiguous slice. Grouping four SPI reads
 * before the missing-value checks also works for the shorter row tiles.
 * Stop at the first failed read, including in the tail of a tile. */
static inline int ctools_io_read_contiguous(ST_IIIDp read_fn, ST_int idx, size_t first, size_t n,
                                            double *dst, double missing, int *any_missing)
{
    int rc, some = 0;
    size_t i = 0;
    for (; i + 4 <= n; i += 4) {
        const ST_int r = (ST_int)(first + i);
        if ((rc = read_fn(idx, r, dst + i)) ||
            (rc = read_fn(idx, r + 1, dst + i + 1)) ||
            (rc = read_fn(idx, r + 2, dst + i + 2)) ||
            (rc = read_fn(idx, r + 3, dst + i + 3)))
            return ctools_spi_status(rc, STATA_ERR_STATA_READ);
        some |= !(dst[i] < missing) | !(dst[i + 1] < missing) |
                !(dst[i + 2] < missing) | !(dst[i + 3] < missing);
    }
    for (; i < n; i++) {
        rc = read_fn(idx, (ST_int)(first + i), dst + i);
        if (rc) return ctools_spi_status(rc, STATA_ERR_STATA_READ);
        some |= !(dst[i] < missing);
    }
    *any_missing = some;
    return 0;
}

int ctools_io_load_single_variable(stata_variable *var, int var_idx, size_t obs1,
                                 size_t nobs, int is_string, int str_width)
{
    size_t i;

    var->nobs = nobs;

    /* Edge case: if no observations, allocate minimal buffer to avoid NULL pointer issues.
     * This prevents crashes when downstream code assumes data.dbl/data.str is non-NULL
     * after successful load. Allocating 1 element is minimal overhead for safety. */
    if (nobs == 0) {
        if (is_string) {
            var->type = STATA_TYPE_STRING;
            var->str_maxlen = 0;
            var->_arena = NULL;
            /* Preserve the aligned allocation contract even for an empty column. */
            var->data.str = (char **)ctools_cacheline_alloc(sizeof(char *));
            if (var->data.str) var->data.str[0] = NULL;
            if (!var->data.str) return STATA_ERR_MEMORY;
        } else {
            var->type = STATA_TYPE_DOUBLE;
            var->_arena = NULL;
            /* Allocate minimal buffer to avoid NULL */
            var->data.dbl = (double *)ctools_cacheline_alloc(sizeof(double));
            if (!var->data.dbl) return STATA_ERR_MEMORY;
            var->data.dbl[0] = SV_missval;  /* Initialize to missing */
        }
        return 0;  /* Success with empty data */
    }

    if (is_string) {
        /* Storage type is constant for a column throughout the transfer. */
        ST_IIIS read_fn = is_string == IO_LONG_STRING
            ? ctools_io_read_stata_strl : (_stata_)->sdata;
        var->type = STATA_TYPE_STRING;

        /* ---- Flat buffer path: known string width ----
           When the actual Stata variable width is known (e.g. 17 for str17),
           allocate a single contiguous nobs×stride buffer. Read through a
           bounded temporary buffer: ado width hints can be stale. Benefits:
           - No per-string arena reservation
           - Fixed strides for strings
           - Better cache locality for subsequent sort comparisons
           - O(1) cleanup via ctools_string_arena_free wrapper */
        if (str_width > 0 && str_width < STATA_STR_MAXLEN) {
            size_t stride = (size_t)str_width + 1;
            size_t flat_size = nobs * stride;

            /* Overflow and size guard (2 GB cap) */
            if (flat_size / stride == nobs && flat_size <= (2048ULL * 1024 * 1024)) {
                /* Whole guard slots keep the (count, stride) allocation shape. */
                size_t guard_slots = (IO_SLOT_GUARD + stride - 1) / stride;
                char *flat_buf = (char *)calloc(nobs + guard_slots, stride);
                if (flat_buf) {
                    /* Allocate pointer array */
                    size_t str_array_size;
                    if (ctools_safe_mul_size(nobs, sizeof(char *), &str_array_size) != 0) {
                        free(flat_buf);
                        return STATA_ERR_MEMORY;
                    }
                    char **str_ptrs = (char **)ctools_cacheline_alloc(str_array_size);
                    if (!str_ptrs) {
                        free(flat_buf);
                        return STATA_ERR_MEMORY;
                    }

                    /* One worker owns the whole column, so every slot may be
                     * read directly; the guard tail bounds the final rows. */
                    const char *flat_safe_end = flat_buf + (nobs + guard_slots) * stride;
                    for (i = 0; i < nobs; i++) {
                        str_ptrs[i] = flat_buf + i * stride;
                        int read_rc = ctools_io_read_string_slot_direct(read_fn, var_idx, (ST_int)(i + obs1), str_ptrs[i], (size_t)str_width, flat_safe_end);
                        if (read_rc) {
                            ctools_aligned_free(str_ptrs);
                            free(flat_buf);
                            return read_rc;
                        }
                    }

                    /* Wrap flat buffer as a ctools_string_arena for compatible cleanup.
                       stata_data_free checks has_fallback=0 → takes O(1) bulk free path:
                       ctools_string_arena_free does free(base) + free(arena). */
                    ctools_string_arena *arena = (ctools_string_arena *)malloc(sizeof(ctools_string_arena));
                    if (!arena) {
                        ctools_aligned_free(str_ptrs);
                        free(flat_buf);
                        return STATA_ERR_MEMORY;
                    }
                    arena->base = flat_buf;
                    arena->capacity = flat_size;
                    arena->used = flat_size;
                    arena->mode = CTOOLS_STRING_ARENA_NO_FALLBACK;
                    arena->has_fallback = 0;

                    var->str_maxlen = (size_t)str_width;
                    var->data.str = str_ptrs;
                    var->_arena = arena;
                    return 0;
                }
                /* calloc failed — fall through to arena path */
            }
        }

        /* ---- Arena path: width unknown or flat buffer not feasible ---- */
        var->str_maxlen = STATA_STR_MAXLEN;
        var->_arena = NULL;

        /* Allocate pointer array (cache-line aligned, zero-initialized for safe cleanup) */
        size_t str_array_size;
        if (ctools_safe_mul_size(nobs, sizeof(char *), &str_array_size) != 0) {
            return STATA_ERR_MEMORY;  /* Overflow */
        }
        var->data.str = (char **)ctools_cacheline_alloc(str_array_size);
        if (var->data.str == NULL) {
            return STATA_ERR_MEMORY;
        }
        memset(var->data.str, 0, str_array_size);

        char **str_ptr = var->data.str;
        char strbuf[STATA_STR_MAXLEN + 1];

        /* Create arena for all strings - estimate avg 64 bytes per string */
        /* Overflow check: nobs * 64 - skip arena if overflow, rely on strdup fallback */
        ctools_string_arena *arena = NULL;
        if (nobs <= SIZE_MAX / 64) {
            arena = ctools_io_create_private_string_arena(nobs, str_width);
        }
        if (arena != NULL) {
            var->_arena = arena;
        }

        /* Load strings */
        ST_IIIS sdata_fn2 = read_fn;
        for (i = 0; i < nobs; i++) {
            int read_rc = sdata_fn2((ST_int)var_idx, (ST_int)(i + obs1), strbuf);
            if (read_rc) return read_fn == ctools_io_read_stata_strl ? read_rc : ctools_spi_status(read_rc, STATA_ERR_STATA_READ);
            str_ptr[i] = ctools_io_copy_private_string(arena, strbuf);
            if (str_ptr[i] == NULL) {
                /* Cleanup on allocation failure:
                 * - Free fallback strings (not owned by arena)
                 * - Free the string pointer array
                 * - Free the arena itself */
                if (arena != NULL) {
                    for (size_t j = 0; j < i; j++) {
                        if (str_ptr[j] != NULL && !ctools_string_arena_owns(arena, str_ptr[j])) {
                            free(str_ptr[j]);
                        }
                    }
                    ctools_string_arena_free(arena);
                    var->_arena = NULL;
                } else {
                    /* No arena - all strings were strdup'd */
                    for (size_t j = 0; j < i; j++) {
                        free(str_ptr[j]);
                    }
                }
                ctools_aligned_free(var->data.str);
                var->data.str = NULL;
                return STATA_ERR_MEMORY;
            }
        }
    } else {
        /* Numeric variable - use cache-line aligned allocation */
        var->type = STATA_TYPE_DOUBLE;
        var->_arena = NULL;
        size_t dbl_array_size;
        if (ctools_safe_mul_size(nobs, sizeof(double), &dbl_array_size) != 0) {
            return STATA_ERR_MEMORY;  /* Overflow */
        }
        var->data.dbl = (double *)ctools_cacheline_alloc(dbl_array_size);

        if (var->data.dbl == NULL) {
            return STATA_ERR_MEMORY;
        }

        int any_missing;
        int rc = ctools_io_read_contiguous(IO_VDATA_FN, (ST_int)var_idx, obs1, nobs, var->data.dbl,
                                           SV_missval, &any_missing);
        if (rc) return rc;
        var->missing_state = any_missing ? CTOOLS_MISSING_SOME : CTOOLS_MISSING_NONE;
    }

    return 0;
}

void *ctools_io_load_variable_thread(void *arg)
{
    ctools_var_io_args *args = (ctools_var_io_args *)arg;
    args->error = ctools_io_load_single_variable(args->var, args->var_idx, args->obs1,
                                       args->nobs, args->is_string, args->str_width);
    return args->error ? (void *)1 : NULL;
}

void *ctools_io_load_chunk_thread(void *arg)
{
    ctools_io_chunk *a = (ctools_io_chunk *)arg;
    if (atomic_load(a->error)) return NULL;
    double *dst = a->var->data.dbl + a->dest;
    ST_IIIDp fn = IO_VDATA_FN;
    const double missing = SV_missval;
    int any_missing = 0;
    for (size_t i = 0; i < a->count; i++) {
        ST_int obs = a->map ? (ST_int)a->map[a->dest + i] : (ST_int)(a->obs1 + i);
        int io_rc = fn(a->var_idx, obs, dst + i);
        if (io_rc) {
            ctools_io_record_io_error(a->error, ctools_spi_status(io_rc, STATA_ERR_STATA_READ));
            return (void *)1;
        }
        any_missing |= !(dst[i] < missing);
    }
    /* the chunks of a column all store the same value; the caller settles
     * the columns no chunk flagged */
    if (any_missing)
        __atomic_store_n(&a->var->missing_state, CTOOLS_MISSING_SOME, __ATOMIC_RELAXED);
    return NULL;
}

int ctools_io_try_chunked_load(stata_data *data, int *var_indices, size_t nvars,
                            const perm_idx_t *obs_map, size_t nobs,
                            size_t first, stata_retcode *rc_out)
{
    *rc_out = STATA_OK;
    for (size_t j = 0; j < nvars; j++)
        if (SF_var_is_string(var_indices[j])) return 0;
    size_t per_col = ctools_io_chunks_per_column(nvars, nobs, IO_CHUNK_MIN_NUMERIC_ROWS);
    if (nvars < 2 || per_col < 2) return 0;
    ctools_persistent_pool *pool = ctools_get_global_pool();
    if (!pool) return 0;

    size_t total_tasks;
    if (ctools_safe_mul_size(nvars, per_col, &total_tasks) != 0) return 0;
    ctools_io_chunk *chunks = (ctools_io_chunk *)
        ctools_safe_malloc2(total_tasks, sizeof(ctools_io_chunk));
    if (!chunks) { *rc_out = STATA_ERR_MEMORY; return 1; }

    atomic_int error = 0;
    size_t built = 0;
    for (size_t j = 0; j < nvars; j++) {
        stata_variable *var = &data->vars[j];
        var->nobs = nobs;
        var->type = STATA_TYPE_DOUBLE;
        var->_arena = NULL;
        size_t bytes;
        if (ctools_safe_mul_size(nobs, sizeof(double), &bytes) != 0 ||
            !(var->data.dbl = (double *)ctools_cacheline_alloc(bytes))) {
            free(chunks); *rc_out = STATA_ERR_MEMORY; return 1;
        }
        size_t share = nobs / per_col, extra = nobs % per_col;
        size_t dest = 0;
        for (size_t c = 0; c < per_col; c++) {
            size_t count = share + (c < extra);
            ctools_io_chunk *ck = &chunks[built++];
            ck->var = var;
            ck->var_idx = var_indices[j];
            ck->map = obs_map;
            ck->obs1 = obs_map ? 0 : first + dest;
            ck->dest = dest;
            ck->count = count;
            ck->error = &error;
            dest += count;
        }
    }

    /* A batch is queued whole or not at all, so nothing runs after a failure */
    if (ctools_persistent_pool_submit_batch(pool, ctools_io_load_chunk_thread,
                chunks, built, sizeof(ctools_io_chunk)) != 0)
        ctools_io_record_io_error(&error, STATA_ERR_MEMORY);
    else if (ctools_persistent_pool_wait(pool))
        ctools_io_record_io_error(&error, STATA_ERR_MEMORY);
    free(chunks);
    ctools_memory_barrier();
    *rc_out = (stata_retcode)atomic_load(&error);
    for (size_t j = 0; j < nvars && *rc_out == STATA_OK; j++)
        if (data->vars[j].missing_state != CTOOLS_MISSING_SOME)
            data->vars[j].missing_state = CTOOLS_MISSING_NONE;
    return 1;
}

int ctools_io_load_row_parallel(stata_variable *var, int var_idx,
                              perm_idx_t *obs_map, size_t first, size_t n_filtered,
                              int str_width)
{
    int is_string = ctools_io_variable_kind(var_idx);

    if (is_string == IO_LONG_STRING && !obs_map)
        return ctools_io_load_single_variable(var, var_idx, first, n_filtered, is_string, str_width);
    if (is_string == IO_LONG_STRING)
        return ctools_io_load_filtered_variable(var, var_idx, obs_map, n_filtered,
                                      is_string, str_width);

    var->nobs = n_filtered;

    /* Edge case: empty filtered set */
    if (n_filtered == 0) {
        if (is_string) {
            var->type = STATA_TYPE_STRING;
            var->str_maxlen = 0;
            var->_arena = NULL;
            var->data.str = (char **)ctools_cacheline_alloc(sizeof(char *));
            if (var->data.str) var->data.str[0] = NULL;
            return var->data.str ? 0 : -1;
        } else {
            var->type = STATA_TYPE_DOUBLE;
            var->_arena = NULL;
            var->data.dbl = (double *)ctools_cacheline_alloc(sizeof(double));
            if (!var->data.dbl) return STATA_ERR_MEMORY;
            var->data.dbl[0] = SV_missval;
            return 0;
        }
    }

    if (is_string) {
        /* Storage type is constant for a column throughout the transfer. */
        ST_IIIS read_fn = (_stata_)->sdata;
        var->type = STATA_TYPE_STRING;
        var->str_maxlen = STATA_STR_MAXLEN;
        var->_arena = NULL;

        size_t str_array_size;
        if (ctools_safe_mul_size(n_filtered, sizeof(char *), &str_array_size) != 0) {
            return STATA_ERR_MEMORY;
        }
        var->data.str = (char **)ctools_cacheline_alloc(str_array_size);
        if (var->data.str == NULL) return STATA_ERR_MEMORY;
        memset(var->data.str, 0, str_array_size);

        /* Fast path: flat buffer when string width is known */
        int used_flat_buffer = 0;
        if (str_width > 0 && str_width < STATA_STR_MAXLEN) {
            size_t stride = (size_t)str_width + 1;
            size_t flat_size;
            /* Same 2 GB cap as the single-variable and tile paths: larger
               columns take the packed arena below. */
            if (ctools_safe_mul_size(n_filtered, stride, &flat_size) == 0 &&
                flat_size <= (2048ULL * 1024 * 1024)) {
                size_t guard_slots = (IO_SLOT_GUARD + stride - 1) / stride;
                char *flat_buf = n_filtered <= SIZE_MAX / stride - guard_slots
                    ? (char *)calloc(n_filtered + guard_slots, stride) : NULL;
                if (flat_buf != NULL) {
                    atomic_int load_error = 0;
                    const size_t chunk_rows = (size_t)IO_LOAD_TILE_ROWS * IO_LOAD_CHUNK_TILES;
                    const size_t nchunks = 1 + (n_filtered - 1) / chunk_rows;
                    #pragma omp parallel for schedule(dynamic, 1) if(n_filtered >= MIN_OBS_PER_THREAD * 2)
                    for (size_t c = 0; c < nchunks; c++) {
                        const size_t start = c * chunk_rows;
                        const size_t stop = n_filtered - start < chunk_rows ? n_filtered : start + chunk_rows;
                        /* Chunks go to any worker; only the final one extends
                         * into the guard tail. */
                        const char *region_end = flat_buf + stop * stride
                            + (stop == n_filtered ? guard_slots * stride : 0);
                        for (size_t i = start; i < stop; i++) {
                            if (atomic_load(&load_error)) break;
                            char *slot = flat_buf + i * stride;
                            int read_rc = ctools_io_read_string_slot_direct(read_fn, var_idx,
                                (ST_int)ctools_stream_obs(obs_map, first, i), slot, (size_t)str_width, region_end);
                            ctools_io_record_io_error(&load_error, read_rc);
                            var->data.str[i] = slot;
                        }
                    }

                    if (atomic_load(&load_error)) {
                        free(flat_buf);
                        ctools_aligned_free(var->data.str);
                        var->data.str = NULL;
                        return atomic_load(&load_error);
                    }

                    /* Wrap flat buffer as arena for compatible cleanup */
                    ctools_string_arena *wrapper = (ctools_string_arena *)calloc(1, sizeof(ctools_string_arena));
                    if (wrapper != NULL) {
                        wrapper->base = flat_buf;
                        wrapper->capacity = flat_size;
                        wrapper->used = flat_size;
                        wrapper->has_fallback = 0;
                        var->_arena = wrapper;
                        used_flat_buffer = 1;
                    } else {
                        free(flat_buf);
                        ctools_aligned_free(var->data.str);
                        var->data.str = NULL;
                        return STATA_ERR_MEMORY;
                    }
                }
            }
        }

        if (!used_flat_buffer) {
            /* Fallback: arena with per-thread slabs */
            ctools_string_arena *arena = NULL;
            if (n_filtered <= SIZE_MAX / 64) {
                arena = ctools_io_create_private_string_arena(n_filtered, str_width);
            }
            if (arena != NULL) {
                var->_arena = arena;
            }

            atomic_int load_error = 0;

            #pragma omp parallel if(n_filtered >= MIN_OBS_PER_THREAD * 2)
            {
                /* Partition arena into per-thread slabs */
                char *slab_ptr = NULL;
                char *slab_end = NULL;
                if (arena != NULL) {
                    int nthreads = 1;
                    int tid = 0;
                    #ifdef _OPENMP
                    nthreads = omp_get_num_threads();
                    tid = omp_get_thread_num();
                    #endif
                    size_t slab_size = arena->capacity / (size_t)nthreads;
                    slab_ptr = arena->base + (size_t)tid * slab_size;
                    slab_end = (tid == nthreads - 1)
                        ? arena->base + arena->capacity
                        : slab_ptr + slab_size;
                }

                ST_IIIS sdata_fn2 = read_fn;
                #pragma omp for schedule(static)
                for (size_t i = 0; i < n_filtered; i++) {
                    if (atomic_load(&load_error)) continue;
                    char strbuf[STATA_STR_MAXLEN + 1];
                    int read_rc = sdata_fn2((ST_int)var_idx, (ST_int)ctools_stream_obs(obs_map, first, i), strbuf);
                    if (read_rc) {
                        ctools_io_record_io_error(&load_error, ctools_spi_status(read_rc, STATA_ERR_STATA_READ));
                        continue;
                    }
                    size_t len = strlen(strbuf) + 1;

                    char *s;
                    if (slab_ptr != NULL && slab_ptr + len <= slab_end) {
                        memcpy(slab_ptr, strbuf, len);
                        s = slab_ptr;
                        slab_ptr += len;
                    } else {
                        s = strdup(strbuf);
                        if (arena != NULL) ARENA_ATOMIC_STORE_INT(&arena->has_fallback, 1);
                        if (s == NULL) {
                            ctools_io_record_io_error(&load_error, STATA_ERR_MEMORY);
                            continue;
                        }
                    }
                    var->data.str[i] = s;
                }

                #pragma omp single
                {
                    if (arena != NULL) arena->used = arena->capacity;
                }
            }

            if (atomic_load(&load_error)) {
                /* Cleanup: free fallback strings, arena, pointer array */
                if (arena != NULL) {
                    for (size_t j = 0; j < n_filtered; j++) {
                        if (var->data.str[j] != NULL &&
                            !ctools_string_arena_owns(arena, var->data.str[j])) {
                            free(var->data.str[j]);
                        }
                    }
                    ctools_string_arena_free(arena);
                    var->_arena = NULL;
                } else {
                    for (size_t j = 0; j < n_filtered; j++) {
                        free(var->data.str[j]);
                    }
                }
                ctools_aligned_free(var->data.str);
                var->data.str = NULL;
                return atomic_load(&load_error);
            }
        }
    } else {
        /* Numeric variable */
        var->type = STATA_TYPE_DOUBLE;
        var->_arena = NULL;

        size_t dbl_array_size;
        if (ctools_safe_mul_size(n_filtered, sizeof(double), &dbl_array_size) != 0) {
            return STATA_ERR_MEMORY;
        }
        var->data.dbl = (double *)ctools_cacheline_alloc(dbl_array_size);
        if (var->data.dbl == NULL) return STATA_ERR_MEMORY;

        double * restrict dbl_ptr = var->data.dbl;

        /* Cache SPI function pointer — avoid reloading _stata_ per iteration */
        ST_IIIDp vdata_fn = IO_VDATA_FN;
        atomic_int load_error = 0;
        const double missing = SV_missval;
        int any_missing = 0;
        #pragma omp parallel for schedule(dynamic, IO_LOAD_TILE_ROWS * IO_LOAD_CHUNK_TILES) reduction(| : any_missing) if(n_filtered >= MIN_OBS_PER_THREAD * 2)
        for (size_t i = 0; i < n_filtered; i++) {
            { int io_rc = vdata_fn((ST_int)var_idx, (ST_int)ctools_stream_obs(obs_map, first, i), &dbl_ptr[i]); if (io_rc) ctools_io_record_io_error(&load_error, ctools_spi_status(io_rc, STATA_ERR_STATA_READ)); }
            any_missing |= !(dbl_ptr[i] < missing);
        }
        if (!atomic_load(&load_error))
            var->missing_state = any_missing ? CTOOLS_MISSING_SOME : CTOOLS_MISSING_NONE;
        return atomic_load(&load_error);
    }

    return 0;
}

void ctools_filtered_data_init(ctools_filtered_data *fd)
{
    if (fd == NULL) return;
    stata_data_init(&fd->data);
    fd->obs_map = NULL;
    fd->n_range = 0;
    fd->was_filtered = 0;
}

void ctools_filtered_data_free(ctools_filtered_data *fd)
{
    if (fd == NULL) return;
    stata_data_free(&fd->data);
    if (fd->obs_map != NULL) {
        ctools_aligned_free(fd->obs_map);
        fd->obs_map = NULL;
    }
    fd->n_range = 0;
    fd->was_filtered = 0;
}

static void filtered_data_release_held(void *held)
{
    ctools_filtered_data_free((ctools_filtered_data *)held);
    free(held);
}

void ctools_filtered_data_release(ctools_filtered_data *fd)
{
    if (fd == NULL) return;
    ctools_filtered_data *held = NULL;
    /* outside a session nothing is allocated here: the same frees as before */
    if (ctools_release_active()) held = (ctools_filtered_data *)malloc(sizeof(*held));
    if (held == NULL) {
        ctools_filtered_data_free(fd);
        return;
    }
    *held = *fd;
    ctools_filtered_data_init(fd);
    ctools_release_later_call(filtered_data_release_held, held);
}

int ctools_io_load_filtered_variable(stata_variable *var, int var_idx,
                                   perm_idx_t *obs_map, size_t n_filtered,
                                   int is_string, int str_width)
{
    size_t i;

    var->nobs = n_filtered;

    /* Edge case: empty filtered set */
    if (n_filtered == 0) {
        if (is_string) {
            var->type = STATA_TYPE_STRING;
            var->str_maxlen = 0;
            var->_arena = NULL;
            var->data.str = (char **)ctools_cacheline_alloc(sizeof(char *));
            if (var->data.str) var->data.str[0] = NULL;
            if (!var->data.str) return STATA_ERR_MEMORY;
        } else {
            var->type = STATA_TYPE_DOUBLE;
            var->_arena = NULL;
            var->data.dbl = (double *)ctools_cacheline_alloc(sizeof(double));
            if (!var->data.dbl) return STATA_ERR_MEMORY;
            var->data.dbl[0] = SV_missval;
        }
        return 0;
    }

    if (is_string) {
        /* Storage type is constant for a column throughout the transfer. */
        ST_IIIS read_fn = is_string == IO_LONG_STRING
            ? ctools_io_read_stata_strl : (_stata_)->sdata;
        var->type = STATA_TYPE_STRING;

        /* ---- Flat buffer path: known string width ---- */
        if (str_width > 0 && str_width < STATA_STR_MAXLEN) {
            size_t stride = (size_t)str_width + 1;
            size_t flat_size = n_filtered * stride;

            if (flat_size / stride == n_filtered && flat_size <= (2048ULL * 1024 * 1024)) {
                size_t guard_slots = (IO_SLOT_GUARD + stride - 1) / stride;
                char *flat_buf = (char *)calloc(n_filtered + guard_slots, stride);
                if (flat_buf) {
                    size_t str_array_size;
                    if (ctools_safe_mul_size(n_filtered, sizeof(char *), &str_array_size) != 0) {
                        free(flat_buf);
                        return STATA_ERR_MEMORY;
                    }
                    char **str_ptrs = (char **)ctools_cacheline_alloc(str_array_size);
                    if (!str_ptrs) {
                        free(flat_buf);
                        return STATA_ERR_MEMORY;
                    }

                    const char *flat_safe_end = flat_buf + (n_filtered + guard_slots) * stride;
                    for (i = 0; i < n_filtered; i++) {
                        str_ptrs[i] = flat_buf + i * stride;
                        int read_rc = ctools_io_read_string_slot_direct(read_fn, var_idx, (ST_int)obs_map[i], str_ptrs[i], (size_t)str_width, flat_safe_end);
                        if (read_rc) {
                            ctools_aligned_free(str_ptrs);
                            free(flat_buf);
                            return read_rc;
                        }
                    }

                    ctools_string_arena *arena = (ctools_string_arena *)malloc(sizeof(ctools_string_arena));
                    if (!arena) {
                        ctools_aligned_free(str_ptrs);
                        free(flat_buf);
                        return STATA_ERR_MEMORY;
                    }
                    arena->base = flat_buf;
                    arena->capacity = flat_size;
                    arena->used = flat_size;
                    arena->mode = CTOOLS_STRING_ARENA_NO_FALLBACK;
                    arena->has_fallback = 0;

                    var->str_maxlen = (size_t)str_width;
                    var->data.str = str_ptrs;
                    var->_arena = arena;
                    return 0;
                }
            }
        }

        /* ---- Arena path: width unknown or flat buffer not feasible ---- */
        var->str_maxlen = STATA_STR_MAXLEN;
        var->_arena = NULL;

        /* Allocate pointer array */
        size_t str_array_size;
        if (ctools_safe_mul_size(n_filtered, sizeof(char *), &str_array_size) != 0) {
            return STATA_ERR_MEMORY;
        }
        var->data.str = (char **)ctools_cacheline_alloc(str_array_size);
        if (var->data.str == NULL) {
            return STATA_ERR_MEMORY;
        }
        memset(var->data.str, 0, str_array_size);

        char **str_ptr = var->data.str;
        char strbuf[STATA_STR_MAXLEN + 1];

        /* Create arena for string storage */
        ctools_string_arena *arena = NULL;
        if (n_filtered <= SIZE_MAX / 64) {
            arena = ctools_io_create_private_string_arena(n_filtered, str_width);
        }
        if (arena != NULL) {
            var->_arena = arena;
        }

        /* Load strings using obs_map */
        ST_IIIS sdata_fn3 = read_fn;
        for (i = 0; i < n_filtered; i++) {
            int read_rc = sdata_fn3((ST_int)var_idx, (ST_int)obs_map[i], strbuf);
            if (read_rc) return read_fn == ctools_io_read_stata_strl ? read_rc : ctools_spi_status(read_rc, STATA_ERR_STATA_READ);
            str_ptr[i] = ctools_io_copy_private_string(arena, strbuf);
            if (str_ptr[i] == NULL) {
                /* Cleanup on failure */
                if (arena != NULL) {
                    for (size_t j = 0; j < i; j++) {
                        if (str_ptr[j] != NULL && !ctools_string_arena_owns(arena, str_ptr[j])) {
                            free(str_ptr[j]);
                        }
                    }
                    ctools_string_arena_free(arena);
                    var->_arena = NULL;
                } else {
                    for (size_t j = 0; j < i; j++) {
                        free(str_ptr[j]);
                    }
                }
                ctools_aligned_free(var->data.str);
                var->data.str = NULL;
                return STATA_ERR_MEMORY;
            }
        }
    } else {
        /* Numeric variable */
        var->type = STATA_TYPE_DOUBLE;
        var->_arena = NULL;

        size_t dbl_array_size;
        if (ctools_safe_mul_size(n_filtered, sizeof(double), &dbl_array_size) != 0) {
            return STATA_ERR_MEMORY;
        }
        var->data.dbl = (double *)ctools_cacheline_alloc(dbl_array_size);
        if (var->data.dbl == NULL) {
            return STATA_ERR_MEMORY;
        }

        double * restrict dbl_ptr = var->data.dbl;

        /* Cache SPI function pointer — avoid reloading _stata_ per iteration */
        ST_IIIDp vdata_fn = IO_VDATA_FN;
        const double missing = SV_missval;
        int any_missing = 0;
        /* Load using obs_map - obs_map contains 1-based Stata obs numbers */
        for (i = 0; i + 4 <= n_filtered; i += 4) {
            { int io_rc = vdata_fn((ST_int)var_idx, (ST_int)obs_map[i + 0], &dbl_ptr[i + 0]); if (io_rc) return ctools_spi_status(io_rc, STATA_ERR_STATA_READ); }
            { int io_rc = vdata_fn((ST_int)var_idx, (ST_int)obs_map[i + 1], &dbl_ptr[i + 1]); if (io_rc) return ctools_spi_status(io_rc, STATA_ERR_STATA_READ); }
            { int io_rc = vdata_fn((ST_int)var_idx, (ST_int)obs_map[i + 2], &dbl_ptr[i + 2]); if (io_rc) return ctools_spi_status(io_rc, STATA_ERR_STATA_READ); }
            { int io_rc = vdata_fn((ST_int)var_idx, (ST_int)obs_map[i + 3], &dbl_ptr[i + 3]); if (io_rc) return ctools_spi_status(io_rc, STATA_ERR_STATA_READ); }
            any_missing |= !(dbl_ptr[i] < missing) | !(dbl_ptr[i + 1] < missing) |
                           !(dbl_ptr[i + 2] < missing) | !(dbl_ptr[i + 3] < missing);
        }
        for (; i < n_filtered; i++) {
            { int io_rc = vdata_fn((ST_int)var_idx, (ST_int)obs_map[i + 0], &dbl_ptr[i + 0]); if (io_rc) return ctools_spi_status(io_rc, STATA_ERR_STATA_READ); }
            any_missing |= !(dbl_ptr[i] < missing);
        }
        var->missing_state = any_missing ? CTOOLS_MISSING_SOME : CTOOLS_MISSING_NONE;
    }

    return 0;
}

void *ctools_io_load_filtered_variable_thread(void *arg)
{
    filtered_var_io_args *args = (filtered_var_io_args *)arg;
    args->error = ctools_io_load_filtered_variable(args->var, args->var_idx, args->obs_map,
                                         args->n_filtered, args->is_string, args->str_width);
    return args->error ? (void *)1 : NULL;
}

/* CTOOLS_LOAD_FILL_MARKER for the loads that do not take row tiles */
static int ctools_io_fill_marker(ST_int marker, const perm_idx_t *map, size_t n)
{
    atomic_int error = 0;
    #pragma omp parallel for schedule(dynamic, IO_LOAD_TILE_ROWS * IO_LOAD_CHUNK_TILES) if (n >= MIN_OBS_PER_THREAD * 2)
    for (size_t i = 0; i < n; i++) {
        int rc = IO_VSTORE_FN(marker, (ST_int)map[i], 1.0);
        if (rc) ctools_io_record_io_error(&error, ctools_spi_status(rc, STATA_ERR_STATA_WRITE));
    }
    return atomic_load(&error);
}

int ctools_io_load_tiled_variables(stata_data *data, int *indices,
                                 const perm_idx_t *map, size_t first, const int *widths, ST_int fill)
{
    const size_t n = data->nobs, k = data->nvars;
    for (size_t j = 0; j < k; j++) {
        stata_variable *v = data->vars + j;
        int idx = indices[j];
        v->nobs = n;
        if (SF_var_is_string(idx)) {
            size_t stride = (size_t)widths[idx - 1] + 1;
            v->type = STATA_TYPE_STRING;
            v->str_maxlen = stride - 1;
            v->data.str = (char **)ctools_safe_cacheline_alloc2(n, sizeof(char *));
            if (!v->data.str) return STATA_ERR_MEMORY;
            memset(v->data.str, 0, n * sizeof(char *));
            ctools_string_arena *arena = calloc(1, sizeof(*arena));
            if (!arena) return STATA_ERR_MEMORY;
            v->_arena = arena;
            arena->base = calloc(n + (IO_SLOT_GUARD + stride - 1) / stride, stride);
            if (!arena->base) return STATA_ERR_MEMORY;
            arena->capacity = arena->used = n * stride;
            arena->mode = CTOOLS_STRING_ARENA_NO_FALLBACK;
        } else {
            v->type = STATA_TYPE_DOUBLE;
            v->data.dbl = ctools_safe_cacheline_alloc2(n, sizeof(double));
            if (!v->data.dbl) return STATA_ERR_MEMORY;
        }
    }
    atomic_int error = 0;
    const double missing = SV_missval;
    #pragma omp parallel for schedule(dynamic, IO_LOAD_CHUNK_TILES)
    for (size_t tile = 0; tile < n; tile += IO_LOAD_TILE_ROWS) {
        size_t end = tile + IO_LOAD_TILE_ROWS;
        if (end > n) end = n;
        /* CTOOLS_LOAD_FILL_MARKER, before the tile's reads: the stores bring
         * the records in and the reads find them (filling after the reads
         * cost 5-15 ms more of a 10M-row load) */
        for (size_t i = tile; fill && i < end; i++) {
            int rc = IO_VSTORE_FN(fill, (ST_int)ctools_stream_obs(map, first, i), 1.0);
            if (rc) {
                ctools_io_record_io_error(&error, ctools_spi_status(rc, STATA_ERR_STATA_WRITE));
                break;
            }
        }
        for (size_t j = 0; j < k; j++) {
            stata_variable *v = data->vars + j;
            ST_int idx = indices[j];
            if (v->type == STATA_TYPE_DOUBLE) {
                ST_IIIDp read_fn = IO_VDATA_FN;
                int any_missing = 0;
                double *dst = v->data.dbl;
                if (!map) {
                    int rc = ctools_io_read_contiguous(read_fn, idx, first + tile, end - tile,
                                                       dst + tile, missing, &any_missing);
                    if (rc) ctools_io_record_io_error(&error, rc);
                } else {
                    for (size_t i = tile; i < end; i++) {
                        int rc = read_fn(idx, (ST_int)map[i], dst + i);
                        if (rc) {
                            ctools_io_record_io_error(&error, ctools_spi_status(rc, STATA_ERR_STATA_READ));
                            break;
                        }
                        any_missing |= !(dst[i] < missing);
                    }
                }
                /* the tiles of a column all store the same value */
                if (any_missing)
                    __atomic_store_n(&v->missing_state, CTOOLS_MISSING_SOME, __ATOMIC_RELAXED);
            } else {
                ctools_string_arena *arena = v->_arena;
                size_t stride = v->str_maxlen + 1;
                ST_IIIS read_fn = (_stata_)->sdata;
                /* Tiles may belong to different workers, so direct reads are
                 * bounded by this tile; the guard tail covers the last one. */
                const char *tile_safe_end = arena->base + end * stride
                    + (end == n ? ((IO_SLOT_GUARD + stride - 1) / stride) * stride : 0);
                for (size_t i = tile; i < end; i++) {
                    char *slot = arena->base + i * stride;
                    int rc = ctools_io_read_string_slot_direct(read_fn, idx,
                        (ST_int)ctools_stream_obs(map, first, i), slot, stride - 1, tile_safe_end);
                    v->data.str[i] = slot;
                    if (rc) {
                        ctools_io_record_io_error(&error, rc);
                        break;
                    }
                }
            }
        }
    }
    for (size_t j = 0; j < k && !atomic_load(&error); j++)
        if (data->vars[j].type == STATA_TYPE_DOUBLE && data->vars[j].missing_state != CTOOLS_MISSING_SOME)
            data->vars[j].missing_state = CTOOLS_MISSING_NONE;
    return atomic_load(&error);
}

#if defined(_OPENMP) && IO_AUTO_TILES
/* A marker load in one pass over Stata's records: each row tile reads the
 * marker and then the selected rows' variables. A separate marker pass
 * streams the records once more and was about a third of the load (28 of
 * 83 ms at 10M rows); for one column it is the other half of the work (55 ms
 * against 35 ms in tiles at 10M rows). Chunks of
 * IO_LOAD_CHUNK_TILES tiles are handed out dynamically; each compacts its
 * rows to its own start, and the chunks are then closed up in order. The
 * arrays are sized for the whole in-range, of which pages no row reaches are
 * never touched, and are cut to size when under half is selected. String
 * columns need a width hint (no strL) and are read into flat slots, as in
 * ctools_io_load_tiled_variables.
 * Returns 0 when the load is not of this kind or cannot be done this way
 * (nothing changed; the two-pass load follows). */
static int ctools_io_try_marker_tiles(ctools_filtered_data *result, const int *var_indices,
                                      size_t nvars, size_t obs_start, size_t obs_end,
                                      int flags, const int *str_widths,
                                      const ctools_row_picker *picker, stata_retcode *rc_out)
{
    if ((!picker && !(flags & CTOOLS_LOAD_MARKER)) || (flags & CTOOLS_LOAD_SKIP_IF) || !var_indices || nvars < 1)
        return 0;
    if (obs_start > INT_MAX || obs_end > INT_MAX) return 0;
    const ST_int first = obs_start && obs_end ? (ST_int)obs_start : SF_in1();
    const ST_int last = obs_start && obs_end ? (ST_int)obs_end : SF_in2();
    if (first < 1 || last < first) return 0;
    const size_t n_range = (size_t)(last - first) + 1;
    if (!picker && (n_range < IO_AUTO_TILE_MIN_ROWS || n_range < MIN_OBS_PER_THREAD * 2)) return 0;
    if (ctools_io_validate_range((size_t)first, n_range)) return 0;
    const ST_int marker = SF_nvars();
    if (marker < 1 || (!picker && SF_var_is_string(marker))) return 0;
    int strings = 0;
    for (size_t j = 0; j < nvars; j++) {
        if (ctools_io_validate_variable(var_indices[j], -1)) return 0;
        if (SF_var_is_string(var_indices[j])) {
            if (SF_var_is_strl(var_indices[j])) return 0;
            strings = 1;
        }
    }
    int *own_widths = NULL;
    if (strings && !str_widths) {
        own_widths = ctools_io_ctools_read_strw_from_stata((size_t)marker);
        if (!own_widths) return 0;
        str_widths = own_widths;
    }
    /* stride[j] > 0: a string column of that slot size */
    size_t *stride = calloc(nvars, sizeof(*stride));
    if (!stride) { free(own_widths); return 0; }
    for (size_t j = 0; j < nvars; j++) {
        if (!SF_var_is_string(var_indices[j])) continue;
        const int width = str_widths[var_indices[j] - 1];
        if (width < 1 || width >= STATA_STR_MAXLEN ||
            n_range > (2048ULL * 1024 * 1024) / ((size_t)width + 1)) {
            free(stride); free(own_widths);
            return 0;
        }
        stride[j] = (size_t)width + 1;
    }
    free(own_widths);

    const size_t chunk_rows = (size_t)IO_LOAD_TILE_ROWS * IO_LOAD_CHUNK_TILES;
    const size_t nchunks = 1 + (n_range - 1) / chunk_rows;
    perm_idx_t *obs_map = ctools_safe_cacheline_alloc2(n_range, sizeof(perm_idx_t));
    void **cols = calloc(nvars, sizeof(*cols));
    size_t *seg = calloc(nchunks, sizeof(*seg));
    int *some = calloc(nvars, sizeof(*some));
    int ready = obs_map && cols && seg && some;
    for (size_t j = 0; ready && j < nvars; j++)
        ready = (cols[j] = stride[j]
                     ? calloc(n_range + (IO_SLOT_GUARD + stride[j] - 1) / stride[j], stride[j])
                     : ctools_safe_cacheline_alloc2(n_range, sizeof(double))) != NULL;

    atomic_int error = 0;
    if (ready) {
        const ST_IIIDp read_fn = IO_VDATA_FN;
        const ST_IIIS read_str = (_stata_)->sdata;
        const double missing = SV_missval;
        #pragma omp parallel
        {
        void *space = picker ? picker->begin(picker->what) : NULL;
        if (picker && !space) ctools_io_record_io_error(&error, STATA_ERR_MEMORY);
        #pragma omp for schedule(dynamic, 1)
        for (size_t c = 0; c < nchunks; c++) {
            const size_t start = c * chunk_rows;
            const size_t stop = n_range - start < chunk_rows ? n_range : start + chunk_rows;
            size_t pos = start;
            for (size_t i0 = start; i0 < stop && !atomic_load(&error); i0 += IO_LOAD_TILE_ROWS) {
                const size_t i1 = stop - i0 < IO_LOAD_TILE_ROWS ? stop : i0 + IO_LOAD_TILE_ROWS;
                perm_idx_t *sel = obs_map + pos;
                size_t count = 0;
                if (picker) {
                    ptrdiff_t picked = picker->pick(picker->what, space, first + (ST_int)i0, i1 - i0, sel);
                    if (picked < 0) ctools_io_record_io_error(&error, STATA_ERR_STATA_READ);
                    else count = (size_t)picked;
                }
                else for (size_t i = i0; i < i1; i++) {
                    double value = 0;
                    int rc = read_fn(marker, first + (ST_int)i, &value);
                    if (rc) {
                        ctools_io_record_io_error(&error, ctools_spi_status(rc, STATA_ERR_STATA_READ));
                        value = 0;
                    }
                    /* missing counts as nonzero, as `if marker' selects */
                    sel[count] = (perm_idx_t)(first + (ST_int)i);
                    count += value != 0;
                }
                for (size_t j = 0; j < nvars && !atomic_load(&error); j++) {
                    const ST_int var = var_indices[j];
                    if (stride[j]) {
                        /* the chunk owns its slots; only the last one's
                         * direct reads may reach into the guard tail */
                        const size_t w = stride[j];
                        char *base = cols[j];
                        const char *safe_end = base + stop * w +
                            (stop == n_range ? ((IO_SLOT_GUARD + w - 1) / w) * w : 0);
                        for (size_t i = 0; i < count; i++) {
                            int rc = ctools_io_read_string_slot_direct(read_str, var, (ST_int)sel[i],
                                                                       base + (pos + i) * w, w - 1, safe_end);
                            if (rc) {
                                ctools_io_record_io_error(&error, rc);
                                break;
                            }
                        }
                        continue;
                    }
                    double *dst = (double *)cols[j] + pos;
                    int any_missing = 0;
                    for (size_t i = 0; i < count; i++) {
                        int rc = read_fn(var, (ST_int)sel[i], dst + i);
                        if (rc) {
                            ctools_io_record_io_error(&error, ctools_spi_status(rc, STATA_ERR_STATA_READ));
                            break;
                        }
                        any_missing |= !(dst[i] < missing);
                    }
                    if (any_missing) __atomic_store_n(&some[j], 1, __ATOMIC_RELAXED);
                }
                pos += count;
            }
            seg[c] = pos - start;
        }
        if (space) picker->end(space);
        }
    }
    stata_retcode rc = (stata_retcode)atomic_load(&error);
    size_t n = 0;
    for (size_t c = 0; ready && c < nchunks; c++) n += seg[c];
    /* nothing selected: the two-pass load builds the empty result */
    if (!ready || (!rc && n == 0)) {
        for (size_t j = 0; cols && j < nvars; j++) {
            if (stride[j]) free(cols[j]);
            else ctools_aligned_free(cols[j]);
        }
        ctools_aligned_free(obs_map);
        free(cols); free(seg); free(some); free(stride);
        return 0;
    }

    /* string columns: pointer vectors and arena records, before anything
     * is handed over */
    char ***ptrs = NULL;
    ctools_string_arena **arenas = NULL;
    if (!rc && strings) {
        ptrs = calloc(nvars, sizeof(*ptrs));
        arenas = calloc(nvars, sizeof(*arenas));
        if (!ptrs || !arenas) rc = STATA_ERR_MEMORY;
        for (size_t j = 0; !rc && j < nvars; j++)
            if (stride[j] && (!(ptrs[j] = ctools_safe_cacheline_alloc2(n, sizeof(char *))) ||
                              !(arenas[j] = calloc(1, sizeof(ctools_string_arena)))))
                rc = STATA_ERR_MEMORY;
    }
    if (!rc) {
        /* close up the chunks, in order, one column per thread (the last
         * task is the observation map); cut to size when mostly unused */
        const int shrink = n < n_range / 2;
        #pragma omp parallel for schedule(dynamic, 1) if (n != n_range || strings)
        for (size_t j = 0; j <= nvars; j++) {
            const size_t elem = j == nvars ? sizeof(perm_idx_t) : stride[j] ? stride[j] : sizeof(double);
            char *col = j < nvars ? (char *)cols[j] : (char *)obs_map;
            size_t out = 0;
            for (size_t c = 0; c < nchunks && n != n_range; c++) {
                const size_t start = c * chunk_rows, count = seg[c];
                if (count && start != out) memmove(col + out * elem, col + start * elem, count * elem);
                out += count;
            }
            if (shrink) {
                const size_t guard = j < nvars && stride[j] ? (IO_SLOT_GUARD + elem - 1) / elem : 0;
                void *small = j < nvars && stride[j] ? calloc(n + guard, elem)
                                                     : ctools_safe_cacheline_alloc2(n, elem);
                if (small) {
                    memcpy(small, col, n * elem);
                    if (j < nvars && stride[j]) free(col);
                    else ctools_aligned_free(col);
                    col = small;
                    if (j < nvars) cols[j] = small;
                    else obs_map = small;
                }
            }
            if (j < nvars && stride[j])
                for (size_t i = 0; i < n; i++) ptrs[j][i] = col + i * elem;
        }
        rc = ctools_io_init_data_structure(&result->data, nvars, n, flags);
    }
    if (rc) {
        for (size_t j = 0; j < nvars; j++) {
            if (stride[j]) free(cols[j]);
            else ctools_aligned_free(cols[j]);
            if (ptrs) ctools_aligned_free(ptrs[j]);
            if (arenas) free(arenas[j]);
        }
        ctools_aligned_free(obs_map);
    } else {
        for (size_t j = 0; j < nvars; j++) {
            stata_variable *v = result->data.vars + j;
            v->nobs = n;
            if (!stride[j]) {
                v->type = STATA_TYPE_DOUBLE;
                v->data.dbl = cols[j];
                v->missing_state = some[j] ? CTOOLS_MISSING_SOME : CTOOLS_MISSING_NONE;
                continue;
            }
            ctools_string_arena *arena = arenas[j];
            arena->base = cols[j];
            arena->capacity = arena->used = n * stride[j];
            arena->mode = CTOOLS_STRING_ARENA_NO_FALLBACK;
            v->type = STATA_TYPE_STRING;
            v->str_maxlen = stride[j] - 1;
            v->data.str = ptrs[j];
            v->_arena = arena;
        }
        result->obs_map = obs_map;
        result->n_range = n_range;
        result->was_filtered = n != n_range;
        ctools_memory_barrier();
    }
    free(ptrs); free(arenas);
    free(cols); free(seg); free(some); free(stride);
    *rc_out = rc ? ctools_io_load_status(rc) : STATA_OK;
    return 1;
}
#endif

static stata_retcode ctools_io_load(ctools_filtered_data *result, int *var_indices, size_t nvars,
                                   size_t obs_start, size_t obs_end, int flags,
                                   const int *str_widths, const ctools_io_batch *batch)
{
    if (!result) return STATA_ERR_INVALID_INPUT;
    ctools_filtered_data_init(result);
    ST_int fill = 0;
    if (flags & CTOOLS_LOAD_FILL_MARKER) {
        fill = SF_nvars();
        if (!(flags & CTOOLS_LOAD_SKIP_IF) || fill < 1 || SF_var_is_string(fill))
            return STATA_ERR_INVALID_INPUT;
    }
    #if defined(_OPENMP) && IO_AUTO_TILES
    stata_retcode marker_rc;
    if (ctools_io_try_marker_tiles(result, var_indices, nvars, obs_start, obs_end, flags, str_widths, NULL, &marker_rc))
        return marker_rc;
    #endif
    ctools_load_plan plan;
    stata_retcode rc = ctools_io_plan_load(&plan, var_indices, nvars,
                                           obs_start, obs_end, flags, str_widths, batch);
    if (rc != STATA_OK || plan.nvars == 0) return rc;
    var_indices = plan.indices;
    nvars = plan.nvars;
    str_widths = plan.widths;
    int *auto_indices = plan.owned_indices, *auto_str_widths = plan.owned_widths;
    perm_idx_t *obs_map = plan.obs_map;
    size_t n_range = plan.n_range, n_filtered = plan.nobs;
    int was_filtered = plan.was_filtered;

    result->n_range = n_range;
    result->obs_map = batch ? NULL : obs_map;
    result->was_filtered = was_filtered;

    /* Handle empty result */
    if (n_filtered == 0) {
        if (n_range > 0) {
            /* Some obs in range but all filtered out */
            rc = ctools_io_init_data_structure(&result->data, nvars, 0, flags);
        }
        free(auto_str_widths);
        free(auto_indices);
        return ctools_io_load_status(rc);
    }

    const size_t first = obs_map ? (size_t)obs_map[0] : batch->first;
    /* Allocate data structure */
    rc = ctools_io_init_data_structure(&result->data, nvars, n_filtered, flags);
    if (rc != STATA_OK) {
        ctools_filtered_data_free(result);
        free(auto_str_widths);
        free(auto_indices);
        return ctools_io_load_status(rc);
    }

    /* Loads from two columns on and with many rows are read in row tiles
     * whether or not the caller asked for them (CTOOLS_LOAD_ROW_TILES):
     * Stata keeps each observation's values together, so a column at a time
     * fetches every observation's memory once per column, a tile of rows
     * once for all of them. On Windows (300K-10M rows,
     * 2-24 numeric columns of 2-64 in memory, all or half of the rows
     * selected): row tiles took 0.40-0.98 of the column scheduler's time
     * (0.76-1.03 with an if condition, whose evaluation dominates); loads
     * with a string column 0.94-1.09. On an M4 Pro (2.5-5M rows,
     * str8 to str80 with numeric columns) loads with strings took 0.49-0.87
     * in tiles, so they take them too. String columns need a width hint and
     * no strL, as below. Reproduce with `python3 -m benchmarks.bench transport`
     * (docs/development/DATA_TRANSFER_TILES.md). */
    #ifdef _OPENMP
    if (IO_AUTO_TILES && !(flags & CTOOLS_LOAD_ROW_TILES) && nvars >= IO_AUTO_TILE_MIN_VARS &&
        n_filtered >= IO_AUTO_TILE_MIN_ROWS && n_filtered >= MIN_OBS_PER_THREAD * 2)
        flags |= CTOOLS_LOAD_ROW_TILES;
    #endif

    int tile_ok = 0;
    #ifdef _OPENMP
    tile_ok = nvars >= IO_MIN_TILED_VARS &&
        (n_filtered >= MIN_OBS_PER_THREAD * 2 ||
         (nvars >= IO_NUMERIC_TILE_MIN_VARS && n_filtered >= IO_NUMERIC_TILE_MIN_ROWS));
    #endif
    size_t string_bytes = 0;
    for (size_t j = 0; j < nvars && tile_ok; j++) {
        int idx = var_indices[j];
        if (SF_var_is_string(idx)) {
            int width = str_widths ? str_widths[idx - 1] : 0;
            if (width > 0) string_bytes += (size_t)width;
            if (SF_var_is_strl(idx) || width < 1 || width >= STATA_STR_MAXLEN ||
                n_filtered > (2048ULL * 1024 * 1024) / ((size_t)width + 1)) tile_ok = 0;
        }
    }
    /* ROW_TILES asks for tiles from two columns on, when the rows are many */
    #ifdef _OPENMP
    if (!tile_ok && (flags & CTOOLS_LOAD_ROW_TILES) && nvars >= 2 && n_filtered >= MIN_OBS_PER_THREAD * 2) {
        tile_ok = 1;
        for (size_t j = 0; j < nvars && tile_ok; j++) {
            int idx = var_indices[j];
            if (SF_var_is_string(idx)) {
                int width = str_widths ? str_widths[idx - 1] : 0;
                if (width > 0) string_bytes += (size_t)width;
                if (SF_var_is_strl(idx) || width < 1 || width >= STATA_STR_MAXLEN ||
                    n_filtered > (2048ULL * 1024 * 1024) / ((size_t)width + 1)) tile_ok = 0;
            }
        }
    }
    #endif
    if (tile_ok &&
        ((flags & CTOOLS_LOAD_ROW_TILES) ||
         (n_filtered >= MIN_OBS_PER_THREAD * 2 && string_bytes >= IO_MIN_TILED_STRING_BYTES) ||
         (string_bytes == 0 && nvars >= IO_NUMERIC_TILE_MIN_VARS && n_filtered >= IO_NUMERIC_TILE_MIN_ROWS))) {
        /* The selection map is still returned for write-back. Contiguous
         * tiles can calculate the row directly for every column. */
        rc = ctools_io_load_tiled_variables(&result->data, var_indices,
                                             was_filtered ? obs_map : NULL, first, str_widths, fill);
        if (rc != STATA_ERR_MEMORY) {
            if (rc) ctools_filtered_data_free(result);
            free(auto_str_widths); free(auto_indices);
            return ctools_io_load_status(rc);
        }
        /* Speculative flat allocations must not remove the existing arena
         * fallback when address space or available memory is constrained. */
        stata_data_free(&result->data);
        rc = ctools_io_init_data_structure(&result->data, nvars, n_filtered, flags);
        if (rc) {
            ctools_filtered_data_free(result);
            free(auto_str_widths); free(auto_indices);
            return ctools_io_load_status(rc);
        }
    }

    /*
        Auto-dispatch: row-parallel for single variable, column-parallel for multiple.
        For one column, or two/three columns with ample idle workers, split
        observations across threads. Otherwise assign columns to workers.
    */
    int few_columns = 0;
    #ifdef _OPENMP
    few_columns = nvars >= 2 && nvars <= 3 && n_filtered >= MIN_OBS_PER_THREAD * 2 &&
                  ctools_get_max_threads() >= (int)(2 * nvars);
    #endif
    int chunk_handled = 0;
    if (!(nvars == 1 || few_columns)) {
        chunk_handled = ctools_io_try_chunked_load(&result->data, var_indices, nvars,
                                         was_filtered ? obs_map : NULL, n_filtered, first, &rc);
        if (chunk_handled && rc) {
            ctools_filtered_data_free(result);
            free(auto_str_widths);
            free(auto_indices);
            return ctools_io_load_status(rc);
        }
    }
    if (chunk_handled) {
        /* loaded via chunked scheduler */
    } else if (nvars == 1 || few_columns) {
        for (size_t j = 0; j < nvars && !rc; j++) {
            int width = str_widths ? str_widths[var_indices[j] - 1] : 0;
            rc = ctools_io_load_row_parallel(&result->data.vars[j], var_indices[j], obs_map, first, n_filtered, width);
        }
        if (rc) {
            ctools_filtered_data_free(result);
            free(auto_str_widths);
            free(auto_indices);
            return ctools_io_load_status(rc);
        }
    } else if (!was_filtered) {
        /* All observations pass, use a contiguous load. */
        ctools_var_io_args *thread_args = (ctools_var_io_args *)
            ctools_safe_malloc2(nvars, sizeof(ctools_var_io_args));
        if (thread_args == NULL) {
            ctools_filtered_data_free(result);
            free(auto_str_widths);
            free(auto_indices);
            return STATA_ERR_MEMORY;
        }

        ctools_io_init_io_thread_args(thread_args, &result->data, var_indices, nvars,
                            first, n_filtered, IO_MODE_LOAD, str_widths);

        rc = ctools_io_execute_io_parallel(thread_args, nvars, ctools_io_load_variable_thread);
        if (rc != 0) {
            free(thread_args);
            ctools_filtered_data_free(result);
            free(auto_str_widths);
            free(auto_indices);
            return ctools_io_load_status(rc);
        }
        free(thread_args);
    } else {
        /*
            Filtered case (nvars >= 2): use obs_map for gather.
        */
        filtered_var_io_args *thread_args = (filtered_var_io_args *)
            ctools_safe_malloc2(nvars, sizeof(filtered_var_io_args));
        if (thread_args == NULL) {
            ctools_filtered_data_free(result);
            free(auto_str_widths);
            free(auto_indices);
            return STATA_ERR_MEMORY;
        }

        for (size_t j = 0; j < nvars; j++) {
            thread_args[j].var = &result->data.vars[j];
            thread_args[j].var_idx = var_indices[j];
            thread_args[j].obs_map = obs_map;
            thread_args[j].n_filtered = n_filtered;
            thread_args[j].is_string = ctools_io_variable_kind(var_indices[j]);
            thread_args[j].str_width = str_widths ? str_widths[var_indices[j] - 1] : 0;
            thread_args[j].error = STATA_OK;
        }

        size_t parallel_count = 0;
        for (size_t j = 0; j < nvars; j++) {
            if (thread_args[j].is_string == IO_LONG_STRING) {
                ctools_io_load_filtered_variable_thread(&thread_args[j]);
                if (thread_args[j].error) {
                    rc = thread_args[j].error;
                    free(thread_args);
                    ctools_filtered_data_free(result);
                    free(auto_str_widths);
                    free(auto_indices);
                    return ctools_io_load_status(rc);
                }
            } else {
                thread_args[parallel_count++] = thread_args[j];
            }
        }

        size_t row_work = 0;
        for (size_t j = 0; j < parallel_count; j++) {
            int width = thread_args[j].str_width;
            row_work = ctools_io_add_work(row_work, ctools_io_column_work(thread_args[j].is_string,
                                  width > 0 ? (size_t)width : 0));
        }
        int serial = ctools_io_serial_work(n_filtered, parallel_count, row_work);
        ctools_persistent_pool *pool = parallel_count >= 2 && !serial ? ctools_get_global_pool() : NULL;
        if (pool != NULL) {
            if (ctools_persistent_pool_submit_batch(pool, ctools_io_load_filtered_variable_thread,
                                                     thread_args, parallel_count,
                                                     sizeof(filtered_var_io_args)) != 0) {
                free(thread_args);
                ctools_filtered_data_free(result);
                free(auto_str_widths);
                free(auto_indices);
                return STATA_ERR_MEMORY;
            }
            if (ctools_persistent_pool_wait(pool)) rc = STATA_ERR_MEMORY;
        } else {
            for (size_t j = 0; j < parallel_count; j++) ctools_io_load_filtered_variable_thread(&thread_args[j]);
        }
        for (size_t j = 0; j < parallel_count; j++) {
            if (thread_args[j].error) { rc = thread_args[j].error; break; }
        }
        if (rc) {
            free(thread_args);
            ctools_filtered_data_free(result);
            free(auto_str_widths);
            free(auto_indices);
            return ctools_io_load_status(rc);
        }

        free(thread_args);
    }

    ctools_memory_barrier();

    free(auto_str_widths);
    free(auto_indices);
    if (fill && (rc = ctools_io_fill_marker(fill, obs_map, n_filtered))) {
        ctools_filtered_data_free(result);
        return ctools_io_load_status(rc);
    }
    return STATA_OK;
}

stata_retcode ctools_data_load_ex(ctools_filtered_data *result, int *var_indices, size_t nvars,
                                   size_t obs_start, size_t obs_end, int flags, const int *str_widths)
{
    return ctools_io_load(result, var_indices, nvars, obs_start, obs_end, flags, str_widths, NULL);
}

stata_retcode ctools_data_load_batch(ctools_filtered_data *result, int *var_indices, size_t nvars,
                                     perm_idx_t *map, size_t first, size_t nobs)
{
    const ctools_io_batch batch = {map, first, nobs};
    return ctools_io_load(result, var_indices, nvars, 0, 0,
                          CTOOLS_LOAD_NO_SORT_ORDER | CTOOLS_LOAD_ROW_TILES, NULL, &batch);
}

stata_retcode ctools_data_load_picked(ctools_filtered_data *result, int *var_indices, size_t nvars,
                                      const ctools_row_picker *picker)
{
    if (!result || !picker) return STATA_ERR_INVALID_INPUT;
    ctools_filtered_data_init(result);
    #if defined(_OPENMP) && IO_AUTO_TILES
    stata_retcode rc;
    if (ctools_io_try_marker_tiles(result, var_indices, nvars, 0, 0, CTOOLS_LOAD_NO_SORT_ORDER, NULL, picker, &rc))
        return rc;
    #endif
    return STATA_ERR_UNSUPPORTED_TYPE;
}

stata_retcode ctools_data_load(ctools_filtered_data *result,
                                         int *var_indices, size_t nvars,
                                         size_t obs_start, size_t obs_end,
                                         int flags)
{
    return ctools_data_load_ex(result, var_indices, nvars, obs_start, obs_end,
                                flags, NULL);
}
