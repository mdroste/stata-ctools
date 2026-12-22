/* strL SPI reads belong to the calling thread. Keep at most one bounded
 * batch (or one oversized row) of those cells; ordinary columns still stream
 * directly into parallel formatters. No per-cell malloc or dataset copy. */
static ST_retcode export_long_stream(size_t nobs, char *header, size_t header_len)
{
    const size_t text_budget = (size_t)8 << 20, index_budget = (size_t)4 << 20;
    size_t nlong = 0;
    for (size_t j = 0; j < g_ctx.nvars; j++) nlong += g_ctx.is_string[j] == 2;
    size_t capacity = index_budget / (nlong * sizeof(cexport_text_span));
    if (capacity > 65536) capacity = 65536;
    if (!capacity) capacity = 1;
    size_t workers = g_ctx.use_parallel_io ? (size_t)ctools_get_max_threads() : 1;
    if (workers > capacity) workers = capacity;
    if (workers > nobs) workers = nobs;
    if (!workers) workers = 1;
    ctools_persistent_pool *pool = workers > 1 ? ctools_get_global_pool() : NULL;
    if (!pool) workers = 1;
    ctools_arena text;
    ctools_arena_init(&text, (size_t)1 << 20);
    format_chunk_args_t *tasks = calloc(workers, sizeof(*tasks));
    cexport_io_batch_entry *writes = calloc(workers, sizeof(*writes));
    char **buffers = calloc(workers, sizeof(*buffers));
    size_t *sizes = calloc(workers, sizeof(*sizes));
    size_t *row_bytes = calloc(capacity, sizeof(*row_bytes));
    g_ctx.long_values = calloc(g_ctx.nvars, sizeof(*g_ctx.long_values));
    cexport_io_file file;
    cexport_io_init(&file);
    bool opened = false;
    ST_retcode rc = 920;
    size_t offset = 0;
    char msg[512];
    if (!tasks || !writes || !buffers || !sizes || !row_bytes || !g_ctx.long_values) goto no_memory;
    for (size_t j = 0; j < g_ctx.nvars; j++) {
        if (g_ctx.is_string[j] != 2) continue;
        g_ctx.long_values[j] = ctools_safe_malloc2(capacity, sizeof(cexport_text_span));
        if (!g_ctx.long_values[j]) goto no_memory;
    }
    for (size_t w = 0; w < workers; w++) {
        sizes[w] = (size_t)1 << 20;
        if (sizes[w] < row_reserve_bytes()) sizes[w] = row_reserve_bytes();
        buffers[w] = malloc(sizes[w]);
        if (!buffers[w]) goto no_memory;
    }
    rc = 603;
    if (cexport_io_open(&file, g_ctx.filename, CEXPORT_IO_PWRITE, g_ctx.io_flags)) {
        snprintf(msg, sizeof(msg), "cexport: cannot open file '%s': %s\n",
                 g_ctx.filename, file.error_message);
        SF_error(msg);
        goto done;
    }
    opened = true;
    if (header_len && cexport_io_write_at(&file, header, header_len, 0) != (ssize_t)header_len) {
        snprintf(msg, sizeof(msg), "cexport: failed to write header: %s\n", file.error_message);
        SF_error(msg);
        rc = 693;
        goto done;
    }
    offset = header_len;
    rc = 0;
    for (size_t tile = 0; tile < nobs && !rc; ) {
        size_t prepared = nobs - tile < capacity ? nobs - tile : capacity;
        memset(row_bytes, 0, prepared * sizeof(*row_bytes));
        /* Read lengths, then payloads, in column order, keeping consecutive
         * SPI reads on the same variable while preserving output row order. */
        for (size_t j = 0; j < g_ctx.nvars; j++) {
            if (g_ctx.is_string[j] != 2) continue;
            for (size_t r = 0; r < prepared; r++) {
                if ((r & 1023) == 0 && SF_poll()) { rc = 1; goto read_error; }
                ST_int obs = (ST_int)g_ctx.filtered.obs_map[tile + r];
                int len = SF_sdatalen((ST_int)j + 1, obs);
                if (len < 0 || len == INT_MAX || SF_var_is_binary((ST_int)j + 1, obs)) { rc = 109; goto read_error; }
                g_ctx.long_values[j][r].length = (size_t)len;
                if ((size_t)len + 1 > SIZE_MAX - row_bytes[r]) { rc = 920; goto read_error; }
                row_bytes[r] += (size_t)len + 1;
            }
        }
        for (size_t first = tile; first < tile + prepared && !rc; ) {
            /* A later batch must not retain an earlier oversized cell. Block
             * allocation still costs only a handful of mallocs per batch. */
            ctools_arena_free(&text);
            ctools_arena_init(&text, (size_t)1 << 20);
            size_t rows = 0, bytes = 0;
            while (first + rows < tile + prepared && (!rows ||
                   (bytes < text_budget && row_bytes[first - tile + rows] <= text_budget - bytes))) {
                bytes += row_bytes[first - tile + rows];
                rows++;
            }
            for (size_t j = 0; j < g_ctx.nvars; j++) {
                if (g_ctx.is_string[j] != 2) continue;
                for (size_t r = first - tile; r < first - tile + rows; r++) {
                    if ((r & 1023) == 0 && SF_poll()) { rc = 1; goto read_error; }
                    ST_int obs = (ST_int)g_ctx.filtered.obs_map[tile + r];
                    int length = (int)g_ctx.long_values[j][r].length;
                    char *value = ctools_arena_alloc(&text, (size_t)length + 1);
                    if (!value) { rc = 920; goto read_error; }
                    if (SF_strldata((ST_int)j + 1, obs, value, length + 1) != length) { rc = 609; goto read_error; }
                    value[length] = 0;
                    /* Preserve the text loader's handling of embedded zero bytes. */
                    size_t len = strlen(value);
                    g_ctx.long_values[j][r] = (cexport_text_span){value, len};
                }
            }
            g_ctx.batch_start = tile;
            size_t count = workers < rows ? workers : rows;
            for (size_t w = 0; w < count; w++) {
                tasks[w] = (format_chunk_args_t){
                    .start_row = first + rows * w / count,
                    .end_row = first + rows * (w + 1) / count,
                    .output_buffer = buffers[w], .buffer_size = sizes[w],
                    .buffer_slot = &buffers[w], .size_slot = &sizes[w]};
                if (!pool || ctools_persistent_pool_submit(pool, format_chunk_thread, &tasks[w]))
                    format_chunk_thread(&tasks[w]);
            }
            if (pool && ctools_persistent_pool_wait(pool)) rc = 920;
            size_t wave_bytes = 0;
            for (size_t w = 0; w < count && !rc; w++) {
                if (!tasks[w].success) { SF_error(chunk_error_message(&tasks[w])); rc = 920; break; }
                size_t len = tasks[w].bytes_written;
                if (len > SIZE_MAX - offset || len > SIZE_MAX - wave_bytes) { rc = 920; break; }
                writes[w] = (cexport_io_batch_entry){buffers[w], len, offset};
                offset += len;
                wave_bytes += len;
            }
            if (!rc && cexport_io_write_batch(&file, writes, count) != (ssize_t)wave_bytes) {
                snprintf(msg, sizeof(msg), "cexport: write error during parallel I/O: %s\n",
                         file.error_message);
                SF_error(msg);
                rc = 693;
            }
            first += rows;
        }
        tile += prepared;
    }
    goto done;
no_memory:
    SF_error("cexport: insufficient memory\n");
    rc = 920;
    goto done;
read_error:
    if (rc != 1) {
        char msg[100];
        snprintf(msg, sizeof(msg), "cexport: failed to load data (error %d)\n", rc);
        SF_error(msg);
    }
done:
    if (opened && cexport_io_close(&file, offset) && !rc) rc = 603;
    if (g_ctx.long_values) {
        for (size_t j = 0; j < g_ctx.nvars; j++) free(g_ctx.long_values[j]);
        free(g_ctx.long_values);
        g_ctx.long_values = NULL;
    }
    if (buffers) for (size_t w = 0; w < workers; w++) free(buffers[w]);
    free(row_bytes); free(sizes); free(buffers); free(writes); free(tasks); free(header);
    ctools_arena_free(&text);
    return rc;
}
