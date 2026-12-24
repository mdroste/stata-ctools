/*
 * cmerge_file.c - the using file, read without Stata (see cmerge_file.h)
 */
#include <limits.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "stplugin.h"
#include "ctools_config.h"
#include "ctools_arena.h"
#include "ctools_threads.h"
#include "cmerge_file.h"
#include "cappend/cappend_internal.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#define CMF_PATH_BYTES 8192
/* Records are read in blocks and decoded a tile at a time, so a tile's
 * records are in cache while its columns are taken from them */
#define CMF_BLOCK_BYTES ((size_t)512 * 1024)
#define CMF_TILE_ROWS 256
#define CMF_CELLS_PER_THREAD 32768

static struct {
    int ready;
    char path[CMF_PATH_BYTES];
    ctools_dta_schema schema;
    size_t *offsets;
    size_t width;
    uint64_t file_size;
} g_file;

void cmerge_file_free(void)
{
    if (g_file.ready) ctools_dta_schema_free(&g_file.schema);
    free(g_file.offsets);
    memset(&g_file, 0, sizeof(g_file));
}

int cmerge_file_ready(void) { return g_file.ready; }
size_t cmerge_file_nobs(void) { return g_file.ready ? (size_t)g_file.schema.nobs : 0; }

static int cmf_local(const char *name, char *buf, size_t cap)
{
    char macro[64];
    snprintf(macro, sizeof(macro), "_%s", name);
    buf[0] = 0;
    if (SF_macro_use(macro, buf, (int)cap) != 0) return 0;
    return strlen(buf) < cap - 1;
}

ST_retcode cmerge_file_describe(void)
{
    cmerge_file_free();
    char raw[CMF_PATH_BYTES], home[CMF_PATH_BYTES], tpl[CMF_PATH_BYTES], msg[256] = "";
    const char *route = "use";
    uint64_t nobs = 0;
    int ok = cmf_local("__cm_path", raw, sizeof(raw)) && cmf_local("__cm_tpl", tpl, sizeof(tpl)) && raw[0] && tpl[0];
    if (!cmf_local("__cm_home", home, sizeof(home))) home[0] = 0;
    if (ok) {
        const int tilde = raw[0] == '~' && (raw[1] == '/' || raw[1] == '\\');
        const char *rest = tilde ? raw + 1 : raw, *base = rest;
        for (const char *q = rest; *q; q++)
            if (*q == '/' || *q == '\\') base = q + 1;
        /* as use: .dta for a name without an extension */
        int n = snprintf(g_file.path, sizeof(g_file.path), "%s%s%s", tilde ? home : "", rest,
                         strchr(base, '.') ? "" : ".dta");
        ok = n > 0 && n < (int)sizeof(g_file.path) && !(tilde && !home[0]);
    }
    if (ok) {
        ctools_dta_schema_init(&g_file.schema);
        ok = ctools_dta_schema_read(g_file.path, &g_file.schema, msg, sizeof(msg)) == 0;
    }
    if (ok) {
        g_file.ready = 1;
        ctools_dta_schema *s = &g_file.schema;
        nobs = s->nobs;
        g_file.offsets = malloc((s->nvars ? s->nvars : 1) * sizeof(size_t));
        capp_file f = {0};
        ok = g_file.offsets && s->nvars > 0 && s->nobs <= (uint64_t)INT_MAX &&
             capp_layout(s, g_file.offsets, &g_file.width) == 0 && capp_file_open(&f, g_file.path) == 0;
        if (ok) {
            g_file.file_size = f.size;
            ok = capp_records_complete(s, g_file.width, f.size);
        }
        capp_file_close(&f);
        if (ok && ctools_dta_schema_write(tpl, s, msg, sizeof(msg)) == 0) route = "file";
    }
    if (strcmp(route, "file")) cmerge_file_free();
    char text[32];
    snprintf(text, sizeof(text), "%llu", (unsigned long long)nobs);
    ST_retcode rc = SF_macro_save("_cm_route", (char *)route);
    if (!rc) rc = SF_macro_save("_cm_nobs", text);
    return rc;
}

typedef struct {
    capp_kind kind;  /* CAPP_SKIP: missing in every row */
    int string;
    size_t offset, width;
    double *num;
    char *flat;
    char **ptr;
} cmf_col;

static stata_retcode cmf_column(const char *token, stata_variable *var, cmf_col *c, size_t n)
{
    const ctools_dta_schema *s = &g_file.schema;
    memset(c, 0, sizeof(*c));
    if (token[0] == '=') {
        c->kind = CAPP_SKIP;
        c->string = token[1] == 's';
    } else {
        size_t k = 0;
        while (k < s->nvars && strcmp(s->vars[k].name, token)) k++;
        if (k == s->nvars) return STATA_ERR_INVALID_INPUT;
        c->kind = capp_kind_of(s->vars[k].type);
        c->string = c->kind == CAPP_STR;
        c->offset = g_file.offsets[k];
        c->width = c->string ? s->vars[k].type : 0;
        if (c->kind == CAPP_STRL || c->kind == CAPP_BAD) return STATA_ERR_UNSUPPORTED_TYPE;
    }
    var->nobs = n;
    if (!c->string) {
        var->type = STATA_TYPE_DOUBLE;
        var->data.dbl = c->num = ctools_safe_cacheline_alloc2(n ? n : 1, sizeof(double));
        return c->num ? STATA_OK : STATA_ERR_MEMORY;
    }
    ctools_string_arena *arena = calloc(1, sizeof(*arena));
    var->type = STATA_TYPE_STRING;
    var->_arena = arena;
    var->str_maxlen = c->width ? c->width : 1;
    if (!arena) return STATA_ERR_MEMORY;
    arena->mode = CTOOLS_STRING_ARENA_NO_FALLBACK;
    size_t bytes;
    if (ctools_safe_mul_size(n ? n : 1, var->str_maxlen + 1, &bytes) != 0) return STATA_ERR_MEMORY;
    arena->base = c->flat = malloc(bytes);
    arena->capacity = arena->used = bytes;
    var->data.str = c->ptr = ctools_safe_cacheline_alloc2(n ? n : 1, sizeof(char *));
    return c->flat && c->ptr ? STATA_OK : STATA_ERR_MEMORY;
}

#define CMF_DECODE(FN) for (size_t i = 0; i < count; i++, p += width) dst[i] = FN(p)

static void cmf_decode(const cmf_col *c, const unsigned char *rows, size_t width, size_t count, size_t at)
{
    const unsigned char *p = rows + c->offset;
    if (c->string) {
        const size_t slot = (c->width ? c->width : 1) + 1;
        char *out = c->flat + at * slot;
        for (size_t i = 0; i < count; i++, p += width, out += slot) {
            if (c->kind == CAPP_SKIP) out[0] = 0;
            else capp_string(p, c->width, out);
            c->ptr[at + i] = out;
        }
        return;
    }
    double *dst = c->num + at;
    switch (c->kind) {
    case CAPP_BYTE: CMF_DECODE(capp_byte); break;
    case CAPP_INT: CMF_DECODE(capp_int); break;
    case CAPP_LONG: CMF_DECODE(capp_long); break;
    case CAPP_FLOAT: CMF_DECODE(capp_float); break;
    case CAPP_DOUBLE: CMF_DECODE(capp_double); break;
    default:
        for (size_t i = 0; i < count; i++) dst[i] = SV_missval;
    }
}

/* n columns of the file in one pass over its records */
static stata_retcode cmf_load(const char *names, size_t n, int order, ctools_filtered_data *out)
{
    ctools_filtered_data_init(out);
    if (!g_file.ready || n == 0) return STATA_ERR_INVALID_INPUT;
    const ctools_dta_schema *s = &g_file.schema;
    const size_t nobs = (size_t)s->nobs, width = g_file.width;
    const size_t cap = n * (CTOOLS_DTA_NAME_BYTES + 3) + 16;
    char *list = malloc(cap);
    cmf_col *cols = calloc(n, sizeof(*cols));
    stata_data *d = &out->data;
    stata_retcode rc = STATA_OK;
    capp_file f = {0};
    d->vars = ctools_safe_aligned_alloc2(CACHE_LINE_SIZE, n, sizeof(stata_variable));
    if (!list || !cols || !d->vars || cap > (size_t)INT_MAX) rc = STATA_ERR_MEMORY;
    if (!rc) {
        memset(d->vars, 0, n * sizeof(stata_variable));
        d->nvars = n;
        d->nobs = nobs;
        if (!cmf_local(names, list, cap)) rc = STATA_ERR_INVALID_INPUT;
    }
    if (!rc && order) {
        d->sort_order = ctools_safe_aligned_alloc2(CACHE_LINE_SIZE, nobs ? nobs : 1, sizeof(perm_idx_t));
        if (!d->sort_order) rc = STATA_ERR_MEMORY;
    }
    size_t k = 0;
    for (char *t = rc ? NULL : strtok(list, " "); t && !rc; t = strtok(NULL, " ")) {
        if (k == n) rc = STATA_ERR_INVALID_INPUT;
        else {
            rc = cmf_column(t, &d->vars[k], &cols[k], nobs);
            k++;
        }
    }
    if (!rc && k != n) rc = STATA_ERR_INVALID_INPUT;
    if (!rc && capp_file_open(&f, g_file.path)) rc = STATA_ERR_STATA_READ;
    if (!rc && f.size != g_file.file_size) rc = STATA_ERR_STATA_READ;
    if (!rc && nobs) {
        int threads = 1;
#ifdef _OPENMP
        threads = ctools_get_max_threads();
        size_t want = nobs * (n + width / 32) / CMF_CELLS_PER_THREAD;
        if (want < (size_t)threads) threads = (int)want;
        if (threads < 1) threads = 1;
#endif
        size_t tile = CMF_TILE_ROWS;
        size_t block = CMF_BLOCK_BYTES / width / tile * tile;
        if (block < tile) block = tile;
        atomic_int error = 0;
        const size_t nblocks = (nobs + block - 1) / block;
        (void)threads;
#ifdef _OPENMP
        #pragma omp parallel num_threads(threads) if (threads > 1)
#endif
        {
            unsigned char *buf = malloc(block * width);
            if (!buf) atomic_store(&error, STATA_ERR_MEMORY);
#ifdef _OPENMP
            #pragma omp for schedule(dynamic, 1)
#endif
            for (size_t b = 0; b < nblocks; b++) {
                if (atomic_load(&error)) continue;
                const size_t row0 = b * block, rows = nobs - row0 < block ? nobs - row0 : block;
                if (capp_file_read(&f, buf, rows * width, s->data_offset + (uint64_t)row0 * width)) {
                    atomic_store(&error, STATA_ERR_STATA_READ);
                    continue;
                }
                for (size_t t = 0; t < rows; t += tile) {
                    const size_t count = rows - t < tile ? rows - t : tile;
                    for (size_t j = 0; j < n; j++)
                        cmf_decode(&cols[j], buf + t * width, width, count, row0 + t);
                }
                if (order)
                    for (size_t i = row0; i < row0 + rows; i++) d->sort_order[i] = (perm_idx_t)i;
            }
            free(buf);
        }
        rc = (stata_retcode)atomic_load(&error);
    }
    capp_file_close(&f);
    free(list);
    free(cols);
    if (rc) ctools_filtered_data_free(out);
    return rc;
}

stata_retcode cmerge_file_load(const char *names, size_t nkeys, size_t nku, ctools_filtered_data *keys,
                               ctools_filtered_data *ku)
{
    ctools_filtered_data all;
    ctools_filtered_data_init(keys);
    ctools_filtered_data_init(ku);
    stata_retcode rc = cmf_load(names, nkeys + nku, nkeys > 0, &all);
    if (rc) return rc;
    /* the columns change owner */
    stata_data *out[2] = {&keys->data, &ku->data};
    size_t count[2] = {nkeys, nku}, at = 0;
    for (int side = 0; side < 2 && !rc; side++) {
        stata_data *d = out[side];
        d->nobs = all.data.nobs;
        if (!count[side]) continue;
        d->vars = ctools_safe_aligned_alloc2(CACHE_LINE_SIZE, count[side], sizeof(stata_variable));
        if (!d->vars) {
            rc = STATA_ERR_MEMORY;
            break;
        }
        memcpy(d->vars, all.data.vars + at, count[side] * sizeof(stata_variable));
        memset(all.data.vars + at, 0, count[side] * sizeof(stata_variable));
        d->nvars = count[side];
        at += count[side];
    }
    if (nkeys && !rc) {
        keys->data.sort_order = all.data.sort_order;
        all.data.sort_order = NULL;
    }
    ctools_filtered_data_free(&all);
    if (rc) {
        ctools_filtered_data_free(keys);
        ctools_filtered_data_free(ku);
    }
    return rc;
}
