/*
    cappend_impl.c
    C-accelerated append: plugin calls

    The ado runs one plan call and, on the plugin route, a template call
    (unless the file changes no variable) and one fill call for each using
    file, in order. The plugin keeps nothing between calls: it never changes
    an observation the master already had, so the ado's exact undo
    (dropping what was added, recasting back) restores the master after any
    failure.

    plan n0=<#> nobs=<#> nvars=<#> nwlen=<#> [verbose]
        Locals __cappend_path (the using file as cappend was given it; the
        plugin opens it as append does, see capp_path, and leaves a URL to
        append), __cappend_home (the home directory, for a leading ~) and
        __cappend_nowrite (nwlen bytes: names of the master's variables the
        plugin cannot write, strL and frame alias variables). n0 is _N; nobs
        and nvars are what describe using reported for the file.
        Reads the file's description (src/formats/ctools_dta_schema.c). The
        plugin can append its observations when it is a format 118 or 119
        little-endian file with every record present, no strL variable and
        no variable of the nowrite list, the same size describe reported,
        and the result stays within the SPI's 2,147,483,647 observations.
        Sets locals _cappend_route (plugin or native), _cappend_N (the
        file's observations), _cappend_names and _cappend_types (its
        variable names and storage-type codes, in order; empty when the
        description cannot be read), _cappend_tnames (the storage types by
        name: byte, ..., str#), _cappend_meta (1 when the file has
        characteristics or notes, or a variable attaches a value label the
        file does not define) and _cappend_vlabs (the value labels the file
        defines and attaches, in the file's order). Nothing in Stata
        changes.

    template n0=<#> nobs=<#> nvars=<#> nwlen=<#> [verbose]
        As plan, with local __cappend_tpl (where to write the template)
        too; on the plugin route it writes the template: the file's
        description without observations and with the characteristic
        ctools_cappend_src on every variable, holding its column number.
        append of the template makes every change of storage type,
        variable, label, note and characteristic that append of the file
        would make, and the variables append kept carry the characteristic.
        _cappend_route is native when the template cannot be written. (A
        file that changes no variable needs no template: plan alone.)

    fill obs1=<#> nobs=<#> gen=<#> [nfiles=<k>] [verbose]
        After append of the template and set obs: locals __cappend_path and
        __cappend_home as for plan, and __cappend_cols with the file column
        (1-based) of each variable of the varlist (or "all": variable j is
        column j); with gen > 0 the varlist has one more variable last,
        which receives gen. Writes observations obs1 .. obs1 + nobs - 1 from
        the file's records, in parallel by blocks of rows. A variable whose
        string or numeric kind differs from its column's (append's force)
        stays as set obs left it, missing or empty.
        With nfiles=<k> > 1, k files that each change no variable and hold
        the same variables in the same order, one after the other: locals
        __cappend_path1 ... __cappend_path<k>, __cappend_nobs (their
        observation counts, summing to nobs) and, with gen > 0,
        __cappend_gens (the marker value of each).

    copy n=<k>
        Before append of the template, for the variables append of the file
        would widen: the varlist holds those k variables, then k new
        variables of the wider storage types, made without filling them.
        Copies every observation of each into its wider counterpart, so
        that the ado can put the wider variable in its place: Stata's own
        widening converts one value at a time (about 70 ns an observation
        and variable for numbers, more for strings).

    zero
        The varlist is the generate() marker, made without filling it:
        writes 0 into each of its observations.

    They set scalars _cappend_time_* (seconds) and fill _cappend_threads_max.
*/
#include <limits.h>
#include <math.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "stplugin.h"
#include "ctools_config.h"
#include "ctools_runtime.h"
#include "ctools_parse.h"
#include "ctools_spi.h"
#include "ctools_threads.h"
#include "ctools_cancel.h"
#include "ctools_types.h"
#include "cappend_impl.h"
#include "cappend_internal.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#define CAPP_MODULE "cappend"
#define CAPP_MARKER "ctools_cappend_src"
#define CAPP_PATH_BYTES 8192
/* A block of rows is read with one call and written a tile at a time:
 * a tile's records and the Stata observations they fill stay in cache while
 * each variable is written (as ctools_rowstage.c); a block amortizes the
 * read. Blocks are claimed by whichever worker is free; at least
 * CAPP_BLOCKS_PER_THREAD per worker keeps the last ones from leaving the
 * others waiting, down to CAPP_BLOCK_MIN_BYTES. */
#define CAPP_TILE_BYTES ((size_t)64 * 1024)
#define CAPP_TILE_MAX_ROWS 256
#define CAPP_TILE_MIN_ROWS 16
#define CAPP_BLOCK_BYTES ((size_t)512 * 1024)
#define CAPP_BLOCK_MIN_BYTES ((size_t)64 * 1024)
#define CAPP_BLOCKS_PER_THREAD 8
/* SPI writes a worker should have before another worker is worth waking.
 * Ten files of 7,500 observations and 20 variables appended to 100,000
 * took 6.5 ms with 16,384 and 7.9 ms with 65,536, and files of 1M rows the
 * same (workload cappend_thresholds of benchmarks/diagnostics.do, built
 * with each value). */
#define CAPP_CELLS_PER_THREAD 16384

/* Read local `name` (without its leading underscore) into buf[cap]. 0 when
 * it is missing or longer than cap - 1 bytes. */
static int capp_local(const char *name, char *buf, size_t cap)
{
    char macro[64];
    if (cap < 2 || snprintf(macro, sizeof(macro), "_%s", name) >= (int)sizeof(macro))
        return 0;
    buf[0] = '\0';
    buf[cap - 1] = '\0';
    if (SF_macro_use(macro, buf, (int)cap) != 0)
        return 0;
    return strlen(buf) < cap - 1;
}

/* The file append opens for the using name in local `local`: .dta
 * added to a name without an extension, a leading ~ read as the home
 * directory in local __cappend_home. 1, or 0 for a URL, which the plugin
 * leaves to append, or a name it cannot read, or -1 without memory. */
static int capp_path_named(const char *local, char *out, size_t cap)
{
    char *raw = (char *)malloc(cap), home[CAPP_PATH_BYTES];
    if (!raw)
        return -1;
    int ok = capp_local(local, raw, cap);
    if (!capp_local("__cappend_home", home, sizeof(home)))
        home[0] = '\0';
    char lower[9] = "";
    for (size_t i = 0; ok && i < 8 && raw[i]; i++)
    {
        lower[i] = (char)(raw[i] >= 'A' && raw[i] <= 'Z' ? raw[i] - 'A' + 'a' : raw[i]);
        lower[i + 1] = '\0';
    }
    if (ok && (!strncmp(lower, "http://", 7) || !strncmp(lower, "https://", 8) ||
               !strncmp(lower, "ftp://", 6)))
        ok = 0;
    if (ok)
    {
        int tilde = home[0] && raw[0] == '~' && (!raw[1] || raw[1] == '/' || raw[1] == '\\');
        const char *rest = tilde ? raw + 1 : raw;
        const char *base = rest;
        for (const char *q = rest; *q; q++)
            if (*q == '/' || *q == '\\')
                base = q + 1;
        int n = snprintf(out, cap, "%s%s%s", tilde ? home : "", rest, strchr(base, '.') ? "" : ".dta");
        ok = n > 0 && (size_t)n < cap;
    }
    free(raw);
    return ok;
}

static int capp_path(char *out, size_t cap)
{
    return capp_path_named("__cappend_path", out, cap) > 0;
}

static ST_retcode capp_local_text(const char *name, const char *value)
{
    return SF_macro_save((char *)name, (char *)value);
}

static ST_retcode capp_local_u64(const char *name, uint64_t value)
{
    char buf[32];
    snprintf(buf, sizeof(buf), "%llu", (unsigned long long)value);
    return SF_macro_save((char *)name, buf);
}

/* 1 when name is one of the space-separated names of list. */
static int capp_listed(const char *list, const char *name)
{
    size_t n = strlen(name);
    const char *p = list;
    while (*p)
    {
        while (*p == ' ')
            p++;
        const char *q = p;
        while (*q && *q != ' ')
            q++;
        if ((size_t)(q - p) == n && n && !memcmp(p, name, n))
            return 1;
        p = q;
    }
    return 0;
}

/* The file's variable names, space-separated (owned; NULL on no memory). */
static char *capp_names(const ctools_dta_schema *s)
{
    size_t bytes = 1;
    for (size_t k = 0; k < s->nvars; k++)
        bytes += strlen(s->vars[k].name) + 1;
    char *out = (char *)malloc(bytes);
    if (!out)
        return NULL;
    char *at = out;
    for (size_t k = 0; k < s->nvars; k++)
    {
        size_t n = strlen(s->vars[k].name);
        if (k)
            *at++ = ' ';
        memcpy(at, s->vars[k].name, n);
        at += n;
    }
    *at = '\0';
    return out;
}

/* The file's storage-type codes, space-separated (owned; NULL on no memory). */
static char *capp_types(const ctools_dta_schema *s)
{
    char *out = (char *)malloc(s->nvars * 6 + 1);
    if (!out)
        return NULL;
    char *at = out;
    for (size_t k = 0; k < s->nvars; k++)
        at += sprintf(at, k ? " %u" : "%u", (unsigned)s->vars[k].type);
    *at = '\0';
    return out;
}

/* The file's storage types as Stata names them (byte .. double, str#,
 * strL), space-separated (owned; NULL on no memory). */
static char *capp_type_names(const ctools_dta_schema *s)
{
    char *out = (char *)malloc(s->nvars * 8 + 1);
    if (!out)
        return NULL;
    char *at = out;
    for (size_t k = 0; k < s->nvars; k++)
    {
        const uint16_t type = s->vars[k].type;
        const char *sep = k ? " " : "";
        switch (capp_kind_of(type))
        {
        case CAPP_BYTE:
            at += sprintf(at, "%sbyte", sep);
            break;
        case CAPP_INT:
            at += sprintf(at, "%sint", sep);
            break;
        case CAPP_LONG:
            at += sprintf(at, "%slong", sep);
            break;
        case CAPP_FLOAT:
            at += sprintf(at, "%sfloat", sep);
            break;
        case CAPP_DOUBLE:
            at += sprintf(at, "%sdouble", sep);
            break;
        case CAPP_STR:
            at += sprintf(at, "%sstr%u", sep, (unsigned)type);
            break;
        case CAPP_STRL:
            at += sprintf(at, "%sstrL", sep);
            break;
        default:
            at += sprintf(at, "%s?", sep);
            break;
        }
    }
    *at = '\0';
    return out;
}

/* 1 when a variable of the file attaches the value label name. */
static int capp_label_attached(const ctools_dta_schema *s, const char *name)
{
    for (size_t k = 0; k < s->nvars; k++)
        if (!strcmp(s->vars[k].value_label, name))
            return 1;
    return 0;
}

/* 1 when the file brings metadata append would copy into variables the
 * master has without the template: a characteristic (notes included), or a
 * variable whose value label the file does not define. The value labels the
 * file defines and attaches are listed apart (capp_attached_labels): append
 * copies those only when the master does not define them. */
static int capp_has_metadata(const ctools_dta_schema *s)
{
    if (s->nchars)
        return 1;
    for (size_t k = 0; k < s->nvars; k++)
        if (s->vars[k].value_label[0] && ctools_dta_schema_label_find(s, s->vars[k].value_label) < 0)
            return 1;
    return 0;
}

/* The value labels the file defines and some variable of it attaches,
 * space-separated, in the file's order of definitions: the order in which
 * append reports "(label ... already defined)" (owned; NULL on no memory). */
static char *capp_attached_labels(const ctools_dta_schema *s)
{
    size_t bytes = 1;
    for (size_t i = 0; i < s->nlabels; i++)
        bytes += strlen(s->labels[i].name) + 1;
    char *out = (char *)malloc(bytes);
    if (!out)
        return NULL;
    char *at = out;
    for (size_t i = 0; i < s->nlabels; i++)
    {
        if (!capp_label_attached(s, s->labels[i].name))
            continue;
        size_t n = strlen(s->labels[i].name);
        if (at != out)
            *at++ = ' ';
        memcpy(at, s->labels[i].name, n);
        at += n;
    }
    *at = '\0';
    return out;
}

/* Whether the plugin can append the file's records (see plan above). */
static int capp_plugin_route(const ctools_dta_schema *s, const char *path, const char *nowrite,
                             uint64_t n0, uint64_t want_nobs, uint64_t want_nvars)
{
    if (s->nobs != want_nobs || s->nvars != want_nvars || s->nvars == 0)
        return 0;
    if (n0 > (uint64_t)INT_MAX || s->nobs > (uint64_t)INT_MAX - n0)
        return 0;
    for (size_t k = 0; k < s->nvars; k++)
    {
        capp_kind kind = capp_kind_of(s->vars[k].type);
        if (kind == CAPP_STRL || kind == CAPP_BAD || capp_listed(nowrite, s->vars[k].name))
            return 0;
    }
    for (size_t i = 0; i < s->nchars; i++)
        if (!strcmp(s->chars[i].name, CAPP_MARKER))
            return 0;
    size_t *offsets = (size_t *)malloc(s->nvars * sizeof(size_t)), width = 0;
    if (!offsets)
        return 0;
    int bad = capp_layout(s, offsets, &width);
    free(offsets);
    capp_file f = {0};
    if (bad || capp_file_open(&f, path))
        return 0;
    int complete = capp_records_complete(s, width, f.size);
    capp_file_close(&f);
    return complete;
}

/* plan (write 0) and template (write 1) */
static ST_retcode capp_plan(const char *args, int write)
{
    double t0 = ctools_timer_seconds();
    uint64_t n0 = 0, want_nobs = 0, want_nvars = 0, nwlen = 0;
    if (ctools_parse_u64_option(args, "n0", &n0) != CTOOLS_PARSE_OK ||
        ctools_parse_u64_option(args, "nobs", &want_nobs) != CTOOLS_PARSE_OK ||
        ctools_parse_u64_option(args, "nvars", &want_nvars) != CTOOLS_PARSE_OK ||
        ctools_parse_u64_option(args, "nwlen", &nwlen) != CTOOLS_PARSE_OK ||
        nwlen > ((uint64_t)1 << 30))
    {
        ctools_error(CAPP_MODULE, "invalid plan arguments");
        return 198;
    }
    char *path = (char *)malloc(CAPP_PATH_BYTES), *tpl = (char *)malloc(CAPP_PATH_BYTES);
    char *nowrite = (char *)malloc((size_t)nwlen + 2);
    if (!path || !tpl || !nowrite)
    {
        free(path);
        free(tpl);
        free(nowrite);
        return 920;
    }
    ST_retcode rc = 0;
    tpl[0] = '\0';
    int readable = capp_path(path, CAPP_PATH_BYTES) &&
                   (!write || capp_local("__cappend_tpl", tpl, CAPP_PATH_BYTES));
    if (!nwlen)
        nowrite[0] = '\0';
    else if (!capp_local("__cappend_nowrite", nowrite, (size_t)nwlen + 2))
        readable = 0;

    ctools_dta_schema s;
    ctools_dta_schema_init(&s);
    char msg[256] = "";
    const char *route = "native";
    char *names = NULL, *types = NULL, *tnames = NULL, *vlabs = NULL;
    int metadata = 1;
    if (readable)
    {
        int read_rc = ctools_dta_schema_read(path, &s, msg, sizeof(msg));
        if (read_rc == 920)
            rc = 920;
        else if (!read_rc)
        {
            names = capp_names(&s);
            types = capp_types(&s);
            tnames = capp_type_names(&s);
            vlabs = capp_attached_labels(&s);
            metadata = capp_has_metadata(&s);
            if (!names || !types || !tnames || !vlabs)
                rc = 920;
            else if (!capp_plugin_route(&s, path, nowrite, n0, want_nobs, want_nvars))
                ;
            else if (!write)
                route = "plugin";
            else
            {
                char text[24];
                for (size_t k = 0; k < s.nvars && !rc; k++)
                {
                    snprintf(text, sizeof(text), "%zu", k + 1);
                    rc = ctools_dta_schema_char_add(&s, s.vars[k].name, CAPP_MARKER, text);
                }
                /* a template that cannot be written leaves the file to append */
                if (!rc && !ctools_dta_schema_write(tpl, &s, msg, sizeof(msg)))
                    route = "plugin";
            }
        }
    }
    if (!rc)
        rc = capp_local_text("_cappend_route", route);
    if (!rc)
        rc = capp_local_u64("_cappend_N", s.nobs);
    if (!rc)
        rc = capp_local_text("_cappend_names", names ? names : "");
    if (!rc)
        rc = capp_local_text("_cappend_types", types ? types : "");
    if (!rc)
        rc = capp_local_text("_cappend_tnames", tnames ? tnames : "");
    if (!rc)
        rc = capp_local_text("_cappend_meta", metadata ? "1" : "0");
    if (!rc)
        rc = capp_local_text("_cappend_vlabs", vlabs ? vlabs : "");
    if (!rc)
        rc = ctools_scal_save("_cappend_time_plan", ctools_timer_seconds() - t0);
    ctools_dta_schema_free(&s);
    free(names);
    free(types);
    free(tnames);
    free(vlabs);
    free(path);
    free(tpl);
    free(nowrite);
    return rc;
}

/* ------------------------------------------------------------------------
 * fill
 * ------------------------------------------------------------------------ */

typedef struct
{
    ST_int var;     /* plugin variable */
    capp_kind kind; /* CAPP_BYTE .. CAPP_STR */
    size_t offset;  /* within a record */
    size_t width;   /* str#: bytes */
} capp_col;

static int capp_threads(size_t nobs, size_t ncols)
{
#ifdef _OPENMP
    int threads = ctools_get_max_threads();
    if (threads < 1)
        threads = 1;
    size_t cells = ncols && nobs > SIZE_MAX / ncols ? SIZE_MAX : nobs * ncols;
    if (cells / CAPP_CELLS_PER_THREAD < (size_t)threads)
        threads = (int)(cells / CAPP_CELLS_PER_THREAD);
    return threads < 1 ? 1 : threads;
#else
    (void)nobs;
    (void)ncols;
    return 1;
#endif
}

static void capp_record_error(atomic_int *error, int rc)
{
    int expected = 0;
    atomic_compare_exchange_strong(error, &expected, rc);
}

/* A value for SF_vstore: computed nonfinite values are system missing, as
 * the shared stores make them (ctools_transport_internal.h). */
static inline ST_retcode capp_vstore(ST_int var, ST_int obs, double value)
{
    return SF_vstore(var, obs, isfinite(value) ? value : SV_missval);
}

/* set obs left the new observations missing: a system missing value is
 * not written again */
#define CAPP_STORE_LOOP(DECODE)                                                                    \
    for (size_t i = 0; i < count && !store_rc; i++, p += width)                                    \
    {                                                                                              \
        double v_ = DECODE(p);                                                                     \
        if (v_ != miss)                                                                            \
            store_rc = capp_vstore(c->var, obs + (ST_int)i, v_);                                   \
    }

/* Write rows [0, count) of a tile whose first record is at tile, to
 * observations obs ... Returns the SPI's return code. */
static ST_retcode capp_store_tile(const unsigned char *tile, size_t count, size_t width,
                                  const capp_col *cols, size_t ncols, ST_int gvar, double gval,
                                  ST_int obs, char *sbuf)
{
    ST_retcode store_rc = 0;
    const double miss = SV_missval;
    for (size_t j = 0; j < ncols && !store_rc; j++)
    {
        const capp_col *c = &cols[j];
        const unsigned char *p = tile + c->offset;
        switch (c->kind)
        {
        case CAPP_BYTE:
            CAPP_STORE_LOOP(capp_byte)
            break;
        case CAPP_INT:
            CAPP_STORE_LOOP(capp_int)
            break;
        case CAPP_LONG:
            CAPP_STORE_LOOP(capp_long)
            break;
        case CAPP_FLOAT:
            CAPP_STORE_LOOP(capp_float)
            break;
        case CAPP_DOUBLE:
            CAPP_STORE_LOOP(capp_double)
            break;
        case CAPP_STR:
            for (size_t i = 0; i < count && !store_rc; i++, p += width)
            {
                /* set obs left the observation empty */
                if (!p[0])
                    continue;
                /* a cell whose last byte is a NUL ends inside the record,
                 * where SF_sstore can read it; only the others (full width,
                 * or bytes after the terminator) are copied and terminated */
                const char *text = (const char *)p;
                if (p[c->width - 1])
                {
                    capp_string(p, c->width, sbuf);
                    text = sbuf;
                }
                store_rc = SF_sstore(c->var, obs + (ST_int)i, (char *)text);
            }
            break;
        default:
            break;
        }
    }
    for (size_t i = 0; gvar && i < count && !store_rc; i++)
        store_rc = SF_vstore(gvar, obs + (ST_int)i, gval);
    return store_rc;
}

typedef struct
{
    double read_seconds; /* summed over workers */
    int threads;
} capp_fill_stats;

/* Fill observations obs1 .. obs1 + nobs - 1. Returns 0 or a Stata return
 * code: 1 (Break), 459 (SPI write), 692 (file read) or 920. */
static int capp_fill_rows(const capp_file *f, const ctools_dta_schema *s, size_t width,
                          const capp_col *cols, size_t ncols, ST_int gvar, double gval, size_t obs1,
                          size_t nobs, capp_fill_stats *stats)
{
    size_t tile_rows = width ? CAPP_TILE_BYTES / width : CAPP_TILE_MAX_ROWS;
    if (tile_rows > CAPP_TILE_MAX_ROWS)
        tile_rows = CAPP_TILE_MAX_ROWS;
    if (tile_rows < CAPP_TILE_MIN_ROWS)
        tile_rows = CAPP_TILE_MIN_ROWS;
    const int threads = capp_threads(nobs, ncols + (gvar ? 1 : 0));
    const size_t tile_bytes = tile_rows * (width ? width : 1);
    size_t block_bytes = nobs * (width ? width : 1) / ((size_t)threads * CAPP_BLOCKS_PER_THREAD);
    if (block_bytes > CAPP_BLOCK_BYTES)
        block_bytes = CAPP_BLOCK_BYTES;
    if (block_bytes < CAPP_BLOCK_MIN_BYTES)
        block_bytes = CAPP_BLOCK_MIN_BYTES;
    size_t tiles_per_block = block_bytes / tile_bytes;
    if (tiles_per_block < 1)
        tiles_per_block = 1;
    const size_t block_rows = tile_rows * tiles_per_block;
    const size_t nblocks = (nobs + block_rows - 1) / block_rows;
    atomic_size_t next = 0;
    atomic_int error = 0;
    double read_seconds = 0;
    stats->threads = threads;
    (void)threads;
#pragma omp parallel num_threads(threads) if (threads > 1) reduction(+ : read_seconds)
    {
        unsigned char *block = (unsigned char *)malloc(block_rows * width + 1);
        char *sbuf = (char *)malloc(CTOOLS_DTA_CODE_STR_MAX + 1);
        if (!block || !sbuf)
            capp_record_error(&error, 920);
        while (block && sbuf && !atomic_load(&error))
        {
            size_t b = atomic_fetch_add(&next, 1);
            if (b >= nblocks)
                break;
            if (ctools_cancel_requested())
            {
                capp_record_error(&error, 1);
                break;
            }
            const size_t row0 = b * block_rows;
            const size_t n = nobs - row0 < block_rows ? nobs - row0 : block_rows;
            double r0 = ctools_timer_seconds();
            int read_rc = capp_file_read(f, block, n * width, s->data_offset + row0 * width);
            read_seconds += ctools_timer_seconds() - r0;
            if (read_rc)
            {
                capp_record_error(&error, read_rc);
                break;
            }
            for (size_t t = 0; t < n; t += tile_rows)
            {
                size_t count = n - t < tile_rows ? n - t : tile_rows;
                ST_retcode src = capp_store_tile(block + t * width, count, width, cols, ncols, gvar,
                                                 gval, (ST_int)(obs1 + row0 + t), sbuf);
                if (src)
                {
                    capp_record_error(&error, src == 1 ? 1 : 459);
                    break;
                }
            }
        }
        free(block);
        free(sbuf);
    }
    stats->read_seconds = read_seconds / (threads > 0 ? threads : 1);
    return atomic_load(&error);
}

/* Fill observations obs1 .. obs1 + nobs - 1 from the file at path; column
 * j of the varlist (1-based, j <= ncols_in) takes file column colno[j - 1];
 * gen > 0 goes into the last variable. Adds to stats. */
static ST_retcode capp_fill_file(const char *path, uint64_t obs1, uint64_t nobs, int gen,
                                 const int *colno, size_t ncols_in, ST_int nv, int fault,
                                 capp_fill_stats *stats)
{
    capp_col *cols = (capp_col *)malloc((ncols_in ? ncols_in : 1) * sizeof(capp_col));
    size_t *offsets = NULL;
    ctools_dta_schema s;
    ctools_dta_schema_init(&s);
    capp_file f = {0};
    ST_retcode rc = cols ? 0 : 920;
    char msg[256] = "";
    if (!rc && (rc = ctools_dta_schema_read(path, &s, msg, sizeof(msg))) != 0)
        ctools_error(CAPP_MODULE, "%s", msg);
    size_t width = 0;
    if (!rc)
    {
        offsets = (size_t *)malloc((s.nvars ? s.nvars : 1) * sizeof(size_t));
        if (!offsets)
            rc = 920;
        else if (capp_layout(&s, offsets, &width) || s.nobs != nobs)
        {
            ctools_error(CAPP_MODULE, "the file differs from its plan");
            rc = 610;
        }
    }
    if (!rc && (rc = capp_file_open(&f, path)) != 0)
        ctools_error(CAPP_MODULE, "file %s could not be opened", path);
    if (!rc && !capp_records_complete(&s, width, f.size))
    {
        ctools_error(CAPP_MODULE, "file %s is incomplete", path);
        rc = 610;
    }
    size_t ncols = 0;
    for (size_t j = 0; j < ncols_in && !rc; j++)
    {
        int k = colno[j];
        if (k < 1 || (size_t)k > s.nvars)
        {
            ctools_error(CAPP_MODULE, "invalid column %d", k);
            rc = 198;
            break;
        }
        const ST_int var = (ST_int)(j + 1);
        capp_kind kind = capp_kind_of(s.vars[k - 1].type);
        int target_string = SF_var_is_string(var) ? 1 : 0;
        if (kind == CAPP_STRL || (kind == CAPP_STR && SF_var_is_strl(var)))
        {
            ctools_error(CAPP_MODULE, "strL values cannot be written here");
            rc = 198;
            break;
        }
        if ((kind == CAPP_STR) != target_string)
            continue; /* force: the observations stay missing or empty */
        cols[ncols].var = var;
        cols[ncols].kind = kind;
        cols[ncols].offset = offsets[k - 1];
        cols[ncols].width = kind == CAPP_STR ? s.vars[k - 1].type : 0;
        ncols++;
    }
    ST_int gvar = gen > 0 ? nv : 0;
    if (!rc && nobs && (ncols || gvar))
    {
        capp_fill_stats one = {0, 1};
        rc = capp_fill_rows(&f, &s, width, cols, ncols, gvar, (double)gen, (size_t)obs1,
                            (size_t)(fault ? nobs / 2 : nobs), &one);
        if (!rc && fault)
            rc = 920;
        if (rc == 692)
            ctools_error(CAPP_MODULE, "file %s could not be read", path);
        stats->read_seconds += one.read_seconds;
        if (one.threads > stats->threads)
            stats->threads = one.threads;
    }
    capp_file_close(&f);
    ctools_dta_schema_free(&s);
    free(offsets);
    free(cols);
    return rc;
}

static ST_retcode capp_fill(const char *args)
{
    double t0 = ctools_timer_seconds();
    uint64_t obs1 = 0, nobs = 0;
    int gen = 0, fault = 0, nfiles = 1;
    /* fault=1 (validation hook): write half of the observations (of the
     * first file), then fail as on memory */
    if (ctools_parse_int_option(args, "fault", &fault) == CTOOLS_PARSE_INVALID ||
        ctools_parse_int_option(args, "nfiles", &nfiles) == CTOOLS_PARSE_INVALID)
        return 198;
    if (ctools_parse_u64_option(args, "obs1", &obs1) != CTOOLS_PARSE_OK ||
        ctools_parse_u64_option(args, "nobs", &nobs) != CTOOLS_PARSE_OK ||
        ctools_parse_int_option(args, "gen", &gen) != CTOOLS_PARSE_OK || gen < 0 || obs1 < 1 ||
        nfiles < 1 || nfiles > 1000000)
    {
        ctools_error(CAPP_MODULE, "invalid fill arguments");
        return 198;
    }
    const ST_int nv = SF_nvars();
    const size_t ncols_in = (size_t)nv - (gen > 0 ? 1 : 0);
    if (nv < (gen > 0 ? 1 : 0) || obs1 - 1 > (uint64_t)SF_nobs() ||
        nobs > (uint64_t)SF_nobs() - (obs1 - 1))
    {
        ctools_error(CAPP_MODULE, "the observations to fill are not in the data");
        return 198;
    }
    char *path = (char *)malloc(CAPP_PATH_BYTES);
    size_t cols_cap = ncols_in * 12 + 16, list_cap = (size_t)nfiles * 24 + 16;
    char *cols_text = (char *)malloc(cols_cap);
    char *list = (char *)malloc(list_cap);
    int *colno = (int *)malloc((ncols_in ? ncols_in : 1) * sizeof(int));
    uint64_t *counts = (uint64_t *)malloc((size_t)nfiles * sizeof(uint64_t));
    int *gens = (int *)malloc((size_t)nfiles * sizeof(int));
    ST_retcode rc = 0;
    if (!path || !cols_text || !list || !colno || !counts || !gens)
        rc = 920;
    if (!rc && !capp_local("__cappend_cols", cols_text, cols_cap))
    {
        ctools_error(CAPP_MODULE, "the columns were not given");
        rc = 198;
    }
    if (!rc)
    {
        const char *cursor = cols_text;
        while (*cursor == ' ')
            cursor++;
        if (!strncmp(cursor, "all", 3) && !cursor[3 + strspn(cursor + 3, " ")])
        {
            for (size_t j = 0; j < ncols_in; j++)
                colno[j] = (int)(j + 1);
        }
        else if (ncols_in && ctools_parse_int_array(colno, ncols_in, &cursor) != 0)
        {
            ctools_error(CAPP_MODULE, "invalid column list");
            rc = 198;
        }
    }
    /* several files: their observation counts and marker values in locals
     * __cappend_nobs and __cappend_gens, their names in __cappend_path1 ... */
    if (!rc && nfiles == 1)
    {
        counts[0] = nobs;
        gens[0] = gen;
    }
    else if (!rc)
    {
        const char *cursor = list;
        uint64_t total = 0;
        int ok = capp_local("__cappend_nobs", list, list_cap);
        for (int i = 0; ok && i < nfiles; i++)
        {
            char *end = NULL;
            while (*cursor == ' ')
                cursor++;
            unsigned long long v = strtoull(cursor, &end, 10);
            ok = end != cursor && total + v >= total;
            counts[i] = (uint64_t)v;
            total += v;
            cursor = end;
        }
        ok = ok && total == nobs;
        for (int i = 0; ok && i < nfiles; i++)
            gens[i] = 0;
        if (ok && gen > 0)
        {
            cursor = list;
            ok = capp_local("__cappend_gens", list, list_cap) &&
                 ctools_parse_int_array(gens, (size_t)nfiles, &cursor) == 0;
            for (int i = 0; ok && i < nfiles; i++)
                ok = gens[i] > 0;
        }
        if (!ok)
        {
            ctools_error(CAPP_MODULE, "invalid list of files");
            rc = 198;
        }
    }
    capp_fill_stats stats = {0, 1};
    double t_fill = ctools_timer_seconds(), t_setup = 0;
    uint64_t at = obs1;
    for (int i = 0; i < nfiles && !rc; i++)
    {
        double t1 = ctools_timer_seconds();
        char name[32];
        snprintf(name, sizeof(name), nfiles == 1 ? "__cappend_path" : "__cappend_path%d", i + 1);
        const int named = capp_path_named(name, path, CAPP_PATH_BYTES);
        if (named < 0)
        {
            ctools_error_alloc(CAPP_MODULE);
            rc = 920;
            break;
        }
        if (!named)
        {
            ctools_error(CAPP_MODULE, "the file was not given");
            rc = 198;
            break;
        }
        t_setup += ctools_timer_seconds() - t1;
        rc = capp_fill_file(path, at, counts[i], gens[i], colno, ncols_in, nv, i == 0 && fault,
                            &stats);
        at += counts[i];
    }
    double t_end = ctools_timer_seconds();
    if (!rc)
    {
        rc = ctools_scal_save("_cappend_time_fill", t_end - t_fill - t_setup);
        if (!rc)
            rc = ctools_scal_save("_cappend_time_read", stats.read_seconds);
        if (!rc)
            rc = ctools_scal_save("_cappend_time_setup", t_fill - t0 + t_setup);
        if (!rc)
            rc = ctools_scal_save("_cappend_threads_max", (double)stats.threads);
        if (!rc)
            rc = ctools_scal_save("_cappend_openmp_enabled", (double)CTOOLS_OPENMP_ENABLED);
    }
    free(path);
    free(cols_text);
    free(list);
    free(colno);
    free(counts);
    free(gens);
    return rc;
}

/* ------------------------------------------------------------------------
 * copy
 * ------------------------------------------------------------------------ */

/* Rows of a copy a worker claims at a time (tiles of CAPP_TILE_MAX_ROWS:
 * the source and target observations of a tile stay in cache while each
 * variable is copied) */
#define CAPP_COPY_CHUNK_ROWS 2048

static ST_retcode capp_copy(const char *args)
{
    double t0 = ctools_timer_seconds();
    int k = 0;
    if (ctools_parse_int_option(args, "n", &k) != CTOOLS_PARSE_OK || k < 1 || SF_nvars() != 2 * k)
    {
        ctools_error(CAPP_MODULE, "invalid copy arguments");
        return 198;
    }
    unsigned char *is_str = (unsigned char *)malloc((size_t)k);
    if (!is_str)
        return 920;
    for (int j = 0; j < k; j++)
    {
        int s = SF_var_is_string(j + 1) ? 1 : 0;
        if (s != (SF_var_is_string(k + j + 1) ? 1 : 0) || SF_var_is_strl(j + 1) ||
            SF_var_is_strl(k + j + 1))
        {
            free(is_str);
            ctools_error(CAPP_MODULE, "invalid copy variables");
            return 198;
        }
        is_str[j] = (unsigned char)s;
    }
    /* Each observation of variable j goes into variable k + j, which st_addvar
     * made without filling it: every cell is written, missing values and
     * empty strings included. One read and one write through the SPI per
     * cell, row tile by row tile, without staging the columns. */
    const size_t nobs = (size_t)SF_nobs();
    const size_t nchunks = (nobs + CAPP_COPY_CHUNK_ROWS - 1) / CAPP_COPY_CHUNK_ROWS;
    const int threads = capp_threads(nobs, (size_t)k);
    atomic_size_t next = 0;
    atomic_int error = 0;
    (void)threads;
#pragma omp parallel num_threads(threads) if (threads > 1)
    {
        char *sbuf = (char *)malloc(CTOOLS_DTA_CODE_STR_MAX + 1);
        if (!sbuf)
            capp_record_error(&error, 920);
        while (sbuf && !atomic_load(&error))
        {
            size_t c = atomic_fetch_add(&next, 1);
            if (c >= nchunks)
                break;
            if (ctools_cancel_requested())
            {
                capp_record_error(&error, 1);
                break;
            }
            const size_t row_end = (c + 1) * CAPP_COPY_CHUNK_ROWS < nobs
                                       ? (c + 1) * CAPP_COPY_CHUNK_ROWS
                                       : nobs;
            for (size_t r0 = c * CAPP_COPY_CHUNK_ROWS; r0 < row_end && !atomic_load(&error);
                 r0 += CAPP_TILE_MAX_ROWS)
            {
                const ST_int o1 = (ST_int)r0 + 1;
                const ST_int o2 = (ST_int)(row_end - r0 < CAPP_TILE_MAX_ROWS
                                               ? row_end
                                               : r0 + CAPP_TILE_MAX_ROWS);
                ST_retcode src = 0;
                for (int j = 0; j < k && !src; j++)
                {
                    const ST_int from = j + 1, to = k + j + 1;
                    if (is_str[j])
                    {
                        for (ST_int o = o1; o <= o2 && !src; o++)
                        {
                            sbuf[0] = '\0';
                            src = SF_sdata(from, o, sbuf);
                            if (!src)
                                src = SF_sstore(to, o, sbuf);
                        }
                    }
                    else
                    {
                        for (ST_int o = o1; o <= o2 && !src; o++)
                        {
                            double v;
                            src = SF_vdata(from, o, &v);
                            if (!src)
                                src = SF_vstore(to, o, v);
                        }
                    }
                }
                if (src)
                    capp_record_error(&error, src == 1 ? 1 : 459);
            }
        }
        free(sbuf);
    }
    free(is_str);
    ST_retcode out = (ST_retcode)atomic_load(&error);
    if (!out)
        out = ctools_scal_save("_cappend_time_widen", ctools_timer_seconds() - t0);
    return out;
}

/* ------------------------------------------------------------------------
 * zero
 * ------------------------------------------------------------------------ */

/* zero: 0 into every observation of the one variable of the varlist (the
 * generate() marker, made without filling it) */
static ST_retcode capp_zero(void)
{
    if (SF_nvars() != 1 || SF_var_is_string(1))
    {
        ctools_error(CAPP_MODULE, "invalid zero arguments");
        return 198;
    }
    const size_t nobs = (size_t)SF_nobs();
    const size_t nchunks = (nobs + CAPP_COPY_CHUNK_ROWS - 1) / CAPP_COPY_CHUNK_ROWS;
    const int threads = capp_threads(nobs, 1);
    atomic_size_t next = 0;
    atomic_int error = 0;
    (void)threads;
#pragma omp parallel num_threads(threads) if (threads > 1)
    {
        for (;;)
        {
            size_t c = atomic_fetch_add(&next, 1);
            if (c >= nchunks || atomic_load(&error))
                break;
            const size_t row_end = (c + 1) * CAPP_COPY_CHUNK_ROWS < nobs
                                       ? (c + 1) * CAPP_COPY_CHUNK_ROWS
                                       : nobs;
            for (size_t r = c * CAPP_COPY_CHUNK_ROWS; r < row_end; r++)
                if (SF_vstore(1, (ST_int)r + 1, 0.0))
                {
                    capp_record_error(&error, 459);
                    break;
                }
        }
    }
    return (ST_retcode)atomic_load(&error);
}

ST_retcode cappend_main(const char *args)
{
    ctools_timer_init();
    while (*args == ' ')
        args++;
    if (!strncmp(args, "plan", 4) && (args[4] == ' ' || !args[4]))
        return capp_plan(args + 4, 0);
    if (!strncmp(args, "template", 8) && (args[8] == ' ' || !args[8]))
        return capp_plan(args + 8, 1);
    if (!strncmp(args, "fill", 4) && (args[4] == ' ' || !args[4]))
        return capp_fill(args + 4);
    if (!strncmp(args, "copy", 4) && (args[4] == ' ' || !args[4]))
        return capp_copy(args + 4);
    if (!strncmp(args, "zero", 4) && (args[4] == ' ' || !args[4]))
        return capp_zero();
    ctools_error(CAPP_MODULE, "unknown subcommand");
    return 198;
}
