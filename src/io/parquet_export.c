/* cexport parquet: the Stata side of the Parquet writer.
 *
 *   cparquet write nvars=# codec=# rowgroup=# select=all|marker [level=#]
 *                  [nometa] [nolabel] [threads(#)]
 *
 * codec: 0 uncompressed, 1 Snappy, 2 Gzip.
 *
 * The plugin is called with the variables to export (and, for select(marker),
 * the sample marker last). The ado file describes them in locals, as Stata's
 * plugin interface cannot read storage types, formats or labels:
 *
 *   cpq_file      the file to write (absolute path)
 *   cpq_n<j>      name of variable j      cpq_t<j>  storage type
 *   cpq_f<j>      display format          cpq_l<j>  variable label
 *   cpq_v<j>      value label name
 *   cpq_lblfile   label save output for the value labels used, or empty
 *   cpq_dtalabel  the data label          cpq_sortedby  the sort order
 *
 * Rows are written in row groups of rowgroup() selected observations. A row
 * group's columns are loaded from Stata in batches of at most about 256 MB
 * and handed to parquet_writer.c, which encodes their pages in parallel. The
 * file is written under a temporary name beside the target and renamed
 * when complete, so a failed or interrupted export leaves no partial file.
 *
 * Stata metadata go into the file's key-value metadata under the keys parqit
 * uses (see csql_meta_parquet.c), which csql reads back. Results are locals:
 * cpq_N, cpq_k, cpq_groups, cpq_bytes, and the phase times cpq_t_*. */
#include "cparquet.h"
#include "parquet_write.h"

#include <errno.h>
#include <stdatomic.h>
#include <stdlib.h>
#include <string.h>

#include "ctools_cancel.h"
#include "ctools_config.h"
#include "ctools_data.h"
#include "ctools_data_io.h"
#include "ctools_file.h"
#include "ctools_parse.h"
#include "ctools_runtime.h"
#include "stplugin.h"

#define CPQ_BATCH_BYTES ((size_t)256 << 20)
#define CPQ_DEFAULT_GROUP 1048576

typedef struct
{
    char name[130];
    char type[12];
    char format[64];
    char label[1024];
    char vallab[130];
    pqw_kind kind;
    int strl;
    size_t row_bytes; /* in memory once loaded, per row (an estimate for text) */
} cpq_var;

/* A strL variable's values of a row group: one block of bytes */
typedef struct
{
    char **ptr;
    uint32_t *len;
    char *bytes;
} cpq_strl;

static void strl_free(cpq_strl *s)
{
    free(s->ptr);
    free(s->len);
    free(s->bytes);
    memset(s, 0, sizeof(*s));
}

static inline ST_int obs_of(const perm_idx_t *map, size_t first_obs, size_t row)
{
    return (ST_int)(map ? map[row] : first_obs + row);
}

/* Rows r..r+m-1 of strL variable var: lengths, then the bytes, in parallel */
static int read_strl(int var, const perm_idx_t *map, size_t first_obs, size_t r, size_t m, int threads,
                     cpq_strl *out)
{
    out->len = malloc((m ? m : 1) * sizeof(uint32_t));
    out->ptr = malloc((m ? m : 1) * sizeof(char *));
    size_t *off = malloc((m + 1) * sizeof(size_t));
    if (!out->len || !out->ptr || !off)
    {
        free(off);
        return 920;
    }
    atomic_int bad = 0;
#pragma omp parallel for schedule(static) num_threads(threads) if (m > 4096 && threads > 1)
    for (long long i = 0; i < (long long)m; i++)
    {
        ST_int l = SF_sdatalen(var, obs_of(map, first_obs, r + (size_t)i));
        if (l < 0 || (unsigned long long)l > (unsigned long long)INT32_MAX)
        {
            atomic_store(&bad, 1);
            l = 0;
        }
        out->len[i] = (uint32_t)l;
    }
    off[0] = 0;
    for (size_t i = 0; i < m; i++)
        off[i + 1] = off[i] + (size_t)out->len[i] + 1;
    if (!atomic_load(&bad))
    {
        out->bytes = malloc(off[m] ? off[m] : 1);
        if (!out->bytes)
        {
            free(off);
            return 920;
        }
#pragma omp parallel for schedule(dynamic, 1024) num_threads(threads) if (m > 4096 && threads > 1)
        for (long long i = 0; i < (long long)m; i++)
        {
            char *dst = out->bytes + off[i];
            uint32_t l = out->len[i];
            out->ptr[i] = dst;
            if (l && SF_strldata(var, obs_of(map, first_obs, r + (size_t)i), dst, (ST_int)l + 1) != (ST_int)l)
                atomic_store(&bad, 1);
            dst[l] = '\0';
        }
    }
    free(off);
    return atomic_load(&bad) ? 459 : 0;
}

typedef struct
{
    char *p;
    size_t n, cap;
    int failed;
} cpq_text;

static void tx_put(cpq_text *t, const char *s, size_t n)
{
    if (t->failed)
        return;
    if (t->cap - t->n < n + 1)
    {
        size_t cap = t->cap ? t->cap : 1024;
        while (cap - t->n < n + 1)
            cap *= 2;
        char *p = realloc(t->p, cap);
        if (!p)
        {
            t->failed = 1;
            return;
        }
        t->p = p;
        t->cap = cap;
    }
    memcpy(t->p + t->n, s, n);
    t->n += n;
    t->p[t->n] = '\0';
}

static void tx_str(cpq_text *t, const char *s)
{
    tx_put(t, s, strlen(s));
}

/* s as a JSON string (UTF-8 bytes pass through) */
static void tx_json(cpq_text *t, const char *s, size_t n)
{
    tx_put(t, "\"", 1);
    size_t start = 0;
    for (size_t i = 0; i < n; i++)
    {
        unsigned char c = (unsigned char)s[i];
        if (c >= 0x20 && c != '"' && c != '\\')
            continue;
        tx_put(t, s + start, i - start);
        char esc[8];
        if (c == '"' || c == '\\')
            snprintf(esc, sizeof(esc), "\\%c", c);
        else if (c == '\n')
            snprintf(esc, sizeof(esc), "\\n");
        else if (c == '\t')
            snprintf(esc, sizeof(esc), "\\t");
        else if (c == '\r')
            snprintf(esc, sizeof(esc), "\\r");
        else
            snprintf(esc, sizeof(esc), "\\u%04x", c);
        tx_str(t, esc);
        start = i + 1;
    }
    tx_put(t, s + start, n - start);
    tx_put(t, "\"", 1);
}

static void read_local(const char *name, char *buf, size_t cap)
{
    char key[64];
    snprintf(key, sizeof(key), "_%s", name);
    buf[0] = '\0';
    if (SF_macro_use(key, buf, (int)cap) != 0)
        buf[0] = '\0';
    buf[cap - 1] = '\0';
}

static char *read_long_local(const char *name, size_t len)
{
    char *buf = malloc(len + 2);
    if (!buf)
        return NULL;
    read_local(name, buf, len + 2);
    return buf;
}

static int save_local(const char *name, const char *value)
{
    char key[64];
    snprintf(key, sizeof(key), "_%s", name);
    return SF_macro_save(key, (char *)value);
}

static int save_number(const char *name, double v)
{
    char buf[64];
    snprintf(buf, sizeof(buf), "%.17g", v);
    return save_local(name, buf);
}

static int is_time_format(const char *f, const char *unit)
{
    if (*f == '%')
        f++;
    if (*f == '-')
        f++;
    return f[0] == 't' && f[1] == unit[0];
}

static pqw_kind kind_of(const cpq_var *v)
{
    const char *t = v->type;
    if (!strncmp(t, "str", 3))
        return PQW_STRING;
    if (is_time_format(v->format, "d"))
        return PQW_DATE;
    if (!strcmp(t, "byte"))
        return PQW_INT8;
    if (!strcmp(t, "int"))
        return PQW_INT16;
    if (!strcmp(t, "long"))
        return PQW_INT32;
    if (!strcmp(t, "float"))
        return PQW_FLOAT;
    return is_time_format(v->format, "c") ? PQW_TIMESTAMP : PQW_DOUBLE;
}

static const char *codec_name(int codec)
{
    return codec == PQW_CODEC_GZIP ? "gzip" : codec == PQW_CODEC_SNAPPY ? "snappy" : "uncompressed";
}

/* ---------------------------------------------------------------------------
   Value labels from label save: lines
       label define <name> <value> `"<text>"', modify
   --------------------------------------------------------------------------- */
typedef struct
{
    char name[130];
    cpq_text entries; /* the JSON array body */
    int count;
} cpq_label;

static int parse_labels(const char *path, cpq_label **out, int *nout)
{
    *out = NULL;
    *nout = 0;
    if (!path || !*path)
        return 0;
    FILE *f = ctools_fopen(path, "rb");
    if (!f)
        return 603;
    size_t cap = 4096;
    char *line = malloc(cap);
    cpq_label *labs = NULL;
    int n = 0, capl = 0, rc = line ? 0 : 920;
    while (!rc)
    {
        /* one line, any length */
        size_t len = 0;
        int c;
        while ((c = fgetc(f)) != EOF && c != '\n')
        {
            if (len + 2 > cap)
            {
                char *p = realloc(line, cap * 2);
                if (!p)
                {
                    rc = 920;
                    break;
                }
                line = p;
                cap *= 2;
            }
            line[len++] = (char)c;
        }
        if (rc)
            break;
        if (len && line[len - 1] == '\r')
            len--;
        line[len] = '\0';
        if (c == EOF && !len)
            break;
        static const char head[] = "label define ";
        static const char tail[] = "\"', modify";
        size_t tl = sizeof(tail) - 1;
        if (strncmp(line, head, sizeof(head) - 1) || len < tl || strcmp(line + len - tl, tail))
        {
            if (c == EOF)
                break;
            continue;
        }
        char *p = line + sizeof(head) - 1, *name = p;
        while (*p && *p != ' ')
            p++;
        if (!*p)
            continue;
        *p++ = '\0';
        char *value = p;
        while (*p && *p != ' ')
            p++;
        if (!*p)
            continue;
        *p++ = '\0';
        if (p[0] != '`' || p[1] != '"')
            continue;
        char *text = p + 2;
        size_t textlen = (size_t)(line + len - tl - text);
        int k = n - 1;
        if (k < 0 || strcmp(labs[k].name, name))
        {
            for (k = 0; k < n && strcmp(labs[k].name, name); k++)
                ;
            if (k == n)
            {
                if (n == capl)
                {
                    int nc = capl ? capl * 2 : 8;
                    cpq_label *q = realloc(labs, (size_t)nc * sizeof(*q));
                    if (!q)
                    {
                        rc = 920;
                        break;
                    }
                    labs = q;
                    capl = nc;
                }
                memset(&labs[n], 0, sizeof(labs[n]));
                snprintf(labs[n].name, sizeof(labs[n].name), "%s", name);
                k = n++;
            }
        }
        cpq_label *L = &labs[k];
        tx_str(&L->entries, L->count ? ",[" : "[");
        tx_json(&L->entries, value, strlen(value));
        tx_put(&L->entries, ",", 1);
        tx_json(&L->entries, text, textlen);
        tx_put(&L->entries, "]", 1);
        L->count++;
        if (L->entries.failed)
            rc = 920;
        if (c == EOF)
            break;
    }
    free(line);
    fclose(f);
    if (rc)
    {
        for (int k = 0; k < n; k++)
            free(labs[k].entries.p);
        free(labs);
        return rc;
    }
    *out = labs;
    *nout = n;
    return 0;
}

static int add_metadata(pqw_writer *w, const cpq_var *vars, int k, int with_labels)
{
    cpq_label *labs = NULL;
    int nlabs = 0, rc = 0;
    char path[4096];
    read_local("cpq_lblfile", path, sizeof(path));
    if (with_labels)
        rc = parse_labels(path, &labs, &nlabs);
    if (rc)
        return rc;
    cpq_text schema = {0}, vallabs = {0}, dlab = {0};
    char *sortedby = read_long_local("cpq_sortedby", (size_t)k * 130 + 64);
    if (!sortedby)
        rc = 920;

    tx_str(&schema, "{\"version\":1,\"vars\":[");
    for (int j = 0; !rc && j < k; j++)
    {
        const cpq_var *v = &vars[j];
        int labeled = 0;
        for (int l = 0; with_labels && l < nlabs && !labeled; l++)
            labeled = !strcmp(labs[l].name, v->vallab);
        tx_str(&schema, j ? ",{\"name\":" : "{\"name\":");
        tx_json(&schema, v->name, strlen(v->name));
        tx_str(&schema, ",\"src\":");
        tx_json(&schema, v->name, strlen(v->name));
        tx_str(&schema, ",\"type\":");
        tx_json(&schema, v->type, strlen(v->type));
        tx_str(&schema, ",\"fmt\":");
        tx_json(&schema, v->format, strlen(v->format));
        tx_str(&schema, ",\"varlab\":");
        tx_json(&schema, v->label, strlen(v->label));
        tx_str(&schema, ",\"vallab\":");
        tx_json(&schema, labeled ? v->vallab : "", labeled ? strlen(v->vallab) : 0);
        tx_str(&schema, "}");
    }
    /* the longest leading part of the sort order that is exported */
    tx_str(&schema, "],\"sortedby\":[");
    if (!rc)
    {
        int first = 1;
        for (char *p = sortedby; *p;)
        {
            while (*p == ' ')
                p++;
            if (!*p)
                break;
            char *tok = p;
            while (*p && *p != ' ')
                p++;
            if (*p)
                *p++ = '\0';
            int found = 0;
            for (int j = 0; j < k && !found; j++)
                found = !strcmp(vars[j].name, tok);
            if (!found)
                break;
            tx_str(&schema, first ? "" : ",");
            tx_json(&schema, tok, strlen(tok));
            first = 0;
        }
    }
    tx_str(&schema, "]}");

    tx_str(&vallabs, "{");
    for (int l = 0; l < nlabs; l++)
    {
        tx_str(&vallabs, l ? "," : "");
        tx_json(&vallabs, labs[l].name, strlen(labs[l].name));
        tx_str(&vallabs, ":{\"entries\":[");
        if (labs[l].entries.p)
            tx_str(&vallabs, labs[l].entries.p);
        tx_str(&vallabs, "]}");
    }
    tx_str(&vallabs, "}");

    char dtalabel[1024];
    read_local("cpq_dtalabel", dtalabel, sizeof(dtalabel));
    tx_json(&dlab, dtalabel, strlen(dtalabel));

    if (!rc && (schema.failed || vallabs.failed || dlab.failed))
        rc = 920;
    if (!rc)
        rc = pqw_add_kv(w, "parqit.schema", schema.p, schema.n);
    if (!rc && nlabs)
        rc = pqw_add_kv(w, "parqit.vallabs", vallabs.p, vallabs.n);
    if (!rc && *dtalabel)
        rc = pqw_add_kv(w, "parqit.dtalabel", dlab.p, dlab.n);
    free(schema.p);
    free(vallabs.p);
    free(dlab.p);
    free(sortedby);
    for (int l = 0; l < nlabs; l++)
        free(labs[l].entries.p);
    free(labs);
    return rc;
}

/* Not write-through: that would wait for the whole file to reach the disk */
static int move_into_place(const char *tmp, const char *path)
{
#ifdef _WIN32
    wchar_t *a = ctools_wpath(tmp), *b = ctools_wpath(path);
    BOOL ok = a && b && MoveFileExW(a, b, MOVEFILE_REPLACE_EXISTING);
    free(a);
    free(b);
    return ok ? 0 : -1;
#else
    return rename(tmp, path);
#endif
}

static int cancel_poll(void)
{
    return ctools_cancel_requested();
}

ST_retcode cparquet_write(const char *args)
{
    double t_start = ctools_timer_seconds();
    int k = 0, codec = PQW_CODEC_SNAPPY, level = 6, group = CPQ_DEFAULT_GROUP;
    char select[16] = "all";
    if (ctools_parse_int_option(args, "nvars", &k) != CTOOLS_PARSE_OK || k < 1)
        return 198;
    (void)ctools_parse_int_option(args, "codec", &codec);
    (void)ctools_parse_int_option(args, "level", &level);
    (void)ctools_parse_int_option(args, "rowgroup", &group);
    (void)ctools_parse_string_option(args, "select", select, sizeof(select));
    int marker = !strcmp(select, "marker");
    int with_meta = !strstr(args, "nometa");
    int with_labels = !strstr(args, "nolabel");
    if (group < 1 || codec < PQW_CODEC_NONE || codec > PQW_CODEC_GZIP)
        return 198;
    if (SF_nvars() != k + marker)
    {
        SF_error("cexport parquet: plugin variables do not match nvars()\n");
        return 198;
    }

    char path[4096];
    read_local("cpq_file", path, sizeof(path));
    if (!*path)
        return 198;
    cpq_var *vars = calloc((size_t)k, sizeof(cpq_var));
    const char **names = malloc((size_t)k * sizeof(char *));
    pqw_kind *kinds = malloc((size_t)k * sizeof(pqw_kind));
    int *idx = malloc((size_t)k * sizeof(int));
    pqw_column_data *cols = malloc((size_t)k * sizeof(pqw_column_data));
    if (!vars || !names || !kinds || !idx || !cols)
    {
        free(vars), free(names), free(kinds), free(idx), free(cols);
        return 920;
    }
    for (int j = 0; j < k; j++)
    {
        char key[32];
        cpq_var *v = &vars[j];
        snprintf(key, sizeof(key), "cpq_n%d", j + 1);
        read_local(key, v->name, sizeof(v->name));
        snprintf(key, sizeof(key), "cpq_t%d", j + 1);
        read_local(key, v->type, sizeof(v->type));
        snprintf(key, sizeof(key), "cpq_f%d", j + 1);
        read_local(key, v->format, sizeof(v->format));
        snprintf(key, sizeof(key), "cpq_l%d", j + 1);
        read_local(key, v->label, sizeof(v->label));
        snprintf(key, sizeof(key), "cpq_v%d", j + 1);
        read_local(key, v->vallab, sizeof(v->vallab));
        v->kind = kind_of(v);
        v->strl = !strcmp(v->type, "strL");
        if (v->kind == PQW_STRING)
        {
            int w = atoi(v->type + 3);
            v->row_bytes = 8 + (size_t)(strcmp(v->type, "strL") ? (w > 0 ? w : 1) : 64);
        }
        else
            v->row_bytes = 8;
        names[j] = v->name;
        kinds[j] = v->kind;
    }

    /* the selected observations */
    double t0 = ctools_timer_seconds();
    ctools_filtered_data sel;
    ctools_filtered_data_init(&sel);
    int flags = (marker ? CTOOLS_LOAD_MARKER : CTOOLS_LOAD_SKIP_IF) | CTOOLS_LOAD_NO_SORT_ORDER;
    int rc = ctools_stata_rc(ctools_data_select(&sel, 0, 0, flags));
    size_t N = sel.data.nobs;
    double t_select = ctools_timer_seconds() - t0, t_load = 0;

    char tmp[4200], err[256] = "";
    snprintf(tmp, sizeof(tmp), "%s.ctools-tmp", path);
    pqw_writer *w = NULL;
    double t_open = ctools_timer_seconds();
    if (!rc)
    {
        w = pqw_open(tmp, k, names, kinds, codec, level, err, sizeof(err));
        if (!w)
            rc = 603;
    }
    if (w)
        pqw_set_cancel(w, cancel_poll);
    if (!rc && with_meta)
        rc = add_metadata(w, vars, k, with_labels);
    t_open = ctools_timer_seconds() - t_open;

    int threads = ctools_get_max_threads();
    size_t first_obs = SF_in1();
    for (size_t r = 0; !rc && r < N; r += (size_t)group)
    {
        size_t m = N - r < (size_t)group ? N - r : (size_t)group;
        /* the Stata observations of rows r..r+m-1 */
        size_t o1 = sel.obs_map ? sel.obs_map[r] : first_obs + r;
        size_t o2 = sel.obs_map ? sel.obs_map[r + m - 1] : first_obs + r + m - 1;
        rc = pqw_rowgroup_begin(w, m);
        int j = 0;
        while (!rc && j < k)
        {
            /* a batch of columns of at most CPQ_BATCH_BYTES */
            int b = 0;
            size_t bytes = 0;
            while (j + b < k && (b == 0 || bytes + m * vars[j + b].row_bytes <= CPQ_BATCH_BYTES))
            {
                bytes += m * vars[j + b].row_bytes;
                idx[b] = j + b + 1;
                b++;
            }
            if (ctools_cancel_requested())
            {
                rc = 1;
                break;
            }
            /* strL variables are read here (any length, NUL bytes kept); the
             * others through the shared loader */
            int nl = 0;
            for (int q = 0; q < b; q++)
                if (!vars[j + q].strl)
                    idx[nl++] = j + q + 1;
            ctools_filtered_data part;
            ctools_filtered_data_init(&part);
            cpq_strl *longs = calloc((size_t)b, sizeof(cpq_strl));
            if (!longs)
                rc = 920;
            double tl = ctools_timer_seconds();
            int lflags = (marker ? CTOOLS_LOAD_MARKER : CTOOLS_LOAD_SKIP_IF) | CTOOLS_LOAD_NO_SORT_ORDER;
            if (!rc && nl)
            {
                rc = ctools_stata_rc(ctools_data_load(&part, idx, (size_t)nl, o1, o2, lflags));
                if (!rc && part.data.nobs != m)
                    rc = 459;
            }
            for (int q = 0, p = 0; !rc && q < b; q++)
            {
                if (vars[j + q].strl)
                {
                    rc = read_strl(j + q + 1, sel.obs_map, first_obs, r, m, threads, &longs[q]);
                    cols[q].dbl = NULL;
                    cols[q].str = longs[q].ptr;
                    cols[q].len = longs[q].len;
                    continue;
                }
                const stata_variable *sv = &part.data.vars[p++];
                int text = vars[j + q].kind == PQW_STRING;
                if (text != (sv->type == STATA_TYPE_STRING))
                    rc = 109;
                cols[q].dbl = text ? NULL : sv->data.dbl;
                cols[q].str = text ? sv->data.str : NULL;
                cols[q].len = NULL;
            }
            t_load += ctools_timer_seconds() - tl;
            if (!rc)
                rc = pqw_add_columns(w, j, b, cols, threads);
            ctools_filtered_data_free(&part);
            for (int q = 0; longs && q < b; q++)
                strl_free(&longs[q]);
            free(longs);
            j += b;
        }
        if (!rc)
            rc = pqw_rowgroup_end(w);
    }
    if (!rc && ctools_cancel_requested())
        rc = 1;

    /* writing: the background writer's own time, and the time this thread
     * spent waiting for it, closing and renaming the file */
    double t_encode = 0, t_write = 0, t_wait = 0;
    int groups = pqw_rowgroups(w);
    int64_t file_bytes = 0;
    if (!rc)
    {
        double tc = ctools_timer_seconds();
        rc = pqw_finish(w);
        pqw_times(w, &t_encode, &t_write);
        t_wait = pqw_wait_time(w);
        if (!rc)
        {
            rc = pqw_close(w, err, sizeof(err)); /* frees the writer either way */
            w = NULL;
        }
        else
            snprintf(err, sizeof(err), "the file could not be written (disk full?)");
        if (!rc && move_into_place(tmp, path) != 0)
        {
            snprintf(err, sizeof(err), "the file could not be replaced");
            rc = 608;
        }
        t_wait += ctools_timer_seconds() - tc;
    }
    if (w)
        pqw_abort(w);
    if (rc)
        ctools_remove(tmp);
    else
    {
        FILE *f = ctools_fopen(path, "rb");
        if (f)
        {
            ctools_fseek(f, 0, SEEK_END);
            file_bytes = (int64_t)ctools_ftell(f);
            fclose(f);
        }
    }
    ctools_filtered_data_free(&sel);
    free(vars), free(names), free(kinds), free(idx), free(cols);

    if (rc && rc != 1)
    {
        char msg[400];
        if (rc == 920 || rc == PQW_ERR_MEMORY)
            snprintf(msg, sizeof(msg), "cexport parquet: not enough memory\n");
        else if (*err)
            snprintf(msg, sizeof(msg), "cexport parquet: %s\n", err);
        else
            snprintf(msg, sizeof(msg), "cexport parquet: the file could not be written (r(%d))\n", rc);
        SF_error(msg);
        return rc == PQW_ERR_MEMORY ? 920 : rc;
    }
    if (rc)
        return rc;
    save_number("cpq_N", (double)N);
    save_number("cpq_k", (double)k);
    save_number("cpq_groups", (double)groups);
    save_number("cpq_bytes", (double)file_bytes);
    save_local("cpq_codec", codec_name(codec));
    save_number("cpq_t_select", t_select);
    save_number("cpq_t_open", t_open);
    save_number("cpq_t_load", t_load);
    save_number("cpq_t_encode", t_encode);
    save_number("cpq_t_write", t_wait);
    save_number("cpq_t_background", t_write);
    save_number("cpq_t_total", ctools_timer_seconds() - t_start);
    save_number("cpq_threads", (double)threads);
    save_number("cpq_openmp", (double)CTOOLS_OPENMP_ENABLED);
    return 0;
}
