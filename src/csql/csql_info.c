/*
 * csql_info.c - what Stata knows about the data in memory, as tables.
 *
 *   stata_vars    position, name, sql_name, type, format, value_label, label
 *   stata_labels  name, value, text      (the value labels in memory)
 *   stata_chars   owner, name, text      (characteristics, notes among them)
 *
 * Views of __csql_stata_vars() and so on, which read the description the
 * ado wrote (csql_meta.c). Small tables: one thread, a chunk at a time.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "csql/csql_internal.h"

typedef enum
{
    INFO_VARS = 1,
    INFO_LABELS,
    INFO_CHARS
} info_kind;

typedef struct
{
    csql_ctx *ctx;
    info_kind kind;
    size_t nrows;
} info_bind;

typedef struct
{
    size_t next;
} info_state;

static void type_name(uint16_t t, char *buf, size_t cap)
{
    switch (t) {
    case CTOOLS_DTA_CODE_BYTE: snprintf(buf, cap, "byte"); break;
    case CTOOLS_DTA_CODE_INT: snprintf(buf, cap, "int"); break;
    case CTOOLS_DTA_CODE_LONG: snprintf(buf, cap, "long"); break;
    case CTOOLS_DTA_CODE_FLOAT: snprintf(buf, cap, "float"); break;
    case CTOOLS_DTA_CODE_DOUBLE: snprintf(buf, cap, "double"); break;
    case CTOOLS_DTA_CODE_STRL: snprintf(buf, cap, "strL"); break;
    default: snprintf(buf, cap, "str%u", (unsigned)t); break;
    }
}

static void add_col(duckdb_bind_info info, const char *name, duckdb_type t)
{
    duckdb_logical_type lt = DK(create_logical_type)(t);
    DK(bind_add_result_column)(info, name, lt);
    DK(destroy_logical_type)(&lt);
}

static void info_bind_any(duckdb_bind_info info, info_kind kind)
{
    csql_ctx *ctx = DK(bind_get_extra_info)(info);
    const csql_source *s = ctx->stata;
    info_bind *b = calloc(1, sizeof(*b));
    if (!b) {
        DK(bind_set_error)(info, "out of memory");
        return;
    }
    b->ctx = ctx;
    b->kind = kind;
    if (kind == INFO_VARS) {
        add_col(info, "position", DUCKDB_TYPE_INTEGER);
        add_col(info, "name", DUCKDB_TYPE_VARCHAR);
        add_col(info, "sql_name", DUCKDB_TYPE_VARCHAR);
        add_col(info, "type", DUCKDB_TYPE_VARCHAR);
        add_col(info, "format", DUCKDB_TYPE_VARCHAR);
        add_col(info, "value_label", DUCKDB_TYPE_VARCHAR);
        add_col(info, "label", DUCKDB_TYPE_VARCHAR);
        b->nrows = s ? s->nvars : 0;
    } else if (kind == INFO_LABELS) {
        add_col(info, "name", DUCKDB_TYPE_VARCHAR);
        add_col(info, "value", DUCKDB_TYPE_INTEGER);
        add_col(info, "text", DUCKDB_TYPE_VARCHAR);
        for (size_t i = 0; s && i < s->nlabels; i++) b->nrows += s->labels[i].n;
    } else {
        add_col(info, "owner", DUCKDB_TYPE_VARCHAR);
        add_col(info, "name", DUCKDB_TYPE_VARCHAR);
        add_col(info, "text", DUCKDB_TYPE_VARCHAR);
        b->nrows = s ? s->nchars : 0;
    }
    DK(bind_set_cardinality)(info, (idx_t)b->nrows, true);
    DK(bind_set_bind_data)(info, b, free);
}

static void bind_vars(duckdb_bind_info info) { info_bind_any(info, INFO_VARS); }
static void bind_labels(duckdb_bind_info info) { info_bind_any(info, INFO_LABELS); }
static void bind_chars(duckdb_bind_info info) { info_bind_any(info, INFO_CHARS); }

static void info_init(duckdb_init_info info)
{
    info_state *st = calloc(1, sizeof(*st));
    if (!st) {
        DK(init_set_error)(info, "out of memory");
        return;
    }
    DK(init_set_max_threads)(info, 1);
    DK(init_set_init_data)(info, st, free);
}

static void put_text(duckdb_data_chunk out, idx_t col, idx_t row, const char *s)
{
    duckdb_vector v = DK(data_chunk_get_vector)(out, col);
    DK(vector_assign_string_element_len)(v, row, s ? s : "", (idx_t)(s ? strlen(s) : 0));
}

static void put_int(duckdb_data_chunk out, idx_t col, idx_t row, int32_t x)
{
    duckdb_vector v = DK(data_chunk_get_vector)(out, col);
    ((int32_t *)DK(vector_get_data)(v))[row] = x;
}

static void info_function(duckdb_function_info info, duckdb_data_chunk output)
{
    const info_bind *b = DK(function_get_bind_data)(info);
    info_state *st = DK(function_get_init_data)(info);
    const csql_source *s = b->ctx->stata;
    size_t cap = (size_t)DK(vector_size)(), n = 0;
    if (!s) {
        DK(data_chunk_set_size)(output, 0);
        return;
    }
    char type[16];
    if (b->kind == INFO_VARS) {
        for (; st->next < b->nrows && n < cap; st->next++, n++) {
            const csql_meta_var *v = &s->vars[st->next];
            type_name(v->type, type, sizeof(type));
            put_int(output, 0, (idx_t)n, (int32_t)st->next + 1);
            put_text(output, 1, (idx_t)n, v->name);
            put_text(output, 2, (idx_t)n, v->sqlname);
            put_text(output, 3, (idx_t)n, type);
            put_text(output, 4, (idx_t)n, v->format);
            put_text(output, 5, (idx_t)n, v->vlabel);
            put_text(output, 6, (idx_t)n, v->label);
        }
    } else if (b->kind == INFO_LABELS) {
        /* row r: label l, entry k */
        size_t r = 0, l = 0, k = 0;
        while (l < s->nlabels && r + s->labels[l].n <= st->next) r += s->labels[l++].n;
        k = st->next - r;
        for (; st->next < b->nrows && n < cap; st->next++, n++) {
            while (l < s->nlabels && k >= s->labels[l].n) l++, k = 0;
            put_text(output, 0, (idx_t)n, s->labels[l].name);
            put_int(output, 1, (idx_t)n, s->labels[l].values[k]);
            put_text(output, 2, (idx_t)n, s->labels[l].texts[k]);
            k++;
        }
    } else {
        for (; st->next < b->nrows && n < cap; st->next++, n++) {
            const csql_char *c = &s->chars[st->next];
            put_text(output, 0, (idx_t)n, c->owner);
            put_text(output, 1, (idx_t)n, c->name);
            put_text(output, 2, (idx_t)n, c->text);
        }
    }
    DK(data_chunk_set_size)(output, (idx_t)n);
}

static int reg(csql_ctx *ctx, const char *name, duckdb_table_function_bind_t bind)
{
    duckdb_table_function f = DK(create_table_function)();
    if (!f) return 920;
    DK(table_function_set_name)(f, name);
    DK(table_function_set_extra_info)(f, ctx, NULL);
    DK(table_function_set_bind)(f, bind);
    DK(table_function_set_init)(f, info_init);
    DK(table_function_set_function)(f, info_function);
    duckdb_state st = DK(register_table_function)(ctx->con, f);
    DK(destroy_table_function)(&f);
    return st == DuckDBSuccess ? 0 : 198;
}

int csql_info_register(csql_ctx *ctx)
{
    int rc = reg(ctx, "__csql_stata_vars", bind_vars);
    if (!rc) rc = reg(ctx, "__csql_stata_labels", bind_labels);
    if (!rc) rc = reg(ctx, "__csql_stata_chars", bind_chars);
    return rc;
}
