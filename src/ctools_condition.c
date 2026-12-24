/*
 * ctools_condition.c - an if condition evaluated by the plugin
 * (see ctools_condition.h)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ctools_condition.h"
#include "ctools_transport_internal.h"

enum { CONDITION_TEXT = 32768 };

/* The caller's local <prefix>_<name>; 1 when it was read whole */
static int condition_local(const char *prefix, const char *name, char *to)
{
    char macro[64];
    snprintf(macro, sizeof(macro), "_%s_%s", prefix, name);
    to[0] = '\0';
    return SF_macro_use(macro, to, CONDITION_TEXT - 1) == 0 && strlen(to) < CONDITION_TEXT - 2;
}

ctools_condition *ctools_condition_read(const char *prefix)
{
    ctools_condition *cond = calloc(1, sizeof(*cond));
    char *text = malloc(CONDITION_TEXT), *more = malloc(3 * (size_t)CONDITION_TEXT);
    int ok = cond && text && more;
    if (ok)
    {
        char *vars = more, *scalars = vars + CONDITION_TEXT, *literals = scalars + CONDITION_TEXT;
        ok = condition_local(prefix, "if", text) && condition_local(prefix, "vars", vars) &&
             condition_local(prefix, "scalars", scalars) &&
             condition_local(prefix, "literals", literals) && text[0];
        if (ok)
        {
            ce_parser *p = &cond->parser;
            cond->widths = ctools_io_ctools_read_strw_from_stata((size_t)SF_nvars());
            ce_parser_init(p, cond->nodes, CE_MAX_NODES, CE_GRAMMAR_GENERATE, vars, scalars,
                           cond->widths);
            p->literals = literals;
            p->fast = 0;
            cond->root = ce_parse(p, text);
            ok = cond->root >= 0 && !cond->nodes[cond->root].is_str && !p->nsum && !p->nrand;
            if (ok)
            {
                ce_mark_needed(p, cond->root, cond->need, 0);
                /* a function that cannot be called as Stata calls it */
                ok = ce_exact_available(p, cond->need);
            }
            p->vars = p->scalars = p->literals = NULL;
        }
    }
    free(more);
    if (!ok)
    {
        free(text);
        if (cond)
            free(cond->widths);
        free(cond);
        return NULL;
    }
    cond->text = text;
    return cond;
}

void ctools_condition_free(ctools_condition *cond)
{
    if (!cond)
        return;
    free(cond->widths);
    free(cond->text);
    free(cond);
}

ptrdiff_t ctools_condition_select(const ctools_condition *cond, ce_scratch *s, ST_int first,
                                  size_t m, uint32_t *obs)
{
    int rows[CE_TILE];
    ce_rows r;
    memset(&r, 0, sizeof(r));
    r.rows = rows;
    r.nobs = SF_nobs();
    size_t kept = 0;
    for (size_t t = 0; t < m; t += CE_TILE)
    {
        const size_t len = m - t < CE_TILE ? m - t : CE_TILE;
        for (size_t i = 0; i < len; i++)
            rows[i] = first + (int)(t + i);
        r.count = (int)len;
        ce_arena_rewind(s);
        if (ce_eval_tile(&cond->parser, cond->need, &r, s))
            return -1;
        /* no branch: which rows a condition selects is often unpredictable */
        const double *keep = ce_slot(s, cond->root);
        for (size_t i = 0; i < len; i++)
        {
            obs[kept] = (uint32_t)rows[i];
            kept += keep[i] != 0;
        }
    }
    return (ptrdiff_t)kept;
}

static void *condition_begin(const void *what)
{
    ce_scratch *s = calloc(1, sizeof(*s));
    if (s && ctools_condition_scratch(what, s))
    {
        ce_scratch_free(s);
        free(s);
        return NULL;
    }
    return s;
}

static ptrdiff_t condition_pick(const void *what, void *space, int first, size_t len,
                                perm_idx_t *sel)
{
    return ctools_condition_select(what, space, first, len, sel);
}

static void condition_end(void *space)
{
    ce_scratch_free(space);
    free(space);
}

stata_retcode ctools_data_load_if(ctools_filtered_data *result, int *var_indices, size_t nvars,
                                  const ctools_condition *cond)
{
    if (!cond)
        return STATA_ERR_INVALID_INPUT;
    const ctools_row_picker picker = {cond, condition_begin, condition_pick, condition_end};
    return ctools_data_load_picked(result, var_indices, nvars, &picker);
}
