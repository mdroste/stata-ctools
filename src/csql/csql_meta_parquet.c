/*
 * csql_meta_parquet.c - Stata metadata in Parquet files, in the format
 * parqit writes (github.com/reisportela/parqit), so that either reads the
 * other's labels. File-level key-value metadata, JSON values:
 *
 *   parqit.schema    {"version": 1, "vars": [{"name", "src", "type", "fmt",
 *                     "varlab", "vallab"}, ...], "sortedby": [...]}
 *                    (src: the column; name: the Stata variable)
 *   parqit.vallabs   {"<label>": {"entries": [["<code>", "<text>"], ...]}}
 *   parqit.chars     {"_dta" | "<variable>": {"<name>": "<text>"}}
 *   parqit.dtalabel  "<data label>"
 *
 * Reading: the keys become a csql_source, whose variables match result
 * columns by column name. Writing: csql_result.c (csql_parquet_kv).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "csql/csql_internal.h"
#include "csql/csql_json.h"

static void copy_text(char *dst, size_t cap, const csql_json *x)
{
    size_t n = 0;
    const char *t = csql_json_text(x, &n);
    if (!t) n = 0;
    if (n >= cap) n = cap - 1;
    if (n) memcpy(dst, t, n);
    dst[n] = '\0';
}

int csql_pq_source(const char *origin, const char *schema, size_t sl, const char *vallabs, size_t vl,
                   const char *chars, size_t cl, const char *dtalabel, size_t dl, csql_source **out)
{
    csql_source *s = calloc(1, sizeof(*s));
    csql_json *js = schema ? csql_json_parse(schema, sl) : NULL;
    csql_json *jv = vallabs ? csql_json_parse(vallabs, vl) : NULL;
    csql_json *jc = chars ? csql_json_parse(chars, cl) : NULL;
    csql_json *jd = dtalabel ? csql_json_parse(dtalabel, dl) : NULL;
    int rc = 0;
    *out = NULL;
    if (!s) rc = 920;
    if (!rc) snprintf(s->origin, sizeof(s->origin), "%s", origin);
    const csql_json *vars = csql_json_get(js, "vars");
    if (!rc && vars && vars->type == CSQL_J_ARR) {
        s->vars = calloc(vars->n ? vars->n : 1, sizeof(csql_meta_var));
        if (!s->vars) rc = 920;
        for (const csql_json *v = vars->child; !rc && v; v = v->next) {
            if (v->type != CSQL_J_OBJ) continue;
            csql_meta_var *m = &s->vars[s->nvars];
            const csql_json *src = csql_json_get(v, "src"), *name = csql_json_get(v, "name");
            if (!csql_json_text(src, NULL)) src = name;
            if (!csql_json_text(src, NULL)) continue;
            copy_text(m->sqlname, sizeof(m->sqlname), src);
            copy_text(m->name, sizeof(m->name), csql_json_text(name, NULL) ? name : src);
            copy_text(m->format, sizeof(m->format), csql_json_get(v, "fmt"));
            copy_text(m->vlabel, sizeof(m->vlabel), csql_json_get(v, "vallab"));
            copy_text(m->label, sizeof(m->label), csql_json_get(v, "varlab"));
            size_t tl = 0;
            const char *t = csql_json_text(csql_json_get(v, "type"), &tl);
            m->type = t ? csql_meta_type_code(t, tl) : 0;
            if (!m->type) {
                size_t fl = strlen(m->format);
                m->type = fl > 1 && m->format[fl - 1] == 's' && m->format[1 + (m->format[1] == '-')] != 't'
                              ? CTOOLS_DTA_CODE_STRL : CTOOLS_DTA_CODE_DOUBLE;
            }
            s->nvars++;
        }
    }
    if (!rc && jv && jv->type == CSQL_J_OBJ) {
        s->labels = calloc(jv->n ? jv->n : 1, sizeof(csql_vlabel));
        if (!s->labels) rc = 920;
        for (const csql_json *l = jv->child; !rc && l; l = l->next) {
            const csql_json *e = csql_json_get(l, "entries");
            if (!e || e->type != CSQL_J_ARR || !l->key) continue;
            csql_vlabel *lab = &s->labels[s->nlabels];
            snprintf(lab->name, sizeof(lab->name), "%s", l->key);
            lab->values = malloc((e->n ? e->n : 1) * sizeof(int32_t));
            lab->texts = calloc(e->n ? e->n : 1, sizeof(char *));
            s->nlabels++;
            if (!lab->values || !lab->texts) {
                rc = 920;
                break;
            }
            for (const csql_json *x = e->child; x; x = x->next) {
                if (x->type != CSQL_J_ARR || x->n != 2) continue;
                size_t cl2 = 0, tl2 = 0;
                const char *code = csql_json_text(x->child, &cl2), *text = csql_json_text(x->child->next, &tl2);
                if (!code || !text || !cl2) continue;
                char num[32], *endp;
                snprintf(num, sizeof(num), "%.*s", (int)(cl2 < 31 ? cl2 : 31), code);
                long v = strtol(num, &endp, 10);
                if (num[0] == '.' && (!num[1] || (num[1] >= 'a' && num[1] <= 'z' && !num[2]))) {
                    v = 2147483621L + (num[1] ? num[1] - 'a' + 1 : 0);
                    endp = num + strlen(num);
                }
                if (*endp || v < -2147483647L || v > 2147483647L) continue;
                char *t = malloc(tl2 + 1);
                if (!t) {
                    rc = 920;
                    break;
                }
                memcpy(t, text, tl2);
                t[tl2] = '\0';
                lab->values[lab->n] = (int32_t)v;
                lab->texts[lab->n++] = t;
            }
        }
    }
    if (!rc && jc && jc->type == CSQL_J_OBJ)
        for (const csql_json *o = jc->child; !rc && o; o = o->next) {
            if (o->type != CSQL_J_OBJ || !o->key) continue;
            for (const csql_json *c = o->child; !rc && c; c = c->next) {
                size_t tl3 = 0;
                const char *t = csql_json_text(c, &tl3);
                if (!t || !c->key || c->type != CSQL_J_STR) continue;
                rc = csql_source_add_char(s, o->key, strlen(o->key), c->key, strlen(c->key), t, tl3);
            }
        }
    if (!rc && jd && jd->type == CSQL_J_STR) rc = csql_source_set_datalabel(s, jd->str, jd->len);
    csql_json_free(js);
    csql_json_free(jv);
    csql_json_free(jc);
    csql_json_free(jd);
    if (rc) {
        csql_source_free(s);
        return rc;
    }
    *out = s;
    return 0;
}
