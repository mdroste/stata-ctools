/*
 * csql_json.c - a small JSON reader and string writer, for the Stata
 * metadata in Parquet files (the parqit.* keys, csql_meta_parquet.c).
 */
#include <stdlib.h>
#include <string.h>

#include "csql/csql_json.h"

typedef struct
{
    const char *p, *end;
    int depth;
} jparser;

static void skip_ws(jparser *j)
{
    while (j->p < j->end && (*j->p == ' ' || *j->p == '\t' || *j->p == '\n' || *j->p == '\r')) j->p++;
}

static csql_json *jnew(csql_jtype t)
{
    csql_json *x = calloc(1, sizeof(*x));
    if (x) x->type = t;
    return x;
}

static int hex4(const char *p, unsigned *v)
{
    *v = 0;
    for (int i = 0; i < 4; i++) {
        char c = p[i];
        unsigned d = c >= '0' && c <= '9' ? (unsigned)(c - '0') : c >= 'a' && c <= 'f' ? (unsigned)(c - 'a' + 10)
                     : c >= 'A' && c <= 'F' ? (unsigned)(c - 'A' + 10) : 16u;
        if (d > 15) return -1;
        *v = *v * 16 + d;
    }
    return 0;
}

static size_t put_utf8(char *o, unsigned cp)
{
    if (cp < 0x80) return o[0] = (char)cp, 1;
    if (cp < 0x800) return o[0] = (char)(0xC0 | (cp >> 6)), o[1] = (char)(0x80 | (cp & 0x3F)), 2;
    if (cp < 0x10000)
        return o[0] = (char)(0xE0 | (cp >> 12)), o[1] = (char)(0x80 | ((cp >> 6) & 0x3F)),
               o[2] = (char)(0x80 | (cp & 0x3F)), 3;
    return o[0] = (char)(0xF0 | (cp >> 18)), o[1] = (char)(0x80 | ((cp >> 12) & 0x3F)),
           o[2] = (char)(0x80 | ((cp >> 6) & 0x3F)), o[3] = (char)(0x80 | (cp & 0x3F)), 4;
}

/* A string at j->p (the opening quote): its text, unescaped, in *out. */
static int parse_string(jparser *j, char **out, size_t *len)
{
    const char *p = j->p + 1, *q = p;
    while (q < j->end && *q != '"') q += *q == '\\' && q + 1 < j->end ? 2 : 1;
    char *buf = malloc((size_t)(q - p) + 1), *o = buf; /* escapes only shrink */
    if (!buf) return -1;
    while (p < j->end && *p != '"') {
        if (*p != '\\') {
            *o++ = *p++;
            continue;
        }
        if (++p >= j->end) break;
        char c = *p++;
        switch (c) {
        case '"': *o++ = '"'; break;
        case '\\': *o++ = '\\'; break;
        case '/': *o++ = '/'; break;
        case 'b': *o++ = '\b'; break;
        case 'f': *o++ = '\f'; break;
        case 'n': *o++ = '\n'; break;
        case 'r': *o++ = '\r'; break;
        case 't': *o++ = '\t'; break;
        case 'u': {
            unsigned cp, lo;
            if (j->end - p < 4 || hex4(p, &cp)) goto bad;
            p += 4;
            if (cp >= 0xD800 && cp <= 0xDBFF && j->end - p >= 6 && p[0] == '\\' && p[1] == 'u' &&
                !hex4(p + 2, &lo) && lo >= 0xDC00 && lo <= 0xDFFF) {
                cp = 0x10000 + ((cp - 0xD800) << 10) + (lo - 0xDC00);
                p += 6;
            }
            o += put_utf8(o, cp);
            break;
        }
        default: goto bad;
        }
    }
    if (p >= j->end) goto bad;
    j->p = p + 1;
    *o = '\0';
    *out = buf;
    *len = (size_t)(o - buf);
    return 0;
bad:
    free(buf);
    return -1;
}

static csql_json *parse_value(jparser *j);

static csql_json *parse_value(jparser *j)
{
    skip_ws(j);
    if (j->p >= j->end || ++j->depth > 64) return NULL;
    csql_json *x = NULL;
    char c = *j->p;
    if (c == '{' || c == '[') {
        int obj = c == '{';
        x = jnew(obj ? CSQL_J_OBJ : CSQL_J_ARR);
        if (!x) return NULL;
        j->p++;
        csql_json **tail = &x->child;
        skip_ws(j);
        if (j->p < j->end && *j->p == (obj ? '}' : ']')) {
            j->p++;
            j->depth--;
            return x;
        }
        for (;;) {
            char *key = NULL;
            size_t klen = 0;
            skip_ws(j);
            if (obj) {
                if (j->p >= j->end || *j->p != '"' || parse_string(j, &key, &klen)) goto fail;
                skip_ws(j);
                if (j->p >= j->end || *j->p != ':') {
                    free(key);
                    goto fail;
                }
                j->p++;
            }
            csql_json *v = parse_value(j);
            if (!v) {
                free(key);
                goto fail;
            }
            v->key = key;
            *tail = v;
            tail = &v->next;
            x->n++;
            skip_ws(j);
            if (j->p < j->end && *j->p == ',') {
                j->p++;
                continue;
            }
            if (j->p < j->end && *j->p == (obj ? '}' : ']')) {
                j->p++;
                break;
            }
            goto fail;
        }
    } else if (c == '"') {
        x = jnew(CSQL_J_STR);
        if (!x || parse_string(j, &x->str, &x->len)) goto fail;
    } else if (c == 't' && j->end - j->p >= 4 && !memcmp(j->p, "true", 4)) {
        x = jnew(CSQL_J_BOOL);
        if (!x) return NULL;
        x->num = 1;
        j->p += 4;
    } else if (c == 'f' && j->end - j->p >= 5 && !memcmp(j->p, "false", 5)) {
        x = jnew(CSQL_J_BOOL);
        if (!x) return NULL;
        j->p += 5;
    } else if (c == 'n' && j->end - j->p >= 4 && !memcmp(j->p, "null", 4)) {
        x = jnew(CSQL_J_NULL);
        if (!x) return NULL;
        j->p += 4;
    } else if (c == '-' || (c >= '0' && c <= '9')) {
        char tmp[64];
        size_t k = 0;
        while (j->p < j->end && k < sizeof(tmp) - 1 &&
               (strchr("+-.eE", *j->p) || (*j->p >= '0' && *j->p <= '9')))
            tmp[k++] = *j->p++;
        tmp[k] = '\0';
        x = jnew(CSQL_J_NUM);
        if (!x) return NULL;
        x->num = strtod(tmp, NULL);
        x->str = malloc(k + 1);
        if (!x->str) goto fail;
        memcpy(x->str, tmp, k + 1);
        x->len = k;
    } else {
        return NULL;
    }
    j->depth--;
    return x;
fail:
    csql_json_free(x);
    return NULL;
}

csql_json *csql_json_parse(const char *s, size_t n)
{
    jparser j = {s, s + n, 0};
    csql_json *x = parse_value(&j);
    if (!x) return NULL;
    skip_ws(&j);
    if (j.p != j.end) {
        csql_json_free(x);
        return NULL;
    }
    return x;
}

void csql_json_free(csql_json *x)
{
    while (x) {
        csql_json *n = x->next;
        csql_json_free(x->child);
        free(x->key);
        free(x->str);
        free(x);
        x = n;
    }
}

const csql_json *csql_json_get(const csql_json *obj, const char *key)
{
    if (!obj || obj->type != CSQL_J_OBJ) return NULL;
    for (const csql_json *c = obj->child; c; c = c->next)
        if (c->key && !strcmp(c->key, key)) return c;
    return NULL;
}

const char *csql_json_text(const csql_json *x, size_t *len)
{
    if (!x || (x->type != CSQL_J_STR && x->type != CSQL_J_NUM)) {
        if (len) *len = 0;
        return NULL;
    }
    if (len) *len = x->len;
    return x->str;
}

int csql_json_put_string(csql_buf *b, const char *s, size_t n)
{
    static const char hex[] = "0123456789abcdef";
    int rc = csql_buf_add(b, "\"", 1);
    size_t run = 0;
    for (size_t i = 0; i < n && !rc; i++) {
        unsigned char c = (unsigned char)s[i];
        const char *esc = NULL;
        char u[7];
        if (c == '"') esc = "\\\"";
        else if (c == '\\') esc = "\\\\";
        else if (c == '\n') esc = "\\n";
        else if (c == '\r') esc = "\\r";
        else if (c == '\t') esc = "\\t";
        else if (c < 0x20) {
            u[0] = '\\', u[1] = 'u', u[2] = '0', u[3] = '0', u[4] = hex[c >> 4], u[5] = hex[c & 15], u[6] = 0;
            esc = u;
        }
        if (!esc) {
            run++;
            continue;
        }
        if (run) rc = csql_buf_add(b, s + i - run, run);
        run = 0;
        if (!rc) rc = csql_buf_str(b, esc);
    }
    if (!rc && run) rc = csql_buf_add(b, s + n - run, run);
    return rc ? rc : csql_buf_add(b, "\"", 1);
}
