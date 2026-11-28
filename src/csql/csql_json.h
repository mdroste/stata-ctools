#ifndef CSQL_JSON_H
#define CSQL_JSON_H
/* A small JSON reader (a tree of nodes) and a string writer. */
#include <stddef.h>

#include "csql/csql_internal.h"

typedef enum
{
    CSQL_J_NULL = 1,
    CSQL_J_BOOL,
    CSQL_J_NUM,
    CSQL_J_STR,
    CSQL_J_ARR,
    CSQL_J_OBJ
} csql_jtype;

typedef struct csql_json
{
    csql_jtype type;
    double num;     /* NUM, BOOL */
    char *str;      /* STR: the text, unescaped; NUM: as written */
    size_t len;
    char *key;      /* a member of an object: its name */
    size_t n;       /* ARR, OBJ: elements */
    struct csql_json *child, *next;
} csql_json;

/* NULL when s is not one JSON value (depth at most 64). */
csql_json *csql_json_parse(const char *s, size_t n);
void csql_json_free(csql_json *x);
/* The member key of an object, or NULL. */
const csql_json *csql_json_get(const csql_json *obj, const char *key);
/* The text of a string (or number), or NULL. */
const char *csql_json_text(const csql_json *x, size_t *len);
/* Append s as a JSON string; 0 or 920. */
int csql_json_put_string(csql_buf *b, const char *s, size_t n);

#endif /* CSQL_JSON_H */
