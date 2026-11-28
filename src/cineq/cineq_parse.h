/*
 * cineq_parse.h
 *
 * The statistics a user names, as result columns (cineq_parse.c).
 */

#ifndef CINEQ_PARSE_H
#define CINEQ_PARSE_H

#include "cineq_internal.h"

typedef struct
{
    ci_stat stat;
    char name[33];      /* the result's name */
    char aliases[256];  /* every name given to it, the name first */
    char label[48];     /* for tables */
    int level;          /* 1: in the units of the variable; 0: an index or ratio */
    int shown;          /* named by the user, not only returned */
} ci_column;

/*
    The columns of two space-separated lists of names: those to show, then
    those only returned (a name of a statistic already listed adds an alias
    instead of a column). Returns 0; 198 with bad (the token) and *why (a
    reason, or NULL); 920. The caller frees *cols.
*/
int ci_parse_columns(const char *shown, const char *hidden, ci_column **cols, size_t *K,
                     size_t *nshown, char *bad, size_t badlen, const char **why);

#endif /* CINEQ_PARSE_H */
