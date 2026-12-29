#ifndef CREPLACE_IMPL_H
#define CREPLACE_IMPL_H
#include "stplugin.h"
#include "ctools_expr.h"

/* A statement that one loop can evaluate and store row by row (op < 0:
 * none): up to two source variables and two constants. */
typedef struct
{
    int op, source;
    double b, c;
    int second; /* second variable for binary arithmetic, otherwise 0 */
} cr_stream;

ST_retcode creplace_main(const char *args);
/* The scanner on local 0 = "if exp [in range]", for ctools_mark.c: sets locals
 * _ctm_if, _ctm_vars, _ctm_literals, _ctm_in1, _ctm_in2 and _ctm_ok (1), or
 * leaves _ctm_ok alone when Stata must evaluate the condition. */
ST_retcode creplace_scan_condition(void);
cr_stream creplace_stream_plan(const ce_parser *p, int root, int target);
/* Full-column generate writes every row of a new variable, including
 * missing, without reading any destination values. Plan with target 0. */
int cgenerate_stream(cr_stream plan, int first, int last, long long *misses);
/* Run it for the rows first..last of variable target. */
int creplace_stream(cr_stream plan, int target, int is_float, int first, int last,
                    long long *changes, long long *to_missing);
/* As above for selected rows. The condition may already have read the
 * source or target for those rows, otherwise pass NULL for that column. */
int creplace_stream_store(cr_stream plan, int target, int is_float, const int *rows, int count,
                          const double *sources, const double *olds, long long *changes,
                          long long *to_missing);
#endif
