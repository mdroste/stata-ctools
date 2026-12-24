/*
 * ctools_condition.h - an if condition evaluated by the plugin
 *
 * Stata's `mark touse if ...' reads every observation on one thread and
 * writes a marker that the plugin then reads again. A condition inside the
 * grammar of ctools_expr.h can be evaluated by the threads that load the
 * data instead, a tile of observations at a time. Values and rules are
 * Stata's (exact mode); an observation counts when the condition is not
 * zero, missing values included, as with if.
 *
 * The ado passes, in locals named by a prefix P: P_if (the condition's
 * text), P_vars (the plugin varlist by name, in order), P_literals and
 * P_scalars (the decimal, exponent and long integer literals and the
 * temporary scalars Stata parsed them into). String variables need their
 * widths (_ctools_strw).
 */
#ifndef CTOOLS_CONDITION_H
#define CTOOLS_CONDITION_H
#include <stddef.h>
#include <stdint.h>
#include "stplugin.h"
#include "ctools_data_io.h"
#include "ctools_expr.h"

typedef struct ctools_condition
{
    ce_parser parser;
    ce_node nodes[CE_MAX_NODES];
    unsigned char need[CE_MAX_NODES];
    int root;
    int *widths; /* owned */
    char *text;  /* owned: string literals point into it */
} ctools_condition;

/* Reads and parses the condition on Stata's thread. NULL when it is outside
 * the grammar, draws random numbers, uses sum() or is a string: the caller
 * then has Stata mark the sample. */
ctools_condition *ctools_condition_read(const char *prefix);
void ctools_condition_free(ctools_condition *cond);

/* Scratch for one thread: 0, or 920 */
static inline int ctools_condition_scratch(const ctools_condition *cond, ce_scratch *s)
{
    return ce_scratch_init(s, cond->parser.count, cond->parser.has_strings);
}

/* The observations first .. first + m - 1 for which the condition holds, in
 * order, into obs. Returns their number, or -1 when a read failed. Safe on
 * any thread; m may be of any size. */
ptrdiff_t ctools_condition_select(const ctools_condition *cond, ce_scratch *s, ST_int first,
                                  size_t m, uint32_t *obs);

/* ctools_data_load() of the observations for which the condition holds;
 * refuses what ctools_data_load_picked() refuses */
stata_retcode ctools_data_load_if(ctools_filtered_data *result, int *var_indices, size_t nvars,
                                  const ctools_condition *cond);
#endif
