/*
    cgenerate_impl.h
    generate in C: a new variable from a Stata expression

    The expression engine is shared with creplace (ctools_expr.h). The ado
    file creates the new variable; the plugin fills every observation, the
    expression's value where the if/in qualifiers select it and missing (or
    "") elsewhere. Names in __cg_vars give each plugin variable's name in
    varlist order; a literal "1" stands for the new variable, which no
    expression can name.

    plugin call ctools_plugin <newvar> <sources...> [<by...>],
        "cgenerate fill [verbose]"

        Numeric expressions: evaluates and writes in one pass over the data.
        A numeric expression the grammar does not cover is refused before
        anything is written (local __cg_done stays 0).

    plugin call ctools_plugin <sources...> [<by...>], "cgenerate eval [verbose]"

        Evaluates any supported expression and keeps the values. Reports
        __cg_kind (num or str) and __cg_width (longest string, in bytes), or
        refuses (__cg_done 0) with nothing kept, including when a string
        result would need a strL.

    plugin call ctools_plugin <newvar>, "cgenerate store [verbose]"

        Writes the kept values into the new variable (str# results cut to
        its width in bytes, as generate cuts them).

    plugin call ctools_plugin <sources...> [<by...>], "cgenerate probe"

        Parses the statement and reports __cg_kind (num or str), or leaves it
        empty when the statement is not for the plugin. Nothing is drawn or
        kept: the ado file then fills a numeric result in one pass, even of
        string inputs, and evaluates a string result before storing it.

    plugin call ctools_plugin, "cgenerate discard"

        Frees kept values that will not be stored.

    Locals read: __cg_expr, __cg_if, __cg_vars, __cg_scalars (bound literal
    scalars), __cg_bypos (plugin positions of the by variables), __cg_in1,
    __cg_in2 (the in range; every other row gets missing), __cg_type (storage
    type of the new variable), __cg_exact (1: exact mode, the C library
    functions as Stata calls them; otherwise ctools_fastmath.h), __ctools_strw
    (string widths, _ctools_strw).
    Locals written: __cg_done, __cg_nmiss (missing results, as generate
    counts them: before storage, including unselected rows), __cg_kind,
    __cg_width, the step times __cg_t_groups, __cg_t_sums, __cg_t_main, and
    __cg_lanes (the fast kernels' lane width).

    License: MIT
*/

#ifndef CGENERATE_IMPL_H
#define CGENERATE_IMPL_H

#include "stplugin.h"

ST_retcode cgenerate_main(const char *args);

/* Free values kept between eval and store. Idempotent. */
void cgenerate_cleanup_state(void);

#endif /* CGENERATE_IMPL_H */
