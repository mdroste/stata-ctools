/* Stata expressions in C: parser and tile evaluator (see ctools_expr.h).
 * Parsing runs on the calling thread (it reads bound scalars and variable
 * types); ce_eval_tile may run on any worker with its own ce_scratch. */
#include "ctools_expr.h"
#include "ctools_fastmath.h"
#include "ctools_stata_rng.h"
#include <ctype.h>
#include <stdlib.h>
#include <string.h>

#define CE_PI 0x1.921fb54442d18p+1 /* _pi and c(pi) */

static void ce_space(ce_parser *p)
{
    while (isspace((unsigned char)*p->p))
        p->p++;
}

static int ce_fail(ce_parser *p)
{
    p->failed = 1;
    return 0;
}

static int ce_add_node(ce_parser *p, int op, int a, int b, double value)
{
    if (p->failed)
        return 0;
    if (p->count == p->capacity)
        return ce_fail(p);
    if ((op == CE_NEG || op == CE_NOT) && p->nodes[a].op == CE_CONST)
    {
        double v = p->nodes[a].value;
        value = op == CE_NOT ? v == 0 : ce_neg(v, p->missing);
        op = CE_CONST;
    }
    /* Repeated variable references share one read per tile. Constants and
     * observation counters are shared as well. */
    if (op <= CE_N || op == CE_SVAR)
        for (int i = 0; i < p->count; i++)
            if (p->nodes[i].op == op && p->nodes[i].a == a &&
                !memcmp(&p->nodes[i].value, &value, sizeof(value)))
                return i;
    int n = p->count++;
    ce_node *node = &p->nodes[n];
    memset(node, 0, sizeof(*node));
    node->op = op;
    node->a = a;
    node->b = b;
    node->d = -1;
    node->value = value;
    node->is_str = op >= CE_SCONST && op <= CE_SCOND;
    if (op == CE_SUM)
    {
        node->has_sum = 1;
        node->has_rand = p->nodes[a].has_rand;
    }
    else if (op == CE_RAND)
        node->has_rand = 1; /* its arguments have neither sum() nor draws */
    else if (op == CE_LAG || op == CE_SLAG)
    {
        node->has_sum = p->nodes[b].has_sum; /* a is a variable, b the index */
        node->has_rand = p->nodes[b].has_rand;
        /* In x - x[_n-1], x is already available for this tile. */
        if (op == CE_LAG)
            for (int i = 0; i < n; i++)
                if (p->nodes[i].op == CE_VAR && p->nodes[i].a == a)
                {
                    node->d = i;
                    break;
                }
    }
    else if (op > CE_N && op != CE_SVAR && op != CE_SCONST)
    {
        node->has_sum = p->nodes[a].has_sum | p->nodes[b].has_sum;
        node->has_rand = p->nodes[a].has_rand | p->nodes[b].has_rand;
    }
    if (op == CE_ROW || op == CE_N || op == CE_LAG || op == CE_SLAG || op == CE_SUM)
        p->uses_rows = 1;
    if (node->is_str)
        p->has_strings = 1;
    return n;
}

static int ce_set3(ce_parser *p, int n, int c, int d)
{
    if (p->failed)
        return 0;
    p->nodes[n].c = c;
    p->nodes[n].d = d;
    p->nodes[n].has_sum |= p->nodes[c].has_sum | (d >= 0 ? p->nodes[d].has_sum : 0);
    p->nodes[n].has_rand |= p->nodes[c].has_rand | (d >= 0 ? p->nodes[d].has_rand : 0);
    return n;
}

static int ce_is_str(const ce_parser *p, int n) { return !p->failed && p->nodes[n].is_str; }

/* Position of name in a space-separated list, or 0. */
static int ce_lookup(const char *list, const char *name, size_t len)
{
    int index = 0;
    if (!list)
        return 0;
    while (*list)
    {
        while (*list == ' ')
            list++;
        if (!*list)
            break;
        const char *end = strchr(list, ' ');
        size_t n = end ? (size_t)(end - list) : strlen(list);
        index++;
        if (n == len && !memcmp(list, name, n))
            return index;
        list += n;
    }
    return 0; /* Abbreviations and other names belong to Stata. */
}

static int ce_expression(ce_parser *p, int level);

/* Stata evaluates a function's arguments last to first (operators left to
 * right), so the random-number calls of arguments starts[i]..starts[i + 1]
 * draw in reverse order of the arguments. Renumber them so. */
static void ce_reverse_draws(ce_parser *p, const int *starts, int count)
{
    int order[CE_MAX_RANDS], n = 0;
    if (starts[count] - starts[0] < 2)
        return;
    for (int i = count - 1; i >= 0; i--)
        for (int k = starts[i]; k < starts[i + 1]; k++)
            order[n++] = p->rands[k];
    for (int k = 0; k < n; k++)
    {
        p->rands[starts[0] + k] = order[k];
        p->nodes[order[k]].value = starts[0] + k;
    }
}

/* Parse "(arg, arg, ...)" after a function name; returns the count. */
static int ce_arguments(ce_parser *p, int *args, int max)
{
    int count = 0, starts[65];
    p->p++; /* opening parenthesis */
    do
    {
        if (count == max || count == 64)
            return ce_fail(p);
        starts[count] = p->nrand;
        args[count++] = ce_expression(p, 0);
        ce_space(p);
        if (*p->p != ',')
            break;
        p->p++;
    } while (!p->failed);
    if (p->failed || *p->p != ')')
        return ce_fail(p);
    p->p++;
    starts[count] = p->nrand;
    ce_reverse_draws(p, starts, count);
    return count;
}

/* exp, ln, log10, logit, invlogit, powers other than integer constants up
 * to 64, the trigonometric and hyperbolic functions, ln1p, ln1m, expm1,
 * invcloglog, rnormal(), rexponential() and rlogistic() call the C library
 * functions Stata calls (ctools_stata_math.h): on macOS the system library
 * (checked against Stata on arm64 and on x86_64 under Rosetta 2), on Linux
 * and Windows the functions Stata's executable imports, found at run time.
 * Where one is not found, the expression is outside the grammar and runs
 * native generate. A test build may define CE_LIBM_VERIFIED (0 or 1) to
 * decide for every platform. */
static int ce_libm(unsigned mask)
{
    if (!mask)
        return 1;
#ifdef CE_LIBM_VERIFIED
    return CE_LIBM_VERIFIED;
#else
    return ctools_stata_math_have(mask);
#endif
}

static unsigned ce_op_libm(int op);

/* A function of the generate grammar: fast mode has its own kernels for
 * all but powers and invcloglog(), which stay exact (ctools_fastmath.h). */
static int ce_math(const ce_parser *p, int op)
{
    return (p->fast && op != CE_POW && op != CE_INVCLOGLOG) || ce_libm(ce_op_libm(op));
}

static int ce_name_is(const char *name, size_t len, const char *want)
{
    return strlen(want) == len && !memcmp(want, name, len);
}

/* The random-number functions: -2 when name is none of them. Each call is a
 * node of its own, never shared, numbered in the order Stata draws within
 * an observation (ce_reverse_draws). Arguments may not draw or contain
 * sum(). rnormal(),
 * rexponential() and rlogistic() call the C library (ctools_stata_rng.h). */
static int ce_random(ce_parser *p, const char *name, size_t len)
{
    static const struct
    {
        const char *name;
        int kinds[3]; /* by argument count; -1: not allowed */
    } fn[] = {
        {"runiform", {CTOOLS_SRNG_UNIFORM, -1, CTOOLS_SRNG_UNIFORM2}},
        {"runiformint", {-1, -1, CTOOLS_SRNG_UNIFORMINT}},
        {"rnormal", {CTOOLS_SRNG_NORMAL, CTOOLS_SRNG_NORMAL1, CTOOLS_SRNG_NORMAL2}},
        {"rexponential", {-1, CTOOLS_SRNG_EXPONENTIAL, -1}},
        {"rlogistic", {CTOOLS_SRNG_LOGISTIC, CTOOLS_SRNG_LOGISTIC1, CTOOLS_SRNG_LOGISTIC2}},
    };
    size_t f = 0;
    while (f < sizeof(fn) / sizeof(*fn) && !ce_name_is(name, len, fn[f].name))
        f++;
    if (f == sizeof(fn) / sizeof(*fn))
        return -2;
    static const unsigned libm[] = {0, 0, CTOOLS_M_LOG | CTOOLS_M_EXPM1, CTOOLS_M_LOG, CTOOLS_M_LOG};
    if (!ce_libm(libm[f]))
        return ce_fail(p);
    int args[3] = {0, 0, 0}, count = 0;
    const char *open = p->p + 1;
    while (isspace((unsigned char)*open))
        open++;
    if (*open == ')')
        p->p = open + 1;
    else
        count = ce_arguments(p, args, 3);
    if (p->failed || count > 2 || fn[f].kinds[count] < 0 || p->nrand == CE_MAX_RANDS)
        return ce_fail(p);
    for (int i = 0; i < count; i++)
        if (ce_is_str(p, args[i]) || p->nodes[args[i]].has_sum || p->nodes[args[i]].has_rand)
            return ce_fail(p);
    int n = ce_add_node(p, CE_RAND, args[0], count > 1 ? args[1] : args[0], p->nrand);
    if (p->failed)
        return 0;
    p->nodes[n].c = fn[f].kinds[count];
    p->nodes[n].d = count;
    p->rands[p->nrand++] = n;
    return n;
}

/* The C library functions an operation calls. */
static unsigned ce_op_libm(int op)
{
    switch (op)
    {
    case CE_EXP:
    case CE_INVLOGIT:
    case CE_INVCLOGLOG:
        return CTOOLS_M_EXP;
    case CE_LN:
    case CE_LOG10:
    case CE_LOGIT:
        return CTOOLS_M_LOG;
    case CE_POW:
        return CTOOLS_M_EXP | CTOOLS_M_LOG;
    case CE_SIN:
        return CTOOLS_M_SIN;
    case CE_COS:
        return CTOOLS_M_COS;
    case CE_ATAN:
        return CTOOLS_M_ATAN;
    case CE_ATAN2:
        return CTOOLS_M_ATAN2;
    case CE_SINH:
        return CTOOLS_M_SINH;
    case CE_COSH:
        return CTOOLS_M_COSH;
    case CE_LN1P:
    case CE_LN1M:
        return CTOOLS_M_LOG1P;
    case CE_EXPM1:
        return CTOOLS_M_EXPM1;
    default:
        return 0;
    }
}

static int ce_function(ce_parser *p, const char *name, size_t len)
{
    static const struct
    {
        const char *name;
        int op;
    } unary[] = {{"abs", CE_ABS},     {"sqrt", CE_SQRT},       {"floor", CE_FLOOR},
                 {"ceil", CE_CEIL},   {"int", CE_INT},         {"sign", CE_SIGN},
                 {"exp", CE_EXP},     {"ln", CE_LN},           {"log", CE_LN},
                 {"log10", CE_LOG10}, {"logit", CE_LOGIT},     {"invlogit", CE_INVLOGIT},
                 {"sin", CE_SIN},     {"cos", CE_COS},         {"atan", CE_ATAN},
                 {"sinh", CE_SINH},   {"cosh", CE_COSH},       {"ln1p", CE_LN1P},
                 {"log1p", CE_LN1P},  {"ln1m", CE_LN1M},       {"log1m", CE_LN1M},
                 {"expm1", CE_EXPM1}, {"invcloglog", CE_INVCLOGLOG},
                 {"upper", CE_UPPER}, {"strupper", CE_UPPER},  {"lower", CE_LOWER},
                 {"strlower", CE_LOWER}, {"trim", CE_TRIM},    {"strtrim", CE_TRIM},
                 {"ltrim", CE_LTRIM}, {"strltrim", CE_LTRIM},  {"rtrim", CE_RTRIM},
                 {"strrtrim", CE_RTRIM}, {"strlen", CE_STRLEN}, {"length", CE_STRLEN}};
    const int replace = p->grammar == CE_GRAMMAR_REPLACE;
    int args[64], count;
    for (size_t i = 0; i < sizeof(unary) / sizeof(*unary); i++)
    {
        if (!ce_name_is(name, len, unary[i].name))
            continue;
        int op = unary[i].op;
        if (replace && op > CE_SIGN)
            return ce_fail(p);
        if (!ce_math(p, op))
            return ce_fail(p);
        count = ce_arguments(p, args, 2);
        if (p->failed || count != 1)
            return ce_fail(p);
        int want_str = op == CE_UPPER || op == CE_LOWER || op == CE_TRIM || op == CE_LTRIM ||
                       op == CE_RTRIM || op == CE_STRLEN;
        if (ce_is_str(p, args[0]) != want_str)
            return ce_fail(p);
        return ce_add_node(p, op, args[0], args[0], 0);
    }
    if (!replace)
    {
        int r = ce_random(p, name, len);
        if (r != -2)
            return r;
    }
    if (ce_name_is(name, len, "missing"))
    {
        count = ce_arguments(p, args, 64);
        if (p->failed || count < 1)
            return ce_fail(p);
        int result = -1;
        for (int i = 0; i < count; i++)
        {
            if (replace && ce_is_str(p, args[i]))
                return ce_fail(p);
            int one = ce_add_node(p, ce_is_str(p, args[i]) ? CE_SMISSING : CE_MISSING, args[i],
                                  args[i], 0);
            result = result < 0 ? one : ce_add_node(p, CE_OR, result, one, 0);
        }
        return result;
    }
    if (ce_name_is(name, len, "min") || ce_name_is(name, len, "max"))
    {
        int op = name[1] == 'i' ? CE_MIN : CE_MAX;
        count = ce_arguments(p, args, 64);
        if (p->failed || count < 2)
            return ce_fail(p);
        for (int i = 0; i < count; i++)
            if (ce_is_str(p, args[i]))
                return ce_fail(p);
        int result = args[0];
        for (int i = 1; i < count; i++)
            result = ce_add_node(p, op, result, args[i], 0);
        return result;
    }
    if (ce_name_is(name, len, "inrange"))
    {
        count = ce_arguments(p, args, 4);
        if (p->failed || count != 3)
            return ce_fail(p);
        for (int i = 0; i < 3; i++)
            if (ce_is_str(p, args[i]))
                return ce_fail(p);
        return ce_set3(p, ce_add_node(p, CE_INRANGE, args[0], args[1], 0), args[2], -1);
    }
    if (ce_name_is(name, len, "cond"))
    {
        count = ce_arguments(p, args, 5);
        if (p->failed || (count != 3 && count != 4) || ce_is_str(p, args[0]))
            return ce_fail(p);
        int s = ce_is_str(p, args[1]);
        for (int i = 2; i < count; i++)
            if (ce_is_str(p, args[i]) != s)
                return ce_fail(p);
        if (s && replace)
            return ce_fail(p);
        int n = ce_add_node(p, s ? CE_SCOND : CE_COND, args[0], args[1], 0);
        return ce_set3(p, n, args[2], count > 3 ? args[3] : -1);
    }
    if (replace)
        return ce_fail(p);
    if (ce_name_is(name, len, "round"))
    {
        count = ce_arguments(p, args, 3);
        if (p->failed || count < 1 || count > 2 || ce_is_str(p, args[0]) ||
            (count == 2 && ce_is_str(p, args[1])))
            return ce_fail(p);
        return count == 1 ? ce_add_node(p, CE_ROUND, args[0], args[0], 0)
                          : ce_add_node(p, CE_ROUND2, args[0], args[1], 0);
    }
    if (ce_name_is(name, len, "atan2"))
    {
        count = ce_arguments(p, args, 3);
        if (p->failed || count != 2 || ce_is_str(p, args[0]) || ce_is_str(p, args[1]) ||
            !ce_math(p, CE_ATAN2))
            return ce_fail(p);
        return ce_add_node(p, CE_ATAN2, args[0], args[1], 0);
    }
    if (ce_name_is(name, len, "mod"))
    {
        count = ce_arguments(p, args, 3);
        if (p->failed || count != 2 || ce_is_str(p, args[0]) || ce_is_str(p, args[1]))
            return ce_fail(p);
        return ce_add_node(p, CE_MOD, args[0], args[1], 0);
    }
    if (ce_name_is(name, len, "inlist"))
    {
        count = ce_arguments(p, args, 64);
        if (p->failed || count < 2)
            return ce_fail(p);
        int s = ce_is_str(p, args[0]);
        if (s && count > 10) /* Stata's limit for strings: r(130) */
            return ce_fail(p);
        int result = -1;
        for (int i = 1; i < count; i++)
        {
            if (ce_is_str(p, args[i]) != s)
                return ce_fail(p);
            int one = ce_add_node(p, s ? CE_SEQ : CE_EQ, args[0], args[i], 0);
            result = result < 0 ? one : ce_add_node(p, CE_OR, result, one, 0);
        }
        return result;
    }
    if (ce_name_is(name, len, "sum"))
    {
        count = ce_arguments(p, args, 2);
        if (p->failed || count != 1 || ce_is_str(p, args[0]) || p->nodes[args[0]].has_sum ||
            p->nsum == CE_MAX_SUMS)
            return ce_fail(p);
        int n = ce_add_node(p, CE_SUM, args[0], args[0], p->nsum);
        if (!p->failed)
            p->sums[p->nsum++] = n;
        return n;
    }
    if (ce_name_is(name, len, "substr"))
    {
        count = ce_arguments(p, args, 4);
        if (p->failed || count != 3 || !ce_is_str(p, args[0]) || ce_is_str(p, args[1]) ||
            ce_is_str(p, args[2]))
            return ce_fail(p);
        return ce_set3(p, ce_add_node(p, CE_SUBSTR, args[0], args[1], 0), args[2], -1);
    }
    if (ce_name_is(name, len, "strpos"))
    {
        count = ce_arguments(p, args, 3);
        if (p->failed || count != 2 || !ce_is_str(p, args[0]) || !ce_is_str(p, args[1]))
            return ce_fail(p);
        return ce_add_node(p, CE_STRPOS, args[0], args[1], 0);
    }
    return ce_fail(p);
}

/* A string literal "...": compound quotes and other forms belong to Stata. */
static int ce_string_literal(ce_parser *p)
{
    const char *start = ++p->p;
    while (*p->p && *p->p != '"')
        p->p++;
    if (*p->p != '"' || p->p[1] == '\'')
        return ce_fail(p);
    int n = ce_add_node(p, CE_SCONST, 0, 0, 0);
    if (!p->failed)
    {
        p->nodes[n].text = start;
        p->nodes[n].len = (int)(p->p - start);
    }
    p->p++;
    return n;
}

/* The k-th (one-based) name of a space-separated list, or 0. */
static int ce_word(const char *list, int k, char *out, size_t size)
{
    while (list && *list)
    {
        while (*list == ' ')
            list++;
        if (!*list)
            break;
        const char *end = list;
        while (*end && *end != ' ')
            end++;
        if (--k == 0)
        {
            size_t n = (size_t)(end - list);
            if (n >= size)
                return 0;
            memcpy(out, list, n);
            out[n] = 0;
            return 1;
        }
        list = end;
    }
    return 0;
}

/* A numeric literal of the generate grammar, as Stata's lexer delimits it:
 * digits, a decimal point and digits, an exponent. Integers of up to 15
 * digits are exact here; any other literal is the scalar Stata bound it to. */
static int ce_number(ce_parser *p)
{
    const char *start = p->p, *q = p->p;
    int fraction = 0, exponent = 0;
    while (isdigit((unsigned char)*q))
        q++;
    if (*q == '.')
    {
        fraction = 1;
        q++;
        while (isdigit((unsigned char)*q))
            q++;
    }
    if ((*q == 'e' || *q == 'E') &&
        (isdigit((unsigned char)q[1]) ||
         ((q[1] == '+' || q[1] == '-') && isdigit((unsigned char)q[2]))))
    {
        exponent = 1;
        q += q[1] == '+' || q[1] == '-' ? 2 : 1;
        while (isdigit((unsigned char)*q))
            q++;
    }
    if (isalnum((unsigned char)*q) || *q == '_' || *q == '.')
        return ce_fail(p);
    size_t len = (size_t)(q - start);
    p->p = q;
    if (!fraction && !exponent && len < 16)
    {
        double value = 0;
        for (const char *d = start; d < q; d++)
            value = value * 10 + (*d - '0');
        return ce_add_node(p, CE_CONST, 0, 0, value);
    }
    char scalar[33];
    double value = 0;
    int k = ce_lookup(p->literals, start, len);
    if (!k || !ce_word(p->scalars, k, scalar, sizeof(scalar)) || SF_scal_use(scalar, &value))
        return ce_fail(p);
    return ce_add_node(p, CE_CONST, 0, 0, value);
}

static int ce_primary(ce_parser *p)
{
    ce_space(p);
    if (++p->depth > p->max_depth)
        return ce_fail(p);
    int result = 0;
    char c = *p->p;
    if (c == '(')
    {
        p->p++;
        result = ce_expression(p, 0);
        ce_space(p);
        if (*p->p != ')')
            ce_fail(p);
        else
            p->p++;
    }
    else if (c == '"' && p->grammar == CE_GRAMMAR_GENERATE)
        result = ce_string_literal(p);
    else if (p->grammar == CE_GRAMMAR_GENERATE &&
             (isdigit((unsigned char)c) || (c == '.' && isdigit((unsigned char)p->p[1]))))
        result = ce_number(p);
    else if (isdigit((unsigned char)c))
    {
        /* Only exact small integers: decimal conversion/hex/exponents are
         * delegated, avoiding differences between strtod and Stata's lexer. */
        double value = 0;
        do
        {
            value = value * 10 + (*p->p++ - '0');
        } while (isdigit((unsigned char)*p->p));
        if (value > 9007199254740991.0)
            ce_fail(p);
        result = ce_add_node(p, CE_CONST, 0, 0, value);
    }
    else if (c == '.')
    {
        p->p++;
        double value = p->missing;
        if (*p->p >= 'a' && *p->p <= 'z')
            value += (double)(*p->p++ - 'a' + 1) * 0x1p+1011;
        result = ce_add_node(p, CE_CONST, 0, 0, value);
    }
    else if (isalpha((unsigned char)c) || c == '_')
    {
        const char *start = p->p++;
        while (isalnum((unsigned char)*p->p) || *p->p == '_')
            p->p++;
        size_t len = (size_t)(p->p - start);
        /* No blank is skipped here: Stata refuses one between a name and its
         * ( or [, and so does the parse, which then ends at the bracket. */
        /* r(mean), e(N), scalar(x): a constant that Stata bound to a scalar */
        const char *close = p->p == start + len && *p->p == '(' && p->literals
                                ? strchr(p->p, ')') : NULL;
        int bound = close ? ce_lookup(p->literals, start, (size_t)(close + 1 - start)) : 0;
        if (bound)
        {
            char scalar[33];
            double value = 0;
            if (!ce_word(p->scalars, bound, scalar, sizeof(scalar)) || SF_scal_use(scalar, &value))
                return ce_fail(p);
            p->p = close + 1;
            result = ce_add_node(p, CE_CONST, 0, 0, value);
        }
        else if (*p->p == '(')
            result = ce_function(p, start, len);
        else if (len == 2 && start[0] == '_' && (start[1] == 'n' || start[1] == 'N'))
            result = ce_add_node(p, start[1] == 'n' ? CE_ROW : CE_N, 0, 0, 0);
        else if (p->grammar == CE_GRAMMAR_GENERATE && ce_name_is(start, len, "_pi"))
            result = ce_add_node(p, CE_CONST, 0, 0, CE_PI);
        else
        {
            int v = ce_lookup(p->vars, start, len);
            if (v)
            {
                int is_string = SF_var_is_string(v) != 0;
                if (is_string && (p->grammar == CE_GRAMMAR_REPLACE || SF_var_is_strl(v)))
                    return ce_fail(p);
                if (*p->p == '[')
                {
                    if (p->grammar == CE_GRAMMAR_REPLACE)
                        return ce_fail(p);
                    p->p++;
                    int index = ce_expression(p, 0);
                    ce_space(p);
                    if (p->failed || *p->p != ']' || ce_is_str(p, index))
                        return ce_fail(p);
                    p->p++;
                    result = ce_add_node(p, is_string ? CE_SLAG : CE_LAG, v, index, 0);
                }
                else
                    result = ce_add_node(p, is_string ? CE_SVAR : CE_VAR, v, 0, 0);
            }
            else if (len <= 32 && ce_lookup(p->scalars, start, len) && *p->p != '[')
            {
                char scalar[33];
                double value = 0;
                memcpy(scalar, start, len);
                scalar[len] = 0;
                if (SF_scal_use(scalar, &value))
                    ce_fail(p);
                result = ce_add_node(p, CE_CONST, 0, 0, value);
            }
            else
                ce_fail(p);
        }
    }
    else
        ce_fail(p);
    p->depth--;
    return result;
}

/* An operand of ^: a unary - or ! applies to the next primary only. */
static int ce_power_operand(ce_parser *p)
{
    ce_space(p);
    char c = *p->p;
    if ((c == '-' || c == '!' || c == '~') && p->p[1] != '=')
    {
        if (++p->depth > p->max_depth)
            return ce_fail(p);
        p->p++;
        ce_space(p);
        if (c != '-' && *p->p == '-') /* !-x is an error in Stata */
            return ce_fail(p);
        int child = ce_power_operand(p);
        if (ce_is_str(p, child))
            return ce_fail(p);
        p->depth--;
        return ce_add_node(p, c == '-' ? CE_NEG : CE_NOT, child, child, 0);
    }
    return ce_primary(p);
}

static int ce_power(ce_parser *p)
{
    int left = ce_primary(p);
    while (!p->failed)
    {
        ce_space(p);
        if (*p->p != '^')
            break;
        if (p->grammar == CE_GRAMMAR_REPLACE)
            return ce_fail(p);
        p->p++;
        int right = ce_power_operand(p);
        if (ce_is_str(p, left) || ce_is_str(p, right))
            return ce_fail(p);
        if (!ce_math(p, CE_POW) &&
            !(p->nodes[right].op == CE_CONST && p->nodes[right].value == floor(p->nodes[right].value) &&
              fabs(p->nodes[right].value) <= 64))
            return ce_fail(p);
        left = ce_add_node(p, CE_POW, left, right, 0);
    }
    return left;
}

static int ce_unary(ce_parser *p)
{
    ce_space(p);
    char c = *p->p;
    if (c == '-' || c == '!' || c == '~')
    {
        if (++p->depth > p->max_depth)
            return ce_fail(p);
        p->p++;
        ce_space(p);
        if (c != '-' && *p->p == '-') /* !-x is an error in Stata */
            return ce_fail(p);
        int child = ce_unary(p);
        if (ce_is_str(p, child))
            return ce_fail(p);
        p->depth--;
        return ce_add_node(p, c == '-' ? CE_NEG : CE_NOT, child, child, 0);
    }
    return ce_power(p);
}

/* Stata's operator.sthlp gives DISTINCT precedence to / and *, - and +,
 * and each comparison. Do not substitute C's usual precedence groups.
 * Low to high: | & == >= <= < > != ~= + - * / unary ^. */
static int ce_expression(ce_parser *p, int level)
{
    if (level == 13)
        return ce_unary(p);
    int left = ce_expression(p, level + 1);
    while (!p->failed)
    {
        ce_space(p);
        int op = -1, width = 1;
        const char *s = p->p;
        if (level == 0 && s[0] == '|')
            op = CE_OR;
        if (level == 1 && s[0] == '&')
            op = CE_AND;
        if (level == 2 && s[0] == '=' && s[1] == '=')
        {
            op = CE_EQ;
            width = 2;
        }
        if (level == 3 && s[0] == '>' && s[1] == '=')
        {
            op = CE_GE;
            width = 2;
        }
        if (level == 4 && s[0] == '<' && s[1] == '=')
        {
            op = CE_LE;
            width = 2;
        }
        if (level == 5 && s[0] == '<' && s[1] != '=')
            op = CE_LT;
        if (level == 6 && s[0] == '>' && s[1] != '=')
            op = CE_GT;
        if (s[1] == '=' && ((level == 7 && s[0] == '!') || (level == 8 && s[0] == '~')))
        {
            op = CE_NE;
            width = 2;
        }
        if (level == 9 && s[0] == '+')
            op = CE_ADD;
        if (level == 10 && s[0] == '-')
            op = CE_SUB;
        if (level == 11 && s[0] == '*')
            op = CE_MUL;
        if (level == 12 && s[0] == '/')
            op = CE_DIV;
        if (op < 0)
            break;
        p->p += width;
        int right = ce_expression(p, level + 1);
        if (p->failed)
            break;
        int ls = ce_is_str(p, left), rs = ce_is_str(p, right);
        if (ls != rs)
            return ce_fail(p);
        if (ls)
        {
            if (op == CE_ADD)
                op = CE_SCAT;
            else if (op >= CE_EQ && op <= CE_GE)
            {
                static const int string_op[] = {CE_SEQ, CE_SNE, CE_SLT, CE_SLE, CE_SGT, CE_SGE};
                op = string_op[op - CE_EQ];
            }
            else
                return ce_fail(p);
        }
        left = ce_add_node(p, op, left, right, 0);
    }
    return left;
}

void ce_parser_init(ce_parser *p, ce_node *nodes, int capacity, int grammar, const char *vars,
                    const char *scalars, const int *strw)
{
    memset(p, 0, sizeof(*p));
    p->nodes = nodes;
    p->capacity = capacity;
    p->grammar = grammar;
    p->vars = vars;
    p->scalars = scalars;
    p->strw = strw;
    p->missing = SV_missval;
    p->max_depth = grammar == CE_GRAMMAR_REPLACE ? 32 : 64;
}

int ce_parse(ce_parser *p, const char *text)
{
    p->p = text;
    p->depth = 0;
    int root = ce_expression(p, 0);
    ce_space(p);
    if (p->failed || *p->p)
    {
        p->failed = 1;
        return -1;
    }
    return root;
}

int ce_variable(ce_parser *p, int v)
{
    int n = ce_add_node(p, SF_var_is_string(v) ? CE_SVAR : CE_VAR, v, 0, 0);
    return p->failed ? -1 : n;
}

int ce_known_function(const char *name, size_t len)
{
    static const char *const known[] = {
        "abs", "sqrt", "floor", "ceil", "int", "sign", "exp", "ln", "log", "log10", "logit",
        "invlogit", "sin", "cos", "atan", "atan2", "sinh", "cosh", "ln1p", "log1p", "ln1m",
        "log1m", "expm1", "invcloglog", "upper", "strupper", "lower", "strlower", "trim",
        "strtrim", "ltrim", "strltrim", "rtrim", "strrtrim", "strlen", "length", "missing",
        "min", "max", "inrange", "cond", "round", "mod", "inlist", "sum", "substr", "strpos"};
    for (size_t i = 0; i < sizeof(known) / sizeof(*known); i++)
        if (ce_name_is(name, len, known[i]))
            return 1;
    return 0;
}

int ce_whole_within(const ce_parser *p, int node, double lo, double hi)
{
    const ce_node *n = &p->nodes[node];
    switch (n->op)
    {
    case CE_CONST:
    {
        double code = (n->value - p->missing) * 0x1p-1011; /* 0 for ., 1 for .a ... 26 for .z */
        return n->value < p->missing ? n->value >= lo && n->value <= hi && n->value == floor(n->value)
                                     : code <= 26 && code == floor(code);
    }
    case CE_NOT: case CE_EQ: case CE_NE: case CE_LT: case CE_LE: case CE_GT: case CE_GE:
    case CE_AND: case CE_OR: case CE_MISSING: case CE_INRANGE: case CE_SEQ: case CE_SNE:
    case CE_SLT: case CE_SLE: case CE_SGT: case CE_SGE: case CE_SMISSING:
        return 1; /* 0 or 1 */
    case CE_STRLEN: case CE_STRPOS:
        return hi >= CE_STR_MAX;
    case CE_SIGN: /* sign(x) of a finite value beyond missing is missing */
        return 1;
    case CE_MIN: case CE_MAX:
        return ce_whole_within(p, n->a, lo, hi) && ce_whole_within(p, n->b, lo, hi);
    case CE_COND:
        return ce_whole_within(p, n->b, lo, hi) && ce_whole_within(p, n->c, lo, hi) &&
               (n->d < 0 || ce_whole_within(p, n->d, lo, hi));
    default:
        return 0;
    }
}

int ce_string_bound(const ce_parser *p, int node)
{
    const ce_node *n = &p->nodes[node];
    int a, b;
    switch (n->op)
    {
    case CE_SCONST:
        return n->len;
    case CE_SVAR: case CE_SLAG:
        return p->strw && p->strw[n->a - 1] > 0 ? p->strw[n->a - 1] : CE_STR_MAX + 1;
    case CE_SCAT:
        a = ce_string_bound(p, n->a);
        b = ce_string_bound(p, n->b);
        return a + b;
    case CE_SUBSTR:
        a = ce_string_bound(p, n->a);
        if (p->nodes[n->c].op == CE_CONST && p->nodes[n->c].value < a)
            a = p->nodes[n->c].value > 0 ? (int)p->nodes[n->c].value : 0;
        return a;
    case CE_UPPER: case CE_LOWER: case CE_TRIM: case CE_LTRIM: case CE_RTRIM:
        return ce_string_bound(p, n->a);
    case CE_SCOND:
        a = ce_string_bound(p, n->b);
        b = ce_string_bound(p, n->c);
        a = a > b ? a : b;
        if (n->d >= 0 && (b = ce_string_bound(p, n->d)) > a)
            a = b;
        return a;
    default:
        return CE_STR_MAX + 1;
    }
}

void ce_mark_needed(const ce_parser *p, int root, unsigned char *need, int stop_at_sum)
{
    if (root < 0 || need[root])
        return;
    need[root] = 1;
    const ce_node *n = &p->nodes[root];
    int op = n->op;
    if (op <= CE_N || op == CE_SVAR || op == CE_SCONST || op == CE_RAND)
        return;
    if (op == CE_SUM)
    {
        if (!stop_at_sum)
            ce_mark_needed(p, n->a, need, 0);
        return;
    }
    if (op == CE_LAG || op == CE_SLAG)
    {
        ce_mark_needed(p, n->b, need, stop_at_sum);
        return;
    }
    ce_mark_needed(p, n->a, need, stop_at_sum);
    ce_mark_needed(p, n->b, need, stop_at_sum);
    if (op == CE_INRANGE || op == CE_COND || op == CE_SCOND || op == CE_SUBSTR)
    {
        ce_mark_needed(p, n->c, need, stop_at_sum);
        if (n->d >= 0)
            ce_mark_needed(p, n->d, need, stop_at_sum);
    }
}

int ce_exact_available(const ce_parser *p, const unsigned char *need)
{
    for (int k = 0; k < p->count; k++)
        if (need[k] && !ce_libm(ce_op_libm(p->nodes[k].op)))
            return 0;
    return 1;
}

/* ---- scratch ------------------------------------------------------------ */

int ce_scratch_init(ce_scratch *s, int nodes, int with_strings)
{
    memset(s, 0, sizeof(*s));
    s->nodes = nodes;
    size_t n = (size_t)(nodes > 0 ? nodes : 1) * CE_TILE;
    s->num = (double *)malloc(n * sizeof(double));
    if (with_strings)
        s->str = (ce_str *)malloc(n * sizeof(ce_str));
    if (!s->num || (with_strings && !s->str))
    {
        ce_scratch_free(s);
        return 920;
    }
    return 0;
}

void ce_scratch_free(ce_scratch *s)
{
    free(s->num);
    free(s->str);
    ce_block *b = s->head;
    while (b)
    {
        ce_block *next = b->next;
        free(b);
        b = next;
    }
    memset(s, 0, sizeof(*s));
}

void ce_arena_rewind(ce_scratch *s)
{
    for (ce_block *b = s->head; b; b = b->next)
        b->used = 0;
    s->cur = s->head;
}

static char *ce_alloc(ce_scratch *s, size_t n)
{
    ce_block *b = s->cur;
    while (b && b->used + n > b->cap)
    {
        b = b->next;
        if (b)
            b->used = 0;
    }
    if (!b)
    {
        size_t cap = n > (size_t)1 << 18 ? n : (size_t)1 << 18;
        b = (ce_block *)malloc(sizeof(ce_block) + cap);
        if (!b)
            return NULL;
        b->next = NULL;
        b->cap = cap;
        b->used = 0;
        if (s->cur)
        {
            /* Insert after the current block so later blocks stay reusable. */
            b->next = s->cur->next;
            s->cur->next = b;
        }
        else
        {
            b->next = s->head;
            s->head = b;
        }
    }
    s->cur = b;
    char *out = b->data + b->used;
    b->used += n;
    return out;
}

/* The length of a string whose buffer holds whole 8-byte words up to and
 * including its terminator (ce_alloc of ce_padded): word by word, as a
 * library call costs more than the scan for the short values of most
 * string variables. Bytes after the terminator may be anything; the lowest
 * zero byte flagged is the terminator. */
static CTOOLS_INLINE size_t ce_padded(size_t width) { return (width + 8) & ~(size_t)7; }
static CTOOLS_INLINE size_t ce_length(const char *p)
{
    for (size_t k = 0;; k += 8)
    {
        uint64_t v;
        memcpy(&v, p + k, sizeof(v));
        uint64_t zero = (v - 0x0101010101010101ULL) & ~v & 0x8080808080808080ULL;
        if (zero)
            return k + (size_t)(__builtin_ctzll(zero) >> 3); /* little-endian */
    }
}

/* Copies of a few bytes inline, longer ones by the library. */
static CTOOLS_INLINE void ce_copy(char *to, const char *from, size_t n)
{
    if (n > 16)
        memcpy(to, from, n);
    else
        for (size_t i = 0; i < n; i++)
            to[i] = from[i];
}

/* Give back the unused tail of the latest allocation. */
static void ce_trim(ce_scratch *s, const char *start, size_t used)
{
    ce_block *b = s->cur;
    b->used = (size_t)(start - b->data) + used;
}

/* ---- evaluation ---------------------------------------------------------- */

/* The row x[index] reads at tile position i, or 0 outside the data (or the
 * group): subscripts truncate toward zero. */
static CTOOLS_INLINE int ce_target_row(const ce_rows *r, int i, double index, double missing)
{
    if (index >= missing)
        return 0;
    double t = trunc(index);
    if (r->gstart)
        return t >= 1 && t <= r->gsize[i] ? r->gstart[i] + (int)t : 0;
    return t >= 1 && t <= r->nobs ? (int)t : 0;
}

static int ce_compare(ce_str a, ce_str b)
{
    int n = a.len < b.len ? a.len : b.len;
    int c = n ? memcmp(a.s, b.s, (size_t)n) : 0;
    return c ? c : (a.len > b.len) - (a.len < b.len);
}

static double ce_substr_start(double v, int len)
{
    double k = trunc(v);
    if (k < 0)
        k += len + 1;
    return k;
}

int ce_eval_tile(const ce_parser *p, const unsigned char *need, const ce_rows *r, ce_scratch *s)
{
    const double missing = p->missing;
    const int count = r->count;
    const int *rows = r->rows;
    int timed = -1; /* the kind of work since the last lap */
    for (int node = 0; node < p->count; node++)
    {
        if (need && !need[node])
            continue;
        const ce_node *n = &p->nodes[node];
        /* (constants, _n and _N count with the work around them) */
        if (s->clock && n->op != CE_CONST && n->op != CE_ROW && n->op != CE_N)
        {
            int reads = n->op == CE_VAR || n->op == CE_LAG || n->op == CE_SVAR || n->op == CE_SLAG;
            int kind = reads ? CE_TIME_LOAD : CE_TIME_EVAL;
            if (timed >= 0 && timed != kind)
                ce_lap(s->clock, timed);
            timed = kind;
        }
        double *out = ce_slot(s, node);
        const double *a = ce_slot(s, n->a), *b = ce_slot(s, n->b), *c = ce_slot(s, n->c);
#define CE_MAP(expression)                                                                         \
    do                                                                                             \
    {                                                                                              \
        for (int i = 0; i < count; i++)                                                            \
            out[i] = (expression);                                                                 \
    } while (0)
/* fast mode: a whole-tile kernel call; exact mode: the scalar expression */
#define CE_FAST(call, expression)                                                                  \
    do                                                                                             \
    {                                                                                              \
        if (p->fast)                                                                               \
            call;                                                                                  \
        else                                                                                       \
            CE_MAP(expression);                                                                    \
    } while (0)
        switch (n->op)
        {
        case CE_CONST:
            CE_MAP(n->value);
            break;
        case CE_VAR:
            for (int i = 0; i < count; i++)
            {
                int rc = SF_vdata(n->a, rows[i], &out[i]);
                if (rc)
                    return rc;
            }
            break;
        case CE_ROW:
            if (r->gstart)
                CE_MAP(rows[i] - r->gstart[i]);
            else
                CE_MAP(rows[i]);
            break;
        case CE_N:
            if (r->gstart)
                CE_MAP(r->gsize[i]);
            else
                CE_MAP(r->nobs);
            break;
        case CE_NEG:
            CE_MAP(ce_neg(a[i], missing));
            break;
        case CE_NOT:
            CE_MAP(a[i] == 0);
            break;
        case CE_ADD:
            CE_MAP(ce_add(a[i], b[i], missing));
            break;
        case CE_SUB:
            CE_MAP(ce_sub(a[i], b[i], missing));
            break;
        case CE_MUL:
            CE_MAP(ce_mul(a[i], b[i], missing));
            break;
        case CE_DIV:
            CE_MAP(ce_div(a[i], b[i], missing));
            break;
        case CE_EQ:
            CE_MAP(a[i] == b[i]);
            break;
        case CE_NE:
            CE_MAP(a[i] != b[i]);
            break;
        case CE_LT:
            CE_MAP(a[i] < b[i]);
            break;
        case CE_LE:
            CE_MAP(a[i] <= b[i]);
            break;
        case CE_GT:
            CE_MAP(a[i] > b[i]);
            break;
        case CE_GE:
            CE_MAP(a[i] >= b[i]);
            break;
        case CE_AND:
            CE_MAP(a[i] != 0 && b[i] != 0);
            break;
        case CE_OR:
            CE_MAP(a[i] != 0 || b[i] != 0);
            break;
        case CE_ABS:
            CE_MAP(ce_abs(a[i], missing));
            break;
        case CE_SQRT:
            CE_MAP(ce_sqrt(a[i], missing));
            break;
        case CE_FLOOR:
            CE_MAP(floor(a[i]));
            break;
        case CE_CEIL:
            CE_MAP(ceil(a[i]));
            break;
        case CE_INT:
            CE_MAP(ce_int(a[i]));
            break;
        case CE_SIGN:
            CE_MAP(ce_sign(a[i], missing));
            break;
        case CE_MISSING:
            CE_MAP(a[i] >= missing);
            break;
        case CE_MIN:
            CE_MAP(ce_min(a[i], b[i], missing));
            break;
        case CE_MAX:
            CE_MAP(ce_max(a[i], b[i], missing));
            break;
        case CE_INRANGE:
            CE_MAP(ce_inrange(a[i], b[i], c[i], missing));
            break;
        case CE_COND:
            if (n->d >= 0)
            {
                const double *d = ce_slot(s, n->d);
                CE_MAP(a[i] >= missing ? d[i] : a[i] != 0 ? b[i] : c[i]);
            }
            else
                CE_MAP(a[i] != 0 ? b[i] : c[i]);
            break;
        case CE_POW:
            CE_MAP(ce_pow(a[i], b[i], missing));
            break;
        case CE_EXP:
            CE_FAST(ctools_fm_exp_n(out, a, count, missing), ce_exp(a[i], missing));
            break;
        case CE_LN:
            CE_FAST(ctools_fm_ln_n(out, a, count, missing), ce_ln(a[i], missing));
            break;
        case CE_LOG10:
            CE_FAST(ctools_fm_log10_n(out, a, count, missing), ce_log10(a[i], missing));
            break;
        case CE_ROUND:
            CE_MAP(ce_round1(a[i], missing));
            break;
        case CE_ROUND2:
            /* Keep the division, including at half units. Hoisting the
             * constant also takes the zero and missing tests out of the loop. */
            if (p->nodes[n->b].op == CE_CONST)
            {
                const double unit = p->nodes[n->b].value;
                CE_MAP(ce_round2(a[i], unit, missing));
            }
            else
                CE_MAP(ce_round2(a[i], b[i], missing));
            break;
        case CE_MOD:
            CE_MAP(ce_mod(a[i], b[i], missing));
            break;
        case CE_LOGIT:
            CE_FAST(ctools_fm_logit_n(out, a, count, missing), ce_logit(a[i], missing));
            break;
        case CE_INVLOGIT:
            CE_FAST(ctools_fm_invlogit_n(out, a, count, missing), ce_invlogit(a[i], missing));
            break;
        case CE_SIN:
            CE_FAST(ctools_fm_sin_n(out, a, count, missing), ce_sin(a[i], missing));
            break;
        case CE_COS:
            CE_FAST(ctools_fm_cos_n(out, a, count, missing), ce_cos(a[i], missing));
            break;
        case CE_ATAN:
            CE_FAST(ctools_fm_atan_n(out, a, count, missing), ce_atan(a[i], missing));
            break;
        case CE_ATAN2:
            CE_FAST(ctools_fm_atan2_n(out, a, b, count, missing), ce_atan2(a[i], b[i], missing));
            break;
        case CE_SINH:
            CE_FAST(ctools_fm_sinh_n(out, a, count, missing), ce_sinh(a[i], missing));
            break;
        case CE_COSH:
            CE_FAST(ctools_fm_cosh_n(out, a, count, missing), ce_cosh(a[i], missing));
            break;
        case CE_LN1P:
            CE_FAST(ctools_fm_ln1p_n(out, a, count, missing), ce_ln1p(a[i], missing));
            break;
        case CE_LN1M:
            CE_FAST(ctools_fm_ln1m_n(out, a, count, missing), ce_ln1m(a[i], missing));
            break;
        case CE_EXPM1:
            CE_FAST(ctools_fm_expm1_n(out, a, count, missing), ce_expm1(a[i], missing));
            break;
        case CE_INVCLOGLOG:
            CE_MAP(ce_invcloglog(a[i], missing));
            break;
        case CE_LAG:
        {
            /* Reuse a plain read only if this pass actually evaluated it.
             * Check the row number too: an if may leave holes in the tile. */
            if (p->nodes[n->b].op != CE_CONST && p->nodes[n->b].op != CE_N)
            {
                const double *source = n->d >= 0 && (!need || need[n->d]) ? ce_slot(s, n->d) : NULL;
                for (int i = 0; i < count; i++)
                {
                    int target = ce_target_row(r, i, b[i], missing);
                    int at = target - rows[0];
                    if (!target)
                        out[i] = missing;
                    else if (source && (unsigned)at < (unsigned)count && rows[at] == target)
                        out[i] = source[at];
                    else
                    {
                        int rc = SF_vdata(n->a, target, &out[i]);
                        if (rc)
                            return rc;
                    }
                }
                break;
            }
            /* A subscript such as x[1] or x[_N] often addresses the same
             * cell throughout a group. Only reuse a valid absolute row
             * within this tile, before any results are written back. */
            int previous = 0;
            for (int i = 0; i < count; i++)
            {
                int target = ce_target_row(r, i, b[i], missing);
                if (!target)
                    out[i] = missing;
                else if (target == previous)
                    out[i] = out[i - 1];
                else
                {
                    int rc = SF_vdata(n->a, target, &out[i]);
                    if (rc)
                        return rc;
                }
                previous = target;
            }
            break;
        }
        case CE_SUM:
        {
            const double *sum = r->sums[(int)n->value];
            CE_MAP(sum[i]);
            break;
        }
        case CE_RAND:
        {
            const double *draw = r->draws[(int)n->value];
            CE_MAP(draw[rows[i] - 1]);
            break;
        }
        /* ---- strings ---- */
        case CE_SCONST:
        {
            ce_str *so = ce_sslot(s, node);
            for (int i = 0; i < count; i++)
                so[i] = (ce_str){n->text, n->len};
            break;
        }
        case CE_SVAR:
        case CE_SLAG:
        {
            ce_str *so = ce_sslot(s, node);
            int width = p->strw && p->strw[n->a - 1] > 0 ? p->strw[n->a - 1] : CE_STR_MAX;
            int previous = 0;
            for (int i = 0; i < count; i++)
            {
                int target = rows[i];
                if (n->op == CE_SLAG)
                {
                    target = ce_target_row(r, i, b[i], missing);
                    if (!target)
                    {
                        previous = 0;
                        so[i] = (ce_str){"", 0};
                        continue;
                    }
                    if (target == previous)
                    {
                        so[i] = so[i - 1]; /* immutable until the tile arena is reset */
                        continue;
                    }
                    previous = target;
                }
                char *buf = ce_alloc(s, ce_padded((size_t)width));
                if (!buf)
                    return 920;
                buf[0] = 0;
                int rc = SF_sdata(n->a, target, buf);
                if (rc)
                    return rc;
                size_t len = ce_length(buf);
                ce_trim(s, buf, len);
                so[i] = (ce_str){buf, (int)len};
            }
            break;
        }
        case CE_SCAT:
        {
            ce_str *so = ce_sslot(s, node);
            const ce_str *sa = ce_sslot(s, n->a), *sb = ce_sslot(s, n->b);
            for (int i = 0; i < count; i++)
            {
                if (!sb[i].len || !sa[i].len)
                {
                    so[i] = sb[i].len ? sb[i] : sa[i];
                    continue;
                }
                size_t len = (size_t)sa[i].len + (size_t)sb[i].len;
                char *buf = ce_alloc(s, len);
                if (!buf)
                    return 920;
                ce_copy(buf, sa[i].s, (size_t)sa[i].len);
                ce_copy(buf + sa[i].len, sb[i].s, (size_t)sb[i].len);
                so[i] = (ce_str){buf, (int)len};
            }
            break;
        }
        case CE_SUBSTR:
        {
            /* substr(s, n1, n2): n1 and n2 truncate toward zero; a negative
             * n1 counts from the end; a missing n2 takes the rest. */
            ce_str *so = ce_sslot(s, node);
            const ce_str *sa = ce_sslot(s, n->a);
            for (int i = 0; i < count; i++)
            {
                int len = sa[i].len;
                so[i] = (ce_str){"", 0};
                if (b[i] >= missing || len == 0)
                    continue;
                double k = ce_substr_start(b[i], len);
                if (k < 1 || k > len)
                    continue;
                double take = len - k + 1;
                if (c[i] < missing)
                {
                    double l = trunc(c[i]);
                    if (l <= 0)
                        continue;
                    if (l < take)
                        take = l;
                }
                so[i] = (ce_str){sa[i].s + (int)k - 1, (int)take};
            }
            break;
        }
        case CE_UPPER:
        case CE_LOWER:
        {
            /* ASCII letters only, as Stata's strupper() and strlower(). */
            ce_str *so = ce_sslot(s, node);
            const ce_str *sa = ce_sslot(s, n->a);
            const int up = n->op == CE_UPPER;
            for (int i = 0; i < count; i++)
            {
                if (!sa[i].len)
                {
                    so[i] = sa[i];
                    continue;
                }
                char *buf = ce_alloc(s, (size_t)sa[i].len);
                if (!buf)
                    return 920;
                for (int k = 0; k < sa[i].len; k++)
                {
                    char ch = sa[i].s[k];
                    if (up && ch >= 'a' && ch <= 'z')
                        ch = (char)(ch - 'a' + 'A');
                    else if (!up && ch >= 'A' && ch <= 'Z')
                        ch = (char)(ch - 'A' + 'a');
                    buf[k] = ch;
                }
                so[i] = (ce_str){buf, sa[i].len};
            }
            break;
        }
        case CE_TRIM:
        case CE_LTRIM:
        case CE_RTRIM:
        {
            /* Blanks (char 32) only, as Stata's strtrim(), strltrim(), strrtrim(). */
            ce_str *so = ce_sslot(s, node);
            const ce_str *sa = ce_sslot(s, n->a);
            for (int i = 0; i < count; i++)
            {
                const char *str = sa[i].s;
                int len = sa[i].len;
                if (n->op != CE_RTRIM)
                    while (len && *str == ' ')
                    {
                        str++;
                        len--;
                    }
                if (n->op != CE_LTRIM)
                    while (len && str[len - 1] == ' ')
                        len--;
                so[i] = (ce_str){str, len};
            }
            break;
        }
        case CE_SCOND:
        {
            ce_str *so = ce_sslot(s, node);
            const ce_str *sb = ce_sslot(s, n->b), *sc = ce_sslot(s, n->c);
            if (n->d >= 0)
            {
                const ce_str *sd = ce_sslot(s, n->d);
                for (int i = 0; i < count; i++)
                    so[i] = a[i] >= missing ? sd[i] : a[i] != 0 ? sb[i] : sc[i];
            }
            else
                for (int i = 0; i < count; i++)
                    so[i] = a[i] != 0 ? sb[i] : sc[i];
            break;
        }
        case CE_SEQ:
        case CE_SNE:
        case CE_SLT:
        case CE_SLE:
        case CE_SGT:
        case CE_SGE:
        {
            const ce_str *sa = ce_sslot(s, n->a), *sb = ce_sslot(s, n->b);
            for (int i = 0; i < count; i++)
            {
                int cmp = ce_compare(sa[i], sb[i]);
                out[i] = n->op == CE_SEQ   ? cmp == 0
                         : n->op == CE_SNE ? cmp != 0
                         : n->op == CE_SLT ? cmp < 0
                         : n->op == CE_SLE ? cmp <= 0
                         : n->op == CE_SGT ? cmp > 0
                                           : cmp >= 0;
            }
            break;
        }
        case CE_STRLEN:
        {
            const ce_str *sa = ce_sslot(s, n->a);
            CE_MAP(sa[i].len);
            break;
        }
        case CE_SMISSING:
        {
            const ce_str *sa = ce_sslot(s, n->a);
            CE_MAP(sa[i].len == 0);
            break;
        }
        case CE_STRPOS:
        {
            /* strpos(s1, s2): first byte position of s2 in s1, 0 if absent;
             * an empty s2 is found at 1 in a nonempty s1 and nothing is found
             * in an empty s1. The bytes of an empty value are not its own, so
             * the search must not read them. */
            const ce_str *sa = ce_sslot(s, n->a), *sb = ce_sslot(s, n->b);
            for (int i = 0; i < count; i++)
            {
                int pos = 0;
                if (!sa[i].len)
                    pos = 0;
                else if (!sb[i].len)
                    pos = 1;
                else if (sb[i].len <= sa[i].len)
                    for (int k = 0; k + sb[i].len <= sa[i].len; k++)
                        if (sa[i].s[k] == sb[i].s[0] &&
                            !memcmp(sa[i].s + k, sb[i].s, (size_t)sb[i].len))
                        {
                            pos = k + 1;
                            break;
                        }
                out[i] = pos;
            }
            break;
        }
        default:
            return 198;
        }
#undef CE_MAP
    }
    ce_lap(s->clock, timed < 0 ? CE_TIME_EVAL : timed);
    return 0;
}
