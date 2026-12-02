/* Exploratory streaming replace. All indices are one-based SPI indices.
 * Recognize a deliberately closed grammar before writing. Native replace
 * owns everything else: unsupported functions, subscripts, time series,
 * promotion, strL, string expressions and version-specific syntax.
 * No data-sized allocations; each worker owns disjoint observations. */
#include "creplace_impl.h"
#include "ctools_config.h"
#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define CR_NODES 128
#define CR_TEXT 8192
#define CR_TILE 256
enum
{
    CR_CONST,
    CR_VAR,
    CR_ROW,
    CR_N,
    CR_NEG,
    CR_NOT,
    CR_ADD,
    CR_SUB,
    CR_MUL,
    CR_DIV,
    CR_EQ,
    CR_NE,
    CR_LT,
    CR_LE,
    CR_GT,
    CR_GE,
    CR_AND,
    CR_OR,
    CR_ABS,
    CR_SQRT,
    CR_FLOOR,
    CR_CEIL,
    CR_INT,
    CR_SIGN,
    CR_MISSING,
    CR_MIN,
    CR_MAX,
    CR_INRANGE,
    CR_COND
};
typedef struct
{
    int op, a, b, c, d;
    double value;
} cr_node;
typedef struct
{
    const char *p, *vars, *scalars;
    cr_node nodes[CR_NODES];
    int count, failed, depth;
    double missing;
} cr_parser;

static void cr_space(cr_parser *p)
{
    while (isspace((unsigned char)*p->p))
        p->p++;
}

static int cr_node_add(cr_parser *p, int op, int a, int b, double value)
{
    if (p->count == CR_NODES)
    {
        p->failed = 1;
        return 0;
    }
    if ((op == CR_NEG || op == CR_NOT) && p->nodes[a].op == CR_CONST)
    {
        double v = p->nodes[a].value;
        value = op == CR_NOT ? v == 0 : v >= p->missing ? p->missing : -v;
        op = CR_CONST;
    }
    /* Repeated variable references share one read per tile, including self
     * replacements. Constants and observation counters are shared as well. */
    if (op <= CR_N)
        for (int i = 0; i < p->count; i++)
            if (p->nodes[i].op == op && p->nodes[i].a == a &&
                !memcmp(&p->nodes[i].value, &value, sizeof(value)))
                return i;
    int n = p->count++;
    p->nodes[n] = (cr_node){op, a, b, 0, -1, value};
    return n;
}

static int cr_variable(const char *vars, const char *name, size_t len)
{
    int index = 0;
    if (!vars)
        return 0;
    while (*vars)
    {
        while (*vars == ' ')
            vars++;
        if (!*vars)
            break;
        const char *end = strchr(vars, ' ');
        size_t n = end ? (size_t)(end - vars) : strlen(vars);
        index++;
        if (n == len && !memcmp(vars, name, n))
            return index;
        vars += n;
    }
    return 0; /* Abbreviations and scalar names belong to Stata. */
}

static int cr_expression(cr_parser *p, int level);
static int cr_function(cr_parser *p, const char *name, size_t len)
{
    static const struct
    {
        const char *name;
        int op, arity;
    } functions[] = {{"abs", CR_ABS, 1},         {"sqrt", CR_SQRT, 1}, {"floor", CR_FLOOR, 1},
                     {"ceil", CR_CEIL, 1},       {"int", CR_INT, 1},   {"sign", CR_SIGN, 1},
                     {"missing", CR_MISSING, 0}, {"min", CR_MIN, 0},   {"max", CR_MAX, 0},
                     {"inrange", CR_INRANGE, 3}, {"cond", CR_COND, -1}};
    int op = -1, arity = 0, args[16], count = 0;
    for (size_t i = 0; i < sizeof(functions) / sizeof(*functions); i++)
    {
        if (strlen(functions[i].name) == len && !memcmp(functions[i].name, name, len))
        {
            op = functions[i].op;
            arity = functions[i].arity;
            break;
        }
    }
    if (op < 0)
    {
        p->failed = 1;
        return 0;
    }
    p->p++; /* opening parenthesis */
    do
    {
        if (count == 16)
        {
            p->failed = 1;
            return 0;
        }
        args[count++] = cr_expression(p, 0);
        cr_space(p);
        if (*p->p != ',')
            break;
        p->p++;
    } while (!p->failed);
    if (p->failed || *p->p != ')' || (arity > 0 && count != arity) ||
        (arity < 0 && count != 3 && count != 4) || ((op == CR_MIN || op == CR_MAX) && count < 2))
    {
        p->failed = 1;
        return 0;
    }
    p->p++;
    if (!arity)
    {
        int result = op == CR_MISSING ? cr_node_add(p, op, args[0], 0, 0) : args[0];
        for (int i = 1; i < count; i++)
        {
            int right = op == CR_MISSING ? cr_node_add(p, op, args[i], 0, 0) : args[i];
            result = cr_node_add(p, op == CR_MISSING ? CR_OR : op, result, right, 0);
        }
        return result;
    }
    int result = cr_node_add(p, op, args[0], count > 1 ? args[1] : 0, 0);
    if (count > 2)
        p->nodes[result].c = args[2];
    if (count > 3)
        p->nodes[result].d = args[3];
    return result;
}
static int cr_atom(cr_parser *p)
{
    cr_space(p);
    if (++p->depth > 32)
    {
        p->failed = 1;
        return 0;
    }
    int result = 0;
    char c = *p->p;
    if (c == '(')
    {
        p->p++;
        result = cr_expression(p, 0);
        cr_space(p);
        if (*p->p != ')')
            p->failed = 1;
        else
            p->p++;
    }
    else if (c == '-' || c == '!' || c == '~')
    {
        p->p++;
        int child = cr_atom(p);
        result = cr_node_add(p, c == '-' ? CR_NEG : CR_NOT, child, 0, 0);
    }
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
            p->failed = 1;
        result = cr_node_add(p, CR_CONST, 0, 0, value);
    }
    else if (c == '.')
    {
        p->p++;
        double value = p->missing;
        if (*p->p >= 'a' && *p->p <= 'z')
            value += (double)(*p->p++ - 'a' + 1) * 0x1p+1011;
        result = cr_node_add(p, CR_CONST, 0, 0, value);
    }
    else if (isalpha((unsigned char)c) || c == '_')
    {
        const char *start = p->p++;
        while (isalnum((unsigned char)*p->p) || *p->p == '_')
            p->p++;
        size_t len = (size_t)(p->p - start);
        cr_space(p);
        if (*p->p == '(')
            result = cr_function(p, start, len);
        else if (len == 2 && start[0] == '_' && (start[1] == 'n' || start[1] == 'N'))
            result = cr_node_add(p, start[1] == 'n' ? CR_ROW : CR_N, 0, 0, 0);
        else
        {
            int v = cr_variable(p->vars, start, len);
            if (v && !SF_var_is_string(v))
                result = cr_node_add(p, CR_VAR, v, 0, 0);
            else if (!v && len <= 32 && cr_variable(p->scalars, start, len))
            {
                char scalar[33];
                double value;
                memcpy(scalar, start, len);
                scalar[len] = 0;
                if (SF_scal_use(scalar, &value))
                    p->failed = 1;
                result = cr_node_add(p, CR_CONST, 0, 0, value);
            }
            else
                p->failed = 1;
        }
    }
    else
        p->failed = 1;
    p->depth--;
    return result;
}

/* Stata's operator.sthlp gives DISTINCT precedence to / and *, - and +,
 * and each comparison. Do not substitute C's usual precedence groups.
 * Low to high: | & == >= <= < > != + - * / unary. */
static int cr_expression(cr_parser *p, int level)
{
    if (level == 12)
        return cr_atom(p);
    int left = cr_expression(p, level + 1);
    while (!p->failed)
    {
        cr_space(p);
        int op = -1, width = 1;
        const char *s = p->p;
        if (level == 0 && s[0] == '|')
            op = CR_OR;
        if (level == 1 && s[0] == '&')
            op = CR_AND;
        if (level == 2 && s[0] == '=' && s[1] == '=')
        {
            op = CR_EQ;
            width = 2;
        }
        if (level == 3 && s[0] == '>' && s[1] == '=')
        {
            op = CR_GE;
            width = 2;
        }
        if (level == 4 && s[0] == '<' && s[1] == '=')
        {
            op = CR_LE;
            width = 2;
        }
        if (level == 5 && s[0] == '<' && s[1] != '=')
            op = CR_LT;
        if (level == 6 && s[0] == '>' && s[1] != '=')
            op = CR_GT;
        if (level == 7 && (s[0] == '!' || s[0] == '~') && s[1] == '=')
        {
            op = CR_NE;
            width = 2;
        }
        if (level == 8 && s[0] == '+')
            op = CR_ADD;
        if (level == 9 && s[0] == '-')
            op = CR_SUB;
        if (level == 10 && s[0] == '*')
            op = CR_MUL;
        if (level == 11 && s[0] == '/')
            op = CR_DIV;
        if (op < 0)
            break;
        p->p += width;
        int right = cr_expression(p, level + 1);
        left = cr_node_add(p, op, left, right, 0);
    }
    return left;
}

/* A node-major tile removes recursive interpretation from the observation loop.
 * Each source column is read once, and arithmetic loops are vectorizable without
 * reassociation or FMA. Only calling-thread parsing touches scalars/macros.
 * slots belongs to one worker; rows contains one-based SPI observation indices. */
static int cr_eval_tile(const cr_parser *p, const int *rows, int count, int nobs,
                        double slots[CR_NODES][CR_TILE])
{
    const double missing = p->missing;
    for (int node = 0; node < p->count; node++)
    {
        const cr_node *n = &p->nodes[node];
        double *out = slots[node];
        const double *a = slots[n->op <= CR_N ? 0 : n->a], *b = slots[n->b], *c = slots[n->c];
#define CR_MAP(expression)                                                                         \
    do                                                                                             \
    {                                                                                              \
        for (int i = 0; i < count; i++)                                                            \
            out[i] = (expression);                                                                 \
    } while (0)
#define CR_ARITH(expression)                                                                       \
    do                                                                                             \
    {                                                                                              \
        for (int i = 0; i < count; i++)                                                            \
        {                                                                                          \
            double value = (a[i] >= missing || b[i] >= missing) ? missing : (expression);          \
            out[i] = isfinite(value) ? value : missing;                                            \
        }                                                                                          \
    } while (0)
        switch (n->op)
        {
        case CR_CONST:
            CR_MAP(n->value);
            break;
        case CR_VAR:
            for (int i = 0; i < count; i++)
            {
                int rc = SF_vdata(n->a, rows[i], &out[i]);
                if (rc)
                    return rc;
            }
            break;
        case CR_ROW:
            CR_MAP(rows[i]);
            break;
        case CR_N:
            CR_MAP(nobs);
            break;
        case CR_NEG:
            CR_MAP(a[i] >= missing ? missing : -a[i]);
            break;
        case CR_NOT:
            CR_MAP(a[i] == 0);
            break;
        case CR_ADD:
            CR_ARITH(a[i] + b[i]);
            break;
        case CR_SUB:
            CR_ARITH(a[i] - b[i]);
            break;
        case CR_MUL:
            CR_ARITH(a[i] * b[i]);
            break;
        case CR_DIV:
            CR_ARITH(b[i] == 0 ? missing : a[i] / b[i]);
            break;
        case CR_EQ:
            CR_MAP(a[i] == b[i]);
            break;
        case CR_NE:
            CR_MAP(a[i] != b[i]);
            break;
        case CR_LT:
            CR_MAP(a[i] < b[i]);
            break;
        case CR_LE:
            CR_MAP(a[i] <= b[i]);
            break;
        case CR_GT:
            CR_MAP(a[i] > b[i]);
            break;
        case CR_GE:
            CR_MAP(a[i] >= b[i]);
            break;
        case CR_AND:
            CR_MAP(a[i] != 0 && b[i] != 0);
            break;
        case CR_OR:
            CR_MAP(a[i] != 0 || b[i] != 0);
            break;
        case CR_ABS:
            CR_MAP(a[i] >= missing ? missing : fabs(a[i]));
            break;
        case CR_SQRT:
            CR_MAP(a[i] < 0 || a[i] >= missing ? missing : sqrt(a[i]));
            break;
        case CR_FLOOR:
            CR_MAP(floor(a[i]));
            break;
        case CR_CEIL:
            CR_MAP(ceil(a[i]));
            break;
        case CR_INT:
            CR_MAP(trunc(a[i]));
            break;
        case CR_SIGN:
            CR_MAP(a[i] >= missing ? missing : (a[i] > 0) - (a[i] < 0));
            break;
        case CR_MISSING:
            CR_MAP(a[i] >= missing);
            break;
        case CR_MIN:
            CR_MAP(a[i] >= missing                  ? (b[i] >= missing ? missing : b[i])
                   : b[i] >= missing || a[i] < b[i] ? a[i]
                                                    : b[i]);
            break;
        case CR_MAX:
            CR_MAP(a[i] >= missing                  ? (b[i] >= missing ? missing : b[i])
                   : b[i] >= missing || a[i] > b[i] ? a[i]
                                                    : b[i]);
            break;
        case CR_INRANGE:
            CR_MAP(a[i] < missing && (b[i] >= missing || b[i] <= a[i]) &&
                   (c[i] >= missing || a[i] <= c[i]));
            break;
        case CR_COND:
            if (n->d >= 0)
            {
                const double *d = slots[n->d];
                CR_MAP(a[i] >= missing ? d[i] : a[i] != 0 ? b[i] : c[i]);
            }
            else
                CR_MAP(a[i] != 0 ? b[i] : c[i]);
            break;
        default:
            return 198;
        }
#undef CR_MAP
#undef CR_ARITH
    }
    return 0;
}

/* Fuse common expressions with their stores. These kernels avoid materializing
 * intermediate tiles and touch the source/target cache line in the same loop.
 * The general evaluator remains the single fallback for all other plans. */
enum
{
    CR_AFFINE = CR_COND + 1,
    CR_AFFINE_LADD,
    CR_AFFINE_LMUL,
    CR_AFFINE_LBOTH,
    CR_LEFT_ADD,
    CR_LEFT_SUB,
    CR_LEFT_MUL,
    CR_LEFT_DIV,
    CR_SELF_DIV
};
typedef struct
{
    int op, source;
    double b, c;
} cr_stream;

static cr_stream cr_stream_plan(const cr_parser *p, int root, int target)
{
    const cr_node *n = &p->nodes[root];
    cr_stream plan = {-1, 0, 0, 0};
    if (n->op == CR_CONST)
        return (cr_stream){CR_CONST, 0, n->value, 0};
    if (n->op == CR_VAR)
        return (cr_stream){CR_VAR, n->a, 0, 0};
    const cr_node *a = &p->nodes[n->a], *b = &p->nodes[n->b];
    if (n->op >= CR_ABS && n->op <= CR_MISSING && a->op == CR_VAR)
        return (cr_stream){n->op, a->a, 0, 0};
    if (n->op >= CR_ADD && n->op <= CR_DIV && a->op == CR_VAR && b->op == CR_CONST)
        return (cr_stream){n->op, a->a, b->value, 0};
    if (n->op >= CR_ADD && n->op <= CR_DIV && a->op == CR_CONST && b->op == CR_VAR)
        return (cr_stream){CR_LEFT_ADD + n->op - CR_ADD, b->a, a->value, 0};
    if ((n->op == CR_MIN || n->op == CR_MAX) && a->op == CR_VAR && b->op == CR_CONST)
        return (cr_stream){n->op, a->a, b->value, 0};
    if (n->op == CR_INRANGE && a->op == CR_VAR && b->op == CR_CONST &&
        p->nodes[n->c].op == CR_CONST)
        return (cr_stream){n->op, a->a, b->value, p->nodes[n->c].value};
    if (n->op == CR_ADD) {
        const int left_add = a->op == CR_CONST;
        const cr_node *mul = left_add ? b : a, *add = left_add ? a : b;
        if (mul->op == CR_MUL && add->op == CR_CONST) {
            const cr_node *ma = &p->nodes[mul->a], *mb = &p->nodes[mul->b];
            const int left_mul = ma->op == CR_CONST;
            const cr_node *var = left_mul ? mb : ma, *factor = left_mul ? ma : mb;
            if (var->op == CR_VAR && factor->op == CR_CONST)
                return (cr_stream){CR_AFFINE + left_add + 2 * left_mul,
                                   var->a, factor->value, add->value};
        }
    }
    if (n->op == CR_ADD && a->op == CR_VAR && a->a == target && b->op == CR_DIV &&
        p->nodes[b->a].op == CR_VAR && p->nodes[b->b].op == CR_CONST)
        return (cr_stream){CR_SELF_DIV, p->nodes[b->a].a, p->nodes[b->b].value, 0};
    return plan;
}

static double cr_stream_add(double a, double b, double missing)
{
    double value = a >= missing || b >= missing ? missing : a + b;
    return isfinite(value) ? value : missing;
}
static double cr_stream_multiply(double a, double b, double missing)
{
    double value = a >= missing || b >= missing ? missing : a * b;
    return isfinite(value) ? value : missing;
}
static double cr_stream_divide(double a, double b, double missing)
{
    double value = a >= missing || b >= missing || b == 0 ? missing : a / b;
    return isfinite(value) ? value : missing;
}

/* Let Stata convert rare underflow/range/noncanonical-missing encodings.
 * Ordinary floats and canonical missings need no readback after their store. */
static CTOOLS_INLINE int cr_store_number(ST_IIIDp read_value, ST_IIID write_value, int target,
                                         int row, int is_float, double old, double value,
                                         double missing, long long *changes, long long *to_missing)
{
    if (value == old)
        return 0;
    int readback = 0;
    if (is_float)
    {
        double magnitude = fabs(value);
        if (magnitude >= 0x1p-126 && magnitude <= 0x1.fffffep+126)
            value = (double)(float)value;
        else if (value != 0)
        {
            uint64_t bits;
            memcpy(&bits, &value, sizeof(bits));
            readback =
                !(bits >= UINT64_C(0x7fe0000000000000) && bits <= UINT64_C(0x7fe01a0000000000) &&
                  !(bits & UINT64_C(0x000000ffffffffff)));
        }
    }
    if (value == old)
        return 0;
    int rc = write_value(target, row, value);
    if (rc)
        return rc;
    if (readback && (rc = read_value(target, row, &value)))
        return rc;
    if (value != old)
    {
        (*changes)++;
        *to_missing += value >= missing;
    }
    return 0;
}

#if defined(SD_SAFEMODE)
#define CR_READ_FN ((_stata_)->safevdata)
#else
#define CR_READ_FN ((_stata_)->vdata)
#endif

static int cr_stream_store(cr_stream plan, int target, int is_float, const int *rows, int count,
                           long long *changes, long long *to_missing)
{
    const double missing = SV_missval;
    const double b = plan.b, c = plan.c;
    const ST_IIIDp read_value = CR_READ_FN;
    const ST_IIID write_value = (_stata_)->safestore;
    int rc;
#define CR_STREAM_TYPED(expression, float_target)                                                  \
    do                                                                                             \
    {                                                                                              \
        for (int i = 0; i < count; i++)                                                            \
        {                                                                                          \
            double a = 0, old;                                                                     \
            if (plan.source && (rc = read_value(plan.source, rows[i], &a)))                        \
                return rc;                                                                         \
            if (plan.source == target)                                                             \
                old = a;                                                                           \
            else if ((rc = read_value(target, rows[i], &old)))                                     \
                return rc;                                                                         \
            double value = (expression);                                                           \
            if ((rc = cr_store_number(read_value, write_value, target, rows[i], float_target, old, \
                                      value, missing, changes, to_missing)))                       \
                return rc;                                                                         \
        }                                                                                          \
    } while (0)
#define CR_STREAM(expression)                                                                      \
    do                                                                                             \
    {                                                                                              \
        if (is_float)                                                                              \
        {                                                                                          \
            CR_STREAM_TYPED(expression, 1);                                                        \
        }                                                                                          \
        else                                                                                       \
        {                                                                                          \
            CR_STREAM_TYPED(expression, 0);                                                        \
        }                                                                                          \
    } while (0)
    switch (plan.op)
    {
    case CR_CONST:
        CR_STREAM(b);
        break;
    case CR_VAR:
        CR_STREAM(a);
        break;
    case CR_ADD:
        CR_STREAM(cr_stream_add(a, b, missing));
        break;
    case CR_SUB:
        CR_STREAM(a >= missing || b >= missing ? missing : isfinite(a - b) ? a - b : missing);
        break;
    case CR_MUL:
        CR_STREAM(cr_stream_multiply(a, b, missing));
        break;
    case CR_DIV:
        CR_STREAM(cr_stream_divide(a, b, missing));
        break;
    case CR_ABS:
        CR_STREAM(a >= missing ? missing : fabs(a));
        break;
    case CR_SQRT:
        CR_STREAM(a < 0 || a >= missing ? missing : sqrt(a));
        break;
    case CR_FLOOR:
        CR_STREAM(floor(a));
        break;
    case CR_CEIL:
        CR_STREAM(ceil(a));
        break;
    case CR_INT:
        CR_STREAM(trunc(a));
        break;
    case CR_SIGN:
        CR_STREAM(a >= missing ? missing : (a > 0) - (a < 0));
        break;
    case CR_MISSING:
        CR_STREAM(a >= missing);
        break;
    case CR_MIN:
        CR_STREAM(a >= missing ? (b >= missing ? missing : b) : b >= missing || a < b ? a : b);
        break;
    case CR_MAX:
        CR_STREAM(a >= missing ? (b >= missing ? missing : b) : b >= missing || a > b ? a : b);
        break;
    case CR_INRANGE:
        CR_STREAM(a < missing && (b >= missing || b <= a) && (c >= missing || a <= c));
        break;
    /* Keep both operations and missing propagation exactly as the AST orders
     * them. No multiply-add contraction or algebraic rewriting is permitted. */
    case CR_AFFINE:
        CR_STREAM(cr_stream_add(cr_stream_multiply(a, b, missing), c, missing));
        break;
    case CR_AFFINE_LADD:
        CR_STREAM(cr_stream_add(c, cr_stream_multiply(a, b, missing), missing));
        break;
    case CR_AFFINE_LMUL:
        CR_STREAM(cr_stream_add(cr_stream_multiply(b, a, missing), c, missing));
        break;
    case CR_AFFINE_LBOTH:
        CR_STREAM(cr_stream_add(c, cr_stream_multiply(b, a, missing), missing));
        break;
    case CR_LEFT_ADD:
        CR_STREAM(cr_stream_add(b, a, missing));
        break;
    case CR_LEFT_SUB:
        CR_STREAM(b >= missing || a >= missing ? missing : isfinite(b - a) ? b - a : missing);
        break;
    case CR_LEFT_MUL:
        CR_STREAM(cr_stream_multiply(b, a, missing));
        break;
    case CR_LEFT_DIV:
        CR_STREAM(cr_stream_divide(b, a, missing));
        break;
    case CR_SELF_DIV:
        CR_STREAM(cr_stream_add(old, cr_stream_divide(a, b, missing), missing));
        break;
    default:
        return 198;
    }
#undef CR_STREAM
#undef CR_STREAM_TYPED
    return 0;
}

ST_retcode creplace_main(const char *args)
{
    (void)args;
    char expr[CR_TEXT], condition[CR_TEXT], vars[CR_TEXT], scalars[CR_TEXT], type[32],
        target_text[32];
    if (SF_macro_use("___cr_expr", expr, sizeof(expr) - 1) ||
        SF_macro_use("___cr_if", condition, sizeof(condition) - 1) ||
        SF_macro_use("___cr_vars", vars, sizeof(vars) - 1) ||
        SF_macro_use("___cr_scalars", scalars, sizeof(scalars) - 1) ||
        SF_macro_use("___cr_type", type, sizeof(type) - 1) ||
        SF_macro_use("___cr_target", target_text, sizeof(target_text) - 1))
        return 0;
    int target = atoi(target_text), first = SF_in1(), last = SF_in2(), nobs = SF_nobs();
    if (target < 1 || target > SF_nvars() || first < 1 || last > nobs)
        return 198;
    cr_parser p = {.p = expr, .vars = vars, .scalars = scalars, .missing = SV_missval};
    cr_parser q = {.p = condition, .vars = vars, .scalars = scalars, .missing = SV_missval};
    int root = 0, filter = -1, string = SF_var_is_string(target);
    char *literal = NULL;
    if (string)
    {
        if (SF_var_is_strl(target) || strncmp(type, "str", 3))
            return 0;
        char *s = expr;
        while (isspace((unsigned char)*s))
            s++;
        if (*s++ != '"')
            return 0;
        literal = s;
        while (*s && *s != '"')
            s++;
        if (!*s)
            return 0;
        *s++ = '\0';
        while (isspace((unsigned char)*s))
            s++;
        if (*s || strlen(literal) > (size_t)atoi(type + 3))
            return 0;
    }
    else
    {
        root = cr_expression(&p, 0);
        cr_space(&p);
        if (p.failed || *p.p)
            return 0;
        /* Integer targets accept exact constants known to fit. Stata owns
         * integer promotion and nopromote truncation. */
        if (strcmp(type, "double") && strcmp(type, "float"))
        {
            if (p.nodes[root].op != CR_CONST)
                return 0;
            double v = p.nodes[root].value;
            if (v < SV_missval)
            {
                double limit = !strcmp(type, "byte")  ? 100
                               : !strcmp(type, "int") ? 32740
                                                      : 2147483620.0;
                if (v < -limit || v > limit || floor(v) != v)
                    return 0;
            }
        }
    }
    cr_space(&q);
    if (*q.p)
    {
        filter = cr_expression(&q, 0);
        cr_space(&q);
        if (q.failed || *q.p)
            return 0;
    }
    long long changes = 0, missing = 0;
    int error = 0;
    int workers = ctools_get_openmp_threads();
    /* Same 100k rows/worker floor used by shared transfers. Tune using
     * benchmarks/creplace.do, which includes the wrapper cost. */
    int useful = (last - first + 1) / 100000;
    if (workers > useful)
        workers = useful;
    if (workers < 1)
        workers = 1;
    int old_node = -1;
    for (int i = 0; i < p.count; i++)
        if (p.nodes[i].op == CR_VAR && p.nodes[i].a == target)
            old_node = i;
    cr_stream stream = string ? (cr_stream){-1, 0, 0, 0} : cr_stream_plan(&p, root, target);
    int is_float = !strcmp(type, "float");
    int stream_float = is_float;
    if (is_float && stream.op == CR_CONST &&
        (stream.b == 0 || (fabs(stream.b) >= 0x1p-126 && fabs(stream.b) <= 0x1.fffffep+126)))
    {
        /* Bind ordinary float constants once, retaining the double store loop.
         * Unusual encodings still use the host-conversion/readback path. */
        stream.b = (double)(float)stream.b;
        stream_float = 0;
    }
    long long tiles = ((long long)last - first + CR_TILE) / CR_TILE;
#pragma omp parallel num_threads(workers) reduction(+ : changes, missing) reduction(max : error)
    {
        double slots[CR_NODES][CR_TILE];
        int rows[CR_TILE];
#pragma omp for schedule(static)
        for (long long tile = 0; tile < tiles; tile++)
        {
            int start = first + (int)(tile * CR_TILE);
            int count = last - start + 1;
            if (count > CR_TILE)
                count = CR_TILE;
            for (int i = 0; i < count; i++)
                rows[i] = start + i;
            int rc = 0;
            if (filter >= 0)
            {
                rc = cr_eval_tile(&q, rows, count, nobs, slots);
                if (rc)
                {
                    if (rc > error)
                        error = rc;
                    continue;
                }
                int keep = 0;
                for (int i = 0; i < count; i++)
                    if (slots[filter][i] != 0)
                        rows[keep++] = rows[i];
                count = keep;
            }
            if (!count)
                continue;
            if (string)
            {
                for (int i = 0; i < count; i++)
                {
                    char old[2046];
                    rc = SF_sdata(target, rows[i], old);
                    if (rc)
                    {
                        if (rc > error)
                            error = rc;
                        continue;
                    }
                    if (strcmp(old, literal))
                    {
                        rc = SF_sstore(target, rows[i], literal);
                        if (rc)
                        {
                            if (rc > error)
                                error = rc;
                            continue;
                        }
                        changes++;
                    }
                }
            }
            else if (stream.op >= 0)
            {
                rc = cr_stream_store(stream, target, stream_float, rows, count, &changes, &missing);
                if (rc > error)
                    error = rc;
            }
            else
            {
                rc = cr_eval_tile(&p, rows, count, nobs, slots);
                if (rc)
                {
                    if (rc > error)
                        error = rc;
                    continue;
                }
                for (int i = 0; i < count; i++)
                {
                    double old;
                    if (old_node >= 0)
                        old = slots[old_node][i];
                    else
                    {
                        rc = SF_vdata(target, rows[i], &old);
                        if (rc)
                        {
                            if (rc > error)
                                error = rc;
                            continue;
                        }
                    }
                    double value = slots[root][i];
                    rc = cr_store_number(CR_READ_FN, (_stata_)->safestore, target, rows[i],
                                         is_float, old, value, SV_missval, &changes, &missing);
                    if (rc > error)
                        error = rc;
                }
            }
        }
    }

    if (error)
        return error; /* Never retry native after any write. */
    char text[32];
    snprintf(text, sizeof(text), "%lld", changes);
    int rc;
    if ((rc = SF_macro_save("___cr_changes", text)))
        return rc;
    snprintf(text, sizeof(text), "%lld", missing);
    if ((rc = SF_macro_save("___cr_missing", text)))
        return rc;
    return SF_macro_save("___cr_done", "1");
}
