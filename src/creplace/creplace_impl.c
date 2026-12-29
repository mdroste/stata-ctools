/* Exploratory streaming replace. All indices are one-based SPI indices.
 * Recognize a deliberately closed grammar before writing. Native replace
 * owns everything else: unsupported functions, subscripts, time series,
 * promotion, strL, string expressions and version-specific syntax.
 * No data-sized allocations; each worker owns disjoint observations. */
#include "creplace_impl.h"
#include "ctools_config.h"
#include "ctools_expr.h"
#include "ctools_transport_internal.h"
#include "ctools_version.h"
#include "cgenerate/cgenerate_impl.h"
#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define CR_NODES 128
#define CR_TEXT 8192
#define CR_TILE CE_TILE

/* The parser and tile evaluator are shared with cgenerate (ctools_expr.h);
 * creplace accepts the original replace grammar only. */
typedef ce_parser cr_parser;

static int cr_thread(void)
{
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

/* Fuse common expressions with their stores. These kernels avoid materializing
 * intermediate tiles and touch the source/target cache line in the same loop.
 * The general evaluator remains the single fallback for all other plans. */
enum
{
    CR_AFFINE = CE_OP_COUNT,
    CR_AFFINE_LADD,
    CR_AFFINE_LMUL,
    CR_AFFINE_LBOTH,
    CR_LEFT_ADD,
    CR_LEFT_SUB,
    CR_LEFT_MUL,
    CR_LEFT_DIV,
    CR_SELF_DIV,
    CR_PAIR_ADD,
    CR_PAIR_SUB,
    CR_PAIR_MUL,
    CR_PAIR_DIV,
    CR_PAIR_AFFINE
};

static cr_stream cr_stream_plan(const cr_parser *p, int root, int target)
{
    const ce_node *n = &p->nodes[root];
    cr_stream plan = {-1, 0, 0, 0, 0};
    if (n->op == CE_CONST)
        return (cr_stream){CE_CONST, 0, n->value, 0, 0};
    if (n->op == CE_VAR)
        return (cr_stream){CE_VAR, n->a, 0, 0, 0};
    const ce_node *a = &p->nodes[n->a], *b = &p->nodes[n->b];
    if (n->op >= CE_ABS && n->op <= CE_MISSING && a->op == CE_VAR)
        return (cr_stream){n->op, a->a, 0, 0, 0};
    if (n->op >= CE_ADD && n->op <= CE_DIV && a->op == CE_VAR && b->op == CE_VAR)
        return (cr_stream){CR_PAIR_ADD + n->op - CE_ADD, a->a, 0, 0, b->a};
    if (n->op == CE_ADD && a->op == CE_MUL && b->op == CE_VAR &&
        p->nodes[a->a].op == CE_VAR && p->nodes[a->b].op == CE_CONST)
        return (cr_stream){CR_PAIR_AFFINE, p->nodes[a->a].a, p->nodes[a->b].value, 0, b->a};
    if (n->op >= CE_ADD && n->op <= CE_DIV && a->op == CE_VAR && b->op == CE_CONST)
        return (cr_stream){n->op, a->a, b->value, 0, 0};
    if (n->op >= CE_ADD && n->op <= CE_DIV && a->op == CE_CONST && b->op == CE_VAR)
        return (cr_stream){CR_LEFT_ADD + n->op - CE_ADD, b->a, a->value, 0, 0};
    if ((n->op == CE_MIN || n->op == CE_MAX) && a->op == CE_VAR && b->op == CE_CONST)
        return (cr_stream){n->op, a->a, b->value, 0, 0};
    if (n->op == CE_INRANGE && a->op == CE_VAR && b->op == CE_CONST &&
        p->nodes[n->c].op == CE_CONST)
        return (cr_stream){n->op, a->a, b->value, p->nodes[n->c].value, 0};
    if (n->op == CE_ADD) {
        const int left_add = a->op == CE_CONST;
        const ce_node *mul = left_add ? b : a, *add = left_add ? a : b;
        if (mul->op == CE_MUL && add->op == CE_CONST) {
            const ce_node *ma = &p->nodes[mul->a], *mb = &p->nodes[mul->b];
            const int left_mul = ma->op == CE_CONST;
            const ce_node *var = left_mul ? mb : ma, *factor = left_mul ? ma : mb;
            if (var->op == CE_VAR && factor->op == CE_CONST)
                return (cr_stream){CR_AFFINE + left_add + 2 * left_mul,
                                   var->a, factor->value, add->value, 0};
        }
    }
    if (n->op == CE_ADD && a->op == CE_VAR && a->a == target && b->op == CE_DIV &&
        p->nodes[b->a].op == CE_VAR && p->nodes[b->b].op == CE_CONST)
        return (cr_stream){CR_SELF_DIV, p->nodes[b->a].a, p->nodes[b->b].value, 0, 0};
    return plan;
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

/* Specialize for a new variable, an existing one and a selection. With
 * no row list, the rows are consecutive. Only replace needs the previous
 * value. Accumulate counts locally, including on a partial write. */
static CTOOLS_INLINE int cr_stream_rows(cr_stream plan, int target, int is_float, int create,
                                        const int *rows, int first, int count,
                                        const double *sources, const double *olds,
                                        long long *changes, long long *to_missing)
{
    const double missing = SV_missval;
    const double b = plan.b, c = plan.c;
    /* For |a|, |b| and |c| below 2^511, both a*b and a*b+c are finite
     * and strictly smaller in magnitude than Stata's 2^1023 missing.
     * Check the constants once. A zero bound forces full scalar checks. */
    const double limit = fabs(b) < 0x1p511 && fabs(c) < 0x1p511 ? 0x1p511 : 0;
    /* Consecutive ranges are bounded by the caller and the plan has
     * validated the columns. Keep checked stores for varlist mapping. */
    const ST_IIIDp read_value = rows ? CR_READ_FN : IO_VDATA_FN;
    const ST_IIID write_value = (_stata_)->safestore;
    long long changed = 0, misses = 0;
    int rc = 0;
#define CR_STREAM_TYPED(expression, float_target)                                                  \
    do                                                                                             \
    {                                                                                              \
        for (int i = 0; i < count; i++)                                                            \
        {                                                                                          \
            const int row = rows ? rows[i] : first + i;                                            \
            double a = 0, old;                                                                     \
            if (sources)                                                                           \
                a = sources[i];                                                                    \
            else if (plan.op != CE_CONST && (rc = read_value(plan.source, row, &a)))               \
                goto finish;                                                                       \
            if (create)                                                                            \
                old = 0;                                                                           \
            else if (plan.source == target)                                                        \
                old = a;                                                                           \
            else if (olds)                                                                         \
                old = olds[i];                                                                     \
            else if ((rc = read_value(target, row, &old)))                                         \
                goto finish;                                                                       \
            double rhs = 0;                                                                        \
            if (plan.op >= CR_PAIR_ADD)                                                            \
            {                                                                                      \
                if (plan.second == plan.source)                                                    \
                    rhs = a;                                                                       \
                else if (!create && plan.second == target)                                         \
                    rhs = old;                                                                     \
                else if ((rc = read_value(plan.second, row, &rhs)))                                \
                    goto finish;                                                                   \
            }                                                                                      \
            double value = (expression);                                                           \
            if (create)                                                                            \
            {                                                                                      \
                misses += value >= missing;                                                        \
                rc = write_value(target, row, value);                                              \
            }                                                                                      \
            else                                                                                   \
                rc = cr_store_number(read_value, write_value, target, row, float_target, old,      \
                                     value, missing, &changed, &misses);                           \
            if (rc)                                                                                \
                goto finish;                                                                       \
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
    case CE_CONST:
        CR_STREAM(b);
        break;
    case CE_VAR:
        CR_STREAM(a);
        break;
    case CE_ADD:
        CR_STREAM(ce_add(a, b, missing));
        break;
    case CE_SUB:
        CR_STREAM(ce_sub(a, b, missing));
        break;
    case CE_MUL:
        CR_STREAM(ce_mul(a, b, missing));
        break;
    case CE_DIV:
        CR_STREAM(ce_div(a, b, missing));
        break;
    case CE_ABS:
        CR_STREAM(ce_abs(a, missing));
        break;
    case CE_SQRT:
        CR_STREAM(ce_sqrt(a, missing));
        break;
    case CE_FLOOR:
        CR_STREAM(floor(a));
        break;
    case CE_CEIL:
        CR_STREAM(ceil(a));
        break;
    case CE_INT:
        CR_STREAM(ce_int(a));
        break;
    case CE_SIGN:
        CR_STREAM(ce_sign(a, missing));
        break;
    case CE_MISSING:
        CR_STREAM(a >= missing);
        break;
    case CE_MIN:
        CR_STREAM(ce_min(a, b, missing));
        break;
    case CE_MAX:
        CR_STREAM(ce_max(a, b, missing));
        break;
    case CE_INRANGE:
        CR_STREAM(ce_inrange(a, b, c, missing));
        break;
    /* Keep both operations and missing propagation exactly as the AST orders
     * them. No multiply-add contraction or algebraic rewriting is permitted. */
    case CR_AFFINE:
        CR_STREAM(fabs(a) < limit ? a * b + c : ce_add(ce_mul(a, b, missing), c, missing));
        break;
    case CR_AFFINE_LADD:
        CR_STREAM(fabs(a) < limit ? c + a * b : ce_add(c, ce_mul(a, b, missing), missing));
        break;
    case CR_AFFINE_LMUL:
        CR_STREAM(fabs(a) < limit ? b * a + c : ce_add(ce_mul(b, a, missing), c, missing));
        break;
    case CR_AFFINE_LBOTH:
        CR_STREAM(fabs(a) < limit ? c + b * a : ce_add(c, ce_mul(b, a, missing), missing));
        break;
    case CR_LEFT_ADD:
        CR_STREAM(ce_add(b, a, missing));
        break;
    case CR_LEFT_SUB:
        CR_STREAM(ce_sub(b, a, missing));
        break;
    case CR_LEFT_MUL:
        CR_STREAM(ce_mul(b, a, missing));
        break;
    case CR_LEFT_DIV:
        CR_STREAM(ce_div(b, a, missing));
        break;
    case CR_PAIR_ADD:
        CR_STREAM(ce_add(a, rhs, missing));
        break;
    case CR_PAIR_SUB:
        CR_STREAM(ce_sub(a, rhs, missing));
        break;
    case CR_PAIR_MUL:
        CR_STREAM(ce_mul(a, rhs, missing));
        break;
    case CR_PAIR_DIV:
        CR_STREAM(ce_div(a, rhs, missing));
        break;
    case CR_PAIR_AFFINE:
        CR_STREAM(fabs(a) < limit && fabs(rhs) < 0x1p511
                      ? a * b + rhs
                      : ce_add(ce_mul(a, b, missing), rhs, missing));
        break;
    case CR_SELF_DIV:
        CR_STREAM(ce_add(old, ce_div(a, b, missing), missing));
        break;
    default:
        return 198;
    }
#undef CR_STREAM
#undef CR_STREAM_TYPED
finish:
    if (!create)
        *changes += changed;
    *to_missing += misses;
    return rc;
}

int cgenerate_stream(cr_stream plan, int first, int last, long long *misses)
{
    return cr_stream_rows(plan, 1, 0, 1, NULL, first, last - first + 1, NULL, NULL, NULL, misses);
}

int creplace_stream_store(cr_stream plan, int target, int is_float, const int *rows, int count,
                          const double *sources, const double *olds, long long *changes,
                          long long *to_missing)
{
    if (!rows && count > 0)
        return 198;
    return cr_stream_rows(plan, target, is_float, 0, rows, 0, count, sources, olds, changes,
                          to_missing);
}

cr_stream creplace_stream_plan(const ce_parser *p, int root, int target)
{
    const ce_node *n = &p->nodes[root];
    /* (cr_stream_plan looks at the operands of every operation it knows) */
    if (n->op > CE_INRANGE)
        return (cr_stream){-1, 0, 0, 0, 0};
    cr_stream stream = cr_stream_plan(p, root, target);
    if (stream.op >= 0)
    {
        int nvars = SF_nvars();
        if (nvars < 1 || target > nvars || stream.source > nvars || stream.second > nvars)
            stream.op = -1;
    }
    return stream;
}

int creplace_stream(cr_stream plan, int target, int is_float, int first, int last,
                    long long *changes, long long *to_missing)
{
    if (is_float && plan.op == CE_CONST &&
        (plan.b == 0 || (fabs(plan.b) >= 0x1p-126 && fabs(plan.b) <= 0x1.fffffep+126)))
    {
        plan.b = (double)(float)plan.b;
        is_float = 0;
    }
    /* For a constant already representable in the destination, the only
     * per-row decision is whether to store. A successful write always
     * counts, and the missing count follows from a single comparison. */
    if (plan.op == CE_CONST && !is_float)
    {
        const ST_IIIDp read_value = IO_VDATA_FN;
        const ST_IIID write_value = (_stata_)->safestore;
        const double value = plan.b;
        int changed = 0, rc = 0;
        for (int i = 0; i < last - first + 1; i++)
        {
            double old;
            if ((rc = read_value(target, first + i, &old)))
                break;
            if (old == value)
                continue;
            if ((rc = write_value(target, first + i, value)))
                break;
            changed++;
        }
        *changes += changed;
        if (value >= SV_missval)
            *to_missing += changed;
        return rc;
    }
    return cr_stream_rows(plan, target, is_float, 0, NULL, first, last - first + 1, NULL, NULL,
                          changes, to_missing);
}

/* ---- scan: one pass over the statement ----------------------------------
 * Splits local 0 (target = exp [if] [in] [, nopromote]) and lists what Stata
 * must resolve: the names that are not functions, and the literals only
 * Stata may convert. Anything unusual leaves __cr_ok empty, and the ado
 * runs replace. */
#define CR_SCAN 16384
typedef struct
{
    const char *p;
    char names[CR_SCAN], literals[CR_SCAN];
    int function, subscript, quote, count;
} cr_scan;

static void cr_scan_init(cr_scan *s, const char *text)
{
    s->p = text;
    /* cr_append needs two empty strings, not two zero-filled 16 KiB buffers. */
    s->names[0] = s->literals[0] = '\0';
    s->function = s->subscript = s->quote = s->count = 0;
}

static int cr_listed(const char *list, const char *name, size_t len)
{
    for (const char *s = list; *s;)
    {
        const char *e = strchr(s, ' ');
        size_t n = e ? (size_t)(e - s) : strlen(s);
        if (n == len && !memcmp(s, name, n))
            return 1;
        s += n + (e != NULL);
    }
    return 0;
}

static int cr_append(char *list, const char *name, size_t len)
{
    size_t used = strlen(list);
    if (cr_listed(list, name, len))
        return 0;
    if (used + len + 2 > CR_SCAN)
        return 1;
    if (used)
        list[used++] = ' ';
    memcpy(list + used, name, len);
    list[used + len] = 0;
    return 0;
}

static size_t cr_ident(const char *p)
{
    size_t n = 0;
    if (!isalpha((unsigned char)*p) && *p != '_')
        return 0;
    while (isalnum((unsigned char)p[n]) || p[n] == '_')
        n++;
    return n;
}

static int cr_is(const char *p, size_t n, const char *want)
{
    return strlen(want) == n && !memcmp(p, want, n);
}

/* r(...), e(...), c(...), scalar(...): constants of the statement, which
 * Stata evaluates into a scalar; not e(sample), which differs by row. Returns
 * the length with the parentheses. */
static size_t cr_constant_call(const char *p, size_t n)
{
    if (!cr_is(p, n, "r") && !cr_is(p, n, "e") && !cr_is(p, n, "c") && !cr_is(p, n, "scalar"))
        return 0;
    const char *q = p + n;
    if (*q != '(')
        return 0;
    size_t m = cr_ident(q + 1);
    if (*p == 'e' && cr_is(q + 1, m, "sample"))
        return 0;
    return m && q[1 + m] == ')' ? n + m + 2 : 0;
}

/* Tokens up to if, in, a comma (outside parentheses) or the end; returns
 * what ended them ('i', 'n', ',', 0) or -1. *stop is where they end. */
static int cr_tokens(cr_scan *s, const char **stop)
{
    int depth = 0;
    for (;;)
    {
        const char *p = s->p;
        unsigned char c = (unsigned char)*p;
        *stop = p;
        if (!c)
            return depth ? -1 : 0;
        if (c == ' ' || c == '\t')
            s->p++;
        else if (c == '"')
        {
            const char *e = strchr(p + 1, '"');
            if (!e || e[1] == '\'')
                return -1;
            s->quote = 1;
            s->count++;
            s->p = e + 1;
        }
        else if (isalpha(c) || c == '_')
        {
            size_t n = cr_ident(p), k;
            const char *q = p + n;
            if (!depth && (cr_is(p, n, "if") || cr_is(p, n, "in")))
            {
                s->p = q;
                return p[1] == 'f' ? 'i' : 'n';
            }
            s->count++;
            if ((k = cr_constant_call(p, n)))
            {
                if (cr_append(s->literals, p, k))
                    return -1;
                s->p = p + k;
                continue;
            }
            while (*q == ' ')
                q++;
            if (*q == '(')
            {
                if (!ce_known_function(p, n))
                    return -1;
                s->function = 1;
            }
            else if (*q == '.' || *q == ':' || *q == '#')
                return -1;
            else if (!cr_is(p, n, "_n") && !cr_is(p, n, "_N") && !cr_is(p, n, "_pi") &&
                     cr_append(s->names, p, n))
                return -1;
            s->p = p + n;
        }
        else if (isdigit(c) || (c == '.' && isdigit((unsigned char)p[1])))
        {
            /* as ce_number() delimits it */
            const char *q = p;
            int inexact = 0;
            while (isdigit((unsigned char)*q))
                q++;
            if (*q == '.')
                for (inexact = 1, q++; isdigit((unsigned char)*q);)
                    q++;
            if ((*q == 'e' || *q == 'E') &&
                (isdigit((unsigned char)q[1]) ||
                 ((q[1] == '+' || q[1] == '-') && isdigit((unsigned char)q[2]))))
                for (inexact = 1, q += 2; isdigit((unsigned char)*q);)
                    q++;
            if (isalnum((unsigned char)*q) || *q == '_' || *q == '.')
                return -1;
            if ((inexact || q - p >= 16) && cr_append(s->literals, p, (size_t)(q - p)))
                return -1;
            s->count++;
            s->p = q;
        }
        else if (c == '.')
        {
            s->p += p[1] >= 'a' && p[1] <= 'z' ? 2 : 1;
            if (isalnum((unsigned char)*s->p) || *s->p == '_')
                return -1;
            s->count++;
        }
        else if (c == ',' && !depth)
        {
            s->p++;
            return ',';
        }
        else if (strchr("([", c))
        {
            s->subscript |= c == '[';
            depth++;
            s->p++;
        }
        else if (strchr(")]", c))
        {
            if (--depth < 0)
                return -1;
            s->p++;
        }
        else if (strchr("+-*/^<>=!~&|,", c))
            s->p++;
        else
            return -1; /* macro characters, other languages' letters, operators of factor
                          and time-series variables */
    }
}

static int cr_bound(const char **at, int nobs, double *out)
{
    const char *p = *at;
    double v = 0;
    while (*p == ' ')
        p++;
    if (*p == 'f' || *p == 'l')
        v = *p++ == 'f' ? 1 : nobs;
    else
    {
        int minus = *p == '-';
        p += minus;
        if (!isdigit((unsigned char)*p))
            return 1;
        while (isdigit((unsigned char)*p))
            v = v * 10 + (*p++ - '0');
        if (minus)
            v = nobs - v + 1;
    }
    while (*p == ' ')
        p++;
    *at = p;
    *out = v;
    return 0;
}

static int cr_save_text(char *name, const char *text, const char *end)
{
    char buffer[CR_SCAN];
    while (text < end && *text == ' ')
        text++;
    while (end > text && end[-1] == ' ')
        end--;
    memcpy(buffer, text, (size_t)(end - text));
    buffer[end - text] = 0;
    return SF_macro_save(name, buffer);
}

static ST_retcode cr_scan_statement(void)
{
    char text[CR_SCAN], target[33], number[64];
    cr_scan s;
    int rc = SF_macro_save("_ctools_plugin_protocol", CTOOLS_PROTOCOL), nobs = SF_nobs();
    if (rc || SF_macro_use("_0", text, sizeof(text) - 1) || strlen(text) > 8000)
        return rc;
    cr_scan_init(&s, text);
    while (*s.p == ' ')
        s.p++;
    size_t n = cr_ident(s.p);
    if (!n || n > 32)
        return 0;
    memcpy(target, s.p, n);
    target[n] = 0;
    s.p += n;
    while (*s.p == ' ')
        s.p++;
    if (*s.p != '=' || s.p[1] == '=')
        return 0;
    const char *expr = ++s.p, *expr_end, *cond = s.p, *cond_end = s.p;
    double first = 1, last = nobs;
    int next = cr_tokens(&s, &expr_end), has_if = 0;
    if (next < 0 || !s.count)
        return 0;
    if (next == 'i')
    {
        has_if = 1;
        cond = s.p;
        s.count = 0;
        next = cr_tokens(&s, &cond_end);
        if (next < 0 || next == 'i' || !s.count)
            return 0;
    }
    if (next == 'n')
    {
        const char *p = s.p;
        if (cr_bound(&p, nobs, &first))
            return 0;
        last = first;
        if (*p == '/')
        {
            p++;
            if (cr_bound(&p, nobs, &last))
                return 0;
        }
        if (*p == ',')
            next = ',', s.p = p + 1;
        else if (*p)
            return 0;
        else
            next = 0;
        if (first < 1 || last < first || last > nobs)
            return 0;
        /* Below the smallest creplace crossover the ado will use replace
         * for every storage type. Skip formatting bounds and exporting the
         * plan unless the validation hook overrides that crossover. */
        if (last - first + 1 < 10000)
        {
            char minimum[32] = {0};
            if (!SF_macro_use("CTOOLS_creplace_min", minimum, sizeof(minimum) - 1) && !*minimum)
                return 0;
        }
        if ((rc = SF_macro_save("___cr_noby", "1"))) /* an error with by: */
            return rc;
    }
    if (next == ',')
    {
        const char *p = s.p;
        while (*p == ' ')
            p++;
        size_t m = cr_ident(p);
        if (m < 3 || m > 9 || memcmp(p, "nopromote", m))
            return 0;
        /* (with by, replace words its message differently) */
        if ((rc = SF_macro_save("___cr_noby", "1")))
            return rc;
        for (p += m; *p; p++)
            if (*p != ' ')
                return 0;
    }
    if ((rc = cr_save_text("___cg_expr", expr, expr_end)) ||
        (rc = cr_save_text("___cg_if", cond, cond_end)) ||
        (rc = SF_macro_save("___cr_target", target)) ||
        (rc = SF_macro_save("___cr_names", s.names)) ||
        (rc = SF_macro_save("___cg_literals", s.literals)))
        return rc;
    snprintf(number, sizeof(number), "%.0f", first);
    if ((rc = SF_macro_save("___cg_in1", number)))
        return rc;
    snprintf(number, sizeof(number), "%.0f", last);
    if ((rc = SF_macro_save("___cg_in2", number)))
        return rc;
    snprintf(number, sizeof(number), "%.0f", last - first + 1);
    if ((rc = SF_macro_save("___cr_rows", number)) ||
        (rc = SF_macro_save("___cr_class", s.quote       ? "string"
                                           : s.subscript ? "subscript"
                                           : s.function  ? "function"
                                           : has_if      ? "if"
                                                         : "plain")))
        return rc;
    return SF_macro_save("___cr_ok", "1");
}

ST_retcode creplace_scan_condition(void)
{
    char text[CR_SCAN], number[32];
    cr_scan s;
    int rc = 0;
    if (SF_macro_use("_0", text, sizeof(text) - 1) || strlen(text) > 8000)
        return 0;
    cr_scan_init(&s, text);
    while (*s.p == ' ')
        s.p++;
    if (cr_ident(s.p) != 2 || memcmp(s.p, "if", 2))
        return 0;
    s.p += 2;
    const char *cond = s.p, *end;
    double first = 1, last = SF_nobs();
    const int next = cr_tokens(&s, &end);
    if (!s.count || (next && next != 'n'))
        return 0;
    if (next == 'n')
    {
        const char *p = s.p;
        if (cr_bound(&p, SF_nobs(), &first))
            return 0;
        last = first;
        if (*p == '/')
        {
            p++;
            if (cr_bound(&p, SF_nobs(), &last))
                return 0;
        }
        if (*p || first < 1 || last < first || last > SF_nobs())
            return 0;
    }
    snprintf(number, sizeof(number), "%.0f", first);
    if ((rc = cr_save_text("__ctm_if", cond, end)) || (rc = SF_macro_save("__ctm_vars", s.names)) ||
        (rc = SF_macro_save("__ctm_literals", s.literals)) ||
        (rc = SF_macro_save("__ctm_in1", number)))
        return rc;
    snprintf(number, sizeof(number), "%.0f", last);
    if ((rc = SF_macro_save("__ctm_in2", number)))
        return rc;
    return SF_macro_save("__ctm_ok", "1");
}

ST_retcode creplace_main(const char *args)
{
    if (args && !strncmp(args, "scan", 4))
        return cr_scan_statement();
    if (args && !strncmp(args, "run ", 4))
    {
        char type[32] = {0};
        sscanf(args + 4, "%31s", type);
        return cgenerate_replace(type);
    }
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
    cr_parser p, q;
    ce_node pnodes[CR_NODES], qnodes[CR_NODES];
    ce_parser_init(&p, pnodes, CR_NODES, CE_GRAMMAR_REPLACE, vars, scalars, NULL);
    ce_parser_init(&q, qnodes, CR_NODES, CE_GRAMMAR_REPLACE, vars, scalars, NULL);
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
        root = ce_parse(&p, expr);
        if (root < 0)
            return 0;
        /* Integer targets accept exact constants known to fit. Stata owns
         * integer promotion and nopromote truncation. */
        if (strcmp(type, "double") && strcmp(type, "float"))
        {
            if (p.nodes[root].op != CE_CONST)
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
    const char *c = condition;
    while (isspace((unsigned char)*c))
        c++;
    if (*c && (filter = ce_parse(&q, c)) < 0)
        return 0;
    long long changes = 0, missing = 0;
    int error = 0;
    int workers = ctools_get_openmp_threads();
    /* A worker needs 8,192 rows to earn its start, as in cgenerate. */
    int useful = (last - first + 1) / 8192;
    if (workers > useful)
        workers = useful;
    if (workers < 1)
        workers = 1;
    int old_node = -1;
    for (int i = 0; i < p.count; i++)
        if (p.nodes[i].op == CE_VAR && p.nodes[i].a == target)
            old_node = i;
    cr_stream stream = string ? (cr_stream){-1, 0, 0, 0, 0} : cr_stream_plan(&p, root, target);
    int is_float = !strcmp(type, "float");
    int stream_float = is_float;
    if (is_float && stream.op == CE_CONST &&
        (stream.b == 0 || (fabs(stream.b) >= 0x1p-126 && fabs(stream.b) <= 0x1.fffffep+126)))
    {
        /* Bind ordinary float constants once, retaining the double store loop.
         * Unusual encodings still use the host-conversion/readback path. */
        stream.b = (double)(float)stream.b;
        stream_float = 0;
    }
    /* A statement with a condition visits its rows two or three times: 64 at a
     * time keep what it touches in the first-level cache. */
    const int block = filter >= 0 ? CR_TILE / 4 : CR_TILE;
    /* the condition's nodes that read the source and the target */
    int filter_source = -1, filter_old = -1;
    for (int i = 0; filter >= 0 && i < q.count; i++)
        if (q.nodes[i].op == CE_VAR)
        {
            if (stream.op >= 0 && stream.source && q.nodes[i].a == stream.source)
                filter_source = i;
            if (q.nodes[i].a == target)
                filter_old = i;
        }
    long long tiles = ((long long)last - first + block) / block;
    /* One tile of every node per worker, allocated before the first write. */
    ce_scratch scratch[CTOOLS_MAX_THREADS];
    int nodes = p.count > q.count ? p.count : q.count;
    if (workers > CTOOLS_MAX_THREADS)
        workers = CTOOLS_MAX_THREADS;
    for (int w = 0; w < workers; w++)
        if (ce_scratch_init(&scratch[w], nodes, 0))
        {
            while (w-- > 0)
                ce_scratch_free(&scratch[w]);
            return 920;
        }
    const ce_rows context = {NULL, 0, nobs, NULL, NULL, NULL, NULL};
#pragma omp parallel num_threads(workers) reduction(+ : changes, missing) reduction(max : error)
    {
        ce_scratch *slots = &scratch[cr_thread()];
        ce_rows r = context;
        int rows[CR_TILE];
        r.rows = rows;
/* 16 tiles at a time as workers finish: fast cores need not wait for slow */
#pragma omp for schedule(dynamic, 4096 / block)
        for (long long tile = 0; tile < tiles; tile++)
        {
            int start = first + (int)(tile * block);
            int count = last - start + 1;
            if (count > block)
                count = block;
            double source_values[CR_TILE], old_values[CR_TILE];
            const double *sources = NULL, *known = NULL;
            for (int i = 0; i < count; i++)
                rows[i] = start + i;
            int rc = 0;
            if (filter >= 0)
            {
                r.count = count;
                rc = ce_eval_tile(&q, NULL, &r, slots);
                if (rc)
                {
                    if (rc > error)
                        error = rc;
                    continue;
                }
                /* no branch: which rows a condition selects is often unpredictable */
                int keep = 0;
                const double *selected = ce_slot(slots, filter);
                for (int i = 0; i < count; i++)
                {
                    rows[keep] = start + i;
                    keep += selected[i] != 0;
                }
                count = keep;
                if (filter_source >= 0)
                {
                    const double *from = ce_slot(slots, filter_source);
                    for (int i = 0; i < count; i++)
                        source_values[i] = from[rows[i] - start];
                    sources = source_values;
                }
                if (filter_old >= 0)
                {
                    const double *from = ce_slot(slots, filter_old);
                    for (int i = 0; i < count; i++)
                        old_values[i] = from[rows[i] - start];
                    known = old_values;
                }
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
                rc = creplace_stream_store(stream, target, stream_float, rows, count, sources,
                                           known, &changes, &missing);
                if (rc > error)
                    error = rc;
            }
            else
            {
                r.count = count;
                rc = ce_eval_tile(&p, NULL, &r, slots);
                if (rc)
                {
                    if (rc > error)
                        error = rc;
                    continue;
                }
                const double *olds = old_node >= 0 ? ce_slot(slots, old_node) : NULL;
                const double *values = ce_slot(slots, root);
                for (int i = 0; i < count; i++)
                {
                    double old;
                    if (olds)
                        old = olds[i];
                    else if (known)
                        old = known[i];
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
                    double value = values[i];
                    rc = cr_store_number(CR_READ_FN, (_stata_)->safestore, target, rows[i],
                                         is_float, old, value, SV_missval, &changes, &missing);
                    if (rc > error)
                        error = rc;
                }
            }
        }
    }

    for (int w = 0; w < workers; w++)
        ce_scratch_free(&scratch[w]);
    if (error)
    {
        /* Never retry native after any write. Rows may already hold new
         * values, so the ado marks the data changed before it exits. */
        SF_macro_save("___cr_partial", "1");
        return error;
    }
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
