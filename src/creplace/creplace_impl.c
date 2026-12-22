/* Exploratory streaming replace. All indices are one-based SPI indices.
 * Recognize a deliberately closed grammar before writing. Native replace
 * owns everything else: unsupported functions, subscripts, time series,
 * promotion, strL, string expressions and version-specific syntax.
 * No data-sized allocations; each worker owns disjoint observations. */
#include "creplace_impl.h"
#include "ctools_config.h"
#include "ctools_expr.h"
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
    CR_SELF_DIV
};
typedef struct
{
    int op, source;
    double b, c;
} cr_stream;

static cr_stream cr_stream_plan(const cr_parser *p, int root, int target)
{
    const ce_node *n = &p->nodes[root];
    cr_stream plan = {-1, 0, 0, 0};
    if (n->op == CE_CONST)
        return (cr_stream){CE_CONST, 0, n->value, 0};
    if (n->op == CE_VAR)
        return (cr_stream){CE_VAR, n->a, 0, 0};
    const ce_node *a = &p->nodes[n->a], *b = &p->nodes[n->b];
    if (n->op >= CE_ABS && n->op <= CE_MISSING && a->op == CE_VAR)
        return (cr_stream){n->op, a->a, 0, 0};
    if (n->op >= CE_ADD && n->op <= CE_DIV && a->op == CE_VAR && b->op == CE_CONST)
        return (cr_stream){n->op, a->a, b->value, 0};
    if (n->op >= CE_ADD && n->op <= CE_DIV && a->op == CE_CONST && b->op == CE_VAR)
        return (cr_stream){CR_LEFT_ADD + n->op - CE_ADD, b->a, a->value, 0};
    if ((n->op == CE_MIN || n->op == CE_MAX) && a->op == CE_VAR && b->op == CE_CONST)
        return (cr_stream){n->op, a->a, b->value, 0};
    if (n->op == CE_INRANGE && a->op == CE_VAR && b->op == CE_CONST &&
        p->nodes[n->c].op == CE_CONST)
        return (cr_stream){n->op, a->a, b->value, p->nodes[n->c].value};
    if (n->op == CE_ADD) {
        const int left_add = a->op == CE_CONST;
        const ce_node *mul = left_add ? b : a, *add = left_add ? a : b;
        if (mul->op == CE_MUL && add->op == CE_CONST) {
            const ce_node *ma = &p->nodes[mul->a], *mb = &p->nodes[mul->b];
            const int left_mul = ma->op == CE_CONST;
            const ce_node *var = left_mul ? mb : ma, *factor = left_mul ? ma : mb;
            if (var->op == CE_VAR && factor->op == CE_CONST)
                return (cr_stream){CR_AFFINE + left_add + 2 * left_mul,
                                   var->a, factor->value, add->value};
        }
    }
    if (n->op == CE_ADD && a->op == CE_VAR && a->a == target && b->op == CE_DIV &&
        p->nodes[b->a].op == CE_VAR && p->nodes[b->b].op == CE_CONST)
        return (cr_stream){CR_SELF_DIV, p->nodes[b->a].a, p->nodes[b->b].value, 0};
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
        CR_STREAM(ce_add(ce_mul(a, b, missing), c, missing));
        break;
    case CR_AFFINE_LADD:
        CR_STREAM(ce_add(c, ce_mul(a, b, missing), missing));
        break;
    case CR_AFFINE_LMUL:
        CR_STREAM(ce_add(ce_mul(b, a, missing), c, missing));
        break;
    case CR_AFFINE_LBOTH:
        CR_STREAM(ce_add(c, ce_mul(b, a, missing), missing));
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
    case CR_SELF_DIV:
        CR_STREAM(ce_add(old, ce_div(a, b, missing), missing));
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
    /* Same 100k rows/worker floor used by shared transfers. Tune using
     * benchmarks/creplace.do, which includes the wrapper cost. */
    int useful = (last - first + 1) / 100000;
    if (workers > useful)
        workers = useful;
    if (workers < 1)
        workers = 1;
    int old_node = -1;
    for (int i = 0; i < p.count; i++)
        if (p.nodes[i].op == CE_VAR && p.nodes[i].a == target)
            old_node = i;
    cr_stream stream = string ? (cr_stream){-1, 0, 0, 0} : cr_stream_plan(&p, root, target);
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
    long long tiles = ((long long)last - first + CR_TILE) / CR_TILE;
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
                r.count = count;
                rc = ce_eval_tile(&q, NULL, &r, slots);
                if (rc)
                {
                    if (rc > error)
                        error = rc;
                    continue;
                }
                int keep = 0;
                const double *selected = ce_slot(slots, filter);
                for (int i = 0; i < count; i++)
                    if (selected[i] != 0)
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
