/* ctools-test: own-includes
 * ce_exact_available() (src/ctools_expr.c) where Stata's executable imports
 * none of the C library's math functions: the exact parser refuses them, the
 * fast parser accepts those it has kernels for, and the check made before a
 * fast parse is evaluated in exact mode finds them, only below the nodes
 * asked for. */
#include <assert.h>
#include <stdio.h>
#include <string.h>
#define CE_LIBM_VERIFIED 0
#include "ctools_expr.c"
#include "ctools_stata_math.c"
#include "ctools_fastmath.c"

static ST_boolean no(int v)
{
    (void)v;
    return 0;
}
static ST_plugin api;
ST_plugin *_stata_ = &api;

/* 1 when text parses in the given mode; *available for its root in exact mode */
static int parses(const char *text, int fast, int *available)
{
    static ce_node nodes[CE_MAX_NODES];
    unsigned char need[CE_MAX_NODES] = {0};
    ce_parser p;
    ce_parser_init(&p, nodes, CE_MAX_NODES, CE_GRAMMAR_GENERATE, "x y", "", NULL);
    p.fast = fast;
    int root = ce_parse(&p, text);
    if (root < 0)
        return 0;
    ce_mark_needed(&p, root, need, 0);
    *available = ce_exact_available(&p, need);
    return 1;
}

int main(void)
{
    int ok;
    api.isstr = no;
    api.isstrl = no;
    api.missval = 0x1p+1023;
    static const char *const math[] = {"exp(x)", "ln(x) > 1", "x + sin(y)", "cond(x, 1, atan2(x, y))"};
    for (size_t k = 0; k < sizeof(math) / sizeof(*math); k++)
    {
        assert(!parses(math[k], 0, &ok));
        assert(parses(math[k], 1, &ok) && !ok);
    }
    static const char *const plain[] = {"x + y", "sqrt(abs(x)) > 1", "cond(x, 1, floor(y))"};
    for (size_t k = 0; k < sizeof(plain) / sizeof(*plain); k++)
        for (int fast = 0; fast < 2; fast++)
            assert(parses(plain[k], fast, &ok) && ok);
    puts("ok");
    return 0;
}
