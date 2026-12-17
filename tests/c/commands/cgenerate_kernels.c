/* ctools-test: own-includes
 * The expression engine of cgenerate and creplace (src/ctools_expr.c)
 * without Stata: Stata's definitions of each operator and function, pinned
 * to values Stata 19.5 returns (the sign of zero, missing codes, the
 * thresholds of exp() and of integer powers), the parser's precedence and
 * refusals, and the tile evaluator with by-groups, subscripts and strings. */
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ctools_expr.c"

static ST_plugin api;
ST_plugin *_stata_ = &api;
#define M 0x1p+1023
#define MA (M + 0x1p+1011) /* .a */
#define MB (M + 2 * 0x1p+1011)
#define MC (M + 3 * 0x1p+1011)

enum
{
    ROWS = 12
};
static double xs[ROWS] = {-2.5, -0.0, 0.0, 1.5, M, MA, 3, 4, 5, 6, 7, 8};
static const char *ss[ROWS] = {"ab", "  pad  ", "", "Héllo", "x", "abc", "b", "B", "a", "ab", "abd", "z"};

static ST_boolean mock_isstr(int v) { return v == 2; }
static ST_boolean mock_isstrl(int v)
{
    (void)v;
    return 0;
}
static int mock_vdata(int var, int row, double *out)
{
    assert(var == 1 && row >= 1 && row <= ROWS);
    *out = xs[row - 1];
    return 0;
}
static int mock_sdata(int var, int row, char *out)
{
    assert(var == 2 && row >= 1 && row <= ROWS);
    strcpy(out, ss[row - 1]);
    return 0;
}
static int mock_scalar(char *name, double *out)
{
    assert(!strcmp(name, "lit"));
    *out = 0.25;
    return 0;
}

static int same(double a, double b) { return !memcmp(&a, &b, sizeof(a)); }
#define SAME(a, b)                                                                                 \
    do                                                                                             \
    {                                                                                              \
        double _a = (a), _b = (b);                                                                 \
        if (!same(_a, _b))                                                                         \
        {                                                                                          \
            fprintf(stderr, "%s:%d: %s = %a, want %a\n", __FILE__, __LINE__, #a, _a, _b);           \
            abort();                                                                               \
        }                                                                                          \
    } while (0)

static void scalar_semantics(void)
{
    /* sign of zero */
    SAME(ce_abs(-0.0, M), -0.0);
    SAME(ce_sign(-0.0, M), -0.0);
    SAME(ce_sign(-3, M), -1);
    SAME(ce_int(-0.3), 0.0);
    SAME(ce_int(-0.0), -0.0);
    SAME(ce_int(-2.7), -2);
    SAME(ce_min(-0.0, 0.0, M), -0.0);
    SAME(ce_max(-0.0, 0.0, M), -0.0);
    SAME(ce_min(0.0, -0.0, M), 0.0);
    SAME(ce_neg(0.0, M), -0.0);
    SAME(ce_round2(0.5, -1, M), -0.0);
    SAME(ce_round2(-0.5, 1, M), 0.0);
    SAME(ce_mod(-0.0, 3, M), 0.0);
    SAME(ce_pow(-0.0, 3, M), 0.0);
    SAME(ce_sqrt(-0.0, M), -0.0);
    /* missing values */
    SAME(ce_add(MA, 1, M), M);
    SAME(ce_neg(MA, M), M);
    SAME(floor(MA), MA);
    SAME(ce_int(MB), MB);
    SAME(ce_round1(MB, M), MB);
    SAME(ce_round2(MC, 2, M), MC);
    SAME(ce_round2(5, M, M), M);
    SAME(ce_round2(5, MA, M), M);
    SAME(ce_round2(MB, MA, M), M);
    SAME(ce_abs(MA, M), M);
    SAME(ce_sign(MC, M), M);
    SAME(ce_max(MA, MB, M), M);
    SAME(ce_min(MA, 1, M), 1);
    SAME(ce_max(MC, M, M), M);
    SAME(ce_inrange(5, M, M, M), 1);
    SAME(ce_inrange(M, 1, M, M), 0);
    SAME(ce_inrange(MA, MA, MB, M), 0);
    SAME(ce_div(1, 0, M), M);
    SAME(ce_div(1, -0.0, M), M);
    /* finite results beyond missing stay; infinite ones do not */
    SAME(ce_mul(8e307, 2, M), 1.6e308);
    SAME(ce_add(8e307, 8e307, M), 1.6e308);
    SAME(ce_mul(-1e300, 1e10, M), M);
    SAME(ce_mul(1.6e308, 0, M), M);
    SAME(ce_abs(-1.6e308, M), 1.6e308);
    SAME(ce_div(1, 1e-308, M), 1e308);
    /* round */
    SAME(ce_round2(0.15, 0.1, M), 0x1.999999999999ap-4);
    SAME(ce_round1(2.5, M), 3);
    SAME(ce_round1(-2.5, M), -2);
    SAME(ce_round1(0.49999999999999994, M), 1);
    SAME(ce_round1(4503599627370497.0, M), 4503599627370498.0);
    SAME(ce_round2(1.005, .01, M), 1);
    SAME(ce_round2(7, 0, M), 7);
    SAME(ce_round2(7, -2, M), 6);
    SAME(ce_round2(1e300, 1e-300, M), M);
    /* mod */
    SAME(ce_mod(-7, 3, M), 2);
    SAME(ce_mod(7, -3, M), M);
    SAME(ce_mod(7, 0, M), M);
    SAME(ce_mod(7.5, 2, M), 1.5);
    SAME(ce_mod(-7.5, 2, M), .5);
    SAME(ce_mod(1e17 + 1, 3, M), 0);
    SAME(ce_mod(-1e-20, 3, M), 3);
    SAME(ce_mod(-65518438616270912.0, 7, M), -1);
    SAME(ce_mod(2.7108023930787126e+17, 7, M), -25);
    SAME(ce_mod(1, 1e-308, M), 0x1p-53);
    /* exp, ln, log10 */
    SAME(ce_exp(-709, M), exp(-709.0));
    assert(ce_exp(-709, M) > 0);
    SAME(ce_exp(-709.0000000000001, M), 0);
    SAME(ce_exp(709, M), 0x1.d422d2be5dc9bp+1022);
    SAME(ce_exp(709.0000000000001, M), M);
    SAME(ce_exp(MA, M), M);
    SAME(ce_ln(0, M), M);
    SAME(ce_ln(-1, M), M);
    SAME(ce_ln(1.6e308, M), M);
    SAME(ce_log10(1000, M), log(1000.0) / log(10.0));
    SAME(ce_logit(0, M), M);
    SAME(ce_logit(1, M), M);
    SAME(ce_logit(.5, M), 0);
    SAME(ce_invlogit(-800, M), 0);
    SAME(ce_invlogit(0, M), .5);
    /* powers */
    SAME(ce_pow(2, .5, M), 0x1.6a09e667f3bccp+0);
    SAME(ce_pow(-8, 1.0 / 3, M), M);
    SAME(ce_pow(0, 0, M), 1);
    SAME(ce_pow(0, -1, M), M);
    SAME(ce_pow(0, .5, M), 0);
    SAME(ce_pow(-2, 3, M), -8);
    SAME(ce_pow(-2, -1, M), -.5);
    SAME(ce_pow(M, 0, M), M);
    SAME(ce_pow(1, M, M), M);
    SAME(ce_pow(10, -5, M), 0x1.4f8b588e368f3p-17);
    SAME(ce_pow(10, 15, M), 1e15);
    SAME(ce_pow(10, 23, M), 0x1.52d02c7e14af6p+76);
    SAME(ce_pow(2, 1022, M), 0x1.fffffffffff09p+1021);
    SAME(ce_pow(2, -1022, M), 0x1.000000000007cp-1022);
    SAME(ce_pow(2, 1023, M), M);
    SAME(ce_pow(-5e102, 3, M), -0x1.640306766bac8p+1023);
    SAME(ce_pow(-5e102, 67, M), M);
    SAME(ce_pow(-1.5, 3, M), -3.375);
    SAME(ce_pow(1.0001, 64, M), 0x1.01a4c11c742dap+0);
    SAME(ce_pow(1.0001, 1000, M), 0x1.1aec1e81e6de8p+0);
    SAME(ce_pow(0x1.c984715fce02ep+511, 2, M), M);
}

/* Parse text against variables "x" (numeric, 1) and "s" (string, 2) and
 * evaluate it for all rows; rows outside groups of 3 when grouped. */
static ce_scratch scratch;
static ce_node nodes[CE_MAX_NODES];
static ce_parser parser;
static int rows[ROWS];
static const int gstart[ROWS] = {0, 0, 0, 3, 3, 3, 6, 6, 6, 9, 9, 9};
static const int gsize[ROWS] = {3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3};
static int parse(const char *text)
{
    ce_parser_init(&parser, nodes, CE_MAX_NODES, CE_GRAMMAR_GENERATE, "x s", "lit", NULL);
    return ce_parse(&parser, text);
}
static const double *eval_num(const char *text, int grouped, double *const *sums)
{
    int root = parse(text);
    if (root < 0)
    {
        fprintf(stderr, "refused: %s\n", text);
        abort();
    }
    assert(!parser.nodes[root].is_str);
    ce_scratch_free(&scratch);
    assert(!ce_scratch_init(&scratch, parser.count, parser.has_strings));
    ce_rows r = {rows, ROWS, ROWS, grouped ? gstart : NULL, grouped ? gsize : NULL, sums};
    ce_arena_rewind(&scratch);
    assert(!ce_eval_tile(&parser, NULL, &r, &scratch));
    return ce_slot(&scratch, root);
}
static const ce_str *eval_str(const char *text)
{
    int root = parse(text);
    if (root < 0 || !parser.nodes[root].is_str)
    {
        fprintf(stderr, "not a string expression: %s\n", text);
        abort();
    }
    ce_scratch_free(&scratch);
    assert(!ce_scratch_init(&scratch, parser.count, 1));
    ce_rows r = {rows, ROWS, ROWS, NULL, NULL, NULL};
    ce_arena_rewind(&scratch);
    assert(!ce_eval_tile(&parser, NULL, &r, &scratch));
    return ce_sslot(&scratch, root);
}
static void expect_str(const ce_str *v, int row, const char *want)
{
    if (v[row].len != (int)strlen(want) || memcmp(v[row].s, want, strlen(want)))
    {
        fprintf(stderr, "row %d: [%.*s] want [%s]\n", row + 1, v[row].len, v[row].s, want);
        abort();
    }
}

static void parser_and_tiles(void)
{
    for (int i = 0; i < ROWS; i++)
        rows[i] = i + 1;
    /* precedence */
    SAME(eval_num("-2^2", 0, NULL)[0], -4);
    SAME(eval_num("2^-1^2", 0, NULL)[0], .25);
    SAME(eval_num("2^3^2", 0, NULL)[0], 64);
    SAME(eval_num("-2^-2", 0, NULL)[0], -.25);
    SAME(eval_num("!1^0", 0, NULL)[0], 0);
    SAME(eval_num("-!0", 0, NULL)[0], -1);
    SAME(eval_num("2*-3", 0, NULL)[0], -6);
    SAME(eval_num("4/2/2", 0, NULL)[0], 1);
    SAME(eval_num("0 == 2 < 3", 0, NULL)[0], 0);
    SAME(eval_num("1 - 2 ^ 2", 0, NULL)[0], -3);
    SAME(eval_num("_pi", 0, NULL)[0], 0x1.921fb54442d18p+1);
    SAME(eval_num("lit * 4", 0, NULL)[0], 1);
    SAME(eval_num("-0", 0, NULL)[0], -0.0);
    SAME(eval_num(".z", 0, NULL)[0], M + 26 * 0x1p+1011);
    /* rows, subscripts and groups */
    const double *v = eval_num("x[_n-1]", 0, NULL);
    SAME(v[0], M);
    SAME(v[1], -2.5);
    v = eval_num("x[_n-1]", 1, NULL);
    SAME(v[3], M);
    SAME(v[4], 1.5);
    v = eval_num("_n * 10 + _N", 1, NULL);
    SAME(v[0], 13);
    SAME(v[5], 33);
    v = eval_num("x[lit * 7] + x[_N]", 1, NULL); /* x[1.75] is x[1] */
    SAME(v[9], 6 + 8);
    v = eval_num("x[0] + x[13]", 0, NULL);
    SAME(v[2], M);
    v = eval_num("x[.]", 0, NULL);
    SAME(v[2], M);
    double running[ROWS]; /* sum() values by tile position */
    for (int i = 0; i < ROWS; i++)
        running[i] = 100 + i;
    double *sums[] = {running};
    v = eval_num("sum(x) * 2", 0, sums);
    SAME(v[3], 206);
    assert(parser.nsum == 1 && parser.uses_rows);
    /* functions of the tile */
    v = eval_num("cond(x, 1, 2, 3)", 0, NULL);
    SAME(v[1], 2);
    SAME(v[4], 3);
    v = eval_num("cond(x, 1, 2)", 0, NULL);
    SAME(v[5], 1);
    v = eval_num("inlist(x, 3, 5, .a)", 0, NULL);
    SAME(v[5], 1);
    SAME(v[6], 1);
    SAME(v[7], 0);
    v = eval_num("missing(x, s)", 0, NULL);
    SAME(v[2], 1);
    SAME(v[4], 1);
    SAME(v[0], 0);
    v = eval_num("max(x, -x, 0)", 0, NULL);
    SAME(v[1], -0.0); /* the first of equal arguments: -0 */
    SAME(v[0], 2.5);
    /* strings */
    const ce_str *t = eval_str("s + \"!\"");
    expect_str(t, 0, "ab!");
    expect_str(t, 2, "!");
    t = eval_str("substr(s, 2, 3)");
    expect_str(t, 3, "\xc3\xa9l");
    t = eval_str("substr(s, -2, .)");
    expect_str(t, 5, "bc");
    t = eval_str("substr(s, 0, 2)");
    expect_str(t, 0, "");
    t = eval_str("substr(s, lit * 7, lit * 11)"); /* substr(s, 1.75, 2.75) */
    expect_str(t, 3, "H\xc3");
    t = eval_str("substr(s, -10, 3)");
    expect_str(t, 5, "");
    t = eval_str("substr(s, 2, -1)");
    expect_str(t, 5, "");
    t = eval_str("upper(s)");
    expect_str(t, 3, "H\xc3\xa9LLO");
    t = eval_str("lower(\"AbC\")");
    expect_str(t, 0, "abc");
    t = eval_str("trim(s)");
    expect_str(t, 1, "pad");
    t = eval_str("ltrim(s) + \"|\"");
    expect_str(t, 1, "pad  |");
    t = eval_str("rtrim(s) + \"|\"");
    expect_str(t, 1, "  pad|");
    t = eval_str("cond(x, s, \"no\")");
    expect_str(t, 1, "no");
    expect_str(t, 0, "ab");
    t = eval_str("s[_n+1]");
    expect_str(t, 11, "");
    v = eval_num("strlen(s)", 0, NULL);
    SAME(v[3], 6);
    v = eval_num("strpos(s, \"b\")", 0, NULL);
    SAME(v[0], 2);
    SAME(v[3], 0);
    v = eval_num("strpos(s, \"\")", 0, NULL);
    SAME(v[0], 1);
    SAME(v[2], 0);
    v = eval_num("s < \"a\"", 0, NULL);
    SAME(v[7], 1); /* "B" < "a" */
    SAME(v[2], 1); /* "" < "a" */
    SAME(v[8], 0);
    v = eval_num("s >= \"ab\"", 0, NULL);
    SAME(v[10], 1);
    SAME(v[8], 0);
    v = eval_num("s == \"ab\" | s == \"z\"", 0, NULL);
    SAME(v[9], 1);
    SAME(v[11], 1);
    SAME(v[5], 0);
    /* refusals: outside the grammar or a type mismatch */
    const char *refused[] = {"runiform()", "normal(x)", "x +", "(x", "x ** 2", "s + 1", "s * 2",
                             "-s", "!s", "x == s", "s & s", "abs(s)", "upper(x)", "strlen(x)",
                             "substr(x, 1, 2)", "sum(sum(x))", "sum(s)", "min(x)", "inlist(x)",
                             "inlist(x, s)", "cond(s, 1, 2)", "cond(x, s, 1)", "round(x, 1, 2)",
                             "mod(x)", "y", "xx", "_b", "x[s]", "lit[1]", "\"a\"' ", "\"open",
                             ".aa", "1.5", "9007199254740992", "x;", "s[1"};
    for (size_t k = 0; k < sizeof(refused) / sizeof(*refused); k++)
        if (parse(refused[k]) >= 0)
        {
            fprintf(stderr, "accepted: %s\n", refused[k]);
            abort();
        }
    /* the replace grammar keeps creplace's subset */
    ce_parser_init(&parser, nodes, CE_MAX_NODES, CE_GRAMMAR_REPLACE, "x s", "", NULL);
    assert(ce_parse(&parser, "abs(x) + min(x, 1)") >= 0);
    const char *generate_only[] = {"x^2", "_pi", "x[1]", "exp(x)", "round(x)", "sum(x)", "\"a\"",
                                   "s", "mod(x, 2)", "inlist(x, 1)"};
    for (size_t k = 0; k < sizeof(generate_only) / sizeof(*generate_only); k++)
    {
        ce_parser_init(&parser, nodes, CE_MAX_NODES, CE_GRAMMAR_REPLACE, "x s", "", NULL);
        assert(ce_parse(&parser, generate_only[k]) < 0);
    }
    /* leaves are read once; node and depth limits refuse */
    assert(parse("x + x * x") >= 0 && parser.count == 3);
    char deep[400];
    memset(deep, '(', 150);
    deep[150] = '1';
    memset(deep + 151, ')', 150);
    deep[301] = 0;
    assert(parse(deep) < 0);
    ce_scratch_free(&scratch);
    ce_scratch_free(&scratch); /* idempotent */
}

int main(void)
{
    api.missval = M;
    api.isstr = mock_isstr;
    api.isstrl = mock_isstrl;
    api.vdata = api.safevdata = mock_vdata;
    api.sdata = mock_sdata;
    api.scalaruse = mock_scalar;
    scalar_semantics();
    parser_and_tiles();
    puts("cgenerate expression kernels passed");
    return 0;
}
