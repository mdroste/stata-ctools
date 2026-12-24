/* ctools-test: own-includes
 * The expression engine of cgenerate and creplace (src/ctools_expr.c)
 * without Stata: Stata's definitions of each operator and function, pinned
 * to values Stata 19.5 returns (the sign of zero, missing codes, the
 * thresholds of exp() and of integer powers), the parser's precedence and
 * refusals, and the tile evaluator with by-groups, subscripts and strings.
 * Stata's mt64 generator (src/ctools_stata_rng.c): c(rngstate) text and its
 * check, and the draws of each random-number function after set seed 12345,
 * pinned to Stata 19.5; the order the parser numbers draws in. The fast
 * mode's kernels (src/ctools_fastmath.c) against correctly rounded values,
 * the exact path and their own pinned bits. */
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ctools_expr.c"
#include "ctools_stata_rng.c"
#include "ctools_stata_math.c"
#include "ctools_fastmath.c"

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
    /* trigonometric and hyperbolic functions, ln1p, ln1m, expm1, invcloglog:
     * Stata's domains (pinned to Stata 19.5) around the library's values */
    SAME(ce_sin(1e18, M), sin(1e18));
    SAME(ce_sin(0x1.bc16d674ec801p+59, M), M); /* just above 1e18 */
    SAME(ce_cos(-0x1.bc16d674ec801p+59, M), M);
    SAME(ce_sin(MA, M), M);
    SAME(ce_atan(-8.9e307, M), atan(-8.9e307));
    SAME(ce_atan2(MA, 1, M), M);
    SAME(ce_atan2(1, MB, M), M);
    SAME(ce_sinh(-709, M), sinh(-709.0));
    SAME(ce_sinh(-709.0000000000001, M), M);
    SAME(ce_sinh(709.0000000000001, M), sinh(709.0000000000001));
    SAME(ce_sinh(709.79, M), M); /* the result passes missing */
    SAME(ce_cosh(-709.0000000000001, M), M);
    SAME(ce_cosh(710, M), M);
    SAME(ce_expm1(709.0000000000001, M), expm1(709.0000000000001));
    SAME(ce_expm1(709.5, M), M);
    SAME(ce_expm1(-1e300, M), -1);
    SAME(ce_ln1p(-1, M), M);
    SAME(ce_ln1p(-0.9999999999999999, M), log1p(-0.9999999999999999));
    SAME(ce_ln1m(1, M), M);
    SAME(ce_ln1m(MC, M), M);
    SAME(ce_ln1m(1e-300, M), -1e-300);
    SAME(ce_invcloglog(709, M), 1);
    SAME(ce_invcloglog(709.0000000000001, M), M);
    SAME(ce_invcloglog(-709.0000000000001, M), 0);
    SAME(ce_invcloglog(MA, M), M);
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
    ce_rows r = {rows, ROWS, ROWS, grouped ? gstart : NULL, grouped ? gsize : NULL, sums, NULL};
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
    ce_rows r = {rows, ROWS, ROWS, NULL, NULL, NULL, NULL};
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
    v = eval_num("strpos(s, s)", 0, NULL);
    for (int i = 0; i < 12; i++)
        SAME(v[i], i == 2 ? 0 : 1);
    v = eval_num("strpos(\"\", \"\")", 0, NULL);
    SAME(v[0], 0);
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
    const char *refused[] = {"rbeta(1, 2)", "normal(x)", "runiform(1)", "runiformint(1)",
                             "rnormal(1, 2, 3)", "rexponential()", "rnormal(s)",
                             "rnormal(runiform())", "rnormal(sum(x))", "runiform(x, rnormal())", "x +", "(x", "x ** 2", "s + 1", "s * 2",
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
                                   "s", "mod(x, 2)", "inlist(x, 1)", "runiform()"};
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

/* set seed 12345: init_genrand64(12345), the next word 312 */
static void seed12345(ctools_mt64 *g)
{
    g->mt[0] = 12345;
    for (int i = 1; i < CTOOLS_MT64_WORDS; i++)
        g->mt[i] = 6364136223846793005ULL * (g->mt[i - 1] ^ (g->mt[i - 1] >> 62)) + (uint64_t)i;
    g->mti = CTOOLS_MT64_WORDS;
}

static void stata_rng(void)
{
    ctools_mt64 g, h;
    char text[CTOOLS_RNGSTATE_LEN + 1];
    seed12345(&g);
    ctools_mt64_format(&g, text);
    assert(strlen(text) == CTOOLS_RNGSTATE_LEN);
    assert(!memcmp(text, "XAA00000000000030390807dc721521c10682395", 40));
    assert(!strcmp(text + CTOOLS_RNGSTATE_LEN - 16, "0001000001383977"));
    assert(!ctools_mt64_parse(&h, text) && h.mti == CTOOLS_MT64_WORDS &&
           !memcmp(h.mt, g.mt, sizeof(g.mt)));
    /* refused: a wrong check, another generator, a bad index or length */
    text[CTOOLS_RNGSTATE_LEN - 1] = '8';
    assert(ctools_mt64_parse(&h, text));
    ctools_mt64_format(&g, text);
    text[1] = 'B';
    assert(ctools_mt64_parse(&h, text));
    ctools_mt64_format(&g, text);
    memcpy(text + CTOOLS_RNGSTATE_LEN - 8, "0139", 4);
    assert(ctools_mt64_parse(&h, text));
    assert(ctools_mt64_parse(&h, "XAA00"));
    /* runiform() and rnormal(), draws 1-3 and 37 (a wedge: five uniforms) */
    SAME(ctools_mt64_uniform(&g), 0x1.6e367c6f88882p-2);
    SAME(ctools_mt64_uniform(&g), 0x1.9a0da12083fd2p-2);
    SAME(ctools_mt64_uniform(&g), 0x1.60f6d9a1deaa1p-1);
    seed12345(&g);
    SAME(ctools_srng_normal(&g), 0x1.eb1c42a175716p-1);
    SAME(ctools_srng_normal(&g), -0x1.d92da45d1e380p-10);
    SAME(ctools_srng_normal(&g), 0x1.1691446230bb4p-1);
#if defined(__APPLE__) /* log and expm1 values compared with Stata on macOS */
    for (int k = 4; k < 37; k++)
        ctools_srng_normal(&g);
    SAME(ctools_srng_normal(&g), -0x1.42ddf4871e66fp-1);
    assert(g.mti == 36 * 3 + 5);
    /* each function in turn, as Stata draws after set seed 12345 */
    static const struct
    {
        int kind;
        double a, b, want;
        int mti;
    } seq[] = {
        {CTOOLS_SRNG_UNIFORM, 0, 0, 0x1.6e367c6f88882p-2, 1},
        {CTOOLS_SRNG_UNIFORM2, -3, 7.5, 0x1.3463c6f55a788p+0, 2},
        {CTOOLS_SRNG_UNIFORMINT, 1, 6, 6, 3},
        {CTOOLS_SRNG_UNIFORMINT, 1.5, 6.4, 5.5, 4},
        {CTOOLS_SRNG_NORMAL2, 1, 2, -0x1.01c46edccd67ap+1, 7},
        {CTOOLS_SRNG_NORMAL2, 1, 0x1.0000000000001p+0, -0x1.99f093dd65aacp-2, 10},
        {CTOOLS_SRNG_EXPONENTIAL, 2, 0, 0x1.62777c98557e6p+3, 11},
        {CTOOLS_SRNG_LOGISTIC, 0, 0, -0x1.14f43f5d56ba1p+2, 12},
        {CTOOLS_SRNG_LOGISTIC1, 3, 0, -0x1.ed1de2d15e5eap-1, 13},
        {CTOOLS_SRNG_LOGISTIC2, 1, 2, 0x1.f2634cdbd0445p+0, 14},
        {CTOOLS_SRNG_NORMAL1, 5, 0, 0x1.fc397d4aab894p+1, 17},
    };
    seed12345(&g);
    for (size_t k = 0; k < sizeof(seq) / sizeof(*seq); k++)
    {
        SAME(ctools_srng_draw(&g, seq[k].kind, seq[k].a, seq[k].b, M), seq[k].want);
        assert(g.mti == seq[k].mti);
    }
    ctools_mt64_format(&g, text);
    assert(!memcmp(text, "XAA4e782b6d5b6a2c4928276b6e41c2c144481fc", 40));
    assert(!strcmp(text + CTOOLS_RNGSTATE_LEN - 16, "0001000000111f97"));
    /* arguments that return without drawing */
    static const struct
    {
        int kind;
        double a, b, want;
    } none[] = {
        {CTOOLS_SRNG_UNIFORM2, MA, 1, M},       {CTOOLS_SRNG_UNIFORM2, 1, 1 + 0x1p-52, M},
        {CTOOLS_SRNG_UNIFORMINT, 0, 0x1p53 + 2, M}, {CTOOLS_SRNG_UNIFORMINT, 1, 0, M},
        {CTOOLS_SRNG_UNIFORMINT, 6.5, 6.7, 6},  {CTOOLS_SRNG_UNIFORMINT, -0.0, -0.0, 0.0},
        {CTOOLS_SRNG_NORMAL1, M, 0, M},         {CTOOLS_SRNG_NORMAL2, 1, -1, M},
        {CTOOLS_SRNG_NORMAL2, 3, 0, 3},         {CTOOLS_SRNG_NORMAL2, 3, 0x1p-1023, 3},
        {CTOOLS_SRNG_EXPONENTIAL, 0, 0, M},     {CTOOLS_SRNG_LOGISTIC1, 0, 0, M},
        {CTOOLS_SRNG_LOGISTIC2, 2, 0x1p-1023, 2}, {CTOOLS_SRNG_LOGISTIC2, 2, -1, M},
    };
    for (size_t k = 0; k < sizeof(none) / sizeof(*none); k++)
    {
        h = g;
        SAME(ctools_srng_draw(&g, none[k].kind, none[k].a, none[k].b, M), none[k].want);
        assert(g.mti == h.mti);
    }
    /* an infinite result is missing: the seventh uniform is 0x1.d59c12faa16e0p-6 */
    seed12345(&g);
    for (int k = 0; k < 6; k++)
        ctools_mt64_uniform(&g);
    SAME(ctools_srng_draw(&g, CTOOLS_SRNG_EXPONENTIAL, 8.9e307, 0, M), M);
    SAME(ctools_srng_draw(&g, CTOOLS_SRNG_EXPONENTIAL, 1, 0, M), -log(0x1.60bab58bcfee5p-1));
#endif
    /* draw order: operands left to right, a function's arguments last to
     * first (runiform() - 2 * runiform(): 0 then 1; cond(): the last
     * argument first, the condition last) */
    assert(parse("runiform() - 2 * runiform()") >= 0 && parser.nrand == 2 &&
           parser.nodes[parser.rands[0]].value == 0 && parser.rands[0] < parser.rands[1]);
    assert(parse("cond(runiform() < lit, runiformint(1, 2), runiform(0, 2))") >= 0 &&
           parser.nrand == 3);
    assert(parser.nodes[parser.rands[0]].c == CTOOLS_SRNG_UNIFORM2 &&
           parser.nodes[parser.rands[1]].c == CTOOLS_SRNG_UNIFORMINT &&
           parser.nodes[parser.rands[2]].c == CTOOLS_SRNG_UNIFORM);
    for (int k = 0; k < 3; k++)
        assert(parser.nodes[parser.rands[k]].value == k);
    assert(parse("min(runiform(), 1 + runiform(0, 2), runiformint(1, 6)) + runiform()") >= 0);
    assert(parser.nodes[parser.rands[0]].c == CTOOLS_SRNG_UNIFORMINT &&
           parser.nodes[parser.rands[1]].c == CTOOLS_SRNG_UNIFORM2 &&
           parser.nodes[parser.rands[2]].c == CTOOLS_SRNG_UNIFORM &&
           parser.rands[3] > parser.rands[2]);
    /* without Stata's log and expm1 the functions that call them are refused */
    if (!ctools_stata_math_have(CTOOLS_M_LOG | CTOOLS_M_EXPM1))
        assert(parse("rnormal()") < 0);
    if (!ctools_stata_math_have(CTOOLS_M_LOG))
        assert(parse("rexponential(1)") < 0 && parse("rlogistic()") < 0 && parse("ln(x)") < 0);
    /* the evaluator reads the draws by row; arguments are not evaluated */
    double draws[ROWS];
    for (int i = 0; i < ROWS; i++)
        draws[i] = i / 4.0;
    double *const by_call[1] = {draws};
    int root = parse("10 * runiform(x, 1/0)");
    assert(root >= 0);
    unsigned char need[CE_MAX_NODES] = {0};
    ce_mark_needed(&parser, root, need, 1);
    assert(!need[parser.nodes[parser.rands[0]].a] && !need[parser.nodes[parser.rands[0]].b]);
    ce_scratch_free(&scratch);
    assert(!ce_scratch_init(&scratch, parser.count, 0));
    rows[0] = 3;
    rows[1] = 12;
    ce_rows r = {rows, 2, ROWS, NULL, NULL, NULL, by_call};
    assert(!ce_eval_tile(&parser, need, &r, &scratch));
    SAME(ce_slot(&scratch, root)[0], 5);
    SAME(ce_slot(&scratch, root)[1], 27.5);
    for (int i = 0; i < ROWS; i++)
        rows[i] = i + 1;
}

/* Windows: Stata's imports found in a PE32+ image built here byte by byte
 * (one runtime import list and one other DLL's, which must be ignored); on
 * Linux the test program itself imports exp, log and expm1 from libm. */
static void put16(unsigned char *p, unsigned v) { p[0] = (unsigned char)v; p[1] = (unsigned char)(v >> 8); }
static void put32(unsigned char *p, uint32_t v)
{
    for (int k = 0; k < 4; k++)
        p[k] = (unsigned char)(v >> (8 * k));
}
static void put64(unsigned char *p, uint64_t v)
{
    put32(p, (uint32_t)v);
    put32(p + 4, (uint32_t)(v >> 32));
}
static void stata_math(void)
{
    static unsigned char image[0x800];
    memset(image, 0, sizeof(image));
    put16(image, 0x5A4D);
    put32(image + 0x3C, 0x40);
    put32(image + 0x40, 0x00004550);
    unsigned char *opt = image + 0x40 + 24;
    put16(opt, 0x20B);
    put32(opt + 108, 16);
    put32(opt + 112 + 8, 0x200); /* the import directory */
    /* descriptors: KERNEL32 (names at 0x300, slots 0x340), the math API set
     * (names at 0x380, slots 0x3c0), the terminator */
    put32(image + 0x200, 0x300);
    put32(image + 0x200 + 12, 0x500);
    put32(image + 0x200 + 16, 0x340);
    put32(image + 0x214, 0x380);
    put32(image + 0x214 + 12, 0x520);
    put32(image + 0x214 + 16, 0x3c0);
    strcpy((char *)image + 0x500, "KERNEL32.dll");
    strcpy((char *)image + 0x520, "API-MS-WIN-CRT-MATH-L1-1-0.dll");
    strcpy((char *)image + 0x602, "exp");
    strcpy((char *)image + 0x612, "atan2");
    strcpy((char *)image + 0x622, "lgamma");
    put64(image + 0x300, 0x600); /* KERNEL32's exp: not a runtime */
    put64(image + 0x340, 0xdead);
    put64(image + 0x380, 0x600);
    put64(image + 0x388, 0x8000000000000017ULL); /* by ordinal */
    put64(image + 0x390, 0x610);
    put64(image + 0x398, 0x620);
    put64(image + 0x3c0, 0x1000);
    put64(image + 0x3c8, 0x2000);
    put64(image + 0x3d0, 0x3000);
    put64(image + 0x3d8, 0x4000);
    void *slot[10] = {0};
    assert(ctools_stata_math_pe_imports(image, slot) == (CTOOLS_M_EXP | CTOOLS_M_ATAN2));
    assert(slot[0] == (void *)(uintptr_t)0x1000 && slot[7] == (void *)(uintptr_t)0x3000);
    image[0] = 0;
    assert(!ctools_stata_math_pe_imports(image, slot));
#if defined(__linux__)
    assert(ctools_stata_math_have(CTOOLS_M_EXP | CTOOLS_M_LOG | CTOOLS_M_EXPM1));
#elif defined(__APPLE__)
    assert(ctools_stata_math_have(~0u));
#endif
}

/* Fast mode (src/ctools_fastmath.c): within 2 ulp of the exact path and of
 * correctly rounded values, with the exact path's missing values and signed
 * zeros; every lane width gives the same bits, pinned by a hash that any
 * platform must reproduce (no contraction into fused multiply-add). */
typedef void (*fm_arr)(double *, const double *, int, double);
static long fm_ulps(double a, double b)
{
    if (a == b && same(a, b))
        return 0;
    int64_t ia, ib;
    memcpy(&ia, &a, 8);
    memcpy(&ib, &b, 8);
    if (ia < 0)
        ia = INT64_MIN - ia;
    if (ib < 0)
        ib = INT64_MIN - ib;
    return ia > ib ? (long)(ia - ib) : (long)(ib - ia);
}
static uint64_t fm_state;
static double fm_unif(void)
{
    fm_state ^= fm_state << 13;
    fm_state ^= fm_state >> 7;
    fm_state ^= fm_state << 17;
    return ((fm_state >> 11) + 0.5) * 0x1p-53;
}
/* Arithmetic only, so every platform draws the same inputs: normal-like
 * values, a wide uniform, powers of two from 2^-40 to 2^19 and values up to
 * 1.5e6 (the fast range of sin() and cos()). */
static double fm_input(int i)
{
    /* one draw per statement: C leaves the order of a call's arguments and of
     * an expression's operands to the compiler, and GCC's is not clang's */
    const double u = fm_unif();
    switch (i % 4)
    {
    case 0:
    {
        double sum = u;
        sum += fm_unif();
        sum += fm_unif();
        sum += fm_unif();
        return (sum - 2) * 1.7320508075688772;
    }
    case 1:
        return 40 * u - 20;
    case 2:
    {
        const double fraction = fm_unif();
        const double exponent = fm_unif();
        return (u < .5 ? -1 : 1) * ldexp(fraction, (int)(exponent * 60) - 40);
    }
    default:
        return (u - .5) * 3e6;
    }
}
static void fm_against_exact(fm_arr fast, double (*exact)(double, double), double scale, double shift)
{
    enum
    {
        N = 1 << 16
    };
    static double x[N], v[N];
    fm_state = 88172645463325252ULL;
    for (int i = 0; i < N; i++)
        x[i] = fm_input(i) * scale + shift;
    for (int i = 0; i < N; i += 256)
        fast(v + i, x + i, 256, M);
    for (int i = 0; i < N; i++)
    {
        double e = exact(x[i], M);
        assert((v[i] >= M) == (e >= M));
        assert(e >= M ? same(v[i], e) : fm_ulps(v[i], e) <= 2);
        assert(e != 0 || same(v[i], e));
    }
}
/* Hash of the fast values of inputs inside the kernels' fast ranges (none
 * takes the C library). */
static uint64_t fm_hash(fm_arr fast, double scale, uint64_t hash)
{
    enum
    {
        N = 1 << 14
    };
    static double x[N], v[N];
    fm_state = 2463534242ULL;
    for (int i = 0; i < N; i++)
        x[i] = fm_input(i) * scale;
    for (int i = 0; i < N; i += 256)
        fast(v + i, x + i, 256, M);
    for (int i = 0; i < N; i++)
    {
        uint64_t b;
        memcpy(&b, &v[i], 8);
        hash = (hash ^ b) * 1099511628211ULL;
    }
    return hash;
}
static void fm_lanes_agree(void)
{
#if FM_X86
    if (!fm_avx2()) /* CTOOLS_FASTMATH_ISA=avx2 forces it (Rosetta runs AVX2) */
        return;
    enum
    {
        N = 4099
    };
    static double x[N], y[N], a[N], b[N];
    fm_state = 12345;
    for (int i = 0; i < N; i++)
    {
        x[i] = fm_input(i);
        y[i] = fm_input(i + 1);
    }
#define FM_SAME_BITS(call2, call4)                                                                 \
    do                                                                                             \
    {                                                                                              \
        call2;                                                                                     \
        call4;                                                                                     \
        assert(!memcmp(a, b, sizeof(a)));                                                          \
    } while (0)
    FM_SAME_BITS(fm_exp_arr_2(a, x, N, M), fm_exp_arr_4(b, x, N, M));
    FM_SAME_BITS(fm_ln_arr_2(a, x, N, M, 1.0), fm_ln_arr_4(b, x, N, M, 1.0));
    FM_SAME_BITS(fm_sin_arr_2(a, x, N, M), fm_sin_arr_4(b, x, N, M));
    FM_SAME_BITS(fm_cos_arr_2(a, x, N, M), fm_cos_arr_4(b, x, N, M));
    FM_SAME_BITS(fm_atan_arr_2(a, x, N, M), fm_atan_arr_4(b, x, N, M));
    FM_SAME_BITS(fm_atan2_arr_2(a, y, x, N, M), fm_atan2_arr_4(b, y, x, N, M));
    FM_SAME_BITS(fm_expm1_arr_2(a, x, N, M), fm_expm1_arr_4(b, x, N, M));
    FM_SAME_BITS(fm_ln1p_arr_2(a, x, N, M, 1.0), fm_ln1p_arr_4(b, x, N, M, 1.0));
    FM_SAME_BITS(fm_sinh_arr_2(a, x, N, M), fm_sinh_arr_4(b, x, N, M));
    FM_SAME_BITS(fm_cosh_arr_2(a, x, N, M), fm_cosh_arr_4(b, x, N, M));
    FM_SAME_BITS(fm_invlogit_arr_2(a, x, N, M), fm_invlogit_arr_4(b, x, N, M));
    FM_SAME_BITS(fm_logit_arr_2(a, x, N, M), fm_logit_arr_4(b, x, N, M));
#undef FM_SAME_BITS
#endif
}
static void fast_math(void)
{
    /* correctly rounded values (mpmath, 200 bits) */
    static const struct
    {
        const char *f;
        double x, want, x2;
    } ref[] = {
        {"exp", -0x1.5e40000000000p+9, 0x1.4ff475c68ca02p-1011, 0},
        {"exp", -0x1.b7cdfd9d7bdbbp-34, 0x1.ffffffff24190p-1, 0},
        {"exp", 0x1.0000000000000p-1, 0x1.a61298e1e069cp+0, 0},
        {"exp", 0x1.e000000000000p+1, 0x1.542b2d0a266e7p+5, 0},
        {"exp", 0x1.6273333333333p+9, 0x1.a796454e90694p+1022, 0},
        {"ln", 0x1.56e1fc2f8f359p-997, -0x1.5963447f87fb5p+9, 0},
        {"ln", 0x1.ff7ced916872bp-1, -0x1.064670d979b73p-10, 0},
        {"ln", 0x1.000001ad7f29bp+0, 0x1.ad7f2847b6492p-24, 0},
        {"ln", 0x1.0000000000000p+1, 0x1.62e42fefa39efp-1, 0},
        {"ln", 0x1.7e43c8800759cp+996, 0x1.5963447f87fb5p+9, 0},
        {"ln", 0x0.0000000000001p-1022, -0x1.74385446d71c3p+9, 0},
        {"sin", 0x1.5798ee2308c3ap-27, 0x1.5798ee2308c3ap-27, 0},
        {"sin", 0x1.0000000000000p-1, 0x1.eaee8744b05f0p-2, 0},
        {"sin", 0x1.921f9f01b866ep+1, 0x1.6428a6aa44cd0p-19, 0},
        {"sin", 0x1.9000000000000p+6, -0x1.03425b78c4db8p-1, 0},
        {"sin", 0x1.e848000000000p+19, -0x1.6664b2568d867p-2, 0},
        {"cos", 0x1.5798ee2308c3ap-27, 0x1.0000000000000p+0, 0},
        {"cos", 0x1.0000000000000p-1, 0x1.c1528065b7d50p-1, 0},
        {"cos", 0x1.921f9f01b866ep+1, -0x1.fffffffff8420p-1, 0},
        {"cos", 0x1.9000000000000p+6, 0x1.b981dbf665fdfp-1, 0},
        {"cos", 0x1.e848000000000p+19, 0x1.df9df9906d32cp-1, 0},
        {"atan", 0x1.12e0be826d695p-30, 0x1.12e0be826d695p-30, 0},
        {"atan", 0x1.0000000000000p-1, 0x1.dac670561bb4fp-2, 0},
        {"atan", 0x1.0000000000000p+0, 0x1.921fb54442d18p-1, 0},
        {"atan", 0x1.3333333333333p+1, 0x1.2d0ead6066395p+0, 0},
        {"atan", 0x1.2a05f20000000p+33, 0x1.921fb543d4de0p+0, 0},
        {"expm1", -0x1.e000000000000p+4, -0x1.ffffffffffcb5p-1, 0},
        {"expm1", -0x1.12e0be826d695p-30, -0x1.12e0be801f1d9p-30, 0},
        {"expm1", 0x1.3333333333333p-2, 0x1.6641632306a56p-2, 0},
        {"expm1", 0x1.4000000000000p+2, 0x1.26d389970338fp+7, 0},
        {"expm1", 0x1.5e00000000000p+9, 0x1.d945df4f8ec8ep+1009, 0},
        {"ln1p", -0x1.ff7ced916872bp-1, -0x1.ba18a998fff9fp+2, 0},
        {"ln1p", -0x1.19799812dea11p-40, -0x1.19799812df3bdp-40, 0},
        {"ln1p", 0x1.0000000000000p-1, 0x1.9f323ecbf984cp-2, 0},
        {"ln1p", 0x1.2a05f20000000p+33, 0x1.7069e2aa3184ep+4, 0},
        {"sinh", -0x1.0c6f7a0b5ed8dp-20, -0x1.0c6f7a0b5f0a0p-20, 0},
        {"sinh", 0x1.ccccccccccccdp-1, 0x1.06c9ccd5b6af8p+0, 0},
        {"sinh", 0x1.199999999999ap+0, 0x1.55ecfe1b2b215p+0, 0},
        {"sinh", 0x1.4000000000000p+4, 0x1.ceb088b68e804p+27, 0},
        {"sinh", 0x1.5e00000000000p+9, 0x1.d945df4f8ec8ep+1008, 0},
        {"cosh", 0x1.999999999999ap-3, 0x1.0523184b1ee9dp+0, 0},
        {"cosh", 0x1.999999999999ap-2, 0x1.14c128b1a7c2bp+0, 0},
        {"cosh", 0x1.8000000000000p+1, 0x1.422a497d6185ep+3, 0},
        {"cosh", 0x1.5e00000000000p+9, 0x1.d945df4f8ec8ep+1008, 0},
        {"atan2", 0x1.0000000000000p+0, 0x1.56c6e7397f5aep+1, -0x1.0000000000000p+1},
        {"atan2", -0x1.8000000000000p+1, -0x1.67d8863bc99bdp+0, 0x1.0000000000000p-1},
        {"atan2", 0x1.56e1fc2f8f359p-997, 0x1.921fb54442d18p+1, -0x1.0000000000000p+0},
        {"atan2", 0x1.4000000000000p+1, 0x1.921fb54442d18p-1, 0x1.4000000000000p+1},
    };
    for (size_t k = 0; k < sizeof(ref) / sizeof(*ref); k++)
    {
        double v = 0, x = ref[k].x;
        if (!strcmp(ref[k].f, "exp"))
            ctools_fm_exp_n(&v, &x, 1, M);
        else if (!strcmp(ref[k].f, "ln"))
            ctools_fm_ln_n(&v, &x, 1, M);
        else if (!strcmp(ref[k].f, "sin"))
            ctools_fm_sin_n(&v, &x, 1, M);
        else if (!strcmp(ref[k].f, "cos"))
            ctools_fm_cos_n(&v, &x, 1, M);
        else if (!strcmp(ref[k].f, "atan"))
            ctools_fm_atan_n(&v, &x, 1, M);
        else if (!strcmp(ref[k].f, "expm1"))
            ctools_fm_expm1_n(&v, &x, 1, M);
        else if (!strcmp(ref[k].f, "ln1p"))
            ctools_fm_ln1p_n(&v, &x, 1, M);
        else if (!strcmp(ref[k].f, "sinh"))
            ctools_fm_sinh_n(&v, &x, 1, M);
        else if (!strcmp(ref[k].f, "cosh"))
            ctools_fm_cosh_n(&v, &x, 1, M);
        else
            ctools_fm_atan2_n(&v, &x, &ref[k].x2, 1, M);
        if (fm_ulps(v, ref[k].want) > 2)
        {
            fprintf(stderr, "%s(%a) = %a, want %a\n", ref[k].f, x, v, ref[k].want);
            abort();
        }
    }

    /* against the exact path */
    fm_against_exact(ctools_fm_exp_n, ce_exp, 1, 0);
    fm_against_exact(ctools_fm_exp_n, ce_exp, 1e-6, -708.5); /* subnormal results */
    fm_against_exact(ctools_fm_ln_n, ce_ln, 1, 0);
    fm_against_exact(ctools_fm_log10_n, ce_log10, 1e-3, 1);
    fm_against_exact(ctools_fm_logit_n, ce_logit, 0.05, 0.5);
    fm_against_exact(ctools_fm_invlogit_n, ce_invlogit, 1, 0);
    fm_against_exact(ctools_fm_sin_n, ce_sin, 1, 0);
    fm_against_exact(ctools_fm_cos_n, ce_cos, 1, 0);
    fm_against_exact(ctools_fm_sin_n, ce_sin, 1e12, 0); /* the C library beyond 1.5e6 */
    fm_against_exact(ctools_fm_atan_n, ce_atan, 1, 0);
    fm_against_exact(ctools_fm_expm1_n, ce_expm1, 1, 0);
    fm_against_exact(ctools_fm_ln1p_n, ce_ln1p, 1e-6, 0);
    fm_against_exact(ctools_fm_ln1m_n, ce_ln1m, 1e-6, 0);
    fm_against_exact(ctools_fm_sinh_n, ce_sinh, 1, 0);
    fm_against_exact(ctools_fm_cosh_n, ce_cosh, 1, 0);
    fm_against_exact(ctools_fm_sinh_n, ce_sinh, 1e-6, 708.5); /* the C library */

    /* the bits every platform, compiler and lane width must give */
    uint64_t hash = 1469598103934665603ULL;
    hash = fm_hash(ctools_fm_exp_n, 4e-4, hash);
    hash = fm_hash(ctools_fm_ln_n, 1, hash);
    hash = fm_hash(ctools_fm_log10_n, 1, hash);
    hash = fm_hash(ctools_fm_logit_n, 0.05, hash);
    hash = fm_hash(ctools_fm_invlogit_n, 4e-4, hash);
    hash = fm_hash(ctools_fm_sin_n, 1, hash);
    hash = fm_hash(ctools_fm_cos_n, 1, hash);
    hash = fm_hash(ctools_fm_atan_n, 1, hash);
    hash = fm_hash(ctools_fm_expm1_n, 4e-4, hash);
    hash = fm_hash(ctools_fm_ln1p_n, 1, hash);
    hash = fm_hash(ctools_fm_ln1m_n, 1, hash);
    hash = fm_hash(ctools_fm_sinh_n, 4e-4, hash);
    hash = fm_hash(ctools_fm_cosh_n, 4e-4, hash);
    if (hash != 0xe5b3f7263b23b0c9ULL)
    {
        fprintf(stderr, "fast math bits changed: hash %016llx\n", (unsigned long long)hash);
        abort();
    }

    /* edges: missing codes, domains, thresholds, signed zeros */
    static const double edge[] = {0,      -0.0,   M,      MA,     MB,          -709.0000001, -709,
                                  -708.5, -708,   708,    708.5,  709,         709.0000001,  -1,
                                  1,      -1 + 0x1p-53, 1 - 0x1p-53, 0x1p-1074, 0x1p-1022,  1.5e6,
                                  -1.5000001e6, 1e18, 1.0000001e18, -1e18,  8e307 * 2,   -8e307 * 2};
    enum
    {
        NE = sizeof(edge) / sizeof(*edge)
    };
    struct
    {
        fm_arr fast;
        double (*exact)(double, double);
    } fns[] = {{ctools_fm_exp_n, ce_exp},     {ctools_fm_ln_n, ce_ln},       {ctools_fm_log10_n, ce_log10},
               {ctools_fm_logit_n, ce_logit}, {ctools_fm_invlogit_n, ce_invlogit},
               {ctools_fm_sin_n, ce_sin},     {ctools_fm_cos_n, ce_cos},     {ctools_fm_atan_n, ce_atan},
               {ctools_fm_expm1_n, ce_expm1}, {ctools_fm_ln1p_n, ce_ln1p},   {ctools_fm_ln1m_n, ce_ln1m},
               {ctools_fm_sinh_n, ce_sinh},   {ctools_fm_cosh_n, ce_cosh}};
    for (size_t f = 0; f < sizeof(fns) / sizeof(*fns); f++)
    {
        double v[NE];
        fns[f].fast(v, edge, NE, M);
        for (int i = 0; i < NE; i++)
        {
            double e = fns[f].exact(edge[i], M);
            if ((v[i] >= M) != (e >= M) || (e >= M ? !same(v[i], e) : fm_ulps(v[i], e) > 2) ||
                (e == 0 && !same(v[i], e)))
            {
                fprintf(stderr, "fast function %zu at %a: %a, exact %a\n", f, edge[i], v[i], e);
                abort();
            }
        }
    }
    static const double ay[] = {0, -0.0, 0, -0.0, 1, -1, 0, -0.0, 1, M, 1e-310, -3, MA};
    static const double ax[] = {0, 0, -0.0, -0.0, 0, -0.0, 1, -1, -1, 1, -1e300, M, 2};
    double av[13];
    ctools_fm_atan2_n(av, ay, ax, 13, M);
    for (int i = 0; i < 13; i++)
    {
        double e = ce_atan2(ay[i], ax[i], M);
        assert((av[i] >= M) == (e >= M) && (e >= M ? same(av[i], e) : fm_ulps(av[i], e) <= 2));
        assert(e != 0 || same(av[i], e));
    }
    fm_lanes_agree();

    /* the evaluator: fast mode for the kernel functions only */
    ce_parser_init(&parser, nodes, CE_MAX_NODES, CE_GRAMMAR_GENERATE, "x s", "lit", NULL);
    parser.fast = 1;
    int root = ce_parse(&parser, "exp(x) + ln(x) * sin(x) - atan2(x, 2) + x^(1/2) + invcloglog(x)");
    assert(root >= 0);
    ce_scratch_free(&scratch);
    assert(!ce_scratch_init(&scratch, parser.count, 0));
    ce_rows r = {rows, ROWS, ROWS, NULL, NULL, NULL, NULL};
    assert(!ce_eval_tile(&parser, NULL, &r, &scratch));
    double fast[ROWS];
    memcpy(fast, ce_slot(&scratch, root), sizeof(fast));
    const double *exact =
        eval_num("exp(x) + ln(x) * sin(x) - atan2(x, 2) + x^(1/2) + invcloglog(x)", 0, NULL);
    for (int i = 0; i < ROWS; i++)
    {
        assert((fast[i] >= M) == (exact[i] >= M));
        assert(exact[i] >= M ? same(fast[i], exact[i]) : fm_ulps(fast[i], exact[i]) <= 8);
    }
    /* powers and invcloglog() stay exact */
    ce_parser_init(&parser, nodes, CE_MAX_NODES, CE_GRAMMAR_GENERATE, "x s", "lit", NULL);
    parser.fast = 1;
    root = ce_parse(&parser, "x^(1/2) + 2^x + invcloglog(x)");
    assert(root >= 0);
    ce_scratch_free(&scratch);
    assert(!ce_scratch_init(&scratch, parser.count, 0));
    assert(!ce_eval_tile(&parser, NULL, &r, &scratch));
    memcpy(fast, ce_slot(&scratch, root), sizeof(fast));
    exact = eval_num("x^(1/2) + 2^x + invcloglog(x)", 0, NULL);
    for (int i = 0; i < ROWS; i++)
        SAME(fast[i], exact[i]);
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
    stata_rng();
    stata_math();
    fast_math();
    puts("cgenerate expression kernels passed");
    return 0;
}
