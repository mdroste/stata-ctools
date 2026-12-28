/* Closed-grammar, failure and parallel partition contracts for production C. */
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "creplace/creplace_impl.c"

static ST_plugin api;
ST_plugin *_stata_ = &api;
enum
{
    ROWS = 400003
};
static double values[ROWS];
static unsigned char written[ROWS];
static int workers = 4, fail_write, fail_read, fail_readback, done, string_target;
static long long changes_count, missing_count;
static char string_original[2046];
static const char *expression = "y * 2 + 1", *condition = "", *storage = "double";
static const char *scalars = "";
static int cr_mock_nobs(void)
{
    return ROWS;
}
static int cr_mock_nvars(void)
{
    return 2;
}
static int cr_mock_first(void)
{
    return 1;
}
static ST_boolean cr_mock_is_string(int v)
{
    return string_target && v == 1;
}
static ST_boolean cr_mock_is_strl(int v)
{
    (void)v;
    return 0;
}
int ctools_get_max_threads(void)
{
    return workers;
}
/* Only the recognizer is under test. Dispatch to the separate "run" engine
 * would bypass the paths this harness exercises. */
ST_retcode cgenerate_replace(const char *type)
{
    (void)type;
    abort();
}
static int cr_mock_read(int var, int row, double *out)
{
    assert(row >= 1 && row <= ROWS && var >= 1 && var <= 2);
    if (row == fail_read)
        return 498;
    if (row == fail_readback && written[row - 1])
        return 499;
    *out = var == 1 ? values[row - 1] : (double)row;
    return 0;
}
static int cr_mock_write(int var, int row, double value)
{
    assert(var == 1 && row >= 1 && row <= ROWS);
    if (row == fail_write)
        return 459;
    /* A minimal host conversion model for testing the readback contract;
     * real Stata differential tests cover the unusual encodings themselves. */
    if (!strcmp(storage, "float") && value < api.missval)
        value = fabs(value) < 0x1p-127          ? 0
                : fabs(value) > 0x1.fffffep+126 ? api.missval
                                                : (double)(float)value;
    values[row - 1] = value;
    written[row - 1] = 1;
    return 0;
}
static int cr_mock_string_read(int var, int row, char *out)
{
    assert(var == 1 && row >= 1 && row <= ROWS);
    strcpy(out, string_original);
    return 0;
}
static int cr_mock_string_write(int var, int row, char *value)
{
    assert(var == 1 && row >= 1 && row <= ROWS);
    values[row - 1] = (double)strlen(value);
    return row == fail_write ? 459 : 0;
}
static int cr_mock_macro_read(char *name, char *buffer, int length)
{
    const char *value = "";
    if (!strcmp(name, "___cr_expr"))
        value = expression;
    else if (!strcmp(name, "___cr_if"))
        value = condition;
    else if (!strcmp(name, "___cr_vars"))
        value = "x y";
    else if (!strcmp(name, "___cr_scalars"))
        value = scalars;
    else if (!strcmp(name, "___cr_type"))
        value = storage;
    else if (!strcmp(name, "___cr_target"))
        value = "1";
    assert(strlen(value) < (size_t)length);
    strcpy(buffer, value);
    return 0;
}
static int cr_mock_scalar_read(char *name, double *out)
{
    assert(!strcmp(name, "literal"));
    *out = 0.1;
    return 0;
}
static int cr_mock_macro_write(char *name, char *value)
{
    if (!strcmp(name, "___cr_done"))
        done = atoi(value);
    if (!strcmp(name, "___cr_changes"))
        changes_count = atoll(value);
    if (!strcmp(name, "___cr_missing"))
        missing_count = atoll(value);
    return 0;
}
static void cr_mock_reset(void)
{
    memset(values, 0, sizeof(values));
    memset(written, 0, sizeof(written));
    done = fail_write = fail_read = fail_readback = 0;
    changes_count = missing_count = -1;
    string_target = 0;
    expression = "y * 2 + 1";
    condition = "";
    storage = "double";
    scalars = "";
}
int main(void)
{
    api.isstr = cr_mock_is_string;
    /* Operand orientation must select a stream without reassociation. */
    const char *fused[] = {"2+y", "17-y", "2*y", "17/y", "1+2*y",
                           "1+y*2", "2*y+1", "y*2+1"};
    for (size_t k = 0; k < sizeof(fused)/sizeof(*fused); k++) {
        cr_parser p;
        ce_node nodes[CR_NODES];
        ce_parser_init(&p, nodes, CR_NODES, CE_GRAMMAR_REPLACE, "x y", "", NULL);
        p.missing = 0x1p+1023;
        int root = ce_parse(&p, fused[k]);
        assert(!p.failed && cr_stream_plan(&p, root, 1).op >= 0);
    }
    api.nobs = api.nobs2 = cr_mock_nobs;
    api.nvars = cr_mock_nvars;
    api.nobs1 = cr_mock_first;
    api.isstr = cr_mock_is_string;
    api.isstrl = cr_mock_is_strl;
    api.sdata = cr_mock_string_read;
    api.sstore = cr_mock_string_write;
    api.safevdata = api.vdata = cr_mock_read;
    api.safestore = cr_mock_write;
    api.macuse = cr_mock_macro_read;
    api.scalaruse = cr_mock_scalar_read;
    api.macresave = cr_mock_macro_write;
    api.missval = 0x1p+1023;
    for (workers = 1; workers <= 4; workers *= 4)
    {
        cr_mock_reset();
        condition = "y > 11 & y <= 400000";
        assert(creplace_main("") == 0 && done);
        for (int i = 0; i < ROWS; i++)
            assert(values[i] == (i + 1 > 11 && i + 1 <= 400000 ? (i + 1) * 2 + 1 : 0));
    }
    const char *reject[] = {"x[_n-1]",     "runiform()",
                            "1.25",        "1e3",
                            "1.0X+000",    "9007199254740992",
                            "no_such_var", "y +",
                            "y ** 2",      "y^2",
                            "y;",          "(y",
                            ".aa",         "abs()",
                            "sqrt(y,1)",   "cond(y,1,2,3,4)",
                            "min(y,)",     "literal"};
    for (size_t k = 0; k < sizeof(reject) / sizeof(*reject); k++)
    {
        cr_mock_reset();
        expression = reject[k];
        assert(creplace_main("") == 0 && !done);
        for (int i = 0; i < ROWS; i++)
            assert(values[i] == 0);
    }
    cr_mock_reset();
    expression = ".z";
    assert(creplace_main("") == 0 && done);
    assert(values[0] == api.missval + 26 * 0x1p+1011);
    cr_mock_reset();
    expression = "y / 0";
    assert(creplace_main("") == 0 && done && values[0] == api.missval);
    cr_mock_reset();
    expression = "-17";
    storage = "byte";
    assert(creplace_main("") == 0 && done && values[0] == -17);
    cr_mock_reset();
    expression = "101";
    storage = "byte";
    assert(creplace_main("") == 0 && !done && values[0] == 0);
    cr_mock_reset();
    fail_write = 103;
    assert(creplace_main("") == 459 && !done);
    assert(values[102] == 0); /* checked write failure was not ignored */
    cr_mock_reset();
    assert(creplace_main("") == 0 && done); /* reuse after failure */
    cr_mock_reset();
    fail_read = 259; /* second tile */
    assert(creplace_main("") == 498 && !done && values[258] == 0);
    cr_mock_reset();
    expression = "sqrt(y)"; /* fused read failure */
    fail_read = 259;
    assert(creplace_main("") == 498 && !done && values[258] == 0);
    for (workers = 1; workers <= 4; workers *= 4)
    {
        cr_mock_reset();
        scalars = "literal";
        expression = "y * literal + literal";
        assert(creplace_main("") == 0 && done);
        for (int i = 0; i < ROWS; i++)
            assert(values[i] == (i + 1) * 0.1 + 0.1);
        cr_mock_reset();
        scalars = "literal";
        storage = "float";
        expression = "literal";
        assert(creplace_main("") == 0 && done && values[ROWS - 1] == (double)(float)0.1);
        cr_mock_reset();
        expression = "cond(inrange(y, 256, 514), min(max(-y, -500), -300), sqrt(abs(-y)))";
        assert(creplace_main("") == 0 && done);
        for (int i = 0; i < ROWS; i++)
        {
            double y = i + 1;
            double want = y >= 256 && y <= 514 ? fmin(fmax(-y, -500), -300) : sqrt(y);
            assert(values[i] == want);
        }
        const char *unary[] = {"abs(x)", "sqrt(x)", "floor(x)",  "ceil(x)",
                               "int(x)", "sign(x)", "missing(x)"};
        for (int k = 0; k < 7; k++)
        {
            cr_mock_reset();
            expression = unary[k];
            values[0] = -1.5;
            values[1] = api.missval + 26 * 0x1p+1011;
            double want[] = {1.5, api.missval, -2, -1, -1, -1, 0};
            double missing_want = k >= 2 && k <= 4 ? values[1] : k == 6 ? 1 : api.missval;
            assert(creplace_main("") == 0 && done);
            assert(values[0] == want[k] && values[1] == missing_want);
        }
    }
    cr_parser plan;
    ce_node plan_nodes[CR_NODES];
    ce_parser_init(&plan, plan_nodes, CR_NODES, CE_GRAMMAR_REPLACE, "x y", "", NULL);
    ce_parse(&plan, "x + x * x");
    assert(!plan.failed && plan.count == 3); /* one source read, two operations */
    cr_mock_reset();
    storage = "float";
    expression = "y / 3";
    assert(creplace_main("") == 0 && done && changes_count == ROWS);
    for (int i = 0; i < ROWS; i++)
        assert(values[i] == (double)(float)((i + 1) / 3.0));
    cr_mock_reset();
    storage = "float";
    expression = "x / 1000000000 / 1000000000 / 1000000000 / 1000000000 / 1000000000";
    values[258] = 1;
    assert(creplace_main("") == 0 && done && values[258] == 0 && changes_count == 1);
    assert(missing_count == 0);
    cr_mock_reset();
    storage = "float";
    expression = "x * 1000000000 * 1000000000 * 1000000000 * 1000000000 * 1000000000";
    values[258] = 1;
    fail_readback = 259;
    assert(creplace_main("") == 499 && !done && values[258] == api.missval);
    cr_mock_reset();
    expression = "0 == 2 < 3";
    assert(creplace_main("") == 0 && done && values[0] == 0);
    cr_mock_reset();
    expression = "x * 2";
    values[0] = 8e307;
    values[1] = -8e307;
    assert(creplace_main("") == 0 && done);
    assert(values[0] == 1.6e308 && values[1] == -1.6e308);
    char deep[256];
    memset(deep, '(', 100);
    deep[100] = '1';
    memset(deep + 101, ')', 100);
    deep[201] = 0;
    cr_mock_reset();
    expression = deep;
    assert(creplace_main("") == 0 && !done);
    cr_mock_reset();
    string_target = 1;
    storage = "str2045";
    memset(string_original, 'a', 2045);
    string_original[2045] = 0;
    expression = "\"new\"";
    assert(creplace_main("") == 0 && done);
    for (int i = 0; i < ROWS; i++)
        assert(values[i] == 3);
    cr_mock_reset();
    string_target = 1;
    storage = "str1";
    expression = "\"too wide\"";
    assert(creplace_main("") == 0 && !done && values[0] == 0);
    cr_mock_reset();
    string_target = 1;
    storage = "str2045";
    expression = "\"new\"";
    fail_write = 100;
    assert(creplace_main("") == 459 && !done);
    puts("creplace native contracts passed");
    return 0;
}
