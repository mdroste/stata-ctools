/*
    ctools_expr.h
    Stata expressions evaluated in C: the closed grammar that creplace and
    cgenerate recognize, and Stata's own semantics for each operator and
    function

    A parser turns the text of a Stata expression into a list of nodes in
    topological order (children before parents). Nothing is evaluated while
    parsing, and anything outside the grammar fails the parse, so a caller can
    refuse before it writes and leave the statement to Stata. The tile
    evaluator then computes the nodes for up to CE_TILE observations at a
    time, node by node, reading each source variable once per tile through the
    Stata Plugin Interface. Observation numbers are one-based SPI rows, and
    variable numbers are one-based positions in the plugin varlist.

    Every function below reproduces Stata's result bit for bit, including the
    sign of zero, extended missing values and finite values at or above
    missing (Stata keeps the raw result of +, -, * and / when it is finite).
    That is exact mode. In fast mode (ce_parser.fast) the evaluator computes
    exp(), ln(), log10(), logit(), invlogit(), sin(), cos(), atan(),
    atan2(), sinh(), cosh(), ln1p(), ln1m() and expm1() with
    ctools_fastmath.h instead of the C library: the same semantics and
    missing values, within 2 ulp. Powers, invcloglog() and the random-number
    functions (with their arguments) stay exact.
    tests/c/commands/cgenerate_kernels.c pins these definitions without Stata;
    tests/stata/commands/cgenerate/ and creplace/ compare them with Stata.

    Grammar (CE_GRAMMAR_REPLACE is the original creplace subset):
      numbers (integers; decimal literals arrive as bound scalars), . .a-.z,
      variables, _n, _N, ( ), unary - and !, + - * / and comparisons, & |,
      abs sqrt floor ceil int sign missing min max inrange cond.
    CE_GRAMMAR_GENERATE adds ^, _pi, x[exp] subscripts, sum(), round(), mod(),
      exp(), ln()/log(), log10(), logit(), invlogit(), sin(), cos(), atan(),
      atan2(), sinh(), cosh(), ln1p()/log1p(), ln1m()/log1m(), expm1(),
      invcloglog(), inlist(), the
      random-number functions runiform(), runiform(a,b), runiformint(a,b),
      rnormal() with 0-2 arguments, rexponential(b) and rlogistic() with 0-2
      arguments (arguments without random draws or sum(); the caller draws,
      ctools_stata_rng.h), and string
      values: "literals", str# variables, +, comparisons, substr(), strlen()/
      length(), upper()/strupper(), lower()/strlower(), trim()/strtrim(),
      ltrim()/strltrim(), rtrim()/strrtrim(), strpos(), and string arguments
      of missing(), inlist() and cond().

    Precedence, lowest first, as Stata evaluates it (operator.sthlp gives
    / and *, and - and +, distinct levels): | & == >= <= < > != + - * /,
    then unary - and !, then ^ (left associative; a unary - or ! after ^
    applies to the next operand only, so 2^-1^2 is (2^-1)^2 and -2^2 is -4).

    License: MIT
*/

#ifndef CTOOLS_EXPR_H
#define CTOOLS_EXPR_H

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include "stplugin.h"
#include "ctools_config.h"
#include "ctools_stata_math.h"

#define CE_TILE 256
#define CE_MAX_NODES 512
#define CE_MAX_SUMS 5 /* generate gives r(130) for a sixth sum() */
#define CE_MAX_RANDS 16
#define CE_STR_MAX 2045 /* longest str#; longer results need a strL */

/* Node operations. Leaves first; keep the ranges creplace's fused kernels
 * test (CE_ADD..CE_DIV, CE_ABS..CE_MISSING) contiguous. */
enum
{
    CE_CONST,
    CE_VAR,
    CE_ROW,
    CE_N,
    CE_NEG,
    CE_NOT,
    CE_ADD,
    CE_SUB,
    CE_MUL,
    CE_DIV,
    CE_EQ,
    CE_NE,
    CE_LT,
    CE_LE,
    CE_GT,
    CE_GE,
    CE_AND,
    CE_OR,
    CE_ABS,
    CE_SQRT,
    CE_FLOOR,
    CE_CEIL,
    CE_INT,
    CE_SIGN,
    CE_MISSING,
    CE_MIN,
    CE_MAX,
    CE_INRANGE,
    CE_COND,
    /* generate grammar */
    CE_POW,
    CE_EXP,
    CE_LN,
    CE_LOG10,
    CE_ROUND,
    CE_ROUND2,
    CE_MOD,
    CE_LOGIT,
    CE_INVLOGIT,
    CE_SIN,
    CE_COS,
    CE_ATAN,
    CE_ATAN2,
    CE_SINH,
    CE_COSH,
    CE_LN1P,
    CE_LN1M,
    CE_EXPM1,
    CE_INVCLOGLOG,
    CE_LAG,  /* a: variable, b: index node, d: earlier CE_VAR node or -1 */
    CE_SUM,  /* a: argument node, value: slot of the running-sum buffer */
    CE_RAND, /* a, b: arguments (d of them), c: CTOOLS_SRNG_* kind, value: slot
                of the draw buffer */
    /* string-valued */
    CE_SCONST, /* text, len */
    CE_SVAR,   /* a: variable */
    CE_SLAG,   /* a: variable, b: index node */
    CE_SCAT,
    CE_SUBSTR, /* a: string, b: start, c: length */
    CE_UPPER,
    CE_LOWER,
    CE_TRIM,
    CE_LTRIM,
    CE_RTRIM,
    CE_SCOND, /* a: condition, b, c (, d: missing condition) */
    /* numeric results of strings */
    CE_SEQ,
    CE_SNE,
    CE_SLT,
    CE_SLE,
    CE_SGT,
    CE_SGE,
    CE_STRLEN,
    CE_STRPOS,
    CE_SMISSING,
    CE_OP_COUNT
};

enum
{
    CE_GRAMMAR_REPLACE = 0,
    CE_GRAMMAR_GENERATE = 1
};

typedef struct
{
    int op, a, b, c, d;
    int is_str;
    int has_sum;  /* the subtree contains sum() */
    int has_rand; /* the subtree contains a random-number function */
    double value;
    const char *text; /* CE_SCONST: points into the parsed text */
    int len;
} ce_node;

/* A string value: not NUL-terminated, valid until the tile's arena resets. */
typedef struct
{
    const char *s;
    int len;
} ce_str;

typedef struct
{
    const char *p, *vars, *scalars;
    /* generate grammar: the text of each decimal, exponent or long integer
     * literal, in the order of the scalars Stata bound them to */
    const char *literals;
    const int *strw; /* string width of each plugin variable, or NULL */
    ce_node *nodes;
    int count, capacity, failed, depth, max_depth;
    int grammar;
    double missing;
    /* What the expression needs from its observation context. */
    int uses_rows; /* _n, _N, subscripts or sum(): by-groups matter */
    int nsum;
    int sums[CE_MAX_SUMS]; /* node index of each sum() */
    int nrand;
    int rands[CE_MAX_RANDS]; /* node index of each random-number call, in
                                the order Stata draws them in one observation:
                                operands left to right, a function's
                                arguments last to first */
    int has_strings;
    /* Math mode, set by the caller before ce_parse: 0 for exact (the C
     * library functions Stata itself calls, ctools_stata_math.h), 1 for fast
     * (ctools_fastmath.h; no check of Stata's imports is needed). */
    int fast;
} ce_parser;

/* Parse one expression. nodes has room for capacity entries; returns the root
 * node index, or -1 when the text is outside the grammar (p->failed set).
 * vars lists the plugin varlist names in order (abbreviations are not
 * resolved); scalars lists bound literal scalars, read once with SF_scal_use
 * on the calling thread. The replace grammar finds them by name (creplace
 * rewrites each literal to its scalar); the generate grammar finds a
 * literal's text in p->literals, set after ce_parser_init, and reads the
 * scalar in the same position. Several expressions may share one parser and node
 * list: call ce_parse once for each. */
void ce_parser_init(ce_parser *p, ce_node *nodes, int capacity, int grammar, const char *vars,
                    const char *scalars, const int *strw);
int ce_parse(ce_parser *p, const char *text);
/* The node that reads plugin variable v (added when no expression has named
 * it), or -1 when the node list is full. */
int ce_variable(ce_parser *p, int v);
/* The text of a function name of the generate grammar, for callers that scan
 * a statement before parsing it: 1 when ce_parse may accept it. */
int ce_known_function(const char *name, size_t len);
/* Bounds the parse can prove: 1 when every value of a numeric node is a
 * whole number in [lo, hi] or a missing code; the longest string a string
 * node can give (CE_STR_MAX + 1 when unknown; widths from p->strw). */
int ce_whole_within(const ce_parser *p, int node, double lo, double hi);
int ce_string_bound(const ce_parser *p, int node);

/* Observation context of one tile. rows holds count one-based observations
 * in increasing order. nobs is _N. With by-groups, gstart[i] is the
 * zero-based first row of row i's group and gsize[i] its size; without, both
 * are NULL. sums[k][i] is the running sum of sum() k at row i. draws[k][row
 * - 1] is the value random-number call k drew for observation row (the
 * caller draws them in Stata's order before evaluating). */
typedef struct
{
    const int *rows;
    int count, nobs;
    const int *gstart, *gsize;
    double *const *sums;
    double *const *draws;
} ce_rows;

/* Per-worker scratch: one tile of every node, and an arena of blocks for
 * the strings of one tile (rewound, not freed, at every tile; a block never
 * moves, so a ce_str stays valid until the rewind). */
typedef struct ce_block
{
    struct ce_block *next;
    size_t cap, used;
    char data[];
} ce_block;

/* Where one worker's time goes, for verbose. ce_lap() adds the time since
 * the last lap to one kind of work. ce_eval_tile laps when it changes between
 * reading variables and computing; the caller laps its own steps. */
enum
{
    CE_TIME_LOAD,
    CE_TIME_EVAL,
    CE_TIME_STORE,
    CE_TIME_SUM,
    CE_TIME_DRAW,
    CE_TIMES
};
typedef struct
{
    double (*now)(void); /* monotonic seconds */
    double last, spent[CE_TIMES];
} ce_clock;

static inline void ce_lap(ce_clock *c, int kind)
{
    if (!c)
        return;
    double now = c->now();
    c->spent[kind] += now - c->last;
    c->last = now;
}

typedef struct
{
    double *num; /* nodes * CE_TILE values */
    ce_str *str; /* nodes * CE_TILE values, or NULL without strings */
    ce_block *head, *cur;
    int nodes;
    ce_clock *clock; /* NULL unless the caller times its workers */
} ce_scratch;

/* 0, or 920 when the scratch cannot be allocated. ce_scratch_free is
 * idempotent. ce_arena_rewind makes the arena's memory available again. */
int ce_scratch_init(ce_scratch *s, int nodes, int with_strings);
void ce_scratch_free(ce_scratch *s);
void ce_arena_rewind(ce_scratch *s);
static inline double *ce_slot(const ce_scratch *s, int node) { return s->num + (size_t)node * CE_TILE; }
static inline ce_str *ce_sslot(const ce_scratch *s, int node) { return s->str + (size_t)node * CE_TILE; }

/* Evaluate the nodes flagged in need (all nodes when NULL), in order, for one
 * tile; the caller rewinds the arena between tiles. Returns 0, an SPI error
 * code, or 920 when the string arena cannot grow. */
int ce_eval_tile(const ce_parser *p, const unsigned char *need, const ce_rows *r, ce_scratch *s);

/* need[k] = 1 for every node reachable from root; descent stops below
 * sum() nodes when stop_at_sum is set (their values come from a buffer) and
 * always below random-number calls (their values come from draws; mark
 * their arguments for the pass that draws). */
void ce_mark_needed(const ce_parser *p, int root, unsigned char *need, int stop_at_sum);

/* 1 when exact mode can evaluate every node flagged in need: Stata's own C
 * library functions were found for all of them. ce_parse checks this itself
 * unless fast is set, so ask before evaluating a fast parse in exact mode. */
int ce_exact_available(const ce_parser *p, const unsigned char *need);

/* ---------------------------------------------------------------------------
 * Stata's scalar semantics. m is the system missing value (SV_missval);
 * anything at or above it is missing.
 * ------------------------------------------------------------------------- */

#define CE_LN10 0x1.26bb1bbb55516p+1 /* log(10.0) */

/* Stata turns infinite results into missing but keeps finite values beyond
 * missing (8e307 * 2 stays 1.6e308). One exception is not reproduced: a
 * quotient that overflows to minus infinity stays -infinity inside Stata's
 * expression (missing((-5/z) + 1) is 0 there) and becomes missing only when
 * stored; here it is missing at once. */
static CTOOLS_INLINE double ce_finite(double v, double m) { return isfinite(v) ? v : m; }
static CTOOLS_INLINE double ce_add(double a, double b, double m)
{
    return a >= m || b >= m ? m : ce_finite(a + b, m);
}
static CTOOLS_INLINE double ce_sub(double a, double b, double m)
{
    return a >= m || b >= m ? m : ce_finite(a - b, m);
}
static CTOOLS_INLINE double ce_mul(double a, double b, double m)
{
    return a >= m || b >= m ? m : ce_finite(a * b, m);
}
static CTOOLS_INLINE double ce_div(double a, double b, double m)
{
    return a >= m || b >= m || b == 0 ? m : ce_finite(a / b, m);
}
static CTOOLS_INLINE double ce_neg(double a, double m) { return a >= m ? m : -a; }
/* abs(-0) is -0 and sign(-0) is -0 in Stata. */
static CTOOLS_INLINE double ce_abs(double a, double m) { return a >= m ? m : a < 0 ? -a : a; }
static CTOOLS_INLINE double ce_sign(double a, double m)
{
    return a >= m ? m : a > 0 ? 1 : a < 0 ? -1 : a;
}
static CTOOLS_INLINE double ce_sqrt(double a, double m) { return a < 0 || a >= m ? m : sqrt(a); }
/* int() keeps the sign of an exact zero but truncates -0.3 to +0. Missing
 * values pass through floor, ceil and int unchanged. */
static CTOOLS_INLINE double ce_int(double a)
{
    double t = trunc(a);
    return t == 0 && a != 0 ? 0.0 : t;
}
/* min()/max() ignore missing arguments, return . when all are missing, and
 * keep the first argument unless a later one is strictly smaller (larger). */
static CTOOLS_INLINE double ce_min(double a, double b, double m)
{
    return a >= m ? (b >= m ? m : b) : b >= m ? a : b < a ? b : a;
}
static CTOOLS_INLINE double ce_max(double a, double b, double m)
{
    return a >= m ? (b >= m ? m : b) : b >= m ? a : b > a ? b : a;
}
static CTOOLS_INLINE double ce_inrange(double z, double a, double b, double m)
{
    return z < m && (a >= m || a <= z) && (b >= m || z <= b);
}
/* The C library calls are Stata's own (ctools_stata_math.h): CTOOLS_EXP and
 * friends. exp() is 0 below -709 and missing above 709. */
static CTOOLS_INLINE double ce_exp_raw(double a, double m)
{
    return a < -709 ? 0 : a > 709 ? m : CTOOLS_EXP(a);
}
static CTOOLS_INLINE double ce_exp(double a, double m) { return a >= m ? m : ce_exp_raw(a, m); }
static CTOOLS_INLINE double ce_ln(double a, double m) { return a <= 0 || a >= m ? m : CTOOLS_LOG(a); }
static CTOOLS_INLINE double ce_log10(double a, double m)
{
    return a <= 0 || a >= m ? m : CTOOLS_LOG(a) / CE_LN10;
}
/* Library results at or above missing (overflow) are missing. */
static CTOOLS_INLINE double ce_below(double r, double m) { return r < m && r > -m ? r : m; }
/* sin() and cos() take |x| <= 1e18; sinh() and cosh() are missing below
 * -709 (not above 709: there only for an overflowing result). */
static CTOOLS_INLINE double ce_sin(double a, double m)
{
    return a >= m || a > 1e18 || a < -1e18 ? m : CTOOLS_SIN(a);
}
static CTOOLS_INLINE double ce_cos(double a, double m)
{
    return a >= m || a > 1e18 || a < -1e18 ? m : CTOOLS_COS(a);
}
static CTOOLS_INLINE double ce_atan(double a, double m) { return a >= m ? m : CTOOLS_ATAN(a); }
static CTOOLS_INLINE double ce_atan2(double y, double x, double m)
{
    return y >= m || x >= m ? m : CTOOLS_ATAN2(y, x);
}
static CTOOLS_INLINE double ce_sinh(double a, double m)
{
    return a >= m || a < -709 ? m : ce_below(CTOOLS_SINH(a), m);
}
static CTOOLS_INLINE double ce_cosh(double a, double m)
{
    return a >= m || a < -709 ? m : ce_below(CTOOLS_COSH(a), m);
}
static CTOOLS_INLINE double ce_expm1(double a, double m)
{
    return a >= m ? m : ce_below(CTOOLS_EXPM1(a), m);
}
static CTOOLS_INLINE double ce_ln1p(double a, double m)
{
    return a <= -1 || a >= m ? m : CTOOLS_LOG1P(a);
}
static CTOOLS_INLINE double ce_ln1m(double a, double m)
{
    return a >= 1 ? m : CTOOLS_LOG1P(-a);
}
/* invcloglog(x) = 1 - exp(-exp(x)), each exp() Stata's. */
static CTOOLS_INLINE double ce_invcloglog(double a, double m)
{
    return a >= m || a > 709 ? m : 1 - ce_exp_raw(-ce_exp_raw(a, m), m);
}
static CTOOLS_INLINE double ce_round1(double a, double m) { return a >= m ? a : floor(a + .5); }
static CTOOLS_INLINE double ce_round2(double x, double y, double m)
{
    return y >= m ? m : x >= m ? x : y == 0 ? x : ce_finite(y * floor(x / y + .5), m);
}
static CTOOLS_INLINE double ce_mod(double x, double y, double m)
{
    if (x >= m || y >= m || y <= 0)
        return m;
    double r = x - y * floor(x / y);
    if (r < 0)
        r += y;
    return ce_finite(r, m);
}
static CTOOLS_INLINE double ce_logit(double p, double m)
{
    return p <= 0 || p >= 1 || p >= m ? m : CTOOLS_LOG(p / (1 - p));
}
static CTOOLS_INLINE double ce_invlogit(double x, double m)
{
    if (x >= m)
        return m;
    if (x >= 0)
        return 1 / (1 + ce_exp_raw(-x, m));
    double e = ce_exp_raw(x, m);
    return e / (1 + e);
}
/* x^y: integer exponents up to 64 in magnitude multiply term by term (by
 * 1/x for negative ones); others are exp(y*ln|x|) through Stata's exp(),
 * negative for an odd integer exponent of a negative base. A zero base gives
 * +0, 1 or missing; results at or above missing become missing. */
static inline double ce_pow(double x, double y, double m)
{
    if (x >= m || y >= m)
        return m;
    if (x == 0)
        return y > 0 ? 0.0 : y == 0 ? 1.0 : m;
    double r;
    if (y == floor(y) && fabs(y) <= 64)
    {
        int n = (int)y;
        r = 1;
        if (n >= 0)
            for (int i = 0; i < n; i++)
                r *= x;
        else
        {
            double q = 1 / x;
            for (int i = 0; i < -n; i++)
                r *= q;
        }
    }
    else if (x < 0)
    {
        if (y != floor(y))
            return m;
        double a = ce_exp_raw(y * CTOOLS_LOG(-x), m);
        if (a >= m)
            return m;
        r = fmod(y, 2) != 0 ? -a : a;
    }
    else
        r = ce_exp_raw(y * CTOOLS_LOG(x), m);
    return isfinite(r) && r < m ? r : m;
}

#endif /* CTOOLS_EXPR_H */
