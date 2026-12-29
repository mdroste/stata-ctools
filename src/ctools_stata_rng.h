/*
    ctools_stata_rng.h
    Stata's default random-number generator in C: the 64-bit Mersenne
    Twister (mt64) with its c(rngstate) text, and the draws of runiform(),
    runiform(a,b), runiformint(a,b), rnormal(), rexponential() and
    rlogistic(), each the value and the number of uniforms Stata's own
    function takes. (ctools_rng.h is ctools' own xoshiro stream for
    bootstraps and sampling; it has nothing to do with Stata's.)

    mt64 is the reference MT19937-64 generator and runiform() its
    genrand64_real3 conversion, ((x >> 12) + 0.5) / 2^52. c(rngstate) is
    "XAA", the 312 state words in 16 lowercase hex digits each, "0001",
    "0000", the index of the next word in 4 hex digits, and a check of 4 hex
    digits: the unsigned 32-bit hash h = 31 h + c over the 5,007 characters
    before it, modulo 20,009. A plugin reads the state from a local the ado
    file set to c(rngstate), draws, and writes the new state back for set
    rngstate.

    rnormal() is Stata's rectangle-wedge-tail method (Marsaglia, MacLaren and
    Bray; Knuth, TAOCP 3.4.1, Algorithm M): the first uniform gives the sign,
    the second one of 64 alias slots, the third the position, and a wedge or
    the tail takes further pairs. The tables in ctools_stata_rng.c were
    measured from Stata's own results with c(rngstate) set to chosen
    uniforms. tests/stata/commands/cgenerate/random.do compares every draw
    and the final state with generate; tests/c/commands/cgenerate_kernels.c
    pins values without Stata.

    rnormal(), rexponential() and rlogistic() call log and expm1 through
    ctools_stata_math.h (the functions Stata itself calls) and sqrt (exact
    in IEEE arithmetic); the expression parser accepts them only where those
    are found. runiform() and runiformint() are integer and IEEE arithmetic.

    License: MIT
*/

#ifndef CTOOLS_STATA_RNG_H
#define CTOOLS_STATA_RNG_H

#include <stdint.h>

#define CTOOLS_MT64_WORDS 312
#define CTOOLS_RNGSTATE_LEN 5011 /* characters of an mt64 c(rngstate) */

typedef struct
{
    uint64_t mt[CTOOLS_MT64_WORDS];
    int mti; /* next word; CTOOLS_MT64_WORDS: regenerate first */
    /* the words tempered, made with mt by ctools_mt64_refill and kept with
     * it (ctools_mt64_parse tempers a state it reads) */
    uint64_t out[CTOOLS_MT64_WORDS];
} ctools_mt64;

/* 0, or -1 when text is not a valid mt64 state (another generator, a bad
 * check, a wrong length). */
int ctools_mt64_parse(ctools_mt64 *g, const char *text);

/* The c(rngstate) text of g: CTOOLS_RNGSTATE_LEN characters and a NUL. */
void ctools_mt64_format(const ctools_mt64 *g, char *out);

/* Refill the 312 words and their tempered outputs; mti becomes 0. */
void ctools_mt64_refill(ctools_mt64 *g);

static inline uint64_t ctools_mt64_next(ctools_mt64 *g)
{
    if (g->mti >= CTOOLS_MT64_WORDS)
        ctools_mt64_refill(g);
    return g->out[g->mti++];
}

/* runiform(): never 0 or 1. */
static inline double ctools_mt64_uniform(ctools_mt64 *g)
{
    return ((double)(ctools_mt64_next(g) >> 12) + 0.5) * 0x1p-52;
}

/* The functions of the Stata expression grammar, with their arguments. */
enum
{
    CTOOLS_SRNG_UNIFORM,     /* runiform() */
    CTOOLS_SRNG_UNIFORM2,    /* runiform(a, b) */
    CTOOLS_SRNG_UNIFORMINT,  /* runiformint(a, b) */
    CTOOLS_SRNG_NORMAL,      /* rnormal() */
    CTOOLS_SRNG_NORMAL1,     /* rnormal(m) */
    CTOOLS_SRNG_NORMAL2,     /* rnormal(m, s) */
    CTOOLS_SRNG_EXPONENTIAL, /* rexponential(b) */
    CTOOLS_SRNG_LOGISTIC,    /* rlogistic() */
    CTOOLS_SRNG_LOGISTIC1,   /* rlogistic(s) */
    CTOOLS_SRNG_LOGISTIC2,   /* rlogistic(m, s) */
    CTOOLS_SRNG_KINDS
};

/* Stata's standard normal deviate. */
double ctools_srng_normal(ctools_mt64 *g);

/* One value of the function, drawing exactly what Stata's function draws:
 * nothing when it returns missing or a constant for its arguments, which
 * for every kind but runiformint() is a missing argument, a nonpositive
 * scale (rnormal() takes s = 0) or b - a < 2^-51; rnormal() and rlogistic()
 * return m untouched for a scale below the smallest normal double (and
 * rnormal() takes a scale within 2^-42 of 1 as 1), and
 * runiformint() floor(b) when the floors are equal (and missing when b's is
 * smaller or a bound lies beyond 2^53). An infinite result is
 * missing. m is the system missing value; arguments the kind does not take
 * are ignored. */
double ctools_srng_draw(ctools_mt64 *g, int kind, double a, double b, double m);

/* n values of one call with the same arguments, as n calls of
 * ctools_srng_draw; faster for runiform() and rnormal(). */
void ctools_srng_fill(ctools_mt64 *g, int kind, double a, double b, double m, double *out, int n);

/* Same draws and final state, with independent transforms on workers. */
void ctools_srng_fill_parallel(ctools_mt64 *g, int kind, double a, double b, double m,
                               double *out, int n, int workers);

/* rnormal() of each kind: whether it draws for these arguments (otherwise
 * ctools_srng_draw gives its value), and its value for deviate z. */
int ctools_srng_normal_draws(int kind, double a, double b, double m);
double ctools_srng_normal_scale(int kind, double a, double b, double z, double m);

#endif /* CTOOLS_STATA_RNG_H */
