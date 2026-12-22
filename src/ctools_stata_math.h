/*
    ctools_stata_math.h
    The C library functions Stata itself calls for exp(), ln(), the
    trigonometric and hyperbolic functions and its random-number functions,
    so that expressions evaluated in C (ctools_expr.h, ctools_stata_rng.h)
    give Stata's results bit for bit

    Stata evaluates these functions with the platform's C library: its
    macOS binary imports exp, log, expm1, log1p, sin, cos, atan, atan2, sinh
    and cosh from the system library, and its results match that library on
    both arm64 and x86_64 (tests/stata/commands/cgenerate/numerics.do). A
    plugin runs in Stata's process, so it can call the very functions Stata
    calls:

    - macOS: the system library, shared with Stata (checked against Stata).
    - Linux: the plugin links libm dynamically, so its calls resolve to the
      process's libm, the one Stata's binary imports; a function counts as
      Stata's when the Stata executable (or a loaded object whose name
      contains "stata") lists it as an undefined dynamic symbol.
    - Windows: the plugin's own C library (MinGW) is not Stata's; a function
      counts as Stata's when the Stata executable imports it from the
      Universal or Microsoft C runtime, and the plugin then calls it through
      the address in Stata's import table.

    Anything not found stays unavailable, and the statements that need it
    run Stata's own command. Linux and Windows have not been compared with
    Stata directly: the identity rests on calling the same functions.

    License: MIT
*/

#ifndef CTOOLS_STATA_MATH_H
#define CTOOLS_STATA_MATH_H

#include <math.h>

enum
{
    CTOOLS_M_EXP = 1u << 0,
    CTOOLS_M_LOG = 1u << 1,
    CTOOLS_M_EXPM1 = 1u << 2,
    CTOOLS_M_LOG1P = 1u << 3,
    CTOOLS_M_SIN = 1u << 4,
    CTOOLS_M_COS = 1u << 5,
    CTOOLS_M_ATAN = 1u << 6,
    CTOOLS_M_ATAN2 = 1u << 7,
    CTOOLS_M_SINH = 1u << 8,
    CTOOLS_M_COSH = 1u << 9
};

/* Whether every function in mask is the one Stata calls. The first call
 * looks (on the calling thread; later calls only read the result).
 * Defining CTOOLS_STATA_MATH_ALL makes every function available (tests). */
int ctools_stata_math_have(unsigned mask);

/* (internal, for tests) The CTOOLS_M_* functions a loaded PE32+ image
 * imports by name from a Microsoft C runtime; slot[k] gets the address in
 * the import slot of the function of bit k. */
unsigned ctools_stata_math_pe_imports(const unsigned char *base, void **slot);

#if defined(_WIN32)
typedef double (*ctools_math1)(double);
typedef double (*ctools_math2)(double, double);
extern ctools_math1 ctools_m_exp, ctools_m_log, ctools_m_expm1, ctools_m_log1p, ctools_m_sin,
    ctools_m_cos, ctools_m_atan, ctools_m_sinh, ctools_m_cosh;
extern ctools_math2 ctools_m_atan2;
#define CTOOLS_EXP(x) ctools_m_exp(x)
#define CTOOLS_LOG(x) ctools_m_log(x)
#define CTOOLS_EXPM1(x) ctools_m_expm1(x)
#define CTOOLS_LOG1P(x) ctools_m_log1p(x)
#define CTOOLS_SIN(x) ctools_m_sin(x)
#define CTOOLS_COS(x) ctools_m_cos(x)
#define CTOOLS_ATAN(x) ctools_m_atan(x)
#define CTOOLS_ATAN2(y, x) ctools_m_atan2((y), (x))
#define CTOOLS_SINH(x) ctools_m_sinh(x)
#define CTOOLS_COSH(x) ctools_m_cosh(x)
#else
#define CTOOLS_EXP(x) exp(x)
#define CTOOLS_LOG(x) log(x)
#define CTOOLS_EXPM1(x) expm1(x)
#define CTOOLS_LOG1P(x) log1p(x)
#define CTOOLS_SIN(x) sin(x)
#define CTOOLS_COS(x) cos(x)
#define CTOOLS_ATAN(x) atan(x)
#define CTOOLS_ATAN2(y, x) atan2((y), (x))
#define CTOOLS_SINH(x) sinh(x)
#define CTOOLS_COSH(x) cosh(x)
#endif

#endif /* CTOOLS_STATA_MATH_H */
