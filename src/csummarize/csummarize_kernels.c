/*
 * csummarize_kernels.c
 *
 * csummarize's loops over the rows for each vector width, and the choice
 * between them at run time. They are written once, in
 * csummarize_kernels.inc, with GCC and clang vector extensions: 2 doubles
 * everywhere, 4 with AVX2 on x86 (ctools_fm_lanes). The number of running
 * sums does not depend on the width, so every width gives the same bits.
 *
 * Part of the ctools Stata plugin suite.
 */

#include "csummarize_internal.h"
#include "../ctools_fastmath.h"

#include <math.h>
#include <string.h>

#define CSK_L 2
#define CSK_ATTR
#include "csummarize_kernels.inc"
#undef CSK_L
#undef CSK_ATTR

#if defined(__x86_64__) || defined(_M_X64)
#define CSK_L 4
#define CSK_ATTR __attribute__((target("avx2")))
#include "csummarize_kernels.inc"
#undef CSK_L
#undef CSK_ATTR
#define CSK_CALL(name, ...)                                                                        \
    do                                                                                             \
    {                                                                                              \
        if (ctools_fm_lanes() == 4)                                                                \
            name##_4(__VA_ARGS__);                                                                 \
        else                                                                                       \
            name##_2(__VA_ARGS__);                                                                 \
    } while (0)
#else
#define CSK_CALL(name, ...) name##_2(__VA_ARGS__)
#endif

void cs_k_first_init(cs_first *a)
{
    memset(a, 0, sizeof(*a));
    for (int j = 0; j < CS_LANES; j++)
    {
        a->mn[j] = HUGE_VAL;
        a->mx[j] = -HUGE_VAL;
    }
}

void cs_k_first(const double *x, const double *w, size_t n, double miss, cs_first *a)
{
    if (w)
        CSK_CALL(csk_first_weighted, x, w, n, miss, a);
    else
        CSK_CALL(csk_first_plain, x, w, n, miss, a);
}

void cs_k_square(const double *x, const double *w, size_t n, double miss, double mean,
                 cs_second *a)
{
    if (w)
        CSK_CALL(csk_square_weighted, x, w, n, miss, mean, a);
    else
        CSK_CALL(csk_square_plain, x, w, n, miss, mean, a);
}

void cs_k_moments(const double *x, const double *w, size_t n, double miss, double mean,
                  cs_second *a)
{
    if (w)
        CSK_CALL(csk_moments_weighted, x, w, n, miss, mean, a);
    else
        CSK_CALL(csk_moments_plain, x, w, n, miss, mean, a);
}

dd_real cs_k_fold(dd_real t, const double *s, const double *c)
{
    for (int j = 0; j < CS_LANES; j++)
        t = dd_add_d(t, s[j]);
    for (int j = 0; j < CS_LANES; j++)
        t = dd_add_d(t, c[j]);
    return t;
}
