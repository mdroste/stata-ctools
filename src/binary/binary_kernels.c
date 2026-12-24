/*
 * binary_kernels.c
 *
 * The binary-response engine's inner loops for each vector width, and the
 * choice between them at run time (binary_kernels.h). The loops are written
 * once, in binary_kernels.inc, on the elementary functions of
 * ctools_fastmath_kernels.inc.
 *
 * Part of the ctools Stata plugin suite.
 */

#include "binary_kernels.h"
#include "binary_model.h"
#include "../ctools_fastmath.h"

#include <stdint.h>
#include <string.h>

#include "../ctools_fastmath_tables.inc"

#define FM_KERNELS_ONLY
#define FM_L 2
#define FM_ATTR
#include "../ctools_fastmath_kernels.inc"
#include "binary_kernels.inc"
#include "../ctools_fastmath_undef.inc"
#undef FM_L
#undef FM_ATTR

#if defined(__x86_64__) || defined(_M_X64)
#define FM_L 4
#define FM_ATTR __attribute__((target("avx2")))
#include "../ctools_fastmath_kernels.inc"
#include "binary_kernels.inc"
#include "../ctools_fastmath_undef.inc"
#undef FM_L
#undef FM_ATTR
#define BIN_KERNEL(name, ...)                                                                      \
    do                                                                                             \
    {                                                                                              \
        if (ctools_fm_lanes() == 4)                                                                \
            name##_4(__VA_ARGS__);                                                                 \
        else                                                                                       \
            name##_2(__VA_ARGS__);                                                                 \
    } while (0)
#else
#define BIN_KERNEL(name, ...) name##_2(__VA_ARGS__)
#endif

void bin_k_rows(int link, ST_int n, const ST_double *xb, const ST_double *y, const ST_double *w,
                ST_double *s, ST_double *h, ST_double ll[2], bin_zrange *zr)
{
    if (link == BIN_PROBIT)
        BIN_KERNEL(bin_rows_probit, n, xb, y, w, s, h, ll, zr);
    else
        BIN_KERNEL(bin_rows_logit, n, xb, y, w, s, h, ll, zr);
}

void bin_k_probit(ST_double z, ST_double *lnphi, ST_double *mills)
{
    BIN_KERNEL(bin_probit_value, z, lnphi, mills);
}

void bin_k_syrk(const ST_double *const *c, ST_int p, ST_int n, const ST_double *h, ST_double *hx,
                ST_double *acc)
{
    BIN_KERNEL(bin_syrk, c, p, n, h, hx, acc);
}

void bin_k_gemv(const ST_double *const *c, ST_int p, ST_int n, const ST_double *s, ST_double *acc)
{
    BIN_KERNEL(bin_gemv, c, p, n, s, acc);
}

void bin_k_dots(const ST_double *l0, const ST_double *l1, const ST_double *const r[4], ST_int n,
                ST_double a[4], ST_double b[4])
{
    BIN_KERNEL(bin_dots, l0, l1, r, n, a, b);
}
