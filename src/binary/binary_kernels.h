/*
 * binary_kernels.h
 *
 * The inner loops of the binary-response engine (binary_model.c): the
 * observation terms of the logit and probit likelihoods, and the sums of
 * products behind gradients, Hessians and factorizations.
 *
 * Every function works on 2 values at a time (NEON or SSE2), or 4 on x86
 * CPUs with AVX2 (ctools_fm_lanes(), whose CTOOLS_FASTMATH_ISA setting
 * applies here too). Each sum runs over BIN_CHAINS interleaved chains (row
 * i feeds chain i mod BIN_CHAINS) whatever the vector width, and no step
 * uses fused multiply-add, so every CPU computes the same bits. The build
 * forbids the compiler to reorder floating-point sums, so a plain loop
 * would run one value at a time.
 *
 * Part of the ctools Stata plugin suite.
 */

#ifndef BINARY_KERNELS_H
#define BINARY_KERNELS_H

#include "stplugin.h"

#include <stddef.h>

#define BIN_CHAINS 4

/* Column pointers bin_k_syrk() and bin_k_gemv() may read past the last
 * column: their arrays hold this many more, each a readable column */
#define BIN_COL_PAD 3

/* The smallest and largest own-side linear predictor z (xb for a success,
 * -xb for a failure) of some rows */
typedef struct
{
    ST_double lo, hi;
} bin_zrange;

/*
 * The terms of n rows at linear predictors xb with outcomes y (0 or 1) and
 * weights w (NULL: one): adds the log likelihood to ll[0], with the
 * additions' exact errors in ll[1], and widens *zr by the rows' z. With s
 * (n) not NULL also s_i = w_i dl/dxb and h_i = -w_i d2l/dxb2 (h then not
 * NULL). A row with z beyond its link's BIN_DETERMINED_* bound has zero
 * terms; one as far on the wrong side (z below minus the bound) has its exact
 * terms, which ml's evaluators bound. A predictor that is not finite makes the log likelihood NaN.
 * The log likelihood is the same with and without s.
 */
void bin_k_rows(int link, ST_int n, const ST_double *xb, const ST_double *y, const ST_double *w,
                ST_double *s, ST_double *h, ST_double ll[2], bin_zrange *zr);

/* ln(normal(z)) and normalden(z) / normal(z) for finite z */
void bin_k_probit(ST_double z, ST_double *lnphi, ST_double *mills);

/*
 * acc += the products sum_i h_i c_j[i] c_k[i], j <= k < p, over n rows (h
 * NULL: one), packed by rows of the upper triangle (bin_tri()). hx: 2n
 * values of scratch.
 */
void bin_k_syrk(const ST_double *const *c, ST_int p, ST_int n, const ST_double *h, ST_double *hx,
                ST_double *acc);

/* acc[k] += sum_i s_i c_k[i] over n rows, k < p */
void bin_k_gemv(const ST_double *const *c, ST_int p, ST_int n, const ST_double *s, ST_double *acc);

/* a[k] = sum_i l0[i] r_k[i] and, with l1 not NULL, b[k] = sum_i l1[i] r_k[i],
 * k = 0..3, over n rows */
void bin_k_dots(const ST_double *l0, const ST_double *l1, const ST_double *const r[4], ST_int n,
                ST_double a[4], ST_double b[4]);

/* Index of (j, k), j <= k, in a packed upper triangle of order p */
static inline size_t bin_tri(ST_int p, ST_int j, ST_int k)
{
    return (size_t)j * p - (size_t)j * (j - 1) / 2 + (size_t)(k - j);
}

#endif /* BINARY_KERNELS_H */
