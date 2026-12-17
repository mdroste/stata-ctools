/*
 * cregress_cross.h
 *
 * Compensated sums of cregress's design: column sums and the cross
 * products of its columns. Every sum is an error-free accumulation (each
 * product with its exact rounding error, each addition with its exact
 * error: twice the working precision before the final rounding), arranged
 * for throughput. The rows go in blocks fixed by N; in a block each sum is
 * split over CREG_LANES interleaved chains (row i of the block feeds chain
 * i mod CREG_LANES), which keeps the processor's vector units busy where a
 * single chain would leave them waiting; the chains, then the blocks, are
 * added in a fixed order in double-double. The arrangement depends on N
 * and the number of columns alone, so a result is the same at every thread
 * count.
 *
 * Index conventions: matrices are column-major with N rows; S is K x K.
 *
 * Part of the ctools Stata plugin suite.
 */

#ifndef CREGRESS_CROSS_H
#define CREGRESS_CROSS_H

#include "stplugin.h"

/* Interleaved chains per sum. Measured at 10M rows and 21 columns on an
 * M4 Pro (12 threads): 2 and 4 chains take 0.10 s against 0.185 s for
 * ctools_kahan_cross_yy(), the sums then running at about three quarters of
 * the floating-point peak; 8 chains spill registers (0.18 s). */
#define CREG_LANES 4

/*
 * S (K x K, both triangles) = sum_i (w_i x_ij) x_ik over N rows of the K
 * columns cols, the weighted left factor rounded to double first (w NULL:
 * unit weights). precise: every product and addition error-free; otherwise
 * the fast arrangement (plain sums over short runs, the runs added
 * error-free; see cregress_cross.c). Returns 0 or 920.
 */
ST_retcode creg_cross_cols(const ST_double *const *cols, const ST_double *w, ST_int N, ST_int K,
                           int precise, ST_double *S);

/* creg_cross_cols() of the K columns of D (N x K, column-major) */
ST_retcode creg_cross_dense(const ST_double *D, const ST_double *w, ST_int N, ST_int K,
                            int precise, ST_double *S);

/*
 * out[k] = sum_i w_i (v_ik - center[k])^power, power 1 or 2, for nc
 * columns: v_ik is cols[k][i], or with level[k] >= 0 the indicator
 * cols[k][i] == level[k] (level NULL: none). center NULL: zero; w NULL: one;
 * w_i (v - center)^2 is rounded as (v - center)^2 times w_i. Returns 0 or
 * 920.
 */
ST_retcode creg_column_sums(const ST_double *const *cols, const ST_double *level, ST_int nc,
                            const ST_double *w, ST_int N, const ST_double *center, int power,
                            ST_double *out);

#endif /* CREGRESS_CROSS_H */
