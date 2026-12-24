/*
 * csummarize_internal.h
 *
 * What the parts of csummarize share: the accumulators of the row kernels
 * (csummarize_kernels.c) and the order statistics (csummarize_order.c).
 *
 * The arithmetic is summarize's, so that results are its results bit for bit.
 * With W the sum of the weights (the number of values without weights), N
 * the number of values (W with fweights) and every sum marked * formed in
 * double-double from terms rounded to double:
 *
 *   sum    = sum*(w x)               mean = sum / W
 *   plain:   v = sum*(w (d d))       d = x - mean
 *            Var = v / (W - 1), with aweights (v / W) (N / (N - 1))
 *   detail:  m2 = sum*((w d) d) / W  Var = m2 (N / (N - 1))
 *            m3 = sum(((w d) d) d) / W and m4 = sum((((w d) d) d) d) / W,
 *            ordinary sums in the order of the data
 *            skewness = m3 / sqrt(m2 m2 m2), kurtosis = m4 / (m2 m2)
 *
 * tests/stata/commands/csummarize/numerics.do compares every result with
 * summarize's bits.
 */
#ifndef CSUMMARIZE_INTERNAL_H
#define CSUMMARIZE_INTERNAL_H

#include <stddef.h>
#include <stdint.h>
#include "stplugin.h"
#include "ctools_config.h"
#include "ctools_ols.h"

/* Rows a kernel is given at a time (a multiple of CS_LANES) */
#define CS_TILE 256
/* Running sums per kernel, the same number for every vector width, so the
 * width changes no result */
#define CS_LANES 8
/* Percentiles of detail, and the smallest and largest values listed */
#define CS_PERCENTILES 9
#define CS_EXTREMES 4

/* First pass over a column: sum of the terms, sum of the weights, extremes.
 * s + c is each lane's sum with the rounding errors of s collected in c. */
typedef struct
{
    double s[CS_LANES], c[CS_LANES];
    double ws[CS_LANES], wc[CS_LANES];
    double mn[CS_LANES], mx[CS_LANES];
    int64_t n;
} cs_first;

/* Second pass: sum of squared deviations; m3 and m4 only with detail */
typedef struct
{
    double s[CS_LANES], c[CS_LANES];
    double m3, m4;
} cs_second;

/* Every kernel takes any n, reads values at or above miss as missing, and
 * needs no alignment. w is NULL without weights; weights are neither missing
 * nor zero. */
void cs_k_first_init(cs_first *a);
void cs_k_first(const double *x, const double *w, size_t n, double miss, cs_first *a);
void cs_k_square(const double *x, const double *w, size_t n, double miss, double mean,
                 cs_second *a);
void cs_k_moments(const double *x, const double *w, size_t n, double miss, double mean,
                  cs_second *a);
/* Total of the lanes, added to t */
dd_real cs_k_fold(dd_real t, const double *s, const double *c);

/* The values of one column that the first pass kept: chunk c holds kept[c]
 * rows from x + c * chunk_rows (and their weights at the same place of w),
 * missing values included. */
typedef struct
{
    const double *x, *w;
    size_t chunk_rows;
    const int *kept;
    int nchunks;
    int64_t n; /* nonmissing values */
    double W;  /* their total weight; n without weights */
} cs_view;

typedef struct
{
    double pct[CS_PERCENTILES];
    double low[CS_EXTREMES], high[CS_EXTREMES]; /* missing beyond n */
} cs_order_result;

/* Values from which a column is bucketed by several workers; fewer are
 * selected from by one. At 30,000 values of one variable, bucketing took the
 * second pass of detail from 0.43 to 0.09 ms (benchmarks/csummarize.do, case
 * detail; Apple M4 Pro, 12 threads). */
#define CS_ORDER_PARALLEL 8192

/* Both return at once from inside a parallel region in the sense of
 * OpenMP tasks: cs_order_spawn() queues tasks that finish by the region's
 * next barrier and record 920 in *error when memory runs out.
 * cs_order_serial() does all the work itself. */
void cs_order_spawn(const cs_view *view, cs_order_result *out, int team, int *error);
int cs_order_serial(const cs_view *view, cs_order_result *out);

#endif /* CSUMMARIZE_INTERNAL_H */
