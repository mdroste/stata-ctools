/*
 * cregress_cluster.h
 *
 * The clustered covariance's middle matrix, for clusters in one or more
 * variables, and the group sums it rests on.
 *
 * Index conventions: rows, model columns and matrix elements are zero-based;
 * group ids (absorbed groups, clusters) are one-based. A combination of
 * cluster variables is a bit mask, bit d for variable d (1 .. 2^Q - 1).
 *
 * Part of the ctools Stata plugin suite.
 */

#ifndef CREGRESS_CLUSTER_H
#define CREGRESS_CLUSTER_H

#include "stplugin.h"
#include "cregress_factor.h"

/* Cluster variables at most (255 combinations of them) */
#define CREG_CLUSTER_MAX 8

/*
 * Groups (clusters, or an absorbed variable's) numbered 1..G in order of
 * first appearance, at every thread count: the statistics add the groups'
 * terms in that order, and hdfe_remap_levels() numbers them otherwise on
 * several threads than on one. Returns 0, or -1 on failure.
 */
int creg_level_ids(const ST_double *v, ST_int N, ST_int *cl, ST_int *G);

/*
 * gsum[k * G + g - 1] = the sum over the rows of group g of w_i * v_ik for
 * every column k, and with counts (G) the sums of the weights: v_ik is
 * cols[k][i], or with level[k] >= 0 the indicator cols[k][i] == level[k];
 * lv holds each row's group, 1..G; w NULL: one. Compensated, and the same at
 * every thread count. Returns 0 or 920.
 */
ST_retcode creg_group_sums(const ST_double *const *cols, const ST_double *level, ST_int nc,
                           const ST_double *w, ST_int N, const ST_int *lv, ST_int G,
                           ST_double *gsum, ST_double *counts);

/* The scores s_i z_i: z_i holds the kept columns of the design (as in
 * creg_struct_cross(): the dense columns of D as they are, an indicator
 * less mean[k]; mean NULL: none), then with with_const a one */
typedef struct
{
    const creg_layout *lay;
    const ST_double *const *D;
    ST_int N;
    const ST_int *keep; /* Kk: the kept model columns */
    ST_int Kk;
    const ST_double *mean; /* by model column, or NULL */
    const ST_double *s;    /* N: the weighted residuals */
    int with_const;
} creg_scores;

/*
 * M (m x m, m = Kk + with_const, symmetric) = the sum over every nonempty
 * combination c of the Q cluster variables of
 *   (-1)^(|c| + 1) G_c / (G_c - 1) sum over the groups g of c of u_g u_g',
 * u_g the sum of the scores of group g's rows: with Q = 1 the clustered
 * middle matrix, with more Cameron, Gelbach and Miller's multiway one with
 * a small-sample factor for each combination, as Stata's regress computes
 * it. The groups of c are the distinct combinations of its variables'
 * values. A combination with a single group adds nothing (the scores sum to
 * zero). ids[d] holds variable d's group of every row, 1..G[d].
 * counts[mask] receives G_c (2^Q elements; counts[0] is set to zero).
 * The same at every thread count. Returns 0 or 920.
 */
ST_retcode creg_cluster_meat(const creg_scores *z, int Q, const ST_int *const *ids,
                             const ST_int *G, ST_int *counts, ST_double *M);

/*
 * The multiway covariance V (m x m, symmetric) made positive semidefinite
 * as regress does: negative eigenvalues become zero. *rank receives the
 * number of eigenvalues above 1e-12 (and above what the rounding of V's
 * elements can make of a zero) and *clipped whether one was as clearly
 * negative (regress then says so); *positive those that are positive but for
 * that rounding, whatever V's units. Returns 0 or an error code.
 */
ST_retcode creg_cluster_psd(ST_double *V, ST_int m, ST_int *rank, ST_int *positive, int *clipped);

#endif /* CREGRESS_CLUSTER_H */
