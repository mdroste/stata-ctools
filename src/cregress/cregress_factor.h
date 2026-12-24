/*
 * cregress_factor.h
 *
 * Cross products of a design whose indicator columns (i.f terms the plugin
 * builds from f) are not formed: an indicator's products are the counts and
 * the sums of the other columns by level of its factor, one pass over the
 * rows per factor instead of one per pair of columns. With L indicators and
 * P other columns that is O(N (P^2 + P)) work instead of O(N (L + P)^2).
 *
 * Index conventions: model columns 0..K-1 with the dependent variable
 * first; positions in D are zero-based; factor values are integers 0..L-1
 * (checked by creg_layout_init()).
 *
 * Part of the ctools Stata plugin suite.
 */

#ifndef CREGRESS_FACTOR_H
#define CREGRESS_FACTOR_H

#include "stplugin.h"

/* Largest factor value the tables index (i.f levels the ado's
 * _ctools_fvnative accepts) */
#define CREG_FACTOR_MAXLEVEL 65535

typedef struct
{
    ST_int K;             /* model columns */
    ST_int nd;            /* dense columns: those with dpos >= 0, in D's order */
    ST_int *dpos;         /* K: position in D, or -1 for an indicator column */
    ST_int *fidx;         /* K: factor of an indicator column, -1 for a dense one */
    ST_int *lev;          /* K: the level an indicator column indicates */
    ST_int nf;            /* factors */
    const ST_double **fv; /* nf: each factor's loaded values (borrowed) */
    ST_int *L;            /* nf: table size, the largest value + 1 */
} creg_layout;

/*
 * The layout of K columns: level[k] >= 0 makes column k the indicator of
 * its source cols[k] equal to level[k]. Returns 1 with the layout set when
 * the structured cross products apply (at least min_ind indicator columns,
 * every factor value an integer in 0..CREG_FACTOR_MAXLEVEL, tables within
 * their memory budget), 0 when they do not (the layout is then freed), -1 on
 * allocation failure. Free with creg_layout_free().
 */
int creg_layout_init(creg_layout *lay, const ST_double *const *cols, const ST_double *level,
                     ST_int K, ST_int N, ST_int min_ind);
void creg_layout_free(creg_layout *lay);

/*
 * Whether every level level[k] >= 0 (an integer up to CREG_FACTOR_MAXLEVEL)
 * has a row where cols[k] equals it, k < n; pairs with a negative level are
 * skipped. The scan stops when every level has been seen. Returns 1, 0
 * when one has no row, -1 on allocation failure or an invalid level.
 */
int creg_levels_present(const ST_double *const *cols, const ST_double *level, ST_int n, ST_int N);

/*
 * The layout of a design without indicators taken by level: the K columns
 * of D are model columns 0..K-1. The covariances run through the
 * structured code with it. Returns 0, or -1 on allocation failure.
 */
int creg_layout_dense(creg_layout *lay, ST_int K);

/*
 * T[v] = sum over the rows with fv == v of a_i (a NULL: one); with nd > 0,
 * G[k * L + v] = the same sums of a_i D_k[i] for the nd columns D. Fixed
 * blocks of rows, each with its own tables, added in block order in
 * double-double: the same sums at every thread count. Inside a block, runs
 * of rows (at least 32 per level) add in plain double and each run enters
 * the block's compensated totals; with fewer rows per level than that the
 * block adds in plain double throughout. Returns 0 or 920.
 */
ST_retcode creg_factor_sums(const ST_double *fv, ST_int L, const ST_double *const *D, ST_int nd,
                            const ST_double *a, ST_int N, ST_double *T, ST_double *G);

/*
 * S ((K + with_const)^2, model column order, symmetric) = sum_i a_i z_i z_i'
 * where z_i holds the dense columns of D (N x lay->nd) and the indicators,
 * each less mean[k] for an indicator column (mean NULL: none; the dense
 * columns of D are taken as they are), and with with_const a last column
 * of ones. a NULL: unit weights. precise: the dense columns' products
 * error-free (creg_cross_cols()); otherwise its fast arrangement. Returns 0
 * or 920.
 */
ST_retcode creg_struct_cross(const creg_layout *lay, const ST_double *const *D, ST_int N,
                             const ST_double *a, const ST_double *mean, int with_const,
                             int precise, ST_double *S);

/*
 * Residuals of the kept columns keep[0..Kk-1] (model columns, the
 * dependent variable excluded) with coefficients b: e_i = D_y[i] -
 * sum b_j z_ij, z as in creg_struct_cross() with means mean (NULL: none);
 * into e when not NULL, and rss = sum_i w_i e_i^2 (w NULL: one),
 * compensated over fixed blocks. Returns 0 or 920.
 */
ST_retcode creg_struct_residuals(const creg_layout *lay, const ST_double *const *D, ST_int N,
                                 const ST_int *keep, ST_int Kk, const ST_double *b,
                                 const ST_double *mean, const ST_double *w, ST_double *e,
                                 ST_double *rss);

/*
 * g[j] = sum_i w_i e_i z_ij over the kept columns (z as above). Returns 0
 * or 920.
 */
ST_retcode creg_struct_xte(const creg_layout *lay, const ST_double *const *D, ST_int N,
                           const ST_int *keep, ST_int Kk, const ST_double *mean,
                           const ST_double *e, const ST_double *w, ST_double *g);

#endif /* CREGRESS_FACTOR_H */
