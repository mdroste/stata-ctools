/*
 * cbinscatter_types.h
 *
 * Type definitions for cbinscatter module
 * Part of the ctools Stata plugin suite
 */

#ifndef CBINSCATTER_TYPES_H
#define CBINSCATTER_TYPES_H

#include "stplugin.h"
#include "ctools_types.h"

/* ========================================================================
 * Configuration structure - populated from Stata scalars
 * ======================================================================== */

typedef struct {
    ST_int nquantiles;       /* Number of bins (default 20) */
    ST_int linetype;         /* 0=none, 1=linear, 2=quadratic, 3=cubic */
    ST_int compute_se;       /* Whether to compute standard errors */
    ST_int discrete;         /* Treat x as discrete (unique values = bins) */
    ST_int has_controls;     /* Has control variables */
    ST_int num_controls;     /* Number of control variables */
    ST_int factor_controls;  /* controls() has factor variables */
    /* method(binsreg): 1 for each control that is part of a factor-variable
     * term, which binsreg evaluates at 0 instead of its mean (owned; NULL: none) */
    unsigned char *at_zero;
    ST_int has_absorb;       /* Has absorb() option */
    ST_int num_absorb;       /* Number of absorb variables */
    ST_int has_by;           /* Has by() option */
    ST_int has_weights;      /* Has weights */
    ST_int weight_type;      /* 0=none, 1=aweight, 2=fweight, 3=pweight, 4=iweight */
    ST_int verbose;          /* Verbose output */
    ST_int reportreg;        /* Report regression underlying binscatter */
    /*
     * Residualization method (following Cattaneo et al. "On Binscatter")
     * 0 = classic: residualize both Y and X, bin on residualized X
     * 1 = binsreg: bin on raw X, residualize Y only (conditional means)
     */
    ST_int method;
    /* HDFE parameters (if absorb specified) */
    ST_int maxiter;          /* CG solver max iterations */
    ST_double tolerance;     /* CG solver tolerance */
    /*
     * How the requested sample reaches the plugin:
     * 0 = the plugin call's if condition (one SPI call per observation)
     * 1 = a 0/1 marker variable, last in the varlist (no if condition)
     * 2 = every observation (no if/in): rows with missing values, and with
     *     missing or zero weights, are excluded here as marksample/markout do
     */
    ST_int touse_mode;
    /* Validate the weights here (the ado passed the weight variable itself):
     * negative weights are an error, as are non-integer fweights */
    ST_int check_weights;
    /* binscatter's options for the classic method */
    ST_int addmean;          /* Add the sample means back to the residuals (not noaddmean) */
    ST_int medians;          /* Bin coordinates are (weighted) medians, as _pctile's */
    ST_int has_xq;           /* Bins are the values of a variable (xq()), after the weight */
    ST_int n_rd;             /* rd(): break points; fits separately between them */
    ST_double *rd;           /* n_rd ascending break points (owned) */
    /*
     * Quantile cutpoints from a random subsample (randvar/randcut/randn):
     * 0 = none
     * 1 = a 0/1 variable (after xq) marks the subsample
     * 2 = that variable holds, in observations 1..n, the uniform draws that
     *     binscatter gives the sample's observations in ascending order of x;
     *     an observation is sampled when its draw is <= randcut
     */
    ST_int rand_mode;
    ST_double randcut;
    ST_int genxq;            /* Store each observation's bin in the last variable */
    ST_int genxq_var;        /* That variable's index (set by load_data) */
} BinscatterConfig;

/* ========================================================================
 * Bin statistics for a single bin
 * ======================================================================== */

typedef struct {
    ST_int bin_id;           /* Dense/internal bin number */
    ST_double external_id;   /* Positive xq() label; zero for ordinary bins */
    ST_double x_mean;        /* Mean of x within bin */
    ST_double y_mean;        /* Mean of y within bin */
    ST_double x_se;          /* SE of x mean (optional) */
    ST_double y_se;          /* SE of y mean (optional) */
    ST_int n_obs;            /* Observations in bin */
    ST_double sum_weights;   /* Sum of weights in bin (if weighted) */
} BinStats;

/* ========================================================================
 * Complete results for one by-group
 * ======================================================================== */

typedef struct {
    ST_int by_group_id;      /* Group identifier (1-based) */
    ST_int num_bins;         /* Number of bins with data */
    BinStats *bins;          /* Array of bin statistics */
    /* Fit coefficients (if line requested) */
    ST_int fit_order;        /* Polynomial order (1=linear, 2=quad, etc.) */
    ST_double fit_basis[6]; /* a0..a3 in z=(x-center)/scale, center, scale */
    ST_double *fit_coefs;    /* Coefficients [fit_order+1] */
    ST_double fit_r2;        /* R-squared of fit */
    ST_int fit_n;            /* Observations used in fit */
} ByGroupResult;

/* ========================================================================
 * Master results structure
 * ======================================================================== */

typedef struct {
    ST_int num_by_groups;    /* Number of by-groups (1 if no by()) */
    ByGroupResult *groups;   /* Array of by-group results */
    ST_int nquantiles;       /* Number of bins requested */
    ST_int total_obs;        /* Total observations used */
    ST_int obs_dropped;      /* Observations dropped (missing, etc.) */
    /* With rd(): (num_by_groups * (n_rd + 1)) rows of 4 coefficients and of
     * (r2, N), by-group major; missing where an interval has no observations */
    ST_double *rd_basis;     /* Six centered-fit values per group/interval */
    ST_double *rd_coefs;
    ST_double *rd_stats;
} BinscatterResults;

/* ========================================================================
 * Row blocks of the parallel passes
 *
 * Sums over rows are formed per block of CBS_BLOCK_ROWS rows and then added
 * in block order. The blocks do not depend on the thread count, so neither
 * do the results.
 * ======================================================================== */

#define CBS_BLOCK_ROWS 65536

static inline ST_int cbs_num_blocks(ST_int N)
{
    return N / CBS_BLOCK_ROWS + (N % CBS_BLOCK_ROWS != 0);
}

/* Rows [*i0, *i1) of block b */
static inline void cbs_block_range(ST_int b, ST_int N, ST_int *i0, ST_int *i1)
{
    *i0 = b * CBS_BLOCK_ROWS;
    *i1 = (N - *i0 < CBS_BLOCK_ROWS) ? N : *i0 + CBS_BLOCK_ROWS;
}

/* ========================================================================
 * Return codes
 * ======================================================================== */

#define CBINSCATTER_OK              0
#define CBINSCATTER_ERR_MEMORY      920   /* Memory allocation failed */
#define CBINSCATTER_ERR_NOOBS       2001  /* No valid observations */
#define CBINSCATTER_ERR_FEW_OBS     2002  /* Fewer obs than bins */
#define CBINSCATTER_ERR_SYNTAX      198   /* Syntax error */
#define CBINSCATTER_ERR_SINGULAR    199   /* Singular matrix */
#define CBINSCATTER_ERR_BREAK       1     /* Break during the HDFE projection */
#define CBINSCATTER_ERR_HDFE        459   /* HDFE projections did not converge */
#define CBINSCATTER_ERR_NUMERIC     498   /* HDFE projections broke down numerically */
#define CBINSCATTER_ERR_INVALID     2003  /* Invalid parameter value */
#define CBINSCATTER_ERR_CAPACITY    503   /* More bins than the result matrix holds */

/* The projection was interrupted or failed: the command must stop with this code */
static inline int cbinscatter_hdfe_failed(ST_retcode rc)
{
    return rc == CBINSCATTER_ERR_BREAK || rc == CBINSCATTER_ERR_HDFE ||
           rc == CBINSCATTER_ERR_NUMERIC;
}

#endif /* CBINSCATTER_TYPES_H */
