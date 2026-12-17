/*
 * binary_model.h
 *
 * The binary-response engine of clogistic and cprobit: the log likelihood
 * of a logit or probit model and its derivatives, the Newton-Raphson
 * iteration that ml runs for logit and probit (same start, steps and
 * stopping rule), the perfect-prediction screen and the collinearity rule
 * of _rmcoll's logit option, and the observation scores the covariances
 * need. Nothing here calls Stata: the plugin's adapter (binary_impl.c)
 * loads the data and stores the results.
 *
 * Index conventions: rows 0..N-1 of the loaded sample; terms 0..K-1 in
 * e(b)'s order (the constant, when the model has one, is the last
 * parameter, after the kept terms); matrices are column-major. The outcome
 * is 1 for a success (a nonzero value) and 0 for a failure.
 *
 * Part of the ctools Stata plugin suite.
 */

#ifndef BINARY_MODEL_H
#define BINARY_MODEL_H

#include "stplugin.h"
#include "../cregress/cregress_factor.h"

#define BIN_LOGIT 0
#define BIN_PROBIT 1

/* Step halvings from which ml marks an iteration "(backed up)" */
#define BIN_SAYBACK 6

/* Iteration values ml keeps in e(ilog) (the last ones) */
#define BIN_ILOG 20

/* |xb| beyond which an observation's outcome is "completely determined"
 * (e(N_cdf), e(N_cds)): failures below -T, successes above T */
#define BIN_DETERMINED_LOGIT 18.0
#define BIN_DETERMINED_PROBIT 6.0

/* _rmcoll's collinearity rule: a term is omitted when its pivot, after the
 * constant and the earlier kept terms are swept, is below this share of its
 * raw (uncentered, weighted) sum of squares */
#define BIN_COLL_TOL 1e-9

/* Pivots within this factor of BIN_COLL_TOL are too close to the rule to
 * decide it as _rmcoll's own arithmetic would: the fit is left to Stata */
#define BIN_COLL_GRAY 4.0

/* ml calls the negative Hessian not concave when a pivot of its sweep (a
 * parameter's variance in the Hessian's metric left after the earlier
 * ones) is below about 1e-9 of its diagonal, and then steps otherwise. A
 * relative pivot below BIN_COLL_GRAY times that leaves the fit to Stata;
 * above it the Newton step is ml's. */
#define BIN_CONCAVE_TOL (BIN_COLL_GRAY * 1e-9)

/* The covariance inverts the final negative Hessian: with a relative pivot
 * below this its elements keep fewer than about seven digits (the rounding
 * of the Hessian's weights and sums, amplified by the inverse; probit's
 * weights of observations far in a tail keep about 1e-14), in ml's results
 * as in these, and the fit is left to Stata */
#define BIN_FINAL_TOL 1e-6

/* The terms of a model as loaded: term k reads x[k]; with level[k] >= 0 it
 * is the indicator x[k] == level[k] */
typedef struct
{
    ST_int K;
    const ST_double *const *x;
    const ST_double *level;
} bin_terms;

/* The estimation problem: K kept terms (a creg_layout: dense columns D and
 * indicators by level), the constant last when cons */
typedef struct
{
    ST_int N;
    ST_int K;
    int cons;
    int link;
    const creg_layout *lay;
    const ST_double *const *D;
    const ST_double *y;
    const ST_double *off;
    const ST_double *w;
} bin_model;

/* The number of parameters */
static inline ST_int bin_nparam(const bin_model *m)
{
    return m->K + (m->cons ? 1 : 0);
}

/* Per-row log likelihood l, score u = dl/dxb and minus its derivative
 * h = -d2l/dxb2 at linear predictor xb, outcome y (0 or 1). A row whose
 * outcome is completely determined (xb beyond the BIN_DETERMINED_* bound
 * on its own side) gives zeros, as in ml's evaluators for these models. */
void bin_row(int link, ST_double xb, ST_double y, ST_double *l, ST_double *u, ST_double *h);

/* ln(normal(z)) and normalden(z) / normal(z), accurate in both tails */
ST_double bin_lnnormal(ST_double z);
ST_double bin_mills(ST_double z);

/*
 * The log likelihood at beta (bin_nparam values), and with g its gradient
 * and with A the negative Hessian (p x p). Sums over fixed blocks of rows,
 * added in block order: the result is the same at every thread count.
 * Returns 0 or 920.
 */
ST_retcode bin_eval(const bin_model *m, const ST_double *beta, ST_double *ll, ST_double *g,
                    ST_double *A);

/* The linear predictor at beta into xb (N) */
ST_retcode bin_xb(const bin_model *m, const ST_double *beta, ST_double *xb);

/* Settings of the iteration (ml's tolerance(), ltolerance(), nrtolerance()) */
typedef struct
{
    ST_int maxiter;
    ST_double tol;
    ST_double ltol;
    ST_double nrtol;
    int use_nrtol;
} bin_nr_opts;

enum
{
    BIN_NR_OK = 0,
    BIN_NR_NOTCONCAVE = 1, /* the negative Hessian is (nearly) singular */
    BIN_NR_MISSING = 3     /* the likelihood at an accepted point is not finite */
};

typedef struct
{
    ST_int ic;      /* iterations, as e(ic) */
    int converged;  /* as e(converged) */
    int status;     /* BIN_NR_*: anything but OK leaves the fit to Stata */
    ST_double ll;   /* the log likelihood at the final beta */
    ST_double ilog[BIN_ILOG]; /* as e(ilog): the last BIN_ILOG iterations' values */
    ST_double *lls;        /* optional (caller's): the log likelihood of iterations 0..lls_cap-1 */
    unsigned char *backed; /* optional, with lls: 1 for an iteration its step reached by halving
                              BIN_SAYBACK or more times (ml's "(backed up)") */
    ST_int lls_cap;
} bin_nr_result;

/*
 * ml's Newton-Raphson for these models: from beta (the start, replaced by
 * the final values) evaluate; then until convergence or maxiter steps, step
 * along A^-1 g with ml's search (the step halved while it lowers the
 * likelihood, otherwise continued by 1/8, 1/4, ... of it while the
 * likelihood rises). Converged at iteration k >= 1 when the coefficients'
 * mreldif() from the last iteration is at most tol or the log likelihood's
 * reldif() at most ltol, and (use_nrtol) g A^-1 g' is below nrtol. The
 * estimates are the last iterate, as ml's (which can be some 1e-6 standard
 * errors from the maximum: the path, not the maximum, is what reproduces
 * logit's and probit's results to their last digits). g and A are left at
 * the final beta (p and p x p). r->lls and r->lls_cap, set by
 * the caller, are kept. Returns 0 or 920.
 */
ST_retcode bin_newton(const bin_model *m, ST_double *beta, const bin_nr_opts *o, ST_double *g,
                      ST_double *A, bin_nr_result *r);

/*
 * Cholesky inverse of a symmetric positive definite p x p matrix A into
 * inv; *min_ratio receives the smallest pivot relative to its diagonal
 * (0 when A is not positive definite, inv then undefined). Returns 0 or 920.
 */
ST_retcode bin_spd_inverse(const ST_double *A, ST_int p, ST_double *inv, ST_double *min_ratio);

/* Per-row scores u_i (unweighted dl/dxb) at beta into u, and the
 * completely determined counts (weighted by fw when fweights) */
ST_retcode bin_scores(const bin_model *m, const ST_double *beta, ST_double *u, ST_double *n_cdf,
                      ST_double *n_cds, int fweights);

/* A rule of the perfect-prediction screen, as a row of e(rules) */
typedef struct
{
    int op;          /* 1 !=, 2 >, 3 < (<= in the message) */
    ST_double value; /* the right-hand side */
    int code;        /* 0 failure / 1 success predicted, -1 subsample kept, -2 abort */
    ST_int count;    /* observations dropped */
    ST_int term;     /* 0-based term */
} bin_rule;

/*
 * The screen of _rmcoll's logit option: the terms in order (constant terms
 * skipped); the first whose values among failures and among successes
 * meet a rule drops the observations it predicts, leaves the screen and
 * omits its term, and the screen starts over on the remaining rows. A term
 * that separates the outcomes ends the screen (code -2). active (N) is 1
 * for the rows in the sample and is updated; skip (K) marks terms not
 * screened; omitted (K) is set to 1 for a term a rule took. rules holds at
 * most K entries; *nrules their number, *abort 1 when the last one is a
 * separation. Returns 0 or 920.
 */
ST_retcode bin_screen(const bin_terms *t, const unsigned char *skip, const ST_double *y, ST_int N,
                      unsigned char *active, unsigned char *omitted, bin_rule *rules,
                      ST_int *nrules, int *abort);

/*
 * _rmcoll's collinearity rule on the terms not marked in skip: the
 * weighted cross products about the weighted means (or raw without a
 * constant), swept in term order; a term whose pivot is below BIN_COLL_TOL
 * times its raw weighted sum of squares is omitted (omitted[k] = 1). *gray
 * is set when a pivot is within BIN_COLL_GRAY of that bound either way.
 * Returns 0 or 920.
 */
ST_retcode bin_collinear(const bin_terms *t, const unsigned char *skip, const ST_double *w, ST_int N,
                         int cons, unsigned char *omitted, int *gray);

/* Weighted means of the K terms (w NULL: unweighted) into mns */
ST_retcode bin_means(const bin_terms *t, const ST_double *w, ST_int N, ST_double *mns);

#endif /* BINARY_MODEL_H */
