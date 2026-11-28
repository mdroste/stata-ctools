/*
 * cineq_sources.h
 *
 * Inequality decomposed by income source (cineq_sources.c): the
 * Lerman-Yitzhaki decomposition of the Gini and the S-Gini, and Shorrocks's
 * shares, within each group.
 */
#ifndef CINEQ_SOURCES_H
#define CINEQ_SOURCES_H

#include <stddef.h>
#include <stdint.h>

#include "cineq_internal.h"

/* mean, share, Shorrocks share */
#define CI_SRC_FIXED 3
/* per parameter nu: index, concentration, correlation, contribution,
 * share of inequality, elasticity */
#define CI_SRC_PERNU 6
#define CI_SRC_MAXNU (CI_MAX_ALPHA + 1)

typedef struct
{
    size_t G;               /* groups */
    const size_t *starts;   /* [G + 1] the groups' positions */
    const double *xs;       /* [N] total income, ascending within each group */
    const double *w;        /* [N] its weights, or NULL */
    const uint32_t *idx;    /* [N] the row of each position */
    size_t nsrc;
    const double *const *src; /* [nsrc] each source, by row */
    int nnu;
    const double *nu;       /* [nnu] the parameters; 2 is the Gini */
    double missval;
    int threads;
} ci_src_input;

/* Fills out[G * (nsrc + 1) * (CI_SRC_FIXED + CI_SRC_PERNU * nnu)]: per
 * group the rows of the sources, then of the total. Returns STATA_OK,
 * STATA_ERR_MEMORY or STATA_ERR_CANCELLED. */
stata_retcode ci_sources_compute(const ci_src_input *in, double *out);

/* Whether every row's sources add up to x (to a relative 1e-6); else the
 * first row that does not, in *bad_row */
int ci_sources_check(const double *x, const double *const *src, size_t nsrc, size_t n,
                     size_t *bad_row);

#endif
