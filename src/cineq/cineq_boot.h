/*
 * cineq_boot.h
 *
 * Bootstrap replications of every statistic and decomposition column,
 * each by() group resampled on its own (cineq_boot.c).
 */

#ifndef CINEQ_BOOT_H
#define CINEQ_BOOT_H

#include "cineq_internal.h"

typedef struct
{
    const ci_plan *plan;
    size_t ndecomp;         /* decomposition columns after the statistics */
    /* the groups: values ascending within [starts[g], starts[g+1]) */
    size_t G;
    const size_t *starts;   /* [G + 1] */
    const double *x;        /* [N] */
    const double *w;        /* [N], NULL when unweighted */
    const double *mean0;    /* [G] point-estimate means */
    const double *estimates;/* [G * (nstats + ndecomp)] point estimates */
    int fweights;           /* w are frequency weights */
    /* resampling units: clusters (local index within the group), or the
     * observations when cluster is NULL; strata (local index), or none */
    const uint32_t *cluster;   /* [N] or NULL */
    const size_t *nclusters;   /* [G] */
    const uint32_t *stratum;   /* [N] or NULL */
    const size_t *nstrata;     /* [G] */
    /* subgroups of a decomposition: local subgroup of each position, the
     * fine order (group-major, subgroup within, ascending values) as
     * positions within the group, and the fine segments */
    const uint32_t *sub;       /* [N] or NULL */
    const size_t *nsub;        /* [G] */
    const uint32_t *fine_pos;  /* [N] */
    const size_t *fine_starts; /* [nfine + 1], global */
    const size_t *cell_fine;   /* [G + 1] first fine segment of each group */
    /* replications */
    int reps;
    uint64_t seed;
    double level;  /* confidence level, percent */
    double z;      /* normal quantile for the level */
    int pctci;     /* percentile intervals instead of normal ones */
    int threads;
    /* results [G * (nstats + ndecomp)] */
    double *se, *lb, *ub, *nrep;
} ci_boot_job;

stata_retcode ci_boot_run(const ci_boot_job *job);

#endif /* CINEQ_BOOT_H */
