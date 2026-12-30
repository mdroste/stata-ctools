/*
 * ccollapse_internal.h
 *
 * Types shared by the ccollapse modules:
 *   ccollapse_impl.c      arguments, the compute and store calls, the sample
 *   ccollapse_group.c     observations -> groups in the order of their keys
 *   ccollapse_stats.c     sums, moments, extremes, first and last values
 *   ccollapse_quantile.c  percentiles and the interquartile range
 *
 * Index spaces: rows are zero-based positions among the loaded (selected)
 * observations, in their order in the dataset; groups are numbered from zero
 * in the sort order of their by() values; sources and targets are zero based.
 */

#ifndef CCOLLAPSE_INTERNAL_H
#define CCOLLAPSE_INTERNAL_H

#include <stddef.h>
#include <stdint.h>
#include "stplugin.h"
#include "ctools_data.h"
#include "ctools_condition.h"

#define CCOLLAPSE_MODULE "ccollapse"


/* No row / no group */
#define CC_NONE UINT32_MAX

/* Statistics, as collapse names them. CC_STAT_PCTILE carries its percentile
 * (1..99) in cc_target.pct; median is p50. */
typedef enum
{
    CC_STAT_MEAN = 0,
    CC_STAT_SUM,
    CC_STAT_RAWSUM,
    CC_STAT_COUNT,
    CC_STAT_PERCENT,
    CC_STAT_SD,
    CC_STAT_SEMEAN,
    CC_STAT_SEBINOMIAL,
    CC_STAT_SEPOISSON,
    CC_STAT_MIN,
    CC_STAT_MAX,
    CC_STAT_FIRST,
    CC_STAT_LAST,
    CC_STAT_FIRSTNM,
    CC_STAT_LASTNM,
    CC_STAT_IQR,
    CC_STAT_PCTILE
} cc_stat;

typedef enum
{
    CC_W_NONE = 0,
    CC_W_FWEIGHT,
    CC_W_AWEIGHT,
    CC_W_IWEIGHT,
    CC_W_PWEIGHT
} cc_wtype;

typedef struct
{
    int source;   /* zero-based source variable */
    cc_stat stat; /* statistic */
    int pct;      /* percentile for CC_STAT_PCTILE, else 0 */
} cc_target;

/*
    The groups of the loaded rows.

    gid[i] is the group of row i (from cc_group_rows_nogid, gid is NULL when
    the rows are in group order: starts says it all then); first[g] is the
    lowest row of group g, which
    supplies the by() values of the group. Groups are numbered in the sort
    order of their keys (numbers ascending with missing values last, strings
    by their bytes), which is the order of the collapsed dataset.

    Rows in group order are perm[starts[g] .. starts[g+1]), ascending within
    the group. perm == NULL means the rows already lie in group order
    (contiguous), so that position and row coincide. starts and perm are made
    by the grouping method that has them for free, and otherwise on demand by
    cc_groups_order().
*/
typedef struct
{
    size_t nobs;
    size_t ngroups;
    uint32_t *gid;      /* [nobs]; NULL when contiguous, from _nogid only */
    perm_idx_t *first;  /* [ngroups] */
    size_t *starts;     /* [ngroups + 1], or NULL until needed */
    perm_idx_t *perm;   /* [nobs], or NULL (identity when contiguous) */
    int contiguous;     /* rows are already in group order */
    const char *method; /* how the groups were found, for verbose */
    int method_code;    /* 1 one group, 2 ordered, 3 dense, 4 hash, 5 sort */
} cc_groups;

/*
    Find the groups of data->vars[0 .. nby). Every row belongs to a group.
    With nby == 0 all rows form one group. gid is always made (cineq
    reads it).
*/
stata_retcode cc_group_rows(const stata_data *data, size_t nby, int threads, cc_groups *out);

/* The same, except that rows already in group order (one group, or data
 * sorted by the keys) get no gid: ccollapse's statistics walk starts[]. */
stata_retcode cc_group_rows_nogid(const stata_data *data, size_t nby, int threads,
                                  cc_groups *out);

/* Make out->starts (and out->perm unless contiguous) available. */
stata_retcode cc_groups_order(cc_groups *groups, int threads);

void cc_groups_free(cc_groups *groups);

/*
    One computation: the loaded columns, their groups and the targets.

    Numeric results go to values[t][g]; string results (first, last, firstnm,
    lastnm of a string source) are reported as rows: string_rows[t][g] is the
    row whose value group g takes. Exactly one of the two is non-NULL per
    target.
*/
typedef struct
{
    const stata_data *data;  /* loaded columns: by, sources, weight */
    size_t nby;
    size_t nsources;
    const double *weight;    /* [nobs], or NULL when unweighted */
    cc_wtype wtype;
    const cc_groups *groups;
    const cc_target *targets;
    size_t ntargets;
    double **values;         /* [ntargets] -> [ngroups], NULL for string targets */
    perm_idx_t **string_rows; /* [ntargets] -> [ngroups], NULL for numeric targets */
    int threads;
} cc_job;

/* Every statistic except the percentiles and iqr. */
stata_retcode cc_compute_stats(const cc_job *job);

/* The statistics of one source except its percentiles, on the calling
 * thread (no parallel region of its own) */
stata_retcode cc_compute_source(const cc_job *job, size_t source);

/* The percentiles and iqr. Needs job->groups->starts (cc_groups_order). */
stata_retcode cc_compute_quantiles(const cc_job *job);

/*
    Everything, when all rows form one large unweighted group: each source's
    statistics and the percentiles of each source run as tasks of one team,
    so that the threads the few sources leave idle select the percentiles
    meanwhile. Returns STATA_OK with *done = 0 when the job is not of that
    kind (then cc_compute_stats and cc_compute_quantiles do it).
*/
stata_retcode cc_compute_overlapped(const cc_job *job, int *done);

/*
    Grouped passes and direct reads of ungrouped first/last values
    (ccollapse_stream.c).

    cc_stream() reads the by() variables 1 .. nby, the sources after them, the
    weight after those and the marker, the last plugin variable, itself.
    *res: done = 0 when the job is not of this kind or the guess of the key
    box failed (the general path then does everything); else rc is 0, 401,
    402 or 2000 as in cc_apply_sample, and with 0 out holds the collapsed
    dataset.
*/
typedef struct
{
    size_t nby, nsources, ntargets;
    const cc_target *targets;
    cc_wtype wtype;
    int marker, cw, threads;
    const int *widths; /* [nby + nsources] string widths, 0 unknown; or NULL */
    const ctools_condition *cond; /* the if condition, or NULL */
} cc_stream_spec;

typedef struct
{
    int done, rc;
    int hashed;  /* the keys went through the dictionary */
    int threads; /* team size used for the grouped pass */
    size_t nobs, ngroups;
    stata_data out;
    double load, group, stats; /* seconds */
} cc_stream_result;

stata_retcode cc_stream(const cc_stream_spec *spec, cc_stream_result *res);

/* The rows as the pass leaves them. Part p of chunk c is at places
 * c * chunk + off[c * (np + 1) + p] up to the next part's; code is the row's
 * group within its part. */
typedef struct
{
    const uint16_t *off;
    size_t nchunks, np, chunk;
    const uint32_t *code;
    double *const *val; /* [nsources] */
    const double *w;    /* NULL when unweighted */
} cc_parts_view;

/* Full scans of a source's values, excluding row searches, or
 * CC_PASSES_PERCENTILE when one of them is a percentile */
#define CC_PASSES_PERCENTILE 99
int cc_source_passes(const cc_stream_spec *spec, size_t source);

/* Accumulate one source's numeric summaries, excluding row targets and
 * percentiles, in one part on the calling thread.
 * The part's group g goes to values[t][to[g]] (nowhere when to[g] is
 * CC_NONE: a cell without rows), or to values[t][at + g] when to is NULL;
 * percent gets the group's weight, which cc_finish_percent() turns into the
 * percentage. */
stata_retcode cc_part_source(const cc_stream_spec *spec, const cc_parts_view *view, size_t part,
                             size_t source, size_t groups, size_t at, const uint32_t *to,
                             double *const *values);
void cc_finish_percent(const cc_stream_spec *spec, double *const *values, size_t ngroups);
stata_retcode cc_part_quantiles(const cc_stream_spec *spec, const cc_parts_view *view, size_t part,
                                size_t source, size_t groups, size_t at, const uint32_t *to,
                                size_t rows, double *const *values);

/* Targets that copy a single observation per group */
static inline int cc_stat_is_row(cc_stat stat)
{
    return stat == CC_STAT_FIRST || stat == CC_STAT_LAST ||
           stat == CC_STAT_FIRSTNM || stat == CC_STAT_LASTNM;
}

/* 1 for CC_STAT_PCTILE and CC_STAT_IQR */
static inline int cc_stat_is_quantile(cc_stat stat)
{
    return stat == CC_STAT_PCTILE || stat == CC_STAT_IQR;
}

/* A computed number as Stata stores it: missing when it is not a number, is
 * infinite, or lies in the range of the missing values. */
static inline double cc_storable(double value, double missval)
{
    return value < missval && value >= -1.7976931348623157e308 ? value : missval;
}


#endif /* CCOLLAPSE_INTERNAL_H */
