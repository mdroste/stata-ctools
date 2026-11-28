/*
 * ctools_conley.h
 *
 * Conley (1999) spatial HAC covariance for the HDFE estimators: the sandwich
 * D * M * D * dof_adj of ctools_vce_cluster() with the meat
 *
 *     M = sum_i sum_j w_ij s_i s_j',   s_i = X_eff[i,.]' * e_w[i]
 *
 * (e_w the residual weighted as for the clustered VCE), where w_ij is a
 * kernel in the distance between the two observations, within a period, and
 * in the time between two observations of one panel unit. Two conventions:
 *
 * Hsiang (ols_spatial_HAC 3, used by Fetzer's reg2hdfespatial):
 *   - spatial pairs: same period (equal time values; one period without a
 *     time variable), d_ij <= cutoff, weight 1 or (bartlett) 1 - d_ij/cutoff;
 *     d_ij is the plane approximation around observation i:
 *     sqrt((111 (lat_i - lat_j))^2 + (111 cos(lat_i pi/180) (lon_i - lon_j))^2)
 *     in km; pairs of one panel unit in one period are spatial pairs.
 *   - serial pairs: same panel unit, t_j != t_i, |t_i - t_j| <= lag, weight
 *     1 - |t_i - t_j| / (lag + 1).
 *   - V = (V0 + V0') / 2.
 *
 * acreg (Colella, Lalive, Sakalli and Thoenig, acreg 2020-12-20, spatial with
 * latitude/longitude):
 *   - every panel unit is placed at its first observation (in panel, time
 *     order); d_ij is measured from that point to observation j's own
 *     coordinates, with the longitude scale of the unit's latitude.
 *   - pairs of different units: |t_i - t_j| <= lagdist and d_ij <= cutoff,
 *     weight 1, times 1 - |d_ij / cutoff| with bartlett, times
 *     1 - |t_i - t_j| / (lagdist + 1) with hac.
 *   - pairs of one unit: lag > 0: |t_i - t_j| <= lag, weight 1 (with hac,
 *     1 - |t_i - t_j| / (lag + 1)); lag = 0: t_j == t_i, weight 1. Without a
 *     panel variable each observation is its own unit.
 *   - V = D M' D with its lower triangle copied to the upper one (Mata's
 *     _makesymmetric()).
 *
 * Part of the ctools Stata plugin suite
 */

#ifndef CTOOLS_CONLEY_H
#define CTOOLS_CONLEY_H

#include "stplugin.h"
#include "ctools_matrix.h"

typedef struct {
    const ST_double *lat;    /* N latitudes in degrees */
    const ST_double *lon;    /* N longitudes in degrees */
    const ST_double *time;   /* N period values, or NULL (one period) */
    const ST_double *panel;  /* N panel-unit values, or NULL */
    ST_double cutoff;        /* distance cutoff in km, > 0 */
    ST_int bartlett;         /* spatial kernel: 0 uniform, 1 Bartlett */
    ST_double lag;           /* serial (same unit) lag cutoff in periods, >= 0 */
    ST_int acreg;            /* 0 Hsiang's convention, 1 acreg's */
    ST_double lagdist;       /* acreg: periods across which spatial pairs count */
    ST_int hac;              /* acreg: Bartlett weights in time */
    ST_double tscale;        /* the times are time / tscale (the tsset delta, so
                              * that the cutoffs count periods); 1, or 0 for 1 */
} ctools_conley_spec;

typedef struct {
    ST_double pairs;         /* ordered pairs (i, j) with w_ij > 0, i = j included */
    ST_int periods;          /* distinct time values (1 without a time variable) */
    ST_int units;            /* panel units (N without a panel variable) */
} ctools_conley_info;

/* Conley covariance with the conventions above. d holds X_eff, D, the
 * residuals and the weights exactly as for ctools_vce_cluster(); V (d->K
 * square, column-major) receives D M D * dof_adj made symmetric. info may be
 * NULL. Returns 0, 920 (memory) or 498 (invalid input). */
ST_retcode ctools_vce_conley(const ctools_vce_data *d, const ctools_conley_spec *spec,
                             ST_double dof_adj, ST_double *V, ctools_conley_info *info);

/* Reads the specification a wrapper left in Stata scalars named
 * <prefix>conley_cutoff, _bartlett, _lag, _acreg, _lagdist, _hac, _tscale
 * (optional, default 1) and _has_time, _has_panel (the arrays are not set).
 * Returns 0 or 198. */
ST_retcode ctools_conley_read_spec(const char *prefix, ctools_conley_spec *spec,
                                   ST_int *has_time, ST_int *has_panel);

/* Saves info as <prefix>conley_pairs, _periods and _units */
ST_retcode ctools_conley_save_info(const char *prefix, const ctools_conley_info *info);

#endif /* CTOOLS_CONLEY_H */
