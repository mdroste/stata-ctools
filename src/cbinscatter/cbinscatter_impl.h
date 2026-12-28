/*
 * cbinscatter_impl.h
 *
 * Main header for cbinscatter module
 * Part of the ctools Stata plugin suite
 */

#ifndef CBINSCATTER_IMPL_H
#define CBINSCATTER_IMPL_H

#include "stplugin.h"

/*
 * Main entry point for cbinscatter plugin command
 *
 * Called from ctools_plugin.c dispatcher.
 * Expects "compute_bins" or "compute_bins maxbins=N". The latter allows
 * classic discrete residualization to request a larger matrix via caller
 * local __cbinscatter_retry, up to N rows, before storing results.
 *
 * Variables expected in plugin call (in order):
 *   y, x, [controls...], [absorb_vars...], [by_var], [weight_var]
 *
 * Configuration read from Stata scalars:
 *   __cbinscatter_nquantiles, __cbinscatter_linetype, etc.
 *
 * Results stored to Stata:
 *   - Matrix __cbinscatter_bins filled with bin data
 *   - Matrix __cbinscatter_coefs filled with fit coefficients
 *   - Scalars __cbinscatter_N, __cbinscatter_N_dropped, etc.
 */
ST_retcode cbinscatter_main(const char *args);

#endif /* CBINSCATTER_IMPL_H */
