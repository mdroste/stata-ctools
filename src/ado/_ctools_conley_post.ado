*! version 1.4.0 20261127 github.com/mdroste/stata-ctools
*! e() of vce(conley) for the HDFE estimators.
* _ctools_conley_post, prefix(name) lat() lon() [time() panel()] kernel()
*     method() cutoff(#) lag(#) lagdist(#) hac(#)
*
* After ereturn post: e(vcetype) Conley, e(title4), and the conley_*
* results (the counts from the plugin's <prefix>conley_* scalars, and
* e(conley_tdelta) when the tsset times were divided by a delta).
program define _ctools_conley_post, eclass
    version 14.1
    syntax, PREFIX(name) LAT(name) LON(name) KERNEL(name) METHOD(name) ///
        CUTOFF(real) LAG(real) LAGDIST(real) HAC(real) [TIME(string) PANEL(string)]
    ereturn local vcetype "Conley"
    if `lag' > 0 ereturn local title4 "and spatial and serial correlation (Conley)"
    else ereturn local title4 "and spatial correlation (Conley)"
    ereturn local conley_lat `lat'
    ereturn local conley_lon `lon'
    ereturn local conley_time `time'
    ereturn local conley_panel `panel'
    ereturn local conley_kernel `kernel'
    ereturn local conley_method `method'
    ereturn scalar conley_cutoff = `cutoff'
    ereturn scalar conley_lag = `lag'
    if "`method'" == "acreg" {
        ereturn scalar conley_lagdist = `lagdist'
        ereturn scalar conley_hac = `hac'
    }
    * the period length the tsset/xtset times were divided by, when not 1
    capture confirm scalar `prefix'conley_tscale
    if !_rc & "`time'" != "" {
        if scalar(`prefix'conley_tscale) != 1 ereturn scalar conley_tdelta = scalar(`prefix'conley_tscale)
    }
    capture ereturn scalar conley_pairs = scalar(`prefix'conley_pairs)
    capture ereturn scalar conley_periods = scalar(`prefix'conley_periods)
    capture ereturn scalar conley_units = scalar(`prefix'conley_units)
end
