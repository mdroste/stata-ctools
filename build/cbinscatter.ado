*! version 1.7.1 20261227 github.com/mdroste/stata-ctools
*! original: binscatter 7.02 (November 24, 2013) by Michael Stepner
*! original: binsreg 2.2 (August 20, 2026) by Matias D. Cattaneo, Richard K. Crump, Max H. Farrell, and Yingjie Feng
*! original: see help cbinscatter for details

program define cbinscatter, eclass
    version 14.1
    _ctools_protect cbinscatter
    nobreak {
        capture noisily break version `=_caller()': _cbinscatter_run `macval(0)'
        local __ct_rc = _rc
        if "`__ct_saved'" != "" _ctools_protect restore `__ct_saved'
    }
    exit `__ct_rc'
end

program define _cbinscatter_run, eclass
    version 14.1
    * binsreg takes positional controls and a different grammar for
    * absorb(), nbins(), etc. Dispatch before parsing classic syntax.
    if strpos(`"`macval(0)'"', "compat") {
        _parse comma spec rhs : 0
        local original `"`macval(0)'"'
        local 0 `"`macval(rhs)'"'
        syntax [, COMPAT(string) *]
        if "`compat'" == "binsreg" {
            di as txt "note: compat(binsreg) runs your installed binsreg. Sample and selection rules may differ from version 2.2."
            version `=_caller()': binsreg `macval(spec)', `macval(options)'
            exit
        }
        if "`compat'" == "binscatter7" {
            * Exact tie order, sampling RNG stream, cutpoints and legacy errors.
            * Leave the protected file-target mode (compat(binscatter)) distinct.
            version `=_caller()': binscatter `macval(spec)', `macval(options)'
            exit
        }
        if !inlist("`compat'", "", "binscatter") error 198
        local 0 `"`macval(original)'"'
    }
    local before
    capture unab before : _all
    capture noisily _cbinscatter_impl `macval(0)'
    local rc = _rc
    if `rc' {
        local after
        capture unab after : _all
        local added : list after - before
        if "`added'" != "" drop `added'
        _ctools_cleanup cbinscatter
    }
    exit `rc'
end

program define _cbinscatter_impl, eclass
    version 14.1

    * Check observation limit (Stata plugin API limitation)
    if _N > 2147483647 {
        di as error "ctools does not support datasets exceeding 2^31 (2.147 billion) observations"
        di as error "This is a limitation of Stata's plugin API"
        exit 920
    }

    local __cbin_args `"`0'"'
    * binscatter's abbreviations: n() is nquantiles(), m() msymbols(). Its
    * legacy options nbins(), create_xq, x_q(), symbols(), unique() and
    * linetype(noline) are taken as binscatter takes them.
    syntax varlist(min=2 fv) [aw fw pw iw] [if] [in], ///
        [Nquantiles(integer 20)] ///
        [Controls(varlist fv ts)] ///
        [Absorb(varlist)] ///
        [BY(varname)] ///
        [LINEtype(string)] ///
        [DISCrete] ///
        [GENxq(name)] ///
        [SAVEdata(string)] ///
        [REPORTreg] ///
        [NOgraph] ///
        [Verbose] ///
        [METHod(string) COMPAT(string)] ///
        [THReads(integer 0)] ///
        /* Graph options */ ///
        [TITLE(string asis)] ///
        [YTItle(string asis)] ///
        [XTItle(string asis)] ///
        [LEGEND(string asis)] ///
        [COLors(string)] ///
        [Msymbols(string)] ///
        [MLAbels(string asis)] ///
        /* binscatter options */ ///
        [MEDians noAddmean rd(numlist ascending) xq(varname numeric)] ///
        [MColors(string) LColors(string) savegraph(string)] ///
        [randvar(varname numeric) randcut(real 1) randn(integer -1)] ///
        [nbins(integer 20) create_xq x_q(varname numeric) symbols(string) unique(string)] ///
        [*]

    * Several y variables, as binscatter y1 y2 ... x: one binned scatter per
    * y over a common sample, drawn in one graph
    if `: word count `varlist'' > 2 {
        _cbinscatter_multi `__cbin_args'
        exit
    }

    * verbose: wall-clock stamps for the timing breakdown (with several y,
    * each run hands its times to the one breakdown of _cbinscatter_multi)
    local __timing = "`verbose'" != ""
    if `__timing' quietly _ctools_clock __ct_start

    if !inrange(`threads', 0, 256) {
        di as error "cbinscatter: threads() must be between 0 and 256"
        exit 198
    }

    * =========================================================================
    * UPFRONT VALIDATION - check all options before any data manipulation
    * This ensures errors don't leave the dataset in a bad state
    * =========================================================================

    * Own only the frame created by this invocation
    tempname graph_frame

    * binscatter's legacy options, mapped as binscatter maps them
    local __xlast : word `: word count `varlist'' of `varlist'
    _cbinscatter_legacy, xvar(`__xlast') nquantiles(`nquantiles') nbins(`nbins') ///
        genxq(`genxq') `create_xq' xq(`xq') x_q(`x_q') msymbols(`msymbols') ///
        symbols(`symbols') linetype(`linetype') unique(`unique')

    * Validate nquantiles early
    if `nquantiles' < 0 {
        di as error "nquantiles() invalid"
        exit 3300
    }
    if `nquantiles' < 2 {
        di as error "nquantiles() must be greater than or equal to 2"
        exit 198
    }

    * Validate linetype option early
    local linetype_num = 1   // Default to linear
    if "`linetype'" == "" {
        local linetype = "linear"
        local linetype_lower = "linear"
        local linetype_num = 1
    }
    else {
        local linetype_lower = lower("`linetype'")
        if "`linetype_lower'" == "none" | "`linetype_lower'" == "n" {
            local linetype_num = 0
        }
        else if "`linetype_lower'" == "linear" | "`linetype_lower'" == "line" | "`linetype_lower'" == "lfit" {
            local linetype_num = 1
        }
        else if "`linetype_lower'" == "quadratic" | "`linetype_lower'" == "qfit" {
            local linetype_num = 2
        }
        else if "`linetype_lower'" == "cubic" {
            local linetype_num = 3
        }
        else if "`linetype_lower'" == "connect" {
            local linetype_num = 0  // No fit, just connected points
        }
        else {
            di as error "cbinscatter: invalid linetype() option: `linetype'"
            di as error "  valid options: none, linear, qfit, cubic, connect"
            exit 198
        }
    }

    if "`reportreg'" != "" & `linetype_num' == 0 {
        di as error "Cannot specify reportreg when no fit line is being created."
        exit 198
    }
    local connect_opt
    if "`linetype_lower'" == "connect" local connect_opt "connect(l)"

    * Validate method option early (Cattaneo et al. "On Binscatter")
    * 0 = classic (default): residualize both Y and X, bin on residualized X
    * 1 = binsreg: bin on raw X, residualize Y only (conditional means)
    local method_num = 0   // Default to classic
    if "`method'" != "" {
        local method_lower = lower("`method'")
        if "`method_lower'" == "classic" | "`method_lower'" == "c" | "`method_lower'" == "residualize" {
            local method_num = 0
        }
        else if "`method_lower'" == "binsreg" | "`method_lower'" == "b" | "`method_lower'" == "conditional" {
            local method_num = 1
        }
        else {
            di as error "cbinscatter: invalid method() option: `method'"
            di as error "  valid options: classic, binsreg"
            exit 198
        }
    }

    * Validate savedata filename if specified (check directory exists)
    if "`savedata'" != "" {
        * Extract directory path
        local savedir = ""
        local lastslash = max(strpos(reverse("`savedata'"), "/"), strpos(reverse("`savedata'"), "\"))
        if `lastslash' > 0 {
            local savedir = substr("`savedata'", 1, strlen("`savedata'") - `lastslash')
        }
        if "`savedir'" != "" {
            * direxists(): confirm file "dir/." fails for directories on Windows
            mata: st_local("__dirok", strofreal(direxists(st_local("savedir"))))
            if !`__dirok' {
                di as error "cbinscatter: directory does not exist for savedata(): `savedir'"
                exit 601
            }
        }
    }

    * replace and nofastxtile are binscatter's; the rest are twoway options.
    * Without a graph they are checked against twoway, so a typo is an error
    * as it is with the graph.
    _cbinscatter_options, `options'
    local options `"`s(options)'"'
    local savereplace `"`s(replace)'"'
    local fastxtile `"`s(fastxtile)'"'

    * binscatter's options for its own (classic) method. binsreg's method
    * bins raw x per group with regression-adjusted means, which they do not
    * apply to.
    local rand_given = ("`randvar'" != "" | `randcut' != 1 | `randn' != -1)
    if `method_num' == 1 {
        local classic_only
        if "`medians'" != "" local classic_only `classic_only' medians
        if "`addmean'" != "" local classic_only `classic_only' noaddmean
        if "`rd'" != "" local classic_only `classic_only' rd()
        if "`xq'" != "" local classic_only `classic_only' xq()
        if "`randvar'" != "" local classic_only `classic_only' randvar()
        if `randcut' != 1 local classic_only `classic_only' randcut()
        if `randn' != -1 local classic_only `classic_only' randn()
        if "`classic_only'" != "" {
            di as error "cbinscatter: `classic_only' not allowed with method(binsreg)"
            exit 198
        }
    }
    if "`fastxtile'" == "nofastxtile" & `rand_given' {
        di as error "Cannot combine randvar, randcut or randn with nofastxtile"
        exit 198
    }
    if ("`genxq'" != "" & ("`xq'" != "" | "`discrete'" != "")) | ("`xq'" != "" & "`discrete'" != "") {
        di as error "Cannot specify more than one of genxq(), xq(), and discrete simultaneously."
        exit 198
    }
    if "`genxq'" != "" confirm new variable `genxq'
    * As binscatter: nquantiles() cannot be combined with xq() or discrete
    if `nquantiles' != 20 & "`xq'`discrete'" != "" {
        di as error "Cannot specify nquantiles in combination with discrete or an xq variable."
        exit 198
    }
    if "`xq'" != "" {
        * As binscatter checks it, over every observation
        capture assert `xq' == int(`xq') & `xq' > 0
        if _rc {
            di as error "xq() must contain only positive integers."
            exit 198
        }
        * (once for several y: _cbinscatter_multi sets the global after the first)
        if "`controls'`absorb'" != "" & "$CBINSCATTER_NOTES_SHOWN" == "" di as text "warning: xq() is specified in combination with controls() or absorb(). note that binning takes places after residualization, so the xq variable should contain bins of the residuals."
    }
    * binscatter takes quantile bins from a random subsample only when it
    * forms quantile bins (not with xq() or discrete); fastxtile's checks
    local rand_mode = 0
    if `rand_given' & "`xq'`discrete'" == "" {
        if `randn' != -1 {
            if `randcut' != 1 {
                di as error "cannot specify both randcut() and randn()"
                exit 198
            }
            if `randn' < 1 {
                di as error "randn() must be a positive integer"
                exit 198
            }
        }
        else if "`randvar'" == "" & !(`randcut' > 0 & `randcut' < 1) & `randcut' != 1 {
            di as error "if randcut() is specified without randvar(), a uniform r.v. will be generated and randcut() must be in (0,1)"
            exit 198
        }
        local rand_mode = cond("`randvar'" != "", 1, 2)
    }
    if `"`savegraph'"' != "" & "`nograph'" != "" {
        di as error "cbinscatter: savegraph() requires the graph (nograph specified)"
        exit 198
    }
    * savegraph() without replace refuses an existing file, as binscatter does
    if `"`savegraph'"' != "" & "`savereplace'" == "" {
        if regexm(`"`savegraph'"', "\.[a-zA-Z0-9]+$") confirm new file `"`savegraph'"'
        else confirm new file `"`savegraph'.gph"'
    }
    if "`compat'" == "binscatter" & `method_num' error 198
    if `"`savedata'"' != "" {
        _cbinscatter_targets `"`macval(savedata)'"', compat(`compat') binsreg(`method_num') `savereplace'
    }
    if "`nograph'" != "" {
        local check_gropts `"`options'"'
        if `"`title'"' != "" local check_gropts `"`check_gropts' title(`title')"'
        if `"`ytitle'"' != "" local check_gropts `"`check_gropts' ytitle(`ytitle')"'
        if `"`xtitle'"' != "" local check_gropts `"`check_gropts' xtitle(`xtitle')"'
        if `"`legend'"' != "" local check_gropts `"`check_gropts' legend(`legend')"'
        _cbinscatter_check_gropts, `check_gropts'
    }

    * =========================================================================
    * END UPFRONT VALIDATION - now proceed with data processing
    * =========================================================================

    local weight_var ""
    local weight_type = 0

    * Parse variable list
    gettoken depvar xvar : varlist
    local depvar = trim("`depvar'")
    local xvar = trim("`xvar'")

    * Validate that y and x are numeric (not string) - match binscatter rc=109
    capture confirm numeric variable `depvar'
    if _rc {
        di as error "type mismatch"
        exit 109
    }
    capture confirm numeric variable `xvar'
    if _rc {
        di as error "type mismatch"
        exit 109
    }

    local num_absorb : word count `absorb'

    * marksample itself evaluates weights. Freeze an expression before
    * marking, and pass its variable to every outcome and report regression.
    if "`weight'" != "" {
        local wsource = strtrim(substr(`"`macval(exp)'"',2,.))
        capture confirm numeric variable `macval(wsource)', exact
        if _rc | `: word count `macval(wsource)'' != 1 {
            tempvar selected frozen
            mark `selected' `macval(if)' `in'
            quietly generate double `frozen' `macval(exp)' if `selected'
            local exp = "=`frozen'"
            local if if `selected'
            local in
        }
    }
    * Count the requested sample before excluding incomplete observations
    marksample touse, novarlist

    * Stata counts the sample and drops incomplete observations only where
    * the ado needs them before the plugin runs (by-groups, discrete bins,
    * the reportreg regressions, xq() bins, the size of a random subsample);
    * otherwise the plugin does both while it loads
    local stata_sample = ("`by'" != "" | "`discrete'" != "" | ///
        "`reportreg'" != "" | "`xq'" != "" | `rand_mode' > 0)
    if `stata_sample' {
        qui count if `touse'
        local nobs = r(N)
        if `nobs' == 0 {
            di as error "no observations"
            exit 3301
        }
    }

    local check_weights = 0
    if "`weight'" != "" {
        * A weight that is a numeric variable is passed as it is, and the
        * plugin checks it; other expressions are evaluated and checked here
        local wexp = strtrim(substr(`"`exp'"', 2, .))
        capture unab wvar : `wexp', max(1)
        if !_rc capture confirm numeric variable `wvar'
        if !_rc & "`wvar'" == "`wexp'" {
            local weight_var "`wvar'"
            local check_weights = 1
        }
        else {
            tempvar evaluated_weight
            _ctools_weight, generate(`evaluated_weight') touse(`touse') type(`weight') expression(`"`exp'"')
            local weight_var "`evaluated_weight'"
        }
        if "`weight'" == "aweight" local weight_type = 1
        else if "`weight'" == "fweight" local weight_type = 2
        else if "`weight'" == "pweight" local weight_type = 3
        else if "`weight'" == "iweight" local weight_type = 4
    }
    local controls_original `controls'
    local factor_controls 0
    if "`controls'" != "" {
        _cbinscatter_fvops `controls'
        * binsreg evaluates factor-variable terms at 0, the other controls at
        * their means: mark the columns that come from such terms
        local mean_controls
        if `method_num' == 1 & `factor_controls' {
            fvrevar `controls' if `touse', tsonly
            local controls `r(varlist)'
            foreach v of local controls {
                if !strpos("`v'", ".") local mean_controls `mean_controls' `v'
            }
        }
        fvrevar `controls' if `touse'
        local controls `r(varlist)'
    }
    local num_controls : word count `controls'

    * Group IDs must be dense after excluding incomplete observations.
    * absorb() values are labels (numeric or string); the plugin maps each
    * variable to dense levels over the final sample.
    if `stata_sample' {
        markout `touse' `depvar' `xvar' `controls' `weight_var'
        if "`absorb'" != "" markout `touse' `absorb', strok
        if "`by'" != "" markout `touse' `by', strok
        if "`xq'" != "" markout `touse' `xq'
    }

    * randvar()/randcut()/randn(): the quantile cutpoints come from a random
    * subsample of the n observations in the sample, as in binscatter's
    * fastxtile. randn() is a share of n. Without randvar(), binscatter
    * draws runiform() for every observation of the data sorted by the
    * sample and x, so the sample's observation of rank k in x gets draw
    * _N - n + k: those draws, in that order, are passed in observations
    * 1..n, and the plugin gives them to the observations by rank.
    local rand_var
    if `rand_mode' > 0 {
        if "`weight_var'" != "" quietly count if `touse' & `weight_var' > 0 & !missing(`weight_var')
        else quietly count if `touse'
        local rand_n = r(N)
        if `randn' != -1 {
            if `randn' > `rand_n' {
                if "$CBINSCATTER_NOTES_SHOWN" == "" di as text "randn() is larger than the population. using the full population."
                local rand_mode = 0
            }
            else {
                local randcut = `randn' / `rand_n'
                if "`randvar'" != "" {
                    quietly summarize `randvar', meanonly
                    if r(min) < 0 | r(max) > 1 {
                        di as error "with randn(), the randvar specified must be in [0,1] and ought to be uniformly distributed"
                        exit 198
                    }
                }
            }
        }
    }
    if `rand_mode' == 1 {
        tempvar rand_var
        quietly generate byte `rand_var' = `touse' & `randvar' <= `randcut'
    }
    else if `rand_mode' == 2 {
        * The draws are undone if x turns out to be discrete (binscatter then
        * draws nothing)
        local rand_state `"`c(rngstate)'"'
        tempvar rand_draw rand_var
        quietly generate `rand_draw' = runiform()
        if `rand_n' > 0 quietly generate double `rand_var' = `rand_draw'[_n + _N - `rand_n'] in 1/`rand_n'
        else quietly generate double `rand_var' = .
    }
    local num_by_groups = 1
    if "`by'" != "" {
        local by_orig "`by'"
        tempvar by_numeric
        quietly _ctools_group `by' if `touse', generate(`by_numeric') label
        local by "`by_numeric'"
        local num_by_groups = r(N_groups)
        if `num_by_groups' == 0 error 2000
        * binscatter's legend key for each group, byvarname=byvalname: a
        * numeric value as a macro expression evaluates it, or its value
        * label; a string's text (from egen group(), label)
        local by_reps `"`r(reps)'"'
        capture confirm numeric variable `by_orig'
        local by_isnum = !_rc
        local by_vlabel
        if `by_isnum' local by_vlabel : value label `by_orig'
        forval g = 1/`num_by_groups' {
            if `by_isnum' {
                local rep : word `g' of `by_reps'
                local byval = `by_orig'[`rep']
                if "`by_vlabel'" == "" local by_key`g' = `byval'
                else local by_key`g' : label `by_vlabel' `byval'
            }
            else local by_key`g' : label (`by') `g'
        }
    }

    * Load the platform-appropriate ctools plugin if not already loaded
    _ctools_load
    * Stata scopes plugin registrations to the calling ado program.
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    capture confirm number 0

    * Set up parameters via Stata scalars
    scalar __cbinscatter_nquantiles = `nquantiles'
    scalar __cbinscatter_linetype = `linetype_num'
    scalar __cbinscatter_compute_se = 0
    scalar __cbinscatter_discrete = ("`discrete'" != "")
    scalar __cbinscatter_has_controls = (`num_controls' > 0)
    scalar __cbinscatter_num_controls = `num_controls'
    scalar __cbinscatter_factor_controls = `factor_controls'
    scalar __cbinscatter_has_absorb = (`num_absorb' > 0)
    scalar __cbinscatter_num_absorb = `num_absorb'
    scalar __cbinscatter_has_by = ("`by'" != "")
    scalar __cbinscatter_has_weights = (`weight_type' > 0)
    scalar __cbinscatter_weight_type = `weight_type'
    scalar __cbinscatter_verbose = ("`verbose'" != "")
    scalar __cbinscatter_reportreg = ("`reportreg'" != "")
    scalar __cbinscatter_method = `method_num'
    scalar __cbinscatter_maxiter = 10000
    scalar __cbinscatter_tolerance = 1e-10
    * The plugin selects the sample from a marker variable (or, without
    * if/in, from the data alone) rather than from an if condition, which
    * Stata answers one observation at a time
    scalar __cbinscatter_touse_mode = cond(`"`if'`in'"' != "", 1, 2)
    scalar __cbinscatter_check_weights = `check_weights'
    scalar __cbinscatter_addmean = ("`addmean'" == "")
    scalar __cbinscatter_medians = ("`medians'" != "")
    scalar __cbinscatter_has_xq = ("`xq'" != "")
    scalar __cbinscatter_rand_mode = `rand_mode'
    scalar __cbinscatter_randcut = `randcut'
    scalar __cbinscatter_genxq = ("`genxq'" != "")
    local n_rd : word count `rd'
    scalar __cbinscatter_n_rd = `n_rd'
    if `n_rd' > 0 {
        local rd_row : subinstr local rd " " ",", all
        matrix __cbinscatter_rd = (`rd_row')
    }
    if `method_num' == 1 & `factor_controls' {
        matrix __cbinscatter_zeroat = J(1, `num_controls', 0)
        forvalues k = 1/`num_controls' {
            local v : word `k' of `controls'
            if !`: list v in mean_controls' matrix __cbinscatter_zeroat[1, `k'] = 1
        }
    }

    * Create matrices for C plugin to fill
    local bin_rows = `nquantiles' * `num_by_groups'
    local bin_probe
    if "`xq'" != "" {
        * One bin per (group, xq() value)
        quietly _ctools_group `by' `xq' if `touse', count
        local bin_rows = max(1, min(r(N_groups), c(max_matdim)))
    }
    else if "`discrete'" != "" {
        * A residualized x can have more levels than the raw x. Start with
        * a small matrix and let the plugin report the exact size if needed.
        if `method_num' == 0 & `num_controls' + `num_absorb' > 0 {
            local bin_rows = min(256, `nobs')
            if `bin_rows' < min(`nobs', c(max_matdim)) local bin_probe " maxbins=`c(max_matdim)'"
        }
        else {
            quietly _ctools_group `by' `xvar' if `touse', count
            local bin_rows = r(N_groups)
        }
        local bin_rows = max(1, min(`bin_rows', c(max_matdim)))
    }
    else if `bin_rows' > c(max_matdim) {
        * A group has no more bins than observations; above that the bins of
        * every group must fit in one matrix
        local bin_rows = min(`nquantiles', _N) * `num_by_groups'
        if `bin_rows' > c(max_matdim) {
            di as error "cbinscatter: nquantiles() bins for each by() group need more rows than a Stata matrix holds (c(max_matdim) = `c(max_matdim)')"
            _ctools_cleanup cbinscatter
            exit 198
        }
    }
    matrix __cbinscatter_bins = J(`bin_rows', 5, .)
    * With rd(), one fit per group and interval
    if `linetype_num' > 0 {
        matrix __cbinscatter_coefs = J(`num_by_groups' * (`n_rd' + 1), 4, .)
        matrix __cbinscatter_fit_basis = J(`num_by_groups' * (`n_rd' + 1), 6, .)
        matrix __cbinscatter_fit_stats = J(`num_by_groups' * (`n_rd' + 1), 2, .)
    }

    * Build varlist for plugin: y x [controls] [absorb] [by] [weight] [xq]
    * [random subsample] [touse] [genxq]
    local plugin_varlist `depvar' `xvar'
    if "`controls'" != "" {
        local plugin_varlist `plugin_varlist' `controls'
    }
    if "`absorb'" != "" {
        local plugin_varlist `plugin_varlist' `absorb'
    }
    if "`by'" != "" {
        local plugin_varlist `plugin_varlist' `by'
    }
    if `weight_type' > 0 {
        local plugin_varlist `plugin_varlist' `weight_var'
    }
    if "`xq'" != "" {
        local plugin_varlist `plugin_varlist' `xq'
    }
    if `rand_mode' > 0 {
        local plugin_varlist `plugin_varlist' `rand_var'
    }
    if `"`if'`in'"' != "" {
        local plugin_varlist `plugin_varlist' `touse'
    }
    * genxq(): fastxtile's storage type for nquantiles() bins
    if "`genxq'" != "" {
        local xq_type = cond(`nquantiles' <= 100, "byte", cond(`nquantiles' <= 32740, "int", "long"))
        quietly generate `xq_type' `genxq' = .
        local plugin_varlist `plugin_varlist' `genxq'
    }

    * Build threads option string
    local threads_code ""
    if `threads' > 0 {
        local threads_code "threads(`threads')"
    }

    * Call the C plugin (verbose: no iteration count left by an earlier run)
    if `__timing' {
        capture scalar drop __cbinscatter_hdfe_iterations
        quietly _ctools_clock __ct_call
    }
    local __cbinscatter_retry 0
    capture noisily plugin call ctools_plugin `plugin_varlist', ///
        "cbinscatter `threads_code' compute_bins`bin_probe'"

    local plugin_rc = _rc
    if !`plugin_rc' & `__cbinscatter_retry' > 0 {
        * No matrices have been written. Reuse the marked sample once,
        * enforcing the exact capacity on this call.
        if `__timing' {
            foreach __t in load resid bins fit total {
                local __first_`__t' = scalar(__cbinscatter_time_`__t')
            }
        }
        matrix __cbinscatter_bins = J(`__cbinscatter_retry', 5, .)
        capture noisily plugin call ctools_plugin `plugin_varlist', ///
            "cbinscatter `threads_code' compute_bins"
        local plugin_rc = _rc
    }
    if `__timing' quietly _ctools_clock __ct_called
    if `plugin_rc' {
        * The plugin itself reports an empty sample and invalid weights
        capture local reported = scalar(__cbinscatter_reported)
        if _rc local reported = 0
        _ctools_cleanup cbinscatter
        if "`genxq'" != "" {
            capture confirm variable `genxq', exact
            if !_rc drop `genxq'
        }
        if !`reported' {
            * (a by-group with one observation has no fit line)
            if `plugin_rc' == 2001 di as error "insufficient observations"
            else if `plugin_rc' != 1 di as error "cbinscatter: plugin error (rc=`plugin_rc')"
        }
        exit `plugin_rc'
    }
    if !`stata_sample' local nobs = scalar(__cbinscatter_N_touse)
    * An x with no more values than nquantiles() is binned as discrete: as
    * binscatter, no random subsample is drawn and genxq() is not made then
    local discrete_used = scalar(__cbinscatter_discrete_used)
    if `rand_mode' == 2 & `discrete_used' set rngstate `rand_state'
    if "`genxq'" != "" {
        if `discrete_used' {
            drop `genxq'
            di as text `"note: the x-variable has fewer unique values than the number of bins specified (`nquantiles').  It will therefore be treated as discrete, and genxq() will be ignored"'
        }
        else label variable `genxq' "`nquantiles' quantiles of `xvar'"
    }
    if "`discrete'" != "" {
        local bins_used = scalar(__cbinscatter_bins_used)
        if `bins_used' >= 1 & `bins_used' < rowsof(__cbinscatter_bins) {
            matrix __cbinscatter_bins = __cbinscatter_bins[1..`bins_used', 1...]
        }
    }

    * Retrieve results from scalars
    local N_used = scalar(__cbinscatter_N)
    local N_dropped = `nobs' - `N_used'
    local actual_num_groups = scalar(__cbinscatter_num_groups)

    * reportreg prints the underlying fit regressions, as binscatter does.
    * Compute these only on request; plotted estimates remain the plugin's.
    * They use the plugin's sample (marked out above). summarize takes
    * pweights as the aweights they equal for a mean, and areg, which has no
    * iweights, is replaced by regress on dummies. A failure leaves no
    * scratch results behind.
    if "`reportreg'" != "" {
        capture noisily _cbinscatter_reportreg, depvar(`depvar') xvar(`xvar') ///
            touse(`touse') weight(`weight') weightvar(`weight_var') ///
            controls(`controls') absorb(`absorb') by(`by') method(`method_num') ///
            linetype(`linetype_num') groups(`actual_num_groups') rd(`rd') `addmean'
        if _rc {
            local report_rc = _rc
            _ctools_cleanup cbinscatter
            if "`genxq'" != "" {
            capture confirm variable `genxq', exact
            if !_rc drop `genxq'
        }
            exit `report_rc'
        }
    }
    * As binscatter, a side of an rd() break point without observations has
    * no fit line
    else if `linetype_num' > 0 & `n_rd' > 0 {
        forvalues r = 1/`=rowsof(__cbinscatter_coefs)' {
            if missing(__cbinscatter_coefs[`r', 1]) di as error "no observations for one of the fit lines. add 'reportreg' for more info."
        }
    }

    * Display summary
    if `N_dropped' > 0 {
        di as text "(dropped " as result `N_dropped' as text " observations due to missing values)"
    }

    * Create graph if not suppressed
    if `__timing' quietly _ctools_clock __ct_graph
    local graphcmd
    if "`nograph'" == "" {
        * Default colors (same as binscatter)
        local colorlist "navy maroon forest_green dkorange teal cranberry lavender khaki sienna emidblue emerald brown erose gold bluishgray"
        if "`colors'" == "" local colors "`colorlist'"

        * binscatter's marker and line colors: one series without connect
        * marks its bins in the first color and draws its line in the
        * second; otherwise series g takes color g. mcolors() and lcolors()
        * give the lists themselves (a list too short leaves the default).
        local one_series = (`actual_num_groups' == 1 & "`linetype_lower'" != "connect")
        if `"`mcolors'"' == "" {
            if `one_series' local mcolors : word 1 of `colors'
            else local mcolors `colors'
        }
        if `"`lcolors'"' == "" {
            if `one_series' local lcolors : word 2 of `colors'
            else local lcolors `colors'
        }

        * Get bin data from matrix
        tempname binmat
        matrix `binmat' = __cbinscatter_bins
        local nrows = rowsof(`binmat')
        * rd(): one fit per interval between the break points, drawn from
        * the first bin to the first break point, between break points, and
        * from the last to the last bin, with dashed lines at the breaks
        local nint = `n_rd' + 1
        local xlines
        if `n_rd' > 0 local xlines xline(`rd', lpattern(dash) lcolor(gs8))

        * Build scatter commands using scatteri (like binscatter)
        local scatters ""
        local fits ""
        local legend_labels ""
        local legend_order ""
        forval g = 1/`actual_num_groups' {
            local coords ""
            local grp_x_min = .
            local grp_x_max = .
            * scatteri labels each point with text that follows its coordinates
            local marker_label ""
            if `"`mlabels'"' != "" {
                if `actual_num_groups' == 1 {
                    gettoken marker_label : mlabels
                    local marker_label `""`marker_label'""'
                }
                else {
                    local marker_label : word `g' of `mlabels'
                    if `"`marker_label'"' != "" local marker_label `""`marker_label'""'
                }
            }
            forval r = 1/`nrows' {
                if `actual_num_groups' > 1 & `binmat'[`r', 1] != `g' continue
                local yval = `binmat'[`r', 4]
                local xval = `binmat'[`r', 3]
                if `yval' != . & `xval' != . {
                    local coords `"`coords' `yval' `xval' `marker_label'"'
                    * binscatter draws the line from the first bin's x to the
                    * last's (not the extremes, which differ for xq() bins)
                    if `grp_x_min' == . local grp_x_min = `xval'
                    local grp_x_max = `xval'
                }
            }

            local thismcolor : word `g' of `mcolors'
            local thislcolor : word `g' of `lcolors'
            local thissymbol ""
            local symbol : word `g' of `msymbols'
            if "`symbol'" != "" local thissymbol "msymbol(`symbol')"

            local scatters `"`scatters' (scatteri `coords', mcolor(`thismcolor') lcolor(`thislcolor') `thissymbol' `connect_opt')"'
            if `actual_num_groups' > 1 {
                local legend_labels `"`legend_labels' label(`g' `by_orig'=`by_key`g'')"'
                local legend_order "`legend_order' `g'"
            }

            * Fit lines (one per rd() interval), skipping those without a fit
            if `linetype_num' > 0 & `"`coords'"' != "" {
                forval r = 1/`nint' {
                    local row = (`g' - 1) * `nint' + `r'
                    _cbinscatter_fit_expression __cbinscatter_fit_basis `row' `linetype_num'
                    local f `"`r(expression)'"'
                    if `"`f'"' == "" continue
                    local lo = `grp_x_min'
                    local hi = `grp_x_max'
                    if `r' > 1 local lo : word `=`r' - 1' of `rd'
                    if `r' < `nint' local hi : word `r' of `rd'
                    local lo = `lo'
                    local hi = `hi'
                    local fits `"`fits' (function `f', range(`lo' `hi') lcolor(`thislcolor'))"'
                }
            }
        }

        * Legend off for one group; otherwise the default legend, with any
        * legend() options given merged after it
        if `actual_num_groups' == 1 local legend_opt "legend(off)"
        else local legend_opt `"legend(`legend_labels' order(`legend_order'))"'

        * As binscatter does, the defaults come first and the title and
        * legend options given follow them as typed, so suboptions, several
        * lines and empty titles reach twoway unchanged
        local user_gropts
        if `"`title'"' != "" local user_gropts `"`user_gropts' title(`title')"'
        if `"`ytitle'"' != "" local user_gropts `"`user_gropts' ytitle(`ytitle')"'
        if `"`xtitle'"' != "" local user_gropts `"`user_gropts' xtitle(`xtitle')"'
        if `"`legend'"' != "" local user_gropts `"`user_gropts' legend(`legend')"'

        local graphcmd `"twoway `scatters' `fits', graphregion(fcolor(white)) `xlines' ytitle(`depvar') xtitle(`xvar') `legend_opt' `user_gropts' `options'"'

        * twoway's speed depends on the data in memory, even for scatteri:
        * draw from an empty frame (Stata 16 or later) or from one
        * observation of the preserved data
        if c(stata_version) >= 16 {
            local _orig_frame = c(frame)
            capture frame drop `graph_frame'
            frame create `graph_frame'
            frame change `graph_frame'
            capture noisily `graphcmd'
            local _graph_rc = _rc
            * Always clean up frame, even on error
            frame change `_orig_frame'
            capture frame drop `graph_frame'
        }
        else {
            preserve
            qui keep in 1/1
            capture noisily `graphcmd'
            local _graph_rc = _rc
            restore
        }
        if `_graph_rc' {
            _ctools_cleanup cbinscatter
            di as error "cbinscatter: graph generation failed (rc=`_graph_rc')"
            exit `_graph_rc'
        }

        * savegraph(): graph save for .gph (or no extension), else export
        if `"`savegraph'"' != "" {
            local graphextension
            if regexm(`"`savegraph'"', "\.([a-zA-Z0-9]+)$") local graphextension = lower(regexs(1))
            if inlist(`"`graphextension'"', "gph", "") graph save `"`savegraph'"', `savereplace'
            else graph export `"`savegraph'"', as(`graphextension') `savereplace'
        }
    }

    if `__timing' quietly _ctools_clock __ct_graphed

    * savedata() after the graph, as binscatter: a graph error leaves no
    * file written (or replaced) by a failed command
    * Save bin data if requested. The bins are built in a frame of their own
    * (Stata 16 or later), so the data in memory are neither copied nor
    * cleared; before Stata 16 they are preserved (on disk above
    * c(max_preservemem)) and restored.
    if "`savedata'" != "" {
        if `save_dta' {
            if c(stata_version) >= 16 {
                tempname binframe
                frame create `binframe'
                frame `binframe': _cbinscatter_savebins `"`savedata'"' `savereplace'
                frame drop `binframe'
            }
            else {
                preserve
                _cbinscatter_savebins `"`savedata'"' `savereplace'
                restore
            }
        }
        if `save_csv' {
            local bykeys
            forvalues g = 1/`actual_num_groups' {
                local bykeys `"`bykeys' `"`by_key`g''"'"'
            }
            local save_gropts
            if `"`title'"' != "" local save_gropts `"`save_gropts' title(`title')"'
            if `"`ytitle'"' != "" local save_gropts `"`save_gropts' ytitle(`ytitle')"'
            if `"`xtitle'"' != "" local save_gropts `"`save_gropts' xtitle(`xtitle')"'
            if `"`legend'"' != "" local save_gropts `"`save_gropts' legend(`legend')"'
            local save_gropts `"`save_gropts' `options'"'
            local save_coefs
            if `linetype_num' > 0 local save_coefs coefs(__cbinscatter_fit_basis)
            local save_discrete
            if "`discrete'" != "" | `discrete_used' local save_discrete discrete
            local save_connect
            if "`linetype_lower'" == "connect" local save_connect connect
            local save_by
            if "`by_orig'" != "" local save_by by(`by_orig')
            local save_xq
            if "`xq'" != "" local save_xq xq
            _cbinscatter_savecsv, file(`"`savedata'"') yvars(`depvar') xvar(`xvar') ///
                ngroups(`actual_num_groups') bins(__cbinscatter_bins) linetype(`linetype_num') ///
                nquantiles(`nquantiles') `save_xq' ///
                `save_coefs' `save_connect' `save_discrete' rd(`rd') `save_by' bykeys(`bykeys') ///
                colors(`colors') mcolors(`mcolors') lcolors(`lcolors') msymbols(`msymbols') ///
                gropts(`save_gropts') `savereplace'
        }
    }

    * binscatter's e(sample), e(y1_coefs) (each fit's coefficients, x terms
    * first, rows by#:rd#) and, for a numeric by(), e(byvalues)
    markout `touse' `depvar' `xvar' `controls' `weight_var'
    if "`absorb'" != "" markout `touse' `absorb', strok
    if "`by'" != "" markout `touse' `by'
    if "`xq'" != "" markout `touse' `xq'
    tempname ycoefs byvalues
    if `linetype_num' > 0 {
        _cbinscatter_ycoefs __cbinscatter_coefs `ycoefs', linetype(`linetype_num') ///
            ngroups(`actual_num_groups') nrd(`n_rd') xvar(`xvar') `=cond("`by'" != "", "by", "")'
    }
    if "`by_isnum'" == "1" {
        matrix `byvalues' = J(`actual_num_groups', 1, .)
        local by_rows
        forval g = 1/`actual_num_groups' {
            local rep : word `g' of `by_reps'
            matrix `byvalues'[`g', 1] = `by_orig'[`rep']
            local by_rows `by_rows' by`g'
        }
        matrix rownames `byvalues' = `by_rows'
        matrix colnames `byvalues' = `by_orig'
    }

    * Post e() results
    ereturn post, esample(`touse')
    ereturn scalar N = `N_used'
    ereturn scalar N_dropped = `N_dropped'
    ereturn scalar nquantiles = `nquantiles'
    ereturn scalar num_groups = `actual_num_groups'
    ereturn scalar discrete = ("`discrete'" != "" | `discrete_used')
    ereturn matrix bindata = __cbinscatter_bins
    if `linetype_num' > 0 {
        ereturn matrix coefs = __cbinscatter_coefs
        ereturn matrix fit_basis = __cbinscatter_fit_basis
        ereturn matrix fit_stats = __cbinscatter_fit_stats
    }
    if "`reportreg'" != "" {
        ereturn matrix reportreg_b = __cbinscatter_reportreg_b
    }
    ereturn local depvar "`depvar'"
    ereturn local xvar "`xvar'"
    if "`controls'" != "" {
        ereturn local controls "`controls_original'"
    }
    if "`absorb'" != "" {
        ereturn local absorb "`absorb'"
    }
    if "`by'" != "" {
        ereturn local by "`by_orig'"
    }
    ereturn local linetype "`linetype'"
    if `n_rd' > 0 {
        * binscatter's e(rdintervals): each interval's bounds (gt, lt_eq)
        tempname rdintervals
        local rd_col : subinstr local rd " " "\", all
        matrix `rdintervals' = (. \ `rd_col'), (`rd_col' \ .)
        local rd_names
        forvalues r = 1/`=`n_rd' + 1' {
            local rd_names `rd_names' rd`r'
        }
        matrix rownames `rdintervals' = `rd_names'
        matrix colnames `rdintervals' = gt lt_eq
        ereturn matrix rdintervals = `rdintervals'
        ereturn local rd "`rd'"
    }
    if `"`graphcmd'"' != "" ereturn local graphcmd `"`graphcmd'"'
    if `linetype_num' > 0 ereturn matrix y1_coefs = `ycoefs'
    if "`by_isnum'" == "1" ereturn matrix byvalues = `byvalues'
    ereturn local cmd "cbinscatter"
    ereturn local cmdline "cbinscatter `0'"

    * verbose: the timing breakdown (_ctools_timing), before the plugin's
    * scalars are dropped: the plugin's phases (the HDFE iterations of the
    * residualization noted), then Stata's setup up to the call, the call
    * beyond the plugin's own time, the steps after it (reportreg, savedata),
    * the graph and the ereturn posting. A run of _cbinscatter_multi, whose
    * sample marker is $CBINSCATTER_TIMING, hands its times to it instead.
    if `__timing' {
        quietly _ctools_clock __ct_end
        foreach __t in load resid bins fit total {
            local __cb_`__t' 0
            capture confirm scalar __cbinscatter_time_`__t'
            if !_rc local __cb_`__t' = scalar(__cbinscatter_time_`__t')
            if `__cbinscatter_retry' > 0 local __cb_`__t' = `__cb_`__t'' + `__first_`__t''
        }
        local __cb_threads
        local __cb_openmp
        capture confirm scalar __cbinscatter_threads_max
        if !_rc {
            local __cb_threads = scalar(__cbinscatter_threads_max)
            local __cb_openmp = scalar(__cbinscatter_openmp_enabled)
        }
        if `"$CBINSCATTER_TIMING"' != "" & `"`if'"' == `"if $CBINSCATTER_TIMING"' {
            c_local __cbt_run `=`__ct_call' - `__ct_start'' `=`__ct_called' - `__ct_call'' ///
                `__cb_load' `__cb_resid' `__cb_bins' `__cb_fit' `__cb_total' `__cb_threads' `__cb_openmp'
        }
        else {
            * (the iterations of the fixed-effects solver; one absorbed
            * factor is projected out without iterating)
            local __note
            capture confirm scalar __cbinscatter_hdfe_iterations
            if !_rc {
                local __it = scalar(__cbinscatter_hdfe_iterations)
                local __note `""(`__it' iteration`=cond(`__it' == 1, "", "s")')""'
            }
            local __stata `""Pre-plugin setup" `=`__ct_call' - `__ct_start'' "Plugin call overhead" `=`__ct_called' - `__ct_call' - `__cb_total''"'
            local __stata `"`__stata' "Post-plugin results" `=`__ct_graph' - `__ct_called''"'
            if "`nograph'" == "" local __stata `"`__stata' "Graph" `=`__ct_graphed' - `__ct_graph''"'
            local __stata `"`__stata' "ereturn posting" `=`__ct_end' - `__ct_graphed''"'
            local __info `""Method" "`=cond(`method_num' == 1, "binsreg", "classic")'""'
            local __info `"`__info' "Bins" "`=cond(e(discrete), "discrete", "`nquantiles'")'""'
            local __info `"`__info' "Observations" "`N_used'""'
            if "`by'" != "" local __info `"`__info' "By groups" "`actual_num_groups'""'
            _ctools_timing cbinscatter, c("Data load" `__cb_load' "Residualize" `__cb_resid' `__note' ///
                "Bin computation" `__cb_bins' "Line fitting" `__cb_fit') ctotal(`__cb_total') ///
                stata(`__stata') wall(`=`__ct_end' - `__ct_start'') info(`__info') ///
                threads(`__cb_threads') openmp(`__cb_openmp')
        }
    }

    _ctools_cleanup cbinscatter
end

* Evaluate in the solver's coordinate system. Raw x powers can cancel even
* when the fit is exact. Preserve doubles when serializing saved graph code.
* strofreal() writes a decimal point under set dp comma too.
program define _cbinscatter_fit_expression, rclass
    args basis row order
    return local expression ""
    if missing(`basis'[`row', 1], `basis'[`row', 5], `basis'[`row', 6]) exit
    local center : display %24s strofreal(`basis'[`row', 5], "%24.17g")
    local scale : display %24s strofreal(`basis'[`row', 6], "%24.17g")
    local z "((x-(`center'))/(`scale'))"
    local f : display %24s strofreal(`basis'[`row', `order'+1], "%24.17g")
    forvalues j = `order'(-1)1 {
        local a : display %24s strofreal(`basis'[`row', `j'], "%24.17g")
        local f "(`f')*`z'+(`a')"
    }
    return local expression `"`f'"'
end

* binscatter's e(y#_coefs) from cbinscatter's coefficients (columns: constant,
* x, x^2, x^3; one row per group and rd() interval): the x terms from the
* highest power down and _cons, rows by#:rd# (by# and rd# only with by() and
* rd(), and = without rd()), as binscatter names them.
program define _cbinscatter_ycoefs
    version 14.1
    syntax anything(name=mats), linetype(integer) ngroups(integer) nrd(integer) ///
        xvar(string) [by]
    gettoken src mats : mats
    gettoken dst : mats
    tempname row out
    local nint = `nrd' + 1
    forvalues g = 1/`ngroups' {
        forvalues r = 1/`nint' {
            local i = (`g' - 1) * `nint' + `r'
            if `linetype' == 1 matrix `row' = (`src'[`i', 2], `src'[`i', 1])
            else if `linetype' == 2 matrix `row' = (`src'[`i', 3], `src'[`i', 2], `src'[`i', 1])
            else matrix `row' = (`src'[`i', 4], `src'[`i', 3], `src'[`i', 2], `src'[`i', 1])
            if "`by'" != "" matrix roweq `row' = "by`g'"
            if `nrd' matrix rownames `row' = "rd`r'"
            else matrix rownames `row' = "="
            matrix `out' = nullmat(`out') \ `row'
        }
    }
    local terms `xvar' _cons
    local polynomial c.`xvar'
    forvalues power=2/`linetype' {
        local polynomial `polynomial'#c.`xvar'
        if ustrlen("`xvar'") <= 30 local terms `xvar'^`power' `terms'
        else local terms `polynomial' `terms'
    }
    matrix colnames `out' = `terms'
    matrix `dst' = `out'
end

* reportreg: the fit regressions binscatter prints, on cbinscatter's sample.
* Leaves their coefficients, one row per group, in __cbinscatter_reportreg_b.
program define _cbinscatter_reportreg, eclass
    version 14.1
    syntax, depvar(varname) xvar(varname) touse(varname) method(integer) ///
        linetype(integer) groups(integer) [weight(string) weightvar(string) ///
        controls(string) absorb(string) by(string) rd(numlist) noaddmean]
    local ry `depvar'
    local rx `xvar'
    local wt
    local wt_mean
    if "`weight'" != "" {
        local wt [`weight'=`weightvar']
        local wt_mean `wt'
        if "`weight'" == "pweight" local wt_mean [aweight=`weightvar']
    }
    * areg retains singleton FE groups, matching binscatter's residualization.
    * Encode labels for string/negative FE values; additional FEs are dummies,
    * and all of them are with iweights, which areg does not take.
    local report_absorb
    local report_fe
    foreach fe of local absorb {
        local code `fe'
        capture confirm numeric variable `fe'
        if !_rc capture assert inrange(`fe',0,2147483620) & `fe'==int(`fe') if `touse'
        if _rc {
            tempvar report_group
            quietly _ctools_group `fe' if `touse', generate(`report_group')
            local code `report_group'
            local id_`report_group' `fe'
            local codes `codes' `report_group'
            di as text "`report_group' identifies levels of `fe' in ascending order, starting at 1"
        }
        if "`report_absorb'" == "" & "`weight'" != "iweight" local report_absorb `code'
        else local report_fe `report_fe' i.`code'
    }
    if `method' == 0 & "`controls'`absorb'" != "" {
        foreach role in ry rx {
            tempvar resid
            if "`report_absorb'" == "" {
                quietly regress ``role'' `controls' `report_fe' `wt' if `touse'
                quietly predict double `resid' if `touse', residuals
            }
            else {
                quietly areg ``role'' `controls' `report_fe' `wt' if `touse', absorb(`report_absorb')
                quietly predict double `resid' if `touse', residuals
            }
            if "`addmean'" == "" {
                quietly summarize ``role'' `wt_mean' if `touse', meanonly
                quietly replace `resid' = `resid' + r(mean) if `touse'
            }
            local `role' `resid'
        }
    }
    * Fit the same centered powers as the plotted line, separately for
    * each group and RD interval. Only the report is converted to raw x.
    local fitvars
    local terms
    local polynomial c.`xvar'
    forvalues power = 1/`linetype' {
        if `power'==1 local terms `xvar'
        else {
            local polynomial `polynomial'#c.`xvar'
            local terms `polynomial' `terms'
        }
        tempvar z`power'
        quietly generate double `z`power'' = .
        local fitvars `z`power'' `fitvars'
    }
    tempname coefs row covariance center scale
    local nrd : word count `rd'
    forvalues g=1/`groups' {
        local group_if
        if "`by'" != "" local group_if & `by' == `g'
        * rd(): one regression on each side of each break point, as in
        * binscatter (x <= the first, between two, above the last)
        forvalues r = 1/`=`nrd' + 1' {
            local rd_if
            local rd_text
            if `nrd' > 0 {
                local lo
                if `r' > 1 local lo : word `=`r' - 1' of `rd'
                local hi : word `r' of `rd'
                if `r' == 1 {
                    local rd_if & `rx' <= `hi'
                    local rd_text ", RD: `xvar'<=`hi'"
                }
                else if `r' <= `nrd' {
                    local rd_if & `rx' > `lo' & `rx' <= `hi'
                    local rd_text ", RD: `xvar'>`lo' & `xvar'<=`hi'"
                }
                else {
                    local rd_if & `rx' > `lo'
                    local rd_text ", RD: `xvar'>`lo'"
                }
            }
            di as text "Fit regression: `depvar' on `xvar' (group `g'`rd_text')"
            local index = (`g'-1)*(`nrd'+1)+`r'
            scalar `center' = __cbinscatter_fit_basis[`index',5]
            scalar `scale' = __cbinscatter_fit_basis[`index',6]
            if missing(`center',`scale') | `scale'<=0 {
                scalar `center' = 0
                scalar `scale' = 1
            }
            quietly replace `z1' = (`rx'-`center')/`scale' if `touse' `group_if' `rd_if'
            forvalues power = 2/`linetype' {
                quietly replace `z`power'' = `z1'^`power' if `touse' `group_if' `rd_if'
            }
            local cmd regress
            local extra
            local fitcontrols
            if `method' == 1 {
                local fitcontrols `controls' `report_fe'
                if "`report_absorb'" != "" {
                    local cmd areg
                    local extra , absorb(`report_absorb')
                }
            }
            capture quietly `cmd' `ry' `fitvars' `fitcontrols' `wt' if `touse' `group_if' `rd_if' `extra'
            local rc = _rc
            if `rc' == 2000 & `nrd' > 0 {
                matrix `row' = J(1, `linetype' + 1, .)
                matrix colnames `row' = `terms' _cons
            }
            else {
                if `rc' exit `rc'
                mata: _cbinscatter_rawfit("`row'", "`covariance'", `linetype', ///
                    st_numscalar("`center'"), st_numscalar("`scale'"), "`terms'")
                ereturn repost b=`row' V=`covariance', rename buildfvinfo
                di as text "Estimated in centered, scaled `xvar'. Reported in raw powers."
                `cmd'
                matrix `row' = e(b)
            }
            * A group's indicators can differ from the preceding group's
            * in both count and level. Pad absent columns with missing.
            mata: _cbinscatter_addfit("`coefs'", "`row'")
        }
    }
    local names : colfullnames `coefs'
    * Keep factor notation when appending ^2 or ^3 would exceed the
    * length limit for a single Stata name.
    if ustrlen("`xvar'") <= 30 {
        forvalues power = `linetype'(-1)2 {
            local term : word `=`linetype'-`power'+1' of `terms'
            local names : subinstr local names "`term'" "`xvar'^`power'", all word
        }
    }
    foreach code of local codes {
        local names : subinstr local names ".`code'" ".`id_`code''", all
    }
    matrix colnames `coefs' = `names'
    matrix __cbinscatter_reportreg_b = `coefs'
end

version 14.1
mata:
/* T maps coefficients in z=(x-center)/scale to coefficients in x.
   Only the p powers and the constant change. Apply the same map to the
   cross-covariances with all controls, without a full matrix product. */
void _cbinscatter_rawfit(string scalar row, string scalar covariance,
    real scalar p, real scalar center, real scalar scale, string scalar terms)
{
    real matrix T, V
    real rowvector b, ix
    real scalar j, k
    string matrix stripe
    b = st_matrix("e(b)")
    V = st_matrix("e(V)")
    stripe = st_matrixcolstripe("e(b)")
    stripe[1..p,2] = tokens(terms)'
    ix = (1..p, cols(b))
    T = I(p+1)
    /* For k up to three every interior binomial coefficient equals k. */
    for (k=1; k<=p; k++)
        for (j=0; j<=k; j++)
            T[p+1-k,p+1-j] = (j==0 | j==k ? 1 : k) * (-center/scale)^(k-j) / scale^j
    b[ix] = b[ix]*T
    V[.,ix] = V[.,ix]*T
    V[ix,.] = T'*V[ix,.]
    st_matrix(row,b)
    st_matrixcolstripe(row,stripe)
    st_matrix(covariance,makesymmetric(V))
    st_matrixcolstripe(covariance,stripe)
    st_matrixrowstripe(covariance,stripe)
}

/* A level can be the base in one group and estimated in another.
   Stata accepts only one base, and colnumb() ignores omission flags.
   Store a single column per level, zero for the base.
   Strip any "bn" Stata inserted when saving the preceding stripe. */
string matrix _cbinscatter_fitnames(string scalar m)
{
    string matrix names
    real scalar j
    names = st_matrixcolstripe(m)
    for (j=1; j<=rows(names); j++) {
        names[j,2] = regexr(names[j,2], "[bo]n?\.", ".")
        if (substr(names[j,2],1,1)==".")
            names[j,2] = substr(names[j,2],2,.)
    }
    return(names)
}

void _cbinscatter_addfit(string scalar dest, string scalar row)
{
    real matrix prior, values, fresh
    string matrix names, incoming
    real rowvector match
    real scalar j
    prior = st_matrix(dest)
    incoming = _cbinscatter_fitnames(row)
    values = st_matrix(row)
    if (!rows(prior)) names = incoming
    else {
        names = _cbinscatter_fitnames(dest)
        if (names != incoming) {
            fresh = values
            values = J(1,cols(prior),.)
            for (j=1; j<=rows(incoming); j++) {
                match = selectindex(names[.,2]:==incoming[j,2])'
                if (!cols(match)) {
                    names = names \ incoming[j,.]
                    prior = prior,J(rows(prior),1,.)
                    values = values,.
                    match = cols(values)
                }
                values[match[1]] = fresh[j]
            }
        }
        values = prior \ values
    }
    st_matrix(dest,values)
    st_matrixcolstripe(dest,names)
}
end

* Return binscatter's replace (s(replace), which lets savedata() and
* savegraph() overwrite their files) and nofastxtile (s(fastxtile); quantiles
* are always exact, so it only refuses the random-subsample options), and
* the remaining (twoway) options in s(options).
program define _cbinscatter_options, sclass
    version 14.1
    syntax [, REPLACE nofastxtile *]
    sreturn local options `"`options'"'
    sreturn local replace "`replace'"
    sreturn local fastxtile "`fastxtile'"
end

* binscatter 7.02's legacy options, with its notes: nbins() is nquantiles(),
* create_xq is genxq(q_<x>), x_q() is xq(), symbols() is msymbols(),
* linetype(noline) is none, and unique() is ignored. Where binscatter stops
* with r(0) after its message (both the new and the legacy option given),
* this exits with r(198). Sets the mapped locals in the caller.
program define _cbinscatter_legacy
    version 14.1
    syntax, xvar(string) nquantiles(integer) nbins(integer) [genxq(string) create_xq ///
        xq(string) x_q(string) msymbols(string) symbols(string) linetype(string) unique(string)]
    if `nbins' != 20 {
        if `nquantiles' != 20 {
            di as error "Cannot specify both nquantiles() and nbins(): both are the same option, nbins is supported only for backward compatibility."
            exit 198
        }
        di as text "NOTE: legacy option nbins() has been renamed nquantiles(), and is supported only for backward compatibility."
        c_local nquantiles `nbins'
    }
    if "`create_xq'" != "" {
        if "`genxq'" != "" {
            di as error "Cannot specify both genxq() and create_xq: both are the same option, create_xq is supported only for backward compatibility."
            exit 198
        }
        di as text "NOTE: legacy option create_xq has been renamed genxq(), and is supported only for backward compatibility."
        c_local genxq q_`xvar'
    }
    if "`x_q'" != "" {
        if "`xq'" != "" {
            di as error "Cannot specify both xq() and x_q(): both are the same option, x_q() is supported only for backward compatibility."
            exit 198
        }
        di as text "NOTE: legacy option x_q() has been renamed xq(), and is supported only for backward compatibility."
        c_local xq `x_q'
    }
    if `"`symbols'"' != "" {
        if `"`msymbols'"' != "" {
            di as error "Cannot specify both msymbols() and symbols(): both are the same option, symbols() is supported only for backward compatibility."
            exit 198
        }
        di as text "NOTE: legacy option symbols() has been renamed msymbols(), and is supported only for backward compatibility."
        c_local msymbols `symbols'
    }
    if "`linetype'" == "noline" {
        di as text "NOTE: legacy line type 'noline' has been renamed 'none', and is supported only for backward compatibility."
        c_local linetype none
    }
    if `"`unique'"' != "" {
        di as text "NOTE: unique() is no longer a recognized option, and will be ignored. binscatter now considers the x-variable discrete if it has fewer unique values than nquantiles()"
    }
end

* Check twoway options without drawing a graph: a temporary graph of one
* point in an empty frame (Stata 16 or later), dropped at once. name() and
* saving() are left out, so nothing is stored or written.
program define _cbinscatter_check_gropts
    version 14.1
    syntax [, NAME(string asis) SAVing(string asis) *]
    if `"`options'"' == "" exit
    tempname check
    if c(stata_version) >= 16 {
        tempname frame
        frame create `frame'
        capture noisily frame `frame': twoway scatteri 0 0, nodraw `options' name(`check')
        local rc = _rc
        frame drop `frame'
    }
    else {
        capture noisily twoway scatteri 0 0, nodraw `options' name(`check')
        local rc = _rc
    }
    capture graph drop `check'
    if `rc' {
        di as error "cbinscatter: invalid graph option(s)"
        exit `rc'
    }
end

* Resolve every savedata() destination before fitting. In binscatter
* mode the supplied name is always a stem, including its extension.
program define _cbinscatter_targets
    version 14.1
    syntax anything(name=path), binsreg(integer) [COMPAT(string) REPLACE]
    gettoken stem : path
    mata: st_local("base", pathbasename(st_local("stem")))
    local bare = !strpos(`"`base'"', ".")
    local csv = "`compat'" == "binscatter" | (`bare' & !`binsreg')
    local dta = "`compat'" != "binscatter"
    if `csv' {
        if "`replace'" == "" {
            confirm new file `"`macval(stem)'.csv"'
            confirm new file `"`macval(stem)'.do"'
        }
        di as txt `"(bin output files: `macval(stem)'.csv, `macval(stem)'.do)"'
    }
    if `dta' {
        local target `"`macval(stem)'"'
        if `bare' local target `"`macval(stem)'.dta"'
        if "`replace'" == "" confirm new file `"`macval(target)'"'
        if regexm(lower(`"`base'"'), "\.(csv|do)$") {
            di as err "savedata() writes a Stata dataset. Specify .dta or use compat(binscatter) for a CSV and do-file."
            exit 198
        }
        * A literal .dta path explicitly targets that dataset. Other
        * implicit or nonstandard paths must never clobber unrelated files.
        if "`replace'" != "" & !regexm(lower(`"`base'"'), "\.dta$") {
            capture confirm file `"`macval(target)'"'
            if !_rc {
                tempname held
                _return hold `held'
                capture quietly describe using `"`macval(target)'"', varlist
                local own 0
                if !_rc {
                    local own = `"`r(datalabel)'"' == "cbinscatter bin data" & ///
                        inlist("`r(varlist)'", "by_group bin_id x_mean y_mean n_obs", ///
                        "y_index depvar by_group bin_id x_mean y_mean n_obs")
                }
                _return restore `held'
                if !`own' {
                    di as err `"refusing to overwrite `macval(target)'. Specify an explicit .dta target or compat(binscatter)."'
                    exit 602
                }
            }
        }
        di as txt `"(bin dataset: `macval(target)')"'
    }
    c_local save_csv `csv'
    c_local save_dta `dta'
end

* Replace the current dataset with the bins in matrix __cbinscatter_bins and
* save them.
program define _cbinscatter_savebins
    version 14.1
    args savedata replace
    quietly {
        clear
        svmat double __cbinscatter_bins, names(col)
        rename c1 by_group
        rename c2 bin_id
        rename c3 x_mean
        rename c4 y_mean
        rename c5 n_obs
        * Drop empty rows
        drop if missing(bin_id)
        label data "cbinscatter bin data"
        save `"`savedata'"', `replace'
    }
end

* binscatter's savedata(): <file>.csv holds the bin coordinates (the x of
* each by() group, then each y for each group, one row per bin up to
* binscatter's number of bins) and <file>.do reads it, labels the variables
* and redraws the graph with binscatter's twoway command. bins() and coefs()
* name one matrix per y (e(bindata), e(fit_basis));
* bykeys() holds each group's value or value label, as compound-quoted words.
program define _cbinscatter_savecsv
    version 14.1
    syntax, file(string) yvars(string) xvar(string) ngroups(integer) bins(string) ///
        linetype(integer) nquantiles(integer) [coefs(string) connect discrete xq rd(numlist) by(string) ///
        bykeys(string asis) colors(string) mcolors(string) lcolors(string) ///
        msymbols(string) gropts(string asis) replace]
    local ynum : word count `yvars'
    local bynum = `ngroups'
    local x_var `xvar'
    local y_vars `yvars'
    forvalues g = 1/`bynum' {
        gettoken key bykeys : bykeys
        local byvalname`g' `"`key'"'
    }
    * binscatter's scatter points: x and y of each group side by side, the
    * groups padded with missing values to the most bins of one
    local nq = 0
    forvalues j = 1/`ynum' {
        tempname pts`j'
        local m : word `j' of `bins'
        mata: _cbinscatter_pts("`m'", `bynum', "`pts`j''", "`discrete'" != "")
        if `j' == 1 local nq = r_cbin_nq
    }
    capture scalar drop r_cbin_nq
    * binscatter's number of bins: the distinct x values (discrete) or xq()
    * values; for quantile bins the bins formed, or with by() the
    * nquantiles() requested
    if "`by'" != "" & "`discrete'`xq'" == "" local nq = `nquantiles'
    local nq = max(`nq', rowsof(`pts1'))

    * Share each column name between the CSV and its replay script.
    * Switch the whole layout to short names when any suffix would overflow.
    local short 0
    if "`by'" != "" {
        foreach v in `x_var' `y_vars' {
            if ustrlen("`v'_by`bynum'") > 32 local short 1
        }
    }
    local j 0
    foreach v in `x_var' `y_vars' {
        forvalues g=1/`bynum' {
            local col`j'_`g' `v'
            if "`by'" != "" local col`j'_`g' `v'_by`g'
            if `short' local col`j'_`g' bin`j'_by`g'
        }
        local ++j
    }
    * The CSV, as binscatter writes it
    tempname fh
    file open `fh' using `"`file'.csv"', write text `replace'
    forvalues row = 0/`nq' {
        forvalues counter_by = 1/`bynum' {
            if `row' == 0 {
                file write `fh' "`col0_`counter_by'',"
            }
            else {
                if `row' <= `=rowsof(`pts1')' file write `fh' (strtrim(strofreal(`pts1'[`row', `counter_by'*2-1], "%24.17g"))) ","
                else file write `fh' ".,"
            }
        }
        local counter_depvar = 0
        foreach depvar of local y_vars {
            local ++counter_depvar
            forvalues counter_by = 1/`bynum' {
                if `row' == 0 {
                    file write `fh' "`col`counter_depvar'_`counter_by''"
                }
                else {
                    if `row' <= `=rowsof(`pts`counter_depvar'')' file write `fh' (strtrim(strofreal(`pts`counter_depvar''[`row', `counter_by'*2], "%24.17g")))
                    else file write `fh' "."
                }
                if !(`counter_depvar' == `ynum' & `counter_by' == `bynum') file write `fh' ","
            }
        }
        file write `fh' _n
    }
    file close `fh'
    di as text `"(file `file'.csv written containing saved data)"'

    * binscatter's twoway command for the saved variables
    if `"`colors'"' == "" local colors navy maroon forest_green dkorange teal cranberry lavender ///
        khaki sienna emidblue emerald brown erose gold bluishgray
    if `"`mcolors'"' == "" {
        if (`ynum' == 1 & `bynum' == 1 & "`connect'" == "") local mcolors `: word 1 of `colors''
        else local mcolors `colors'
    }
    if `"`lcolors'"' == "" {
        if (`ynum' == 1 & `bynum' == 1 & "`connect'" == "") local lcolors `: word 2 of `colors''
        else local lcolors `colors'
    }
    local connect_opt
    if "`connect'" != "" local connect_opt "c(l)"
    local symbol_prefix
    local symbol_suffix
    if "`msymbols'" != "" {
        local symbol_prefix "msymbol("
        local symbol_suffix ")"
    }
    local c = 0
    local counter_series = 0
    local savedata_scatters
    local legend_labels
    local order
    forvalues counter_by = 1/`bynum' {
        local xind = `counter_by'*2-1
        local yind = `counter_by'*2
        local counter_depvar = 0
        foreach depvar of local y_vars {
            local ++counter_depvar
            local ++c
            local xval = `pts`counter_depvar''[1, `xind']
            local yval = `pts`counter_depvar''[1, `yind']
            if missing(`xval', `yval') continue
            local ++counter_series
            local savedata_scatters `savedata_scatters' (scatter `col`counter_depvar'_`counter_by'' `col0_`counter_by''
            local scatter_options `connect_opt' mcolor(`: word `c' of `mcolors'') lcolor(`: word `c' of `lcolors'') `symbol_prefix'`: word `c' of `msymbols''`symbol_suffix'
            local savedata_scatters `savedata_scatters', `scatter_options')
            if "`by'" == "" {
                if (`ynum' == 1) local legend_labels off
                else local legend_labels `legend_labels' lab(`counter_series' `depvar')
            }
            else {
                if (`ynum' == 1) local legend_labels `legend_labels' lab(`counter_series' `by'=`byvalname`counter_by'')
                else local legend_labels `legend_labels' lab(`counter_series' `depvar': `by'=`byvalname`counter_by'')
            }
            if ("`by'" != "" | `ynum' > 1) local order `order' `counter_series'
        }
    }
    * Fit lines, from the first to the last bin of the group (and between
    * the rd() break points)
    local fits
    if `linetype' > 0 & "`coefs'" != "" {
        local c = 0
        local rdnum = wordcount("`rd'") + 1
        forvalues counter_by = 1/`bynum' {
            local xind = `counter_by'*2-1
            local row0 = `rdnum' * (`counter_by' - 1)
            local counter_depvar = 0
            foreach depvar of local y_vars {
                local ++counter_depvar
                local ++c
                local cm : word `counter_depvar' of `coefs'
                local lb = `pts`counter_depvar''[1, `xind']
                local ub = .
                forvalues r = `=rowsof(`pts`counter_depvar'')'(-1)1 {
                    if `ub' == . local ub = `pts`counter_depvar''[`r', `xind']
                }
                local bounds `lb' `rd' `ub'
                forvalues counter_rd = 1/`rdnum' {
                    local i = `row0' + `counter_rd'
                    _cbinscatter_fit_expression `cm' `i' `linetype'
                    local f `"`r(expression)'"'
                    if `"`f'"' != "" {
                        local leftbound : word `counter_rd' of `bounds'
                        local rightbound : word `=`counter_rd'+1' of `bounds'
                        local fits `fits' (function `f', range(`leftbound' `rightbound') lcolor(`: word `c' of `lcolors''))
                    }
                }
            }
        }
    }
    local xlines
    if "`rd'" != "" local xlines xline(`rd', lpattern(dash) lcolor(gs8))
    if (`ynum' == 1) local ytitle `y_vars'
    else if (`ynum' == 2) local ytitle : subinstr local y_vars " " " and "
    else local ytitle : subinstr local y_vars " " "; ", all
    mata: st_local("gropts", strtrim(st_local("gropts")))
    local savedata_graphcmd twoway `savedata_scatters' `fits', graphregion(fcolor(white)) `xlines' xtitle(`x_var') ytitle(`ytitle') legend(`legend_labels' order(`order')) `gropts'

    * The do-file, as binscatter writes it
    file open `fh' using `"`file'.do"', write text `replace'
    file write `fh' `"import delimited using "`macval(file)'.csv", varnames(1) case(preserve) asdouble"' _n _n
    if "`by'" != "" {
        local j -1
        foreach var in `x_var' `y_vars' {
            local ++j
            forvalues counter_by = 1/`bynum' {
                file write `fh' `"label variable `col`j'_`counter_by'' "`var'; `by'==`byvalname`counter_by''""' _n
            }
        }
        file write `fh' _n
    }
    file write `fh' `"`savedata_graphcmd'"' _n
    file close `fh'
    di as text `"(file `file'.do written containing commands to process saved data)"'
end

capture mata: mata drop _cbinscatter_pts()
mata:
// binscatter's scatter points of one y from cbinscatter's bins (columns
// group, bin, x, y, n): x and y of group g in columns 2g-1 and 2g, padded
// with missing values. r_cbin_nq is binscatter's number of bins: the
// distinct bins overall, or the distinct x values for discrete bins.
void _cbinscatter_pts(string scalar src, real scalar ng, string scalar dst,
    real scalar discrete)
{
    real matrix B, P, G
    real scalar g, n, nr

    B = st_matrix(src)
    B = select(B, B[., 2] :< .)
    nr = 0
    for (g = 1; g <= ng; g++) {
        n = ng > 1 ? sum(B[., 1] :== g) : rows(B)
        if (n > nr) nr = n
    }
    P = J(max((nr, 1)), 2 * ng, .)
    for (g = 1; g <= ng; g++) {
        G = ng > 1 ? select(B, B[., 1] :== g) : B
        if (rows(G)) P[|1, 2*g-1 \ rows(G), 2*g|] = G[., (3, 4)]
    }
    st_matrix(dst, P)
    if (!rows(B)) st_numscalar("r_cbin_nq", 0)
    else st_numscalar("r_cbin_nq", rows(uniqrows(B[., discrete ? 3 : 2])))
}
end

* Several y variables (binscatter y1 ... yk x). As in binscatter, the sample is
* common to all of them, so the bins of x are the same; each y gets its own
* binned means and fit. Each y runs through cbinscatter on that sample
* without a graph, and the series are drawn together: for each by-group,
* one per y, colors in that order, the legend naming the y (and the group),
* and the y titles joined as binscatter joins them.
program define _cbinscatter_multi, eclass
    version 14.1
    syntax varlist(min=3 numeric) [aw fw pw iw] [if] [in], ///
        [Nquantiles(integer 20) Controls(varlist fv ts) Absorb(varlist) BY(varname) ///
         LINEtype(string) DISCrete GENxq(name) SAVEdata(string) REPLACE ///
         REPORTreg NOgraph Verbose METHod(string) THReads(passthru) COMPAT(string) ///
         TITLE(string asis) YTItle(string asis) XTItle(string asis) LEGEND(string asis) ///
         COLors(string) Msymbols(string) MLAbels(string asis) ///
         MEDians noAddmean rd(numlist ascending) xq(varname numeric) ///
         MColors(string) LColors(string) savegraph(string) nofastxtile ///
         randvar(varname numeric) randcut(real 1) randn(integer -1) ///
         nbins(integer 20) create_xq x_q(varname numeric) symbols(string) unique(string) *]
    * verbose: one timing breakdown for all the y, from the runs' own times
    local __timing = "`verbose'" != ""
    if `__timing' quietly _ctools_clock __ct_start

    local nvars : word count `varlist'
    local xvar : word `nvars' of `varlist'
    local yvars : list varlist - xvar
    local ynum : word count `yvars'

    * binscatter's legacy options, once for all the y
    _cbinscatter_legacy, xvar(`xvar') nquantiles(`nquantiles') nbins(`nbins') ///
        genxq(`genxq') `create_xq' xq(`xq') x_q(`x_q') msymbols(`msymbols') ///
        symbols(`symbols') linetype(`linetype') unique(`unique')

    * Parse method() just as in the single-outcome call, including a
    * quoted name. Resolve files before marking the common sample.
    local binsreg = inlist(lower("`method'"), "binsreg", "b", "conditional")
    if "`compat'" == "binscatter" & `binsreg' error 198
    if `"`savedata'"' != "" {
        _cbinscatter_targets `"`macval(savedata)'"', compat(`compat') binsreg(`binsreg') `replace'
    }
    if "`method'" != "" local method method(`method')

    * marksample itself evaluates weights. Freeze an expression before
    * marking, and pass its variable to every outcome and report regression.
    if "`weight'" != "" {
        local wsource = strtrim(substr(`"`macval(exp)'"',2,.))
        capture confirm numeric variable `macval(wsource)', exact
        if _rc | `: word count `macval(wsource)'' != 1 {
            tempvar selected frozen
            mark `selected' `macval(if)' `in'
            quietly generate double `frozen' `macval(exp)' if `selected'
            local exp = "=`frozen'"
            local if if `selected'
            local in
        }
    }
    * The common sample: the qualifiers, every y and x, and what each run
    * marks out itself (controls, absorbed and by variables, weights)
    marksample touse
    if "`controls'" != "" {
        fvrevar `controls' if `touse'
        markout `touse' `r(varlist)'
    }
    if "`absorb'" != "" markout `touse' `absorb', strok
    if "`by'" != "" markout `touse' `by', strok
    if "`xq'" != "" markout `touse' `xq'
    local wgt
    if "`weight'" != "" {
        local wgt [`weight'`exp']
        * marksample has already excluded invalid weights.
    }
    quietly count if `touse'
    if r(N) == 0 {
        di as error "no observations"
        exit 3301
    }

    * savegraph() without replace refuses an existing file, as binscatter does
    if `"`savegraph'"' != "" {
        if "`nograph'" != "" {
            di as error "cbinscatter: savegraph() requires the graph (nograph specified)"
            exit 198
        }
        if "`replace'" == "" {
            if regexm(`"`savegraph'"', "\.[a-zA-Z0-9]+$") confirm new file `"`savegraph'"'
            else confirm new file `"`savegraph'.gph"'
        }
    }

    * As for one y: with nograph the twoway options are still checked
    if "`nograph'" != "" {
        local check_gropts `"`options'"'
        if `"`title'"' != "" local check_gropts `"`check_gropts' title(`title')"'
        if `"`ytitle'"' != "" local check_gropts `"`check_gropts' ytitle(`ytitle')"'
        if `"`xtitle'"' != "" local check_gropts `"`check_gropts' xtitle(`xtitle')"'
        if `"`legend'"' != "" local check_gropts `"`check_gropts' legend(`legend')"'
        _cbinscatter_check_gropts, `check_gropts'
    }

    local copts nquantiles(`nquantiles') `discrete' `reportreg' `verbose' `method' `threads'
    if "`linetype'" != "" local copts `copts' linetype(`linetype')
    local copts `copts' `medians' `addmean' `fastxtile'
    if "`controls'" != "" local copts `copts' controls(`controls')
    if "`absorb'" != "" local copts `copts' absorb(`absorb')
    if "`by'" != "" local copts `copts' by(`by')
    if "`rd'" != "" local copts `copts' rd(`rd')
    if "`xq'" != "" local copts `copts' xq(`xq')
    if "`randvar'" != "" local copts `copts' randvar(`randvar')
    if `randcut' != 1 local copts `copts' randcut(`randcut')
    if `randn' != -1 local copts `copts' randn(`randn')
    * binscatter bins x once for all the y: genxq() comes from the first
    * run, and every run draws the same random subsample (the generator
    * starts each run where it started the first)
    local redraw = (`randcut' != 1 | `randn' != -1) & "`randvar'" == ""
    if `redraw' local rand_state `"`c(rngstate)'"'

    * verbose: each run hands its times back (__cbt_run) while
    * $CBINSCATTER_TIMING names the common sample marker
    if `__timing' {
        quietly _ctools_clock __ct_loop
        foreach __t in setup call load resid bins fit total {
            local __s_`__t' 0
        }
        global CBINSCATTER_TIMING `touse'
    }
    local k = 0
    foreach y of local yvars {
        local ++k
        if `k' > 1 & `redraw' set rngstate `rand_state'
        local first_opts
        if `k' == 1 & "`genxq'" != "" local first_opts genxq(`genxq')
        * binscatter shows its notes once, not once per y
        if `k' == 2 global CBINSCATTER_NOTES_SHOWN 1
        capture noisily cbinscatter `y' `xvar' `wgt' if `touse', nograph `copts' `first_opts'
        local run_rc = _rc
        if `k' == `ynum' | `run_rc' global CBINSCATTER_NOTES_SHOWN
        if `k' == `ynum' | `run_rc' global CBINSCATTER_TIMING
        if `__timing' & !`run_rc' {
            local __run `__cbt_run'
            foreach __t in setup call load resid bins fit total {
                gettoken __v __run : __run
                local __s_`__t' = `__s_`__t'' + `__v'
            }
            gettoken __s_threads __run : __run
            gettoken __s_openmp __run : __run
        }
        if `run_rc' {
            if `k' > 1 & "`genxq'" != "" capture confirm variable `genxq', exact
            if !_rc drop `genxq'
            exit `run_rc'
        }
        tempname bins`k' coefs`k' basis`k'
        matrix `bins`k'' = e(bindata)
        local has_fit = 0
        capture confirm matrix e(coefs)
        if !_rc {
            matrix `coefs`k'' = e(coefs)
            matrix `basis`k'' = e(fit_basis)
            local has_fit = 1
        }
        tempname ycoefs`k'
        local has_ycoefs = 0
        capture confirm matrix e(y1_coefs)
        if !_rc {
            matrix `ycoefs`k'' = e(y1_coefs)
            local has_ycoefs = 1
        }
        if `k' == 1 {
            tempname byvalues
            capture confirm matrix e(byvalues)
            local has_byvalues = !_rc
            if `has_byvalues' matrix `byvalues' = e(byvalues)
            local discrete_used = e(discrete)
        }
        local N = e(N)
        local ngroups = e(num_groups)
        local nq = e(nquantiles)
        * Classified case-insensitively, as the single-y path does
        local ltype = lower("`e(linetype)'")
        local lt_num = cond(inlist("`ltype'", "none", "n", "connect"), 0, ///
            cond(inlist("`ltype'", "quadratic", "qfit"), 2, cond("`ltype'" == "cubic", 3, 1)))
        if "`rd'" != "" {
            tempname rdintervals
            matrix `rdintervals' = e(rdintervals)
        }
    }

    * by() legend keys, as for one y: byvar=value (or its value label)
    if "`by'" != "" {
        tempvar bygroup
        quietly _ctools_group `by' if `touse', generate(`bygroup') label
        local by_reps `"`r(reps)'"'
        capture confirm numeric variable `by'
        local by_isnum = !_rc
        local by_vlabel
        if `by_isnum' local by_vlabel : value label `by'
        forval g = 1/`ngroups' {
            if `by_isnum' {
                local rep : word `g' of `by_reps'
                local byval = `by'[`rep']
                if "`by_vlabel'" == "" local by_key`g' = `byval'
                else local by_key`g' : label `by_vlabel' `byval'
            }
            else local by_key`g' : label (`bygroup') `g'
        }
    }

    if `__timing' quietly _ctools_clock __ct_graph
    if "`nograph'" == "" {
        local colorlist "navy maroon forest_green dkorange teal cranberry lavender khaki sienna emidblue emerald brown erose gold bluishgray"
        if "`colors'" == "" local colors "`colorlist'"
        * With several y every series takes its own color, as in binscatter
        if `"`mcolors'"' == "" local mcolors `colors'
        if `"`lcolors'"' == "" local lcolors `colors'
        local connect_opt
        if "`ltype'" == "connect" local connect_opt "connect(l)"
        local n_rd : word count `rd'
        local nint = `n_rd' + 1
        local xlines
        if `n_rd' > 0 local xlines xline(`rd', lpattern(dash) lcolor(gs8))
        local scatters
        local fits
        local legend_labels
        local legend_order
        local c = 0
        local series = 0
        forval g = 1/`ngroups' {
            forval j = 1/`ynum' {
                local ++c
                local yname : word `j' of `yvars'
                local coords
                local xmin = .
                local xmax = .
                * mlabels(): the ith word labels every marker of the ith series
                local marker_label
                if `"`mlabels'"' != "" {
                    local marker_label : word `c' of `mlabels'
                    if `"`marker_label'"' != "" local marker_label `""`marker_label'""'
                }
                forval r = 1/`=rowsof(`bins`j'')' {
                    if `bins`j''[`r', 1] != `g' continue
                    local yv = `bins`j''[`r', 4]
                    local xv = `bins`j''[`r', 3]
                    if missing(`yv', `xv') continue
                    local coords `"`coords' `yv' `xv' `marker_label'"'
                    * The line runs from the first bin's x to the last's
                    if missing(`xmin') local xmin = `xv'
                    local xmax = `xv'
                }
                if `"`coords'"' == "" continue
                local ++series
                local mc : word `c' of `mcolors'
                local lc : word `c' of `lcolors'
                local sym : word `c' of `msymbols'
                local symopt
                if "`sym'" != "" local symopt msymbol(`sym')
                local scatters `"`scatters' (scatteri `coords', mcolor(`mc') lcolor(`lc') `symopt' `connect_opt')"'
                if "`by'" == "" local legend_labels `"`legend_labels' label(`series' `yname')"'
                else local legend_labels `"`legend_labels' label(`series' `yname': `by'=`by_key`g'')"'
                local legend_order `legend_order' `series'
                if `has_fit' & "`ltype'" != "connect" & "`ltype'" != "none" {
                    forval r = 1/`nint' {
                        local row = (`g' - 1) * `nint' + `r'
                        _cbinscatter_fit_expression `basis`j'' `row' `lt_num'
                        local f `"`r(expression)'"'
                        if `"`f'"' == "" continue
                        local lo = `xmin'
                        local hi = `xmax'
                        if `r' > 1 local lo : word `=`r' - 1' of `rd'
                        if `r' < `nint' local hi : word `r' of `rd'
                        local lo = `lo'
                        local hi = `hi'
                        local fits `"`fits' (function `f', range(`lo' `hi') lcolor(`lc'))"'
                    }
                }
            }
        }
        if `ynum' == 2 local ytitle_def : subinstr local yvars " " " and "
        else local ytitle_def : subinstr local yvars " " "; ", all
        local user_gropts
        if `"`title'"' != "" local user_gropts `"`user_gropts' title(`title')"'
        if `"`ytitle'"' != "" local user_gropts `"`user_gropts' ytitle(`ytitle')"'
        if `"`xtitle'"' != "" local user_gropts `"`user_gropts' xtitle(`xtitle')"'
        if `"`legend'"' != "" local user_gropts `"`user_gropts' legend(`legend')"'
        local graphcmd `"twoway `scatters' `fits', graphregion(fcolor(white)) `xlines' ytitle(`ytitle_def') xtitle(`xvar') legend(`legend_labels' order(`legend_order')) `user_gropts' `options'"'
        if c(stata_version) >= 16 {
            tempname gframe
            local oframe = c(frame)
            frame create `gframe'
            frame change `gframe'
            capture noisily `graphcmd'
            local grc = _rc
            frame change `oframe'
            frame drop `gframe'
        }
        else {
            preserve
            quietly keep in 1/1
            capture noisily `graphcmd'
            local grc = _rc
            restore
        }
        if `grc' {
            di as error "cbinscatter: graph generation failed (rc=`grc')"
            exit `grc'
        }
        if `"`savegraph'"' != "" {
            local graphextension
            if regexm(`"`savegraph'"', "\.([a-zA-Z0-9]+)$") local graphextension = lower(regexs(1))
            if inlist(`"`graphextension'"', "gph", "") graph save `"`savegraph'"', `replace'
            else graph export `"`savegraph'"', as(`graphextension') `replace'
        }
    }

    if `__timing' quietly _ctools_clock __ct_graphed

    * savedata() after the graph, as binscatter: a graph error leaves no
    * file written (or replaced) by a failed command
    if `"`savedata'"' != "" {
        if `save_dta' {
            tempname allbins
            forval j = 1/`ynum' {
                tempname bj
                matrix `bj' = J(rowsof(`bins`j''), 1, `j'), `bins`j''
                if `j' == 1 matrix `allbins' = `bj'
                else matrix `allbins' = `allbins' \ `bj'
            }
            preserve
            quietly {
                clear
                svmat double `allbins'
                rename (`allbins'1 `allbins'2 `allbins'3 `allbins'4 `allbins'5 `allbins'6) ///
                    (y_index by_group bin_id x_mean y_mean n_obs)
                drop if missing(bin_id)
                generate str32 depvar = ""
                forval j = 1/`ynum' {
                    replace depvar = "`: word `j' of `yvars''" if y_index == `j'
                }
                order depvar, after(y_index)
                label data "cbinscatter bin data"
                save `"`savedata'"', `replace'
            }
            restore
        }
        if `save_csv' {
            local bykeys
            local coefs_list
            local bins_list
            forval g = 1/`ngroups' {
                local bykeys `"`bykeys' `"`by_key`g''"'"'
            }
            forval j = 1/`ynum' {
                local bins_list `bins_list' `bins`j''
                if `has_fit' local coefs_list `coefs_list' `basis`j''
            }
            local lt = lower("`ltype'")
            local lt_num = cond(inlist("`lt'", "none", "n", "connect"), 0, ///
                cond(inlist("`lt'", "quadratic", "qfit"), 2, cond("`lt'" == "cubic", 3, 1)))
            local save_coefs
            if `has_fit' & `lt_num' > 0 local save_coefs coefs(`coefs_list')
            local save_discrete
            if `discrete_used' local save_discrete discrete
            local save_connect
            if "`lt'" == "connect" local save_connect connect
            local save_by
            if "`by'" != "" local save_by by(`by')
            local save_gropts
            if `"`title'"' != "" local save_gropts `"`save_gropts' title(`title')"'
            if `"`ytitle'"' != "" local save_gropts `"`save_gropts' ytitle(`ytitle')"'
            if `"`xtitle'"' != "" local save_gropts `"`save_gropts' xtitle(`xtitle')"'
            if `"`legend'"' != "" local save_gropts `"`save_gropts' legend(`legend')"'
            local save_gropts `"`save_gropts' `options'"'
            local save_xq
            if "`xq'" != "" local save_xq xq
            _cbinscatter_savecsv, file(`"`savedata'"') yvars(`yvars') xvar(`xvar') ///
                ngroups(`ngroups') bins(`bins_list') linetype(`lt_num') ///
                nquantiles(`nq') `save_xq' ///
                `save_coefs' `save_connect' `save_discrete' rd(`rd') `save_by' bykeys(`bykeys') ///
                colors(`colors') mcolors(`mcolors') lcolors(`lcolors') msymbols(`msymbols') ///
                gropts(`save_gropts') `replace'
        }
    }

    * binscatter's e(sample), e(y#_coefs) and e(byvalues)
    ereturn post, esample(`touse')
    ereturn scalar N = `N'
    ereturn scalar nquantiles = `nq'
    ereturn scalar num_groups = `ngroups'
    ereturn scalar num_depvars = `ynum'
    ereturn scalar discrete = `discrete_used'
    forval j = 1/`ynum' {
        ereturn matrix bindata_y`j' = `bins`j''
        if `has_fit' {
            ereturn matrix coefs_y`j' = `coefs`j''
            ereturn matrix fit_basis_y`j' = `basis`j''
        }
    }
    if `has_ycoefs' {
        forval j = `ynum'(-1)1 {
            ereturn matrix y`j'_coefs = `ycoefs`j''
        }
    }
    if `has_byvalues' ereturn matrix byvalues = `byvalues'
    ereturn local depvar "`yvars'"
    ereturn local xvar "`xvar'"
    if "`controls'" != "" ereturn local controls "`controls'"
    if "`absorb'" != "" ereturn local absorb "`absorb'"
    if "`by'" != "" ereturn local by "`by'"
    ereturn local linetype "`ltype'"
    if "`rd'" != "" {
        ereturn matrix rdintervals = `rdintervals'
        ereturn local rd "`rd'"
    }
    if "`nograph'" == "" ereturn local graphcmd `"`graphcmd'"'
    ereturn local cmd "cbinscatter"
    ereturn local cmdline `"cbinscatter `0'"'

    * verbose: the timing breakdown (_ctools_timing): the plugin's phases added
    * up over the runs, one for each y; Stata's setup (here and in each run up
    * to its plugin call), the calls beyond the plugin's own time, the steps
    * after them (the rest of the runs, the bins of every y), the graph and
    * the ereturn posting
    if `__timing' {
        quietly _ctools_clock __ct_end
        local __stata `""Pre-plugin setup" `=`__ct_loop' - `__ct_start' + `__s_setup''"'
        local __stata `"`__stata' "Plugin call overhead" `=`__s_call' - `__s_total''"'
        local __stata `"`__stata' "Post-plugin results" `=`__ct_graph' - `__ct_loop' - `__s_setup' - `__s_call''"'
        if "`nograph'" == "" local __stata `"`__stata' "Graph" `=`__ct_graphed' - `__ct_graph''"'
        local __stata `"`__stata' "ereturn posting" `=`__ct_end' - `__ct_graphed''"'
        local __info `""Y variables" "`ynum'" "Method" "`=cond(`binsreg', "binsreg", "classic")'""'
        local __info `"`__info' "Bins" "`=cond(`discrete_used', "discrete", "`nq'")'" "Observations" "`N'""'
        if "`by'" != "" local __info `"`__info' "By groups" "`ngroups'""'
        local __info `"`__info' "Plugin calls" "`ynum'""'
        _ctools_timing cbinscatter, c("Data load" `__s_load' "Residualize" `__s_resid' ///
            "Bin computation" `__s_bins' "Line fitting" `__s_fit') ctotal(`__s_total') ///
            stata(`__stata') wall(`=`__ct_end' - `__ct_start'') info(`__info') ///
            threads(`__s_threads') openmp(`__s_openmp')
    }
end

* Sets the caller's factor_controls: 1 when the controls have factor variables.
* regress then judges collinear controls in the order given.
program define _cbinscatter_fvops
    version 14.1
    syntax varlist(fv ts)
    c_local factor_controls = ("`s(fvops)'" == "true")
end

* ctools-helpers:begin (generated by scripts/sync_release.py from src/ado; edit those files)
* ctools: drop the scalars and matrices a command and its plugin leave behind
* _ctools_cleanup <command> [<command> ...] drops every scalar and matrix
* named __<command>_* or _<command>_*.
program define _ctools_cleanup
    version 14.1
    foreach command of local 0 {
        foreach pattern in __`command'_* _`command'_* {
            local found : all scalars "`pattern'"
            if "`found'" != "" capture scalar drop `found'
            local found : all matrices "`pattern'"
            if "`found'" != "" capture matrix drop `found'
        }
    }
end

* Private monotonic timestamp in seconds; no public Stata timer IDs.
program define _ctools_clock
    version 14.1
    args target
    tempname held
    _return hold `held'
    capture noisily {
        * Once registered, this plugin stays loaded for the Stata session.
        * Resolve its path and check its protocol only on first use (or
        * after discard), rather than searching the ado-path at every lap.
        capture plugin call ctools_clock_plugin, "clock"
        if _rc {
            _ctools_load
            capture program ctools_clock_plugin, plugin using("`__ctools_plugin'")
            if _rc != 0 & _rc != 110 exit _rc
            plugin call ctools_clock_plugin, "clock"
        }
    }
    local rc = _rc
    _return restore `held'
    if `rc' exit `rc'
    c_local `target' `ctools_clock_value'
end

* _ctools_group — group identifiers from the ctools plugin, in place of egen group()
* 
* Usage:  _ctools_group varlist [if] [in], generate(newvar) [label]
* _ctools_group varlist [if] [in], count [strict]
* strict returns plugin errors instead of sorting in Stata.
* 
* Numbers the distinct values of varlist 1, 2, ... in sort order, as
* egen group() does: observations excluded by if/in, or with a missing value
* in any variable of varlist (string "" counts as missing), get missing. The
* new variable is a long labeled "group(varlist)". label also defines a value
* label named after the new variable, with egen group(, label)'s text for
* each group. count only counts the groups. Returns r(N_groups), and with
* label r(reps), one observation number of each group in group order.
* 
* The plugin reads, sorts and numbers the keys. Stata numbers them by sorting
* only when the plugin is unavailable or cannot read a key (strL text over
* 2,045 bytes).

program define _ctools_group, rclass
    version 14.1
    syntax varlist [if] [in], [GENerate(name) LABel COUNT STRICT]
    if ("`generate'" == "") == ("`count'" == "") | ("`label'" != "" & "`generate'" == "") {
        di as error "_ctools_group: specify generate() [label] or count"
        exit 198
    }
    if "`generate'" != "" {
        confirm new variable `generate'
        if "`label'" != "" {
            capture label list `generate'
            if !_rc {
                di as error "default label `generate' already defined"
                exit 110
            }
        }
    }
    local nkeys : word count `varlist'

    local rc = 199
    capture _ctools_load
    if !_rc {
        capture program ctools_plugin, plugin using("`__ctools_plugin'")
        if _rc == 0 | _rc == 110 local rc = 0
    }
    capture confirm number 0
    if !`rc' {
        _ctools_strw `varlist'
        local out ""
        if "`generate'" != "" {
            * The plugin writes every observation of the range, so without in
            * the variable is created without initial values.
            if `"`in'"' == "" mata: (void) st_addvar("long", st_local("generate"), 1)
            else quietly generate long `generate' = .
            local out "out"
        }
        local reps = cond("`label'" != "", "reps", "")
        * Stata answers an if one observation at a time. Without one the
        * plugin skips the check; an if that names a numeric variable (the
        * callers' touse) passes that variable last, as a sample marker the
        * plugin reads in parallel. Any other if is marked first, unless in
        * limits the range (marking covers every observation); that marker is
        * the last variable until it is dropped, which is then free.
        local select "skipif"
        local marker ""
        local marked ""
        local ifcond ""
        if `"`if'"' != "" {
            local select "touse"
            local marker = strtrim(substr(`"`if'"', 3, .))
            capture confirm numeric variable `marker', exact
            if _rc | wordcount(`"`marker'"') != 1 {
                local marker ""
                if `"`in'"' == "" {
                    tempvar marker
                    capture mark `marker' `if'
                    local rc = _rc
                    local marked `marker'
                }
                else {
                    local select ""
                    local ifcond `"`if'"'
                }
            }
        }
        local ctools_group_reps ""
        if !`rc' {
            capture plugin call ctools_plugin `varlist' `generate' `marker' `ifcond' `in', ///
                "group nkeys=`nkeys' `out' `reps' `select'"
            local rc = _rc
        }
        if "`marked'" != "" capture drop `marked'
        * Every failure, Break included, drops the unfilled output variable.
        if `rc' & "`generate'" != "" capture drop `generate'
        if `rc' == 1 exit 1
        if `rc' == 134 {
            di as error "too many values for {bf:label define}"
            exit 134
        }
        if !`rc' {
            local n_groups = scalar(_ctools_group_n)
            local group_reps `"`ctools_group_reps'"'
        }
        capture scalar drop _ctools_group_n
    }
    if `rc' & "`strict'" != "" exit `rc'
    if `rc' {
        _ctools_group_sort `varlist' `if' `in', generate(`generate') `count' `label'
        local n_groups = r(N_groups)
        local group_reps `"`r(reps)'"'
    }

    if "`generate'" != "" {
        if udstrlen("group(`varlist')") > 80 {
            note `generate' : group(`varlist')
            label variable `generate' "see notes"
        }
        else {
            label variable `generate' "group(`varlist')"
        }
        if "`label'" != "" {
            if `n_groups' > 0 {
                mata: _ctools_group_label(st_local("varlist"), st_local("group_reps"), ///
                    st_local("generate"))
            }
            capture label list `generate'
            if !_rc label values `generate' `generate'
        }
    }
    return scalar N_groups = `n_groups'
    * label: the observation number of one observation of each group
    if "`label'" != "" return local reps `"`group_reps'"'
end

* Number groups by sorting in Stata (the data and their sort order are restored).
program define _ctools_group_sort, rclass sortpreserve
    syntax varlist [if] [in], [GENerate(name) COUNT LABel]
    marksample touse, strok
    tempvar order g
    quietly generate long `order' = _n
    sort `touse' `varlist' `order'
    quietly by `touse' `varlist': generate long `g' = (_n == 1) if `touse'
    quietly replace `g' = sum(`g') if `touse'
    quietly summarize `g', meanonly
    return scalar N_groups = cond(r(N), r(max), 0)
    if "`label'" != "" {
        mata: _ctools_group_firsts(st_local("g"), st_local("order"))
        return local reps `"`__reps'"'
    }
    if "`generate'" != "" rename `g' `generate'
end

mata:
/* Original observation number of the first observation of each group. */
void _ctools_group_firsts(string scalar g, string scalar order)
{
    real colvector id, obs, previous, first

    id = st_data(., g)
    obs = st_data(., order)
    st_local("__reps", "")
    if (rows(id) == 0) return
    previous = (rows(id) > 1 ? (. \ id[|1 \ rows(id) - 1|]) : .)
    first = selectindex(id :< . :& (id :!= previous))
    if (rows(first)) st_local("__reps", invtokens(strofreal(obs[first], "%12.0g")'))
}

/*
    Value label of egen group(varlist), label for groups 1..G, from one
    observation of each group (reps, in group order). Each variable
    contributes, separated by spaces: a string's value; a numeric value's
    label text when its value label defines one, otherwise the value
    ("%18.0g" for integers, "%9.0g" or "%9,0g" otherwise). Text is cut to 32
    characters and trimmed, and a string's NUL bytes become \0, which is what
    egen group() does when called under version 16 or earlier, as the ctools
    ado files are.
*/
void _ctools_group_label(string scalar varlist, string scalar reps, string scalar lname)
{
    real rowvector v
    real colvector obs, s
    real scalar i, j
    string scalar fmt, vl
    string colvector x, y

    v = st_varindex(tokens(varlist))
    obs = strtoreal(tokens(reps))'
    if (rows(obs) > 65536) {
        errprintf("too many values for {bf:label define}\n")
        exit(134)
    }
    fmt = (st_global("c(dp)") == "comma" ? "%9,0g" : "%9.0g")
    for (j = 1; j <= cols(v); j++) {
        if (st_isnumvar(v[j])) {
            s = st_data(obs, v[j])
            x = J(rows(s), 1, "")
            vl = st_varvaluelabel(v[j])
            if (vl != "") {
                if (st_vlexists(vl)) x = ustrtrim(usubstr(st_vlmap(vl, s), 1, 32))
            }
            for (i = 1; i <= rows(s); i++) {
                if (x[i] == "") x[i] = strofreal(s[i], (s[i] != trunc(s[i]) ? fmt : "%18.0g"))
            }
        }
        else {
            x = st_sdata(obs, v[j])
            x = usubinstr(x, char(0), "\0", .)
            x = ustrtrim(usubstr(x, 1, 32))
        }
        y = (j == 1 ? x : y :+ " " :+ x)
    }
    st_vlmodify(lname, 1::rows(y), y)
}
end

* Shared plugin loader and identity contract
program define _ctools_load
    version 14.1
    * Not rclass, and findfile's r() is undone, so the caller's r() survives;
    * identity comes back through c_local.
    local __os = c(os)
    local __machine = c(machine_type)
    local __is_mac = 0
    if "`__os'" == "MacOSX" {
        local __is_mac = 1
    }
    else if strpos(lower("`__machine'"), "mac") > 0 {
        local __is_mac = 1
    }

    local __plugin = ""
    if "`__os'" == "Windows" {
        local __plugin "ctools_windows.plugin"
    }
    else if `__is_mac' {
        local __is_arm = 0
        if strpos(lower("`__machine'"), "apple") > 0 | strpos(lower("`__machine'"), "arm") > 0 | strpos(lower("`__machine'"), "silicon") > 0 {
            local __is_arm = 1
        }
        if `__is_arm' == 0 & !strpos(lower("`__machine'"), "intel") & !strpos(lower("`__machine'"), "x86") {
            tempfile __archfile
            quietly shell uname -m > "`__archfile'" 2>&1
            tempname __fh
            file open `__fh' using "`__archfile'", read text
            file read `__fh' __archline
            file close `__fh'
            capture erase "`__archfile'"
            if strpos("`__archline'", "arm64") > 0 {
                local __is_arm = 1
            }
        }
        if `__is_arm' {
            local __plugin "ctools_mac_arm.plugin"
        }
        else {
            local __plugin "ctools_mac_x86.plugin"
        }
    }
    else if "`__os'" == "Unix" {
        local __plugin "ctools_linux.plugin"
    }
    else {
        local __plugin "ctools.plugin"
    }

    * The ado/plugin argument protocol, stamped from config/release.json.
    local __ado_protocol "11"
    local __reinstall `"net install ctools, from("https://raw.githubusercontent.com/mdroste/stata-ctools/main/build") replace"'

    tempname __rhold
    _return hold `__rhold'
    capture findfile `__plugin'
    local __found = (_rc == 0)
    local __path `"`r(fn)'"'
    _return restore `__rhold'
    local __wanted "`__plugin'"
    if !`__found' & "`__plugin'" != "ctools.plugin" local __plugin "ctools.plugin"
    capture program ctools_plugin, plugin using("`__plugin'")
    local __load_rc = _rc
    if `__load_rc' != 0 & `__load_rc' != 110 {
        di as error "ctools: could not load the plugin `__plugin'"
        di as error `"  Stata reports c(os) "`__os'" and c(machine_type) "`__machine'"; ctools selected `__wanted'."'
        if `__found' di as error `"  The plugin file is `__path'."'
        else di as error "  `__wanted' was not found on the ado-path; reinstall ctools."
        di as error "  Stata's plugin loader reported:"
        capture noisily program ctools_plugin, plugin using("`__plugin'")
        if "`__os'" == "Unix" & !`__is_mac' {
            di as error "  The distribution Linux plugin needs x86-64 and glibc 2.17 or later; OpenMP is linked statically."
            di as error "  Run ldd -r on the plugin to inspect missing libraries or symbols."
        }
        else if `__is_mac' {
            di as error "  On macOS, check that the plugin is the notarized ctools release and is not quarantined."
        }
        di as error "  See https://github.com/mdroste/stata-ctools/blob/main/docs/INSTALLATION.md#troubleshooting"
        exit `__load_rc'
    }
    local ctools_plugin_hdfe_screen
    local ctools_plugin_hdfe_markout
    local ctools_plugin_hdfe_fvlevels
    capture plugin call ctools_plugin, "version"
    local __id_rc = _rc
    if `__id_rc' | "`ctools_plugin_protocol'" != "`__ado_protocol'" {
        local __has = cond("`ctools_plugin_protocol'" == "", "none", "`ctools_plugin_protocol'")
        di as error "ctools: the plugin `__plugin' does not match the installed ado files."
        local __ident = cond("`ctools_plugin_version'" == "", "", " (plugin version `ctools_plugin_version', revision `ctools_plugin_revision')")
        di as error "  The ado files need plugin protocol `__ado_protocol'; the loaded plugin reports `__has'`__ident'."
        di as error "  Reinstall ctools so its ado files and plugins come from the same release:"
        di as error `"    `__reinstall'"'
        di as error "  Then restart Stata, because a plugin stays loaded until Stata exits."
        exit 9
    }
    * Stata keeps a loaded plugin until it exits: ctools, update checks this
    * (Windows cannot replace a loaded plugin file)
    global CTOOLS_PLUGIN_LOADED 1
    c_local __ctools_plugin "`__plugin'"
    c_local __ctools_plugin_version "`ctools_plugin_version'"
    c_local __ctools_plugin_revision "`ctools_plugin_revision'"
    c_local __ctools_plugin_protocol "`ctools_plugin_protocol'"
    c_local __ctools_plugin_hdfe_screen = ("`ctools_plugin_hdfe_screen'" == "1")
    c_local __ctools_plugin_hdfe_markout = ("`ctools_plugin_hdfe_markout'" == "1")
    c_local __ctools_plugin_hdfe_fvlevels = ("`ctools_plugin_hdfe_fvlevels'" == "1")
    capture confirm number 0
end

* Protect caller scalars and matrices while the fixed-name plugin interface runs.
* The saved objects live only until the
* matching restore, including across nested invocations of the same command.
program define _ctools_protect
    version 14.1
    args command holder
    if "`command'" == "restore" {
        if "`holder'" == "" exit
        mata: _ctools_putback(`holder')
        mata: mata drop `holder'
        exit
    }
    local scalars
    local matrices
    foreach prefix in _`command'_ __`command'_ {
        local ss : all scalars "`prefix'*"
        local mm : all matrices "`prefix'*"
        local scalars `scalars' `ss'
        local matrices `matrices' `mm'
    }
    if "`scalars'`matrices'" == "" {
        c_local __ct_saved
        exit
    }
    * Only allocate storage on collisions. Reserve a distinct Mata name even
    * when a nested command has the same Stata temporary name.
    local i 0
    local busy 1
    while `busy' {
        local ++i
        local holder _ctools_backup_`i'
        mata: st_local("busy", strofreal(findexternal(st_local("holder")) != NULL))
    }
    mata: `holder' = _ctools_getbackup(tokens(st_local("scalars")), tokens(st_local("matrices")))
    c_local __ct_saved `holder'
end

capture mata: mata drop _ctools_getbackup()
capture mata: mata drop _ctools_putback()
mata:
transmorphic scalar _ctools_getbackup(string rowvector ss, string rowvector mm)
{
    transmorphic scalar saved
    real scalar i
    saved = asarray_create()
    asarray(saved, "scalars", ss)
    asarray(saved, "matrices", mm)
    for (i=1; i<=cols(ss); i++) {
        if (length(st_numscalar(ss[i]))) asarray(saved, "s"+ss[i], st_numscalar(ss[i]))
        else asarray(saved, "s"+ss[i], st_strscalar(ss[i]))
    }
    for (i=1; i<=cols(mm); i++) {
        asarray(saved, "m"+mm[i], st_matrix(mm[i]))
        asarray(saved, "r"+mm[i], st_matrixrowstripe(mm[i]))
        asarray(saved, "c"+mm[i], st_matrixcolstripe(mm[i]))
    }
    return(saved)
}
void _ctools_putback(transmorphic scalar saved)
{
    string rowvector ss, mm
    real scalar i
    transmorphic matrix value
    ss = asarray(saved, "scalars")
    mm = asarray(saved, "matrices")
    for (i=1; i<=cols(ss); i++) {
        value = asarray(saved, "s"+ss[i])
        if (eltype(value) == "real") st_numscalar(ss[i], value)
        else st_strscalar(ss[i], value)
    }
    for (i=1; i<=cols(mm); i++) {
        st_matrix(mm[i], asarray(saved, "m"+mm[i]))
        st_matrixrowstripe(mm[i], asarray(saved, "r"+mm[i]))
        st_matrixcolstripe(mm[i], asarray(saved, "c"+mm[i]))
    }
}
end

* _ctools_strw — set string width metadata for ctools flat buffer optimization
* 
* Usage:  _ctools_strw varlist
* 
* Sets local __ctools_strw in CALLER's scope containing comma-separated
* string variable widths (0 = numeric or strL, >0 = str width e.g. 17 for str17).
* The ctools C plugin reads this local automatically via SF_macro_use
* to enable flat buffer string I/O (eliminates per-string strlen, memcpy,
* and arena atomic CAS overhead).
* 
* Example:
* _ctools_strw `allvars'
* plugin call ctools_plugin `allvars', "mycommand args"
* * C plugin automatically detects __ctools_strw local

capture mata: mata drop _ctools_strw_list()
mata:
void _ctools_strw_list()
{
    string rowvector names, widths
    string scalar type
    real scalar j

    names = tokens(st_local("varlist"))
    widths = J(1, cols(names), "0")
    for (j = 1; j <= cols(names); j++) {
        type = st_vartype(names[j])
        if (substr(type, 1, 3) == "str" & type != "strL")
            widths[j] = substr(type, 4, .)
    }
    st_local("__strw", invtokens(widths, ","))
}
end

program define _ctools_strw
    syntax varlist
    mata: _ctools_strw_list()
    c_local __ctools_strw `__strw'
end

* ctools: the timing breakdown that verbose displays
* _ctools_timing <title> [, C(rows) CTOTal(#) STata(rows) WALL(#) INFO(rows)
*     THReads(#) OPENmp(#)]
* draws the layout every ctools command uses for verbose:
*
*     -------------------------------------------------------
*     <title> timing breakdown:
*     -------------------------------------------------------
*       C plugin internals:
*         Data load:                0.0012 sec
*       -----------------------------------------------------
*         C plugin total:           0.0012 sec
*
*       Stata overhead:
*         Pre-plugin setup:         0.0010 sec
*       -----------------------------------------------------
*         Stata overhead total:     0.0010 sec
*     -------------------------------------------------------
*         Wall clock total:         0.0022 sec
*     -------------------------------------------------------
*
*       Observations:             2000
*
*       Thread diagnostics:
*         OpenMP enabled:                1
*         Max threads available:        16
*     -------------------------------------------------------
*
* c() and stata() hold "label" seconds pairs; each seconds is one number
* (empty or missing shows as 0), optionally followed by a note in
* parentheses shown after it, as in "IRLS loop" 0.31 "(5 iterations)". A
* label that starts with spaces is part of the row above it: it is indented
* by those spaces and left out of the section total. ctotal() defaults to the sum of the C rows and wall() to the
* two totals; give them when the rows do not add up to the measured total.
* The C section is shown when c() or ctotal() is given, the Stata section
* when stata() is. info() holds "label" "value" pairs shown below the totals,
* and threads() (with openmp()) adds the thread diagnostics. Display only:
* r(), s() and e() are left alone.
program define _ctools_timing
    version 14.1
    syntax anything(name=title) [, C(string asis) CTOTal(string) STata(string asis) ///
        WALL(string) INFO(string asis) THReads(string) OPENmp(string)]
    local csum 0
    local ssum 0
    di as text ""
    di as text "{hline 55}"
    di as text `"`title' timing breakdown:"'
    di as text "{hline 55}"
    local hasc = `"`c'"' != "" | "`ctotal'" != ""
    if `hasc' {
        di as text "  C plugin internals:"
        _ctools_timing_rows csum `c'
        if "`ctotal'" == "" local ctotal `csum'
        di as text "  {hline 53}"
        _ctools_timing_rows csum "C plugin total" `ctotal'
    }
    if `"`stata'"' != "" {
        if `hasc' di as text ""
        di as text "  Stata overhead:"
        _ctools_timing_rows ssum `stata'
        di as text "  {hline 53}"
        _ctools_timing_rows ssum "Stata overhead total" `ssum'
    }
    if "`wall'" == "" local wall = `csum' + `ssum'
    di as text "{hline 55}"
    _ctools_timing_rows wall "Wall clock total" `wall'
    di as text "{hline 55}"
    if `"`info'"' != "" {
        di as text ""
        while `"`info'"' != "" {
            gettoken label info : info
            gettoken value info : info
            di as text `"  `label':"' _col(29) as result `"`value'"'
        }
    }
    if "`threads'" != "" {
        di as text ""
        di as text "  Thread diagnostics:"
        if "`openmp'" != "" di as text "    OpenMP enabled:" _col(29) as result %8.0f `openmp'
        di as text "    Max threads available:" _col(29) as result %8.0f `threads'
        di as text "{hline 55}"
    }
end

* _ctools_timing_rows <total> ["label" seconds ["(note)"] ...] shows the rows
* of one section and puts the sum of its top-level seconds in the caller's
* <total>.
program define _ctools_timing_rows
    version 14.1
    gettoken total 0 : 0
    local sum 0
    while `"`0'"' != "" {
        gettoken label 0 : 0
        gettoken value 0 : 0
        if "`value'" == "" | "`value'" == "." local value 0
        local note
        gettoken next rest : 0
        if substr(`"`next'"', 1, 1) == "(" {
            local note `"  `next'"'
            local 0 `"`rest'"'
        }
        local name = strltrim(`"`label'"')
        local indent = strlen(`"`label'"') - strlen(`"`name'"')
        if !`indent' local sum = `sum' + `value'
        di as text _col(`=5 + `indent'') `"`name':"' _col(29) as result %8.4f `value' ///
            " sec" as text `"`note'"'
    }
    c_local `total' `sum'
end

* ctools weight-expression staging; caller owns generate() tempvar
* Sets the caller's local __ctools_wvar to the variable that holds the
* weights: generate(), filled here and checked. With option marked the
* caller's marksample has seen this weight: the sample then leaves out zero
* and missing weights, and Stata has refused negative weights (r(402)) and
* noninteger frequency weights (r(401)). A weight that is one numeric
* variable is then used as it is, and generate() is not created.
program define _ctools_weight
    version 14.1
    syntax, Generate(name) TOUse(varname) TYPE(string) EXPression(string) [MARKED]
    c_local __ctools_wvar `generate'
    if "`marked'" != "" {
        local wexp = strtrim(substr(strtrim(`"`expression'"'), 2, .))
        if `: word count `wexp'' == 1 {
            capture confirm numeric variable `wexp', exact
            if !_rc {
                c_local __ctools_wvar `wexp'
                exit
            }
        }
    }
    confirm new variable `generate'
    quietly generate double `generate' `expression' if `touse'
    markout `touse' `generate'
    quietly count if `generate' <= 0 & `touse'
    if r(N) {
        di as error "ctools: weights must be positive"
        exit 198
    }
    if "`type'" == "fweight" {
        quietly count if `generate' != floor(`generate') & `touse'
        if r(N) {
            di as error "frequency weights must be integers"
            exit 401
        }
    }
end
* ctools-helpers:end
