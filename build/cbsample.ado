*! version 1.7.1 20261227 github.com/mdroste/stata-ctools
*! original: Stata's bsample (bsample.ado 2.0.8, January 17, 2025)
*! original: see help cbsample for details

program define cbsample
    version 14.1
    * Legacy draws use bsample_7; parse the ctools-only options under 14.1.
    if _caller() < 8 {
        _cbsample_version7 `0'
        exit
    }

    * Parse syntax to match bsample exactly:
    * bsample [exp] [if] [in], [strata(varlist) cluster(varlist) idcluster(newvar) weight(varname)]
    syntax [anything(name=n)] [if] [in], [STRata(varlist) CLuster(varlist) IDcluster(string) Weight(varname) Verbose THReads(integer 0) COMPAT(string)]
    if "`compat'" != "" {
        if "`compat'" != "bsample" error 198
        if !inrange(`threads', 0, 256) error 198
        * Keep the no-argument fast draw and every original option intact.
        _cbsample_reference `=_caller()' `0'
        exit
    }
    * Check observation limit (Stata plugin API limitation)
    if _N > 2147483647 {
        di as error "ctools does not support datasets exceeding 2^31 (2.147 billion) observations"
        di as error "This is a limitation of Stata's plugin API"
        exit 920
    }

    if !inrange(`threads', 0, 256) {
        di as error "threads() must be between 0 and 256"
        exit 198
    }

    * verbose: wall-clock stamps around the plugin call (shown by
    * _cbsample_timing)
    local __timing = "`verbose'" != ""
    if `__timing' quietly _ctools_clock __ct_start
    local __wgtvar `weight'
    local weight
    * Only these diagnostics are retained from a previous draw.
    foreach result in direct idmax idrandom n_selected nclusters nobs nstrata ///
        strl threads time_cleanup time_load time_parse time_sample time_sort ///
        time_store time_total total_weight {
        capture scalar drop _cbsample_`result'
    }

    * With no rows, native bsample distinguishes its fast no-option path
    * from explicit count/if/strata/cluster syntax. Let it validate those
    * empty-data cases; no random draws or C transfers are required.
    if _N == 0 {
        local empty_opts
        if "`strata'" != "" local empty_opts `empty_opts' strata(`strata')
        if "`cluster'" != "" local empty_opts `empty_opts' cluster(`cluster')
        if "`__wgtvar'" != "" local empty_opts `empty_opts' weight(`__wgtvar')
        if `"`idcluster'"' != "" local empty_opts `empty_opts' idcluster(`idcluster')
        quietly bsample `n' `if' `in', `empty_opts'
        foreach result in nobs n_selected total_weight nclusters nstrata {
            scalar _cbsample_`result' = 0
        }
        scalar _cbsample_threads = 1
        exit
    }

    local n_exp `"`n'"'

    * A string weight() fails as in bsample: "type mismatch", r(109), when
    * the draw is stored, so after the size and sample checks (with
    * idcluster() bsample reports the idcluster() error first)
    local __wgtstr 0
    if "`__wgtvar'" != "" & `"`idcluster'"' == "" {
        capture confirm numeric variable `__wgtvar'
        local __wgtstr = _rc != 0
    }

    * A stratified draw with no eligible strata has zero weight. An empty
    * unstratified selection in nonempty data is an error instead.
    * Without if, in and strata(), and with no resample size or a number,
    * the sample is every observation: there is no marker to fill and count
    * (a resample size that is an expression is evaluated on the sample).
    capture confirm number `n'
    if `"`if'`in'`strata'"' == "" & (`"`n'"' == "" | !_rc) {
        local touse
        local nobs_sample = _N
    }
    else {
        if `"`if'"' != "" {
            tempvar touse
            _ctools_mark `touse' `macval(if)' `in'
        }
        else marksample touse, novarlist
        markout `touse' `strata', strok
        * bsample leaves the caller's r() in place.
        tempname __rhold
        _return hold `__rhold'
        quietly count if `touse'
        local nobs_sample = r(N)
        _return restore `__rhold'
    }
    * Validate the destination now. Retain an existing ID until the draw
    * and output allocation succeed. bsample has sorted the data by
    * sample, strata and cluster when it reports these errors.
    if `"`idcluster'"' != "" {
        local id_error
        if "`cluster'" == "" local id_error "option idcluster() requires option cluster()"
        else if "`__wgtvar'" != "" local id_error "options idcluster() and weight() may not be combined"
        else if `: word count `idcluster'' != 1 local id_error "idcluster() requires a single variable name"
        else {
            capture confirm new variable `idcluster'
            if _rc {
                capture confirm variable `idcluster', exact
                if _rc local id_error confirm
                else local oldid `idcluster'
            }
        }
        if "`id_error'" != "" {
            if `nobs_sample' < _N {
                tempvar presort
                quietly generate byte `presort' = cond(`touse', 1, .)
                sort `presort' `strata' `cluster', stable
                drop `presort'
            }
            else if "`strata'`cluster'" != "" sort `strata' `cluster', stable
            if "`id_error'" == "confirm" confirm variable `idcluster', exact
            di as error "`id_error'"
            exit 198
        }
    }
    * The resample size is an expression, evaluated as bsample does: on the
    * sample, within each stratum under strata() (so _N counts the stratum)
    * Sizes that differ across strata are stored by stratum in a variable.
    tempvar nsampvar
    if `"`n_exp'"' == "" | `nobs_sample' == 0 local n = 0
    else _cbsample_size n : `"`n_exp'"' "`touse'" "`strata'" `nsampvar' "`cluster'"
    if `nobs_sample' == 0 {
        if "`strata'" == "" {
            * Without clusters bsample evaluates the size on the empty range
            * 1/0: an invalid expression reports its own error (r(111) for
            * an unknown name), a valid one r(198)
            if `"`n_exp'"' != "" & "`cluster'" == "" {
                tempvar __nchk
                quietly generate double `__nchk' = `n_exp' in 1/0
            }
            di as error "cbsample: no observations in sampling sample"
            exit 198
        }
        if "`__wgtvar'" != "" quietly replace `__wgtvar' = 0
        else quietly drop if 1
        if `"`idcluster'"' != "" {
            if "`oldid'" != "" drop `oldid'
            quietly generate byte `idcluster' = .
            label variable `idcluster' "Bootstrap sample cluster id"
            sort `strata'
        }
        foreach result in nobs n_selected total_weight nclusters nstrata {
            scalar _cbsample_`result' = 0
        }
        scalar _cbsample_threads = 1
        exit
    }

    if `__wgtstr' {
        di as error "type mismatch"
        exit 109
    }

    * Load plugin
    _ctools_load
    * Stata scopes plugin registrations to the calling ado program.
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    capture confirm number 0

    * Generate seed from Stata's RNG (respects -set seed-). Pass two exact
    * 31-bit halves: a single ~62-bit value loses digits in a macro. As in
    * bsample, a draw that fails puts the RNG state back.
    local __rngstate = c(rngstate)
    local seed_hi = string(floor(runiform() * 2147483647), "%10.0f")
    local seed_lo = string(floor(runiform() * 2147483647), "%10.0f")

    * Count cluster and strata variables
    local ncluster = 0
    if "`cluster'" != "" {
        local ncluster : word count `cluster'
    }

    local nstrata = 0
    if "`strata'" != "" {
        local nstrata : word count `strata'
    }

    * strL strata() and cluster() values the plugin cannot read (binary, or
    * over 2,045 bytes) are grouped through stand-in ranks in their sort
    * order; Stata's own steps below keep the variables themselves
    local plugin_cluster `cluster'
    local plugin_strata `strata'
    foreach role in cluster strata {
        if "``role''" != "" {
            local stubs
            foreach v of local `role' {
                tempvar stub
                local stubs `stubs' `stub'
            }
            _ctools_strlkey ``role'', generate(`stubs')
            local plugin_`role' `__ctools_keys'
        }
    }

    * Create temporary frequency weight variable. The plugin writes every
    * observation's count (fillall), so it needs no initial values.
    tempvar __cbsample_weight__
    mata: (void) st_addvar("double", st_local("__cbsample_weight__"), 1)
    * idcluster(): the draw also writes each sampled observation's sorted
    * position and its cluster and stratum ordinals. It writes every
    * observation of the sample, and the others are dropped before these
    * are read, so they need no initial values either.
    if `"`idcluster'"' != "" {
        tempvar __cbsample_pos__ __cbsample_cl__ __cbsample_st__ __cbsample_key__
        foreach v in pos cl st {
            mata: (void) st_addvar("double", st_local("__cbsample_`v'__"), 1)
        }
    }

    * Get ALL variables and find indices. The sample marker goes last, in
    * place of an if: Stata answers an if one observation at a time, while
    * the plugin reads the marker in parallel.
    unab allvars : *
    local allvars : list allvars - touse
    local freq_idx = 0
    local size_idx = 0
    local id_opts
    local idx = 1
    foreach v of local allvars {
        if ("`v'" == "`__cbsample_weight__'") {
            local freq_idx = `idx'
        }
        if "`n'" == "var" & "`v'" == "`nsampvar'" local size_idx = `idx'
        if "`v'" == "`__wgtvar'" local wgt_idx = `idx'
        if `"`idcluster'"' != "" {
            if "`v'" == "`__cbsample_pos__'" local id_opts `id_opts' posidx=`idx'
            if "`v'" == "`__cbsample_cl__'" local id_opts `id_opts' clidx=`idx'
            if "`v'" == "`__cbsample_st__'" local id_opts `id_opts' stidx=`idx'
        }
        local ++idx
    }
    * bsample numbers the cluster copies across strata under version 14 or
    * later, within each stratum otherwise
    if `"`idcluster'"' != "" & _caller() > 13 local id_opts `id_opts' iduniq

    * Build cluster variable indices
    local cluster_indices ""
    if "`cluster'" != "" {
        foreach cv of local plugin_cluster {
            local idx = 1
            foreach v of local allvars {
                if ("`v'" == "`cv'") {
                    local cluster_indices "`cluster_indices' `idx'"
                    continue, break
                }
                local ++idx
            }
        }
    }

    * Build strata variable indices
    local strata_indices ""
    if "`strata'" != "" {
        foreach sv of local plugin_strata {
            local idx = 1
            foreach v of local allvars {
                if ("`v'" == "`sv'") {
                    local strata_indices "`strata_indices' `idx'"
                    continue, break
                }
                local ++idx
            }
        }
    }

    * Build options
    if "`n'" == "var" local n_s 0
    else local n_s = strtrim(string(`n', "%20.0f"))
    local opts "n=`n_s' seedhi=`seed_hi' seedlo=`seed_lo' `id_opts' fillall"
    * Without weight(), the counts are stored less one (-1: not drawn), the
    * form the expansion pass below reads
    if "`__wgtvar'" == "" local opts "`opts' copies"
    if `size_idx' local opts "`opts' sizeidx=`size_idx'"
    * weight(): the plugin stores the counts in the variable itself when they
    * all fit its storage type exactly, without the promotion replace would
    * make, which saves the replace below. Not for a sort key (replace
    * forgets the sort order when it changes one) or a frame alias (stores
    * into it have no effect).
    if "`__wgtvar'" != "" {
        local __wtype : type `__wgtvar'
        local __wmax = cond("`__wtype'" == "double", 9007199254740992, ///
            cond("`__wtype'" == "float", 16777216, cond("`__wtype'" == "long", 2147483620, ///
            cond("`__wtype'" == "int", 32740, 100))))
        local __wsorted : sortedby
        local __walias 0
        if c(stata_version) >= 18 {
            mata: st_local("__walias", strofreal(st_isalias(st_local("__wgtvar"))))
        }
        if !`: list posof "`__wgtvar'" in __wsorted' & !`__walias' {
            local opts "`opts' directidx=`wgt_idx' directmax=`__wmax'"
        }
    }
    if "`verbose'" != "" local opts "`opts' verbose"
    if `nobs_sample' == _N local opts "`opts' skipif"
    else local opts "`opts' touse"

    local threads_opt ""
    if `threads' > 0 {
        local threads_opt "threads(`threads')"
    }

    * Call plugin with ALL variables
    if `__timing' quietly _ctools_clock __ct_call
    * The plugin's own store into the weight() variable does not mark the data
    * changed, as replace does. Marked here also after a store that failed or
    * was stopped by Break, which may have written some of the counts.
    local __direct 0
    * The arguments go through a local: a long list of group variables exceeds
    * Stata's limit on the plugin argument.
    local __ctools_args "`threads_opt' `freq_idx' `ncluster' `nstrata' `cluster_indices' `strata_indices' `opts'"
    nobreak {
        capture noisily break plugin call ctools_plugin `allvars' `touse', "cbsample argslocal"
        local __rc = _rc
        if "`__wgtvar'" != "" {
            capture local __direct = scalar(_cbsample_direct)
            if `__direct' mata: st_updata(1)
        }
    }
    if `__rc' {
        set rngstate `__rngstate'
        exit `__rc'
    }
    if `__timing' quietly _ctools_clock __ct_post

    * Handle output based on weight option (match bsample behavior exactly)
    if "`__wgtvar'" != "" {
        * weight() specified: copy weights to user's variable, keep all obs,
        * unless the plugin stored them there itself
        if !`__direct' quietly replace `__wgtvar' = `__cbsample_weight__'
    }
    else {
        * The draw already computed the exact expansion count. Check Stata's
        * own limit before dropping a row, including draws without an ID.
        if scalar(_cbsample_total_weight) > c(max_N_theory) exit 901
        if `"`idcluster'"' != "" & scalar(_cbsample_total_weight) > 2147483647 {
            di as error "cbsample: expanded data exceed the plugin observation limit"
            exit 920
        }
        * No weight(): expand data to match bsample behavior.
        * No copy of the data is kept, as in bsample: an error from the first
        * dropped observation on leaves the observations dropped or expanded
        * so far. Break waits until the sample is complete.
        nobreak {
            if `"`idcluster'"' != "" {
                local idmax = scalar(_cbsample_idmax)
                local idtype = cond(`idmax' <= 100, "byte", cond(`idmax' <= 32740, "int", cond(`idmax' <= 2147483620, "long", "double")))
                * (the temporary key first: if either variable cannot be added,
                * no idcluster() variable is left behind)
                quietly generate double `__cbsample_key__' = .
                if "`oldid'" == "" quietly generate `idtype' `idcluster' = .
                else {
                    tempvar readyid
                    quietly generate `idtype' `readyid' = .
                    drop `oldid'
                    rename `readyid' `idcluster'
                }
                format `idcluster' %8.0g
            }
            * Drop observations with zero weight first (stored as -1).
            * st_keepobsif() takes the flags without evaluating an expression
            * for each observation: about half the time of drop if.
            mata: st_keepobsif(st_data(., st_local("__cbsample_weight__")) :>= 0)
            * Expand based on weight (creates duplicates for weight > 1):
            * each observation's extra copies after the last observation, in
            * order, as expand adds them. The plugin writes them in a
            * parallel pass, except with a strL variable (which it cannot
            * write) or e(sample) in memory (a hidden column it cannot copy).
            * It writes only the new observations, so if it fails they are
            * dropped and expand runs instead.
            local __rows = _N
            local __total = scalar(_cbsample_total_weight)
            if `__total' > `__rows' {
                local __esample : e(functions)
                local __viaplugin = !scalar(_cbsample_strl) & !`: list posof "sample" in __esample'
                if `__viaplugin' {
                    unab __copyvars : *
                    local __copyvars : list __copyvars - __cbsample_weight__
                    _ctools_strw `__copyvars' `__cbsample_weight__'
                    capture {
                        * expand forgets the sort order when it adds
                        * observations: so does this one-observation expand
                        expand 2 in l
                        set obs `__total'
                        plugin call ctools_plugin `__copyvars' `__cbsample_weight__', ///
                            "cbsample `threads_opt' expandpass rows=`__rows'"
                    }
                    if _rc {
                        if _N > `__rows' quietly drop in `=`__rows' + 1'/l
                        local __viaplugin 0
                    }
                }
                if !`__viaplugin' {
                    capture noisily quietly expand `__cbsample_weight__' + 1
                    if _rc {
                        local __rc = _rc
                        _cbsample_incomplete
                        exit `__rc'
                    }
                }
            }
            if `"`idcluster'"' != "" {
                local id_pass "seedhi=`seed_hi' seedlo=`seed_lo'"
                if _caller() > 13 local id_pass "`id_pass' iduniq"
                if scalar(_cbsample_idrandom) local id_pass "`id_pass' idrandom"
                * (validation hook: the pass failing as it would without memory)
                if "$CTOOLS_cbsample_fault" == "idpass" local __rc 920
                else {
                    capture noisily plugin call ctools_plugin `__cbsample_pos__' `__cbsample_cl__' `__cbsample_st__' ///
                        `idcluster' `__cbsample_key__', "cbsample idpass `id_pass'"
                    local __rc = _rc
                }
                if `__rc' {
                    _cbsample_incomplete
                    exit `__rc'
                }
                label variable `idcluster' "Bootstrap sample cluster id"
                * bsample's row order: strata, id, then the observation
                * order. The variables of the draw are done with, so they
                * need not move with the rows.
                drop `__cbsample_weight__' `__cbsample_pos__' `__cbsample_cl__' `__cbsample_st__'
                * The key tells the rows apart, so any sort by it gives one
                * order. From about 300,000 rows csort is several times
                * faster than sort; below that its setup costs more. If
                * csort fails, it leaves the data as they were.
                local sorted = 0
                if _N >= 300000 {
                    local thr
                    if `threads' > 0 local thr ", threads(`threads')"
                    tempname __rsort
                    _return hold `__rsort'
                    capture confirm scalar _csort_held
                    local hadheld = !_rc
                    capture csort `strata' `__cbsample_key__' `thr'
                    local sorted = _rc == 0
                    _return restore `__rsort'
                    if !`hadheld' capture scalar drop _csort_held
                }
                if !`sorted' sort `strata' `__cbsample_key__'
            }
        }
    }

    if `__timing' {
        local note "(copy weights)"
        if "`__wgtvar'" == "" local note "(drop zeros + expand)"
        if "`__wgtvar'" == "" & `"`idcluster'"' != "" local note "(drop zeros, expand, ids)"
        _cbsample_timing `__ct_start' `__ct_call' `__ct_post' `=`ncluster' + `nstrata'' "`note'"
    }
end

* The message for an error after the first observation was dropped
program define _cbsample_incomplete
    di as error "cbsample: the dataset now holds an incomplete bootstrap sample; reload the data"
end

* verbose: the timing breakdown (_ctools_timing). The C rows are the
* plugin's phases (the sort only with cluster() or strata()); the Stata rows
* are the setup up to the plugin call, the call beyond the plugin's own
* time, and the steps after it (with idcluster(), a second plugin call that
* numbers the clusters). The stored counts and times stay; the scalars saved
* for verbose alone are dropped. Not rclass.
program define _cbsample_timing
    version 14.1
    args start call post ngroupvars note
    quietly _ctools_clock now
    foreach p in load sort sample store total {
        local `p' = scalar(_cbsample_time_`p')
    }
    * (saved for verbose only: a plugin older than this ado saves none)
    foreach s in time_parse time_cleanup threads_max openmp_enabled {
        local `s' = cond(substr("`s'", 1, 5) == "time_", "0", "")
        capture confirm scalar _cbsample_`s'
        if !_rc {
            local `s' = scalar(_cbsample_`s')
            scalar drop _cbsample_`s'
        }
    }
    local rows `""Argument parsing" `time_parse' "Data load" `load'"'
    if `ngroupvars' local rows `"`rows' "Sort groups" `sort'"'
    local rows `"`rows' "Sampling" `sample' "Data store" `store' "Counts and cleanup" `time_cleanup'"'
    _ctools_timing cbsample, c(`rows') ctotal(`total') ///
        stata("Pre-plugin setup" `=`call' - `start'' ///
        "Plugin call overhead" `=`post' - `call' - `total'' ///
        "Post-plugin cleanup" `=`now' - `post'' `"`note'"') wall(`=`now' - `start'') ///
        info("Eligible obs" `=scalar(_cbsample_nobs)' ///
        "Selected" `=scalar(_cbsample_n_selected)' ///
        "Total weight" `=scalar(_cbsample_total_weight)' ///
        "Clusters" `=scalar(_cbsample_nclusters)' "Strata" `=scalar(_cbsample_nstrata)' ///
        "Threads used" `=scalar(_cbsample_threads)') ///
        threads(`threads_max') openmp(`openmp_enabled')
end

* bsample_7, without the ctools-only options
program define _cbsample_version7
    _cbsample_reference 7 `0'
end

program define _cbsample_reference
    gettoken caller 0 : 0
    syntax [anything(everything)] [, Verbose THReads(integer 0) COMPAT(string) *]
    if !inlist("`compat'", "", "bsample") error 198
    if `"`options'"' != "" local options `", `options'"'
    if `caller' < 8 bsample_7 `anything' `options'
    else version `caller', missing: bsample `anything' `options'
end

* The resample size bsample takes from [exp]: constant (within each stratum
* under strata()), an integer, and greater than zero. Stata evaluates _N in
* the sample (strata: in the stratum). Sizes that differ across strata are
* stored by observation in the new variable sizevar and macname is "var".
program define _cbsample_size
    args macname colon exp touse strata sizevar cluster
    capture confirm number `exp'
    if !_rc {
        local values `exp'
        local constant 1
    }
    else if "`strata'" == "" {
        * bsample evaluates subscripts after moving eligible rows first.
        * Preserve restores the caller's observation order on success or error.
        preserve
        tempvar nsamp eligible
        quietly generate byte `eligible' = !`touse'
        sort `eligible' `cluster', stable
        quietly generate double `nsamp' = (`exp') if `touse'
        mata: __cb_v = st_data(., st_local("nsamp"), st_local("touse")); ///
            st_local("constant", strofreal(all(__cb_v :== __cb_v[1]))); ///
            st_local("values", strofreal(__cb_v[1], "%21.0g"))
        mata: mata drop __cb_v
        restore
    }
    else {
        * bsample evaluates the expression by stratum, the data sorted by
        * (strata, cluster) with ties in their order
        quietly generate double `sizevar' = .
        preserve
        tempvar nsamp first obs
        quietly generate double `obs' = _n
        quietly keep if `touse'
        sort `strata' `cluster', stable
        quietly by `strata': generate double `nsamp' = (`exp')
        quietly by `strata': generate byte `first' = _n == 1
        quietly by `strata': replace `first' = . if `nsamp' != `nsamp'[1]
        quietly count if missing(`first')
        local constant = r(N) == 0
        mata: __cb_v = uniqrows(st_data(., st_local("nsamp"), st_local("first"))); ///
            st_local("values", invtokens(strofreal(__cb_v', "%21.0g")))
        if `constant' & `: word count `values'' > 1 {
            mata: __cb_s = st_data(., (st_local("obs"), st_local("nsamp")))
        }
        mata: mata drop __cb_v
        restore
        if !`constant' {
            capture drop `sizevar'
            di as error "expression: `exp': is not constant within strata"
            exit 198
        }
    }
    if !`constant' {
        di as error "expression: `exp': is not constant"
        exit 198
    }
    * bsample checks every size is an integer, then that every size is
    * greater than zero
    foreach value of local values {
        if !(abs(`value' - int(`value')) < 1e-7) {
            capture mata: mata drop __cb_s
            capture drop `sizevar'
            di as error "expression: `exp': is not an integer"
            exit 198
        }
    }
    foreach value of local values {
        if !(`value' > 0) {
            capture mata: mata drop __cb_s
            capture drop `sizevar'
            di as error "resample size must be greater than zero"
            exit 498
        }
    }
    if `: word count `values'' > 1 {
        mata: st_store(__cb_s[., 1], st_local("sizevar"), round(__cb_s[., 2]))
        mata: mata drop __cb_s
        c_local `macname' var
        exit
    }
    capture drop `sizevar'
    local value = round(`values')
    c_local `macname' `value'
end

* ctools-helpers:begin (generated by scripts/sync_release.py from src/ado; edit those files)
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
    local __ado_protocol "12"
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

* Stata's mark for an if condition, evaluated by the plugin on all threads.
* _ctools_mark newvar if exp [in range]
* newvar gets 1 for the observations in the sample and 0 for the others, as
* after mark (1.9 ms instead of 6.3 for a million rows and one comparison,
* 3.4 instead of 12.4 for a string). From 100,000 observations a condition of the grammar of cgenerate is
* evaluated in C; mark does the rest, and every error. Not for a program that
* runs under by with byable(recall), where mark also selects the group. The
* caller passes the condition through macval(), so that dollar signs and left
* quotes in its string literals survive.
program define _ctools_mark
    version 14.1
    if _N >= 100000 & c(k) & "$CTOOLS_mark" != "stata" {
        capture program list ctools_plugin
        if _rc {
            capture _ctools_load
            if !_rc capture program ctools_plugin, plugin using("`__ctools_plugin'")
        }
    }
    _ctools_mark_loaded `macval(0)'
end

* Evaluate a qualifier after the caller has registered the plugin.
program define _ctools_mark_loaded
    version 14.1
    gettoken touse 0 : 0
    local _ctm_ok
    if _N >= 100000 & c(k) & "$CTOOLS_mark" != "stata" {
        capture plugin call ctools_plugin, "mark scan"
        if _rc local _ctm_ok
    }
    local names
    local __ctools_strw
    if "`_ctm_ok'" != "" {
        * a name is a variable, by its exact name and not strL, or a scalar
        foreach v of local _ctm_vars {
            capture confirm variable `v', exact
            if _rc {
                capture confirm variable `v'
                if _rc capture confirm scalar `v'
                else capture error 1
                if _rc {
                    local _ctm_ok
                    continue, break
                }
                local _ctm_scalars `_ctm_scalars' `v'
                continue
            }
            local type : type `v'
            if "`type'" == "strL" {
                local _ctm_ok
                continue, break
            }
            local names `names' `v'
            local width = cond(substr("`type'", 1, 3) == "str", substr("`type'", 4, .), "0")
            local __ctools_strw "`__ctools_strw'`width',"
        }
    }
    if "`_ctm_ok'" != "" {
        * Stata parses each literal once, into a scalar the plugin reads
        local values
        foreach literal of local _ctm_literals {
            tempname value
            capture scalar `value' = `literal'
            if _rc {
                local _ctm_ok
                continue, break
            }
            local values `values' `value'
        }
        local _ctm_scalars `values' `_ctm_scalars'
    }
    local _ctm_done
    if "`_ctm_ok'" != "" {
        local _ctm_vars `names' `touse'
        local __ctools_strw "`__ctools_strw'0"
        nobreak {
            capture confirm new variable `touse'
            if !_rc {
                capture mata: (void) st_addvar("byte", st_local("touse"), 1)
                if !_rc capture plugin call ctools_plugin `_ctm_vars', "mark fill"
                if _rc | "`_ctm_done'" == "" {
                    local _ctm_done
                    capture drop `touse'
                }
            }
        }
    }
    if "`_ctm_done'" == "" {
        mark `touse' `macval(0)'
    }
end

* _ctools_strlkey — numeric stand-ins for strL keys the plugin cannot read
* 
* Usage:  _ctools_strlkey varlist, generate(namelist) [missing]
* _ctools_strlkey varlist, check
* 
* The plugin reads strL text of at most 2,045 bytes and no binary values.
* Each strL variable of varlist that holds another value anywhere in the
* data gets a stand-in: the corresponding name of generate() becomes a long
* holding the rank of the value among the variable's distinct values, in
* Stata's sort order. Grouping by the ranks, ordering by them and counting
* their distinct values give what the strL values give. With missing, ""
* (a missing string) gets a missing rank, so that commands that leave out
* missing keys still leave it out; otherwise "" ranks first, as it sorts.
* 
* Sets local __ctools_keys in the caller: varlist with each such variable
* replaced by its stand-in. Variables the plugin can read stay as they are.
* The order of the observations, the sort marker and r() are left alone.
* check only sets local __ctools_strl_bad in the caller: the variables of
* varlist that would get a stand-in.

program define _ctools_strlkey
    version 14.1
    syntax varlist, [GENerate(namelist) MISSing CHECK]
    if "`check'" == "" & `: word count `generate'' != `: word count `varlist'' exit 198

    local strl
    foreach v of local varlist {
        if "`: type `v''" == "strL" local strl `strl' `v'
    }
    local strl : list uniq strl
    if "`strl'" == "" | _N == 0 {
        c_local __ctools_keys `varlist'
        c_local __ctools_strl_bad
        exit
    }

    * strlcheck reads lengths and binary flags only. If the plugin cannot
    * answer, every strL key gets a stand-in, which is exact anyway.
    local bad `strl'
    capture _ctools_load
    if !_rc {
        capture program ctools_plugin, plugin using("`__ctools_plugin'")
        if !_rc | _rc == 110 {
            local ctools_strl_bad ""
            capture plugin call ctools_plugin `strl', "strlcheck"
            if !_rc & `: word count `ctools_strl_bad'' == `: word count `strl'' {
                local bad
                local i = 0
                foreach v of local strl {
                    local ++i
                    if `: word `i' of `ctools_strl_bad'' local bad `bad' `v'
                }
            }
        }
    }

    if "`check'" != "" {
        c_local __ctools_strl_bad `bad'
        exit
    }

    local keys
    local made
    local i = 0
    foreach v of local varlist {
        local ++i
        if !`: list v in bad' {
            local keys `keys' `v'
            continue
        }
        * A variable named twice shares one stand-in
        local at : list posof "`v'" in made
        if `at' {
            local keys `keys' `: word `at' of `madeid''
            continue
        }
        local id : word `i' of `generate'
        _ctools_strlkey_rank `v' `id' `missing'
        local made `made' `v'
        local madeid `madeid' `id'
        local keys `keys' `id'
    }
    c_local __ctools_keys `keys'
end

* Rank the values of v in Stata's sort order (sortpreserve puts the
* observations, and the sort marker, back; on Break as well).
program define _ctools_strlkey_rank, sortpreserve
    args v id missing
    sort `v'
    quietly by `v': generate long `id' = _n == 1
    quietly replace `id' = sum(`id')
    if "`missing'" != "" quietly replace `id' = . if `v' == ""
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
* ctools-helpers:end
