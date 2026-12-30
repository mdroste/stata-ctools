*! version 1.7.2 20261230 github.com/mdroste/stata-ctools
*! original: rangestat 1.1.1 (May 9, 2017) by Robert Picard, Nicholas J. Cox, and Roberto Ferrer
*! original: see help crangestat for details

program define crangestat, rclass
    version 14.1
    * A failed or interrupted call leaves the data as they were without a
    * snapshot of the dataset: crangestat only adds its result variables at
    * the end, and the plugin writes into nothing else, so _ctools_undo drops
    * them and resets c(changed). Option snapshot preserves the whole dataset
    * instead (on disk above c(max_preservemem)); option fast undoes nothing.
    _ctools_mode `0'
    * Break is recognized only inside _crangestat_impl.
    nobreak {
        if "`mode'" == "snapshot" preserve
        else if "`mode'" == "" _ctools_undo record CTOOLS_u_crangestat_
        capture noisily break _crangestat_impl `0'
        local rc = _rc
        if `rc' {
            if "`mode'" == "snapshot" restore
            else if "`mode'" == "" _ctools_undo rollback CTOOLS_u_crangestat_
            exit `rc'
        }
        if "`mode'" == "snapshot" restore, not
        else if "`mode'" == "" _ctools_undo clear CTOOLS_u_crangestat_
        * rangestat's results: the new variables, in the order of the
        * statistics, also in the caller's local(), and rangestat's version
        if "`__crs_local'" != "" c_local `__crs_local' `__crs_newvars'
        return local newvars `__crs_newvars'
        return local rangestat_version 1.1.1
    }
end

program define _crangestat_impl
    version 14.1

    * Check observation limit (Stata plugin API limitation)
    if _N > 2147483647 {
        di as error "ctools does not support datasets exceeding 2^31 (2.147 billion) observations"
        di as error "This is a limitation of Stata's plugin API"
        exit 920
    }

    * Parse the syntax as rangestat does:
    * crangestat (stat) [newvar=]varname [...] [if] [in] [weight], interval(keyvar low high) [by(varlist) excludeself verbose threads(#)]
    * Weights and excludeby() are ctools additions.
    syntax anything(name=stat_part id="statistics" equalok) [if] [in] ///
        [aweight fweight iweight pweight], ///
        Interval(string) [BY(varlist) EXCLudeself EXCLUDEBy(varlist) CASEwise Describe ///
        local(name) noCHeck Verbose THReads(integer 0) SNAPshot FAST COMPAT(string)]

    * Expand statistics only over the caller's columns. Weight expressions,
    * the sample marker, interval bounds and casewise copies add variables.
    local inputvars
    if c(k) unab inputvars : _all

    * Weights follow collapse: a row with a missing or zero weight joins no
    * window, as if its values were missing, but gets results of its own.
    * A weight variable goes to the plugin as it is, an expression as a
    * double copy; the plugin checks them as collapse does (r(401), r(402)).
    local wcode 0
    if "`weight'" != "" {
        local wcode = 1 * ("`weight'" == "aweight") + 2 * ("`weight'" == "fweight") + ///
            3 * ("`weight'" == "iweight") + 4 * ("`weight'" == "pweight")
        local wname = strtrim(substr(`"`exp'"', 2, .))
        capture confirm numeric variable `wname'
        if !_rc & regexm(`"`wname'"', "^[A-Za-z_][A-Za-z0-9_]*$") {
            unab wvar : `wname', max(1)
        }
        else {
            tempvar wvar
            quietly generate double `wvar' `exp'
        }
    }

    * Freeze incoming-r() qualifiers before parsing helpers replace r().
    if `"`if'"' != "" {
        tempvar touse
        _ctools_mark `touse' `macval(if)' `in'
    }
    if !inrange(`threads', 0, 256) {
        di as error "threads() must be between 0 and 256"
        exit 198
    }
    if !inlist("`compat'", "", "rangestat") error 198

    * Parse interval specification: keyvar low high, separated by spaces or
    * commas as in rangestat, which refuses anything more
    local interval : subinstr local interval "," " ", all
    tokenize "`interval'"
    local keyvar "`1'"
    local int_low "`2'"
    local int_high "`3'"
    if `"`4'"' != "" {
        di as error "extra argument in interval() option: `4'"
        exit 198
    }

    if "`keyvar'" == "" | "`int_low'" == "" | "`int_high'" == "" {
        di as error "crangestat: interval() requires keyvar low high"
        exit 198
    }

    * Validate key variable exists and is numeric
    capture confirm variable `keyvar'
    if _rc != 0 {
        di as error "crangestat: variable `keyvar' not found"
        exit 111
    }
    capture confirm numeric variable `keyvar'
    if _rc != 0 {
        di as error "crangestat: key variable `keyvar' must be numeric"
        exit 109
    }
    * Expanded now, before result variables can make an abbreviation ambiguous
    unab keyvar : `keyvar', max(1)

    * Convert interval bounds (handle . for +/- infinity). As in rangestat, a
    * bound may be a numeric variable: the bound itself (not an offset),
    * with a missing value unbounded. Then both bounds go to the plugin as
    * variables, per observation.
    local low_is_missing = 0
    local high_is_missing = 0
    local var_bounds = 0
    foreach __b in low high {
        if regexm("`int_`__b''", "^[.][a-z]?$") local int_`__b' .
        capture confirm numeric variable `int_`__b''
        if !_rc {
            unab int_`__b' : `int_`__b'', max(1)
            local var_bounds = 1
        }
        else {
            capture confirm number `int_`__b''
            if !_rc {
                if missing(`int_`__b'') local int_`__b' .
            }
        }
    }
    if `var_bounds' {
        tempvar bound_low bound_high
        foreach __b in low high {
            capture confirm numeric variable `int_`__b''
            if !_rc {
                * the variable itself: the plugin and the Mata statistics
                * read any missing code as unbounded
                local bound_`__b' `int_`__b''
            }
            else if "`int_`__b''" == "." {
                quietly generate double `bound_`__b'' = .
            }
            else {
                capture confirm number `int_`__b''
                if _rc {
                    di as error "was expecting a numeric variable, a number, or a system missing value for the interval `__b': `int_`__b''"
                    exit 198
                }
                quietly generate double `bound_`__b'' = `keyvar' + `int_`__b''
            }
        }
        local int_low "0"
        local int_high "0"
    }

    if "`int_low'" == "." {
        local low_is_missing = 1
        local int_low_val = 0
    }
    else {
        capture confirm number `int_low'
        if _rc != 0 {
            di as error "crangestat: invalid interval low bound '`int_low''"
            exit 198
        }
        local int_low_val = strtrim(strofreal(`int_low', "%24.17g"))
    }

    if "`int_high'" == "." {
        local high_is_missing = 1
        local int_high_val = 0
    }
    else {
        capture confirm number `int_high'
        if _rc != 0 {
            di as error "crangestat: invalid interval high bound '`int_high''"
            exit 198
        }
        local int_high_val = strtrim(strofreal(`int_high', "%24.17g"))
    }

    * Start timing
    local __do_timing = ("`verbose'" != "")
    if `__do_timing' {
        local __ct_elapsed90 = 0
        local __ct_elapsed91 = 0
        local __ct_elapsed92 = 0
        if "`__ct_elapsed90'" == "" local __ct_elapsed90 = 0
        quietly _ctools_clock __ct_start90
        if "`__ct_elapsed91'" == "" local __ct_elapsed91 = 0
        quietly _ctools_clock __ct_start91
    }

    * Parse stat specifications
    * Format: (stat) [newvar=]varname [(stat) [newvar=]varname ...]
    local stat_codes ""
    local source_vars ""
    local result_vars ""
    local source_var_map ""
    local nstats = 0
    local nsource = 0
    local source_var_list ""

    local remaining "`stat_part'"
    local nflex = 0
    local flex_results
    local ncw = 0
    local cw_fix
    local cw_hidden
    local newvars_order
    * As in rangestat, a specification without a statistic means (mean).
    if substr(strtrim("`remaining'"), 1, 1) != "(" local remaining "(mean) `remaining'"

    while "`remaining'" != "" {
        * Skip leading whitespace
        local remaining = strtrim("`remaining'")
        if "`remaining'" == "" continue, break

        * Expect opening parenthesis
        if substr("`remaining'", 1, 1) != "(" {
            di as error "crangestat: expected '(' before statistic name"
            exit 198
        }

        * Find closing parenthesis
        local paren_end = strpos("`remaining'", ")")
        if `paren_end' == 0 {
            di as error "crangestat: missing ')' after statistic name"
            exit 198
        }

        * Extract stat name
        local stat_name = strtrim(substr("`remaining'", 2, `paren_end' - 2))
        local remaining = strtrim(substr("`remaining'", `paren_end' + 1, .))

        * Validate stat name and get code
        local stat_code = -1
        if "`stat_name'" == "count" local stat_code = 0
        else if "`stat_name'" == "mean" local stat_code = 1
        else if "`stat_name'" == "sum" local stat_code = 2
        else if "`stat_name'" == "min" local stat_code = 3
        else if "`stat_name'" == "max" local stat_code = 4
        else if "`stat_name'" == "sd" local stat_code = 5
        else if "`stat_name'" == "variance" local stat_code = 6
        else if "`stat_name'" == "median" local stat_code = 7
        else if "`stat_name'" == "iqr" local stat_code = 8
        else if "`stat_name'" == "first" local stat_code = 9
        else if "`stat_name'" == "last" local stat_code = 10
        else if "`stat_name'" == "firstnm" local stat_code = 11
        else if "`stat_name'" == "lastnm" local stat_code = 12
        else if "`stat_name'" == "p1" local stat_code = 13
        else if "`stat_name'" == "p5" local stat_code = 14
        else if "`stat_name'" == "p10" local stat_code = 15
        else if "`stat_name'" == "p25" local stat_code = 16
        else if "`stat_name'" == "p75" local stat_code = 17
        else if "`stat_name'" == "p90" local stat_code = 18
        else if "`stat_name'" == "p95" local stat_code = 19
        else if "`stat_name'" == "p99" local stat_code = 20
        else if "`stat_name'" == "skewness" local stat_code = 21
        else if "`stat_name'" == "kurtosis" local stat_code = 22
        else if "`stat_name'" == "obs" local stat_code = 23
        else if "`stat_name'" == "missing" local stat_code = 24

        * rangestat's flexible statistics: (cov), (corr), (reg) and a
        * user-written Mata function
        local is_flex = 0
        if `stat_code' == -1 {
            if inlist("`stat_name'", "cov", "corr", "reg") local is_flex = 1
            else if regexm("`stat_name'", "^[A-Za-z_][A-Za-z0-9_]*$") {
                mata: st_local("is_flex", strofreal(findexternal("`stat_name'()") != NULL))
            }
        }
        if `stat_code' == -1 & !`is_flex' {
            di as error "crangestat: unknown statistic '`stat_name''"
            exit 3499
        }
        * Weights: collapse refuses sd with pweights; summarize, detail
        * computes skewness and kurtosis with aweights and fweights only
        if "`weight'" == "pweight" & inlist(`stat_code', 5, 6, 21, 22) {
            di as error "`stat_name' not allowed with pweights"
            exit 135
        }
        if "`weight'" == "iweight" & inlist(`stat_code', 21, 22) {
            di as error "`stat_name' not allowed with iweights"
            exit 135
        }
        if `is_flex' & "`weight'" != "" {
            di as error "weights not allowed with (`stat_name')"
            exit 101
        }
        if `is_flex' {
            local next_paren = strpos("`remaining'", "(")
            if `next_paren' == 0 {
                local var_spec = strtrim("`remaining'")
                local remaining ""
            }
            else {
                local var_spec = strtrim(substr("`remaining'", 1, `next_paren' - 1))
                local remaining = substr("`remaining'", `next_paren', .)
            }
            if "`var_spec'" == "" {
                di as error "crangestat: missing variable after (`stat_name')"
                exit 198
            }
            * A variable range may have spaces around the dash, as in rangestat
            local var_spec = ustrregexra(`"`var_spec'"', "\s*-\s*", "-")
            unab var_spec : `var_spec'
            local var_spec : list var_spec & inputvars
            if "`var_spec'" == "" error 111
            confirm numeric variable `var_spec'
            local nflexvars : word count `var_spec'
            if inlist("`stat_name'", "cov", "corr") & `nflexvars' != 2 {
                di as error "`stat_name' stat requires exactly 2 variables; you included: `var_spec'"
                exit 198
            }
            if "`stat_name'" == "reg" & `nflexvars' < 2 {
                di as error "reg stat requires a dependent variable and at least one predictor: `var_spec'"
                exit 198
            }
            local ++nflex
            local flex_name_`nflex' `stat_name'
            local flex_vars_`nflex' `var_spec'
            if "`stat_name'" == "cov" local flex_out_`nflex' cov_nobs cov_x
            else if "`stat_name'" == "corr" local flex_out_`nflex' corr_nobs corr_x
            else if "`stat_name'" == "reg" {
                gettoken __dep __indep : var_spec
                local flex_out_`nflex' reg_nobs reg_r2 reg_adj_r2
                foreach __v in `__indep' cons {
                    local flex_out_`nflex' `flex_out_`nflex'' b_`__v'
                }
                foreach __v in `__indep' cons {
                    local flex_out_`nflex' `flex_out_`nflex'' se_`__v'
                }
            }
            local flex_results `flex_results' `flex_out_`nflex''
            local newvars_order `newvars_order' @flex`nflex'
            continue
        }

        * Parse variable specification: [newvar=]varname
        * Find next ( or end
        local next_paren = strpos("`remaining'", "(")
        if `next_paren' == 0 {
            local var_spec = strtrim("`remaining'")
            local remaining ""
        }
        else {
            local var_spec = strtrim(substr("`remaining'", 1, `next_paren' - 1))
            local remaining = substr("`remaining'", `next_paren', .)
        }

        if "`var_spec'" == "" {
            di as error "crangestat: missing variable after (`stat_name')"
            exit 198
        }

        * Each specification holds [newvar=]varname pairs and varlists, as in
        * rangestat; a varlist gives one result per variable, named
        * varname_statname.
        local var_spec = ustrregexra(`"`var_spec'"', "\s*-\s*", "-")
        local var_spec : subinstr local var_spec "=" " = ", all
        local spec_sources ""
        local spec_results ""
        while `"`var_spec'"' != "" {
            gettoken word var_spec : var_spec
            gettoken eq : var_spec
            if `"`word'"' == "=" {
                di as error "crangestat: missing new variable name in (`stat_name')"
                exit 102
            }
            if `"`eq'"' == "=" {
                gettoken eq var_spec : var_spec
                gettoken source_var var_spec : var_spec
                if "`source_var'" == "" | "`source_var'" == "=" {
                    di as error "crangestat: missing variable after `word'= in (`stat_name')"
                    exit 198
                }
                capture unab expanded : `source_var'
                local rc = _rc
                local expanded : list expanded & inputvars
                if `rc' | `: word count `expanded'' != 1 {
                    di as error "crangestat: variable `source_var' not found"
                    exit 111
                }
                local spec_sources `spec_sources' `expanded'
                local spec_results `spec_results' `word'
            }
            else {
                capture unab expanded : `word'
                local rc = _rc
                local expanded : list expanded & inputvars
                if `rc' | "`expanded'" == "" {
                    di as error "crangestat: variable `word' not found"
                    exit 111
                }
                foreach source_var of local expanded {
                    local spec_sources `spec_sources' `source_var'
                    local spec_results `spec_results' `source_var'_`stat_name'
                }
            }
        }

        local nspec : word count `spec_sources'
        * casewise: within each window, rangestat drops the observations
        * with a missing value of any variable of this statistic. A hidden
        * count identifies windows without complete observations. On the
        * complete rows, first and last are firstnm and lastnm, obs is
        * their count and missing is 0.
        local spec_labels `spec_sources'
        local cw_n
        if "`casewise'" != "" {
            foreach source_var of local spec_sources {
                capture confirm numeric variable `source_var'
                if _rc {
                    di as error "crangestat: source variable `source_var' must be numeric"
                    exit 109
                }
            }
            local ++ncw
            tempvar cw_n
            * A single source is already missing on every incomplete row.
            * For a varlist, mark the common sample in one pass.
            if `nspec' > 1 {
                tempvar cw_valid
                quietly generate byte `cw_valid' = 1
                markout `cw_valid' `spec_sources'
                local cw_masked
                foreach source_var of local spec_sources {
                    tempvar cw_copy
                    quietly generate double `cw_copy' = `source_var' if `cw_valid'
                    local cw_masked `cw_masked' `cw_copy'
                }
                local spec_sources `cw_masked'
            }
            * Any masked source counts the complete observations.
            local cw_complete : word 1 of `spec_sources'
        }
        else if inlist(`stat_code', 21, 22) & `nspec' > 1 & "`weight'" == "" {
            * rangestat computes skewness and kurtosis with Mata's mean() over
            * all the variables of the specification at once, which drops
            * the observations with a missing value of any of them: casewise
            * within this statistic, even without the casewise option. The
            * plugin gets copies that are missing on those observations.
            * (Weighted calls follow summarize, detail, one variable at a
            * time; rangestat has no weights.)
            tempvar sk_complete
            quietly generate byte `sk_complete' = 1
            foreach source_var of local spec_sources {
                capture confirm numeric variable `source_var'
                if _rc {
                    di as error "crangestat: source variable `source_var' must be numeric"
                    exit 109
                }
                quietly replace `sk_complete' = 0 if missing(`source_var')
            }
            local sk_masked
            foreach source_var of local spec_sources {
                tempvar sk_copy
                quietly generate double `sk_copy' = `source_var' if `sk_complete'
                local sk_masked `sk_masked' `sk_copy'
            }
            local spec_sources `sk_masked'
        }
        forvalues spec_j = 1/`nspec' {
        local source_var : word `spec_j' of `spec_sources'
        local result_var : word `spec_j' of `spec_results'
        local source_label : word `spec_j' of `spec_labels'
        local stat_code_j = `stat_code'
        if "`cw_n'" != "" {
            * the number of complete rows (25: unweighted, also with weights)
            if inlist(`stat_code', 23, 24) {
                local source_var `cw_complete'
                local stat_code_j = cond(`wcode', 25, 0)
            }
            else if `stat_code' == 9 local stat_code_j = 11
            else if `stat_code' == 10 local stat_code_j = 12
            * Other statistics already return missing when no values remain.
            if inlist(`stat_code', 0, 2, 23, 24) local cw_fix `cw_fix' `result_var' `stat_code' `cw_n'
        }

        capture confirm numeric variable `source_var'
        if _rc != 0 {
            di as error "crangestat: source variable `source_var' must be numeric"
            exit 109
        }
        confirm name `result_var'

        * Destination creation is deferred until the entire request is valid.

        * Track source variable index
        local src_idx = 0
        local found = 0
        foreach sv of local source_var_list {
            local src_idx = `src_idx' + 1
            if "`sv'" == "`source_var'" {
                local found = 1
                continue, break
            }
        }
        if `found' == 0 {
            local source_var_list "`source_var_list' `source_var'"
            local nsource = `nsource' + 1
            local src_idx = `nsource'
        }

        * Store mapping (0-based for C)
        local source_var_map "`source_var_map' `=`src_idx' - 1'"

        local stat_codes "`stat_codes' `stat_code_j'"
        local result_vars "`result_vars' `result_var'"
        local result_label_`=`nstats'+1' "`stat_name' of `source_label'"
        local nstats = `nstats' + 1
        local newvars_order `newvars_order' `result_var'
        }
        * The hidden count of complete observations for casewise
        if "`cw_n'" != "" {
            local src_idx = 0
            local found = 0
            foreach sv of local source_var_list {
                local ++src_idx
                if "`sv'" == "`cw_complete'" {
                    local found = 1
                    continue, break
                }
            }
            if !`found' {
                local source_var_list "`source_var_list' `cw_complete'"
                local ++nsource
                local src_idx = `nsource'
            }
            local source_var_map "`source_var_map' `=`src_idx' - 1'"
            local stat_codes "`stat_codes' `=cond(`wcode', 25, 0)'"
            local result_vars "`result_vars' `cw_n'"
            local result_label_`=`nstats'+1' "complete observations"
            local nstats = `nstats' + 1
            local cw_hidden `cw_hidden' `cw_n'
        }
    }

    if `nstats' == 0 & `nflex' == 0 {
        di as error "crangestat: no statistics specified"
        exit 198
    }
    * rangestat rejects a result name used twice, or already defined, with r(110).
    local seen_results ""
    foreach output in `result_vars' `flex_results' {
        if `: list output in seen_results' {
            di as error "cannot create -`output'-; variable(s) already defined"
            exit 110
        }
        local seen_results `seen_results' `output'
    }
    local visible_results : list result_vars - cw_hidden
    if "`visible_results'`flex_results'" != "" _ctools_newvars `visible_results' `flex_results'

    * The sample follows rangestat: if/in and a nonmissing key. Excluded rows
    * take a missing key, so they neither join a window nor get a result.
    if "`touse'`in'" != "" {
        * mark, not marksample: a row whose weight is missing or zero still
        * gets results
        * An if qualifier was already evaluated together with in above.
        if "`touse'" == "" {
            tempvar touse
            _ctools_mark `touse' `in'
        }
        tempvar sample_key
        quietly generate double `sample_key' = `keyvar' if `touse'
        local keyvar `sample_key'
    }
    * Without a nonmissing key the plugin stops with r(2000) (as does this
    * check when only Mata statistics are asked for); the plugin also checks
    * the weights of the sample
    if `nstats' == 0 {
        quietly count if !missing(`keyvar')
        if r(N) == 0 error 2000
    }
    * The plugin writes every observation (it is called without if or in),
    * so the results are created without filling them. Under fast nothing
    * drops them after an error, and unfilled memory would read as results,
    * so they start missing there.
    if "`result_vars'" != "" {
        if "`fast'" != "" mata: (void) st_addvar("double", tokens(st_local("result_vars")))
        else mata: (void) st_addvar("double", tokens(st_local("result_vars")), 1)
    }
    local result_index=0
    foreach output of local result_vars {
        local ++result_index
        label variable `output' "`result_label_`result_index''"
    }
    * Validation hook: fail as Break would once the result variables exist
    if "$CTOOLS_crangestat_fault" == "outputs" error 1

    * Load plugin
    _ctools_load
    * Stata scopes plugin registrations to the calling ado program.
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    capture confirm number 0

    * strL by() values the plugin cannot read (binary, or over 2,045 bytes)
    * are grouped through stand-in ranks, including for multivariate statistics.
    local plugin_by `by'
    if "`by'" != "" & (`nstats' > 0 | "`flex_results'" != "") {
        local stubs
        foreach v of local by {
            tempvar stub
            local stubs `stubs' `stub'
        }
        _ctools_strlkey `by', generate(`stubs')
        local plugin_by `__ctools_keys'
    }
    local plugin_excl `excludeby'
    if "`excludeby'" != "" & (`nstats' > 0 | "`flex_results'" != "") {
        local stubs
        foreach v of local excludeby {
            tempvar stub
            local stubs `stubs' `stub'
        }
        _ctools_strlkey `excludeby', generate(`stubs')
        local plugin_excl `__ctools_keys'
    }

    * Get variable indices
    * Build list of ALL dataset variables - this determines plugin varlist order
    * The plugin interface uses 1-based indices relative to the varlist passed to it
    unab all_vars : *

    * Indices are dataset positions (the plugin receives every variable in
    * order). Look up only the variables used: a local named after each
    * dataset variable is an invalid name once a name has 24+ characters.
    _crangestat_varpos key_idx : `keyvar'
    * Variable bounds: two more sources after the statistics' ones, then the
    * weights
    if `var_bounds' {
        local lowsrc = `nsource'
        local highsrc = `nsource' + 1
        local source_var_list `source_var_list' `bound_low' `bound_high'
        local nsource = `nsource' + 2
    }
    if `wcode' {
        local wsrc = `nsource'
        local source_var_list `source_var_list' `wvar'
        local ++nsource
    }
    _crangestat_varpos source_indices : `source_var_list'
    _crangestat_varpos result_indices : `result_vars'
    local nexcl : word count `plugin_excl'
    _crangestat_varpos excl_indices : `plugin_excl'

    * By-variable indices
    local nby = 0
    local by_indices ""
    if "`by'" != "" {
        local nby : word count `plugin_by'
        _crangestat_varpos by_indices : `plugin_by'
    }

    * Both plugin calls process all rows. Excluded rows have a missing key.
    local opts "skipif"
    if "`excludeself'" != "" local opts "`opts' excludeself"
    if "`verbose'" != "" local opts "`opts' verbose"
    local opts "`opts' low=`int_low_val' high=`int_high_val'"
    if `low_is_missing' local opts "`opts' low_miss"
    if `high_is_missing' local opts "`opts' high_miss"
    local base_opts `opts'
    if `var_bounds' local opts "`opts' varbounds lowsrc=`lowsrc' highsrc=`highsrc'"
    if `wcode' local opts "`opts' wtype=`wcode' wsrc=`wsrc'"
    if `nexcl' local opts "`opts' nexcl=`nexcl'"
    * The plugin's general path (excludeby(), weights) confirms itself
    local need_general = `nexcl' > 0 | `wcode' > 0
    capture scalar drop _crangestat_general

    local threads_opt ""
    if `threads' > 0 {
        local threads_opt "threads(`threads')"
    }

    * Build argument string for plugin
    * Format: nstats nsource nby key_idx source_indices... result_indices... by_indices... stat_types... source_var_map... excl_indices... [options]
    * (through a local: long lists exceed Stata's limit on the plugin argument)
    local __ctools_args "`threads_opt' `nstats' `nsource' `nby' `key_idx' `source_indices' `result_indices' `by_indices' `stat_codes' `source_var_map' `excl_indices' `opts'"

    * Call plugin
    if `__do_timing' {
        quietly _ctools_clock __ct_now
        local __ct_elapsed91 = `__ct_elapsed91' + (`__ct_now' - `__ct_start91')
        if "`__ct_elapsed92'" == "" local __ct_elapsed92 = 0
        quietly _ctools_clock __ct_start92
    }
    if `nstats' > 0 plugin call ctools_plugin `all_vars', "crangestat argslocal"
    if `nstats' > 0 & `need_general' {
        * An older plugin ignores excludeby() and weights
        capture confirm scalar _crangestat_general
        local general_rc = _rc
        capture scalar drop _crangestat_general
        if `general_rc' {
            di as error "crangestat: the loaded plugin does not support excludeby() or weights."
            di as error "  Reinstall ctools so its ado files and plugins come from the same release, then restart Stata."
            exit 9
        }
    }
    * casewise: a window without complete observations has no result (obs
    * is their count; missing is 0 when there are some)
    while "`cw_fix'" != "" {
        gettoken cw_r cw_fix : cw_fix
        gettoken cw_code cw_fix : cw_fix
        gettoken cw_count cw_fix : cw_fix
        quietly replace `cw_r' = . if `cw_count' == 0 | missing(`cw_count')
        if `cw_code' == 24 quietly replace `cw_r' = 0 if !missing(`cw_r')
    }

    * Each built-in multivariate statistic has its own source and result
    * list. Bounds follow its inputs, independently of the ordinary stats.
    local timed_plugin = `nstats' > 0
    if `nflex' > 0 {
        local nv : word count `all_vars'
        local mata_ready 0
        forvalues f = 1/`nflex' {
            local fname `flex_name_`f''
            local fvars `flex_vars_`f''
            local builtin = inlist("`fname'", "cov", "corr", "reg")
            local cw = `builtin' | "`casewise'" != ""
            local xs = "`excludeself'" != ""
            local flex_tmp
            local repair 0
            if `builtin' {
                local multi_opts `base_opts'
                local multi_vars `fvars'
                if `var_bounds' {
                    local k : word count `fvars'
                    local multi_vars `multi_vars' `bound_low' `bound_high'
                    local multi_opts "`multi_opts' varbounds lowsrc=`k' highsrc=`=`k'+1'"
                }
                if `nexcl' local multi_opts "`multi_opts' nexcl=`nexcl'"
                if `nstats' > 0 | `nflex' > 1 local multi_opts : subinstr local multi_opts "verbose" ""
                _crangestat_varpos multi_src : `multi_vars'
                local nin : word count `multi_vars'
                local nout : word count `flex_out_`f''
                local multi_out
                local multi_idx
                forvalues j = 1/`nout' {
                    tempvar col
                    local multi_out `multi_out' `col'
                    local multi_idx `multi_idx' `=`nv'+`j''
                }
                mata: (void) st_addvar("double", tokens(st_local("multi_out")), 1)
                local __ctools_args "`threads_opt' `fname' `nout' `nin' `nby' `key_idx' `multi_src' `multi_idx' `by_indices' `excl_indices' `multi_opts'"
                local crs_pair_state
                * Older plugins reject unsupported prefixes or layouts with r(198).
                capture plugin call ctools_plugin `all_vars' `multi_out', "crangestat argslocal"
                local multi_rc = _rc
                if !inlist(`multi_rc', 0, 198) exit `multi_rc'
                if inlist("`crs_pair_state'", "ok", "repair") {
                    local flex_tmp `multi_out'
                    local repair = "`crs_pair_state'" == "repair"
                }
                else {
                    drop `multi_out'
                    if "`crs_pair_state'" == "empty" {
                        di as error "no result for all obs: `fname' `fvars'"
                        if `nflex' == 1 local timed_plugin 1
                        continue
                    }
                }
                if "`flex_tmp'" != "" & `nflex' == 1 local timed_plugin 1
            }
            if "`flex_tmp'" == "" | `repair' {
                if !`mata_ready' {
                    tempvar flex_low flex_high flex_group flex_touse
                    foreach __b in low high {
                        if `var_bounds' quietly generate double `flex_`__b'' = `bound_`__b''
                        else if ``__b'_is_missing' quietly generate double `flex_`__b'' = .
                        else quietly generate double `flex_`__b'' = `keyvar' + `int_`__b'_val'
                    }
                    if "`by'" != "" quietly egen long `flex_group' = group(`by'), missing
                    else quietly generate byte `flex_group' = 1
                    quietly generate byte `flex_touse' = !missing(`keyvar')
                    local flex_classes
                    if "`excludeby'" != "" {
                        tempvar flex_classes
                        quietly egen long `flex_classes' = group(`excludeby'), missing
                    }
                    local mata_ready 1
                }
                mata: _crangestat_flex("`keyvar'", "`flex_low'", "`flex_high'", "`flex_group'", ///
                    "`flex_touse'", "`fvars'", "`fname'", `builtin', `cw', `xs', "`flex_classes'", ///
                    "flex_tmp", `repair', `=!`builtin' & "`compat'" == "rangestat" & "`check'`excludeself'`excludeby'" == ""')
            }
            local ntmp : word count `flex_tmp'
            if `builtin' {
                local want : word count `flex_out_`f''
                if `ntmp' != `want' {
                    di as error "no result for all obs: `fname' `fvars'"
                    drop `flex_tmp'
                    continue
                }
                local flexnames_`f' `flex_out_`f''
                local reg_label "regress `fvars'"
                if strlen("`reg_label'") > 50 local reg_label = substr("`reg_label'", 1, 50) + "..."
                local nb = (`ntmp' - 3) / 2
                forvalues j = 1/`ntmp' {
                    local from : word `j' of `flex_tmp'
                    local to : word `j' of `flex_out_`f''
                    rename `from' `to'
                    if "`fname'" == "cov" {
                        if `j' == 1 label variable `to' "number of observations - cov"
                        else label variable `to' "covariance of `fvars'"
                    }
                    else if "`fname'" == "corr" {
                        if `j' == 1 label variable `to' "number of observations - corr `fvars'"
                        else label variable `to' "correlation of `fvars'"
                    }
                    else {
                        if `j' == 1 label variable `to' "number of obs - regress `reg_label'"
                        else if `j' == 2 label variable `to' "R-squared - `reg_label'"
                        else if `j' == 3 label variable `to' "adj. R-squared - `reg_label'"
                        else if `j' <= 3 + `nb' label variable `to' "coef - `reg_label'"
                        else label variable `to' "std err - `reg_label'"
                    }
                }
            }
            else {
                forvalues j = 1/`ntmp' {
                    local from : word `j' of `flex_tmp'
                    confirm new variable `fname'`j'
                    rename `from' `fname'`j'
                    label variable `fname'`j' "`fname' of `fvars'"
                    local flexnames_`f' `flexnames_`f'' `fname'`j'
                }
            }
        }
    }
    * The new variables in the order of the statistics, as rangestat
    * returns them; describe and local() as there
    local newvars
    foreach w of local newvars_order {
        if substr("`w'", 1, 5) == "@flex" {
            local f = substr("`w'", 6, .)
            local newvars `newvars' `flexnames_`f''
        }
        else local newvars `newvars' `w'
    }
    * Ordinary results are already added in request order. Only mixed
    * calls can interleave them with results produced in the second pass.
    if `nstats' & `nflex' & "`newvars'" != "" order `newvars', last
    if "`describe'" != "" & "`newvars'" != "" describe `newvars'
    c_local __crs_newvars `newvars'
    c_local __crs_local `local'
    * Validation hook: fail after the plugin filled the result variables
    if "$CTOOLS_crangestat_fault" == "post" error 1
    if `__do_timing' {
        quietly _ctools_clock __ct_now
        local __ct_elapsed92 = `__ct_elapsed92' + (`__ct_now' - `__ct_start92')
    }

    * Display summary or timing
    if `__do_timing' {
        quietly _ctools_clock __ct_now
        local __ct_elapsed90 = `__ct_elapsed90' + (`__ct_now' - `__ct_start90')
        * Elapsed seconds are held in caller-local timing state.
        local __time_total = `__ct_elapsed90'

        * Extract sub-timer values
        * Elapsed seconds are held in caller-local timing state.
        local __time_preplugin = `__ct_elapsed91'
        * Elapsed seconds are held in caller-local timing state.
        local __time_plugin = `__ct_elapsed92'

        * Calculate plugin call overhead
        local __plugin_time_total = 0
        if `timed_plugin' local __plugin_time_total = scalar(_crangestat_time_total)
        local __plugin_call_overhead = `__time_plugin' - `__plugin_time_total'

        di as text ""
        di as text "{hline 55}"
        di as text "crangestat timing breakdown:"
        di as text "{hline 55}"
        if `timed_plugin' {
        di as text "  C plugin internals:"
        di as text "    Data load:              " as result %8.4f scalar(_crangestat_time_load) " sec"
        di as text "    Sort:                   " as result %8.4f scalar(_crangestat_time_sort) " sec"
        di as text "    Group detection:        " as result %8.4f scalar(_crangestat_time_groups) " sec"
        di as text "    Compute statistics:     " as result %8.4f scalar(_crangestat_time_compute) " sec"
        di as text "    Store results:          " as result %8.4f scalar(_crangestat_time_store) " sec"
        di as text "  {hline 53}"
        di as text "    C plugin total:         " as result %8.4f scalar(_crangestat_time_total) " sec"
        di as text ""
        }
        di as text "  Stata overhead:"
        di as text "    Pre-plugin setup:       " as result %8.4f `__time_preplugin' " sec"
        di as text "    Plugin call overhead:   " as result %8.4f `__plugin_call_overhead' " sec"
        di as text "  {hline 53}"
        local __stata_overhead = `__time_preplugin' + `__plugin_call_overhead'
        di as text "    Stata overhead total:   " as result %8.4f `__stata_overhead' " sec"
        di as text "{hline 55}"
        di as text "    Wall clock total:       " as result %8.4f `__time_total' " sec"
        di as text "{hline 55}"

        * Display thread diagnostics
        local __threads_max = .
        if `timed_plugin' local __threads_max = scalar(_crangestat_threads_max)
        if !missing(`__threads_max') {
            capture local __openmp_enabled = scalar(_crangestat_openmp_enabled)
            if _rc != 0 local __openmp_enabled = 0
            di as text ""
            di as text "  Thread diagnostics:"
            di as text "    OpenMP enabled:         " as result %8.0f `__openmp_enabled'
            di as text "    Max threads available:  " as result %8.0f `__threads_max'
            di as text "{hline 55}"
        }

        * The timing scalars the help documents stay; the thread diagnostics go
        capture scalar drop _crangestat_threads_max _crangestat_openmp_enabled
    }
    else {
        di as text "(`=`nstats' - `ncw' + `nflex'' range statistics computed)"
        * Without verbose, no scalars are left behind (as rangestat)
        capture scalar drop _crangestat_time_load _crangestat_time_sort _crangestat_time_groups
        capture scalar drop _crangestat_time_compute _crangestat_time_store _crangestat_time_total
        capture scalar drop _crangestat_nobs _crangestat_nstats _crangestat_ngroups
        capture scalar drop _crangestat_threads_max _crangestat_openmp_enabled
    }
end

* Dataset positions of the named variables (abbreviations allowed), as a list.
program define _crangestat_varpos
    gettoken macname 0 : 0
    gettoken colon 0 : 0
    local pos ""
    if `"`0'"' != "" {
        mata: st_local("pos", invtokens(strofreal(st_varindex(tokens(st_local("0")), 1))))
    }
    c_local `macname' "`pos'"
end

* The flexible statistics of rangestat, for each observation of the sample:
* the rows of xvars whose key lies in [low, high] within its group (a
* missing low is unbounded below, a missing high above), with the current
* row's values missing under excludeself (with excludeby(), the values of
* every row of the current row's class, numbered in classvar) and rows with
* a missing value dropped under casewise deletion. A nonempty window gives the function's
* row vector; the result columns grow to the widest one. The tempvars that
* hold the results are returned in the local named by outlocal.
capture mata: mata drop _crangestat_flex()
capture mata: mata drop _crangestat_cov()
capture mata: mata drop _crangestat_corr()
capture mata: mata drop _crangestat_reg()
capture mata: mata drop _crangestat_first()
capture mata: mata drop _crangestat_last()
mata:
real rowvector _crangestat_cov(real matrix X)
{
    real matrix V
    V = variance(X)
    return((rows(X), V[1, 2]))
}

real rowvector _crangestat_corr(real matrix X)
{
    real matrix C
    C = correlation(X)
    return((rows(X), C[1, 2]))
}

/* OLS of the first column on the others and a constant: the number of
 * rows, R-squared, adjusted R-squared, coefficients and standard errors.
 * Only the count is returned when the window has no more rows than
 * parameters or a regressor would be omitted. */
real rowvector _crangestat_reg(real matrix Xall)
{
    real colvector y, b, e, se
    real matrix X, XXi
    real scalar n, k, ybar, tss, mss, r2

    y = Xall[., 1]
    n = rows(Xall)
    X = (Xall[., 2..cols(Xall)], J(n, 1, 1))
    k = cols(X)
    if (n <= k) return(n)
    XXi = invsym(quadcross(X, X))
    if (diag0cnt(XXi)) return(n)
    b = XXi * quadcross(X, y)
    e = y - X * b
    se = sqrt(diagonal((quadsum(e :^ 2) / (n - k)) * XXi))
    ybar = mean(y)
    tss = sum((y :- ybar) :^ 2)
    mss = sum((X * b :- ybar) :^ 2)
    r2 = mss / tss
    return((n, r2, 1 - (1 - r2) * (n - 1) / (n - k), b', se'))
}

/* First index in sorted keys K[a..b] with K >= v, or b + 1 */
real scalar _crangestat_first(real colvector K, real scalar a, real scalar b, real scalar v)
{
    real scalar lo, hi, mid
    lo = a
    hi = b + 1
    while (lo < hi) {
        mid = floor((lo + hi) / 2)
        if (K[mid] < v) lo = mid + 1
        else hi = mid
    }
    return(lo)
}

/* Last index in sorted keys K[a..b] with K <= v, or a - 1 */
real scalar _crangestat_last(real colvector K, real scalar a, real scalar b, real scalar v)
{
    real scalar lo, hi, mid
    lo = a
    hi = b + 1
    while (lo < hi) {
        mid = floor((lo + hi) / 2)
        if (K[mid] <= v) lo = mid + 1
        else hi = mid
    }
    return(lo - 1)
}

void _crangestat_flex(string scalar keyvar, string scalar lowvar, string scalar highvar,
    string scalar groupvar, string scalar touse, string scalar xvars, string scalar fname,
    real scalar builtin, real scalar casewise, real scalar exself, string scalar classvar,
    string scalar outlocal, real scalar repair, real scalar reuse)
{
    real colvector K, L, H, G, ord, Ks, C, sel, reps, rank
    real matrix X, R, Xsub, info
    real rowvector res
    real scalar n, g, i, a, b, ws, we, lo, hi, row, prevws, prevwe, prevrow, full
    string rowvector names
    pointer(real rowvector function) scalar f

    if (builtin) {
        if (fname == "cov") f = &_crangestat_cov()
        else if (fname == "corr") f = &_crangestat_corr()
        else f = &_crangestat_reg()
    }
    else f = findexternal(fname + "()")

    K = st_data(., keyvar, touse)
    L = st_data(., lowvar, touse)
    H = st_data(., highvar, touse)
    G = st_data(., groupvar, touse)
    X = st_data(., tokens(xvars), touse)
    if (classvar != "") C = st_data(., classvar, touse)
    n = rows(K)
    ord = order((G, K, (1::n)), (1, 2, 3))
    Ks = K[ord]
    info = panelsetup(G[ord], 1)
    if (reuse) {
        // rangestat chooses the last eligible row in (key, original order)
        // within (group, low, high). Only those representatives call the
        // function, in ordinary key order. Compare bounds, not membership.
        L = editmissing(L, mindouble())
        H = editmissing(H, .)
        rank = order((G, L, H, K, (1::n)), (1, 2, 3, 4, 5))
        reps = (1::n)
        for (i = n-1; i >= 1; i--) {
            a = rank[i]
            b = rank[i + 1]
            if (G[a] == G[b] & L[a] == L[b] & H[a] == H[b]) reps[a] = reps[b]
        }
    }
    full = 0
    if (repair) {
        names = tokens(st_local(outlocal))
        R = st_data(., names, touse)
        // A valid fit can have missing R-squared. Check the intercept.
        if (fname == "reg") full = any(R[., 3 + cols(X)] :< .)
        prevws = prevwe = prevrow = 0
    }
    else R = J(n, 1, .)
    for (g = 1; g <= rows(info); g++) {
        a = info[g, 1]
        b = info[g, 2]
        for (i = a; i <= b; i++) {
            row = ord[i]
            if (reuse) {
                if (reps[row] != row) continue
            }
            if (repair) {
                // The plugin flags only sensitive windows with a negative count.
                if (R[row,1] != -1) continue
                R[row,.] = J(1, cols(R), .)
            }
            lo = L[row]
            hi = H[row]
            ws = (lo >= .) ? a : _crangestat_first(Ks, a, b, lo)
            we = (hi >= .) ? b : _crangestat_last(Ks, a, b, hi)
            if (we < ws) continue
            if (repair) {
                // Tied keys and unbounded intervals can repeat an expensive repair.
                if (!exself & classvar == "" & ws == prevws & we == prevwe) {
                    R[row,.] = R[prevrow,.]
                    continue
                }
                prevws = ws
                prevwe = we
                prevrow = row
            }
            Xsub = X[ord[ws..we], .]
            if (classvar != "") {
                sel = selectindex(C[ord[ws..we]] :== C[row])
                if (length(sel)) Xsub[sel, .] = J(length(sel), cols(X), .)
            }
            else if (exself & i >= ws & i <= we) Xsub[i - ws + 1, .] = J(1, cols(X), .)
            if (casewise) Xsub = select(Xsub, rowmissing(Xsub) :== 0)
            if (!rows(Xsub)) continue
            res = (*f)(Xsub)
            if (repair & cols(res) > 1) full = 1
            if (cols(res) > cols(R)) R = (R, J(n, cols(res) - cols(R), .))
            if (cols(res)) R[row, 1..cols(res)] = res
        }
    }
    if (!repair) {
        names = st_tempname(cols(R))
        (void) st_addvar("double", names)
    }
    if (reuse) R = R[reps, .]
    // If even the repaired windows are singular or too small, the
    // reference loop would have returned only the count column.
    if (repair & fname == "reg" & !full) {
        st_dropvar(names[2..cols(names)])
        names = names[1]
        R = R[., 1]
    }
    st_store(., names, touse, R)
    st_local(outlocal, invtokens(names))
}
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

* Failure-handling mode in a ctools wrapper's options.
* Sets local mode in the caller to snapshot, fast or empty (the default: an
* exact undo without a snapshot of the dataset). Options are parsed after the
* first comma outside parentheses and quotes, so if-expressions such as
* inlist(g,1,2) are skipped. A command line syntax cannot parse leaves the
* default; the wrapper's own syntax then reports the error.
program define _ctools_mode
    version 14.1
    gettoken lhs 0 : 0, parse(",") bind
    capture syntax [, SNAPshot FAST *]
    if _rc {
        c_local mode
        exit
    }
    if "`snapshot'" != "" & "`fast'" != "" {
        di as error "options snapshot and fast may not be combined"
        exit 198
    }
    c_local mode `snapshot'`fast'
end

* ctools output-name validation
program define _ctools_newvars
    version 14.1
    syntax anything(name=outputs)
    local seen ""
    foreach name of local outputs {
        if `: list name in seen' {
            di as error "ctools: duplicate output variable `name'"
            exit 198
        }
        confirm new variable `name'
        local seen `seen' `name'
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

* Exact undo of a ctools wrapper's changes without a dataset snapshot.
* The wrappers that use it only add observations and variables at the end of
* the dataset, add value labels and _dta characteristics or notes, change
* variable labels they name, and lose the sort marker; the plugin restores any
* values it overwrote first. The record lives in globals named <prefix>*.
*
*   _ctools_undo record <prefix>
*       before the first change: _N, c(k), the sort marker, c(changed), the
*       value-label names and the _dta characteristics (notes included)
*   _ctools_undo varlabels <prefix> <varlist>
*       add the variable labels of varlist to the record
*   _ctools_undo rollback <prefix>
*       drop what was added and put the recorded state back (call under
*       nobreak, after the plugin has restored overwritten values)
*   _ctools_undo clear <prefix>
*       drop the record after success
program define _ctools_undo
    version 14.1
    gettoken sub 0 : 0
    gettoken p 0 : 0
    if "`sub'" == "record" _ctools_undo_record `p'
    else if "`sub'" == "varlabels" _ctools_undo_varlabels `p' `0'
    else if "`sub'" == "rollback" _ctools_undo_rollback `p'
    else if "`sub'" == "clear" macro drop `p'*
    else exit 198
end

program define _ctools_undo_record
    args p
    macro drop `p'*
    global `p'N = _N
    global `p'k = c(k)
    global `p'sortedby : sortedby
    global `p'changed = c(changed)
    tempname caller_r
    _return hold `caller_r'
    quietly label dir
    global `p'labels `r(names)'
    _return restore `caller_r'
    local names : char _dta[]
    global `p'dn `names'
    local i = 0
    foreach c of local names {
        local ++i
        mata: st_global("`p'd`i'", st_global("_dta[`c']"))
    }
    global `p'nl = 0
    global `p'active 1
end

program define _ctools_undo_varlabels
    gettoken p 0 : 0
    if "${`p'active}" == "" exit
    local i = ${`p'nl}
    foreach v of local 0 {
        local ++i
        global `p'lv`i' `v'
        mata: st_global("`p'll`i'", st_varlabel("`v'"))
    }
    global `p'nl = `i'
end

program define _ctools_undo_rollback
    args p
    if "${`p'active}" == "" {
        macro drop `p'*
        exit
    }
    local N0 = ${`p'N}
    local k0 = ${`p'k}
    if _N > `N0' quietly drop in `=`N0'+1'/l
    if c(k) > `k0' {
        mata: st_local("added", invtokens(st_varname((`k0'+1)..st_nvar())))
        drop `added'
    }
    quietly label dir
    local now `r(names)'
    local before ${`p'labels}
    local added : list now - before
    if "`added'" != "" label drop `added'
    local now : char _dta[]
    local old ${`p'dn}
    foreach c of local now {
        if !`: list c in old' char _dta[`c']
    }
    local i = 0
    foreach c of local old {
        local ++i
        mata: st_global("_dta[`c']", st_global("`p'd`i'"))
    }
    forvalues i = 1/${`p'nl} {
        mata: st_varlabel(st_global("`p'lv`i'"), st_global("`p'll`i'"))
    }
    local sortedby ${`p'sortedby}
    if "`: sortedby'" != "`sortedby'" {
        * The observations are back in their order: a stable sort only sets
        * the marker again
        if "`sortedby'" != "" sort `sortedby', stable
        else _ctools_unsort
    }
    mata: st_updata(${`p'changed})
    macro drop `p'*
end

* Clear a sort marker without changing values, order or the dirty flag.
program define _ctools_unsort
    version 14.1
    local marked : sortedby
    if "`marked'" == "" exit
    local changed = c(changed)
    local v : word 1 of `marked'
    local alias 0
    if c(stata_version) >= 18 mata: st_local("alias", strofreal(st_isalias(st_local("v"))))
    nobreak {
        if `alias' | !_N | "`: type `v''" == "strL" {
            * Aliases are read-only. A stable sort on a constant preserves
            * every position. Dropping its only key removes the marker.
            tempvar constant
            quietly generate byte `constant' = 0
            sort `constant', stable
            drop `constant'
        }
        else {
            * For writable, fixed-width keys avoid allocating a column.
            * Stata notices replace, while a plugin or Mata store is silent.
            tempname held
            capture confirm string variable `v'
            if _rc {
                mata: `held' = st_data(1, "`v'")
                quietly replace `v' = cond(`v' == 0, 1, 0) in 1
                mata: st_store(1, "`v'", `held')
            }
            else {
                mata: `held' = st_sdata(1, "`v'")
                quietly replace `v' = cond(`v' == "", "x", "") in 1
                mata: st_sstore(1, "`v'", `held')
            }
            mata: mata drop `held'
        }
        mata: st_updata(`changed')
    }
end
* ctools-helpers:end
