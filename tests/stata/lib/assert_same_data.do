* assert_same_data.do: checks that a ctools command leaves the same data as the command it replaces.
* Loaded by validate_setup.do through comparisons.do.

/*******************************************************************************
 * assert_same_sort - Compare csort vs sort, stable
 *
 * Compare the unmodified csort output with an independent stable sort.
 * csort promises stability, so tied rows must retain their original order.
 *
 * Syntax: assert_same_sort varlist [, testname(string) algorithm(string) stream(#) verbose]
 ******************************************************************************/
capture program drop assert_same_sort
program define assert_same_sort
    syntax varlist [, testname(string) ALGorithm(string) STReam(integer 0) VERBOSE]

    if "`testname'" == "" local testname "sort `varlist'"
    local opts "`verbose'"
    if "`algorithm'" != "" {
        local testname "`testname' [alg=`algorithm']"
        local opts "`opts' algorithm(`algorithm')"
    }
    if `stream' > 0 local opts "`opts' stream(`stream')"

    preserve
    tempfile original stata_sorted
    quietly save `original'
    local expected_n = _N
    local expected_k = c(k)
    quietly sort `varlist', stable
    quietly save `stata_sorted'
    quietly use `original', clear

    capture quietly csort `varlist', `opts'
    local rc = _rc
    if `rc' != 0 {
        restore
        test_fail "`testname'" "csort returned error `rc'"
        exit
    }

    if `stream' > 0 & r(stream) != 1 {
        restore
        test_fail "`testname'" "requested streaming mode was not used"
        exit
    }

    * Never re-sort the result: doing so repairs an incorrect permutation.
    local dimensions_match = (_N == `expected_n' & c(k) == `expected_k')
    capture quietly cf _all using `stata_sorted'
    local rc = _rc
    restore
    if `dimensions_match' & `rc' == 0 {
        test_pass "`testname'"
    }
    else {
        test_fail "`testname'" "csort output differs from sort, stable"
    }
end

/*******************************************************************************
 * assert_same_merge - Compare cmerge vs merge
 *
 * Syntax: assert_same_merge mergetype keyvar using filename [, options]
 ******************************************************************************/
capture program drop assert_same_merge
program define assert_same_merge
    syntax anything using/, [keep(string) GENerate(name) NOGENerate KEEPUSing(string) ///
        testname(string) SORTed ASSert(string) UPDATE REPLACE FORCE NOLabel NONotes NOREPort]

    * Parse merge type and key vars
    gettoken mergetype keyvars : anything

    if "`testname'" == "" local testname "merge `mergetype' `keyvars'"

    * Build option string
    local opts ""
    if "`keep'" != "" local opts "`opts' keep(`keep')"
    if "`generate'" != "" local opts "`opts' generate(`generate')"
    if "`nogenerate'" != "" local opts "`opts' nogenerate"
    if "`keepusing'" != "" local opts "`opts' keepusing(`keepusing')"
    if "`sorted'" != "" local opts "`opts' sorted"
    if "`assert'" != "" local opts "`opts' assert(`assert')"
    if "`update'" != "" local opts "`opts' update"
    if "`replace'" != "" local opts "`opts' replace"
    if "`force'" != "" local opts "`opts' force"
    if "`nolabel'" != "" local opts "`opts' nolabel"
    if "`nonotes'" != "" local opts "`opts' nonotes"

    preserve

    * Save original data
    tempfile original
    quietly save `original'

    * Run Stata merge (quietly)
    capture quietly merge `mergetype' `keyvars' using `using', `opts'
    local stata_rc = _rc

    if `stata_rc' != 0 {
        restore
        test_fail "`testname'" "Stata merge returned error `stata_rc'"
        exit
    }

    * Get _merge counts from Stata
    local stata_m1 = 0
    local stata_m2 = 0
    local stata_m3 = 0
    capture confirm variable _merge
    if _rc == 0 {
        quietly count if _merge == 1
        local stata_m1 = r(N)
        quietly count if _merge == 2
        local stata_m2 = r(N)
        quietly count if _merge == 3
        local stata_m3 = r(N)
    }

    * Sort by all variables for comparison
    local expected_n = _N
    local expected_k = c(k)
    quietly ds
    local allvars `r(varlist)'
    quietly sort `allvars'
    tempfile stata_merged
    quietly save `stata_merged'

    * Restore and run cmerge
    quietly use `original', clear
    capture quietly cmerge `mergetype' `keyvars' using `using', `opts' noreport
    local cmerge_rc = _rc

    if `cmerge_rc' != 0 {
        restore
        test_fail "`testname'" "cmerge returned error `cmerge_rc'"
        exit
    }

    * Get _merge counts from cmerge
    local cmerge_m1 = 0
    local cmerge_m2 = 0
    local cmerge_m3 = 0
    capture confirm variable _merge
    if _rc == 0 {
        quietly count if _merge == 1
        local cmerge_m1 = r(N)
        quietly count if _merge == 2
        local cmerge_m2 = r(N)
        quietly count if _merge == 3
        local cmerge_m3 = r(N)
    }

    * Check counts match
    local counts_match = (`stata_m1' == `cmerge_m1') & (`stata_m2' == `cmerge_m2') & (`stata_m3' == `cmerge_m3')

    * Sort and compare datasets
    local dimensions_match = (_N == `expected_n' & c(k) == `expected_k')
    quietly ds
    local allvars `r(varlist)'
    quietly sort `allvars'
    capture quietly cf _all using `stata_merged'
    local cf_rc = _rc

    restore

    * Every merge type must preserve the reference values, including m:m.
    if `counts_match' & `dimensions_match' & `cf_rc' == 0 {
        test_pass "`testname'"
    }
    else if !`counts_match' {
        test_fail "`testname'" "_merge counts differ: stata(m1=`stata_m1',m2=`stata_m2',m3=`stata_m3') vs cmerge(m1=`cmerge_m1',m2=`cmerge_m2',m3=`cmerge_m3')"
    }
    else if !`dimensions_match' {
        test_fail "`testname'" "merged dataset dimensions differ"
    }
    else {
        test_fail "`testname'" "merged data differs from Stata merge"
    }
end

/*******************************************************************************
 * assert_same_winsor - Compare cwinsor vs gstats winsor
 *
 * Compares cwinsor output against gstats winsor (from gtools).
 * Numeric values compared using significant figures (default 7 sigfigs).
 * Missing patterns must match exactly.
 *
 * Syntax: assert_same_winsor varlist(numeric), testname(string) [cuts(numlist) p(real) q(real) trim by(varlist) suffix(string) prefix(string) cwinsoropts(string)]
 ******************************************************************************/
capture program drop assert_same_winsor
program define assert_same_winsor
    syntax varlist(numeric), testname(string) [Cuts(numlist min=2 max=2) P(real -1) Q(real -1) TRIM BY(varlist) SUFfix(string) PREfix(string) cwinsoropts(string)]

    * Set default percentiles
    if `p' < 0 & `q' < 0 & "`cuts'" == "" {
        local p = 1
        local q = 99
    }

    * Build cuts string for winsor2
    if "`cuts'" != "" {
        local p : word 1 of `cuts'
        local q : word 2 of `cuts'
    }

    * Build suffix for new variables - always use suffix for comparison
    local suf "_cw"
    if "`suffix'" != "" local suf "`suffix'"
    if "`prefix'" != "" local suf ""

    * Build options for cwinsor - always use suffix or prefix for comparison
    local copts ""
    if "`cuts'" != "" {
        local copts "cuts(`cuts')"
    }
    else {
        local copts "p(`p') q(`q')"
    }
    if "`trim'" != "" local copts "`copts' trim"
    if "`by'" != "" local copts "`copts' by(`by')"
    if "`suffix'" != "" {
        local copts "`copts' suffix(`suffix')"
    }
    else if "`prefix'" != "" {
        local copts "`copts' prefix(`prefix')"
    }
    else {
        * Default: use suffix(_cw) for comparison
        local copts "`copts' suffix(_cw)"
    }
    if "`cwinsoropts'" != "" local copts "`copts' `cwinsoropts'"

    * cwinsor replaces winsor2. gstats uses different trim-boundary rounding.
    * Build options for winsor2
    local gopts "cuts(`p' `q')"
    if "`trim'" != "" local gopts "`gopts' trim"
    if "`by'" != "" local gopts "`gopts' by(`by')"

    * For winsor2, always use suffix to create new variable
    local gopts "`gopts' suffix(_gw)"

    * Run cwinsor
    foreach v of local varlist {
        capture drop `v'`suf'
        if "`prefix'" != "" {
            capture drop `prefix'`v'
        }
    }
    capture cwinsor `varlist', `copts'
    local rc_c = _rc

    * Run winsor2
    foreach v of local varlist {
        capture drop `v'_gw
    }
    capture winsor2 `varlist', `gopts'
    local rc_g = _rc

    * These are valid-input cases: even matching errors must fail.
    if `rc_c' != `rc_g' {
        test_fail "`testname'" "cwinsor rc=`rc_c', winsor2 rc=`rc_g'"
        exit
    }

    if `rc_c' != 0 {
        test_fail "`testname'" "both commands unexpectedly failed with rc=`rc_c'"
        exit
    }

    * Compare results for each variable
    local all_pass = 1
    local fail_reason ""
    foreach v of local varlist {
        * Determine cwinsor output variable name
        local cvar "`v'`suf'"
        if "`prefix'" != "" local cvar "`prefix'`v'"

        * winsor2 output variable name
        local gvar "`v'_gw"

        * Compare using sigfigs
        quietly count if `cvar' != `gvar' & !missing(`cvar') & !missing(`gvar')
        local ndiff = r(N)

        if `ndiff' > 0 {
            * Use significant figures comparison for floating point tolerance
            tempvar sf
            quietly {
                gen double `sf' = 15 if `cvar' == `gvar'
                replace `sf' = 0 if (`sf' == .) & ((`cvar' == 0) | (`gvar' == 0))
                replace `sf' = -log10(abs(`cvar' - `gvar') / max(abs(`cvar'), abs(`gvar'))) if `sf' == .
                replace `sf' = 0 if `sf' < 0
                replace `sf' = 15 if `sf' > 15 & !missing(`sf')
                replace `sf' = 0 if missing(`sf')
            }

            quietly count if `sf' < $DEFAULT_SIGFIGS & !missing(`cvar') & !missing(`gvar')
            local nfail = r(N)
            drop `sf'

            if `nfail' > 0 {
                local all_pass = 0
                local fail_reason "`v': `nfail' values differ beyond tolerance"
            }
        }

        * Also check missing value patterns match
        quietly count if (missing(`cvar') | missing(`gvar')) & `cvar' != `gvar'
        local nmiss_diff = r(N)
        if `nmiss_diff' > 0 {
            local all_pass = 0
            local fail_reason "`v': `nmiss_diff' missing value patterns differ"
        }
    }

    if `all_pass' {
        test_pass "`testname'"
    }
    else {
        test_fail "`testname'" "`fail_reason'"
    }

    * Cleanup (use capture to ignore if variable doesn't exist)
    foreach v of local varlist {
        capture drop `v'`suf'
        if "`prefix'" != "" {
            capture drop `prefix'`v'
        }
        capture drop `v'_gw
    }
end

/*******************************************************************************
 * assert_same_encode - Compare cencode vs encode
 *
 * Compares cencode output against Stata's native encode command.
 * Numeric values and label text must match exactly.
 *
 * Syntax: assert_same_encode varname, testname(string) [generate(name) label(name) noextend if2(string) in2(string) cencodeopts(string)]
 ******************************************************************************/
capture program drop assert_same_encode
program define assert_same_encode
    syntax varname, testname(string) [GENerate(name) LABel(name) noextend if2(string) in2(string) cencodeopts(string)]

    * Set default generate name
    if "`generate'" == "" local generate = "encoded"

    * Build if/in conditions
    local ifin ""
    if "`if2'" != "" local ifin "`ifin' if `if2'"
    if "`in2'" != "" local ifin "`ifin' in `in2'"

    * Build options for cencode (includes cencodeopts like verbose, threads)
    local opts "generate(`generate'_c)"
    if "`label'" != "" local opts "`opts' label(`label'_c)"
    if "`noextend'" != "" local opts "`opts' noextend"
    if "`cencodeopts'" != "" local opts "`opts' `cencodeopts'"

    * Build options for Stata encode (no cencodeopts - Stata doesn't support them)
    local opts_stata "generate(`generate'_s)"
    if "`label'" != "" local opts_stata "`opts_stata' label(`label'_s)"
    if "`noextend'" != "" local opts_stata "`opts_stata' noextend"

    * Retain the source independently: otherwise a candidate that corrupts it
    * makes the following native command validate the same corrupted input.
    tempvar source_copy
    clonevar `source_copy' = `varlist'
    local source_n = _N
    * Run cencode
    capture drop `generate'_c
    capture label drop `generate'_c
    if "`label'" != "" capture label drop `label'_c
    capture cencode `varlist' `ifin', `opts'
    local rc_c = _rc
    capture assert `varlist' == `source_copy'
    if _rc | _N != `source_n' {
        test_fail "`testname'" "cencode changed the source data"
        exit
    }

    * Run native encode
    capture drop `generate'_s
    capture label drop `generate'_s
    if "`label'" != "" capture label drop `label'_s
    capture encode `varlist' `ifin', `opts_stata'
    local rc_s = _rc

    * Check both succeeded or both failed
    if `rc_c' != `rc_s' {
        test_fail "`testname'" "cencode rc=`rc_c', encode rc=`rc_s'"
        exit
    }

    if `rc_c' != 0 {
        test_pass "`testname' (both error as expected)"
        exit
    }

    * Compare numeric values
    quietly count if `generate'_c != `generate'_s & !missing(`generate'_c) & !missing(`generate'_s)
    local ndiff = r(N)

    * Compare missing patterns
    quietly count if (missing(`generate'_c) | missing(`generate'_s)) & `generate'_c != `generate'_s
    local nmiss_diff = r(N)

    if `ndiff' > 0 | `nmiss_diff' > 0 {
        test_fail "`testname'" "`ndiff' value diffs, `nmiss_diff' missing diffs"
    }
    else {
        * Also verify labels match
        local all_match = 1
        quietly levelsof `generate'_c, local(codes)
        foreach c of local codes {
            local lbl_c : label (`generate'_c) `c'
            local lbl_s : label (`generate'_s) `c'
            if `"`lbl_c'"' != `"`lbl_s'"' {
                local all_match = 0
            }
        }
        if `all_match' {
            test_pass "`testname'"
        }
        else {
            test_fail "`testname'" "label text mismatch"
        }
    }

    * Cleanup
    capture drop `generate'_c `generate'_s
    capture label drop `generate'_c `generate'_s
    if "`label'" != "" {
        capture label drop `label'_c `label'_s
    }
end

/*******************************************************************************
 * assert_same_decode - Compare cdecode vs decode
 *
 * Compares cdecode output against Stata's native decode command.
 * String values must match exactly (no tolerance - strings are discrete).
 *
 * Syntax: assert_same_decode varname, testname(string) [generate(name) maxlength(#) if2(string) in2(string) cdecodeopts(string)]
 ******************************************************************************/
capture program drop assert_same_decode
program define assert_same_decode
    syntax varname, testname(string) [GENerate(name) MAXLength(integer 0) if2(string) in2(string) cdecodeopts(string)]

    * Set default generate name
    if "`generate'" == "" local generate = "decoded"

    * Build if/in conditions
    local ifin ""
    if "`if2'" != "" local ifin "`ifin' if `if2'"
    if "`in2'" != "" local ifin "`ifin' in `in2'"

    * Build options for cdecode (includes cdecodeopts like verbose, threads)
    local opts "generate(`generate'_c)"
    if `maxlength' > 0 local opts "`opts' maxlength(`maxlength')"
    if "`cdecodeopts'" != "" local opts "`opts' `cdecodeopts'"

    * Build options for Stata decode (no cdecodeopts - Stata doesn't support them)
    local opts_stata "generate(`generate'_s)"
    if `maxlength' > 0 local opts_stata "`opts_stata' maxlength(`maxlength')"

    tempvar source_copy
    clonevar `source_copy' = `varlist'
    local source_n = _N
    * Run cdecode
    capture drop `generate'_c
    capture cdecode `varlist' `ifin', `opts'
    local rc_c = _rc
    capture assert `varlist' == `source_copy'
    if _rc | _N != `source_n' {
        test_fail "`testname'" "cdecode changed the source data"
        exit
    }

    * Run native decode
    capture drop `generate'_s
    capture decode `varlist' `ifin', `opts_stata'
    local rc_s = _rc

    * Check both succeeded or both failed
    if `rc_c' != `rc_s' {
        test_fail "`testname'" "cdecode rc=`rc_c', decode rc=`rc_s'"
        exit
    }

    if `rc_c' != 0 {
        test_pass "`testname' (both error as expected)"
        exit
    }

    * Compare string values
    quietly count if `generate'_c != `generate'_s
    local ndiff = r(N)

    if `ndiff' > 0 {
        test_fail "`testname'" "`ndiff' values differ"
    }
    else {
        test_pass "`testname'"
    }

    * Cleanup
    capture drop `generate'_c `generate'_s
end

/*******************************************************************************
 * assert_same_destring - Compare cdestring vs destring
 *
 * Compares cdestring output against Stata's native destring command.
 * Supports generate and replace modes. Numeric values compared using
 * significant figures (default 7 sigfigs). Missing patterns must match exactly.
 *
 * Syntax: assert_same_destring varlist(string), testname(string) [generate(string) replace ignore(string) force float percent dpcomma if2(string) in2(string)]
 ******************************************************************************/
capture program drop assert_same_destring
program define assert_same_destring
    syntax varlist(string), testname(string) [GENerate(string) replace ///
        IGnore(string) force float percent dpcomma if2(string) in2(string)]

    * Build if/in conditions
    local ifin ""
    if "`if2'" != "" local ifin "`ifin' if `if2'"
    if "`in2'" != "" local ifin "`ifin' in `in2'"

    * Build common options
    local common_opts ""
    if `"`ignore'"' != "" local common_opts `"`common_opts' ignore("`ignore'")"'
    if "`force'" != "" local common_opts "`common_opts' force"
    if "`float'" != "" local common_opts "`common_opts' float"
    if "`percent'" != "" local common_opts "`common_opts' percent"
    if "`dpcomma'" != "" local common_opts "`common_opts' dpcomma"

    * Build generate names with _c and _s suffixes
    if "`generate'" != "" {
        local gen_c ""
        local gen_s ""
        foreach v of local generate {
            local gen_c "`gen_c' `v'_c"
            local gen_s "`gen_s' `v'_s"
        }
        local opts_c "generate(`gen_c') `common_opts'"
        local opts_s "generate(`gen_s') `common_opts'"
    }
    else if "`replace'" != "" {
        * For replace, we need to work with copies
        local opts_c "replace `common_opts'"
        local opts_s "replace `common_opts'"
    }
    else {
        test_fail "`testname'" "must specify generate or replace"
        exit
    }

    * Handle replace option specially - need to create copies
    if "`replace'" != "" {
        * Create copies of original variables
        local copy_c ""
        local copy_s ""
        foreach v of local varlist {
            capture drop `v'_c `v'_s
            clonevar `v'_c = `v'
            clonevar `v'_s = `v'
        }

        * Run cdestring on copies
        local varlist_c ""
        foreach v of local varlist {
            local varlist_c "`varlist_c' `v'_c"
        }
        capture cdestring `varlist_c' `ifin', replace `common_opts'
        local rc_c = _rc

        * Run destring on copies
        local varlist_s ""
        foreach v of local varlist {
            local varlist_s "`varlist_s' `v'_s"
        }
        capture destring `varlist_s' `ifin', replace `common_opts'
        local rc_s = _rc

        * Check both succeeded or both failed
        if `rc_c' != `rc_s' {
            test_fail "`testname'" "cdestring rc=`rc_c', destring rc=`rc_s'"
            exit
        }

        if `rc_c' != 0 {
            test_pass "`testname' (both error as expected)"
            exit
        }

        * Compare results (use sigfigs-based comparison)
        local ndiff_total = 0
        foreach v of local varlist {
            tempvar _sf_`v'
            quietly {
                gen double `_sf_`v'' = 15 if `v'_c == `v'_s
                replace `_sf_`v'' = 0 if (`_sf_`v'' == .) & ((`v'_c == 0) | (`v'_s == 0))
                replace `_sf_`v'' = -log10(abs(`v'_c - `v'_s) / max(abs(`v'_c), abs(`v'_s))) if `_sf_`v'' == .
                replace `_sf_`v'' = 0 if `_sf_`v'' < 0
                replace `_sf_`v'' = 15 if `_sf_`v'' > 15 & !missing(`_sf_`v'')
                replace `_sf_`v'' = 0 if missing(`_sf_`v'')
            }
            quietly count if `_sf_`v'' < $DEFAULT_SIGFIGS & !missing(`v'_c) & !missing(`v'_s)
            local ndiff_total = `ndiff_total' + r(N)
            * Also check missing patterns match
            quietly count if (missing(`v'_c) | missing(`v'_s)) & `v'_c != `v'_s
            local ndiff_total = `ndiff_total' + r(N)
        }

        if `ndiff_total' > 0 {
            test_fail "`testname'" "`ndiff_total' values differ"
        }
        else {
            test_pass "`testname'"
        }

        * Cleanup
        foreach v of local varlist {
            capture drop `v'_c `v'_s
        }
    }
    else {
        * Generate option - simpler case

        * Drop any existing test variables
        foreach v of local gen_c {
            capture drop `v'
        }
        foreach v of local gen_s {
            capture drop `v'
        }

        local source_n = _N
        local source_copies
        foreach v of local varlist {
            tempvar source_copy
            clonevar `source_copy' = `v'
            local source_copies `source_copies' `source_copy'
        }
        * Run cdestring
        capture cdestring `varlist' `ifin', `opts_c'
        local rc_c = _rc
        local j = 0
        foreach v of local varlist {
            local ++j
            local source_copy : word `j' of `source_copies'
            capture assert `v' == `source_copy'
            if _rc | _N != `source_n' {
                test_fail "`testname'" "cdestring changed source variable `v'"
                exit
            }
        }

        * Run destring
        capture destring `varlist' `ifin', `opts_s'
        local rc_s = _rc

        * Check both succeeded or both failed
        if `rc_c' != `rc_s' {
            test_fail "`testname'" "cdestring rc=`rc_c', destring rc=`rc_s'"
            * Cleanup
            foreach v of local gen_c {
                capture drop `v'
            }
            foreach v of local gen_s {
                capture drop `v'
            }
            exit
        }

        if `rc_c' != 0 {
            test_pass "`testname' (both error as expected)"
            exit
        }

        * Compare numeric values
        local ndiff_total = 0
        local i = 1
        foreach v of local generate {
            local vc = "`v'_c"
            local vs = "`v'_s"
            * Compare non-missing values with sigfigs
            tempvar _sf_`v'
            quietly {
                gen double `_sf_`v'' = 15 if `vc' == `vs'
                replace `_sf_`v'' = 0 if (`_sf_`v'' == .) & ((`vc' == 0) | (`vs' == 0))
                replace `_sf_`v'' = -log10(abs(`vc' - `vs') / max(abs(`vc'), abs(`vs'))) if `_sf_`v'' == .
                replace `_sf_`v'' = 0 if `_sf_`v'' < 0
                replace `_sf_`v'' = 15 if `_sf_`v'' > 15 & !missing(`_sf_`v'')
                replace `_sf_`v'' = 0 if missing(`_sf_`v'')
            }
            quietly count if `_sf_`v'' < $DEFAULT_SIGFIGS & !missing(`vc') & !missing(`vs')
            local ndiff_total = `ndiff_total' + r(N)
            * Check missing patterns match
            quietly count if (missing(`vc') | missing(`vs')) & `vc' != `vs'
            local ndiff_total = `ndiff_total' + r(N)
            local ++i
        }

        if `ndiff_total' > 0 {
            test_fail "`testname'" "`ndiff_total' values differ"
        }
        else {
            test_pass "`testname'"
        }

        * Cleanup
        foreach v of local gen_c {
            capture drop `v'
        }
        foreach v of local gen_s {
            capture drop `v'
        }
    }
end

/*******************************************************************************
 * assert_same_rangestat - Compare crangestat vs rangestat
 *
 * Runs both crangestat and rangestat with the same stat/variable/options,
 * then compares results using significant figures.
 *
 * A missing or failing reference cannot validate numeric parity.
 *
 * Syntax: assert_same_rangestat statname sourcevar, interval(string) [by(varlist) excludeself testname(string) minsf(real 7)]
 ******************************************************************************/
capture program drop assert_same_rangestat
program define assert_same_rangestat
    syntax anything(name=spec), INTerval(string) [BY(varlist) EXCLUDEself testname(string) minsf(real 7)]

    * Parse statname and sourcevar from spec
    gettoken statname sourcevar : spec
    local sourcevar = strtrim("`sourcevar'")

    if "`sourcevar'" == "" {
        di as error "assert_same_rangestat: must specify statname and sourcevar"
        exit 198
    }

    if "`testname'" == "" local testname "rangestat (`statname') `sourcevar', interval(`interval')"

    * Build common options
    local opts ""
    if "`by'" != "" local opts "`opts' by(`by')"
    if "`excludeself'" != "" local opts "`opts' excludeself"

    * Variable names for comparison
    local ctools_var "__brs_ctools"
    local rangestat_var "`sourcevar'_`statname'"

    preserve

    * Clean up pre-existing variables
    capture drop `ctools_var'
    capture drop `rangestat_var'

    * Run crangestat
    capture quietly crangestat (`statname') `ctools_var'=`sourcevar', interval(`interval') `opts'
    local crangestat_rc = _rc

    if `crangestat_rc' != 0 {
        restore
        test_fail "`testname'" "crangestat returned error `crangestat_rc'"
        exit
    }

    * Check if rangestat is installed
    capture which rangestat
    if _rc != 0 {
        restore
        test_fail "`testname'" "rangestat reference is not installed"
        exit
    }

    * Run rangestat (capture in case stat is unsupported)
    capture quietly rangestat (`statname') `sourcevar', interval(`interval') `opts'
    local rangestat_rc = _rc

    if `rangestat_rc' != 0 {
        restore
        test_fail "`testname'" "rangestat reference returned error `rangestat_rc'"
        exit
    }

    * Both succeeded — compare results
    * Check for mismatched missing patterns
    quietly count if missing(`ctools_var') != missing(`rangestat_var')
    local nmiss_diff = r(N)

    if `nmiss_diff' > 0 {
        restore
        test_fail "`testname'" "`nmiss_diff' obs with mismatched missing patterns"
        exit
    }

    * Compare using assert_var_equal
    assert_var_equal `ctools_var' `rangestat_var' `minsf' "`testname'"

    restore
end

/*******************************************************************************
 * assert_same_range_pctile - Window percentiles against Stata's _pctile
 *
 * rangestat does not implement these statistics. crangestat follows Stata's
 * default percentile rule (_pctile, summarize, detail, collapse, egen pctile),
 * so the reference runs _pctile on each row's window: the rows whose key lies
 * in [key + low, key + high] (a bound of . is unbounded), within by() groups,
 * with a nonmissing key, and without the row itself under excludeself. IQR is
 * p75 - p25. Rows with a missing key, or windows without a nonmissing source
 * value, have a missing reference.
 ******************************************************************************/
capture program drop assert_same_range_pctile
program define assert_same_range_pctile
    syntax anything(name=spec), INTerval(string) testname(string) [BY(varlist) EXCLUDEself]
    gettoken stat source : spec
    confirm numeric variable `source'
    tokenize `interval'
    local key `1'
    local lower `2'
    local upper `3'
    confirm numeric variable `key'
    if "`stat'" == "iqr" local plist 25 75
    else if "`stat'" == "median" local plist 50
    else {
        assert inlist("`stat'", "p1", "p5", "p10", "p25", "p75", "p90", "p95", "p99")
        local plist = substr("`stat'", 2, .)
    }

    preserve
    tempvar reference row ingroup
    quietly gen double `reference' = .
    quietly gen long `row' = _n
    forvalues i = 1/`=_N' {
        if missing(`key'[`i']) continue
        local cond !missing(`key')
        if "`lower'" != "." local cond `cond' & `key' >= `key'[`i'] + (`lower')
        if "`upper'" != "." local cond `cond' & `key' <= `key'[`i'] + (`upper')
        foreach b of local by {
            local cond `cond' & `b' == `b'[`i']
        }
        if "`excludeself'" != "" local cond `cond' & `row' != `i'
        quietly count if `cond' & !missing(`source')
        if r(N) == 0 continue
        quietly _pctile `source' if `cond', percentiles(`plist')
        if "`stat'" == "iqr" quietly replace `reference' = r(r2) - r(r1) in `i'
        else quietly replace `reference' = r(r1) in `i'
    }
    capture drop __brp_ctools
    capture quietly crangestat (`stat') __brp_ctools=`source', interval(`interval') ///
        `=cond("`by'" != "", "by(`by')", "")' `excludeself'
    local rc = _rc
    if `rc' {
        restore
        test_fail "`testname'" "crangestat returned error `rc'"
        exit
    }
    assert_var_equal __brp_ctools `reference' $DEFAULT_SIGFIGS "`testname'"
    restore
end
