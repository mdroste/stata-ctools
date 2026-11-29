* assert_same_files.do: checks that cimport and cexport read and write what import and export do.
* Loaded by validate_setup.do through comparisons.do.

/*******************************************************************************
 * assert_same_import - Compare cimport vs import delimited
 *
 * NOTE: Stata's import delimited has auto-detection for headers - if row 1
 * has the same type signature as row 2, it treats row 1 as data. cimport
 * always uses row 1 as headers (matching standard CSV conventions).
 *
 * To make fair comparisons, this helper forces both commands to use the same
 * header handling when varnames() is not specified:
 * - If no varnames option: force varnames(1) on Stata so both use first row as headers
 * - If varnames(nonames): both treat all rows as data
 * - If varnames(1): both use first row as headers
 *
 * Syntax: assert_same_import using filename [, options]
 ******************************************************************************/
capture program drop assert_same_import
program define assert_same_import
    syntax using/, [DELIMiters(string) VARNames(string) CASE(string) testname(string) importopts(string)]

    if "`testname'" == "" local testname "import `using'"

    * Build option strings for each command
    * For cimport, use options as provided
    local cimport_opts "clear"
    if "`delimiters'" != "" local cimport_opts "`cimport_opts' delimiters(`delimiters')"
    if "`varnames'" != "" local cimport_opts "`cimport_opts' varnames(`varnames')"
    if "`case'" != "" local cimport_opts "`cimport_opts' case(`case')"

    * For Stata import delimited, force varnames(1) if not specified
    * This ensures Stata uses first row as headers like cimport does
    local stata_opts "clear"
    if "`delimiters'" != "" local stata_opts "`stata_opts' delimiters(`delimiters')"
    if "`varnames'" != "" {
        local stata_opts "`stata_opts' varnames(`varnames')"
    }
    else {
        * Force Stata to use first row as headers to match cimport default
        local stata_opts "`stata_opts' varnames(1)"
    }
    if "`case'" != "" local stata_opts "`stata_opts' case(`case')"

    * Add any additional import options (passed through directly)
    if `"`importopts'"' != "" {
        local stata_opts `"`stata_opts' `importopts'"'
        local cimport_opts `"`cimport_opts' `importopts'"'
    }

    preserve

    * Run Stata import (quietly)
    capture quietly import delimited `using', `stata_opts'
    local stata_rc = _rc

    if `stata_rc' != 0 {
        restore
        test_fail "`testname'" "import delimited returned error `stata_rc'"
        exit
    }

    local stata_n = _N
    local stata_k = c(k)
    tempfile stata_import
    quietly save `stata_import'

    * Run cimport (quietly)
    capture quietly cimport delimited `using', `cimport_opts'
    local cimport_rc = _rc

    if `cimport_rc' != 0 {
        restore
        test_fail "`testname'" "cimport returned error `cimport_rc'"
        exit
    }

    local cimport_n = _N
    local cimport_k = c(k)

    * Check dimensions first
    if `stata_n' != `cimport_n' | `stata_k' != `cimport_k' {
        restore
        test_fail "`testname'" "dimensions differ: Stata N=`stata_n' K=`stata_k', cimport N=`cimport_n' K=`cimport_k'"
        exit
    }

    * Dimensions match - now compare data content
    * Note: Variable names may differ (e.g., Stata sanitizes "1" to v1, cimport to v)
    * So we compare by position rather than by variable name

    * Get variable lists for both datasets
    quietly ds
    local cimport_vars `r(varlist)'

    * Rename cimport variables to generic names for comparison
    local i = 1
    foreach v of local cimport_vars {
        quietly rename `v' __cmp_v`i'
        local i = `i' + 1
    }

    tempfile cimport_import
    quietly save `cimport_import'

    * Load Stata import and rename to same generic names
    quietly use `stata_import', clear
    quietly ds
    local stata_vars `r(varlist)'

    local i = 1
    foreach v of local stata_vars {
        quietly rename `v' __cmp_v`i'
        local i = `i' + 1
    }

    * Preserve file row order; sorting here would conceal reordered imports.
    tempfile stata_renamed
    quietly save `stata_renamed'

    quietly use `cimport_import', clear

    * Now compare
    capture quietly cf _all using `stata_renamed'
    local cf_rc = _rc

    restore

    if `cf_rc' == 0 {
        test_pass "`testname'"
    }
    else {
        test_fail "`testname'" "data content differs (cf _all failed)"
    }
end

/*******************************************************************************
 * assert_same_export - Compare cexport vs export delimited
 *
 * Exports data with both methods, imports back, and compares:
 *   - First attempts cf _all for byte-for-byte comparison
 *   - Falls back to sigfigs-based tolerance comparison for numeric variables
 *   - String variables must match exactly
 *
 * Syntax: assert_same_export [varlist], testname(string) [exportopts(string) importopts(string) ifcond(string) incond(string)]
 ******************************************************************************/
capture program drop assert_same_export
program define assert_same_export
    syntax [varlist], testname(string) [EXPORTopts(string) IMPORTopts(string) IFcond(string) INcond(string)]

    * Build if/in conditions
    local ifin ""
    if "`ifcond'" != "" local ifin "`ifin' if `ifcond'"
    if "`incond'" != "" local ifin "`ifin' in `incond'"

    tempfile stata_csv cexport_csv

    * Export with Stata's export delimited
    if "`varlist'" != "" {
        export delimited `varlist' using "`stata_csv'" `ifin', `exportopts' replace
    }
    else {
        export delimited using "`stata_csv'" `ifin', `exportopts' replace
    }

    * Export with cexport delimited
    if "`varlist'" != "" {
        cexport delimited `varlist' using "`cexport_csv'" `ifin', `exportopts' replace
    }
    else {
        cexport delimited using "`cexport_csv'" `ifin', `exportopts' replace
    }

    * Import both CSVs back
    preserve

    import delimited using "`stata_csv'", `importopts' clear
    tempfile stata_data
    quietly save `stata_data', replace
    local stata_n = _N
    local stata_k = c(k)

    import delimited using "`cexport_csv'", `importopts' clear
    tempfile cexport_data
    quietly save `cexport_data', replace
    local cexport_n = _N
    local cexport_k = c(k)

    * Check dimensions first
    if `stata_n' != `cexport_n' | `stata_k' != `cexport_k' {
        restore
        test_fail "`testname'" "dimensions differ: Stata N=`stata_n' K=`stata_k', cexport N=`cexport_n' K=`cexport_k'"
        exit
    }

    * Compare data using cf _all
    use `stata_data', clear
    capture cf _all using `cexport_data'
    local cfrc = _rc

    if `cfrc' == 0 {
        restore
        test_pass "`testname'"
        exit
    }

    * cf _all failed - try tolerance-based comparison for numeric variables
    use `stata_data', clear
    ds
    local allvars `r(varlist)'

    * Rename variables from stata data with _stata suffix
    foreach v of local allvars {
        rename `v' `v'_stata
    }
    gen long _row = _n
    tempfile stata_renamed
    quietly save `stata_renamed', replace

    * Load cexport data and rename with _cexport suffix
    use `cexport_data', clear
    foreach v of local allvars {
        capture confirm variable `v'
        if _rc != 0 {
            restore
            test_fail "`testname'" "variable `v' missing from cexport data"
            exit
        }
        rename `v' `v'_cexport
    }
    gen long _row = _n
    merge 1:1 _row using `stata_renamed', nogen

    local all_match = 1
    local fail_reason ""
    local min_sigfigs = 99

    foreach v of local allvars {
        * Check if string or numeric
        capture confirm string variable `v'_stata
        if _rc == 0 {
            * String variable - must be exactly equal
            quietly count if `v'_stata != `v'_cexport
            if r(N) > 0 {
                local all_match = 0
                local fail_reason "string variable `v' has `r(N)' mismatches"
                continue, break
            }
        }
        else {
            * Numeric variable - compare values using significant figures
            quietly gen double _v1 = `v'_stata
            quietly gen double _v2 = `v'_cexport

            * Check each non-missing pair using sigfigs
            local var_min_sf = 99
            quietly count if !missing(_v1) & !missing(_v2)
            local n_pairs = r(N)
            if `n_pairs' > 0 {
                quietly gen double _rel_err = abs(_v1 - _v2) / max(abs(_v1), abs(_v2), 1e-300) if !missing(_v1) & !missing(_v2)
                quietly summarize _rel_err
                if r(max) != . & r(max) > 0 {
                    local max_rel_err = r(max)
                    local var_min_sf = -log10(`max_rel_err')
                    if `var_min_sf' < `min_sigfigs' {
                        local min_sigfigs = `var_min_sf'
                    }
                }
                drop _rel_err
            }

            * Check if sigfigs meets threshold
            if `var_min_sf' < $DEFAULT_SIGFIGS {
                local all_match = 0
                local sf_fmt : display %4.1f `var_min_sf'
                local fail_reason "numeric variable `v' has only `sf_fmt' significant figures agreement"
                drop _v1 _v2
                continue, break
            }
            drop _v1 _v2
            * Check missing values match
            quietly count if missing(`v'_stata) != missing(`v'_cexport)
            if r(N) > 0 {
                local all_match = 0
                local fail_reason "variable `v' has `r(N)' missing value mismatches"
                continue, break
            }
        }
    }

    restore

    if `all_match' == 1 {
        if `min_sigfigs' < 99 {
            local sf_fmt : display %4.1f `min_sigfigs'
            test_pass "`testname' (min_sigfigs=`sf_fmt')"
        }
        else {
            test_pass "`testname'"
        }
    }
    else {
        test_fail "`testname'" "`fail_reason'"
    }
end

/*******************************************************************************
 * cimport_test - Test cimport standalone (no Stata comparison)
 *
 * Runs cimport and checks basic properties: return code, row count,
 * column count, and an optional custom assertion.
 *
 * Syntax: cimport_test using filename, testname(string) [importopts(string) expectn(integer) expectk(integer) check(string)]
 ******************************************************************************/
capture program drop cimport_test
program define cimport_test
    syntax using/, testname(string) [IMPORTopts(string) expectn(integer 0) expectk(integer 0) CHECK(string)]

    capture cimport delimited `using', `importopts' clear
    if _rc != 0 {
        test_fail "`testname'" "rc=`=_rc'"
        exit
    }

    * Check expected row count
    if `expectn' > 0 & _N != `expectn' {
        test_fail "`testname'" "expected N=`expectn', got N=`=_N'"
        exit
    }

    * Check expected column count
    if `expectk' > 0 & c(k) != `expectk' {
        test_fail "`testname'" "expected K=`expectk', got K=`=c(k)'"
        exit
    }

    * Optional custom check expression
    if "`check'" != "" {
        capture assert `check'
        if _rc != 0 {
            test_fail "`testname'" "check() failed: `check'"
            exit
        }
    }

    test_pass "`testname'"
end

/*******************************************************************************
 * assert_same_import_errtol - Error-tolerant import comparison
 *
 * Like assert_same_import but handles expected errors: if both commands error
 * with the same rc, that counts as a pass. When both succeed, does full
 * data comparison via cf _all (with positional variable renaming).
 *
 * Syntax: assert_same_import_errtol using filename, testname(string)
 ******************************************************************************/
capture program drop assert_same_import_errtol
program define assert_same_import_errtol
    syntax using/, testname(string)

    * Run Stata import delimited (with varnames(1) and encoding(utf-8))
    preserve
    capture import delimited `using', varnames(1) encoding(utf-8) clear
    local stata_rc = _rc
    if `stata_rc' == 0 {
        tempfile stata_data
        quietly save `stata_data', replace
        local stata_N = _N
        local stata_k = c(k)
    }
    restore

    * Run cimport
    capture cimport delimited `using', varnames(1) encoding(utf-8) clear
    local cimport_rc = _rc

    * Both errored
    if `cimport_rc' != 0 & `stata_rc' != 0 {
        if `cimport_rc' == `stata_rc' {
            test_pass "`testname' (both error rc=`cimport_rc')"
        }
        else {
            test_fail "`testname'" "error codes differ: stata=`stata_rc' cimport=`cimport_rc'"
        }
        exit
    }

    * One errored, other didn't
    if `cimport_rc' != 0 | `stata_rc' != 0 {
        test_fail "`testname'" "one errored: stata rc=`stata_rc', cimport rc=`cimport_rc'"
        exit
    }

    * Both succeeded - check dimensions
    if _N != `stata_N' | c(k) != `stata_k' {
        test_fail "`testname'" "dimensions differ: N=`=_N' vs `stata_N', K=`=c(k)' vs `stata_k'"
        exit
    }

    * Dimensions match - compare data content with positional variable renaming
    tempfile cimport_data
    quietly save `cimport_data', replace

    use `stata_data', clear
    quietly ds
    local stata_vars `r(varlist)'
    local i = 1
    foreach v of local stata_vars {
        quietly rename `v' __cmp_v`i'
        local i = `i' + 1
    }
    tempfile stata_renamed
    quietly save `stata_renamed', replace

    use `cimport_data', clear
    quietly ds
    local cimport_vars `r(varlist)'
    local i = 1
    foreach v of local cimport_vars {
        quietly rename `v' __cmp_v`i'
        local i = `i' + 1
    }

    capture cf _all using `stata_renamed'
    if _rc == 0 {
        test_pass "`testname'"
    }
    else {
        test_fail "`testname'" "cf _all comparison failed - data not identical"
    }
end
