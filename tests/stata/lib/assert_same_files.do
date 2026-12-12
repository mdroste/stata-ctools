* assert_same_files.do: checks that cimport and cexport read and write what import and export do.
* Loaded by validate_setup.do through comparisons.do. The byte helpers
* cio_*_file are in byte_files.do.

/*******************************************************************************
 * assert_same_positional - Compare two saved datasets column by column
 *
 * The first variable of one is compared with the first of the other, and so
 * on: names may differ (Stata "1" -> v1, ctools "1" -> v). Fails when the
 * dimensions differ. Values must be identical (cf _all); with tolerance,
 * columns must have the same kind (string or numeric), strings must be
 * equal and numbers missing in the same rows and otherwise agree to
 * $DEFAULT_SIGFIGS significant figures; with sigfigsname, a pass that needed
 * that tolerance is named "testname (min_sigfigs=#)". With names, the
 * variables must also have the same names, storage types, display formats
 * and variable labels, in the same order. Leaves the data in memory
 * changed.
 *
 * Syntax: assert_same_positional reference candidate, testname(string) [tolerance sigfigsname names]
 ******************************************************************************/
capture program drop _cio_positional
program define _cio_positional
    args prefix row
    quietly ds
    local i = 0
    foreach v in `r(varlist)' {
        local ++i
        quietly rename `v' `prefix'`i'
    }
    if "`row'" != "" quietly gen long __row = _n
end

capture program drop assert_same_positional
program define assert_same_positional
    syntax anything(name=files), testname(string) [TOLerance SIGFIGSname NAMES]
    gettoken reference files : files
    gettoken candidate : files
    local prefix = cond("`tolerance'" == "", "__cmp_v", "__cmp_s")
    tempfile renamed
    quietly use `"`reference'"', clear
    local n = _N
    local k = c(k)
    if "`names'" != "" {
        local j 0
        foreach v of varlist _all {
            local ++j
            local meta`j' `"`v'|`: type `v''|`: format `v''|`: variable label `v''"'
        }
    }
    _cio_positional `prefix' `tolerance'
    quietly save `renamed'
    quietly use `"`candidate'"', clear
    if _N != `n' | c(k) != `k' {
        test_fail "`testname'" "dimensions differ: reference N=`n' K=`k', candidate N=`=_N' K=`=c(k)'"
        exit
    }
    if "`names'" != "" {
        local j 0
        foreach v of varlist _all {
            local ++j
            local got `"`v'|`: type `v''|`: format `v''|`: variable label `v''"'
            if `"`macval(got)'"' != `"`macval(meta`j')'"' {
                test_fail "`testname'" `"variable `j' differs (name|type|format|label): reference `macval(meta`j')', candidate `macval(got)'"'
                exit
            }
        }
    }
    if "`tolerance'" == "" {
        _cio_positional __cmp_v
        capture cf _all using `renamed'
        if _rc == 0 test_pass "`testname'"
        else test_fail "`testname'" "cf _all comparison failed - data not identical"
        exit
    }
    _cio_positional __cmp_c row
    quietly merge 1:1 __row using `renamed', nogen
    local why
    local min_sigfigs = 99
    forvalues j = 1/`k' {
        capture confirm string variable __cmp_s`j'
        local s_is_str = (_rc == 0)
        capture confirm string variable __cmp_c`j'
        if `s_is_str' != (_rc == 0) {
            local why "var `j' is a string in one dataset only"
            continue, break
        }
        if `s_is_str' {
            quietly count if __cmp_s`j' != __cmp_c`j'
            if r(N) > 0 {
                local why "string var `j' has `r(N)' mismatches"
                continue, break
            }
            continue
        }
        quietly count if missing(__cmp_s`j') != missing(__cmp_c`j')
        if r(N) > 0 {
            local why "var `j' has `r(N)' missing value mismatches"
            continue, break
        }
        tempvar rel
        quietly gen double `rel' = abs(__cmp_s`j' - __cmp_c`j') / max(abs(__cmp_s`j'), abs(__cmp_c`j'), 1e-300) if !missing(__cmp_s`j') & !missing(__cmp_c`j')
        quietly summarize `rel'
        if r(max) != . & r(max) > 0 {
            local var_sf = -log10(r(max))
            if `var_sf' < `min_sigfigs' local min_sigfigs = `var_sf'
            if `var_sf' < $DEFAULT_SIGFIGS {
                local sf_fmt : display %4.1f `var_sf'
                local why "var `j' has only `sf_fmt' sigfigs agreement"
                continue, break
            }
        }
        drop `rel'
    }
    if "`why'" != "" test_fail "`testname'" "`why'"
    else if `min_sigfigs' < 99 & "`sigfigsname'" != "" {
        local sf_fmt : display %4.1f `min_sigfigs'
        test_pass "`testname' (min_sigfigs=`sf_fmt')"
    }
    else test_pass "`testname'"
end

/*******************************************************************************
 * assert_same_import - Compare cimport delimited with import delimited
 *
 * Both commands get the same options (importopts), so header detection is
 * each command's own. Without an encoding() option both read the file as
 * encoding(utf-8), unless autoencoding is given (then each detects it).
 * The imports must agree in dimensions, row order, values, and variable
 * names, storage types, display formats and variable labels.
 *
 * copts() are cimport-only options (threads(), verbose ...), given to cimport
 * after importopts().
 *
 * Syntax: assert_same_import using filename, testname(string) [importopts(string) copts(string) autoencoding]
 ******************************************************************************/
capture program drop assert_same_import
program define assert_same_import
    syntax using/, testname(string) [IMPORTopts(string) COPTS(string) AUTOencoding]
    if "`autoencoding'" == "" & !strpos(lower(`"`importopts'"'), "encoding") local importopts `"`importopts' encoding(utf-8)"'
    preserve
    capture import delimited `using', `importopts' clear
    if _rc {
        local rc = _rc
        restore
        test_fail "`testname'" "import delimited failed with rc=`rc'"
        exit
    }
    tempfile stata_import cimport_import
    quietly save `stata_import'
    capture cimport delimited `using', `importopts' `copts' clear
    if _rc {
        local rc = _rc
        restore
        test_fail "`testname'" "cimport failed with rc=`rc'"
        exit
    }
    quietly save `cimport_import'
    assert_same_positional `stata_import' `cimport_import', testname("`testname'") names
    restore
end

/*******************************************************************************
 * assert_same_export - Compare cexport delimited with export delimited
 *
 * Writes the data with both commands (cexport with crlf on Windows, where
 * export delimited ends lines with CRLF) and requires the same bytes, so
 * quoting, number text, labels and line endings all count. importopts() is
 * accepted for old calls and not used. On a difference the reason shows the
 * bytes around the first one (byte_files.do, loaded when needed).
 *
 * Syntax: assert_same_export [varlist], testname(string) [exportopts(string) ifcond(string) incond(string)]
 ******************************************************************************/
capture program drop assert_same_export
program define assert_same_export
    syntax [varlist], testname(string) [EXPORTopts(string) IMPORTopts(string) IFcond(string) INcond(string)]
    local ifin ""
    if `"`ifcond'"' != "" local ifin `"`ifin' if `ifcond'"'
    if "`incond'" != "" local ifin "`ifin' in `incond'"
    local eol = cond(c(os) == "Windows", "crlf", "")
    tempfile stata_csv cexport_csv
    capture export delimited `varlist' using "`stata_csv'" `ifin', `exportopts' replace
    if _rc {
        test_fail "`testname'" "export delimited failed with rc=`=_rc'"
        exit
    }
    capture cexport delimited `varlist' using "`cexport_csv'" `ifin', `exportopts' `eol' replace
    if _rc {
        test_fail "`testname'" "cexport failed with rc=`=_rc'"
        exit
    }
    capture mata: mata describe cio_first_difference()
    if _rc quietly do "tests/stata/lib/byte_files.do"
    mata: st_local("why", cio_first_difference(st_local("stata_csv"), st_local("cexport_csv")))
    if `"`macval(why)'"' == "" test_pass "`testname'"
    else test_fail "`testname'" `"`macval(why)'"'
end
