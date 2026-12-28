do "tests/stata/lib/validate_setup.do"
tempfile other master
set obs 2
gen t = _n
quietly save `other'
quietly save `master'
foreach mode in "" "snapshot" {
    foreach kind in "double" "strL" {
        quietly use `master', clear
        if "`kind'" == "strL" gen strL text = "row " + string(_n)
        global CTOOLS_crangejoin_fault post
        capture crangejoin t . . using `other', `mode'
        local rc = _rc
        global CTOOLS_crangejoin_fault
        capture noisily {
            assert `rc' == 1 & _N == 2 & `"`c(filename)'"' == `"`master'"'
            crangejoin t . . using `other', `mode'
            assert _N == 4 & `"`c(filename)'"' == "" & `"$S_FNDATE"' == ""
            capture save, replace
            assert _rc != 0
            quietly use `master', clear
            assert _N == 2 & c(k) == 1 & t == _n
        }
        if _rc test_fail "join detaches master only on commit `mode' `kind'" "r(`=_rc')"
        else test_pass "join detaches master only on commit `mode' `kind'"
    }
}

print_summary "crangejoin save target"
global CTOOLS_TEST_COMPLETE "checks"
