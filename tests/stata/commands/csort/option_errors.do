do "tests/stata/lib/validate_setup.do"
* csort refuses a negative threads() or stream()
set seed 281101
set obs 250010
gen strL key = string(mod(_n,4))
gen double x = _n
gen double y = 2*x
gen double w = 0
foreach opt in "threads(-3)" "stream(-5)" {
    capture csort x, `opt'
    if _rc == 198 test_pass "csort rejects `opt'"
    else test_fail "csort rejects `opt'" "r(`=_rc')"
}
clear
set obs 10
gen k = 11 - _n
gen row = _n
foreach route in plain range strL shortcut {
    local in
    if "`route'" == "range" local in "in 2/8"
    if "`route'" == "strL" gen strL payload = "x"
    if "`route'" == "shortcut" {
        drop payload
        sort k
    }
    foreach limit in -1 257 {
        capture csort k `in', threads(`limit')
        local rc = _rc
        capture assert `rc' == 198 & row == cond("`route'" == "shortcut", 11 - _n, _n)
        if _rc test_fail "reject threads(`limit') on `route' before sorting" "r(`rc') or order changed"
        else test_pass "reject threads(`limit') on `route' before sorting"
    }
}
* Plugin timing and thread diagnostics must come from the scalar namespace.
clear
set obs 100
gen x=101-_n
foreach item in time_load time_sort time_permute time_store time_stream time_cleanup time_total ///
    stream threads_max openmp_enabled {
    gen double _csort_`item'=748
}
scalar _csort_time_total=228
scalar _csort_held=731
capture noisily {
    csort x
    assert r(N)==100 & "`r(cmd)'"=="csort" & x==_n
    foreach item in time_load time_sort time_permute time_store time_stream time_cleanup time_total ///
        stream threads_max openmp_enabled {
        assert r(`item')!=748 & _csort_`item'==748
    }
    assert r(time_total)!=228 & scalar(_csort_time_total)==228
    capture csort nonexistent
    assert _rc==111 & scalar(_csort_held)==731 & scalar(_csort_time_total)==228
}
if _rc test_fail "csort result scalars despite same-name variables" "r(`=_rc')"
else test_pass "csort result scalars despite same-name variables"
print_summary "csort option errors"
global CTOOLS_TEST_COMPLETE "checks"
