do "tests/stata/lib/validate_setup.do"
* cbsample strata() a strL key with threads(2) on 250,010 rows, called twice
set seed 281101
set obs 250010
gen strL key = string(mod(_n,4))
gen double x = _n
gen double y = 2*x
gen double w = 0
capture noisily {
    forvalues repeat = 1/2 {
        cbsample, strata(key) weight(w) threads(2)
        quietly summarize w, meanonly
        assert r(sum) == _N
    }
}
if _rc test_fail "strL key with threads(2), twice: cbsample weights sum to _N" "r(`=_rc')"
else test_pass "strL key with threads(2), twice: cbsample weights sum to _N"
capture noisily {
    scalar _cbsample_nobs=951
    scalar _cbsample_time_total=729
    foreach invalid in -1 257 {
        capture cbsample 25, threads(`invalid')
        assert _rc==198 & scalar(_cbsample_nobs)==951 & scalar(_cbsample_time_total)==729
    }
}
if _rc test_fail "invalid threads leave previous diagnostics intact" "r(`=_rc')"
else test_pass "invalid threads leave previous diagnostics intact"

* A clustered draw with equal cluster sizes uses csort internally at this size.
clear
set obs 300000
gen long cluster=ceil(_n/500)
scalar _csort_held=731
capture noisily {
    cbsample, cluster(cluster) idcluster(newid)
    assert _N==300000 & scalar(_csort_held)==731
}
if _rc test_fail "nested csort preserves a preexisting held diagnostic" "r(`=_rc')"
else test_pass "nested csort preserves a preexisting held diagnostic"
print_summary "cbsample strL key threads"
global CTOOLS_TEST_COMPLETE "checks"
