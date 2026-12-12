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
print_summary "cbsample strL key threads"
global CTOOLS_TEST_COMPLETE "checks"
