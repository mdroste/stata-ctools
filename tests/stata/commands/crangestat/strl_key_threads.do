do "tests/stata/lib/validate_setup.do"
* crangestat by() a strL key with threads(2) on 250,010 rows, called twice
set seed 281101
set obs 250010
gen strL key = string(mod(_n,4))
gen double x = _n
gen double y = 2*x
gen double w = 0
capture noisily {
    forvalues repeat = 1/2 {
        crangestat (mean) yr=y, interval(x 0 0) by(key) threads(2)
        assert yr == y
        drop yr
    }
}
if _rc test_fail "strL key with threads(2), twice: crangestat zero-width mean" "r(`=_rc')"
else test_pass "strL key with threads(2), twice: crangestat zero-width mean"
print_summary "crangestat strL key threads"
global CTOOLS_TEST_COMPLETE "checks"
