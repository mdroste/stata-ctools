do "tests/stata/lib/validate_setup.do"
* csample by() a strL key with threads(2) on 250,010 rows, called twice, and
* in with by(), which csample refuses as sample does
set seed 281101
set obs 250010
gen strL key = string(mod(_n,4))
gen double x = _n
gen double y = 2*x
gen double w = 0
capture noisily {
    forvalues repeat = 1/2 {
        preserve
        csample 10, by(key) threads(2)
        assert inrange(_N,24999,25004)
        restore
    }
}
if _rc test_fail "strL key with threads(2), twice: csample keeps 10% of each key" "r(`=_rc')"
else test_pass "strL key with threads(2), twice: csample keeps 10% of each key"
capture csample 10 in 1/20, by(key)
if _rc == 190 test_pass "csample in with by(strL key): r(190)"
else test_fail "csample in with by(strL key): r(190)" "r(`=_rc')"
print_summary "csample strL key threads"
global CTOOLS_TEST_COMPLETE "checks"
