do "tests/stata/lib/validate_setup.do"
* cdestring of a strL variable with threads(2) on 250,010 rows, called twice
set seed 281101
set obs 250010
gen strL key = string(mod(_n,4))
gen double x = _n
gen double y = 2*x
gen double w = 0
capture noisily {
    forvalues repeat = 1/2 {
        cdestring key, gen(k) threads(2)
        destring key, gen(k_ref)
        assert k == k_ref & k == real(key)
        assert "`: type k'" == "`: type k_ref'"
        drop k k_ref
    }
}
if _rc test_fail "strL key with threads(2), twice: cdestring values" "r(`=_rc')"
else test_pass "strL key with threads(2), twice: cdestring values"
print_summary "cdestring strL threads"
global CTOOLS_TEST_COMPLETE "checks"
