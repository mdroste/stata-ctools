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
print_summary "csort option errors"
global CTOOLS_TEST_COMPLETE "checks"
