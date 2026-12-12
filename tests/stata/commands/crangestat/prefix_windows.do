* Prefix sums next to a 1e16 value: single-row windows and excludeself in
* three-row windows stay exact
do "tests/stata/lib/validate_setup.do"
version 16
set seed 9854
clear
set obs 64
gen double x=_n-1
replace x=1e16 in 1
gen key=_n
capture noisily {
    crangestat (mean) m=x (sum) s=x, interval(key 0 0)
    assert m==x & s==x
}
if _rc test_fail "single-row windows return each value next to 1e16" "r(`=_rc')"
else test_pass "single-row windows return each value next to 1e16"
capture noisily {
    crangestat (mean) m2=x (sum) s2=x, interval(key -1 1) excludeself
    assert m2==x & s2==2*x if inrange(_n,3,63)
}
if _rc test_fail "excludeself sums stay exact once 1e16 leaves the window" "r(`=_rc')"
else test_pass "excludeself sums stay exact once 1e16 leaves the window"
print_summary "crangestat prefix windows"
global CTOOLS_TEST_COMPLETE "checks"
