do tests/stata/lib/validate_setup.do
sysuse auto, clear
quietly regress price mpg weight
matrix prior = e(b)
capture noisily {
    capture qreg price mpg weight, iterate(1)
    local reference = _rc
    assert `reference' == 498
    quietly regress price mpg weight
    capture cqreg price mpg weight, iterate(1)
    assert _rc == `reference'
    * a fit that fails leaves no estimation results, as qreg's does
    assert "`e(cmd)'" == ""
    capture cqreg price mpg weight, iterate(20) maxiter(200)
    assert _rc == 198
    capture cqreg price mpg weight, maxiter(1)
    assert _rc == 430
    quietly cqreg price mpg weight, iterate(200) maxiter(200)
    matrix both = e(b)
    quietly cqreg price mpg weight, iterate(200)
    assert e(iterations) <= 200 & e(convcode) == 0 & mreldif(e(b), both) == 0
}
if _rc test_fail "iterate budget, conflict and old estimates" "r(`=_rc')"
else test_pass "iterate budget, conflict and old estimates"
print_summary "iteration budget"
global CTOOLS_TEST_COMPLETE "checks"
