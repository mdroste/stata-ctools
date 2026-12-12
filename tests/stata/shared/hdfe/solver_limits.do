* Solvers that run out of iterations return r(430) and leave no outputs
* (creghdfe, civreghdfe, cppmlhdfe); zero iterate() or tolerance() is refused.
do tests/stata/lib/validate_setup.do
capture noisily {
    clear
    set obs 1000
    set seed 742913
    gen g = ceil(_n/10)
    gen h = ceil(runiform()*50)
    gen double z = rnormal()
    gen double x = z+rnormal()+g/10+h/5
    gen double y = .7*x+g/5-h/7+rnormal()
    capture creghdfe y x, absorb(g h) iterate(1) tolerance(1e-14) residuals(res)
    assert _rc == 430
    capture confirm variable res
    assert _rc == 111
    capture civreghdfe y (x=z), absorb(g h) maxiter(1) tolerance(1e-14)
    assert _rc == 430
    foreach option in "iterate(0)" "tolerance(0)" {
        capture creghdfe y x, absorb(g h) `option'
        assert _rc == 198
    }
    creghdfe y x, absorb(g h) tolerance(1e-10)
    assert !missing(_b[x])
    replace y = rpoisson(exp(.3+.05*x+g/200+h/100))
    capture cppmlhdfe y x, absorb(g h) irlsmaxiter(1)
    assert _rc == 430
}
if _rc test_fail "A04 exhausted solvers return errors" "r(`=_rc')"
else test_pass "A04 exhausted solvers return errors"
print_summary "solver_limits"
    global CTOOLS_TEST_COMPLETE "checks"
