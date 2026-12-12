* A weight expression gives the estimates of the same weights stored in a
* variable (creghdfe, cppmlhdfe, civreghdfe); cppmlhdfe's predict refuses mu
* without saved effects, before and after estimates restore, and gives xb.
do tests/stata/lib/validate_setup.do
capture noisily {
    clear
    set obs 400
    set seed 45682
    gen g = ceil(_n/20)
    gen double x = rnormal()
    gen double z = x+rnormal()
    gen double y = .4*x + rnormal()
    gen double yp = rpoisson(exp(.3*x))
    gen double w = 1+runiform()
    gen double twice = 2*w
    foreach cmd in creghdfe cppmlhdfe civreghdfe {
        local dep = cond("`cmd'" == "cppmlhdfe", "yp", "y")
        local rhs = cond("`cmd'" == "civreghdfe", "(x=z)", "x")
        `cmd' `dep' `rhs' [aw=2*w], absorb(g)
        matrix B = e(b)
        matrix V = e(V)
        `cmd' `dep' `rhs' [aw=twice], absorb(g)
        mata: assert(mreldif(st_matrix("B"),st_matrix("e(b)")) < 1e-7)
        mata: assert(mreldif(st_matrix("V"),st_matrix("e(V)")) < 1e-7)
    }
    cppmlhdfe yp x, absorb(g)
    estimates store ppml_prediction
    capture predict double mu
    assert _rc == 198
    capture confirm variable mu
    assert _rc == 111
    predict double xb, xb
    assert reldif(xb, x*_b[x]+_b[_cons]) < 1e-7
    estimates restore ppml_prediction
    capture predict double mu
    assert _rc == 198
}
if _rc test_fail "S09/S10 predictions and weight expressions" "r(`=_rc')"
else test_pass "S09/S10 predictions and weight expressions"
print_summary "predictions_and_weight_expressions"

    global CTOOLS_TEST_COMPLETE "checks"
