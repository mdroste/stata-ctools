* center with a HAC covariance (robust bw(3)) on a short deterministic
* series, against ivreg2.
do tests/stata/lib/validate_setup.do
set seed 516083
program p2_center
    clear
    set obs 30
    gen t = _n
    gen y = sin(t)
    gen x = cos(t)
    gen z = t^2
    tsset t
    quietly ivreg2 y (x=z), robust bw(3) center
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    quietly civreghdfe y (x=z), robust bw(3) center
    assert mreldif(e(b), `b') < 1e-7 & mreldif(e(V), `V') < 1e-7
end

capture noisily p2_center
if _rc test_fail "A18-A29: center" "r(`=_rc')"
else test_pass "A18-A29: center"
print_summary "civreghdfe_hac_center"
    global CTOOLS_TEST_COMPLETE "checks"
