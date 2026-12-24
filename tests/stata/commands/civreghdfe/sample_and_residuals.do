* civreghdfe's e(sample), residuals() and residuals2, and predict after it.
do tests/stata/lib/validate_setup.do
set seed 530467
program p1_iv
    clear
    set seed 2050
    set obs 400
    gen group = ceil(_n/20)
    replace group = 999 in 400
    gen double z = rnormal()
    gen double x = z + rnormal()
    gen double y = 10*group + 2*x + rnormal()
    replace z = . in 6
    civreghdfe y (x=z) if _n>3, absorb(group) residuals(savedres)
    count if e(sample)
    assert r(N) == e(N) & r(N) == 395
    assert !missing(savedres) if _n>3 & _n!=6 & _n!=400
    assert missing(savedres) if _n<=3 | _n==6 | _n==400
    assert !e(sample) if _n<=3 | _n==6 | _n==400
    assert "`e(resid)'" == "savedres"
    predict double residual, residuals
    predict double fit, xbd
    assert residual == savedres
    assert abs(y-fit-residual) < 1e-10 if e(sample)
    tempvar meanres
    egen double `meanres' = mean(residual), by(group)
    assert abs(`meanres') < 1e-7 if e(sample)
    estimates store iv_saved
    quietly regress y x
    estimates restore iv_saved
    predict double restored, residuals
    assert restored == savedres
    gen _reghdfe_resid = 999
    civreghdfe y (x=z), absorb(group) residuals2
    count if e(sample)
    assert r(N) == e(N) & r(N) == 398
    assert !missing(_reghdfe_resid) if e(sample)
    assert _reghdfe_resid != 999 if e(sample)
end

capture noisily p1_iv
if _rc test_fail "P1 iv" "r(`=_rc')"
else test_pass "P1 iv"

* suest needs a score no single variable gives after an IV fit: refused, as
* after ivreg2; predict, score with a name gives the residuals
foreach spec in "(x = z)" "x" {
    capture noisily {
        clear
        set seed 4711
        quietly set obs 200
        quietly gen double z = rnormal()
        quietly gen double x = z + rnormal()
        quietly gen double y = x + 2*rnormal()
        estimates clear
        quietly civreghdfe y `spec'
        predict double sc, score
        quietly predict double res, residuals
        assert sc == res
        estimates store civ_fit
        quietly regress y x
        estimates store ols_fit
        capture suest civ_fit ols_fit
        assert _rc == 322
        estimates clear
    }
    if _rc test_fail "suest after civreghdfe y `spec' is refused" "r(`=_rc')"
    else test_pass "suest after civreghdfe y `spec' is refused"
}
print_summary "sample_and_residuals"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
