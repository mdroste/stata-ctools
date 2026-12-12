* Every outcome-dependent prediction after cppmlhdfe accepts a time-series
* dependent variable (L.y), and equals ppmlhdfe's on the lag as an explicit
* variable (ppmlhdfe's deviance is the row's deviance contribution, not glm's
* signed deviance residual). ppmlhdfe is converged far below cppmlhdfe's
* default tolerance.
do tests/stata/lib/validate_setup.do
set seed 9854
clear
set obs 100
gen time=_n
tsset time
gen double x=rnormal()
gen double y=exp(.2*x+rnormal())
gen double Ly=L.y
quietly ppmlhdfe Ly x, tolerance(1e-14)
foreach option in mu response scores pearson deviance anscombe working {
    quietly predict double ref_`option', `option'
}
capture noisily {
    quietly cppmlhdfe L.y x, noabsorb
    predict double mu, mu
    assert reldif(mu, ref_mu) < 1e-10 if e(sample)
}
if _rc test_fail "cppmlhdfe L.y: fit and predict, mu" "r(`=_rc')"
else test_pass "cppmlhdfe L.y: fit and predict, mu"
foreach option in response scores pearson deviance anscombe working {
    capture noisily {
        predict double result, `option'
        assert !missing(result) if e(sample)
        if "`option'"=="response" assert reldif(result,L.y-mu)<1e-12 if e(sample)
        quietly summarize ref_`option' if e(sample), meanonly
        local scale = max(abs(r(min)), abs(r(max)))
        assert abs(result-ref_`option') < 1e-10*`scale' if e(sample)
    }
    if _rc test_fail "cppmlhdfe L.y: predict, `option'" "r(`=_rc')"
    else test_pass "cppmlhdfe L.y: predict, `option'"
    capture drop result
}
print_summary "cppmlhdfe_time_series_predictions"
global CTOOLS_TEST_COMPLETE "checks"
