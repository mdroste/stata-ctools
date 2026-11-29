/* Regression contracts for SEP22_ASTRA_AUDIT.md. No network data required. */
do tests/stata/lib/validate_setup.do
capture noisily {
    clear
    set obs 402
    set seed 45680
    gen g = ceil(_n/20)
    replace g = 99 in 401
    replace g = 98 in 402
    gen double x = rnormal()
    gen double y = .4*x + g/10 + rnormal()
    gen double yp = rpoisson(exp(.3*x))
    creghdfe y x if _n <= 401, absorb(g) residuals(res)
    assert e(N) == 400
    count if e(sample)
    assert r(N) == 400
    assert e(sample) == (_n <= 400)
    assert !missing(res) == e(sample)
    estimates store ols_sample
    cppmlhdfe yp x if _n <= 401, absorb(g)
    assert e(N) == 400
    assert e(sample) == (_n <= 400)
    estimates restore ols_sample
    assert e(sample) == (_n <= 400)
}
if _rc test_fail "S05 final sample and residuals" "r(`=_rc')"
else test_pass "S05 final sample and residuals"
print_summary "sample_and_residuals"
if $TESTS_FAILED > 0 exit 9

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
