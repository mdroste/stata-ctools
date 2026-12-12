* Fixed-effect variables with values near 2^63 or with fractions, and
* frequency weights summing past 2^31: the same slope as small integer labels.
do "tests/stata/lib/validate_setup.do"

capture noisily {
    clear
    set obs 120
    gen double x = _n + sin(_n)
    gen double y = 3 + 2*x + cos(_n)
    gen byte g = mod(_n, 3)
    gen double large_g = cond(g==0, -2^63, cond(g==1, 2^62, 1e30))
    quietly creghdfe y x, absorb(g)
    scalar slope = _b[x]
    quietly creghdfe y x, absorb(large_g)
    assert reldif(_b[x], scalar(slope)) < 1e-10
    replace large_g = g + .25
    quietly creghdfe y x, absorb(large_g)
    assert reldif(_b[x], scalar(slope)) < 1e-10

    gen double w = 300000000
    foreach vce in "" "vce(robust)" "vce(cluster g)" {
        quietly creghdfe y x [fw=w], absorb(g) `vce'
        assert e(N)==36000000000
        assert reldif(_b[x], scalar(slope)) < 1e-10
        assert _se[x]>0 & _se[x]<.
    }
}
if _rc test_fail "large FE labels and frequency weights" "r(`=_rc')"
else test_pass "large FE labels and frequency weights"

print_summary "creghdfe extreme FE values and frequency weights"
global CTOOLS_TEST_COMPLETE "checks"
