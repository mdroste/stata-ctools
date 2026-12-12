* r() from before the command, used in its if: the sample is the one the
* qualifier picks when the command starts (creghdfe, civreghdfe, crangestat).
do "tests/stata/lib/validate_setup.do"
set seed 615
clear
set obs 100
gen double x = _n
gen double z = rnormal()
gen double d = z+rnormal()
gen double y = x+d+rnormal()
gen g = mod(_n,5)
gen byte eligible = x<50.5
summarize x, meanonly
capture noisily {
    creghdfe y x if x<r(mean), absorb(g)
    assert e(sample)==eligible
}
if _rc test_fail "ASTRA-17 OLS incoming r sample" "r(`=_rc')"
else test_pass "ASTRA-17 OLS incoming r sample"
summarize x, meanonly
capture noisily {
    civreghdfe y x (d=z) if x<r(mean), absorb(g)
    assert e(sample)==eligible
}
if _rc test_fail "ASTRA-17 IV incoming r sample" "r(`=_rc')"
else test_pass "ASTRA-17 IV incoming r sample"
summarize x, meanonly
capture noisily {
    crangestat (mean) y if x<r(mean), interval(x . .)
    assert missing(y_mean)==!eligible
}
if _rc test_fail "ASTRA-17 range statistics incoming r sample" "r(`=_rc')"
else test_pass "ASTRA-17 range statistics incoming r sample"
print_summary "incoming_r_sample"
global CTOOLS_TEST_COMPLETE "checks"
