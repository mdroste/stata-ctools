/* Regression contracts for the 21 SEP24_ASTRA_AUDIT findings. */
do tests/stata/lib/validate_setup.do
capture noisily {
    clear
    set obs 600
    set seed 92815
    gen g = ceil(_n/10)
    gen double x = rnormal()
    gen double z = rnormal()
    gen double zero = 0
    gen double y = rpoisson(exp(.3+.4*x+.2*z+g/200))
    gen byte small_cluster = 1+mod(g,2)
    foreach vc in "vce(robust)" "vce(cluster g)" "vce(cluster small_cluster)" {
    foreach vars in "zero x z" "x zero z" "x z zero" {
        ppmlhdfe y `vars', absorb(g) `vc'
        scalar reference_chi2 = e(chi2)
        scalar reference_df = e(df_m)
        cppmlhdfe y `vars', absorb(g) `vc'
        assert e(df_m) == reference_df
        if missing(reference_chi2) assert missing(e(chi2))
        else assert reldif(e(chi2),reference_chi2) < 1e-6
    }
    }
}
if _rc test_fail "A14 PPML joint tests select retained regressors" "r(`=_rc')"
else test_pass "A14 PPML joint tests select retained regressors"
print_summary "joint_tests"
if $TESTS_FAILED > 0 exit 9
    global CTOOLS_TEST_COMPLETE "checks"
