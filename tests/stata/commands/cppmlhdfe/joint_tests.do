* The model Wald test (e(chi2), e(df_m)) counts only the regressors the fit
* retained, as ppmlhdfe's does, wherever the omitted one sits in the list.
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
        else assert reldif(e(chi2),reference_chi2) < 1e-12
    }
    }
}
if _rc test_fail "A14 PPML joint tests select retained regressors" "r(`=_rc')"
else test_pass "A14 PPML joint tests select retained regressors"
* The statistic does not depend on the units of the regressors
capture noisily {
    clear
    set obs 900
    set seed 71
    gen g = ceil(_n/10)
    gen double x = rnormal()
    gen double z = rnormal()
    gen double y = rpoisson(exp(.3+.4*x+.2*z))
    gen double scaled = 1e10*z
    foreach vc in "vce(robust)" "vce(cluster g)" {
        cppmlhdfe y x z, absorb(g) `vc'
        scalar reference_chi2 = e(chi2)
        assert !missing(reference_chi2)
        cppmlhdfe y x scaled, absorb(g) `vc'
        assert reldif(e(chi2),reference_chi2) < 1e-8
    }
}
if _rc test_fail "PPML joint test with regressors of very different scales" "r(`=_rc')"
else test_pass "PPML joint test with regressors of very different scales"
print_summary "joint_tests"
    global CTOOLS_TEST_COMPLETE "checks"
