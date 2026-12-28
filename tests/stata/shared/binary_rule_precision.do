do tests/stata/lib/validate_setup.do
clear
set seed 82716
set obs 800
gen double x = rnormal()
gen double z = rnormal()
gen byte b = 2*x+z+rnormal() > 0
gen byte ef = !b & _n<=150
foreach pair in "logit clogistic" "probit cprobit" {
    gettoken reference candidate : pair
    * Include the adjacent single-precision number at 1, a genuine
    * separation dummy and a constant control without separation.
    foreach spec in "0 1e-8" "0 1e-7" "1 1e-8" "1 1e-7" "1 2^-23" ///
        "100 1e-8" "100 1e-7" "-1 1e-8" "-1 1e-7" "1 0" "0 1" {
        gettoken origin gap : spec
        capture noisily {
            gen double d = `origin' + ef*`gap'
            quietly `reference' b x z d
            gen byte used = e(sample)
            matrix coef = e(b)
            matrix rules = e(rules)
            quietly predict double p1, pr
            quietly predict double r1, pr rules
            quietly `candidate' b x z d
            assert used == e(sample)
            assert mreldif(coef, e(b)) < 1e-7
            assert mreldif(rules, e(rules)) == 0
            quietly predict double p2, pr
            quietly predict double r2, pr rules
            assert (missing(p1) & missing(p2)) | abs(p1-p2) < 1e-7
            assert (missing(r1) & missing(r2)) | abs(r1-r2) < 1e-7
        }
        if _rc test_fail "`candidate' selection and predictions at `origin' plus `gap'" "r(`=_rc')"
        else test_pass "`candidate' selection and predictions at `origin' plus `gap'"
        keep x z b ef
    }
    * This rule requires native screening. The fallback must reuse the
    * observations drawn before screening, including the final RNG state.
    capture noisily {
        gen double d = 1 + ef*1e-8
        set seed 579
        gen byte chosen = runiform() > .5
        local state `c(rngstate)'
        quietly `reference' b x z d if chosen
        gen byte used = e(sample)
        matrix coef = e(b)
        set seed 579
        quietly `candidate' b x z d if runiform() > .5
        assert "`state'" == "`c(rngstate)'"
        assert used == e(sample)
        assert mreldif(coef,e(b)) < 1e-7
        assert strpos("`e(cmdline)'", "runiform()")
    }
    if _rc test_fail "`candidate' keeps random sample on fallback" "r(`=_rc')"
    else test_pass "`candidate' keeps random sample on fallback"
    keep x z b ef
}
print_summary "binary_rule_precision"
global CTOOLS_TEST_COMPLETE "checks"
