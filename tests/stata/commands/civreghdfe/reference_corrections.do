* Small-sample, dofminus() and cluster corrections of civreghdfe against
* ivreg2's (ivreg2 and ranktest installed).
do "tests/stata/lib/validate_setup.do"
version 16
local reference : environment CTOOLS_TEST_REFERENCE_DIR
if `"`reference'"' != "" adopath ++ `"`reference'"'
set obs 100
set seed 2345
gen double z=rnormal()
gen double z2=rnormal()
gen double x=z+.5*z2+rnormal()
gen double y=10+.2*x+rnormal()
gen cl=ceil(_n/5)
foreach options in "" "small" "robust" "robust small" "cluster(cl)" "cluster(cl) small" ///
    "dofminus(2)" "small dofminus(2) sdofminus(3)" "robust dofminus(2) sdofminus(3)" ///
    "small robust dofminus(2) sdofminus(3)" "gmm2s robust" "gmm2s robust small" ///
    "gmm2s robust dofminus(2) sdofminus(3)" "gmm2s robust small dofminus(2) sdofminus(3)" ///
    "noconstant small" "cluster(cl) small dofminus(2) sdofminus(3)" {
    local label = cond(`"`options'"' == "", "default", `"`options'"')
    capture noisily {
        quietly ivreg2 y (x=z z2), `options'
        matrix expected=e(V)
        scalar expected_F=e(F)
        scalar expected_rmse=e(rmse)
        scalar expected_r2a=e(r2_a)
        quietly civreghdfe y (x=z z2), `options'
        matrix actual=e(V)
        assert mreldif(actual,expected)<1e-8
        assert reldif(e(F),expected_F)<1e-8
        assert reldif(e(rmse),expected_rmse)<1e-8
        assert reldif(e(r2_a),expected_r2a)<1e-8
    }
    if _rc test_fail "civreghdfe e(V), F, rmse and r2_a as ivreg2 (`label')" "r(`=_rc')"
    else test_pass "civreghdfe e(V), F, rmse and r2_a as ivreg2 (`label')"
}
* Effective sample size and partialled controls must retain the same corrections.
gen fw=1+mod(_n,3)
gen double aw=.2+runiform()
foreach weight in "" "[fw=fw]" "[aw=aw]" {
    foreach options in "partial(z2)" "partial(z2) small" ///
        "partial(z2) robust dofminus(2) sdofminus(3)" ///
        "partial(z2) cluster(cl) small dofminus(2) sdofminus(3)" {
        local label = strtrim(`"`weight' `options'"')
        capture noisily {
            quietly ivreg2 y z2 (x=z) `weight', `options'
            matrix expected=e(V)
            scalar expected_F=e(F)
            scalar expected_rmse=e(rmse)
            quietly civreghdfe y z2 (x=z) `weight', `options'
            matrix actual=e(V)
            * Compare the common slope: ivreg2 partial() omits the constant from e(V).
            matrix actual=actual[1,1]
            assert mreldif(actual,expected)<1e-8
            assert reldif(e(F),expected_F)<1e-8
            assert reldif(e(rmse),expected_rmse)<1e-8
        }
        if _rc test_fail "civreghdfe partial() e(V), F and rmse as ivreg2 (`label')" "r(`=_rc')"
        else test_pass "civreghdfe partial() e(V), F and rmse as ivreg2 (`label')"
    }
}
* Covariance rank deficiency does not change ivreg2's slope-count divisor.
gen two_clusters=mod(_n,2)
gen double large_scale=1e6*rnormal()
gen double small_scale=1e-6*rnormal()
foreach rhs in "z2" "large_scale small_scale" {
    capture noisily {
        quietly ivreg2 y `rhs' (x=z), cluster(two_clusters) small
        scalar expected_F=e(F)
        scalar expected_df=e(df_m)
        quietly civreghdfe y `rhs' (x=z), cluster(two_clusters) small
        assert e(df_m)==expected_df
        assert reldif(e(F),expected_F)<1e-7
    }
    if _rc test_fail "civreghdfe df_m and F with two clusters as ivreg2 (`rhs')" "r(`=_rc')"
    else test_pass "civreghdfe df_m and F with two clusters as ivreg2 (`rhs')"
}
* LIML with many endogenous regressors: the eigenvalue solver must converge
* (a capped Jacobi gave lambda < 1 from about 8 endogenous regressors).
clear
quietly set obs 2000
set seed 1
forvalues j = 1/15 {
    quietly gen double z`j' = rnormal()
}
quietly gen double u = rnormal()
quietly gen double y = u + rnormal()
forvalues j = 1/12 {
    local jn = `j' + 1
    quietly gen double x`j' = z`j' + 0.5*z`jn' + 0.5*u + rnormal()
    quietly replace y = y + x`j'
}
foreach options in "liml" "fuller(1)" {
    capture noisily {
        quietly ivreg2 y (x1-x12 = z1-z15), `options'
        matrix expected=e(b)
        scalar expected_lambda=e(lambda)
        quietly civreghdfe y (x1-x12 = z1-z15), `options'
        matrix actual=e(b)
        assert e(lambda) >= 1
        assert reldif(e(lambda),expected_lambda)<1e-7
        assert mreldif(actual,expected)<1e-7
    }
    if _rc test_fail "civreghdfe lambda and b with 12 endogenous regressors as ivreg2 (`options')" "r(`=_rc')"
    else test_pass "civreghdfe lambda and b with 12 endogenous regressors as ivreg2 (`options')"
}
* sdofminus() adds to the partial() count in the weak-identification F.
foreach options in "small" "small robust" "small sdofminus(2)" "small robust sdofminus(2)" {
    capture noisily {
        sysuse auto, clear
        quietly ivreg2 price (mpg = weight length) turn headroom, partial(turn) `options'
        scalar expected_cdf=e(cdf)
        scalar expected_widstat=e(widstat)
        quietly civreghdfe price (mpg = weight length) turn headroom, partial(turn) `options'
        assert reldif(e(cdf),expected_cdf)<1e-8
        assert reldif(e(widstat),expected_widstat)<1e-8
    }
    if _rc test_fail "civreghdfe partial() cdf and widstat as ivreg2 (`options')" "r(`=_rc')"
    else test_pass "civreghdfe partial() cdf and widstat as ivreg2 (`options')"
}
* The redundancy LM statistic carries ivreg2's dofminus() scaling unless clustered.
foreach options in "dofminus(5)" "robust dofminus(5)" "cluster(rep78) dofminus(5)" {
    capture noisily {
        sysuse auto, clear
        quietly ivreg2 price weight (mpg = length turn trunk), redundant(trunk) `options'
        scalar expected_redstat=e(redstat)
        scalar expected_redp=e(redp)
        quietly civreghdfe price weight (mpg = length turn trunk), redundant(trunk) `options'
        assert reldif(e(redstat),expected_redstat)<1e-8
        assert reldif(e(redp),expected_redp)<1e-8
    }
    if _rc test_fail "civreghdfe redundant() statistic as ivreg2 (`options')" "r(`=_rc')"
    else test_pass "civreghdfe redundant() statistic as ivreg2 (`options')"
}
* Two-way clustering with an absorbed effect nested in a cluster: the
* headline first-stage F uses the same nested-FE count as the ffirst table.
clear
quietly set obs 600
set seed 4321
gen id = ceil(_n/6)
gen yr = mod(_n,6) + 1
gen double z1 = rnormal()
gen double z2 = rnormal()
gen double a = rnormal()
gen double x = z1 + .3*z2 + rnormal()
gen double y = 1 + .5*x + a + rnormal()
capture noisily {
    quietly civreghdfe y (x = z1 z2) a, absorb(id) vce(cluster id yr) ffirst
    scalar expected_F=el(e(first),rownumb(e(first),"F"),1)
    quietly civreghdfe y (x = z1 z2) a, absorb(id) vce(cluster id yr)
    assert reldif(e(F_first1),expected_F)<1e-10
}
if _rc test_fail "civreghdfe two-way cluster nested FE F_first1 as the ffirst table" "r(`=_rc')"
else test_pass "civreghdfe two-way cluster nested FE F_first1 as the ffirst table"
* endogtest() carries ivreg2's dofminus() scaling unless clustered.
foreach options in "" "robust" "bw(2)" "kiefer" "cluster(id)" "dkraay(3)" "gmm2s robust" "liml" "fw" {
    capture noisily {
        clear
        set seed 90210
        quietly set obs 300
        quietly gen id = ceil(_n/10)
        quietly gen t = mod(_n-1,10) + 1
        quietly xtset id t
        quietly gen n = 1 + mod(_n,3)
        forvalues j = 1/3 {
            quietly gen double z`j' = rnormal()
        }
        quietly gen double u = rnormal()
        quietly gen double x1 = z1 + .5*z2 + u + rnormal()
        quietly gen double x2 = z2 - z3 + .5*u + rnormal()
        quietly gen double y = x1 + x2 + u + rnormal()
        local wt = cond("`options'" == "fw", "[fw=n]", "")
        local opt = cond("`options'" == "fw", "", "`options'")
        quietly ivreg2 y (x1 x2 = z1 z2 z3) `wt', endogtest(x1) dofminus(5) `opt'
        scalar expected_stat=e(estat)
        scalar expected_p=e(estatp)
        quietly civreghdfe y (x1 x2 = z1 z2 z3) `wt', endogtest(x1) dofminus(5) `opt'
        assert reldif(e(estat),expected_stat)<1e-7
        assert reldif(e(estatp),expected_p)<1e-7
    }
    if _rc test_fail "civreghdfe endogtest() with dofminus() as ivreg2 (`options')" "r(`=_rc')"
    else test_pass "civreghdfe endogtest() with dofminus() as ivreg2 (`options')"
}
print_summary "civreghdfe_reference_corrections"
    global CTOOLS_TEST_COMPLETE "checks"
