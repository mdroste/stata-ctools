* civreghdfe against an independent IV reference (ivregress 2sls), its
* small-sample and dofminus() scaling, and a tiny model with positive df.
do "tests/stata/lib/validate_setup.do"
version 16
set seed 9854
set obs 100
gen double z=rnormal()
gen double x=z+rnormal()
gen double y=10+.05*x+rnormal()
foreach options in "small" "small robust" "noconstant small" {
    capture noisily {
        quietly ivregress 2sls y (x=z), `options'
        matrix expected=e(V)
        quietly test x
        scalar expected_F=r(F)
        quietly summarize y
        scalar expected_tss=(r(N)-1)*r(Var)
        if strpos("`options'","noconstant") scalar expected_tss=expected_tss+r(N)*r(mean)^2
        quietly civreghdfe y (x=z), `options'
        matrix actual=e(V)
        noi di "IV `options' Vdiff=" mreldif(actual,expected) " F=" e(F) " expected=" expected_F " TSSdiff=" reldif(e(tss),expected_tss)
        assert mreldif(actual,expected)<1e-8
        assert reldif(e(F),expected_F)<1e-8
        assert reldif(e(tss),expected_tss)<1e-12
        assert e(df_m)==1
    }
    if _rc test_fail "civreghdfe e(V), F, tss and df_m as ivregress 2sls (`options')" "r(`=_rc')"
    else test_pass "civreghdfe e(V), F, tss and df_m as ivregress 2sls (`options')"
}
capture noisily {
    quietly civreghdfe y (x=z)
    matrix large=e(V)
    quietly civreghdfe y (x=z), small
    matrix small=e(V)
    assert reldif(small[1,1]/large[1,1],100/98)<1e-10
    quietly civreghdfe y (x=z), small dofminus(2) sdofminus(3)
    matrix adjusted=e(V)
    assert e(df_r)==93
    assert reldif(adjusted[1,1]/small[1,1],98/93)<1e-10
}
if _rc test_fail "civreghdfe small and small dofminus() sdofminus() scale e(V) by N/df" "r(`=_rc')"
else test_pass "civreghdfe small and small dofminus() sdofminus() scale e(V) by N/df"
capture noisily {
    quietly civreghdfe y (x=z), robust
    matrix large=e(V)
    quietly civreghdfe y (x=z), robust dofminus(2)
    matrix adjusted=e(V)
    assert reldif(adjusted[1,1]/large[1,1],100/98)<1e-10
}
if _rc test_fail "civreghdfe robust dofminus() scales e(V) by N/(N-dofminus)" "r(`=_rc')"
else test_pass "civreghdfe robust dofminus() scales e(V) by N/(N-dofminus)"
clear
input double(y x z)
1 1 1
4 3 2
2 2 3
5 4 4
end
capture noisily {
    quietly civreghdfe y (x=z), small
    assert e(N)==4 & e(df_r)==2
}
if _rc test_fail "civreghdfe four-observation model: N 4, df_r 2" "r(`=_rc')"
else test_pass "civreghdfe four-observation model: N 4, df_r 2"
* every regressor constant within the absorbed effects: all omitted, rc 0
foreach spec in "(one = z)" "one" "one (= z)" {
    capture noisily {
        clear
        set obs 100
        gen g = mod(_n, 5)
        gen one = 1
        gen double z = rnormal()
        gen double y = rnormal()
        quietly ivreghdfe y `spec', absorb(g)
        local ref_N = e(N)
        local ref_rss = e(rss)
        quietly civreghdfe y `spec', absorb(g)
        assert e(N) == `ref_N' & reldif(e(rss), `ref_rss') < 1e-10
        assert colsof(e(b)) == 1 & el(e(b), 1, 1) == 0
    }
    if _rc test_fail "civreghdfe with only a constant regressor: `spec'" "r(`=_rc')"
    else test_pass "civreghdfe with only a constant regressor: `spec'"
}
print_summary "civreghdfe_independent_reference"
    global CTOOLS_TEST_COMPLETE "checks"
