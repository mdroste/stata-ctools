* Regression coverage for audit A01-A29. Run from the repository root.
version 16
clear all
set more off
set seed 9854
adopath ++ build
local candidate : environment CTOOLS_TEST_PLUGIN_DIR
if `"`candidate'"' != "" adopath ++ `"`candidate'"'
args fixtures
if `"`fixtures'"' == "" local fixtures "tests/data/oct22"
* A01, A11-A14: independent IV reference and positive-DF tiny model.
set obs 100
gen double z=rnormal()
gen double x=z+rnormal()
gen double y=10+.05*x+rnormal()
foreach options in "small" "small robust" "noconstant small" {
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
quietly civreghdfe y (x=z)
matrix large=e(V)
scalar rms=e(rmse)
quietly civreghdfe y (x=z), small
matrix small=e(V)
assert reldif(small[1,1]/large[1,1],100/98)<1e-10
quietly civreghdfe y (x=z), small dofminus(2) sdofminus(3)
matrix adjusted=e(V)
assert e(df_r)==93
assert reldif(adjusted[1,1]/small[1,1],98/93)<1e-10
quietly civreghdfe y (x=z), robust
matrix large=e(V)
quietly civreghdfe y (x=z), robust dofminus(2)
matrix adjusted=e(V)
assert reldif(adjusted[1,1]/large[1,1],100/98)<1e-10
clear
input double(y x z)
1 1 1
4 3 2
2 2 3
5 4 4
end
quietly civreghdfe y (x=z), small
assert e(N)==4 & e(df_r)==2
    global CTOOLS_TEST_COMPLETE "asserts"
