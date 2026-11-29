* Additional parity against installed reference ado commands.
* Install ivreg2/ranktest, binscatter and psmatch2 before running.
version 16
clear all
set more off
adopath ++ build
local candidate : environment CTOOLS_TEST_PLUGIN_DIR
if `"`candidate'"' != "" adopath ++ `"`candidate'"'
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
* Singleton fit requirements differ from retaining singleton scatter points.
clear
set obs 8
gen x=mod(_n,2)
gen y=_n
gen g=(_n==8)
foreach line in none lfit qfit {
    capture quietly binscatter y x, by(g) discrete linetype(`line') nodraw
    local expected_rc=_rc
    capture quietly cbinscatter y x, by(g) discrete linetype(`line') nograph
    assert _rc==`expected_rc'
}
    global CTOOLS_TEST_COMPLETE "asserts"
