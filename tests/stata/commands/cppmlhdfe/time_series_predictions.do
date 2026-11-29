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
* A15: every outcome-dependent PPML prediction accepts TS expressions.
clear
set obs 100
gen time=_n
tsset time
gen double x=rnormal()
gen double y=exp(.2*x+rnormal())
quietly cppmlhdfe L.y x, noabsorb
predict double mu, mu
foreach option in response scores pearson deviance anscombe working {
    predict double result, `option'
    assert !missing(result) if e(sample)
    if "`option'"=="response" assert reldif(result,L.y-mu)<1e-12 if e(sample)
    drop result
}
    global CTOOLS_TEST_COMPLETE "asserts"
