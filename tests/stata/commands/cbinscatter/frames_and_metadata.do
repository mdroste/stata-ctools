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
* A20/A21/A27-A29: user frame ownership, singleton points, graph and metadata.
clear
set obs 8
gen x=mod(_n,2)
gen y=_n
gen str1 g=cond(_n==8,"b","a")
gen category=mod(_n,3)
frame create _ctools_graph_frame
frame _ctools_graph_frame: set obs 1
frame _ctools_graph_frame: gen protected=99
cbinscatter y x, discrete by(g) linetype(none) nograph
frame _ctools_graph_frame: assert protected==99
matrix bins=e(bindata)
matrix list bins
assert rowsof(bins)>=3
assert bins[3,4]==8 & bins[3,5]==1
assert "`e(by)'"=="g"
foreach line in lfit qfit {
    capture cbinscatter y x, discrete by(g) linetype(`line') nograph
    assert _rc==2001
}
cbinscatter y x, controls(i.category) nograph
assert "`e(controls)'"=="i.category"
program define twoway
    assert strpos(`"`0'"',"connect(l)")>0
end
cbinscatter y x, linetype(connect)
cbinscatter y x, by(g) linetype(connect)
program drop twoway
foreach line in none connect {
    capture cbinscatter y x, linetype(`line') reportreg nograph
    assert _rc==198
}
cbinscatter y x, reportreg nograph
assert "`e(cmd)'"=="cbinscatter"
frame drop _ctools_graph_frame

* Reporting must also work with residualization, groups, weights and polynomials.
clear
set obs 100
gen double x=rnormal()
gen double c=rnormal()
gen double y=2*x+c+rnormal()
gen group=mod(_n,2)
gen fe=mod(_n,10)
gen w=1+mod(_n,3)
foreach options in "controls(c)" "controls(c) absorb(fe)" ///
    "controls(c) by(group) linetype(qfit)" "method(binsreg) controls(c) absorb(fe)" {
    quietly cbinscatter y x [aw=w], `options' nograph
    matrix expected_bins=e(bindata)
    cbinscatter y x [aw=w], `options' reportreg nograph
    matrix actual_bins=e(bindata)
    assert mreldif(actual_bins,expected_bins)==0
    assert "`e(cmd)'"=="cbinscatter"
}
    global CTOOLS_TEST_COMPLETE "asserts"
