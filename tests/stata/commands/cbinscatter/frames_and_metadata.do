* User frame ownership, singleton points, graph and metadata.
do "tests/stata/lib/validate_setup.do"
version 16
set seed 9854
clear
set obs 8
gen x=mod(_n,2)
gen y=_n
gen str1 g=cond(_n==8,"b","a")
gen category=mod(_n,3)
frame create _ctools_graph_frame
frame _ctools_graph_frame: set obs 1
frame _ctools_graph_frame: gen protected=99
capture noisily {
    cbinscatter y x, discrete by(g) linetype(none) nograph
    frame _ctools_graph_frame: assert protected==99
}
if _rc test_fail "cbinscatter leaves a user frame _ctools_graph_frame unchanged" "r(`=_rc')"
else test_pass "cbinscatter leaves a user frame _ctools_graph_frame unchanged"
* (binscatter's bins: group a at x 0 and 1, both y 4; group b, the
* singleton, at x 0, y 8; the counts 3, 4 and 1)
capture noisily {
    matrix bins=e(bindata)
    matrix list bins
    assert rowsof(bins)==3
    matrix ref=(1,1,0,4,3 \ 1,2,1,4,4 \ 2,1,0,8,1)
    assert mreldif(bins,ref)==0
    assert "`e(by)'"=="g"
}
if _rc test_fail "cbinscatter discrete by(): singleton group's point in e(bindata), e(by)" "r(`=_rc')"
else test_pass "cbinscatter discrete by(): singleton group's point in e(bindata), e(by)"
* (a fit line needs two points in every group: binscatter stops with r(2001))
foreach line in lfit qfit {
    capture binscatter y x, discrete by(g) linetype(`line') nodraw
    local rcb=_rc
    capture cbinscatter y x, discrete by(g) linetype(`line') nograph
    if _rc==2001 & `rcb'==2001 test_pass "cbinscatter `line' with a singleton by() group: r(2001)"
    else test_fail "cbinscatter `line' with a singleton by() group: r(2001)" "r(`=_rc'), binscatter r(`rcb')"
}
capture noisily {
    cbinscatter y x, controls(i.category) nograph
    assert "`e(controls)'"=="i.category"
}
if _rc test_fail "cbinscatter e(controls) keeps i.category" "r(`=_rc')"
else test_pass "cbinscatter e(controls) keeps i.category"
program define twoway
    assert strpos(`"`0'"',"connect(l)")>0
end
capture noisily {
    cbinscatter y x, linetype(connect)
    cbinscatter y x, by(g) linetype(connect)
}
local rc=_rc
program drop twoway
if `rc' test_fail "cbinscatter linetype(connect) draws connected lines, with and without by()" "r(`rc')"
else test_pass "cbinscatter linetype(connect) draws connected lines, with and without by()"
foreach line in none connect {
    capture cbinscatter y x, linetype(`line') reportreg nograph
    if _rc==198 test_pass "cbinscatter reportreg with linetype(`line') refused"
    else test_fail "cbinscatter reportreg with linetype(`line')" "r(`=_rc')"
}
* (reportreg shows the fit regression; e() stays cbinscatter's, with the
* fit binscatter reports: binscatter's e(y1_coefs) (slope, constant) are
* e(coefs) (constant, slope))
capture noisily {
    quietly binscatter y x, reportreg nodraw
    matrix ref=e(y1_coefs)
    cbinscatter y x, reportreg nograph
    assert "`e(cmd)'"=="cbinscatter"
    matrix got=e(coefs)
    assert reldif(got[1,1],ref[1,2])<1e-12 & reldif(got[1,2],ref[1,1])<1e-12 & missing(got[1,3]) & missing(got[1,4])
}
if _rc test_fail "cbinscatter reportreg posts e(cmd)" "r(`=_rc')"
else test_pass "cbinscatter reportreg posts e(cmd)"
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
    capture noisily {
        quietly cbinscatter y x [aw=w], `options' nograph
        matrix expected_bins=e(bindata)
        cbinscatter y x [aw=w], `options' reportreg nograph
        matrix actual_bins=e(bindata)
        assert mreldif(actual_bins,expected_bins)==0
        assert "`e(cmd)'"=="cbinscatter"
    }
    if _rc test_fail "cbinscatter reportreg leaves the bins unchanged (`options')" "r(`=_rc')"
    else test_pass "cbinscatter reportreg leaves the bins unchanged (`options')"
}
print_summary "cbinscatter_frames_and_metadata"
    global CTOOLS_TEST_COMPLETE "checks"
