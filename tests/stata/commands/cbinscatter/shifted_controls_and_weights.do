/* cbinscatter gives the same bins with a control shifted by 1e8, and
   aweighted quantile bins of equal size. */
do "tests/stata/lib/validate_setup.do"
set seed 281103
set obs 2000
gen double c=1e8+rnormal()
gen double c0=c-1e8
gen double x=rnormal()+c0
gen double y=x+3*c0+rnormal()
quietly cbinscatter y x, controls(c0) nograph
matrix expected=e(bindata)
quietly cbinscatter y x, controls(c) nograph
capture assert mreldif(expected,e(bindata))<1e-6
if _rc test_fail "control shifted by 1e8 gives the same bins" "r(`=_rc')"
else test_pass "control shifted by 1e8 gives the same bins"
clear
set obs 30
gen double x=_n
gen double y=x
gen double w=.1
quietly cbinscatter y x [aw=w], nq(5) genxq(q) nograph
capture noisily {
    forvalues j=1/5 {
        quietly count if q==`j'
        assert r(N)==6
    }
}
if _rc test_fail "aweighted genxq() bins of equal size" "r(`=_rc')"
else test_pass "aweighted genxq() bins of equal size"
print_summary "cbinscatter shifted controls and weights"
global CTOOLS_TEST_COMPLETE "checks"
