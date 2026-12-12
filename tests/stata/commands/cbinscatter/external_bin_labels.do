/* cbinscatter xq() labels above INT_MAX are kept exactly in e(bindata),
   with and without controls. */
do "tests/stata/lib/validate_setup.do"
set seed 614
clear
set obs 30
gen double x = _n
gen double y = 2*x+mod(_n,3)
gen double q = cond(_n<=10, 2147483648, cond(_n<=20, 2^40, 2^50))
cbinscatter y x, xq(q) nograph linetype(none)
matrix bins=e(bindata)
capture assert bins[1,2]==2147483648 & bins[2,2]==2^40 & bins[3,2]==2^50
if _rc test_fail "ASTRA-22 exact external bin labels above INT_MAX" "r(`=_rc')"
else test_pass "ASTRA-22 exact external bin labels above INT_MAX"
* Covariate adjustment must still index bins by their internal dense IDs.
gen double z = mod(_n,7)
cbinscatter y x, xq(q) controls(z) nograph linetype(none)
matrix bins=e(bindata)
capture assert bins[1,2]==2147483648 & bins[2,2]==2^40 & bins[3,2]==2^50
if _rc test_fail "ASTRA-22 external labels with controls" "r(`=_rc')"
else test_pass "ASTRA-22 external labels with controls"
print_summary "cbinscatter external bin labels"
global CTOOLS_TEST_COMPLETE "checks"
