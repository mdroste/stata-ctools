/* cbsample with a subscripted size (x[1]) and if: as many draws as bsample
   makes, counted over the eligible observations. */
do "tests/stata/lib/validate_setup.do"
set seed 612
clear
set obs 20
gen double x = _n
gen double y = x^2
gen double key = 21-_n
gen str8 payload = string(x)
tempfile original
save `original'
* Subscript sizing is independent of the sampler's intentional RNG difference.
bsample x[1] if x>5
local want = _N
use `original', clear
cbsample x[1] if x>5
if _N == `want' & _N == 6 test_pass "ASTRA-44 eligible-order sizing"
else test_fail "ASTRA-44 sizing" "wrong count"
print_summary "cbsample eligible order sizing"
global CTOOLS_TEST_COMPLETE "checks"
