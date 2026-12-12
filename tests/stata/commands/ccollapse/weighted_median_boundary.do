/* ccollapse (p50) with aweights at a mixed decimal boundary: the documented
   tolerance gives a deterministic median. */
do "tests/stata/lib/validate_setup.do"
* AGG-06: deterministic tolerance is explicit at mixed decimal boundaries.
clear
input double(x w)
1 .1
2 .3
3 .1
4 .3
end
quietly ccollapse (p50) x [aw=w]
capture assert x==2.5
if _rc test_fail "AGG-06 weighted median at a decimal boundary" "x=`=x[1]'"
else test_pass "AGG-06 weighted median at a decimal boundary"
print_summary "ccollapse weighted median boundary"
global CTOOLS_TEST_COMPLETE "checks"
