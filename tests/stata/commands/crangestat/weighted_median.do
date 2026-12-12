/* crangestat (median) with aweights over an unbounded window. */
do "tests/stata/lib/validate_setup.do"
clear
set obs 30
gen double x=_n
gen double y=x
gen double w=.1
crangestat (median) med=x [aw=w], interval(y . .)
capture assert med==15.5
if _rc test_fail "aweighted median over all observations" "r(`=_rc')"
else test_pass "aweighted median over all observations"
print_summary "crangestat weighted median"
global CTOOLS_TEST_COMPLETE "checks"
