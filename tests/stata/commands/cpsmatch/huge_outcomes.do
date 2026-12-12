/* Radius matching: huge outcomes of unmatched controls do not change the mean
   outcome of a treated observation's matches. */
do "tests/stata/lib/validate_setup.do"
set seed 614
clear
set obs 5
gen byte treated = _n==5
gen double score = cond(_n==1,.1,cond(_n==2,.2,cond(_n==3,.8,cond(_n==4,.9,.85))))
gen double outcome = cond(_n==1,1e100,cond(_n==2,1e50,cond(_n==3,1,cond(_n==4,2,3))))
cpsmatch treated, pscore(score) outcome(outcome) radius caliper(.06)
capture assert _outcome[5]==1.5
if _rc test_fail "ASTRA-24 unrelated huge outcomes do not erase local mean" "r(`=_rc')"
else test_pass "ASTRA-24 unrelated huge outcomes do not erase local mean"
print_summary "cpsmatch huge outcomes"
global CTOOLS_TEST_COMPLETE "checks"
