/* cineq bootstrap standard errors do not depend on whether cluster ids repeat
   across strata; repeated q() statistics are refused. */
do "tests/stata/lib/validate_setup.do"
clear
set seed 281104
set obs 50
gen s=_n
gen mu=10*runiform()
expand 4
bysort s: gen psu=_n
expand 10
gen double y=exp(mu/5+rnormal(0,.3))
egen uid=group(s psu)
quietly cineq y, stats(mean gini) cluster(psu) strata(s) reps(50) seed(1) noprint
matrix repeated=r(se)
quietly cineq y, stats(mean gini) cluster(uid) strata(s) reps(50) seed(1) noprint
capture assert mreldif(repeated,r(se))<1e-12 & repeated[1,1]>0 & repeated[1,2]>0
if _rc test_fail "cluster ids repeated across strata give the same standard errors" "r(`=_rc')"
else test_pass "cluster ids repeated across strata give the same standard errors"
capture cineq y, stats(q(1/4) q(1/5)) noprint
if _rc==198 test_pass "repeated q() statistics refused"
else test_fail "repeated q() statistics refused" "rc=`=_rc'"
print_summary "cineq cluster ids"
global CTOOLS_TEST_COMPLETE "checks"
