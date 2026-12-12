do tests/stata/lib/validate_setup.do
do tests/stata/lib/cineq_helpers.do
* Domain checks must follow the draw, including draw-specific subgroup support.
clear
set obs 2
gen double income=cond(_n==1,0,2)
gen byte unit=_n
gen byte stratum=1
gen byte weight=2
foreach mode in ordinary cluster strata frequency {
    _cineq_design `mode' weight
    quietly cineq income `wt', nonpositive stats(a1 a2 gini) reps(200) seed(42) `opts' threads(1) noprint
    capture noisily {
        assert r(se_a1)>0 & r(se_a1)<.
        assert reldif(r(se_a1),r(se_a2))<1e-12
        matrix nr=r(nreps)
        * An all-zero draw has Gini zero under the ineqdec0 convention; its
        * Atkinson indices still need a nonzero mean and are not counted.
        assert nr[1,1]==nr[1,2] & nr[1,1]>0 & nr[1,1]<200 & nr[1,3]==200
    }
    if _rc test_fail "domain follows the draw `mode'" "r(`=_rc')"
    else test_pass "domain follows the draw `mode'"
    matrix first=r(se)
    quietly cineq income `wt', nonpositive stats(a1 a2 gini) reps(200) seed(42) `opts' threads(4) noprint
    capture assert mreldif(first,r(se))==0
    if _rc test_fail "threads(4) gives the same SE `mode'" "r(`=_rc')"
    else test_pass "threads(4) gives the same SE `mode'"
}
replace income=-1 in 1
replace income=3 in 2
quietly cineq income, nonpositive stats(ge0 a1 a2 vlog) reps(200) seed(42) noprint
matrix nr=r(nreps)
capture noisily {
    forvalues j=1/4 {
        assert nr[1,`j']>0 & nr[1,`j']<200
    }
    * Undefined original estimates keep their SE missing, but usable draws are counted.
    assert missing(r(se_a1),r(se_a2))
}
if _rc test_fail "negative incomes: usable draws counted, undefined SE missing" "r(`=_rc')"
else test_pass "negative incomes: usable draws counted, undefined SE missing"
* A missing category has no mass; it does not invalidate the draw.
replace income=2*_n-1
gen byte group=_n
foreach mode in ordinary cluster strata frequency {
    _cineq_design `mode' weight
    quietly cineq income `wt', bygroup(group) stats(gini ge0 ge1 gem1 a1 a2) reps(200) seed(42) `opts' noprint
    matrix nr=r(nreps)
    capture noisily {
        forvalues j=1/`=colsof(nr)' {
            assert nr[1,`j']==200
        }
        foreach stat in gini ge0 ge1 gem1 a1 a2 {
            assert reldif(r(se_`stat'),r(se_between_`stat'))<1e-10
            assert abs(r(se_within_`stat'))<1e-12
        }
    }
    if _rc test_fail "missing category keeps the draw `mode'" "r(`=_rc')"
    else test_pass "missing category keeps the draw `mode'"
}
* fweights: the replicates count rows as the point estimate does, so the
* percentile interval of N is [5, 5] and that of the variance covers it
clear
set obs 5
generate x = _n
generate f = 1000
quietly cineq x [fw=f], stats(var sd N) reps(199) seed(1) percentile noprint
matrix lb = r(lb)
matrix ub = r(ub)
capture noisily {
    assert lb[1, 3] == 5 & ub[1, 3] == 5
    assert lb[1, 1] <= 2.5 & ub[1, 1] >= 2.5
}
if _rc test_fail "fweight replicates count rows" "r(`=_rc')"
else test_pass "fweight replicates count rows"

* by(), cluster() and strata() together take at most 64 variables
sysuse auto, clear
generate c = mod(_n, 5)
forvalues k = 1/65 {
    generate byte s`k' = mod(_n, 2)
}
capture cineq price, reps(5) seed(1) cluster(c) strata(s1-s65) noprint
if _rc==103 test_pass "65 design variables refused"
else test_fail "65 design variables refused" "rc=`=_rc'"
capture cineq price, reps(5) seed(1) cluster(c) strata(s1-s63) noprint
if _rc test_fail "64 design variables accepted" "r(`=_rc')"
else test_pass "64 design variables accepted"

print_summary "cineq bootstrap support"
global CTOOLS_TEST_COMPLETE "checks"
