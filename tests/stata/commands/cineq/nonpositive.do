do tests/stata/lib/validate_setup.do
clear
input double income byte group
0 1
0 1
10 2
20 2
end
quietly cineq income, nonpositive bygroup(group) noprint
capture noisily {
    assert r(ge2_1)==0 & r(gini_1)==0
    assert abs(r(within_ge2)-1/9)<1e-12
    assert abs(r(between_ge2)-.5)<1e-12
    assert abs(r(ge2)-r(within_ge2)-r(between_ge2))<1e-12
}
if _rc test_fail "zero-income group decomposition" "r(`=_rc')"
else test_pass "zero-income group decomposition"

replace income=cond(_n==1,-10,cond(_n==2,-20,cond(_n==3,40,50)))
quietly ineqdec0 income, bygroup(group)
scalar ref_within=r(within_ge2)
scalar ref_between=r(between_ge2)
scalar ref_sub=r(ge2_1)
quietly cineq income, nonpositive bygroup(group) noprint
capture noisily {
    assert abs(r(within_ge2)-ref_within)<1e-12
    assert abs(r(between_ge2)-ref_between)<1e-12
    assert abs(r(ge2_1)-ref_sub)<1e-12
}
if _rc test_fail "negative incomes match ineqdec0" "r(`=_rc')"
else test_pass "negative incomes match ineqdec0"
preserve
keep if group==1
quietly cineq income, nonpositive noprint
capture noisily {
    assert abs(r(ge2)-1/18)<1e-12
    assert abs(r(gini)+1/6)<1e-12
    assert missing(r(ge0),r(ge1),r(a1),r(a2))
}
if _rc test_fail "negative-mean group indices" "r(`=_rc')"
else test_pass "negative-mean group indices"
restore

* A zero-mean subgroup with variation is not an all-zero subgroup. Its
* standalone relative indices are undefined; the total's decomposition is
* still defined by within-group dispersion, with no division by that mean.
replace income=cond(_n==1,-1,cond(_n==2,1,cond(_n==3,1,3)))
generate double w=1
foreach unit in 1e-160 1 1e160 {
    replace w=`unit'
    quietly cineq income [aw=w], nonpositive bygroup(group) noprint
    capture noisily {
        assert missing(r(ge2_1),r(gini_1))
        assert abs(r(ge2)-1)<1e-12
        assert abs(r(within_ge2)-.5)<1e-12 & abs(r(between_ge2)-.5)<1e-12
        assert abs(r(gini)-.75)<1e-12
        assert abs(r(within_gini)-.25)<1e-12 & abs(r(between_gini)-.5)<1e-12
        assert abs(r(overlap_gini))<1e-12
    }
    if _rc test_fail "zero-mean group with variation, weight unit `unit'" "r(`=_rc')"
    else test_pass "zero-mean group with variation, weight unit `unit'"
}
quietly cineq income, nonpositive bygroup(group) stats(gini ge2) ///
    reps(200) seed(42) noprint
matrix nr=r(nreps)
capture noisily {
    assert nr[1,colnumb(nr,"within_ge2")]==nr[1,colnumb(nr,"ge2")]
    assert nr[1,colnumb(nr,"between_ge2")]==nr[1,colnumb(nr,"ge2")]
}
if _rc test_fail "decomposition counts the total's draws" "r(`=_rc')"
else test_pass "decomposition counts the total's draws"

replace income=0
quietly cineq income, nonpositive bygroup(group) stats(gini ge2 ge0 a1) ///
    reps(20) seed(42) noprint
capture noisily {
    assert r(gini)==0 & r(ge2)==0
    assert r(within_ge2)==0 & r(between_ge2)==0
    assert r(within_gini)==0 & r(between_gini)==0 & r(overlap_gini)==0
    assert r(se_gini)==0 & r(se_ge2)==0
    assert missing(r(ge0),r(a1))
}
if _rc test_fail "all-zero incomes" "r(`=_rc')"
else test_pass "all-zero incomes"

* Sen's index for a negative mean: ineqdec0 returns mean*(1-Gini), the
* Gini signed (here also for each subgroup with welfare)
clear
set obs 6
gen double y = cond(_n<=4, -10*_n, 5)
gen byte g = _n > 3
quietly ineqdec0 y
local ref = r(wgini)
quietly cineq y, compat(ineqdec0)
local c1 = r(wgini)
quietly cineq y, nonpositive stats(wgini) reps(5) seed(1) noprint
local c2 = r(wgini)
local se = r(se_wgini)
quietly ineqdec0 y, bygroup(g) welfare
local r0 = r(wgini_0)
local r1 = r(wgini_1)
quietly cineq y, compat(ineqdec0) bygroup(g) welfare
if !missing(`ref', `r0', `r1', `se') & reldif(`c1', `ref') < 1e-12 & ///
    reldif(`c2', `ref') < 1e-12 & reldif(r(wgini_0), `r0') < 1e-12 & ///
    reldif(r(wgini_1), `r1') < 1e-12 ///
    test_pass "wgini with a negative mean as ineqdec0"
else test_fail "wgini with a negative mean as ineqdec0" "cineq `c1' `c2' ref `ref'"

* an all-zero variable or subgroup: Sen's index is 0, as ineqdec0's
clear
set obs 6
gen double z = 0
gen double y = cond(_n<=3, 0, _n)
gen byte g = _n > 3
capture noisily {
    quietly ineqdec0 z
    assert r(wgini) == 0
    quietly cineq z, compat(ineqdec0)
    assert r(gini) == 0 & r(wgini) == 0
    quietly ineqdec0 y, bygroup(g) welfare
    assert r(wgini_0) == 0
    quietly cineq y, compat(ineqdec0) bygroup(g) welfare
    assert r(wgini_0) == 0
    quietly cineq z, nonpositive stats(gini wgini) reps(5) seed(1) noprint
    assert r(se_gini) == 0 & r(se_wgini) == 0
}
if _rc test_fail "wgini of an all-zero variable and subgroup" "r(`=_rc')"
else test_pass "wgini of an all-zero variable and subgroup"
print_summary "cineq nonpositive"
global CTOOLS_TEST_COMPLETE "checks"
