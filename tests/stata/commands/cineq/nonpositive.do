do tests/stata/lib/validate_setup.do
clear
input double income byte group
0 1
0 1
10 2
20 2
end
quietly cineq income, nonpositive bygroup(group) noprint
assert r(ge2_1)==0 & r(gini_1)==0
assert abs(r(within_ge2)-1/9)<1e-12
assert abs(r(between_ge2)-.5)<1e-12
assert abs(r(ge2)-r(within_ge2)-r(between_ge2))<1e-12

replace income=cond(_n==1,-10,cond(_n==2,-20,cond(_n==3,40,50)))
quietly ineqdec0 income, bygroup(group)
scalar ref_within=r(within_ge2)
scalar ref_between=r(between_ge2)
scalar ref_sub=r(ge2_1)
quietly cineq income, nonpositive bygroup(group) noprint
assert abs(r(within_ge2)-ref_within)<1e-12
assert abs(r(between_ge2)-ref_between)<1e-12
assert abs(r(ge2_1)-ref_sub)<1e-12
preserve
keep if group==1
quietly cineq income, nonpositive noprint
assert abs(r(ge2)-1/18)<1e-12
assert abs(r(gini)+1/6)<1e-12
assert missing(r(ge0),r(ge1),r(a1),r(a2))
restore

* A zero-mean subgroup with variation is not an all-zero subgroup. Its
* standalone relative indices are undefined; the total's decomposition is
* still defined by within-group dispersion, with no division by that mean.
replace income=cond(_n==1,-1,cond(_n==2,1,cond(_n==3,1,3)))
generate double w=1
foreach unit in 1e-160 1 1e160 {
    replace w=`unit'
    quietly cineq income [aw=w], nonpositive bygroup(group) noprint
    assert missing(r(ge2_1),r(gini_1))
    assert abs(r(ge2)-1)<1e-12
    assert abs(r(within_ge2)-.5)<1e-12 & abs(r(between_ge2)-.5)<1e-12
    assert abs(r(gini)-.75)<1e-12
    assert abs(r(within_gini)-.25)<1e-12 & abs(r(between_gini)-.5)<1e-12
    assert abs(r(overlap_gini))<1e-12
}
quietly cineq income, nonpositive bygroup(group) stats(gini ge2) ///
    reps(200) seed(42) noprint
matrix nr=r(nreps)
assert nr[1,colnumb(nr,"within_ge2")]==nr[1,colnumb(nr,"ge2")]
assert nr[1,colnumb(nr,"between_ge2")]==nr[1,colnumb(nr,"ge2")]

replace income=0
quietly cineq income, nonpositive bygroup(group) stats(gini ge2 ge0 a1) ///
    reps(20) seed(42) noprint
assert r(gini)==0 & r(ge2)==0
assert r(within_ge2)==0 & r(between_ge2)==0
assert r(within_gini)==0 & r(between_gini)==0 & r(overlap_gini)==0
assert r(se_gini)==0 & r(se_ge2)==0
assert missing(r(ge0),r(a1))
global CTOOLS_TEST_COMPLETE "asserts"
