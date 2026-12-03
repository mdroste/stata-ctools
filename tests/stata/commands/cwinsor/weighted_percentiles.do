do tests/stata/lib/validate_setup.do
set seed 20261201

* gstats normalizes to the number of nonmissing values. Neither collapse's
* absolute-weight nor _pctile's relative tolerance gives the same cutoffs.
foreach wt in aw iw pw fw {
    foreach cuts in "50 50" "25 50" "25 75" "1 99" {
        do tests/stata/lib/weighted_percentile_cases.do
        if "`wt'" == "fw" replace w = round(w*10000000) if w < .
        foreach trim in winsor trim {
            local opts = cond("`trim'"=="trim", "trim", "")
            gstats winsor x [`wt'=w], by(g) cuts(`cuts') suffix(_ref) `opts'
            local low = r(cutlow)
            local high = r(cuthigh)
            local groups = r(J)
            cwinsor x [`wt'=w], by(g) cuts(`cuts') generate(candidate) `opts' threads(1)
            assert candidate==cond(missing(x_ref),.,x_ref)
            assert r(cutlow)==`low' & r(cuthigh)==`high' & r(J)==`groups'
            drop candidate
            cwinsor x [`wt'=w], by(g) cuts(`cuts') generate(candidate) `opts' threads(4)
            assert candidate==cond(missing(x_ref),.,x_ref)
            drop candidate x_ref
        }
    }
}
* In-place storage and qualifiers use the same repaired cutoff calculation.
clear
set obs 4
generate double x = cond(mod(_n,2),0,10)
generate float w = 1 + (mod(_n,2)==0)*2^(-23)
generate double y = x
gstats winsor x [aw=w] in 1/2, cuts(25 50) suffix(_ref)
cwinsor y [aw=w] in 1/2, cuts(25 50) replace
assert y==x_ref in 1/2
assert y==x in 3/4

* A column used as a weight can also be an input. Replacing a generated
* target named for that column must still use its original weights.
generate double weight_copy = w
cwinsor w [aw=weight_copy], gen(expected)
cwinsor w [aw=w], gen(got)
assert expected == got
drop expected got
cwinsor x [aw=weight_copy], gen(expected) cuts(50 50)
cwinsor x [aw=w], gen(w) replace cuts(50 50)
assert w == expected
global CTOOLS_TEST_COMPLETE "asserts"
