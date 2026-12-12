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
            capture noisily {
                assert candidate==cond(missing(x_ref),.,x_ref)
                assert r(cutlow)==`low' & r(cuthigh)==`high' & r(J)==`groups'
            }
            if _rc test_fail "gstats weighted cutoffs `wt' cuts(`cuts') `trim' threads(1)" "r(`=_rc')"
            else test_pass "gstats weighted cutoffs `wt' cuts(`cuts') `trim' threads(1)"
            drop candidate
            cwinsor x [`wt'=w], by(g) cuts(`cuts') generate(candidate) `opts' threads(4)
            capture assert candidate==cond(missing(x_ref),.,x_ref)
            if _rc test_fail "gstats weighted cutoffs `wt' cuts(`cuts') `trim' threads(4)" "r(`=_rc')"
            else test_pass "gstats weighted cutoffs `wt' cuts(`cuts') `trim' threads(4)"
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
capture noisily {
    assert y==x_ref in 1/2
    assert y==x in 3/4
}
if _rc test_fail "in-place replace with in uses the same cutoffs" "r(`=_rc')"
else test_pass "in-place replace with in uses the same cutoffs"

* A column used as a weight can also be an input. Replacing a generated
* target named for that column must still use its original weights.
generate double weight_copy = w
cwinsor w [aw=weight_copy], gen(expected)
cwinsor w [aw=w], gen(got)
capture assert expected == got
if _rc test_fail "weight column winsorized with its own weights" "r(`=_rc')"
else test_pass "weight column winsorized with its own weights"
drop expected got
cwinsor x [aw=weight_copy], gen(expected) cuts(50 50)
cwinsor x [aw=w], gen(w) replace cuts(50 50)
capture assert w == expected
if _rc test_fail "target named for the weight column uses its original weights" "r(`=_rc')"
else test_pass "target named for the weight column uses its original weights"

* Weighted medians do not depend on the scale of the weights.
clear
set obs 20
gen double x = _n
foreach scale in 1 1e306 1e307 1e-300 {
    gen double w = `scale'
    cwinsor x [aw=w], gen(result) cuts(50 50)
    capture assert result == 10.5
    if !_rc test_pass "ASTRA-35 weighted median scale `scale'"
    else test_fail "ASTRA-35 weighted median scale `scale'" "expected 10.5"
    drop w result
}
print_summary "cwinsor weighted percentiles"
global CTOOLS_TEST_COMPLETE "checks"
