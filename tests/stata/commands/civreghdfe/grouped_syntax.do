do tests/stata/lib/validate_setup.do
clear
set seed 1122
set obs 300
generate t = _n
tsset t
generate g = ceil(_n/30)
generate double z = rnormal()
generate double x1 = rnormal()
generate double x2 = rnormal()
generate double d = z + rnormal()
generate double y = 1 + d + x1 + x2 + rnormal()
foreach position in before after {
    if "`position'" == "before" local spec y c.(x1 x2) (d=z)
    else local spec y (d=z) c.(x1 x2)
    assert_same_ivreghdfe `spec', absorb(g) testname("grouped FV `position' IV equation")
    if "`position'" == "before" local spec y L(1/2).x1 (d=z) x2
    else local spec y (d=z) L(1/2).x1 x2
    assert_same_ivreghdfe `spec', absorb(g) testname("lag range `position' IV equation")
}
foreach terms in "c.(x1 x2)" "L(1/2).x1 x2" {
    quietly civreghdfe y `terms'
    matrix grouped_b = e(b)
    matrix grouped_V = e(V)
    if "`terms'" == "c.(x1 x2)" local explicit x1 x2
    else local explicit L.x1 L2.x1 x2
    quietly civreghdfe y `explicit'
    assert mreldif(e(b),grouped_b) == 0 & mreldif(e(V),grouped_V) == 0
    test_pass "OLS grouped syntax: `terms'"
}
assert_same_ivreghdfe y c.(x1 x2) (d=L(1/2).z), absorb(g) testname("nested lag ranges in IV equation")
* (=z) adds an excluded instrument without endogenous regressors.
assert_same_ivreghdfe y (=z) x1, absorb(g) testname("instruments without endogenous regressors")
generate byte group_a = mod(_n, 2)
generate byte group_b = mod(_n, 3)
assert_same_ivreghdfe y i.group_a#i.(group_b) (d=z) x1, absorb(g) testname("FV group after an interaction")
* A group without "=" that no operator owns is an IV equation missing its equals sign.
foreach invalid in "y (d=z) (x1=x2)" "y (d=) x1" "y (d=z=z) x1" "y (d=z" "y d=z" "y (d z) x1" "y x1 (d z)" "y (d) (d=z)" {
    capture civreghdfe `invalid'
    assert _rc == 198
    test_pass "reject malformed IV equation `invalid'"
}
* At most ten absorbed effects, with or without slopes: eleven plain
* intercepts used to overrun fixed per-factor arrays and crash Stata.
forvalues k = 1/11 {
    generate byte fe`k' = mod(_n * `k', 7 + `k')
}
capture civreghdfe y (d=z) x1, absorb(fe1-fe11)
assert _rc == 198
test_pass "eleven absorbed intercepts are refused"
capture civreghdfe y (d=z) x1, absorb(fe1-fe10)
assert _rc == 0 & e(N) == _N
test_pass "ten absorbed intercepts still estimate"
print_summary "civreghdfe grouped syntax"
global CTOOLS_TEST_COMPLETE "checks"
