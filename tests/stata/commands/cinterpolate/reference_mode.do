* Explicit cipolate semantics retain duplicate anchors and its rounding.
do tests/stata/lib/validate_setup.do
clear
input double(x y)
0 0
1 1
1 3
2 .
3 27
4 64
end
capture noisily {
    cipolate y x, gen(ref)
    cinterpolate y x, gen(actual) cubic compat(cipolate)
    assert actual == ref
    assert missing(actual[4])
    cinterpolate y x, gen(distinct) cubic
    assert !missing(distinct[4])
    drop ref actual distinct
    expand 2
    gen byte g = _n>6
    sort g x
    by g: cipolate y x, gen(ref)
    by g: cinterpolate y x, gen(actual) cubic compat(cipolate)
    assert actual == ref
    drop ref actual
    by g: cipolate y x if x<4, gen(ref)
    cinterpolate y x if x<4, by(g) gen(actual) cubic compat(cipolate)
    assert actual == ref
    capture cinterpolate y x, gen(bad) compat(cipolate)
    assert _rc == 198
}
if _rc test_fail "cipolate exact mode with ties, groups and qualifiers; distinct default retained" "r(`=_rc')"
else test_pass "cipolate exact mode with ties, groups and qualifiers; distinct default retained"
print_summary "cinterpolate reference mode"
global CTOOLS_TEST_COMPLETE "checks"
