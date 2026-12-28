do "tests/stata/lib/validate_setup.do"

* Groups span the evaluator's 256-row tiles. An invalid subscript inside a
* run must return a missing result without carrying the preceding value.
clear
set obs 120000
gen long id = _n
gen int g = ceil(id / 257)
gen byte z = mod(id, 5) != 0
gen double x = cond(mod(id, 11), id, .a)
gen str12 s = "row " + string(id)
sort g id
capture noisily {
    by g: gen double want = sum(x) - x if z
    by g: cgenerate double got = sum(x) - x if z
    assert want == got
    by g: gen str12 expected = s[cond(z, 1, 0)]
    by g: cgenerate str12 actual = s[cond(z, 1, 0)]
    assert actual == expected
    gen double before = x
    by g: replace before = sum(before) if z
    by g: creplace x = sum(x) if z
    assert before == x
}
if _rc test_fail "grouped sums and string subscripts" "r(`=_rc')"
else test_pass "grouped sums and string subscripts"
print_summary "grouped expressions"
global CTOOLS_TEST_COMPLETE "checks"
