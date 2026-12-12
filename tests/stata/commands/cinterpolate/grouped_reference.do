* cinterpolate grouped cubic reference selection
do tests/stata/lib/validate_setup.do

capture noisily {
    clear
    set obs 80
    gen long id = _n
    gen byte g = mod(id,2)
    gen x = ceil(id/2)
    gen double y = x^3 if x!=4
    sort id
    foreach qual in "if _n <= 20" "in 1/15" {
        cipolate y x `qual', by(g) generate(expected)
        local nmiss = r(N)
        cinterpolate y x `qual', by(g) gen(actual) cubic compat(cipolate)
        assert r(N) == `nmiss'
        assert id == _n & "`: sortedby'" == "id"
        assert expected == actual
        assert "`: type expected'" == "`: type actual'"
        assert !missing(actual) if x == 4
        drop expected actual
    }
}
if _rc test_fail "interleaved groups preserve positional qualifiers, order, and sort marker" "r(`=_rc')"
else test_pass "interleaved groups preserve positional qualifiers, order, and sort marker"

capture noisily {
    sort g id
    capture by g: cinterpolate y x, by(g) gen(bad) cubic compat(cipolate)
    assert _rc == 190
    capture confirm variable bad
    assert _rc == 111
    assert "`: sortedby'" == "g id"
}
if _rc test_fail "conflicting prefix and option fail without creating a result" "r(`=_rc')"
else test_pass "conflicting prefix and option fail without creating a result"

print_summary "cinterpolate grouped cubic reference selection"
global CTOOLS_TEST_COMPLETE "checks"
