* cinterpolate cubic reference storage and missing counts
do "tests/stata/lib/validate_setup.do"

clear
input double(x y)
0 0
1 1.111111111111
1 3.111111111111
2 .
3 27.2
4 64
5 .a
6 216
7 343
end
label variable y "Observed"
capture noisily {
    local oldtype = c(type)
    foreach typ in float double {
        set type `typ'
        foreach spec in "" "if _n != 3" {
            cipolate y x `spec', generate(expected)
            local n = r(N)
            cinterpolate y x `spec', generate(actual) cubic compat(cipolate)
            assert r(N) == `n'
            assert expected == actual
            assert "`: type actual'"=="`: type expected'" & "`: type actual'"=="`typ'"
            assert "`: variable label actual'"=="`: variable label expected'"
            drop expected actual
        }
    }
    set type `oldtype'
}
if _rc test_fail "cipolate values, type, label and missing count with duplicate and distinct anchors" "r(`=_rc')"
else test_pass "cipolate values, type, label and missing count with duplicate and distinct anchors"

print_summary "cinterpolate cubic reference storage and missing counts"
global CTOOLS_TEST_COMPLETE "checks"
