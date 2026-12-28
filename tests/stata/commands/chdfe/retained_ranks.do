* Repeatedly removed singletons leave holes in the retained levels.
do tests/stata/lib/validate_setup.do
capture noisily {
    clear
    input int(g h c)
    4 20 100
    1 10 200
    2 30 300
    3 30 400
    3 40 500
    1 20 100
    4 10 600
    end
    gen double y = _n^2
    gen long original = _n
    quietly chdfe y, absorb(g h) clustervars(c) clear keepids keepvars(original)
    assert _N == 4
    assert __ID1__ == cond(inlist(original, 2, 6), 1, 2)
    assert __ID2__ == cond(inlist(original, 2, 7), 1, 2)
    assert __CL1__ == cond(original == 7, 3, cond(original == 2, 2, 1))
}
if _rc test_fail "keepids ranks close gaps after singleton removal" "r(`=_rc')"
else test_pass "keepids ranks close gaps after singleton removal"
print_summary "chdfe retained ranks"
global CTOOLS_TEST_COMPLETE "checks"
