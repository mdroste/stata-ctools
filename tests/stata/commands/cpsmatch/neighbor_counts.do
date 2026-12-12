* _nn counts the donors actually matched, for every matching method.
do tests/stata/lib/validate_setup.do
capture noisily {
    clear
    input byte treat double(ps y)
    0 .5 1
    0 .5 3
    1 .5 7
    end
    cpsmatch treat, pscore(ps) outcome(y) ties
    assert _nn == 2 if treat
    assert _nn == 0 if !treat
    cpsmatch treat, pscore(ps) outcome(y) neighbor(5)
    assert _nn == 2 if treat
    cpsmatch treat, pscore(ps) outcome(y) radius caliper(.1)
    assert _nn == 2 if treat
    cpsmatch treat, pscore(ps) outcome(y) kernel bwidth(.1)
    assert _nn == 2 if treat
}
if _rc test_fail "S11 actual matching neighbor counts" "r(`=_rc')"
else test_pass "S11 actual matching neighbor counts"
print_summary "neighbor_counts"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
