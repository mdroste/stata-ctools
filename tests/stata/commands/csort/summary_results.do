do tests/stata/lib/validate_setup.do
sysuse auto, clear
capture noisily {
    quietly summarize price if foreign
    scalar price_mean = r(mean)
    csort price, compat(sort)
    assert r(N) == 22 & r(mean) == price_mean
    capture csort nonexistent, compat(sort)
    assert _rc == 111
    assert r(N) == 22 & r(mean) == price_mean
    csort mpg in 2/10, compat(sort)
    assert r(N) == 22 & r(mean) == price_mean
    csort weight
    assert r(N) == _N
}
if _rc test_fail "restricted summary across sorting, invalid keys and delegation" "r(`=_rc')"
else test_pass "restricted summary across sorting, invalid keys and delegation"
print_summary "restricted summary"
global CTOOLS_TEST_COMPLETE "checks"
