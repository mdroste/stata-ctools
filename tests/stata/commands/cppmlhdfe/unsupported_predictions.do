/* predict after cppmlhdfe refuses the statistics it does not compute
   (cooksd, hat, likelihood) without creating a variable. */
do tests/stata/lib/validate_setup.do
do tests/stata/lib/coverage_helpers.do
quietly {
coverage_fixture 1
cppmlhdfe count_y x z, absorb(g) d(saved_d)
foreach option in cooksd hat likelihood {
    capture predict double unsupported, `option'
    assert _rc==198
    capture confirm variable unsupported
    assert _rc==111
    test_pass "PPML predict `option' rejects without output"
}
}
print_summary "cppmlhdfe unsupported predictions"
global CTOOLS_TEST_COMPLETE "checks"
