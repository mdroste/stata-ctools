do "tests/stata/lib/validate_setup.do"
* genxq() gives binscatter's bin variable
sysuse auto, clear
quietly binscatter price mpg, genxq(q_ref)
capture noisily {
    quietly cbinscatter price mpg, genxq(q) nograph
    assert q == q_ref
}
if _rc test_fail "genxq() matches binscatter" "r(`=_rc')"
else test_pass "genxq() matches binscatter"
print_summary "cbinscatter genxq"
global CTOOLS_TEST_COMPLETE "checks"
