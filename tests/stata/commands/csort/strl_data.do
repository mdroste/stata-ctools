do "tests/stata/lib/validate_setup.do"
* csort sorts data with strL variables through sort itself
clear
set obs 3
gen strL text = "long string"
gen id = _n
capture noisily {
    csort id, stream(1) nosortedby
    assert text == "long string" & id == _n
    csort id, nosortedby
    assert text == "long string" & id == _n
}
if _rc test_fail "data with a strL variable, stream(1) and default" "r(`=_rc')"
else test_pass "data with a strL variable, stream(1) and default"
print_summary "csort strL data"
global CTOOLS_TEST_COMPLETE "checks"
