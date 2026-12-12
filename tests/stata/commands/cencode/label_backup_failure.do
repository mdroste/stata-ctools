do "tests/stata/lib/validate_setup.do"
* A failure while cencode backs up value labels stops it before it changes
* anything
clear
set obs 2
gen str3 s="old"
cencode s, gen(n)
drop n
mata: __cencode_vl_names = 1
capture noisily {
    * The injected numeric external clashes with cencode's string external:
    * Mata's r(3254), passed on as it is
    capture cencode s, gen(n)
    assert _rc==3254
    confirm new variable n
    assert s=="old"
    assert "`: label n 1'"=="old"
}
if _rc test_fail "ASTRA-39 label-backup failure aborts before mutation" "r(`=_rc')"
else test_pass "ASTRA-39 label-backup failure aborts before mutation"
capture mata: mata drop __cencode_vl_names
print_summary "cencode label backup failure"
global CTOOLS_TEST_COMPLETE "checks"
