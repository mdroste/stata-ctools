/* cencode on empty strings (decode gives them back), with if and replace
   (unselected rows become missing), and with verbose. */
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/logged_output.do"
clear
set obs 3
gen str3 s=""
cencode s, gen(empty)
decode empty, gen(text)
capture assert text==""
if _rc test_fail "empty strings encode and decode back to empty" "r(`=_rc')"
else test_pass "empty strings encode and decode back to empty"
replace s=string(_n)
cencode s if _n==1, replace
capture noisily {
    assert s==1 in 1
    assert missing(s) in 2/3
}
if _rc test_fail "if with replace encodes the selected rows only" "r(`=_rc')"
else test_pass "if with replace encodes the selected rows only"

* verbose prints its timing breakdown and gives encode's codes and labels
clear
set obs 10
gen str10 city = word("NYC LA NYC Chicago LA Boston NYC Chicago LA Boston", _n)
encode city, gen(city_ref)
tempfile verbose_log
capture noisily run_logged "`verbose_log'" : cencode city, gen(city_num) verbose
local rc = _rc
log_lines "`verbose_log'" "cencode timing breakdown:"
local shown = r(n)
capture noisily {
    assert `rc' == 0 & `shown' == 1
    assert city_num == city_ref
    assert "`: type city_num'" == "`: type city_ref'"
    forvalues code = 1/4 {
        assert "`: label (city_num) `code''" == "`: label (city_ref) `code''"
    }
}
if _rc test_fail "verbose: encode's codes and labels, timing shown" "rc=`rc' breakdown lines=`shown'"
else test_pass "verbose: encode's codes and labels, timing shown"
print_summary "cencode qualifiers and verbose"
global CTOOLS_TEST_COMPLETE "checks"
