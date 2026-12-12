/* cdecode with if and replace (unselected rows become empty), and with
   verbose. */
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/logged_output.do"
clear
set obs 3
gen str3 s=string(_n)
cencode s if _n==1, replace
label define digits 1 "one"
label values s digits
cdecode s if _n==1, replace
capture noisily {
    assert s=="one" in 1
    assert s=="" in 2/3
}
if _rc test_fail "if with replace decodes the selected rows only" "r(`=_rc')"
else test_pass "if with replace decodes the selected rows only"

* verbose prints its timing breakdown and gives decode's strings
clear
set obs 10
gen str10 city = word("NYC LA NYC Chicago LA Boston NYC Chicago LA Boston", _n)
quietly cencode city, gen(city_num)
decode city_num, gen(city_ref)
tempfile verbose_log
capture noisily run_logged "`verbose_log'" : cdecode city_num, gen(city_str) verbose
local rc = _rc
log_lines "`verbose_log'" "cdecode timing breakdown:"
local shown = r(n)
capture noisily {
    assert `rc' == 0 & `shown' == 1
    assert city_str == city_ref & city_str == city
    assert "`: type city_str'" == "`: type city_ref'"
}
if _rc test_fail "verbose: decode's strings, timing shown" "rc=`rc' breakdown lines=`shown'"
else test_pass "verbose: decode's strings, timing shown"
print_summary "cdecode qualifiers and verbose"
global CTOOLS_TEST_COMPLETE "checks"
