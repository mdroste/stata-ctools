/* cdestring with if and replace (unselected rows become missing), and with
   verbose. */
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/logged_output.do"
clear
set obs 3
gen str3 s=string(_n)
cdestring s if _n==1, replace
capture noisily {
    assert s==1 in 1
    assert missing(s) in 2/3
}
if _rc test_fail "if with replace converts the selected rows only" "r(`=_rc')"
else test_pass "if with replace converts the selected rows only"

* verbose prints its timing breakdown and gives destring's values
clear
set obs 5
gen str10 x = word("1.5 2.3 3.7 4.1 5.9", _n)
destring x, gen(x_ref)
tempfile verbose_log
capture noisily run_logged "`verbose_log'" : cdestring x, gen(x_num) verbose
local rc = _rc
log_lines "`verbose_log'" "cdestring timing breakdown:"
local shown = r(n)
capture noisily {
    assert `rc' == 0 & `shown' == 1
    assert x_num == x_ref
    assert "`: type x_num'" == "`: type x_ref'"
}
if _rc test_fail "verbose: destring's values, timing shown" "rc=`rc' breakdown lines=`shown'"
else test_pass "verbose: destring's values, timing shown"
print_summary "cdestring qualifiers and verbose"
global CTOOLS_TEST_COMPLETE "checks"
