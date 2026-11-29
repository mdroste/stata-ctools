/* Regression contracts for the silently wrong (S1) functionality gaps fixed on
   4 Nov 2026. Each
   check compares with the command ctools replaces where it can. No fixtures:
   auto.dta and generated data only. */
do tests/stata/lib/validate_setup.do
set seed 20261104
do tests/stata/lib/logged_output.do
tempfile out1 out2
* -------------------------------------------------------------------------
* QREG-09: cqreg's log and nolog
* -------------------------------------------------------------------------
capture noisily {
    sysuse auto, clear
    nov04_log `"`out1'"' : cqreg price weight
    local adev = e(sum_adev)
    nov04_grep `"`out1'"' "Sum of abs. weighted deviations"
    assert r(n) == 1
    nov04_log `"`out1'"' : cqreg price weight, nolog
    assert e(sum_adev) == `adev'
    nov04_grep `"`out1'"' "Sum of abs. weighted deviations"
    assert r(n) == 0
    if c(stata_version) >= 16 {
        set iterlog off
        nov04_log `"`out1'"' : cqreg price weight
        set iterlog on
        nov04_grep `"`out1'"' "Sum of abs. weighted deviations"
        assert r(n) == 0
        nov04_log `"`out1'"' : cqreg price weight, log
        nov04_grep `"`out1'"' "Sum of abs. weighted deviations"
        assert r(n) == 1
    }
}
local rc = _rc
capture set iterlog on
if `rc' test_fail "QREG-09 cqreg log and nolog" "r(`rc')"
else test_pass "QREG-09 cqreg log and nolog"
print_summary "logging"
if $TESTS_FAILED > 0 exit 9
    global CTOOLS_TEST_COMPLETE "checks"
