* The error-code and display helpers reject what they used to let through:
* test_error_match when both commands succeed, coverage_display on an empty
* log, and failure names that contain double quotes.
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/coverage_helpers.do"

* Run one helper call that must record a failure (or a pass), and report
* whether it did; the helper's own record is taken back out of the counts.
capture program drop _eh_expect
program define _eh_expect
    syntax, name(string) expect(string) cmd(string asis)
    local p0 = $TESTS_PASSED
    local f0 = $TESTS_FAILED
    capture noisily `cmd'
    local rc = _rc
    local dp = $TESTS_PASSED - `p0'
    local df = $TESTS_FAILED - `f0'
    global TESTS_PASSED = `p0'
    global TESTS_FAILED = `f0'
    global TESTS_TOTAL = $TESTS_PASSED + $TESTS_FAILED + $TESTS_SKIPPED
    global FAILURE_COUNT = $TESTS_FAILED
    if "`expect'" == "fail" local ok = `rc' == 0 & `df' == 1 & `dp' == 0
    else local ok = `rc' == 0 & `dp' == 1 & `df' == 0
    if `ok' test_pass "`name'"
    else test_fail "`name'" "rc=`rc', passes `dp', failures `df'"
end

sysuse auto, clear
_eh_expect, name("test_error_match fails when both commands succeed") expect(fail) ///
    cmd(test_error_match, stata_cmd(summarize price) ctools_cmd(summarize price) testname(success))
_eh_expect, name("test_error_match accepts success with allowsuccess") expect(pass) ///
    cmd(test_error_match, stata_cmd(summarize price) ctools_cmd(summarize price) testname(success) allowsuccess)
_eh_expect, name("test_error_match fails on different error codes") expect(fail) ///
    cmd(test_error_match, stata_cmd(summarize nosuchvar) ctools_cmd(error 198) testname(codes))
_eh_expect, name("test_error_match fails when only one command fails") expect(fail) ///
    cmd(test_error_match, stata_cmd(summarize price) ctools_cmd(error 198) testname(one))
_eh_expect, name("test_error_match passes on the same error code") expect(pass) ///
    cmd(test_error_match, stata_cmd(summarize nosuchvar) ctools_cmd(error 111) testname(same))

* coverage_display reads the two commands' output from logs; inside quietly
* nothing is logged, and the helper must refuse rather than pass on absent().
capture program drop _eh_quiet_display
program define _eh_quiet_display
    quietly coverage_display, reference(display "abc") candidate(display "abc") ///
        name(quiet) absent(nosuchtext)
end
_eh_expect, name("coverage_display refuses an empty capture") expect(fail) cmd(_eh_quiet_display)
_eh_expect, name("coverage_display passes matching output") expect(pass) ///
    cmd(noisily coverage_display, reference(display "abc") candidate(display "abc") name(shown) has(abc))

* A failure whose name and reason contain double quotes is recorded, not a
* syntax error.
_eh_expect, name("a failure name with double quotes is recorded") expect(fail) ///
    cmd(test_fail `"excel sheet("a", modify)"' `"reason with "quotes""')

print_summary "error_and_display_helpers"
global CTOOLS_TEST_COMPLETE "checks"
