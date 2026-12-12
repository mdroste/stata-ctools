* assert_same_errors.do: checks that both commands fail with the same return code.
* Loaded by validate_setup.do through comparisons.do.

/*******************************************************************************
 * test_error_match - Compare error codes between Stata native and ctools commands
 *
 * Runs both commands, which are expected to fail, and checks that they return
 * the same error code. When both succeed nothing has been compared, so that is
 * a failure unless allowsuccess says the input is meant to be accepted (then
 * compare the results with a value check as well).
 *
 * Syntax: test_error_match, stata_cmd() ctools_cmd() testname() [allowsuccess]
 ******************************************************************************/
capture program drop test_error_match
program define test_error_match
    syntax, stata_cmd(string asis) ctools_cmd(string asis) testname(string) [allowsuccess]

    * Each command must see the same input, including successful edge cases.
    preserve
    capture `stata_cmd'
    local stata_rc = _rc
    restore

    preserve
    capture `ctools_cmd'
    local ctools_rc = _rc
    restore

    * Compare error codes
    if `stata_rc' == 0 & `ctools_rc' == 0 & "`allowsuccess'" == "" {
        test_fail "[error] `testname'" "both commands succeeded, so no error was compared"
    }
    else if `stata_rc' == `ctools_rc' {
        test_pass "[error] `testname' (rc=`stata_rc')"
    }
    else {
        test_fail "[error] `testname'" "stata rc=`stata_rc', ctools rc=`ctools_rc'"
    }
end
