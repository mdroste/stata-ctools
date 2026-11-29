* assert_same_errors.do: checks that both commands fail with the same return code.
* Loaded by validate_setup.do through comparisons.do.

/*******************************************************************************
 * test_error_match - Compare error codes between Stata native and ctools commands
 *
 * This helper runs both commands (expected to fail) and verifies they return
 * the same error code. Used for "intentional failure" validation tests.
 *
 * Syntax: test_error_match, stata_cmd(string) ctools_cmd(string) testname(string)
 ******************************************************************************/
capture program drop test_error_match
program define test_error_match
    syntax, stata_cmd(string asis) ctools_cmd(string asis) testname(string)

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
    if `stata_rc' == `ctools_rc' {
        test_pass "[error] `testname' (rc=`stata_rc')"
    }
    else {
        test_fail "[error] `testname'" "stata rc=`stata_rc', ctools rc=`ctools_rc'"
    }
end
