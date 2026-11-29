/* Regression contracts for the silently wrong (S1) functionality gaps fixed on
   4 Nov 2026. Each
   check compares with the command ctools replaces where it can. No fixtures:
   auto.dta and generated data only. */
do tests/stata/lib/validate_setup.do
set seed 20261104
do tests/stata/lib/logged_output.do
tempfile out1 out2
* -------------------------------------------------------------------------
* PPML-01, PPML-02: cppmlhdfe's iteration log, nolog and verbose(-1)
* -------------------------------------------------------------------------
capture noisily {
    sysuse auto, clear
    run_logged `"`out1'"' : cppmlhdfe price weight, absorb(rep78)
    tempname b0
    matrix `b0' = e(b)
    local ic = e(ic)
    log_lines `"`out1'"' "Iteration "
    assert r(n) == `ic'
    log_lines `"`out1'"' "Converged in"
    assert r(n) == 1
    * the logged deviance is in the units of price, as ppmlhdfe logs it
    run_logged `"`out2'"' : ppmlhdfe price weight, absorb(rep78)
    log_lines `"`out2'"' "Iteration 1:"
    local ref = substr(`"`r(lines)'"', strpos(`"`r(lines)'"', "deviance = ") + 11, 10)
    log_lines `"`out1'"' "Iteration 1:"
    local ct = substr(`"`r(lines)'"', strpos(`"`r(lines)'"', "deviance = ") + 11, 10)
    assert `"`ref'"' == `"`ct'"'
    run_logged `"`out1'"' : cppmlhdfe price weight, absorb(rep78) nolog
    assert mreldif(e(b), `b0') == 0
    log_lines `"`out1'"' "Iteration "
    assert r(n) == 0
    log_lines `"`out1'"' "Converged in"
    assert r(n) == 1
    run_logged `"`out1'"' : cppmlhdfe price weight, absorb(rep78) verbose(-1)
    assert mreldif(e(b), `b0') == 0
    foreach text in "Iteration" "iter " "Converged" "converged" "dropped" {
        log_lines `"`out1'"' "`text'"
        assert r(n) == 0
    }
}
if _rc test_fail "PPML-01/02 cppmlhdfe log, nolog and verbose(-1)" "r(`=_rc')"
else test_pass "PPML-01/02 cppmlhdfe log, nolog and verbose(-1)"
print_summary "logging"
if $TESTS_FAILED > 0 exit 9
    global CTOOLS_TEST_COMPLETE "checks"
