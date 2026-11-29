/* Regression contracts for the silently wrong (S1) functionality gaps fixed on
   4 Nov 2026. Each
   check compares with the command ctools replaces where it can. No fixtures:
   auto.dta and generated data only. */
do tests/stata/lib/validate_setup.do
set seed 20261104
do tests/stata/lib/logged_output.do
tempfile out1 out2
* -------------------------------------------------------------------------
* HDFE-17: creghdfe verbose(-1) hides the notes, as reghdfe's does
* -------------------------------------------------------------------------
capture noisily {
    sysuse auto, clear
    replace rep78 = 6 in 1
    nov04_log `"`out1'"' : creghdfe price weight, absorb(rep78)
    tempname b0
    matrix `b0' = e(b)
    nov04_grep `"`out1'"' "converged in"
    assert r(n) == 1
    nov04_grep `"`out1'"' "singleton"
    assert r(n) == 1
    nov04_log `"`out2'"' : creghdfe price weight, absorb(rep78) verbose(-1)
    assert mreldif(e(b), `b0') == 0
    foreach text in "converged in" "singleton" {
        nov04_grep `"`out2'"' "`text'"
        assert r(n) == 0
    }
    nov04_log `"`out2'"' : reghdfe price weight, absorb(rep78) verbose(-1)
    foreach text in "converged in" "singleton" {
        nov04_grep `"`out2'"' "`text'"
        assert r(n) == 0
    }
}
if _rc test_fail "HDFE-17 creghdfe verbose(-1) is quiet" "r(`=_rc')"
else test_pass "HDFE-17 creghdfe verbose(-1) is quiet"
print_summary "verbose"
if $TESTS_FAILED > 0 exit 9
    global CTOOLS_TEST_COMPLETE "checks"
