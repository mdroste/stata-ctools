/* Regression contracts for the S2 functionality gaps closed on 4 Nov 2026.
   Each check compares with the
   command ctools replaces. */
do tests/stata/lib/validate_setup.do
set seed 20261105
capture mata: mata drop colsum_and_rows()

* -------------------------------------------------------------------------
* PSM-01: several outcomes share one match, as in psmatch2
* -------------------------------------------------------------------------
capture noisily {
    ctools_fixture nlswork, clear
    keep if year == 88
    gen byte treat = union
    replace hours = . in 5
    gen u = runiform()
    sort u
    quietly psmatch2 treat age tenure grade, outcome(ln_wage hours) neighbor(2)
    foreach s in att_ln_wage seatt_ln_wage att_hours seatt_hours att seatt {
        local r_`s' = r(`s')
    }
    local r_depvar "`r(depvar)'"
    local r_exog "`r(exog)'"
    quietly cpsmatch treat age tenure grade, outcome(ln_wage hours) neighbor(2)
    foreach s in att_ln_wage seatt_ln_wage att_hours seatt_hours att seatt {
        assert reldif(r(`s'), `r_`s'') < 1e-9
    }
    assert "`r(depvar)'" == "`r_depvar'" & "`r(exog)'" == "`r_exog'"
}
if _rc test_fail "PSM-01 cpsmatch several outcomes" "r(`=_rc')"
else test_pass "PSM-01 cpsmatch several outcomes"
print_summary "several_outcomes"
if $TESTS_FAILED > 0 exit 9
    global CTOOLS_TEST_COMPLETE "checks"
