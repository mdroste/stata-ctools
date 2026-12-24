* Several outcomes share one match, as in psmatch2.
do tests/stata/lib/validate_setup.do
set seed 20261105

* PSM-01: several outcomes share one match, as in psmatch2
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
* Outcomes named se and t: r(att_se) and r(att_t) are their ATTs
capture noisily {
    ctools_fixture nlswork, clear
    keep if year == 88
    gen byte treat = union
    rename (ln_wage hours) (se t)
    gen u = runiform()
    sort u
    foreach outcomes in "t" "se" "se t" {
        quietly psmatch2 treat age tenure grade, outcome(`outcomes') neighbor(2)
        foreach s in `outcomes' {
            scalar expected_`s' = r(att_`s')
        }
        scalar expected_seatt = r(seatt)
        quietly cpsmatch treat age tenure grade, outcome(`outcomes') neighbor(2)
        foreach s in `outcomes' {
            assert reldif(r(att_`s'), expected_`s') < 1e-9
        }
        assert reldif(r(seatt), expected_seatt) < 1e-9
    }
}
if _rc test_fail "cpsmatch outcomes named se and t" "r(`=_rc')"
else test_pass "cpsmatch outcomes named se and t"
print_summary "several_outcomes"
    global CTOOLS_TEST_COMPLETE "checks"
