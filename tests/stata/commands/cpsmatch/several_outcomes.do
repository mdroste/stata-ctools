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
clear
input t double(score y)
0 .1 1e16
0 .2 1
0 .3 -1e16
1 .1 2
1 .2 2
1 .3 2
end
gen double y2=y
capture noisily {
    foreach option in "" ate {
        foreach vars in "y" "y y2" "y2 y" {
            quietly cpsmatch t, pscore(score) outcome(`vars') `option'
            foreach v of local vars {
                assert reldif(r(att_`v'),5/3)<1e-14
            }
            assert reldif(r(att),5/3)<1e-14
        }
    }
}
if _rc test_fail "cpsmatch outcome order under cancellation" "r(`=_rc')"
else test_pass "cpsmatch outcome order under cancellation"

clear
set seed 82716
set obs 1200
gen double x=rnormal()
gen double y=2*x+rnormal()
gen byte t=runiform()<invlogit(.5*x)
gen double ai_fixed_y=10*y
capture noisily {
    foreach vars in "ai_fixed_y y" "y ai_fixed_y" {
        quietly cpsmatch t x, outcome(`vars') ai(1) debug ate
        matrix table = r(table)
        matrix parts = r(ai_parts)
        local j 0
        foreach v of local vars {
            foreach effect in att atu ate {
                local ++j
                assert r(se`effect'_`v') == table[2,`j'] & table[2,`j'] < .
                assert parts[rownumb(parts,"se`effect'_ai_fixed"),colnumb(parts,"`v'")] < .
            }
        }
    }
}
if _rc test_fail "cpsmatch AI diagnostics preserve per-outcome SEs" "r(`=_rc')"
else test_pass "cpsmatch AI diagnostics preserve per-outcome SEs"
print_summary "several_outcomes"
    global CTOOLS_TEST_COMPLETE "checks"
