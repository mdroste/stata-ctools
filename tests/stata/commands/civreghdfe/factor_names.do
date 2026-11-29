/* Regression contracts for the S2 functionality gaps closed on 4 Nov 2026.
   Each check compares with the
   command ctools replaces. */
do tests/stata/lib/validate_setup.do
set seed 20261105
* -------------------------------------------------------------------------
* civreghdfe: omitted factor interactions keep their base parts
* (3o.race#0b.union), which matrix colnames accepts
* -------------------------------------------------------------------------
capture noisily {
    ctools_fixture nlswork, clear
    quietly ivreghdfe ln_wage (tenure = age) i.race#i.union, absorb(idcode)
    local ref : colnames e(b)
    tempname rb
    matrix `rb' = e(b)
    quietly civreghdfe ln_wage (tenure = age) i.race#i.union, absorb(idcode)
    assert mreldif(e(b), `rb') < 1e-7
    assert "`: colnames e(b)'" != ""
}
if _rc test_fail "civreghdfe omitted interaction names" "r(`=_rc')"
else test_pass "civreghdfe omitted interaction names"
print_summary "factor_names"
if $TESTS_FAILED > 0 exit 9
    global CTOOLS_TEST_COMPLETE "checks"
