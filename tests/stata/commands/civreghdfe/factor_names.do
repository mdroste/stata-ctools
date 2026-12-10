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
    tempname rb shift
    matrix `rb' = e(b)
    quietly civreghdfe ln_wage (tenure = age) i.race#i.union, absorb(idcode)
    * Within person, the two union cells of a race sum to an absorbed
    * indicator. Either can be omitted. Express the reference coefficients
    * relative to the same omitted cell before comparing the full vector.
    assert colsof(e(b)) == 7 & colsof(`rb') == 7
    local names : colnames e(b)
    local refnames : colnames `rb'
    assert word("`names'", 1) == "tenure" & word("`refnames'", 1) == "tenure"
    forvalues race = 1/3 {
        local first = 2 * `race'
        local second = `first' + 1
        foreach union in 0 1 {
            local col = `first' + `union'
            local term "^`race'[bo]*[.]race#`union'[bo]*[.]union$"
            assert regexm(word("`names'", `col'), "`term'")
            assert regexm(word("`refnames'", `col'), "`term'")
        }
        assert el(e(b), 1, `first') == 0 | el(e(b), 1, `second') == 0
        assert el(`rb', 1, `first') == 0 | el(`rb', 1, `second') == 0
        local base = cond(el(e(b), 1, `first') == 0, `first', `second')
        scalar `shift' = `rb'[1, `base']
        matrix `rb'[1, `first'] = `rb'[1, `first'] - `shift'
        matrix `rb'[1, `second'] = `rb'[1, `second'] - `shift'
    }
    assert mreldif(e(b), `rb') < 1e-7
    assert "`: colnames e(b)'" != ""
}
if _rc test_fail "civreghdfe omitted interaction names" "r(`=_rc')"
else test_pass "civreghdfe omitted interaction names"
print_summary "factor_names"
if $TESTS_FAILED > 0 exit 9
    global CTOOLS_TEST_COMPLETE "checks"
