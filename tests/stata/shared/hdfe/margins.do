* margins after the estimators uses the posted weights, and refuses margins
* the data cannot identify, as after the reference commands.
do "tests/stata/lib/validate_setup.do"
quietly {
set seed 4
clear
set obs 3000
gen id = ceil(_n/10)
gen cat = 1 + mod(_n*7, 4)
gen r = 1 + mod(id, 3)
gen double x = rnormal() + cat/3
gen double z = rnormal()
gen double d = .5*z + .3*x + rnormal()
gen w = 1 + mod(_n*13, 5)
gen double y = 1 + .5*x + .2*x^2 + .3*cat + .4*d + rnormal() + mod(id,7)/3
gen cnt = rpoisson(exp(.2*x))

capture program drop em_hold
program define em_hold
    args stub
    matrix `stub'_b = r(b)
    matrix `stub'_V = r(V)
    matrix `stub'_t = r(table)
end
capture program drop em_compare
program define em_compare
    args label
    assert_matrix_equal got_b ref_b $DEFAULT_SIGFIGS "`label': margins"
    assert_matrix_equal got_V ref_V $DEFAULT_SIGFIGS "`label': variance"
    local same = 1
    forvalues j = 1/`=colsof(ref_t)' {
        if missing(got_t[1,`j']) != missing(ref_t[1,`j']) local same = 0
    }
    if `same' test_pass "`label': estimable pattern"
    else test_fail "`label': estimable pattern" "not-estimable margins differ"
end
* em_pair "label", ref(command) got(command) margins(margins command): the
* margins after the reference fit and after the ctools fit, compared
capture program drop em_pair
program define em_pair
    gettoken label 0 : 0
    syntax, ref(string) got(string) margins(string)
    `ref'
    `margins'
    em_hold ref
    `got'
    `margins'
    em_hold got
    em_compare "`label'"
end

foreach wt in "" "[aw=w]" "[fw=w]" "[pw=w]" {
    reghdfe y c.x##c.x i.cat `wt', absorb(id)
    margins, dydx(x)
    em_hold ref
    creghdfe y c.x##c.x i.cat `wt', absorb(id)
    if "`wt'" != "" {
        local wtype = word("aweight fweight pweight", strpos("afp", substr("`wt'", 2, 1)))
        if "`e(wtype)'" == "`wtype'" & "`e(wexp)'" == "= w" test_pass "creghdfe `wt' posts the weights"
        else test_fail "creghdfe `wt' posts the weights" "wtype=`e(wtype)' wexp=`e(wexp)'"
    }
    margins, dydx(x)
    em_hold got
    em_compare "creghdfe dydx `wt'"
    em_pair "creghdfe margins cat `wt'", ref(reghdfe y c.x##c.x i.cat `wt', absorb(id)) ///
        got(creghdfe y c.x##c.x i.cat `wt', absorb(id)) margins(margins cat)

    ivreghdfe y c.x##i.cat (d=z) `wt', absorb(id)
    margins, dydx(x)
    em_hold ref
    local ref_ok "`e(marginsok)'|`e(marginsnotok)'|`e(wtype)'|`e(wexp)'"
    civreghdfe y c.x##i.cat (d=z) `wt', absorb(id)
    if "`e(marginsok)'|`e(marginsnotok)'|`e(wtype)'|`e(wexp)'" == "`ref_ok'" test_pass "civreghdfe `wt' posts weights and margins permissions"
    else test_fail "civreghdfe `wt' posts weights and margins permissions" "`e(marginsok)'|`e(marginsnotok)'|`e(wtype)'|`e(wexp)' vs `ref_ok'"
    margins, dydx(x)
    em_hold got
    em_compare "civreghdfe dydx `wt'"
    em_pair "civreghdfe margins cat `wt'", ref(ivreghdfe y c.x##i.cat (d=z) `wt', absorb(id)) ///
        got(civreghdfe y c.x##i.cat (d=z) `wt', absorb(id)) margins(margins cat)
}

* r is constant within id, so its margins cannot be identified.
em_pair "creghdfe non-estimable margins", ref(reghdfe y x i.r, absorb(id)) ///
    got(creghdfe y x i.r, absorb(id)) margins(margins r)
em_pair "cppmlhdfe non-estimable margins", ref(ppmlhdfe cnt x i.r, absorb(id)) ///
    got(cppmlhdfe cnt x i.r, absorb(id)) margins(margins r, predict(xb))
* ivreghdfe partials out the constant and posts no estimability
* information, so its margins of r are numbers; civreghdfe matches it.
em_pair "civreghdfe margins as ivreghdfe", ref(ivreghdfe y x i.r (d=z), absorb(id)) ///
    got(civreghdfe y x i.r (d=z), absorb(id)) margins(margins r)
}
print_summary "estimator_margins"
    global CTOOLS_TEST_COMPLETE "checks"
