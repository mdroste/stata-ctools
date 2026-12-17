* cprobit against probit when a regressor predicts the outcome: _rmcoll's
* rules (a term that predicts one outcome where it differs from a value, a
* subsample kept, a term that separates the outcomes), the observations
* and terms they drop, their order with collinearity, asis, weights,
* factor-variable levels and base levels, and quasi-separation that no
* single term reveals (completely determined observations).
do tests/stata/lib/validate_setup.do
do tests/stata/lib/binary_helpers.do
set seed 20261217

sysuse auto, clear
generate byte d = foreign & mpg > 25
generate byte dcopy = d
generate mpg2 = 2 * mpg
generate q2 = cond(foreign, 2, 1)
replace q2 = 2 if _n <= 10 & !foreign
generate q3 = cond(foreign, 3, 1)
replace q3 = 2 in 1/6
replace q3 = 2 in 60/64
generate byte y1 = _n != 3
generate byte y5 = rep78 == 5
generate byte yf = foreign
replace yf = 1 if rep78 == 2
generate double w0 = cond(_n < 5, 0, 1)
generate byte hr = round(headroom)

* a rule drops observations and the term
local i 0
foreach spec in "foreign d mpg" "foreign mpg d" "foreign d dcopy mpg" "foreign dcopy d mpg" ///
    "foreign d mpg mpg2" "foreign q2 mpg" "foreign q3 mpg" "foreign mpg q3" "y1 mpg" "y1 weight" ///
    "foreign mpg i.rep78" "foreign mpg ib3.rep78" "foreign mpg ib(last).rep78" "yf i.rep78" ///
    "foreign i.rep78 mpg weight" "foreign mpg weight i.rep78 d" {
    local ++i
    _bin_same probit `spec', testname("rule `i': `spec'")
    _bin_same probit `spec', opts(nolog vce(robust)) testname("rule `i' robust: `spec'")
}
* asis keeps the terms in: an indicator that predicts one outcome drives
* its coefficient out until its observations are completely determined,
* which ml reaches through Hessians the plugin can follow ...
local i 0
foreach spec in "foreign d mpg" "foreign mpg d" "foreign d dcopy mpg" "foreign d mpg mpg2" ///
    "y1 mpg" "foreign mpg ib3.rep78" "foreign mpg ib(last).rep78" {
    local ++i
    _bin_same probit `spec', opts(asis) testname("asis `i': `spec'")
}
* ... or, where the final Hessian is too nearly singular for seven digits
* of its inverse, or ml finds one not concave on the way, leaves to probit
foreach spec in "foreign q2 mpg" "foreign q3 mpg" "foreign mpg q3" "foreign mpg i.rep78" "yf i.rep78" {
    _bin_same probit `spec', opts(asis) fallback testname("asis left to probit: `spec'")
}
* probit fits these with asis (logit gives up on them)
_bin_same probit foreign i.rep78 mpg weight, opts(asis) fallback testname("asis left to probit: i.rep78 mpg weight")
_bin_same probit foreign mpg weight i.rep78 d, opts(asis) fallback testname("asis left to probit: mpg weight i.rep78 d")
_bin_same probit foreign ibn.rep78 mpg, opts(noconstant) testname("rule on an ibn. level, noconstant")
_bin_same probit foreign d mpg, opts(noconstant) testname("rule, noconstant")
foreach w in "[fw=rep78]" "[iw=w0]" "[pw=gear_ratio]" "[iw=gear_ratio]" {
    _bin_same probit foreign d mpg `w', testname("rule with weights `w'")
    _bin_same probit foreign q3 mpg `w', testname("subsample rule with weights `w'")
    _bin_same probit foreign mpg i.rep78 `w', testname("factor rules with weights `w'")
}
_bin_same probit foreign d mpg if price > 3500, testname("rule with if")
_bin_same probit foreign d mpg in 3/70, opts(vce(cluster rep78)) testname("rule with in, clusters")

* a term that separates the outcomes: r(2000), as probit
generate sep = foreign * 10 + mpg / 100
generate q = cond(foreign, 2, 1)
replace q = 1.5 in 1/5
generate byte dom = !foreign
foreach spec in "foreign sep mpg" "foreign mpg sep" "foreign q mpg" "foreign dom mpg" "y5 i.rep78" ///
    "y5 i.rep78 mpg" "foreign mpg if foreign" "foreign mpg if !foreign" "foreign dom, noconstant" ///
    "foreign sep [fw=rep78]" {
    _bin_error probit "`spec'"
}
* asis keeps a separating term in: every observation becomes completely
* determined and the Hessian vanishes, which is probit's to report
_bin_same probit foreign q mpg, opts(asis iterate(5)) fallback testname("asis keeps a separating term")

* completely determined observations: separation in a combination of terms
clear
set obs 400
generate double x1 = rnormal()
generate double x2 = rnormal()
generate byte y = x1 + x2 + 0.3 * rnormal() > 0
_bin_same probit y x1 x2, testname("overlapping, many determined")
replace y = x1 + x2 > 0 in 1/200
_bin_same probit y x1 x2, testname("partly separated")
generate byte yr = runiform() < normal(-4 + 1.5 * x1)
_bin_same probit yr x1 x2, testname("rare, determined failures")

print_summary "cprobit perfect prediction"
global CTOOLS_TEST_COMPLETE "checks"
