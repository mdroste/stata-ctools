* clogistic's own options: threads() gives the same results at every thread
* count, verbose adds a timing table only, compat(logit) runs logit; and
* the options it leaves to logit (from(), technique(), constraints(), ...).
do tests/stata/lib/validate_setup.do
do tests/stata/lib/binary_helpers.do
set seed 20261221

clear
set obs 60000
generate double x1 = rnormal()
generate double x2 = rnormal()
generate int g = runiformint(1, 30)
generate int cl = runiformint(1, 200)
generate byte y = runiform() < invlogit(-0.3 + 0.5 * x1 - 0.4 * x2 + 0.03 * g)
foreach m in "y x1 x2," "y x1 x2 i.g, vce(cluster cl)" "y x1 x2, vce(robust)" "y x1 x2 [iw=x2^2], vce(opg)" {
    capture quietly clogistic `m' threads(1)
    matrix b1 = e(b)
    matrix V1 = e(V)
    local ll1 = e(ll)
    foreach t in 2 4 8 2 {
        quietly clogistic `m' threads(`t')
        if mreldif(e(b), b1) == 0 & mreldif(e(V), V1) == 0 & e(ll) == `ll1' test_pass "threads(`t') bitwise: `m'"
        else test_fail "threads(`t') bitwise: `m'" "results differ from threads(1)"
    }
}
_bin_same logit y x1 x2, copts(verbose) testname("verbose")
_bin_same logit y x1 x2, copts(threads(3)) testname("threads(3)")
quietly clogistic y x1 x2, compat(logit)
if "`e(cmd)'" == "logit" & "`e(ctools_cmd)'" == "" test_pass "compat(logit) runs logit"
else test_fail "compat(logit) runs logit" "e(ctools_cmd) `e(ctools_cmd)'"

* options left to logit give logit's results
sysuse auto, clear
matrix b0 = (-0.1, -0.003, 12)
matrix colnames b0 = mpg weight _cons
constraint define 1 mpg = -0.15
foreach o in "from(b0)" "technique(bfgs)" "technique(nr 3 bhhh 3)" "difficult" "constraints(1)" ///
    "collinear" "gtolerance(1e-4)" "showtolerance" "trace" "gradient" "showstep" "shownrtolerance" ///
    "hessian" {
    _bin_same logit foreign mpg weight, opts(`o') fallback testname("left to logit: `o'")
}
* threads() and verbose are accepted with them
_bin_same logit foreign mpg weight, opts(difficult) copts(threads(2) verbose) fallback testname("left to logit with threads() and verbose")

* From 250,000 observations times terms the fit overlaps Stata's e(sample)
* post (fitstart, fitfinish): the same results; a failure between the two
* plugin calls (as Break there) or in the second leaves no results, the
* data as they were and the plugin ready for the next fit
clear
set obs 120000
generate double x1 = rnormal()
generate double x2 = rnormal()
generate double x3 = runiform()
generate int cl = runiformint(1, 500)
generate double w = 0.5 + runiform()
generate byte y = runiform() < invlogit(-0.2 + 0.5 * x1 - 0.4 * x2 + 0.3 * x3)
replace x3 = . in 1/50
_bin_same logit y x1 x2 x3, testname("overlapped post")
_bin_same logit y x1 x2 x3 [pw=w], opts(vce(cluster cl)) testname("overlapped post, clusters")
_bin_same logit y x1 x2 x3 if x1 > -1, opts(vce(robust) iterate(2)) testname("overlapped post, if, iterate(2)")
tempfile keep
quietly save `keep'
foreach fault in between finish {
    global CTOOLS_cbinary_fault `fault'
    quietly regress y x1
    capture quietly clogistic y x1 x2 x3
    local rc = _rc
    global CTOOLS_cbinary_fault
    local none = ("`e(cmd)'" == "")
    capture cf _all using `keep'
    local same = !_rc
    capture quietly clogistic y x1 x2 x3
    local again = !_rc & "`e(ctools_cmd)'" == "clogistic"
    if `rc' & `none' & `same' & `again' test_pass "failure `fault' the two calls: no results, data kept"
    else test_fail "failure `fault' the two calls" "rc `rc', results left `=!`none'', data same `same', next fit `again'"
}

print_summary "clogistic options"
global CTOOLS_TEST_COMPLETE "checks"
