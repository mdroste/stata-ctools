* cprobit's own options: threads() gives the same results at every thread
* count, verbose adds a timing table only, compat(probit) runs probit; and
* the options it leaves to probit (from(), technique(), constraints(), ...).
do tests/stata/lib/validate_setup.do
do tests/stata/lib/binary_helpers.do
set seed 20261221

clear
set obs 60000
generate double x1 = rnormal()
generate double x2 = rnormal()
generate int g = runiformint(1, 30)
generate int cl = runiformint(1, 200)
generate byte y = runiform() < normal(-0.3 + 0.5 * x1 - 0.4 * x2 + 0.03 * g)
foreach m in "y x1 x2," "y x1 x2 i.g, vce(cluster cl)" "y x1 x2, vce(robust)" "y x1 x2 [iw=x2^2], vce(opg)" {
    capture quietly cprobit `m' threads(1)
    matrix b1 = e(b)
    matrix V1 = e(V)
    local ll1 = e(ll)
    foreach t in 2 4 8 2 {
        quietly cprobit `m' threads(`t')
        if mreldif(e(b), b1) == 0 & mreldif(e(V), V1) == 0 & e(ll) == `ll1' test_pass "threads(`t') bitwise: `m'"
        else test_fail "threads(`t') bitwise: `m'" "results differ from threads(1)"
    }
}
_bin_same probit y x1 x2, copts(verbose) testname("verbose")
_bin_same probit y x1 x2, copts(threads(3)) testname("threads(3)")
quietly cprobit y x1 x2, compat(probit)
if "`e(cmd)'" == "probit" & "`e(ctools_cmd)'" == "" test_pass "compat(probit) runs probit"
else test_fail "compat(probit) runs probit" "e(ctools_cmd) `e(ctools_cmd)'"

* options left to probit give probit's results
sysuse auto, clear
matrix b0 = (-0.1, -0.003, 12)
matrix colnames b0 = mpg weight _cons
constraint define 1 mpg = -0.15
foreach o in "from(b0)" "technique(bfgs)" "technique(nr 3 bhhh 3)" "difficult" "constraints(1)" ///
    "collinear" "gtolerance(1e-4)" "showtolerance" "trace" "gradient" "showstep" "shownrtolerance" ///
    "hessian" {
    _bin_same probit foreign mpg weight, opts(`o') fallback testname("left to probit: `o'")
}
* threads() and verbose are accepted with them
_bin_same probit foreign mpg weight, opts(difficult) copts(threads(2) verbose) fallback testname("left to probit with threads() and verbose")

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
generate byte y = runiform() < normal(-0.2 + 0.5 * x1 - 0.4 * x2 + 0.3 * x3)
replace x3 = . in 1/50
_bin_same probit y x1 x2 x3, testname("overlapped post")
_bin_same probit y x1 x2 x3 [pw=w], opts(vce(cluster cl)) testname("overlapped post, clusters")
_bin_same probit y x1 x2 x3 if x1 > -1, opts(vce(robust) iterate(2)) testname("overlapped post, if, iterate(2)")
tempfile keep
quietly save `keep'
foreach fault in between finish post {
    global CTOOLS_cbinary_fault `fault'
    quietly regress y x1
    capture quietly cprobit y x1 x2 x3
    local rc = _rc
    global CTOOLS_cbinary_fault
    capture confirm matrix e(b)
    local none = (_rc != 0 & "`e(cmd)'" == "")
    local left : all scalars "__cbinary_*"
    if "`left'" != "" local none 0
    capture cf _all using `keep'
    local same = !_rc
    capture quietly cprobit y x1 x2 x3
    local again = !_rc & "`e(ctools_cmd)'" == "cprobit"
    if `rc' & `none' & `same' & `again' test_pass "failure `fault' the two calls: no results, data kept"
    else test_fail "failure `fault' the two calls" "rc `rc', results left `=!`none'', data same `same', next fit `again'"
}

* An if or a weight that names r(), e(), _b[] or _se[] sees the results the
* call found, whatever the command runs before it reads them
sysuse auto, clear
generate byte hi = mpg > 20
generate byte g = 1 + mod(_n, 3)
foreach a in "hi weight if turn < r(mean)" "hi weight i.g if turn < r(mean)" ///
    "hi weight i.g if turn > r(mean) in 5/70" "hi weight ib2.g if turn < r(p50)" ///
    "hi weight c.turn#i.g if turn < r(mean)" "hi weight if turn < r(mean), difficult" {
    _bin_stored probit, setup(summarize turn, detail) args(`a') testname("stored results: `a'")
}
quietly summarize turn
generate byte below = turn < r(mean)
generate double wm = turn / r(mean)
* probit replaces r() itself when it parses a weight or vce()
_bin_stored probit, setup(summarize turn) args(hi weight i.g if turn < r(mean), vce(robust)) ///
    rargs(hi weight i.g if below, vce(robust)) testname("stored results: if with vce(robust)")
foreach o in "" ", difficult" {
    _bin_stored probit, setup(summarize turn) args(hi weight [pw=turn / r(mean)]`o') ///
        rargs(hi weight [pw=wm]`o') testname("stored results: weight`o'")
}

* r(430) leaves results without e(cmdline), and e(wexp) as typed
local maxiter = c(maxiter)
set maxiter 2
capture quietly probit hi weight if below [pw=wm], difficult
local rc_ref = _rc
local cl_ref `"`e(cmdline)'"'
quietly summarize turn
capture quietly cprobit hi weight if turn < r(mean) [pw=turn / r(mean)], difficult
if _rc == 430 & `rc_ref' == 430 & `"`e(cmdline)'"' == `"`cl_ref'"' & ///
    subinstr("`e(wexp)'", " ", "", .) == "=turn/r(mean)" test_pass "stored results: r(430)"
else test_fail "stored results: r(430)" "r(`rc_ref') [`cl_ref'], r(`=_rc') [`e(cmdline)'] `e(wexp)'"
set maxiter `maxiter'

* and when the fit overlapped the e(sample) post, which replaces e(), before
* probit runs instead (n1 is within reach of _rmcoll's collinearity bound)
clear
set obs 130000
generate double x1 = rnormal()
generate double n1 = x1 + 3e-5 * rnormal()
generate double w = 1 + runiform()
generate byte y = runiform() < normal(0.3 * x1)
generate byte h = _n <= 26000
quietly regress y x1 if h
generate double we = w * e(N)
foreach a in "y x1 n1 if !e(sample)" "y x1 n1 if x1 < 1 + _b[x1]" "y x1 n1 if x1 < 300 * _se[x1]" {
    _bin_stored probit, setup(regress y x1 if h) args(`a') testname("overlap, then probit: `a'")
    if "`e(ctools_cmd)'" == "" test_pass "left to probit: `a'"
    else test_fail "left to probit: `a'" "the plugin fitted it"
}
_bin_stored probit, setup(regress y x1 if h) args(y x1 n1 if !e(sample) [pw=w * e(N)]) ///
    rargs(y x1 n1 if !h [pw=we]) testname("overlap, then probit: if and weight")

print_summary "cprobit options"
global CTOOLS_TEST_COMPLETE "checks"
