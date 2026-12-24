* clogistic against logit: coefficients, covariances, every stored result
* and e(sample) across weights, covariance types, constant and offset
* forms, factor variables, time-series operators, qualifiers, missing
* values and the iteration settings.
do tests/stata/lib/validate_setup.do
do tests/stata/lib/binary_helpers.do
set seed 20261216

* -------------------------------------------------------------------------
* Weights by covariance type (auto)
* -------------------------------------------------------------------------
sysuse auto, clear
foreach w in "" "[fw=rep78]" "[pw=gear_ratio]" "[iw=gear_ratio]" {
    foreach v in "" "vce(oim)" "vce(opg)" "vce(robust)" "robust" "vce(cluster rep78)" "cluster(rep78)" {
        if strpos("`w'", "pw") & inlist("`v'", "vce(oim)", "vce(opg)") continue
        _bin_same logit foreign mpg weight `w', opts(`v') testname("weights `w' `v'")
    }
}
_bin_error logit "foreign mpg [pw=gear_ratio], vce(oim)"
_bin_error logit "foreign mpg [pw=gear_ratio], vce(opg)"
_bin_error logit "foreign mpg [aw=gear_ratio]"

* -------------------------------------------------------------------------
* Constant and offset forms
* -------------------------------------------------------------------------
sysuse auto, clear
generate double off = 0.1 * headroom
foreach v in "" "vce(robust)" "vce(cluster rep78)" "vce(opg)" {
    _bin_same logit foreign mpg weight, opts(noconstant `v') testname("noconstant `v'")
    _bin_same logit foreign mpg weight, opts(offset(off) `v') testname("offset `v'")
    _bin_same logit foreign mpg weight, opts(offset(off) noconstant `v') testname("offset noconstant `v'")
    _bin_same logit foreign, opts(`v') testname("constant only `v'")
    _bin_same logit foreign [fw=rep78], opts(`v') testname("constant only, fweights `v'")
    _bin_same logit foreign, opts(offset(off) `v') testname("constant and offset `v'")
}
_bin_same logit foreign mpg weight [pw=gear_ratio], opts(offset(off)) testname("offset, pweights")
_bin_same logit foreign mpg weight [iw=gear_ratio], opts(offset(off) noconstant) testname("offset, iweights, noconstant")

* -------------------------------------------------------------------------
* Iteration settings
* -------------------------------------------------------------------------
sysuse auto, clear
foreach o in "iterate(0)" "iterate(1)" "iterate(2)" "iterate(3) vce(robust)" "tolerance(1e-2)" ///
    "ltolerance(1e-3) tolerance(0)" "nrtolerance(1e-20) iterate(10)" "nonrtolerance" ///
    "nonrtolerance tolerance(1e-3)" "iterate(25) tolerance(0) ltolerance(0) nrtolerance(0)" ///
    "nolog" "log" "nowarning iterate(1)" {
    _bin_same logit foreign mpg weight, opts(`o') testname("iteration: `o'")
}

* -------------------------------------------------------------------------
* if, in and missing values
* -------------------------------------------------------------------------
sysuse auto, clear
_bin_same logit foreign mpg weight if price > 4000, testname("if")
_bin_same logit foreign mpg weight in 5/70, opts(vce(robust)) testname("in")
replace mpg = . in 5
replace weight = .a in 9
replace rep78 = . in 12
_bin_same logit foreign mpg weight, testname("missing regressors, no qualifiers")
_bin_same logit foreign mpg weight trunk [fw=rep78], opts(vce(cluster rep78)) testname("missing regressors, weights, clusters")
generate byte fmiss = foreign
replace fmiss = . in 20/22
_bin_same logit fmiss mpg weight, testname("missing outcome")
generate double w0 = cond(_n < 6, 0, gear_ratio)
_bin_same logit foreign mpg [iw=w0], testname("zero iweights")
_bin_same logit foreign mpg [pw=w0], testname("zero pweights")
generate byte y3 = cond(foreign, 3, 0)
_bin_same logit y3 mpg weight, testname("outcome coded 0/3")
generate double ycont = cond(foreign, mpg / 10, 0)
_bin_same logit ycont weight, testname("nonzero outcome values are successes")

* -------------------------------------------------------------------------
* Factor variables and collinearity
* -------------------------------------------------------------------------
sysuse auto, clear
generate mpg2 = 2 * mpg
generate ten = 10
generate byte dom = !foreign
generate byte grp = cond(foreign, 1 + (mpg > 25), 3)
local i 0
generate byte hr = round(headroom)
foreach spec in "mpg i.rep78" "mpg ib3.rep78" "mpg ib(last).rep78" "i.rep78 i.hr mpg" ///
    "mpg mpg2 weight" "mpg2 mpg weight" "weight mpg mpg2" "mpg ten weight" "mpg weight i.hr" ///
    "i.hr mpg weight" {
    local ++i
    _bin_same logit foreign `spec', testname("terms `i': `spec'")
    _bin_same logit foreign `spec', opts(vce(robust)) testname("terms `i' robust: `spec'")
}
_bin_same logit foreign ibn.rep78 mpg, opts(noconstant) testname("ibn. noconstant")
_bin_same logit foreign mpg ten weight, opts(noconstant) testname("constant regressor, noconstant")
_bin_same logit foreign mpg i.hr [fw=rep78], opts(vce(cluster rep78)) testname("factor variables, fweights, clusters")

* Other factor-variable forms (interactions, c.) go through _rmcoll itself,
* as logit calls it, and the plugin fits its terms
sysuse auto, clear
generate t = _n
tsset t
generate mpg2 = 2 * mpg
foreach spec in "c.mpg##i.rep78 weight" "c.mpg#c.weight mpg" "i.rep78 L.mpg" "c.mpg mpg2" ///
    "c.mpg##c.mpg weight" "i.rep78#c.weight mpg" {
    _bin_same logit foreign `spec', testname("_rmcoll terms: `spec'")
    _bin_same logit foreign `spec', opts(vce(robust)) testname("_rmcoll terms robust: `spec'")
}
_bin_same logit foreign c.mpg##i.rep78 [fw=rep78], opts(vce(cluster trunk)) testname("_rmcoll terms, fweights, clusters")
_bin_error logit "foreign i.rep78#i.foreign mpg"
_bin_error logit "foreign i.foreign#c.mpg weight"
* logit gives up on this one (r(430)); so does clogistic
_bin_error logit "foreign c.mpg##i.rep78 weight, asis"

* Levels that depend on the rows with missing values (binary_helpers.do)
_bin_factor_samples logit

* -------------------------------------------------------------------------
* Time-series operators
* -------------------------------------------------------------------------
sysuse auto, clear
generate t = _n
tsset t
_bin_same logit foreign L.mpg weight, testname("lag")
_bin_same logit foreign L(0/2).mpg D.weight, opts(vce(robust)) testname("lags and difference")

* -------------------------------------------------------------------------
* Larger designs (synthetic)
* -------------------------------------------------------------------------
clear
set obs 50000
generate double x1 = rnormal()
generate double x2 = rnormal() + 0.3 * x1
generate double x3 = runiform() * 10
generate int g = runiformint(1, 40)
generate int cl = runiformint(1, 300)
generate double w = 0.5 + runiform()
generate int fw = runiformint(1, 4)
generate double xb = -0.5 + 0.4 * x1 - 0.3 * x2 + 0.05 * x3 + 0.02 * g
generate byte y = runiform() < invlogit(xb)
foreach v in "" "vce(robust)" "vce(cluster cl)" "vce(opg)" {
    _bin_same logit y x1 x2 x3, opts(`v') testname("50K `v'")
    _bin_same logit y x1 x2 x3 i.g, opts(`v') testname("50K factor `v'")
}
_bin_same logit y x1 x2 x3 i.g [pw=w], opts(vce(cluster cl)) testname("50K factor pweights clusters")
_bin_same logit y x1 x2 x3 [fw=fw], testname("50K fweights")
_bin_same logit y x1 x2 x3 i.g [iw=w], testname("50K iweights")
* rare events
generate byte yr = runiform() < invlogit(-7 + x1)
_bin_same logit yr x1 x2 x3, testname("rare events")
_bin_same logit yr x1 x2 x3, opts(vce(robust)) testname("rare events robust")

_bin_large_designs logit

* e(rank), e(df_m) and p with variances below invsym()'s 1e-19
sysuse auto, clear
generate double huge = price * 1e8
generate double big = weight * 1e6
generate double tiny = mpg * 1e-9
foreach x in "mpg huge" "tiny big" {
    foreach v in oim opg robust "cluster turn" {
        foreach m in logit clogistic {
            quietly `m' foreign `x', vce(`v')
            foreach s in rank df_m chi2 p {
                local `s'_`m' = e(`s')
            }
        }
        if `rank_clogistic' == `rank_logit' & `df_m_clogistic' == `df_m_logit' & ///
            reldif(`chi2_clogistic', `chi2_logit') < 1e-7 & reldif(`p_clogistic', `p_logit') < 1e-6 ///
            test_pass "rank of a badly scaled e(V): `x', `v'"
        else test_fail "rank of a badly scaled e(V): `x', `v'" "rank `rank_clogistic' against `rank_logit'"
    }
}

* an outlier far on the wrong side enters with its exact log likelihood
* (logit bounds it, and may not converge)
clear
set seed 11
quietly set obs 3000
generate double x = rnormal()
generate byte y = 0.8 * x + logit(runiform()) > 0
quietly replace x = -60 in 1
quietly replace y = 1 in 1
capture quietly clogistic y x
local rc = _rc
if !`rc' {
    quietly predict double xb, xb
    generate double l = ln(invlogit(cond(y, 1, -1) * xb))
    quietly summarize l
    local sum = r(sum)
    quietly summarize xb in 1
    local far = r(mean)
}
if !`rc' & "`e(ctools_cmd)'" == "clogistic" & e(converged) == 1 & reldif(e(ll), `sum') < 1e-10 ///
    test_pass "outlier on the wrong side: exact likelihood (xb `far')"
else test_fail "outlier on the wrong side" "rc `rc', ll `e(ll)' against `sum'"

print_summary "clogistic parity"
global CTOOLS_TEST_COMPLETE "checks"
