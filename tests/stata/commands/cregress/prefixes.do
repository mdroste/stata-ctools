* by:, bootstrap, jackknife, nestreg, stepwise, mi estimate, svy with
* replicate weights, the creg alias and the routes to Stata's regress, areg
* and creghdfe.
do tests/stata/lib/validate_setup.do
set seed 20261218

* _cr_prefix "<native call>" "<cregress call>" name: the same e(b) and e(V)
capture program drop _cr_prefix
program define _cr_prefix
    args native ctools name
    capture quietly `native'
    local rrc = _rc
    if !`rrc' {
        matrix ref_b = e(b)
        matrix ref_V = e(V)
    }
    capture quietly `ctools'
    local crc = _rc
    if !`crc' {
        matrix cand_b = e(b)
        matrix cand_V = e(V)
    }
    if `crc' != `rrc' test_fail "`name'" "rc `crc' against `rrc'"
    else if `rrc' test_pass "`name'"
    else if mreldif(cand_b, ref_b) < 1e-9 & mreldif(cand_V, ref_V) < 1e-9 test_pass "`name'"
    else test_fail "`name'" "e(b) or e(V) differ"
end

sysuse auto, clear
* by-groups: the last group's results, and each group's output
_cr_prefix "by foreign, sort: regress price mpg weight" "by foreign, sort: cregress price mpg weight" "by:"
_cr_prefix "by foreign, sort: regress price mpg weight" "by foreign, sort: creg price mpg weight" "by: with creg"
* no regressors: regress's fit, with the covariance asked for
_cr_prefix "regress price, noconstant vce(robust)" "cregress price, noconstant vce(robust)" ///
    "no regressors with vce(robust)"
_cr_prefix "regress price, noconstant vce(cluster rep78)" "cregress price, noconstant vce(cluster rep78)" ///
    "no regressors with vce(cluster)"
* by: on the routes away from the plugin: each group's own fit
_cr_prefix "by foreign, sort: regress price mpg weight" ///
    "by foreign, sort: cregress price mpg weight, compat(regress)" "by: with compat(regress)"
_cr_prefix "by foreign, sort: regress price mpg weight if rep78 > 2" ///
    "by foreign, sort: cregress price mpg weight if rep78 > 2, compat(regress)" "by: with if and compat(regress)"
_cr_prefix "by foreign, sort: regress price mpg weight, vce(hc2 rep78, dfadjust)" ///
    "by foreign, sort: cregress price mpg weight, vce(hc2 rep78, dfadjust)" "by: refuses vce(hc2 clustvar, dfadjust)"
_cr_prefix "by foreign, sort: regress price mpg weight, vce(cluster rep78 turn)" ///
    "by foreign, sort: cregress price mpg weight, vce(cluster rep78 turn)" "by: refuses multiway clusters"
_cr_prefix "by foreign, sort: regress price mpg weight, dfci" ///
    "by foreign, sort: cregress price mpg weight, dfci" "by: with dfci"
_cr_prefix "by foreign, sort: areg price mpg weight, absorb(rep78) vce(hc2)" ///
    "by foreign, sort: cregress price mpg weight, absorb(rep78) vce(hc2)" "by: with absorb() and vce(hc2)"
_cr_prefix "by foreign, sort: regress price, noconstant" ///
    "by foreign, sort: cregress price, noconstant" "by: with no regressors"
_cr_prefix "cregress price mpg weight if foreign == 1, absorb(rep78 headroom)" ///
    "by foreign, sort: cregress price mpg weight, absorb(rep78 headroom)" "by: with two absorbed effects"
_cr_prefix "by foreign, sort: regress price mpg weight, vce(bootstrap, reps(5) seed(1))" ///
    "by foreign, sort: cregress price mpg weight, vce(bootstrap, reps(5) seed(1))" "by: refuses vce(bootstrap)"
_cr_prefix "by foreign, sort: regress price mpg weight, vce(jackknife)" ///
    "by foreign, sort: cregress price mpg weight, vce(jackknife)" "by: refuses vce(jackknife)"
_cr_prefix "by foreign, sort: regress price mpg weight, vce(bstrap)" ///
    "by foreign, sort: cregress price mpg weight, vce(bstrap)" "by: refuses vce(bstrap)"
_cr_prefix "by foreign, sort: regress price mpg weight, vce(jacknife)" ///
    "by foreign, sort: cregress price mpg weight, vce(jacknife)" "by: refuses vce(jacknife)"
_cr_prefix "by foreign, sort: regress price mpg weight, vce(jknife)" ///
    "by foreign, sort: cregress price mpg weight, vce(jknife)" "by: refuses vce(jknife)"
_cr_prefix "regress price mpg weight foreign" "creg price mpg weight foreign" "creg"
quietly creg price mpg weight
if "`e(cmd)'" == "cregress" test_pass "creg posts cregress results"
else test_fail "creg posts cregress results" "e(cmd) `e(cmd)'"
local props_cregress : properties cregress
local props_creg : properties creg
foreach prop in svyb svyj swml mi {
    if `: list prop in props_cregress' & `: list prop in props_creg' {
        test_pass "property `prop'"
    }
    else test_fail "property `prop'" "missing"
}

* resampling: the prefix and vce()
_cr_prefix "bootstrap, reps(30) seed(5): regress price mpg weight" ///
    "bootstrap, reps(30) seed(5): cregress price mpg weight" "bootstrap prefix"
_cr_prefix "regress price mpg weight, vce(bootstrap, reps(30) seed(5))" ///
    "cregress price mpg weight, vce(bootstrap, reps(30) seed(5))" "vce(bootstrap)"
_cr_prefix "regress price mpg weight [pw=gear_ratio], vce(jackknife)" ///
    "cregress price mpg weight [pw=gear_ratio], vce(jackknife)" "vce(jackknife) with pweights"
_cr_prefix "jackknife: regress price mpg weight, vce(cluster rep78)" ///
    "jackknife: cregress price mpg weight, vce(cluster rep78)" "jackknife prefix"
_cr_prefix "bootstrap, reps(20) seed(5): regress price mpg weight, vce(cluster rep78 turn)" ///
    "bootstrap, reps(20) seed(5): cregress price mpg weight, vce(cluster rep78 turn)" "bootstrap prefix, multiway clusters"
_cr_prefix "by foreign, sort: regress price mpg weight, vce(cluster rep78 turn)" ///
    "by foreign, sort: cregress price mpg weight, vce(cluster rep78 turn) compat(regress)" "by: refuses multiway clusters with compat(regress)"
_cr_prefix "nestreg: regress price (mpg) (weight foreign)" ///
    "nestreg: cregress price (mpg) (weight foreign)" "nestreg"
_cr_prefix "stepwise, pr(.2): regress price mpg weight foreign trunk" ///
    "stepwise, pr(.2): cregress price mpg weight foreign trunk" "stepwise"

* mi estimate
preserve
replace rep78 = . in 1/10
mi set wide
mi register imputed rep78
mi impute regress rep78 price mpg, add(3) rseed(11)
_cr_prefix "mi estimate: regress price mpg rep78" "mi estimate: cregress price mpg rep78" "mi estimate"
restore

* svy with the jackknife
preserve
generate long psu = ceil(_n / 4)
svyset psu [pw=gear_ratio], vce(jackknife)
_cr_prefix "svy: regress price mpg weight" "svy: cregress price mpg weight" "svy jackknife"
restore

* routes to Stata's own commands, and multiway clusters
generate t = _n
tsset t
_cr_prefix "regress price mpg weight, vce(hac nwest 2)" "cregress price mpg weight, vce(hac nwest 2)" "vce(hac) runs regress"
_cr_prefix "regress price mpg weight, vce(cluster rep78 foreign)" ///
    "cregress price mpg weight, vce(cluster rep78 foreign)" "multiway clusters"
_cr_prefix "regress price mpg weight, vce(hc2 rep78, dfadjust)" ///
    "cregress price mpg weight, vce(hc2 rep78, dfadjust)" "vce(hc2 clustvar, dfadjust) runs regress"
_cr_prefix "regress price mpg weight, vce(hc3) dfpvalues" "cregress price mpg weight, vce(hc3) dfpvalues" "dfpvalues runs regress"
_cr_prefix "regress price mpg weight" "cregress price mpg weight, compat(regress)" "compat(regress)"
quietly cregress price mpg weight, compat(regress)
if "`e(cmd)'" == "regress" test_pass "compat(regress) posts regress's results"
else test_fail "compat(regress) posts regress's results" "e(cmd) `e(cmd)'"

* threads() and verbose leave the results unchanged
quietly cregress price mpg weight foreign i.rep78, vce(cluster rep78)
matrix ref_b = e(b)
matrix ref_V = e(V)
quietly cregress price mpg weight foreign i.rep78, vce(cluster rep78) threads(1) verbose
if mreldif(e(b), ref_b) == 0 & mreldif(e(V), ref_V) == 0 test_pass "threads(1) verbose"
else test_fail "threads(1) verbose" "results differ"

* the same bits at every thread count where the sums run in parallel
preserve
clear
set seed 20261215
set obs 300000
generate long g = runiformint(1, 40)
generate long cl = runiformint(1, 500)
generate double w = 0.5 + runiform()
forvalues j = 1/8 {
    generate double x`j' = rnormal() + `j' * (g / 40)
}
generate double y = 2 + x1 - 0.5 * x2 + g / 20 + rnormal()
foreach spec in "y x1-x8" "y x1-x8 [aw=w], vce(robust)" "y x1-x5 i.g, vce(cluster cl)" ///
    "y x1-x5 i.g [pw=w], vce(hc2)" "y x1-x5 i.g, vce(hc3)" "y x1-x8, absorb(g)" ///
    "y x1-x8 [fw=g], absorb(cl) vce(cluster cl)" {
    local comma = cond(strpos("`spec'", ","), "", ",")
    quietly cregress `spec'`comma' threads(1)
    matrix ref_b = e(b)
    matrix ref_V = e(V)
    local ref_s
    foreach sc in rss mss r2 r2_a ll ll_0 F r2_c tss {
        local ref_s `ref_s' `=strofreal(e(`sc'), "%21x")'
    }
    quietly cregress `spec'`comma' threads(8)
    local cand_s
    foreach sc in rss mss r2 r2_a ll ll_0 F r2_c tss {
        local cand_s `cand_s' `=strofreal(e(`sc'), "%21x")'
    }
    if mreldif(e(b), ref_b) == 0 & mreldif(e(V), ref_V) == 0 & "`ref_s'" == "`cand_s'" {
        test_pass "threads(1) and threads(8): `spec'"
    }
    else test_fail "threads(1) and threads(8): `spec'" "results differ"
}
restore

print_summary "cregress prefixes"
global CTOOLS_TEST_COMPLETE "checks"
