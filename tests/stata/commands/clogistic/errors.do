* clogistic refuses what logit refuses, with the same return codes, and
* leaves the data and the previous estimates as logit leaves them.
do tests/stata/lib/validate_setup.do
do tests/stata/lib/binary_helpers.do
set seed 20261219

sysuse auto, clear
generate str5 s = "a"
generate z = .
generate byte zero = 0
generate double fneg = cond(_n < 3, -1, rep78)
generate double wfrac = cond(_n < 3, 1.5, rep78)
foreach spec in "make mpg" "foreign s" "foreign nosuch" "foreign mpg, vce(nonsense)" ///
    "foreign mpg, vce(cluster)" "foreign mpg, vce(cluster nosuch)" "foreign mpg, vce(hc2)" ///
    "foreign mpg, nosuchoption" "foreign mpg [aw=gear_ratio]" "foreign mpg [fw=wfrac]" ///
    "foreign i.fneg" "foreign mpg if nosuch > 1" "foreign mpg in 1/500" "foreign z" ///
    "foreign mpg if price > 1e9" "zero mpg" "foreign mpg if foreign" "foreign, noconstant" ///
    "i.foreign mpg" "foreign mpg, iterate(-2)" "foreign mpg, coefdiffs" ///
    "foreign mpg, offset(nosuch)" "foreign mpg, offset(s)" "foreign mpg [pw=gear_ratio], vce(oim)" ///
    "foreign mpg, vce(robust) vce(oim)" "foreign mpg in 1" "foreign mpg in 1/2" {
    _bin_error logit "`spec'"
}
* options that exclude each other, missing tolerances, by: with in
foreach spec in "foreign mpg, vce(cluster rep78) robust" "foreign mpg, vce(oim) robust" ///
    "foreign mpg, log nolog" "foreign mpg, tolerance(.)" "foreign mpg, ltolerance(.)" ///
    "foreign mpg, nrtolerance(.)" {
    _bin_error logit "`spec'"
}
foreach c in logit clogistic {
    capture quietly by foreign, sort: `c' foreign mpg in 1/70
    local rc_`c' = _rc
}
if `rc_logit' == 190 & `rc_clogistic' == 190 test_pass "by: with in"
else test_fail "by: with in" "logit r(`rc_logit'), clogistic r(`rc_clogistic')"
* compat() and threads() are clogistic's own
foreach spec in "foreign mpg, compat(probit)" "foreign mpg, threads(-1)" "foreign mpg, threads(300)" {
    capture quietly clogistic `spec'
    if _rc == 198 test_pass "own option refused: `spec'"
    else test_fail "own option refused: `spec'" "rc `=_rc'"
}

* the data and the previous estimates as logit leaves them
generate sep = foreign * 10 + mpg / 100
foreach spec in "foreign mpg, vce(nonsense)" "foreign mpg if price > 1e9" "zero mpg" ///
    "foreign mpg if foreign" "foreign nosuch" "foreign mpg [aw=gear_ratio]" "foreign sep" ///
    "foreign mpg in 1" "foreign mpg in 1/2" {
    quietly regress price mpg
    capture quietly logit `spec'
    local rrc = _rc
    local rkeep = ("`e(cmd)'" == "regress")
    quietly regress price mpg
    tempfile before
    quietly save `before'
    capture quietly clogistic `spec'
    local crc = _rc
    local ckeep = ("`e(cmd)'" == "regress")
    capture cf _all using `before'
    local same = !_rc
    if `rrc' & `crc' == `rrc' & `ckeep' == `rkeep' & `same' {
        test_pass `"previous estimates and data after: `spec' (r(`rrc'))"'
    }
    else test_fail `"previous estimates and data after: `spec'"' "logit r(`rrc') keeps `rkeep', clogistic r(`crc') keeps `ckeep', data same `same'"
}

* a term that separates the outcomes: the same notes' end and r(2000)
_bin_error logit "foreign sep"
_bin_error logit "foreign mpg sep, vce(robust)"

* by: with a resampling vce() is refused, and leaves the results
sort foreign
foreach v in "bootstrap, reps(3) seed(1)" "bstrap" "boots" "jackknife" "jknife" "nonsense" {
    foreach c in logit clogistic {
        quietly regress price mpg
        capture quietly by foreign: `c' foreign mpg, vce(`v')
        local rc_`c' = _rc
        local e_`c' `e(cmd)'
    }
    if `rc_clogistic' & `rc_clogistic' == `rc_logit' & "`e_clogistic'" == "`e_logit'" test_pass "by: with vce(`v')"
    else test_fail "by: with vce(`v')" "logit r(`rc_logit') `e_logit', clogistic r(`rc_clogistic') `e_clogistic'"
}

* a dataset without observations
generate byte g = foreign
drop if 1
foreach spec in "foreign mpg" "foreign" "foreign mpg i.g" "foreign i.g#c.mpg" "foreign mpg if price > 1" ///
    "foreign mpg [pw=price], vce(cluster rep78)" "foreign mpg, offset(turn)" {
    _bin_error logit "`spec'"
}

* r(430) at the default maximum of iterations, not at iterate()'s; the
* results stay posted
sysuse auto, clear
local maxiter = c(maxiter)
set maxiter 2
foreach o in "" "iterate(2)" "notable" {
    foreach m in logit clogistic {
        capture quietly `m' foreign mpg weight, `o'
        local s_`m' = "`=_rc' `=e(rc)' `=e(converged)' `=e(ic)' `=e(N)'"
    }
    if "`s_clogistic'" == "`s_logit'" test_pass "maximum of iterations, `o'"
    else test_fail "maximum of iterations, `o'" "`s_clogistic' against `s_logit'"
}
set maxiter `maxiter'

print_summary "clogistic errors"
global CTOOLS_TEST_COMPLETE "checks"
