* cregress refuses what regress refuses, with the same return codes, and
* leaves the data and the previous estimates as they were.
do tests/stata/lib/validate_setup.do
set seed 20261219

* _cr_error "<arguments>": the same return code from regress and cregress
capture program drop _cr_error
program define _cr_error
    args spec
    capture quietly regress `spec'
    local rrc = _rc
    capture quietly cregress `spec'
    local crc = _rc
    if `rrc' & `crc' == `rrc' test_pass `"error: `spec' (r(`rrc'))"'
    else test_fail `"error: `spec'"' "regress r(`rrc'), cregress r(`crc')"
end

sysuse auto, clear
generate str5 s = "a"
generate z = .
_cr_error "price mpg if foreign > 5"
_cr_error "price z"
_cr_error "make mpg"
_cr_error "price s"
_cr_error "price mpg, vce(nonsense)"
_cr_error "price mpg [pw=gear_ratio], vce(ols)"
_cr_error "price mpg [pw=gear_ratio], vce(hc3)"
_cr_error "price mpg, vce(cluster)"
_cr_error "price mpg, vce(cluster nosuchvar)"
_cr_error "price mpg, robust vce(hc2)"
_cr_error "price mpg, vce(cluster turn nosuchvar)"
_cr_error "price mpg, vce(cluster turn foreign, dfadjust)"
_cr_error "price mpg, vce(cluster turn i.foreign)"
_cr_error "price mpg, vce(cluster turn foreign) beta"
_cr_error "price mpg, vce(cluster turn foreign) dfci dfpvalues"
_cr_error "price mpg, vce(cluster turn foreign) robust hc2"
_cr_error "price mpg, vce(cluster turn) clustertable"
_cr_error "price mpg, cluster(turn foreign)"
_cr_error "price, vce(cluster turn foreign) noconstant"
_cr_error "price mpg [fw=gear_ratio]"
_cr_error "price mpg, vce(cluster rep78) beta"
_cr_error "price mpg, nosuchoption"
_cr_error "price i.make"
_cr_error "i.rep78 mpg"
_cr_error "price mpg in 1"

* the data and the previous estimates survive a refused call
quietly regress price mpg
matrix keep_b = e(b)
tempfile before
quietly save `before'
capture quietly cregress price mpg, vce(nonsense)
capture cf _all using `before'
if !_rc & "`e(cmd)'" == "regress" & mreldif(e(b), keep_b) == 0 test_pass "refused call keeps data and estimates"
else test_fail "refused call keeps data and estimates" "changed"

* refusals regress makes before it estimates keep the previous estimates
* (r(2000) clears them, in both)
generate double fneg = cond(_n < 3, -1, rep78)
generate double wfrac = cond(_n < 3, 1.5, rep78)
foreach spec in "price i.fneg" "price mpg if nosuch > 1" "price mpg if make > 1" ///
    "price mpg in 1/500" "price mpg [aw=nosuch]" "price mpg [aw=make]" ///
    "price mpg [fw=wfrac]" "price i.rep78 [fw=wfrac]" "price L.mpg" ///
    "price mpg weight if price > 1e9" {
    quietly regress price mpg
    capture quietly regress `spec'
    local rrc = _rc
    local rkeep = ("`e(cmd)'" == "regress")
    quietly regress price mpg
    capture quietly cregress `spec'
    local crc = _rc
    local ckeep = ("`e(cmd)'" == "regress")
    if `rrc' & `crc' == `rrc' & `ckeep' == `rkeep' test_pass `"previous estimates after: `spec' (r(`rrc'))"'
    else test_fail `"previous estimates after: `spec'"' "regress r(`rrc') keeps `rkeep', cregress r(`crc') keeps `ckeep'"
}

* a dataset without observations
preserve
quietly drop if 1
foreach spec in "price mpg" "price mpg, vce(robust)" "price mpg, vce(cluster turn)" ///
    "price mpg if mpg < 3" "price i.rep78" "price i.rep78#c.mpg" "price mpg [aw=weight]" ///
    "price mpg [fw=rep78]" "price i.rep78 [fw=rep78]" {
    _cr_error "`spec'"
}
foreach spec in "price mpg, absorb(rep78)" "price mpg, absorb(rep78) vce(cluster turn)" {
    capture quietly areg `spec'
    local rrc = _rc
    capture quietly cregress `spec'
    local crc = _rc
    if `rrc' & `crc' == `rrc' test_pass `"no observations: `spec' (r(`rrc'))"'
    else test_fail `"no observations: `spec'"' "areg r(`rrc'), cregress r(`crc')"
}
restore

* hc2 and hc3 together: regress computes HC2
quietly regress price mpg weight, hc2 hc3
matrix ref_V = e(V)
local ref_vce `e(vce)'
quietly cregress price mpg weight, hc2 hc3
if mreldif(e(V), ref_V) < 1e-12 & "`e(vce)'" == "`ref_vce'" test_pass "hc2 hc3 together"
else test_fail "hc2 hc3 together" "e(vce) `e(vce)'"
* two observations and two parameters: a saturated fit
capture regress price mpg in 1/2
local rrc = _rc
capture cregress price mpg in 1/2
if _rc == `rrc' test_pass "saturated fit"
else test_fail "saturated fit" "rc `=_rc' against `rrc'"

* cregress's own checks
capture cregress price mpg, threads(-1)
if _rc == 198 test_pass "threads() out of range"
else test_fail "threads() out of range" "rc `=_rc'"
capture cregress price mpg, compat(qreg)
if _rc == 198 test_pass "compat() other than regress"
else test_fail "compat() other than regress" "rc `=_rc'"

* The fit's overlap with the e(sample) post (no factor variables, and a
* fit large enough for it): a failure between the plugin's two calls (as
* Break there would be) or in the second leaves no results, the data as they
* were and the plugin ready for the next fit ($CTOOLS_cregress_fault,
* _cregress_async)
clear
set obs 100000
generate double x1 = rnormal()
generate double x2 = rnormal()
generate double x3 = rnormal()
generate double y = 1 + x1 - x2 + rnormal()
local k0 = c(k)
tempfile before_async
quietly save `before_async'
quietly regress y x1 x2 x3
matrix ref_b = e(b)
matrix ref_V = e(V)
foreach fault in between finish post {
    quietly regress y x1
    global CTOOLS_cregress_fault `fault'
    capture quietly cregress y x1 x2 x3
    local crc = _rc
    global CTOOLS_cregress_fault
    capture confirm matrix e(b)
    local noresults = _rc != 0 & "`e(cmd)'" == ""
    local left : all scalars "__cregress_*"
    if "`left'" != "" local noresults 0
    capture cf _all using `before_async'
    local same = !_rc & c(k) == `k0'
    if `crc' & `noresults' & `same' test_pass "overlap: a failure (`fault') leaves no results"
    else test_fail "overlap: a failure (`fault') leaves no results" "rc `crc' results gone `noresults' data same `same'"
    quietly cregress y x1 x2 x3
    quietly count if e(sample)
    if mreldif(e(b), ref_b) < 1e-12 & mreldif(e(V), ref_V) < 1e-12 & r(N) == 100000 {
        test_pass "overlap: the next fit after a failure (`fault')"
    }
    else test_fail "overlap: the next fit after a failure (`fault')" "differs"
}
* a small fit is finished in the first call: the fault hooks never run
sysuse auto, clear
global CTOOLS_cregress_fault between
capture quietly cregress price mpg weight
local crc = _rc
global CTOOLS_cregress_fault
if !`crc' & "`e(cmd)'" == "cregress" test_pass "overlap: a small fit posts as usual"
else test_fail "overlap: a small fit posts as usual" "rc `crc'"

* absorb(): areg's refusals (iweights, the hc2 and hc3 options, depname())
sysuse auto, clear
foreach spec in "price mpg [iw=gear_ratio], absorb(rep78)" "price mpg, absorb(rep78) hc2" ///
    "price mpg, absorb(rep78) hc3" "price mpg, absorb(rep78) depname(foo)" {
    capture quietly areg `spec'
    local rrc = _rc
    capture quietly cregress `spec'
    local crc = _rc
    if `rrc' & `crc' == `rrc' test_pass `"error: `spec' (r(`rrc'))"'
    else test_fail `"error: `spec'"' "areg r(`rrc'), cregress r(`crc')"
}

* options regress and areg refuse
sysuse auto, clear
_cr_error "price mpg, robust vce(cluster rep78)"
_cr_error "price mpg, vce(cluster turn foreign) robust"
foreach spec in "price mpg, absorb()" "price mpg, absorb( )" "price mpg, abs()" ///
    "price mpg, absorb(rep78) robust vce(cluster rep78)" {
    capture quietly areg `spec'
    local rrc = _rc
    capture quietly cregress `spec'
    local crc = _rc
    if `rrc' & `crc' == `rrc' test_pass `"error: `spec' (r(`rrc'))"'
    else test_fail `"error: `spec'"' "areg r(`rrc'), cregress r(`crc')"
}

* no observations: no earlier results stay, also with factor variables
foreach spec in "price i.rep78 if price > 1e9" "price i.rep78 [fw=rep78] if price > 1e9" ///
    "price i.rep78#c.mpg if price > 1e9" {
    foreach c in regress cregress {
        quietly regress price mpg
        capture quietly `c' `spec'
        local s_`c' = "`=_rc' `e(cmd)'"
    }
    if "`s_regress'" == "2000 " & "`s_cregress'" == "`s_regress'" test_pass "no observations: `spec'"
    else test_fail "no observations: `spec'" "`s_cregress' against `s_regress'"
}

print_summary "cregress errors"
global CTOOLS_TEST_COMPLETE "checks"
