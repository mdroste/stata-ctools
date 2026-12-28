* After cregress: predict, estat, margins, test and stored estimates give
* what they give after regress; replay keeps the results.
do tests/stata/lib/validate_setup.do
set seed 20261217

* _cr_predict "<model>": every predict statistic after regress and cregress
capture program drop _cr_predict
program define _cr_predict
    args model
    local stats xb residuals stdp hat cooksd rstandard rstudent stdf stdr dfits welsch ///
        covratio "pr(4000,6000)" "e(4000,6000)" "ystar(4000,.)" score "dfbeta(mpg)" ///
        leverage "xb nooffset"
    quietly regress `model'
    local i 0
    foreach s of local stats {
        local ++i
        capture quietly predict double ref`i', `s'
        local rrc`i' = _rc
    }
    quietly cregress `model'
    local i 0
    local bad
    foreach s of local stats {
        local ++i
        capture quietly predict double cand`i', `s'
        if _rc != `rrc`i'' local bad `bad' `s'(rc)
        else if !_rc {
            * relative to the prediction, or to the largest one (stdp of a
            * rank-1 covariance cancels to rounding level in places)
            quietly summarize ref`i', meanonly
            local scale = max(abs(r(min)), abs(r(max)))
            quietly count if (reldif(ref`i', cand`i') > 1e-7 & ///
                abs(ref`i' - cand`i') > 1e-9 * `scale') | missing(ref`i') != missing(cand`i')
            if r(N) local bad `bad' `s'
        }
        capture drop ref`i' cand`i'
    }
    if "`bad'" == "" test_pass "predict after: `model'"
    else test_fail "predict after: `model'" "`bad'"
end

sysuse auto, clear
_cr_predict "price mpg weight foreign"
_cr_predict "price mpg weight foreign, robust"
_cr_predict "price mpg weight foreign [aw=trunk]"
_cr_predict "price mpg weight i.rep78 [fw=rep78], vce(cluster foreign)"
_cr_predict "price mpg weight, noconstant"
* predict leaves cregress's results in place
quietly cregress price mpg weight foreign [aw=trunk]
matrix keep_b = e(b)
quietly predict double h, hat
if "`e(cmd)'" == "cregress" & mreldif(e(b), keep_b) == 0 & "`e(wtype)'" == "aweight" {
    test_pass "predict hat keeps the estimates"
}
else test_fail "predict hat keeps the estimates" "e(cmd) `e(cmd)'"
drop h

* Compare a named return matrix before another r-class command can
* replace it. Check the stripes and the missing cells as well as values.
capture program drop _cr_estat_matrix
program define _cr_estat_matrix
    args key ref
    local available : r(matrices)
    if !`: list key in available' exit 111
    tempname cand
    matrix `cand' = r(`key')
    if "`: rowfullnames `ref''" != "`: rowfullnames `cand''" | ///
        "`: colfullnames `ref''" != "`: colfullnames `cand''" exit 9
    mata: st_local("diff", strofreal(any((st_matrix("`cand'"):>=.) :!= (st_matrix("`ref'"):>=.))))
    if `diff' | mreldif(`ref',`cand') > 1e-9 exit 9
end

* estat: regress's subcommands and the general ones
foreach sub in "hettest" "hettest, rhs fstat" "imtest" "imtest, white" "ovtest" "szroeter, rhs" ///
    "vif" "esize" "ic" "summarize" {
    quietly regress price mpg weight foreign
    capture quietly estat `sub'
    local rrc = _rc
    if `rrc' {
        test_fail "estat `sub'" "regress reference failed, r(`rrc')"
        continue
    }
    local rnames : r(scalars)
    foreach n of local rnames {
        local r_`n' = r(`n')
    }
    local matrices : r(matrices)
    local layout PT
    local matrices : list matrices - layout
    foreach n of local matrices {
        matrix ref_`n' = r(`n')
    }
    quietly cregress price mpg weight foreign
    capture quietly estat `sub'
    local bad
    if _rc local bad rc=`=_rc'
    else {
        local cnames : r(scalars)
        if "`rnames'`matrices'" == "" local bad no_results
        if "`sub'" == "hettest" & missing(r(chi2),r(df),r(p)) local bad missing_hettest
        * (r(PT_*): the display table's layout, not a statistic)
        foreach n of local rnames {
            if substr("`n'", 1, 3) == "PT_" continue
            if !`: list n in cnames' | reldif(`r_`n'', r(`n')) > 1e-9 local bad `bad' r(`n')
        }
        foreach n of local matrices {
            capture _cr_estat_matrix `n' ref_`n'
            if _rc local bad `bad' r(`n')
        }
    }
    if "`e(cmd)'" != "cregress" local bad `bad' e(cmd)
    if "`bad'" == "" test_pass "estat `sub'"
    else test_fail "estat `sub'" "`bad'"
}

capture noisily {
    quietly cregress price mpg weight foreign
    quietly estat ic
    matrix expected_ic = r(S)
    _cr_estat_matrix S expected_ic
    matrix expected_ic[1,1] = expected_ic[1,1]+1
    capture _cr_estat_matrix S expected_ic
    assert _rc == 9
    quietly summarize weight, meanonly
    capture _cr_estat_matrix S expected_ic
    assert _rc == 111
}
if _rc test_fail "estat rejects a changed or absent return matrix" "r(`=_rc')"
else test_pass "estat rejects a changed or absent return matrix"

* margins and tests
foreach m in ", dydx(*)" ", at(mpg=(20 30))" "rep78" ", dydx(mpg) over(foreign)" {
    quietly regress price mpg weight i.rep78 foreign
    quietly margins `m'
    matrix ref_b = r(b)
    matrix ref_V = r(V)
    quietly cregress price mpg weight i.rep78 foreign
    quietly margins `m'
    if mreldif(r(b), ref_b) < 1e-9 & mreldif(r(V), ref_V) < 1e-9 test_pass "margins `m'"
    else test_fail "margins `m'" "r(b) or r(V) differ"
}
* every observation in the sample, an interaction with empty cells
generate byte grp = cond(foreign, 1 + (mpg > 25), 3)
foreach m in "foreign" ", dydx(*)" "foreign#grp" {
    quietly regress price mpg i.foreign#i.grp
    quietly margins `m'
    matrix ref_b = r(b)
    matrix ref_V = r(V)
    quietly cregress price mpg i.foreign#i.grp
    quietly margins `m'
    if mreldif(r(b), ref_b) < 1e-9 & mreldif(r(V), ref_V) < 1e-9 test_pass "margins `m', full sample"
    else test_fail "margins `m', full sample" "r(b) or r(V) differ"
}
quietly regress price mpg weight foreign, vce(cluster rep78)
quietly test mpg weight
local ref_F = r(F)
local ref_df_r = r(df_r)
quietly lincom mpg + weight
local ref_se = r(se)
quietly cregress price mpg weight foreign, vce(cluster rep78)
quietly test mpg weight
local F = r(F)
local df_r = r(df_r)
quietly lincom mpg + weight
if reldif(`F', `ref_F') < 1e-9 & `df_r' == `ref_df_r' & reldif(r(se), `ref_se') < 1e-9 {
    test_pass "test and lincom"
}
else test_fail "test and lincom" "F `F' against `ref_F'"

* stored estimates, replay, and replay with other results active
quietly cregress price mpg weight foreign
matrix keep_b = e(b)
estimates store cr
quietly regress price mpg
estimates restore cr
quietly cregress, level(90)
if "`e(cmd)'" == "cregress" & mreldif(e(b), keep_b) == 0 test_pass "estimates restore and replay"
else test_fail "estimates restore and replay" "e(cmd) `e(cmd)'"
quietly regress price mpg
capture cregress
if _rc == 301 test_pass "replay after other estimates: r(301)"
else test_fail "replay after other estimates: r(301)" "rc `=_rc'"

* suest treats only results named regress as linear regressions: it
* refuses cregress's (a documented difference; use regress for suest)
quietly cregress price mpg weight
estimates store a
quietly cregress price mpg weight foreign
estimates store b
capture quietly suest a b
if _rc test_pass "suest refuses cregress results"
else test_fail "suest refuses cregress results" "accepted"

* predict with no statistic: x*e(b) on the current data, as regress, also
* after a regressor changed and out of sample
sysuse auto, clear
quietly regress price mpg weight
quietly replace mpg = mpg + 10
quietly predict double ref_d
quietly replace mpg = mpg - 10
quietly cregress price mpg weight
quietly replace mpg = mpg + 10
quietly predict double cand_d
quietly predict double cand_xb, xb
local lbl : variable label cand_d
quietly count if reldif(ref_d, cand_d) > 1e-9 | reldif(cand_d, cand_xb) > 1e-12
if r(N) == 0 & "`lbl'" == "Fitted values" test_pass "predict default: xb on changed data"
else test_fail "predict default: xb on changed data" "`r(N)' rows differ, label `lbl'"
sysuse auto, clear
quietly cregress price mpg weight
sysuse auto, clear
capture quietly predict double cand_o
local crc = _rc
if !`crc' {
    quietly predict double cand_ox, xb
    quietly count if reldif(cand_ox, cand_o) > 1e-12
    if r(N) == 0 test_pass "predict default: out of sample"
    else test_fail "predict default: out of sample" "`r(N)' rows differ"
}
else test_fail "predict default: out of sample" "rc `crc'"

* replay of results routed to regress and areg
sysuse auto, clear
foreach spec in "price mpg, compat(regress)" "price mpg, absorb(rep78) vce(hc2)" {
    quietly cregress `spec'
    capture quietly cregress
    if !_rc test_pass "replay after cregress `spec'"
    else test_fail "replay after cregress `spec'" "rc `=_rc'"
}
quietly regress price mpg
capture quietly cregress
if _rc == 301 test_pass "replay after regress itself: r(301)"
else test_fail "replay after regress itself: r(301)" "rc `=_rc'"

* estat's time-series subcommands, as after regress
clear
set obs 60
generate t = _n
tsset t
generate x = rnormal()
generate y = x + rnormal()
quietly replace y = y + 0.5 * L.y if t > 1
foreach sub in dwatson durbinalt bgodfrey archlm {
    quietly regress y x
    capture quietly estat `sub'
    local rrc = _rc
    local ref_v = cond("`sub'" == "dwatson", r(dw), .)
    if "`sub'" == "bgodfrey" matrix ref_m = r(chi2)
    quietly cregress y x
    capture quietly estat `sub'
    local crc = _rc
    local cand_v = cond("`sub'" == "dwatson", r(dw), .)
    local ok = (`crc' == `rrc') & reldif(`ref_v', `cand_v') < 1e-9
    if "`sub'" == "bgodfrey" & !`crc' local ok = `ok' & mreldif(r(chi2), ref_m) < 1e-9
    if `ok' & !`crc' test_pass "estat `sub'"
    else test_fail "estat `sub'" "rc `crc' against `rrc'"
}

* margins, vce(unconditional) uses the scores
sysuse auto, clear
foreach s in "[pw=gear_ratio]|" "|vce(robust)" "|vce(cluster rep78)" {
    gettoken w v : s, parse("|")
    if "`w'" == "|" local w
    else gettoken bar v : v, parse("|")
    foreach c in regress cregress {
        quietly `c' price c.mpg##i.foreign weight `w', `v'
        capture quietly margins, dydx(mpg) at(weight = 3000) vce(unconditional)
        local rc_`c' = _rc
        if !_rc matrix M_`c' = r(V)
    }
    local ok = !`rc_regress' & !`rc_cregress'
    if `ok' local ok = mreldif(M_cregress, M_regress) < 1e-9
    if `ok' test_pass "margins, vce(unconditional) `s'"
    else test_fail "margins, vce(unconditional) `s'" "rc `rc_cregress' against `rc_regress'"
}

* predict leaves r(table), as after regress; estat returns its results
sysuse auto, clear
quietly cregress price mpg
matrix keep_t = r(table)
quietly predict double xb_r
capture matrix now_t = r(table)
if !_rc & mreldif(now_t, keep_t) == 0 test_pass "predict leaves r(table)"
else test_fail "predict leaves r(table)" "gone"
quietly estat vif
if "`r(name_1)'" == "mpg" & !missing(r(vif_1)) test_pass "estat vif returns r()"
else test_fail "estat vif returns r()" "missing"

print_summary "cregress postestimation"
global CTOOLS_TEST_COMPLETE "checks"
