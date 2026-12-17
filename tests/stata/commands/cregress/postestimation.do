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

* estat: regress's subcommands and the general ones
local subs "hettest" "hettest, rhs fstat" "imtest" "imtest, white" "ovtest" "szroeter, rhs" ///
    "vif" "esize" "ic" "summarize"
foreach sub of local subs {
    quietly regress price mpg weight foreign
    capture quietly estat `sub'
    local rrc = _rc
    local rnames : r(scalars)
    foreach n of local rnames {
        local r_`n' = r(`n')
    }
    quietly cregress price mpg weight foreign
    capture quietly estat `sub'
    local bad
    if _rc != `rrc' local bad rc=`=_rc'
    else {
        * (r(PT_*): the display table's layout, not a statistic)
        foreach n of local rnames {
            if substr("`n'", 1, 3) == "PT_" continue
            if reldif(`r_`n'', r(`n')) > 1e-9 local bad `bad' r(`n')
        }
    }
    if "`e(cmd)'" != "cregress" local bad `bad' e(cmd)
    if "`bad'" == "" test_pass "estat `sub'"
    else test_fail "estat `sub'" "`bad'"
}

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

print_summary "cregress postestimation"
global CTOOLS_TEST_COMPLETE "checks"
