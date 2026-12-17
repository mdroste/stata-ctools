* After clogistic, Stata's logit postestimation reads the results as its
* own (e(cmd) is logit): predict, margins, estat, lroc, lsens, test,
* lincom, nlcom, suest, estimates and replay give what they give after logit.
do tests/stata/lib/validate_setup.do
do tests/stata/lib/binary_helpers.do
set seed 20261218

sysuse auto, clear
generate byte d = foreign & mpg > 25
local m1 "foreign mpg weight"
local m2 "foreign mpg weight i.rep78"
local m3 "foreign mpg weight [fw=rep78], vce(robust)"
local m4 "foreign mpg weight d, vce(cluster rep78)"
local m5 "foreign mpg weight i.rep78 [pw=gear_ratio]"

* predict
foreach m in m1 m2 m3 m4 m5 {
    foreach p in "pr" "xb" "stdp" "score" "pr asif" "xb rules" "pr nooffset" {
        _bin_predict logit "``m''" "`p'" "predict `p' after ``m''"
    }
}
foreach m in m1 m2 m4 {
    foreach p in "deviance" "dx2" "ddeviance" "rstandard" "dbeta" "hat" "number" "residuals" {
        _bin_predict logit "``m''" "`p'" "predict `p' after ``m''"
    }
}
_bin_predict logit "`m1'" "pr" "predict out of sample" "if foreign"
generate double off = 0.1 * headroom
_bin_predict logit "foreign mpg, offset(off)" "xb" "predict xb with an offset"
_bin_predict logit "foreign mpg, offset(off)" "pr nooffset" "predict nooffset"

* margins
foreach m in m1 m2 m3 m5 {
    _bin_post logit "``m''" "margins" "" "b V" "margins after ``m''"
    _bin_post logit "``m''" "margins, dydx(*)" "" "b V" "margins dydx after ``m''"
    _bin_post logit "``m''" "margins, at(mpg=(15 25 35))" "" "b V" "margins at after ``m''"
    _bin_post logit "``m''" "margins, predict(xb)" "" "b V" "margins xb after ``m''"
}
_bin_post logit "`m2'" "margins rep78" "" "b V" "margins by factor level"
_bin_post logit "`m2'" "margins, dydx(rep78)" "" "b V" "margins dydx of a factor"
_bin_post logit "`m1'" "margins, dydx(mpg) atmeans" "" "b V" "margins atmeans"

* estat, lroc, lsens
foreach m in m1 m2 m4 {
    _bin_post logit "``m''" "estat classification" "P_corr P_p1 P_n0 P_p0 P_n1 P_1p P_0n P_0p P_1n" "ctable" "estat classification after ``m''"
    _bin_post logit "``m''" "estat classification, cutoff(0.3)" "P_corr P_p1" "ctable" "estat classification cutoff after ``m''"
    _bin_post logit "``m''" "estat gof" "N m df chi2 p" "" "estat gof after ``m''"
    _bin_post logit "``m''" "estat gof, group(5)" "N g df chi2 p" "" "estat gof group after ``m''"
    _bin_post logit "``m''" "estat ic" "" "S" "estat ic after ``m''"
    _bin_post logit "``m''" "estat summarize" "" "stats" "estat summarize after ``m''"
    _bin_post logit "``m''" "estat auc" "N area" "" "estat auc after ``m''"
    _bin_post logit "``m''" "lroc, nograph" "N area" "" "lroc after ``m''"
    _bin_post logit "``m''" "estat vce" "" "V" "estat vce after ``m''"
}
_bin_post logit "`m3'" "estat classification" "P_corr" "ctable" "estat classification with fweights"
_bin_post logit "`m5'" "estat gof" "N" "" "estat gof with pweights (refused as after logit)"
foreach pass in ref cand {
    capture drop _ls_`pass'_*
    if "`pass'" == "ref" quietly logit `m2'
    else quietly clogistic `m2'
    quietly lsens, nograph genprob(_ls_`pass'_p) gensens(_ls_`pass'_s) genspec(_ls_`pass'_c)
}
* (lsens stores its curve in its own row order, which ties in the fitted
* probabilities decide: the curves are compared as sorted values)
foreach v in p s c {
    mata: st_local("bad", strofreal(_bin_sorted_differ("_ls_ref_`v'", "_ls_cand_`v'")))
    if `bad' test_fail "lsens curve `v'" "values differ"
    else test_pass "lsens curve `v'"
}

* tests and combinations
_bin_post logit "`m2'" "test mpg weight" "chi2 df p" "" "test"
_bin_post logit "`m2'" "test 3.rep78 = 4.rep78" "chi2 df p" "" "test of factor levels"
_bin_post logit "`m1'" "lincom mpg + 100*weight" "estimate se z p" "" "lincom"
_bin_post logit "`m1'" "lincom mpg, or" "estimate se" "" "lincom, or"
_bin_post logit "`m1'" "nlcom exp(_b[mpg])" "" "b V" "nlcom"
_bin_post logit "`m1'" "testnl _b[mpg] * _b[weight] = 0" "chi2 df p" "" "testnl"

* estimates store, restore and replay; suest
quietly clogistic `m1'
matrix keep_b = e(b)
estimates store c1
quietly clogistic foreign price trunk
estimates store c2
* (suest names its equations after the stored results: the same names)
quietly clogistic `m1'
estimates store s1
quietly clogistic foreign price trunk
estimates store s2
quietly suest s1 s2
matrix cand_b = e(b)
matrix cand_V = e(V)
estimates restore c1
capture assert mreldif(e(b), keep_b) == 0 & "`e(cmd)'" == "logit" & "`e(ctools_cmd)'" == "clogistic"
if !_rc test_pass "estimates store and restore"
else test_fail "estimates store and restore" "results differ"
capture noisily estimates replay c1
if !_rc test_pass "estimates replay"
else test_fail "estimates replay" "rc `=_rc'"
foreach r in "clogistic" "clogistic, or" "clogistic, level(90)" "logit" "logit, or" "clogistic, nocoef" {
    capture quietly `r'
    if !_rc test_pass "replay: `r'"
    else test_fail "replay: `r'" "rc `=_rc'"
}
quietly logit `m1'
estimates store s1
quietly logit foreign price trunk
estimates store s2
quietly suest s1 s2
matrix ref_b = e(b)
matrix ref_V = e(V)
global ASE_DIFFS
_ase_names ref_b cand_b b
_ase_matrix ref_b cand_b $DEFAULT_SIGFIGS b
_ase_matrix ref_V cand_V $DEFAULT_SIGFIGS V cancel
_ase_report "suest of two clogistic fits"

* replay after a different estimator is refused, as by logit
quietly regress price mpg
capture clogistic
local c = _rc
capture logit
if `c' == _rc & `c' == 301 test_pass "replay after regress refused (r(301))"
else test_fail "replay after regress refused" "rc `c' and `=_rc'"

print_summary "clogistic postestimation"
global CTOOLS_TEST_COMPLETE "checks"
