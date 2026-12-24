* cregress with absorb(): one variable against areg (coefficients, covariances,
* the stored scalars, the test of the absorbed indicators and predictions),
* more than one against creghdfe, which estimates them.
do tests/stata/lib/validate_setup.do
set seed 20261215

* _cr_areg <arguments> [if] [weight], absorb() testname() [opts()]: areg and
* cregress with the same options
capture program drop _cr_areg
program define _cr_areg
    syntax anything(equalok) [if] [in] [aw fw pw], Absorb(varname) TESTname(string) [opts(string)]
    if "`weight'" != "" local wgt [`weight'`exp']
    local names N df_m df_r F r2 r2_a rmse mss rss tss ll ll_0 rank N_clust df_a k_absorb ///
        F_absorb p_absorb p
    global ASE_DIFFS
    tempvar s_ref s_cand
    _ase_fit ref "`names'" "`testname'" : areg `anything' `if' `in' `wgt', absorb(`absorb') `opts'
    if `failed' exit
    local ref_has = ("`e(V_modelbased)'" == "matrix")
    if `ref_has' matrix ref_Vmb = e(V_modelbased)
    foreach mac in vce vcetype clustvar depvar wtype absvar title footnote predict {
        local ref_`mac' `"`e(`mac')'"'
    }
    quietly generate byte `s_ref' = e(sample)
    foreach p in xb d xbd residuals stdp {
        tempvar ref_`p'
        quietly predict double `ref_`p'', `p'
    }
    _ase_fit cand "`names'" "`testname'" : cregress `anything' `if' `in' `wgt', absorb(`absorb') `opts'
    if `failed' exit
    if "`e(cmd)'" != "cregress" global ASE_DIFFS $ASE_DIFFS e(cmd)=`e(cmd)'
    local has = ("`e(V_modelbased)'" == "matrix")
    if `has' != `ref_has' global ASE_DIFFS $ASE_DIFFS e(V_modelbased):presence
    else if `has' {
        matrix cand_Vmb = e(V_modelbased)
        _ase_matrix ref_Vmb cand_Vmb $DEFAULT_SIGFIGS V_modelbased cancel
    }
    foreach mac in vce vcetype clustvar depvar wtype absvar title footnote predict {
        if `"`ref_`mac''"' != `"`e(`mac')'"' global ASE_DIFFS $ASE_DIFFS e(`mac'):`ref_`mac''|`e(`mac')'
    }
    quietly generate byte `s_cand' = e(sample)
    quietly count if `s_ref' != `s_cand'
    if r(N) global ASE_DIFFS $ASE_DIFFS e(sample):`r(N)'
    foreach p in xb d xbd residuals stdp {
        tempvar cand_`p'
        quietly predict double `cand_`p'', `p'
        quietly count if reldif(`ref_`p'', `cand_`p'') > 1e-7 & !missing(`ref_`p'')
        if r(N) global ASE_DIFFS $ASE_DIFFS predict_`p':`r(N)'
        quietly count if missing(`ref_`p'') != missing(`cand_`p'')
        if r(N) global ASE_DIFFS $ASE_DIFFS predict_`p'_missing:`r(N)'
    }
    _ase_scalars ref cand, minsf($DEFAULT_SIGFIGS) both exact(N df_m df_r rank N_clust df_a k_absorb) ///
        sigfigs(F rmse mss rss tss ll ll_0 F_absorb p_absorb p) cancel(r2 r2_a)
    _ase_matrix ref_b cand_b $DEFAULT_SIGFIGS b
    _ase_matrix ref_V cand_V $DEFAULT_SIGFIGS V cancel
    _ase_names ref_b cand_b b
    _ase_names ref_V cand_V V
    _ase_report `"`testname'"'
end

sysuse auto, clear
generate long make_id = _n
foreach w in "" "[aw=trunk]" "[fw=rep78]" "[pw=gear_ratio]" {
    foreach v in "" "vce(robust)" "vce(cluster rep78)" "vce(cluster foreign)" {
        if strpos("`w'", "pw") & "`v'" == "" continue
        _cr_areg price mpg weight `w', absorb(rep78) opts(`v') testname("areg `w' `v'")
    }
}
_cr_areg price mpg weight, absorb(rep78) opts(noabsorbtest) testname("noabsorbtest")
_cr_areg price mpg weight i.foreign, absorb(rep78) testname("factor variable")
_cr_areg price mpg weight, absorb(foreign) opts(vce(cluster rep78)) testname("two groups, five clusters")
* a regressor constant within groups is omitted
bysort rep78: generate double gmean = sum(mpg) / _n
by rep78: replace gmean = gmean[_N]
_cr_areg price mpg weight gmean, absorb(rep78) testname("regressor constant within groups")
_cr_areg price, absorb(rep78) testname("no regressors")
* string absorbed and cluster variables
generate str10 srep = "r" + string(rep78)
_cr_areg price mpg weight if !missing(rep78), absorb(rep78) opts(vce(cluster srep)) testname("string cluster")

* larger panel: many groups, clusters across groups
clear
set obs 6000
generate long firm = ceil(_n / 15)
generate long region = mod(firm, 37)
generate double w = 0.5 + runiform()
generate double x1 = rnormal() + firm / 400
generate double x2 = rnormal()
generate double y = 1 + x1 - 2 * x2 + firm / 100 + rnormal()
foreach v in "" "vce(robust)" "vce(cluster firm)" "vce(cluster region)" {
    _cr_areg y x1 x2 [aw=w], absorb(firm) opts(`v') testname("panel `v'")
}

* hc2 and hc3 with absorb() are areg's own fits
sysuse auto, clear
quietly areg price mpg weight, absorb(rep78) vce(hc2)
matrix ref_V = e(V)
quietly cregress price mpg weight, absorb(rep78) vce(hc2)
if mreldif(e(V), ref_V) < 1e-12 & "`e(cmd)'" == "areg" test_pass "absorb() with vce(hc2) runs areg"
else test_fail "absorb() with vce(hc2) runs areg" "e(cmd) `e(cmd)'"

* more than one absorbed variable: creghdfe's estimates
sysuse auto, clear
quietly creghdfe price mpg weight, absorb(rep78 foreign) vce(cluster rep78)
matrix ref_b = e(b)
matrix ref_V = e(V)
quietly cregress price mpg weight, absorb(rep78 foreign) vce(cluster rep78)
if mreldif(e(b), ref_b) == 0 & mreldif(e(V), ref_V) == 0 & "`e(cmd)'" == "creghdfe" {
    test_pass "two absorbed variables run creghdfe"
}
else test_fail "two absorbed variables run creghdfe" "e(cmd) `e(cmd)'"
quietly creghdfe price mpg weight, absorb(rep78#foreign)
matrix ref_b = e(b)
quietly cregress price mpg weight, absorb(rep78#foreign)
if mreldif(e(b), ref_b) == 0 & "`e(cmd)'" == "creghdfe" test_pass "an interaction runs creghdfe"
else test_fail "an interaction runs creghdfe" "e(cmd) `e(cmd)'"

* options areg does not have
foreach o in noconstant hascons beta mse1 {
    capture cregress price mpg weight, absorb(rep78) `o'
    if _rc == 198 test_pass "absorb() refuses `o'"
    else test_fail "absorb() refuses `o'" "rc `=_rc'"
}

* the later of collinear regressors is omitted, whatever their variances
clear
set seed 4
quietly set obs 400
generate id = mod(_n, 12)
generate double p = rnormal()
generate double q = rnormal()
generate double r = 2 * p - 5 * q
generate double y = p - q + id / 3 + rnormal()
generate double w = 1 + mod(_n, 3)
foreach o in "p q r" "r p q" "q r p" {
    foreach v in "" "vce(cluster id)" {
        foreach c in areg cregress {
            quietly `c' y `o' [aw=w], absorb(id) `v'
            matrix b_`c' = e(b)
            matrix V_`c' = e(V)
            local n_`c' : colnames e(b)
        }
        if "`n_cregress'" == "`n_areg'" & mreldif(b_cregress, b_areg) < 1e-9 & ///
            mreldif(V_cregress, V_areg) < 1e-9 test_pass "collinear `o' `v'"
        else test_fail "collinear `o' `v'" "`n_cregress' against `n_areg'"
    }
}

* the weighted base level of ib(freq).
generate g = cond(_n <= 200, 1, cond(_n <= 300, 2, 3))
quietly replace w = cond(g == 3, 9, 1)
foreach c in areg cregress {
    quietly `c' y ib(freq).g p [aw=w], absorb(id)
    matrix b_`c' = e(b)
    local n_`c' : colnames e(b)
}
if "`n_cregress'" == "`n_areg'" & mreldif(b_cregress, b_areg) < 1e-9 test_pass "ib(freq). with weights"
else test_fail "ib(freq). with weights" "`n_cregress' against `n_areg'"

print_summary "cregress absorb"
global CTOOLS_TEST_COMPLETE "checks"
