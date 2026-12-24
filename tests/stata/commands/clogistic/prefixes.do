* clogistic under by:, bootstrap, jackknife, svy, mi estimate, stepwise and
* nestreg, and with vce(bootstrap) and vce(jackknife), against logit.
do tests/stata/lib/validate_setup.do
do tests/stata/lib/binary_helpers.do
set seed 20261222

clear
set obs 3000
generate double x1 = rnormal()
generate double x2 = rnormal()
generate double x3 = rnormal()
generate int g = runiformint(1, 4)
generate int psu = runiformint(1, 60)
generate int strat = 1 + (psu > 30)
generate double pw = 0.5 + runiform()
generate byte y = runiform() < invlogit(-0.2 + 0.6 * x1 - 0.5 * x2 + 0.1 * g)

* compares e(b) and e(V) (and e(N)) of a prefixed logit and clogistic
capture program drop _pfx_same
program define _pfx_same
    args name ref cand
    global ASE_DIFFS
    capture quietly `ref'
    if _rc {
        test_fail "`name'" "reference r(`=_rc')"
        exit
    }
    matrix _pr_b = e(b)
    matrix _pr_V = e(V)
    local n = e(N)
    capture quietly `cand'
    if _rc {
        test_fail "`name'" "ctools r(`=_rc')"
        exit
    }
    matrix _pc_b = e(b)
    matrix _pc_V = e(V)
    if e(N) != `n' global ASE_DIFFS $ASE_DIFFS e(N)
    _ase_names _pr_b _pc_b b
    _ase_matrix _pr_b _pc_b $DEFAULT_SIGFIGS b
    _ase_matrix _pr_V _pc_V $DEFAULT_SIGFIGS V cancel
    _ase_report "`name'"
end

sort g
_pfx_same "by: (last group)" "by g: logit y x1 x2" "by g: clogistic y x1 x2"
_pfx_same "by: with if" "by g: logit y x1 x2 if x3 > -1, vce(robust)" "by g: clogistic y x1 x2 if x3 > -1, vce(robust)"
_pfx_same "bootstrap prefix" "bootstrap, reps(25) seed(11) nodots: logit y x1 x2" ///
    "bootstrap, reps(25) seed(11) nodots: clogistic y x1 x2"
_pfx_same "vce(bootstrap)" "logit y x1 x2, vce(bootstrap, reps(25) seed(12) nodots)" ///
    "clogistic y x1 x2, vce(bootstrap, reps(25) seed(12) nodots)"
_pfx_same "vce(bootstrap) with clusters" "logit y x1 x2, vce(bootstrap, reps(20) seed(13) cluster(psu) nodots)" ///
    "clogistic y x1 x2, vce(bootstrap, reps(20) seed(13) cluster(psu) nodots)"
_pfx_same "jackknife prefix" "jackknife, nodots: logit y x1 x2 in 1/400" ///
    "jackknife, nodots: clogistic y x1 x2 in 1/400"
_pfx_same "vce(jackknife)" "logit y x1 x2 in 1/400, vce(jackknife, nodots)" ///
    "clogistic y x1 x2 in 1/400, vce(jackknife, nodots)"
svyset psu [pw=pw], strata(strat)
_pfx_same "svy:" "svy: logit y x1 x2" "svy: clogistic y x1 x2"
_pfx_same "svy: subpop" "svy, subpop(if g > 1): logit y x1 x2" "svy, subpop(if g > 1): clogistic y x1 x2"
_pfx_same "stepwise" "stepwise, pr(0.2): logit y x1 x2 x3" "stepwise, pr(0.2): clogistic y x1 x2 x3"
_pfx_same "nestreg" "nestreg, quietly: logit y (x1) (x2 x3)" "nestreg, quietly: clogistic y (x1) (x2 x3)"
preserve
generate double x1m = x1
replace x1m = . if runiform() < 0.1
mi set wide
mi register imputed x1m
mi impute regress x1m x2 x3 y, add(3) rseed(14)
_pfx_same "mi estimate" "mi estimate: logit y x1m x2" "mi estimate: clogistic y x1m x2"
restore
* an if that names e() under by:, also where logit runs; e(cmdline) as typed
foreach o in "" ", difficult" {
    foreach c in logit clogistic {
        quietly regress x3 x1 if x2 > 0
        capture quietly by g: `c' y x1 x2 if !e(sample)`o'
        local rc_`c' = _rc
        local n_`c' = e(N)
        local cl_`c' = subinstr(subinstr(`"`e(cmdline)'"', " ", "", .), "clogistic", "logit", 1)
        matrix b_`c' = e(b)
    }
    if !`rc_logit' & !`rc_clogistic' & `n_logit' == `n_clogistic' & `"`cl_logit'"' == `"`cl_clogistic'"' & ///
        mreldif(b_logit, b_clogistic) < 1e-7 test_pass "by: with if !e(sample)`o'"
    else test_fail "by: with if !e(sample)`o'" "r(`rc_logit') `n_logit' `cl_logit', r(`rc_clogistic') `n_clogistic' `cl_clogistic'"
}
* the bootstrap posts logit's e(cmd), as logit's prefix run does
quietly clogistic y x1 x2, vce(bootstrap, reps(5) seed(15) nodots)
local c `e(cmd)'
quietly logit y x1 x2, vce(bootstrap, reps(5) seed(15) nodots)
if "`c'" == "`e(cmd)'" test_pass "vce(bootstrap) e(cmd)"
else test_fail "vce(bootstrap) e(cmd)" "`c' against `e(cmd)'"

print_summary "clogistic prefixes"
global CTOOLS_TEST_COMPLETE "checks"
