* cprobit under by:, bootstrap, jackknife, svy, mi estimate, stepwise and
* nestreg, and with vce(bootstrap) and vce(jackknife), against probit.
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
generate byte y = runiform() < normal(-0.2 + 0.6 * x1 - 0.5 * x2 + 0.1 * g)

* compares e(b) and e(V) (and e(N)) of a prefixed probit and cprobit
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
_pfx_same "by: (last group)" "by g: probit y x1 x2" "by g: cprobit y x1 x2"
_pfx_same "by: with if" "by g: probit y x1 x2 if x3 > -1, vce(robust)" "by g: cprobit y x1 x2 if x3 > -1, vce(robust)"
_pfx_same "bootstrap prefix" "bootstrap, reps(25) seed(11) nodots: probit y x1 x2" ///
    "bootstrap, reps(25) seed(11) nodots: cprobit y x1 x2"
_pfx_same "vce(bootstrap)" "probit y x1 x2, vce(bootstrap, reps(25) seed(12) nodots)" ///
    "cprobit y x1 x2, vce(bootstrap, reps(25) seed(12) nodots)"
_pfx_same "vce(bootstrap) with clusters" "probit y x1 x2, vce(bootstrap, reps(20) seed(13) cluster(psu) nodots)" ///
    "cprobit y x1 x2, vce(bootstrap, reps(20) seed(13) cluster(psu) nodots)"
_pfx_same "jackknife prefix" "jackknife, nodots: probit y x1 x2 in 1/400" ///
    "jackknife, nodots: cprobit y x1 x2 in 1/400"
_pfx_same "vce(jackknife)" "probit y x1 x2 in 1/400, vce(jackknife, nodots)" ///
    "cprobit y x1 x2 in 1/400, vce(jackknife, nodots)"
svyset psu [pw=pw], strata(strat)
_pfx_same "svy:" "svy: probit y x1 x2" "svy: cprobit y x1 x2"
_pfx_same "svy: subpop" "svy, subpop(if g > 1): probit y x1 x2" "svy, subpop(if g > 1): cprobit y x1 x2"
_pfx_same "stepwise" "stepwise, pr(0.2): probit y x1 x2 x3" "stepwise, pr(0.2): cprobit y x1 x2 x3"
_pfx_same "nestreg" "nestreg, quietly: probit y (x1) (x2 x3)" "nestreg, quietly: cprobit y (x1) (x2 x3)"
preserve
generate double x1m = x1
replace x1m = . if runiform() < 0.1
mi set wide
mi register imputed x1m
mi impute regress x1m x2 x3 y, add(3) rseed(14)
_pfx_same "mi estimate" "mi estimate: probit y x1m x2" "mi estimate: cprobit y x1m x2"
restore
* an if that names e() under by:, also where probit runs; e(cmdline) as typed
foreach o in "" ", difficult" {
    foreach c in probit cprobit {
        quietly regress x3 x1 if x2 > 0
        capture quietly by g: `c' y x1 x2 if !e(sample)`o'
        local rc_`c' = _rc
        local n_`c' = e(N)
        local cl_`c' = subinstr(subinstr(`"`e(cmdline)'"', " ", "", .), "cprobit", "probit", 1)
        matrix b_`c' = e(b)
    }
    if !`rc_probit' & !`rc_cprobit' & `n_probit' == `n_cprobit' & `"`cl_probit'"' == `"`cl_cprobit'"' & ///
        mreldif(b_probit, b_cprobit) < 1e-7 test_pass "by: with if !e(sample)`o'"
    else test_fail "by: with if !e(sample)`o'" "r(`rc_probit') `n_probit' `cl_probit', r(`rc_cprobit') `n_cprobit' `cl_cprobit'"
}
* the bootstrap posts probit's e(cmd), as probit's prefix run does
quietly cprobit y x1 x2, vce(bootstrap, reps(5) seed(15) nodots)
local c `e(cmd)'
quietly probit y x1 x2, vce(bootstrap, reps(5) seed(15) nodots)
if "`c'" == "`e(cmd)'" test_pass "vce(bootstrap) e(cmd)"
else test_fail "vce(bootstrap) e(cmd)" "`c' against `e(cmd)'"

print_summary "cprobit prefixes"
global CTOOLS_TEST_COMPLETE "checks"
