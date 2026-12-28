* civreghdfe, fevce(bootstrap):
* the bootstrap standard errors of the saved effects and of their sum,
* against the effects ivreghdfe saves on each replicate's expanded data.

do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/bootstrap_reference.do"

capture program drop _civfe_data
program define _civfe_data
    ctools_fixture nlswork, clear
    xtset, clear
    keep if inrange(idcode, 1, 300) & !missing(ln_wage, tenure, ttl_exp, hours, union)
end

quietly {

noi di as text "Running civreghdfe fevce(bootstrap) checks..."

local s1 "ln_wage (tenure = union hours) ttl_exp"

foreach ab in "idcode" "idcode year" {
    _civfe_data
    local nab : word count `ab'
    civreghdfe `s1', absorb(`ab', savefe) fevce(bootstrap, reps(12) seed(8) draws(stata) cluster(idcode) ///
        dse(dse) nreps nodots)
    local fese `e(fe_se)'
    local split = e(fe_split_reps)
    keep if e(sample)
    gen long __oid = _n
    set seed 8
    bsref_draws, reps(12) generate(__mm) cluster(idcode)
    forvalues r = 1/12 {
        preserve
        drop if __mm`r' == 0
        expand __mm`r'
        drop __hdfe*
        ivreghdfe `s1', absorb(`ab', savefe)
        gen double __d = __hdfe1__
        if `nab' == 2 replace __d = __d + __hdfe2__
        collapse (first) r1_`r' = __hdfe1__ rd_`r' = __d, by(__oid)
        tempfile f`r'
        save `f`r''
        restore
        merge 1:1 __oid using `f`r'', nogenerate
    }
    egen double o1 = rowsd(r1_*)
    egen double od = rowsd(rd_*)
    egen n1 = rownonmiss(r1_*)
    count if n1 >= 2 & (reldif(o1, __fese1__) > 1e-6 | reldif(od, dse) > 1e-6)
    local bad = r(N)
    count if n1 != __fenrep1__
    if `bad' == 0 & r(N) == 0 & "`fese'" == "__fese1__`=cond(`nab' == 2, " __fese2__", "")'" & `split' == 0 ///
        test_pass "absorb(`ab'): the effects' and d's SEs and replicate counts equal the expanded data's"
    else test_fail "absorb(`ab') FE SEs" "`bad' rows differ, `r(N)' counts differ; e(fe_se) `fese'; split `split'"
}

* vce(bootstrap) with fevce(bootstrap): one set of replicates for both
_civfe_data
civreghdfe `s1', absorb(idcode year, savefe) vce(bootstrap, reps(15) seed(20) cluster(idcode) nodots) fevce(bootstrap)
matrix V1 = e(V)
rename (__fese1__ __fese2__) (a1 a2)
drop __hdfe*
civreghdfe `s1', absorb(idcode year) vce(bootstrap, reps(15) seed(20) cluster(idcode) nodots)
matrix V2 = e(V)
civreghdfe `s1', absorb(idcode year, savefe) vce(cluster idcode) fevce(bootstrap, reps(15) seed(20) cluster(idcode) nodots)
count if e(sample) & (reldif(a1, __fese1__) > 1e-12 | reldif(a2, __fese2__) > 1e-12)
if mreldif(V1, V2) == 0 & r(N) == 0 test_pass "vce() and fevce() share the replicates"
else test_fail "shared replicates" "V `=mreldif(V1, V2)', `r(N)' rows differ"

* names: v_se for newvar=, sestub(); e() and the normalization warning
_civfe_data
civreghdfe `s1', absorb(fid=idcode year) fevce(bootstrap, reps(10) seed(21) nodots)
capture confirm variable fid_se
local r1 = _rc
local lab : variable label fid_se
civreghdfe `s1', absorb(idcode, savefe) fevce(bootstrap, reps(10) seed(21) sestub(sefe) nodots)
capture confirm variable sefe1
if `r1' == 0 & _rc == 0 & "`lab'" == "Bootstrap SE of FE for idcode" & "`e(fevce)'" == "bootstrap" & ///
    e(fe_N_reps) == 10 & e(fe_norm_warning) == 0 & rowsof(e(fe_bs_table)) == 1 ///
    test_pass "SE variable names (v_se, sestub), labels and e() results"
else test_fail "names" "fid_se rc `r1', sefe1 rc `=_rc', label `lab'"

_civfe_data
foreach bad in "absorb(idcode) fevce(bootstrap)" ///
    "absorb(idcode, savefe) fevce(robust)" ///
    "absorb(idcode, savefe) vce(bootstrap, reps(5)) fevce(bootstrap, reps(6))" {
    capture civreghdfe `s1', `bad'
    if _rc == 198 test_pass "civreghdfe refuses `bad'"
    else test_fail "civreghdfe `bad'" "rc=`=_rc'"
}

* HDF-04: a resampling variable with missing values in the sample is an
* error, not another sample for the fit; rows outside the sample do not count
clear
set obs 400
set seed 9
gen id = 1 + mod(_n, 10)
gen z = rnormal()
gen x = z + rnormal()
gen y = 0.3*x + rnormal()
gen hd_g = ceil(_n/8)
quietly replace hd_g = . in 1/2
foreach spec in "fevce(bootstrap, reps(5) seed(1) cluster(hd_g) nodots)" "fevce(bootstrap, reps(5) seed(1) strata(hd_g) nodots)" {
    capture drop __hdfe* __fe*
    capture civreghdfe y (x = z), absorb(id, savefe) vce(robust) `spec'
    local rc_in = _rc
    capture drop __hdfe* __fe*
    capture civreghdfe y (x = z) if _n > 2, absorb(id, savefe) vce(robust) `spec'
    if `rc_in' == 459 & _rc == 0 test_pass "missing resampling values: `spec'"
    else test_fail "missing resampling values: `spec'" "rc `rc_in' and `=_rc'"
}

noi print_summary "civreghdfe_fe_bootstrap"
}

    global CTOOLS_TEST_COMPLETE "checks"
