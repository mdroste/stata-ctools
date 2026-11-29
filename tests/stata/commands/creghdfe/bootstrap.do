* creghdfe, vce(bootstrap).
* With draws(stata) and the same seed, creghdfe must reproduce Stata's
* bootstrap prefix around reghdfe: every summary, the number of complete
* replicates, and the random-number state it leaves.

do "tests/stata/lib/validate_setup.do"

capture program drop _bs_compare
program define _bs_compare
    * Compares the creghdfe results (estimates ct) with the prefix's (pf)
    args name state_ct state_pf
    tempname a b
    local worst = 0
    foreach m in V b_bs se bias z0 ci_normal ci_percentile ci_bc {
        estimates restore ct
        matrix `a' = e(`m')
        estimates restore pf
        matrix `b' = e(`m')
        local worst = max(`worst', mreldif(`a', `b'))
    }
    estimates restore ct
    local n_ct = e(N_reps)
    local mis_ct = e(N_misreps)
    estimates restore pf
    if `worst' < 1e-10 & `n_ct' == e(N_reps) & `mis_ct' == e(N_misreps) & ///
        `"`state_ct'"' == `"`state_pf'"' ///
        test_pass "draws(stata) reproduces bootstrap: reghdfe (`name'; max reldif `worst')"
    else test_fail "draws(stata) `name'" "max reldif `worst'; N_reps `n_ct'/`=e(N_reps)'; N_misreps `mis_ct'/`=e(N_misreps)'; RNG states equal: `=(`"`state_ct'"' == `"`state_pf'"')'"
end

quietly {

noi di as text "Running creghdfe vce(bootstrap) checks..."


capture which reghdfe
if _rc test_skip "creghdfe bootstrap parity" "reghdfe is not installed"
else {
    print_section "Parity with the bootstrap prefix"

    tempfile pf

    sysuse auto, clear
    creghdfe price mpg weight, absorb(foreign rep78) vce(bootstrap, reps(30) seed(5) draws(stata) nodots)
    local s_ct = c(rngstate)
    estimates store ct
    bootstrap _b, reps(30) seed(5) saving(`pf', replace double) nodots: reghdfe price mpg weight, absorb(foreign rep78)
    local s_pf = c(rngstate)
    estimates store pf
    _bs_compare "observations" `"`s_ct'"' `"`s_pf'"'

    sysuse auto, clear
    gen cl = mod(_n * 7, 11)
    creghdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(30) seed(6) cluster(cl) draws(stata) nodots)
    local s_ct = c(rngstate)
    estimates store ct
    bootstrap _b, reps(30) seed(6) cluster(cl) idcluster(nc) saving(`pf', replace double) nodots: reghdfe price mpg weight, absorb(foreign)
    local s_pf = c(rngstate)
    estimates store pf
    _bs_compare "clusters" `"`s_ct'"' `"`s_pf'"'

    * strata, clusters that cross strata, and singletons outside e(sample)
    sysuse auto, clear
    gen cl = mod(_n * 7, 11)
    gen grp = cond(_n <= 3, 100 + _n, mod(_n, 9))
    creghdfe price mpg weight, absorb(grp) vce(bootstrap, reps(25) seed(7) cluster(cl) strata(foreign) draws(stata) nodots)
    local s_ct = c(rngstate)
    estimates store ct
    bootstrap _b, reps(25) seed(7) cluster(cl) strata(foreign) saving(`pf', replace double) nodots: reghdfe price mpg weight, absorb(grp)
    local s_pf = c(rngstate)
    estimates store pf
    _bs_compare "strata, clusters, singletons" `"`s_ct'"' `"`s_pf'"'

    * a dummy that drops out of some replicates: those are missing
    sysuse auto, clear
    gen rare = _n <= 3
    creghdfe price mpg rare, absorb(foreign) vce(bootstrap, reps(40) seed(8) draws(stata) nodots)
    local s_ct = c(rngstate)
    estimates store ct
    bootstrap _b, reps(40) seed(8) saving(`pf', replace double) nodots: reghdfe price mpg rare, absorb(foreign)
    local s_pf = c(rngstate)
    estimates store pf
    _bs_compare "collinear replicates" `"`s_ct'"' `"`s_pf'"'

    * aweights (the prefix needs force)
    sysuse auto, clear
    creghdfe price mpg weight [aw=displacement], absorb(foreign) vce(bootstrap, reps(20) seed(9) draws(stata) nodots)
    local s_ct = c(rngstate)
    estimates store ct
    bootstrap _b, reps(20) seed(9) force saving(`pf', replace double) nodots: reghdfe price mpg weight [aw=displacement], absorb(foreign)
    local s_pf = c(rngstate)
    estimates store pf
    _bs_compare "aweights" `"`s_ct'"' `"`s_pf'"'
}

print_section "Results and reproducibility"

* draws(fast): the same seed gives the same results; another seed does not
sysuse auto, clear
creghdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(40) seed(10) draws(fast) nodots)
matrix A = e(V)
creghdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(40) seed(10) draws(fast) nodots)
matrix B = e(V)
creghdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(40) seed(11) draws(fast) nodots)
if mreldif(A, B) == 0 & mreldif(A, e(V)) > 0 test_pass "draws(fast): reproducible from the seed"
else test_fail "draws(fast) seed" "same-seed reldif `=mreldif(A, B)'"

* what vce(bootstrap) posts, and the fit's own covariance as e(V_modelbased)
sysuse auto, clear
creghdfe price mpg weight, absorb(foreign)
matrix Vols = e(V)
creghdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(20) seed(12) nodots)
local ok = ("`e(vce)'" == "bootstrap" & "`e(vcetype)'" == "Bootstrap" & "`e(prefix)'" == "bootstrap" ///
    & e(N_reps) == 20 & e(N_misreps) == 0 & e(df_r) == . & e(chi2) < . & e(bs_version) == 3 ///
    & "`e(rngstate)'" != "" & "`e(draws)'" == "stata")
foreach m in b_bs reps bias se z0 ci_normal ci_percentile ci_bc boot_status {
    capture confirm matrix e(`m')
    if _rc local ok = 0
}
if `ok' & mreldif(e(V_modelbased), Vols) < 1e-12 ///
    test_pass "vce(bootstrap) posts e() as Stata's bootstrap does, with e(V_modelbased)"
else test_fail "vce(bootstrap) e() results" "vce=`e(vce)' vcetype=`e(vcetype)' N_reps=`e(N_reps)'"

capture noisily estat bootstrap, all
if !_rc test_pass "estat bootstrap after creghdfe, vce(bootstrap)"
else test_fail "estat bootstrap" "rc=`=_rc'"
capture creghdfe
if !_rc & "`e(vce)'" == "bootstrap" test_pass "replay after vce(bootstrap)"
else test_fail "replay" "rc=`=_rc'"

* mse: V about e(b), divided by the number of replicates
sysuse auto, clear
creghdfe price mpg, absorb(foreign) vce(bootstrap, reps(30) seed(13) nodots)
local se_mean = _se[mpg]
creghdfe price mpg, absorb(foreign) vce(bootstrap, reps(30) seed(13) mse nodots)
local se_mse = _se[mpg]
local bias = el(e(bias), 1, 1)
* sum((b_r - b)^2)/R = (R-1)/R * sd^2 + bias^2
if reldif((`se_mse')^2, 29/30 * (`se_mean')^2 + (`bias')^2) < 1e-10 test_pass "mse: centered on e(b), divided by R"
else test_fail "mse" "`se_mse' vs `se_mean' and bias `bias'"

print_section "Errors"

sysuse auto, clear
gen cl = mod(_n, 5)
foreach bad in "bootstrap, reps(1)" "bootstrap, cluster(cl foreign)" ///
    "bootstrap, draws(slow)" "bootstrap, reps(3) _bsdraws(cl foreign)" ///
    "bootstrap, reps(2) draws(stata) _bsdraws(cl foreign)" {
    capture creghdfe price mpg, absorb(foreign) vce(`bad')
    if _rc == 198 test_pass "creghdfe refuses vce(`bad')"
    else test_fail "creghdfe vce(`bad')" "rc=`=_rc'"
}
capture creghdfe price mpg, absorb(foreign, savefe) vce(bootstrap, reps(5) seed(1) saving(x)) fevce(bootstrap, saving(y))
if _rc == 198 test_pass "saving() goes in vce(bootstrap) only, when both are given"
else test_fail "saving() twice" "rc=`=_rc'"

* fweighted rows: the observations they stand for are drawn, and a row
* weighs what was drawn of it (a weight of draws times fweight centered the
* replicates on the fweight-squared estimator, -526 here against -302)
sysuse auto, clear
gen fw = cond(mod(_n, 4) == 0, 30, 1)
creghdfe price mpg weight [fw=fw], absorb(foreign) vce(bootstrap, reps(300) seed(1) nodots)
local bias = el(e(bias), 1, 1)
local se = _se[mpg]
expand fw
creghdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(300) seed(1) nodots)
if abs(`bias') < 4 * `se' / sqrt(300) & abs(`se' / _se[mpg] - 1) < 0.2 ///
    test_pass "fweighted rows: replicates centered on e(b), SEs as the expanded data's"
else test_fail "fweighted rows" "bias `bias' se `se' vs expanded `=_se[mpg]'"

noi print_summary "creghdfe_bootstrap"
}

    global CTOOLS_TEST_COMPLETE "checks"
