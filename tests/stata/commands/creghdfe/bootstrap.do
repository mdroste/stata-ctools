* creghdfe, vce(bootstrap).
* With draws(stata) and the same seed, creghdfe must reproduce Stata's
* bootstrap prefix around reghdfe: every summary, the number of complete
* replicates, and the random-number state it leaves.

do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/bootstrap_reference.do"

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
        test_pass "draws(stata) reproduces bootstrap: reghdfe (`name')"
    else test_fail "draws(stata) `name'" "max reldif `worst'; N_reps `n_ct'/`=e(N_reps)'; N_misreps `mis_ct'/`=e(N_misreps)'; RNG states equal: `=(`"`state_ct'"' == `"`state_pf'"')'"
end

quietly {

noi di as text "Running creghdfe vce(bootstrap) checks..."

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

* draws(fast): the same seed gives the same results; another seed does not
sysuse auto, clear
creghdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(40) seed(10) draws(fast) nodots)
matrix A = e(V)
creghdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(40) seed(10) draws(fast) nodots)
matrix B = e(V)
creghdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(40) seed(11) draws(fast) nodots)
capture bsref_seed_check A B e(V)
if !_rc test_pass "draws(fast): reproducible from the seed"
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

* A caller under version 14.1 or 15, where Stata refuses matrix functions of
* e() in expressions, gets the same results (written out: with the prefix
* in a foreach loop Stata does not refuse them)
creghdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(20) seed(12) nodots)
matrix Vnow = e(V)
capture noisily {
    version 14.1: creghdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(20) seed(12) nodots)
    assert e(k_eexp) == 3 & mreldif(e(V), Vnow) == 0
}
if !_rc test_pass "vce(bootstrap) under version 14.1"
else test_fail "vce(bootstrap) under version 14.1" "r(`=_rc')"
capture noisily {
    version 15: creghdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(20) seed(12) nodots)
    assert e(k_eexp) == 3 & mreldif(e(V), Vnow) == 0
}
if !_rc test_pass "vce(bootstrap) under version 15"
else test_fail "vce(bootstrap) under version 15" "r(`=_rc')"

* mse: V about e(b), divided by the number of replicates, as the prefix's
* mse option computes it from the same draws
sysuse auto, clear
creghdfe price mpg, absorb(foreign) vce(bootstrap, reps(30) seed(13) mse nodots)
matrix V_ct = e(V)
local s_ct = c(rngstate)
local mse_ct "`e(vcetype)' `e(mse)'"
bootstrap _b, reps(30) seed(13) mse saving(`pf', replace double) nodots: reghdfe price mpg, absorb(foreign)
if mreldif(V_ct, e(V)) < 1e-10 & "`mse_ct'" == "`e(vcetype)' `e(mse)'" & `"`s_ct'"' == `"`c(rngstate)'"' ///
    test_pass "mse: centered on e(b), divided by R"
else test_fail "mse" "V reldif `=mreldif(V_ct, e(V))'; vcetype, mse `mse_ct' vs `e(vcetype)' `e(mse)'; RNG states equal: `=(`"`s_ct'"' == `"`c(rngstate)'"')'"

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
* replicates on the fweight-squared estimator, -526 here against -302). The
* reference is the bootstrap prefix on the fweight-expanded data, same seed:
* V, the replicates' mean and bias, and the random-number state
sysuse auto, clear
gen fw = cond(mod(_n, 4) == 0, 30, 1)
creghdfe price mpg weight [fw=fw], absorb(foreign) vce(bootstrap, reps(300) seed(1) nodots)
matrix V_ct = e(V)
matrix bbs_ct = e(b_bs)
matrix bias_ct = e(bias)
local s_ct = c(rngstate)
expand fw
bootstrap _b, reps(300) seed(1) saving(`pf', replace double) nodots: reghdfe price mpg weight, absorb(foreign)
local d = max(mreldif(V_ct, e(V)), mreldif(bbs_ct, e(b_bs)), mreldif(bias_ct, e(bias)))
if `d' < 1e-9 & `"`s_ct'"' == `"`c(rngstate)'"' ///
    test_pass "fweighted rows: replicates centered on e(b), SEs as the expanded data's"
else test_fail "fweighted rows" "max reldif of V, b_bs, bias `d'; RNG states equal: `=(`"`s_ct'"' == `"`c(rngstate)'"')'"

noi print_summary "creghdfe_bootstrap"
}

    global CTOOLS_TEST_COMPLETE "checks"
