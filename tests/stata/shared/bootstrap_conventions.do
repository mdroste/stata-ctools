* Reference behavior that the bootstrap options of creghdfe, cppmlhdfe and
* civreghdfe are built against.
* These tests run Stata's own commands only: they pin the conventions those
* options rely on, so that a change in Stata shows up here first.

do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/bootstrap_reference.do"

quietly {

noi di as text "Running bootstrap reference checks..."

* SECTION 1: the Mata emulation reproduces bsample's draws
print_section "bsample draws reproduced in Mata"

foreach design in obs strata cluster strata_cluster {
    sysuse auto, clear
    keep price mpg foreign
    gen long id = _n
    gen cl = mod(_n * 7, 11)
    local opts
    if inlist("`design'", "strata", "strata_cluster") local opts `opts' strata(foreign)
    if inlist("`design'", "cluster", "strata_cluster") local opts `opts' cluster(cl)
    local bsopts = cond("`opts'" == "", "", ", `opts'")
    set seed 4242
    bsref_draws, reps(3) generate(em) `opts'
    local state_emulated = c(rngstate)
    set seed 4242
    forvalues r = 1/3 {
        gen double bm`r' = .
        sort id
        local wopt = cond("`opts'" == "", ", weight(bm`r')", ", `opts' weight(bm`r')")
        bsample `wopt'
    }
    local state_bsample = c(rngstate)
    sort id
    local differ = 0
    forvalues r = 1/3 {
        count if em`r' != bm`r'
        local differ = `differ' + r(N)
    }
    if `differ' == 0 & "`state_emulated'" == "`state_bsample'" ///
        test_pass "bsample `design' draws and final RNG state reproduced"
    else test_fail "bsample `design' draws" "`differ' weights differ; RNG states equal: `=("`state_emulated'" == "`state_bsample'")'"
}

* SECTION 2: the bootstrap prefix draws by successive bsample calls on
* e(sample), so frequency-weighted fits on the emulated draws reproduce its
* replicates
print_section "bootstrap prefix replicates"

sysuse auto, clear
keep price mpg weight
gen cl = mod(_n * 7, 11)
tempfile prefix_obs prefix_cl
set seed 777
bootstrap _b, reps(4) saving(`prefix_obs', replace double) nodots: regress price mpg
local state_prefix = c(rngstate)
set seed 777
bsref_draws, reps(4) generate(m)
local state_emulated = c(rngstate)
local maxdiff = 0
forvalues r = 1/4 {
    regress price mpg [fw=m`r']
    local b`r' = _b[mpg]
}
use `prefix_obs', clear
forvalues r = 1/4 {
    local maxdiff = max(`maxdiff', reldif(_b_mpg[`r'], `b`r''))
}
if `maxdiff' < 1e-12 & "`state_prefix'" == "`state_emulated'" ///
    test_pass "observation bootstrap: prefix replicates and RNG state reproduced"
else test_fail "observation bootstrap prefix" "max reldif `maxdiff'; RNG states equal: `=("`state_prefix'" == "`state_emulated'")'"

sysuse auto, clear
keep price mpg weight
gen cl = mod(_n * 7, 11)
set seed 778
bootstrap _b, reps(4) cluster(cl) idcluster(nc) saving(`prefix_cl', replace double) nodots: regress price mpg
set seed 778
bsref_draws, reps(4) generate(m) cluster(cl)
local maxdiff = 0
forvalues r = 1/4 {
    regress price mpg [fw=m`r']
    local b`r' = _b[mpg]
}
use `prefix_cl', clear
forvalues r = 1/4 {
    local maxdiff = max(`maxdiff', reldif(_b_mpg[`r'], `b`r''))
}
if `maxdiff' < 1e-12 test_pass "cluster bootstrap: prefix replicates reproduced"
else test_fail "cluster bootstrap prefix" "max reldif `maxdiff'"

* The prefix resamples e(sample): rows a command drops (here reghdfe's
* singletons) are not in the resampling frame
capture which reghdfe
if _rc test_skip "reghdfe prefix frame" "reghdfe is not installed"
else {
    sysuse auto, clear
    keep price mpg
    gen grp = cond(_n <= 3, 100 + _n, mod(_n, 9))
    tempfile prefix_hdfe
    set seed 779
    bootstrap _b, reps(3) saving(`prefix_hdfe', replace double) nodots: reghdfe price mpg, absorb(grp)
    reghdfe price mpg, absorb(grp)
    keep if e(sample)
    set seed 779
    bsref_draws, reps(3) generate(m)
    local maxdiff = 0
    forvalues r = 1/3 {
        reghdfe price mpg [fw=m`r'], absorb(grp)
        local b`r' = _b[mpg]
    }
    use `prefix_hdfe', clear
    forvalues r = 1/3 {
        local maxdiff = max(`maxdiff', reldif(_b_mpg[`r'], `b`r''))
    }
    if `maxdiff' < 1e-9 test_pass "reghdfe prefix resamples e(sample) (singletons excluded)"
    else test_fail "reghdfe prefix frame" "max reldif `maxdiff'"
}

* Replication weights from rwgen, replayed with bootstrap's fweights()
capture which rwgen
if _rc test_skip "rwgen replay" "rwgen needs StataNow"
else {
    sysuse auto, clear
    keep price mpg
    gen cl = mod(_n * 7, 11)
    tempfile replay
    rwgen bsample rw, reps(4) rseed(778) cluster(cl)
    bootstrap _b, fweights(rw*) saving(`replay', replace double) nodots: regress price mpg
    use `replay', clear
    rename _b_mpg replay_mpg
    merge 1:1 _n using `prefix_cl', nogenerate keepusing(_b_mpg)
    count if reldif(replay_mpg, _b_mpg) > 1e-12
    if r(N) == 0 test_pass "rwgen bsample + bootstrap fweights() replays the prefix"
    else test_fail "rwgen replay" "`r(N)' replicates differ"
}

* SECTION 3: what vce(bootstrap) posts and how it treats failures
print_section "vce(bootstrap) conventions"

foreach w in fw aw pw {
    sysuse auto, clear
    capture regress price mpg [`w'=rep78], vce(bootstrap, reps(10) seed(1))
    if _rc == 101 test_pass "vce(bootstrap) refuses `w' weights (r(101))"
    else test_fail "vce(bootstrap) with `w' weights" "rc=`=_rc', expected 101"
}

* A replicate whose omitted-coefficient pattern differs from the full sample
* is dropped whole; e(V) uses complete replicates only
sysuse auto, clear
gen rare = _n <= 2
tempfile reps_rare
regress price mpg rare, vce(bootstrap, reps(50) seed(1) saving(`reps_rare', replace))
matrix V = e(V)
matrix R = e(reps)
local nreps = e(N_reps)
local nmis = e(N_misreps)
local has_vmb = 0
capture confirm matrix e(V_modelbased)
if !_rc local has_vmb = 1
local allsame = (R[1,1] == `nreps' & R[1,2] == `nreps' & R[1,3] == `nreps')
use `reps_rare', clear
egen nmiss = rowmiss(_b_mpg _b_rare _b_cons)
count if nmiss > 0 & nmiss < 3
local partial = r(N)
drop if nmiss
correlate _b_mpg _b_rare _b_cons, covariance
matrix C = r(C)
local vdiff = mreldif(C, V)
if `nmis' > 0 & `partial' == 0 & `allsame' & `vdiff' < 1e-10 & `has_vmb' ///
    test_pass "vce(bootstrap): whole replicates dropped, casewise e(V), e(V_modelbased) posted"
else test_fail "vce(bootstrap) failures" "N_misreps=`nmis' partial=`partial' allsame=`allsame' mreldif=`vdiff' V_modelbased=`has_vmb'"

* Replicates are posted as floats unless saving(, double) is given, and e(V)
* is computed from what was posted: the default e(V) is the covariance of the
* float-rounded replicates
sysuse auto, clear
tempfile reps_double
regress price mpg weight, vce(bootstrap, reps(20) seed(3))
matrix V_default = e(V)
regress price mpg weight, vce(bootstrap, reps(20) seed(3) saving(`reps_double', replace double))
matrix V_double = e(V)
use `reps_double', clear
foreach v of varlist _b_* {
    generate float f`v' = `v'
}
correlate f_b_*, covariance
matrix C = r(C)
correlate _b_*, covariance
matrix D = r(C)
if mreldif(C, V_default) < 1e-12 & mreldif(D, V_double) < 1e-12 ///
    test_pass "vce(bootstrap): e(V) is computed from float replicates unless saving(, double)"
else test_fail "float replicates" "float mreldif `=mreldif(C, V_default)'; double mreldif `=mreldif(D, V_double)'"

* mse centers the variance on e(b) and divides by the number of replicates
sysuse auto, clear
tempfile reps_mse
regress price mpg, vce(bootstrap, reps(20) seed(2) mse saving(`reps_mse', replace double))
local se_mse = _se[mpg]
local b_hat = _b[mpg]
use `reps_mse', clear
gen double dev2 = (_b_mpg - `b_hat')^2
summarize dev2, meanonly
if reldif(sqrt(r(mean)), `se_mse') < 1e-10 test_pass "mse: sqrt(mean((b_r - b)^2))"
else test_fail "mse" "`=sqrt(r(mean))' vs `se_mse'"

* SECTION 4: Stata's wild cluster bootstrap
print_section "wildbootstrap conventions"

if c(stata_version) < 18 test_skip "wildbootstrap" "needs Stata 18"
else {
    clear
    set seed 2024
    set obs 600
    gen g = ceil(_n / 20)
    gen h = ceil(_n / 60)
    gen a = mod(_n, 17) + 1
    gen x = rnormal() + 0.1 * a
    gen y = 0.04 * x + 0.05 * a + rnormal() + 0.5 * rnormal() * (g / 30)
    foreach v in y x {
        bysort a: egen double m_`v' = mean(`v')
        gen double d_`v' = `v' - m_`v'
    }
    sort g a, stable

    wildbootstrap regress y x, cluster(g) rseed(1) noci
    if e(N_wbreps) == 1000 & "`e(wb_weight)'" == "rademacher" & "`e(wb_ptype)'" == "equal-tailed" ///
        test_pass "wildbootstrap defaults: 1000 reps, Rademacher, equal-tailed"
    else test_fail "wildbootstrap defaults" "reps=`e(N_wbreps)' weight=`e(wb_weight)' ptype=`e(wb_ptype)'"

    * Effect nested in the clusters: absorbing it equals adding dummies
    wildbootstrap areg y x, absorb(g) cluster(h) rseed(1) reps(1000)
    matrix A = e(wboot)
    wildbootstrap regress y x i.g, cluster(h) coefficients(x) rseed(1) reps(1000)
    matrix D = e(wboot)
    if mreldif(A, D) < 1e-7 test_pass "wildbootstrap areg, nested effect: equals dummies"
    else test_fail "wildbootstrap nested" "mreldif `=mreldif(A, D)'"

    * Effect not nested in the clusters: areg bootstraps the partialled
    * regression (the FE projection is not applied to the perturbed
    * residuals); dummies would give the full-model bootstrap instead
    wildbootstrap areg y x, absorb(a) cluster(g) rseed(1) reps(1000)
    matrix A = e(wboot)
    wildbootstrap regress d_y d_x, cluster(g) coefficients(d_x) rseed(1) reps(1000)
    matrix F = e(wboot)
    * columns 3-5: p-value and bounds (t differs by the small-sample factor)
    matrix A = A[1, 3..5]
    matrix F = F[1, 3..5]
    if mreldif(A, F) < 1e-7 ///
        test_pass "wildbootstrap areg, effect crossing clusters: bootstraps the partialled regression"
    else test_fail "wildbootstrap non-nested" "mreldif `=mreldif(A, F)'"
}

* SECTION 5: boottest (SSC). With 8 clusters and Rademacher weights it
* enumerates all 2^8 sign vectors, so these checks need no seed.
print_section "boottest conventions"

capture which boottest
local has_bt = !_rc
capture which reghdfe
local has_hdfe = !_rc
capture which ivreghdfe
local has_iv = !_rc
if !`has_bt' | !`has_hdfe' test_skip "boottest" "boottest or reghdfe is not installed"
else {
    clear
    set seed 2024
    set obs 400
    gen g = ceil(_n / 50)
    gen a = mod(_n, 13) + 1
    gen x = rnormal() + 0.1 * a
    gen y = 0.05 * x + 0.05 * a + rnormal() * (1 + g / 8)
    sort g a, stable
    regress y x i.a, cluster(g)
    boottest x, reps(999) noci
    local p_dummies = r(p)
    local enum = (r(reps) == 256)
    reghdfe y x, absorb(a) cluster(g)
    boottest x, reps(999) noci
    local p_hdfe = r(p)
    * Effect crossing the clusters: boottest bootstraps the full model (as
    * with dummies), unlike Stata's wildbootstrap areg (SECTION 4)
    if `enum' & reldif(`p_dummies', `p_hdfe') < 1e-12 ///
        test_pass "boottest after reghdfe, effect crossing clusters: full-model bootstrap, enumerated"
    else test_fail "boottest non-nested" "enumerated=`enum' p dummies=`p_dummies' reghdfe=`p_hdfe'"

    if `has_iv' {
        gen z1 = rnormal()
        gen z2 = rnormal()
        gen w = rnormal()
        gen xe = 0.5 * z1 + 0.3 * z2 + 0.2 * w + rnormal()
        ivreghdfe y w (xe = z1 z2), absorb(a) cluster(g)
        capture boottest xe, reps(999) noci
        local rc_endog = _rc
        capture boottest w, reps(999) noci
        local rc_exog = _rc
        ivreghdfe y w (xe = z1 z2), absorb(a) cluster(g) liml
        capture boottest xe, reps(999) noci
        local rc_liml = _rc
        ivreghdfe y w (xe = z1 z2), absorb(a g) cluster(g)
        capture boottest xe, reps(999) noci
        local rc_two = _rc
        if !`rc_endog' & !`rc_exog' & !`rc_liml' & `rc_two' == 198 ///
            test_pass "boottest WRE after ivreghdfe: endogenous, exogenous, LIML; refuses two absorbed effects"
        else test_fail "boottest WRE" "rc endog=`rc_endog' exog=`rc_exog' liml=`rc_liml' two effects=`rc_two'"
    }
    else test_skip "boottest WRE" "ivreghdfe is not installed"
}

noi print_summary "bootstrap_reference"
}

    global CTOOLS_TEST_COMPLETE "checks"
