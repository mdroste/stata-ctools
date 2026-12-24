* creghdfe, fevce(bootstrap).
* Oracle: the same draws (draws(stata), bsref_draws), reghdfe with
* absorb(fe=...) on each replicate's data expanded by its multiplicities, and
* the standard deviation of each level's effect over the replicates that
* estimate it.

do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/bootstrap_reference.do"

capture program drop _fe_oracle
program define _fe_oracle
    * Per observation: the SD over replicates of each effect's level value
    * (o_se1..), the number of replicates estimating it (o_n1..), and the SD
    * of their sum (o_dse). Data: e(sample) only; m1..mR the draws.
    syntax, reps(integer) absorb(string) model(string) [weight(string) noCONStant]
    local G : word count `absorb'
    local wexp = cond("`weight'" == "", "", "[aw=`weight']")
    forvalues r = 1/`reps' {
        local fes
        forvalues g = 1/`G' {
            local fes `fes' f`g'_`r'=`: word `g' of `absorb''
        }
        * The replicate as the bootstrap prefix builds it: each row repeated
        * as often as it was drawn (so a level drawn once, twice, is no
        * singleton), then each level's effect back on every row of it
        tempfile full expanded
        forvalues g = 1/`G' {
            tempfile lv`g'
        }
        quietly save `full'
        quietly keep if m`r' > 0
        quietly expand m`r'
        quietly reghdfe `model' `wexp', absorb(`fes') tolerance(1e-12) `constant'
        quietly save `expanded'
        forvalues g = 1/`G' {
            local v : word `g' of `absorb'
            use `v' f`g'_`r' using `expanded', clear
            quietly collapse (firstnm) f`g'_`r', by(`v')
            quietly save `lv`g''
        }
        use `full', clear
        local dsum
        forvalues g = 1/`G' {
            local v : word `g' of `absorb'
            quietly merge m:1 `v' using `lv`g'', nogenerate
            local dsum `dsum' + f`g'_`r'
        }
        quietly generate double d_`r' = 0 `dsum'
    }
    forvalues g = 1/`G' {
        quietly egen double o_se`g' = rowsd(f`g'_*)
        quietly egen double o_n`g' = rownonmiss(f`g'_*)
    }
    quietly egen double o_dse = rowsd(d_*)
end

quietly {

noi di as text "Running creghdfe fevce(bootstrap) checks..."

* One effect, cluster bootstrap; some levels drop out of replicates
sysuse auto, clear
gen cl = mod(_n * 7, 11)
creghdfe price mpg weight, absorb(rep78, savefe) ///
    fevce(bootstrap, reps(25) seed(21) cluster(cl) draws(stata) nreps dse(dse) nodots)
local fe_reps = e(fe_N_reps)
keep if e(sample)
keep price mpg weight rep78 cl __hdfe1__ __fese1__ __fenrep1__ dse
set seed 21
bsref_draws, reps(25) generate(m) cluster(cl)
_fe_oracle, reps(25) absorb(rep78) model(price mpg weight)
count if reldif(__fese1__, o_se1) > 1e-6 | __fenrep1__ != o_n1 | reldif(dse, o_dse) > 1e-6
if r(N) == 0 & `fe_reps' == 25 ///
    test_pass "one effect: SE, valid replicates and d's SE equal the oracle"
else test_fail "one effect" "`r(N)' rows differ"

* Two crossed effects, observation bootstrap, aweights
clear
set seed 99
set obs 320
gen id = ceil(_n / 8)
gen yr = mod(_n - 1, 8) + 1
gen x = rnormal() + id / 40
gen w = 0.5 + runiform()
gen y = 0.4 * x + id / 10 + yr / 5 + rnormal()
creghdfe y x [aw=w], absorb(id yr, savefe) ///
    fevce(bootstrap, reps(20) seed(22) draws(stata) nreps dse(dse) nodots)
local warned = e(fe_norm_warning)
local splits = e(fe_split_reps)
keep if e(sample)
set seed 22
bsref_draws, reps(20) generate(m)
_fe_oracle, reps(20) absorb(id yr) model(y x) weight(w)
count if reldif(__fese1__, o_se1) > 1e-6 | reldif(__fese2__, o_se2) > 1e-6 | ///
    __fenrep1__ != o_n1 | __fenrep2__ != o_n2 | reldif(dse, o_dse) > 1e-6
if r(N) == 0 & `warned' == 1 & `splits' == 0 ///
    test_pass "two effects: per-level and d SEs equal the oracle; normalization warning set"
else test_fail "two effects" "`r(N)' rows differ; warning `warned'; splits `splits'"

* noconstant: the first effect holds the constant, and so do its standard
* errors and bounds, and d's
clear
set seed 99
set obs 320
gen id = ceil(_n / 8)
gen yr = mod(_n - 1, 8) + 1
gen x = rnormal() + id / 40
gen y = 20 + 0.4 * x + id / 10 + yr / 5 + rnormal()
creghdfe y x, absorb(id yr, savefe) noconstant ///
    fevce(bootstrap, reps(20) seed(22) draws(stata) nreps ci dse(dse) nodots)
local splits = e(fe_split_reps)
keep if e(sample)
count if !inrange(__hdfe1__, __felb1__, __feub1__)
local badbounds = r(N)
set seed 22
bsref_draws, reps(20) generate(m)
_fe_oracle, reps(20) absorb(id yr) model(y x) noconstant
count if reldif(__fese1__, o_se1) > 1e-6 | reldif(__fese2__, o_se2) > 1e-6 | ///
    __fenrep1__ != o_n1 | __fenrep2__ != o_n2 | reldif(dse, o_dse) > 1e-6
if r(N) == 0 & `splits' == 0 & `badbounds' == 0 ///
    test_pass "noconstant: SEs and bounds are those of the effects with the constant"
else test_fail "noconstant" "`r(N)' rows differ; splits `splits'; effect outside its bounds on `badbounds' rows"

* Both targets from one set of replicates: e(V) as with vce(bootstrap) alone,
* the SEs as with fevce(bootstrap) alone
sysuse auto, clear
creghdfe price mpg weight, absorb(rep78, savefe) vce(bootstrap, reps(20) seed(23) nodots) fevce(bootstrap)
matrix Vboth = e(V)
rename __fese1__ se_both
drop __hdfe1__
creghdfe price mpg weight, absorb(rep78) vce(bootstrap, reps(20) seed(23) nodots)
matrix Vcoef = e(V)
creghdfe price mpg weight, absorb(rep78, savefe) vce(robust) fevce(bootstrap, reps(20) seed(23) nodots)
count if reldif(se_both, __fese1__) > 1e-12
if mreldif(Vboth, Vcoef) < 1e-12 & r(N) == 0 & "`e(vce)'" == "robust" ///
    test_pass "vce() and fevce() share replicates; fevce alone keeps the analytic e(V)"
else test_fail "shared replicates" "mreldif `=mreldif(Vboth, Vcoef)'; vce=`e(vce)'"

* Names: sestub(), and no warning with one effect
sysuse auto, clear
creghdfe price mpg, absorb(rep78, savefe) fevce(bootstrap, reps(10) seed(24) sestub(fese) nreps nodots)
capture confirm variable fese1 fese1_nrep
if !_rc & e(fe_norm_warning) == 0 & "`e(fe_se)'" == "fese1" test_pass "sestub() names; no warning with one effect"
else test_fail "sestub" "rc=`=_rc' fe_se=`e(fe_se)'"

foreach bad in "fevce(bootstrap, reps(5) seed(1))" ///
    "absorb(rep78, savefe) fevce(robust)" ///
    "absorb(rep78, savefe) vce(bootstrap, reps(10) seed(1)) fevce(bootstrap, reps(20))" {
    sysuse auto, clear
    local abs = cond(strpos(`"`bad'"', "absorb("), "", "absorb(rep78)")
    capture creghdfe price mpg, `abs' `bad'
    if _rc == 198 test_pass "refuses: `bad'"
    else test_fail "refuses: `bad'" "rc=`=_rc'"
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
    capture creghdfe y x, absorb(id, savefe) vce(robust) `spec'
    local rc_in = _rc
    capture drop __hdfe* __fe*
    capture creghdfe y x if _n > 2, absorb(id, savefe) vce(robust) `spec'
    if `rc_in' == 459 & _rc == 0 test_pass "missing resampling values: `spec'"
    else test_fail "missing resampling values: `spec'" "rc `rc_in' and `=_rc'"
}
capture creghdfe y x, absorb(id) vce(bootstrap, reps(5) seed(1) cluster(hd_g) nodots)
local rc_cluster = _rc
creghdfe y x, absorb(id) vce(bootstrap, reps(5) seed(1) strata(hd_g) nodots)
if `rc_cluster' == 459 & e(N) == 398 test_pass "vce(bootstrap): r(459) for clusters, rows without a stratum left out"
else test_fail "vce(bootstrap) with missing resampling values" "rc `rc_cluster', N `=e(N)'"

noi print_summary "creghdfe_fe_bootstrap"
}

    global CTOOLS_TEST_COMPLETE "checks"
