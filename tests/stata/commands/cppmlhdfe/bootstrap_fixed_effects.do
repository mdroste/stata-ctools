* cppmlhdfe, fevce(bootstrap).
* Oracle: the same draws (draws(stata), bsref_draws); in each replicate the
* rows are expanded by their multiplicities and ppmlhdfe refits with
* absorb(f1=... f2=...); each level's effect goes back to every row of it,
* and the standard deviation over the replicates that estimate it is
* compared, as is that of their sum d. With two or more absorbed intercepts
* the levels are identified only up to shifts that sum to zero; cppmlhdfe
* reports the minimum-norm effects (over the levels a replicate estimates,
* one connected set here), so each replicate's ppmlhdfe effects are shifted
* to it: c_g = (mu - s_g)/n_g with mu = sum(s_g/n_g)/sum(1/n_g), s_g and n_g
* the sum and count of effect g's levels. The sum d does not move. The two
* agree to the solver tolerances.

do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/bootstrap_reference.do"

quietly {

noi di as text "Running cppmlhdfe fevce(bootstrap) checks..."

capture program drop _pf_oracle
program define _pf_oracle
    * o_se1.., o_n1.., o_dse on e(sample) rows, m1..mR the draws
    syntax, reps(integer) absorb(string) model(string)
    local G : word count `absorb'
    forvalues r = 1/`reps' {
        local fes
        forvalues g = 1/`G' {
            local fes `fes' f`g'_`r'=`: word `g' of `absorb''
        }
        tempfile full expanded
        forvalues g = 1/`G' {
            tempfile lv`g'
        }
        quietly save `full'
        quietly keep if m`r' > 0
        quietly expand m`r'
        quietly ppmlhdfe `model', absorb(`fes')
        quietly keep if e(sample)
        if `G' >= 2 {
            local num 0
            local den 0
            forvalues g = 1/`G' {
                local v : word `g' of `absorb'
                tempvar first
                quietly bysort `v': generate byte `first' = _n == 1
                quietly summarize f`g'_`r' if `first'
                local s`g' = r(sum)
                local n`g' = r(N)
                local num = `num' + `s`g''/`n`g''
                local den = `den' + 1/`n`g''
                drop `first'
            }
            forvalues g = 1/`G' {
                quietly replace f`g'_`r' = f`g'_`r' + (`num'/`den' - `s`g'')/`n`g''
            }
        }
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


* One effect, cluster bootstrap
bsref_ppml_panel
cppmlhdfe y x1, absorb(fid=id) fevce(bootstrap, reps(20) seed(51) cluster(cl) draws(stata) nreps dse(dse) nodots)
local reps = e(fe_N_reps)
local warn = e(fe_norm_warning)
keep if e(sample)
keep y x1 id t cl fid fid_se fid_nrep dse
set seed 51
bsref_draws, reps(20) generate(m) cluster(cl)
_pf_oracle, reps(20) absorb(id) model(y x1)
* both stop at their default tolerances: the cluster replicates' effects agree
* to 9e-6 here (the two-effect fit below to 1e-7)
count if reldif(fid_se, o_se1) > 1e-5 | fid_nrep != o_n1 | reldif(dse, o_dse) > 1e-5
if r(N) == 0 & `reps' == 20 & `warn' == 0 ///
    test_pass "one effect: SE, valid replicates and d's SE equal the oracle; no warning"
else test_fail "one effect" "`r(N)' rows differ; warning `warn'"

* Two effects, observation bootstrap, savefe and d()
bsref_ppml_panel
cppmlhdfe y x1, absorb(id t, savefe) d(dd) fevce(bootstrap, reps(20) seed(52) draws(stata) nreps nodots)
local warn = e(fe_norm_warning)
local splits = e(fe_split_reps)
keep if e(sample)
keep y x1 id t __fese1__ __fese2__ __fenrep1__ __fenrep2__ dd_se
set seed 52
bsref_draws, reps(20) generate(m)
_pf_oracle, reps(20) absorb(id t) model(y x1)
count if reldif(__fese1__, o_se1) > 1e-6 | reldif(__fese2__, o_se2) > 1e-6 | ///
    __fenrep1__ != o_n1 | __fenrep2__ != o_n2 | reldif(dd_se, o_dse) > 1e-6
if r(N) == 0 & `warn' == 1 & `splits' == 0 ///
    test_pass "two effects: per-level and d SEs equal the oracle; normalization warning set"
else test_fail "two effects" "`r(N)' rows differ; warning `warn'; splits `splits'"


* Both targets on one set of replicates, each as alone
bsref_ppml_panel
cppmlhdfe y x1, absorb(fid=id t) vce(bootstrap, reps(20) seed(53) nodots) fevce(bootstrap)
matrix Vboth = e(V)
rename fid_se se_both
drop fid
cppmlhdfe y x1, absorb(id t) vce(bootstrap, reps(20) seed(53) nodots)
matrix Vcoef = e(V)
cppmlhdfe y x1, absorb(fid=id t) fevce(bootstrap, reps(20) seed(53) nodots)
count if reldif(se_both, fid_se) > 1e-12
if mreldif(Vboth, Vcoef) < 1e-12 & r(N) == 0 & "`e(vce)'" == "robust" ///
    test_pass "vce() and fevce() share replicates; fevce alone keeps the robust e(V)"
else test_fail "shared replicates" "mreldif `=mreldif(Vboth, Vcoef)'; rows `r(N)'; vce `e(vce)'"

* Names: automatic outputs are replaced on a rerun, sestub(), the posted
* random-number states
bsref_ppml_panel
cppmlhdfe y x1, absorb(id, savefe) fevce(bootstrap, reps(10) seed(54) nodots)
capture noisily cppmlhdfe y x1, absorb(id, savefe) fevce(bootstrap, reps(10) seed(54) nodots)
local rerun = _rc
cppmlhdfe y x1, absorb(fx=id) fevce(bootstrap, reps(10) seed(54) sestub(sx) nreps nodots)
capture confirm variable sx1 sx1_nrep
local stub = _rc
set seed 54
local s54 = c(rngstate)
local ok = "`e(fe_rngstate)'" == "`s54'"
cppmlhdfe y x1, absorb(id) vce(bootstrap, reps(10) seed(54) nodots)
local ok = `ok' & "`e(rngstate)'" == "`s54'"
creghdfe y x1, absorb(id) vce(bootstrap, reps(10) seed(54) nodots)
local ok = `ok' & "`e(rngstate)'" == "`s54'"
if `rerun' == 0 & `stub' == 0 & `ok' ///
    test_pass "automatic outputs replaced on rerun; sestub(); e(rngstate) is the seeded state"
else test_fail "names and states" "rerun `rerun' stub `stub' states `ok'"

* Refusals
foreach bad in "absorb(id) fevce(bootstrap, seed(1))" ///
    "absorb(id, savefe) fevce(robust)" ///
    "absorb(id, savefe) vce(bootstrap, reps(10) seed(1)) fevce(bootstrap, reps(20))" ///
    "absorb(id) d(dd) fevce(bootstrap, ci seed(1))" {
    bsref_ppml_panel
    capture cppmlhdfe y x1, `bad'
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
gen y = rpoisson(exp(0.3*x))
gen hd_g = ceil(_n/8)
quietly replace hd_g = . in 1/2
foreach spec in "fevce(bootstrap, reps(5) seed(1) cluster(hd_g) nodots)" "fevce(bootstrap, reps(5) seed(1) strata(hd_g) nodots)" {
    capture drop __hdfe* __fe*
    capture cppmlhdfe y x, absorb(id, savefe) vce(robust) `spec'
    local rc_in = _rc
    capture drop __hdfe* __fe*
    capture cppmlhdfe y x if _n > 2, absorb(id, savefe) vce(robust) `spec'
    if `rc_in' == 459 & _rc == 0 test_pass "missing resampling values: `spec'"
    else test_fail "missing resampling values: `spec'" "rc `rc_in' and `=_rc'"
}

noi print_summary "cppmlhdfe_fe_bootstrap"
}

    global CTOOLS_TEST_COMPLETE "checks"
