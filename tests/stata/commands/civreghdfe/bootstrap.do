* civreghdfe, vce(bootstrap).
* The oracle is Stata's bootstrap on the expanded data: with draws(stata)
* and the same seed, each replicate is ivreghdfe on bsample's draw expanded
* (ivreghdfe cannot run under the bootstrap prefix itself, whose held
* estimates it discards). Clustered GMM2S has each drawn copy of a cluster
* as its own cluster, as idcluster() makes it.

do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/bootstrap_reference.do"

capture program drop _civbs_data
program define _civbs_data
    webuse nlswork, clear
    xtset, clear
    keep if inrange(idcode, 1, 300) & !missing(ln_wage, tenure, ttl_exp, hours, union, wks_ue, age)
    gen w = 0.5 + mod(idcode, 7) / 5
end

* The replicates on the expanded data from the current estimation sample:
* r(V), r(b_bs) and r(N) (complete replicates) as bootstrap summarizes them
capture program drop _civbs_oracle
program define _civbs_oracle, rclass
    syntax, Reps(integer) SEED(string) SPEC(string asis) [CLuster(varname) STRata(varname) ///
        IDCL OPTS(string asis)]
    set seed `seed'
    local dopts
    if "`cluster'" != "" local dopts `dopts' cluster(`cluster')
    if "`strata'" != "" local dopts `dopts' strata(`strata')
    bsref_draws, reps(`reps') generate(__mm) `dopts'
    gen long __oid = _n
    tempname B V M
    forvalues r = 1/`reps' {
        preserve
        quietly drop if __mm`r' == 0
        quietly expand __mm`r'
        if "`idcl'" != "" {
            bysort __oid: gen long __k = _n
            egen long nid = group(`cluster' __k)
        }
        capture quietly ivreghdfe `spec', `opts'
        local rc = _rc
        if !`rc' matrix `B' = nullmat(`B') \ e(b)
        restore
        if `rc' matrix `B' = nullmat(`B') \ J(1, colsof(`B'), .)
    }
    drop __mm* __oid
    mata: _civbs_B = st_matrix("`B'"); _civbs_B = select(_civbs_B, rowmissing(_civbs_B) :== 0)
    mata: st_matrix("`V'", variance(_civbs_B)); st_matrix("`M'", mean(_civbs_B)); st_local("n", strofreal(rows(_civbs_B)))
    return matrix V = `V'
    return matrix b_bs = `M'
    return scalar N = `n'
end

* civreghdfe's results (estimates ct) against the oracle's r()
capture program drop _civbs_check
program define _civbs_check
    args name tol
    tempname V M
    matrix `V' = r(V)
    matrix `M' = r(b_bs)
    local n = r(N)
    estimates restore ct
    local dv = mreldif(e(V), `V')
    local dm = mreldif(e(b_bs), `M')
    if `dv' < `tol' & `dm' < `tol' & e(N_reps) == `n' & e(N_misreps) == 0 ///
        test_pass "draws(stata) reproduces the bootstrap on the expanded data: `name' (V `dv', mean `dm')"
    else test_fail "expanded-data oracle: `name'" "V `dv' mean `dm' reps `=e(N_reps)'/`n' misreps `=e(N_misreps)'"
end

quietly {

noi di as text "Running civreghdfe vce(bootstrap) checks..."

local s1 "ln_wage (tenure = union hours) ttl_exp"
local s2 "ln_wage (tenure = union hours wks_ue) ttl_exp"

capture which ivreghdfe
if _rc test_skip "civreghdfe bootstrap oracles" "ivreghdfe is not installed"
else {
    print_section "Against the bootstrap on the expanded data"

    _civbs_data
    civreghdfe `s1', absorb(idcode year) vce(bootstrap, reps(20) seed(1) draws(stata) nodots)
    estimates store ct
    keep if e(sample)
    _civbs_oracle, reps(20) seed(1) spec(`s1') opts(absorb(idcode year))
    _civbs_check "2SLS, observations" 1e-9

    _civbs_data
    civreghdfe `s1', absorb(idcode year) liml vce(bootstrap, reps(20) seed(2) draws(stata) cluster(idcode) nodots)
    estimates store ct
    keep if e(sample)
    _civbs_oracle, reps(20) seed(2) spec(`s1') cluster(idcode) opts(absorb(idcode year) liml)
    * (LIML's eigenvalue to about 1e-9 on data held differently)
    _civbs_check "LIML, clusters" 1e-7

    * the moment covariance on the drawn copies, each its own cluster
    _civbs_data
    civreghdfe `s2', absorb(idcode) gmm2s vce(bootstrap, reps(20) seed(3) draws(stata) cluster(idcode) nodots)
    estimates store ct
    keep if e(sample)
    _civbs_oracle, reps(20) seed(3) spec(`s2') cluster(idcode) idcl opts(absorb(idcode) gmm2s cluster(nid))
    _civbs_check "GMM2S, clusters (idcluster)" 1e-9

    * center: each drawn copy of a cluster is centered
    _civbs_data
    civreghdfe `s2', absorb(idcode) gmm2s center vce(bootstrap, reps(20) seed(3) draws(stata) cluster(idcode) nodots)
    estimates store ct
    keep if e(sample)
    _civbs_oracle, reps(20) seed(3) spec(`s2') cluster(idcode) idcl opts(absorb(idcode) gmm2s cluster(nid) center)
    _civbs_check "GMM2S, center, clusters (idcluster)" 1e-9

    _civbs_data
    civreghdfe `s2', absorb(idcode) gmm2s center vce(bootstrap, reps(20) seed(5) draws(stata) nodots)
    estimates store ct
    keep if e(sample)
    _civbs_oracle, reps(20) seed(5) spec(`s2') opts(absorb(idcode) gmm2s robust center)
    _civbs_check "GMM2S, center, observations" 1e-9

    * aweights, one absorbed effect (the weights the projection and the
    * effects' counts use must agree), robust moment covariance
    _civbs_data
    civreghdfe `s2' [aw=w], absorb(idcode) gmm2s vce(bootstrap, reps(20) seed(4) draws(stata) nodots)
    estimates store ct
    keep if e(sample)
    _civbs_oracle, reps(20) seed(4) spec(`s2' [aw=w]) opts(absorb(idcode) gmm2s robust)
    _civbs_check "GMM2S, aweights, observations" 1e-9

    _civbs_data
    gen byte st = mod(idcode, 2)
    civreghdfe ln_wage (tenure = union hours) ttl_exp age, partial(age) absorb(idcode) fuller(1) ///
        vce(bootstrap, reps(20) seed(5) draws(stata) cluster(idcode) strata(st) nodots)
    estimates store ct
    keep if e(sample)
    _civbs_oracle, reps(20) seed(5) spec(ln_wage (tenure = union hours) ttl_exp age) cluster(idcode) ///
        strata(st) opts(partial(age) absorb(idcode) fuller(1))
    _civbs_check "Fuller, partial(), strata and clusters" 1e-9

    _civbs_data
    civreghdfe ln_wage (ttl_exp = age hours) tenure [pw=w], absorb(idcode) cue ///
        vce(bootstrap, reps(10) seed(6) draws(stata) nodots)
    estimates store ct
    keep if e(sample)
    _civbs_oracle, reps(10) seed(6) spec(ln_wage (ttl_exp = age hours) tenure [pw=w]) opts(absorb(idcode) cue robust)
    * (two optimizers)
    _civbs_check "CUE, pweights" 1e-5

    * A weakly identified CUE model: some replicates start where the
    * objective is not convex (two of these ten ended at worse optima before
    * the absolute-eigenvalue Newton step)
    _civbs_data
    civreghdfe `s2', absorb(idcode) cue vce(bootstrap, reps(10) seed(6) draws(stata) nodots)
    estimates store ct
    keep if e(sample)
    _civbs_oracle, reps(10) seed(6) spec(`s2') opts(absorb(idcode) cue robust)
    _civbs_check "CUE, weakly identified" 1e-5
}

print_section "Results and reproducibility"

* fweights with clusters: the clusters drawn are those of the expanded data
_civbs_data
gen fw = 1 + mod(_n, 3)
civreghdfe `s1' [fw=fw], absorb(idcode year) vce(bootstrap, reps(20) seed(9) cluster(idcode) nodots)
matrix V1 = e(V)
expand fw
civreghdfe `s1', absorb(idcode year) vce(bootstrap, reps(20) seed(9) cluster(idcode) nodots)
if mreldif(V1, e(V)) < 1e-10 test_pass "fweights with clusters: the expanded data's bootstrap"
else test_fail "fweights, clusters" "reldif `=mreldif(V1, e(V))'"

* draws(fast): reproducible from the seed
_civbs_data
civreghdfe `s1', absorb(idcode) vce(bootstrap, reps(20) seed(10) draws(fast) nodots)
matrix A = e(V)
civreghdfe `s1', absorb(idcode) vce(bootstrap, reps(20) seed(10) draws(fast) nodots)
matrix B = e(V)
civreghdfe `s1', absorb(idcode) vce(bootstrap, reps(20) seed(11) draws(fast) nodots)
if mreldif(A, B) == 0 & mreldif(A, e(V)) > 0 test_pass "draws(fast): reproducible from the seed"
else test_fail "draws(fast) seed" "same-seed reldif `=mreldif(A, B)'"

* what vce(bootstrap) posts; the base VCE's covariance in e(V_modelbased)
* and its diagnostics (cluster on the bootstrap's cluster(), else robust)
_civbs_data
foreach base in "robust" "cluster idcode" {
    local bopt = cond("`base'" == "robust", "", "cluster(idcode)")
    civreghdfe `s1', absorb(idcode year) vce(`base')
    matrix Vb = e(V)
    local idst = e(idstat)
    local jst = e(j)
    local kpf = e(widstat)
    civreghdfe `s1', absorb(idcode year) vce(bootstrap, reps(20) seed(12) `bopt' nodots)
    local ok = ("`e(vce)'" == "bootstrap" & "`e(vcetype)'" == "Bootstrap" & "`e(prefix)'" == "bootstrap" ///
        & e(N_reps) == 20 & e(N_misreps) == 0 & e(df_r) == . & e(chi2) < . & e(bs_version) == 3 ///
        & "`e(rngstate)'" != "" & "`e(draws)'" == "stata" & "`e(chi2type)'" == "Wald")
    foreach m in b_bs reps bias se z0 ci_normal ci_percentile ci_bc boot_status {
        capture confirm matrix e(`m')
        if _rc local ok = 0
    }
    if `ok' & mreldif(e(V_modelbased), Vb) < 1e-12 & reldif(e(idstat), `idst') < 1e-12 & ///
        reldif(e(j), `jst') < 1e-12 & reldif(e(widstat), `kpf') < 1e-12 ///
        test_pass "vce(bootstrap) posts e() as Stata's bootstrap does; base vce(`base') in e(V_modelbased) and the diagnostics"
    else test_fail "e() with base vce(`base')" "vce=`e(vce)' vcetype=`e(vcetype)' N_reps=`e(N_reps)' df_r=`e(df_r)'"
}
capture noisily estat bootstrap, all
if !_rc test_pass "estat bootstrap after civreghdfe, vce(bootstrap)"
else test_fail "estat bootstrap" "rc=`=_rc'"
capture noisily civreghdfe
if !_rc & "`e(vce)'" == "bootstrap" test_pass "replay after vce(bootstrap)"
else test_fail "replay" "rc=`=_rc'"

* ivreg2's collinearity rerun bootstraps the final model once
_civbs_data
gen double ttl2 = 2 * ttl_exp
civreghdfe `s1' ttl2, absorb(idcode) vce(bootstrap, reps(20) seed(13) nodots)
local a1 = _se[tenure]
local a2 = _se[ttl_exp]
local cl `e(collin)'
civreghdfe `s1', absorb(idcode) vce(bootstrap, reps(20) seed(13) nodots)
local d = max(reldif(`a1', _se[tenure]), reldif(`a2', _se[ttl_exp]))
if `d' < 1e-12 & "`cl'" == "ttl2" test_pass "the collinearity rerun bootstraps the final model"
else test_fail "rerun" "reldif `d' collin `cl'"

print_section "Errors"

_civbs_data
tsset idcode year
matrix b0 = (0.1, 0.1)
foreach bad in "vce(bootstrap) bw(2)" "vce(bootstrap) dkraay(2)" "vce(bootstrap) kiefer" ///
    "vce(bootstrap) b0(b0)" "vce(bootstrap, reps(1))" "vce(bootstrap, cluster(idcode year))" ///
    "robust vce(bootstrap)" {
    capture civreghdfe `s1', absorb(idcode) `bad'
    if _rc == 198 test_pass "civreghdfe refuses `bad'"
    else test_fail "civreghdfe `bad'" "rc=`=_rc'"
}
* GMM2S needs a moment covariance each replicate can re-estimate
capture civreghdfe `s1', absorb(idcode, savefe) gmm2s vce(cluster idcode year) fevce(bootstrap)
if _rc == 198 test_pass "fevce(bootstrap) with GMM2S and two-way clustering is refused"
else test_fail "gmm2s two-way fevce" "rc=`=_rc'"
capture drop __hdfe1__

noi print_summary "civreghdfe_bootstrap"
}

    global CTOOLS_TEST_COMPLETE "checks"
