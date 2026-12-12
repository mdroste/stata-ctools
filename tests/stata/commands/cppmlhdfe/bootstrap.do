* cppmlhdfe, vce(bootstrap).
* Oracles: the bootstrap prefix with the same seed (draws(stata) reproduces
* bsample's draws), saving the replicates in double, around cppmlhdfe itself
* (the draws, missing replicates and RNG state, to the IRLS tolerance: the
* prefix refits each replicate from scratch, the plugin warm-starts from the
* full fit) and around ppmlhdfe (an independent IRLS, to its tolerance).

do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/bootstrap_reference.do"

quietly {

noi di as text "Running cppmlhdfe vce(bootstrap) checks..."

capture program drop _pb_data
program define _pb_data
    clear
    set seed 77
    set obs 720
    gen id = ceil(_n / 6)
    gen t = mod(_n - 1, 6) + 1
    gen cl = ceil(id / 4)
    gen str = mod(cl, 3)
    gen x1 = rnormal()
    gen x2 = rnormal() + id / 100
    gen off = rnormal() / 5
    gen double y = rpoisson(exp(0.3 * x1 - 0.2 * x2 + mod(id, 7) / 5 + t / 10 + off))
    * ids with a single positive outcome: replicates that miss it lose the id
    replace y = 0 if mod(id, 17) == 0 & t > 1
    * a dummy present in few rows: some replicates omit it
    gen rare = inlist(_n, 3, 200, 450)
    * a regressor positive only where y = 0 in a few rows (ReLU separation
    * in replicates that draw those rows without the others)
    gen sepx = (y == 0 & mod(_n, 97) == 0)
end


local d1 "observations|y x1 x2, absorb(id t)|"
local d2 "clusters|y x1 x2, absorb(id t)|cluster(cl)"
local d3 "strata and clusters|y x1 x2, absorb(id t)|strata(str) cluster(cl)"
local d4 "offset, rare dummy|y x1 x2 rare, absorb(id t) offset(off)|cluster(cl)"
local d5 "separating regressor|y x1 sepx, absorb(id t)|"
forvalues d = 1/5 {
    gettoken label rest : d`d', parse("|")
    gettoken bar rest : rest, parse("|")
    gettoken model rest : rest, parse("|")
    gettoken bar design : rest, parse("|")
    local design = strtrim(`"`design'"')
    _pb_data
    cppmlhdfe `model' vce(bootstrap, reps(25) seed(41) draws(stata) `design' nodots)
    matrix V1 = e(V)
    matrix b1 = e(b)
    local reps1 = e(N_reps)
    local mis1 = e(N_misreps)
    local state1 = c(rngstate)
    tempfile bsr
    bootstrap _b, reps(25) seed(41) `design' nodots saving(`bsr', double): cppmlhdfe `model' nolog
    matrix V2 = e(V)
    local reps2 = e(N_reps)
    local mis2 = e(N_misreps)
    local state2 = c(rngstate)
    _pb_data
    bootstrap _b, reps(25) seed(41) `design' nodots saving(`bsr', double replace): ppmlhdfe `model'
    matrix V3 = e(V)
    local mis3 = e(N_misreps)
    if mreldif(V1, V2) < 1e-8 & mreldif(V1, V3) < 1e-6 & `reps1' == `reps2' & `mis1' == `mis2' & ///
        `mis1' == `mis3' & "`state1'" == "`state2'" ///
        test_pass "`label': e(V), N_reps, N_misreps and RNG state equal the prefix's"
    else test_fail "`label': e(V), N_reps, N_misreps and RNG state equal the prefix's" "mreldif `=mreldif(V1, V2)' (ppmlhdfe `=mreldif(V1, V3)'); reps `reps1'/`reps2'; misreps `mis1'/`mis2'/`mis3'; state `=("`state1'"=="`state2'")'"
}

* An independent estimator: the prefix on ppmlhdfe (its own IRLS, cold
* starts and convergence rule), equal to its tolerance
_pb_data
cppmlhdfe y x1 x2, absorb(id t) vce(bootstrap, reps(25) seed(44) draws(stata) cluster(cl) nodots)
matrix V1 = e(V)
tempfile bsr
bootstrap _b, reps(25) seed(44) cluster(cl) nodots saving(`bsr', double): ppmlhdfe y x1 x2, absorb(id t)
matrix V2 = e(V)
if mreldif(V1, V2) < 1e-6 test_pass "clusters: e(V) equals the prefix on ppmlhdfe"
else test_fail "clusters: e(V) equals the prefix on ppmlhdfe" "mreldif `=mreldif(V1, V2)'"


* draws(fast): reproducible from the seed, independent of threads
_pb_data
cppmlhdfe y x1 x2, absorb(id t) vce(bootstrap, reps(30) seed(42) draws(fast) nodots)
matrix Va = e(V)
cppmlhdfe y x1 x2, absorb(id t) vce(bootstrap, reps(30) seed(42) draws(fast) nodots) threads(1)
matrix Vb = e(V)
cppmlhdfe y x1 x2, absorb(id t) vce(bootstrap, reps(30) seed(142) draws(fast) nodots)
if mreldif(Va, Vb) == 0 & mreldif(Va, e(V)) > 0 test_pass "draws(fast): same seed, same e(V), with any thread count"
else test_fail "draws(fast): same seed, same e(V), with any thread count" "same seed mreldif `=mreldif(Va, Vb)'; another seed `=mreldif(Va, e(V))'"

* e(): what vce(bootstrap) posts; e(b) is the fit's. The summaries estat
* bootstrap and the replay table read (e(b_bs), e(bias), e(se), e(z0) and the
* intervals) are the prefix's around ppmlhdfe, same seed and draws.
cppmlhdfe y x1 x2, absorb(id t)
matrix b0 = e(b)
matrix V0 = e(V)
bootstrap _b, reps(30) seed(43) nodots: ppmlhdfe y x1 x2, absorb(id t)
local worst = 0
foreach m in V b_bs bias se z0 ci_normal ci_percentile ci_bc {
    matrix pf_`m' = e(`m')
}
cppmlhdfe y x1 x2, absorb(id t) vce(bootstrap, reps(30) seed(43) nodots)
foreach m in V b_bs bias se z0 ci_normal ci_percentile ci_bc {
    local worst = max(`worst', mreldif(pf_`m', e(`m')))
}
local ok = mreldif(b0, e(b)) == 0 & mreldif(V0, e(V_modelbased)) == 0 & "`e(vce)'" == "bootstrap" & ///
    "`e(vcetype)'" == "Bootstrap" & e(N_reps) == 30 & "`e(prefix)'" == "bootstrap" & "`e(rngstate)'" != "" & ///
    `worst' < 1e-6
tempname fit_table
matrix `fit_table' = r(table)
capture noisily estat bootstrap, percentile
local rc1 = _rc
capture noisily cppmlhdfe
local rc2 = _rc
if !`rc2' local ok = `ok' & mreldif(r(table), `fit_table') == 0
if `ok' & `rc1' == 0 & `rc2' == 0 test_pass "e(b) the fit's, e(V_modelbased) the robust V; estat bootstrap and replay"
else test_fail "e(b) the fit's, e(V_modelbased) the robust V; estat bootstrap and replay" "ok `ok' (prefix summaries `worst') estat `rc1' replay `rc2'"

* mse: the variance about e(b), as the prefix's mse around ppmlhdfe
bootstrap _b, reps(30) seed(43) mse nodots: ppmlhdfe y x1 x2, absorb(id t)
matrix Vpf = e(V)
cppmlhdfe y x1 x2, absorb(id t) vce(bootstrap, reps(30) seed(43) nodots)
matrix Vd = e(V)
cppmlhdfe y x1 x2, absorb(id t) vce(bootstrap, reps(30) seed(43) mse nodots)
matrix Vm = e(V)
matrix bias = e(bias)
local x = Vm[1, 1] - Vd[1, 1] * 29 / 30 - bias[1, 1]^2
if abs(`x') < 1e-12 * Vm[1, 1] & mreldif(Vm, Vpf) < 1e-6 test_pass "mse: V = (R-1)/R V + bias^2"
else test_fail "mse: V = (R-1)/R V + bias^2" "difference `x'; prefix mreldif `=mreldif(Vm, Vpf)'"

* fweights with clusters: the bootstrap of the expanded data, whose clusters
* are drawn with all their copies (the prefix, same seed and draws). Each
* drawn copy of a row counts once for the singleton rule, as cppmlhdfe and
* ppmlhdfe count fweighted rows.
_pb_data
gen fw = 1 + mod(_n, 3)
cppmlhdfe y x1 x2 [fw=fw], absorb(id t) vce(bootstrap, reps(25) seed(45) draws(stata) cluster(cl) nodots)
matrix V1 = e(V)
expand fw
tempfile bsr
bootstrap _b, reps(25) seed(45) cluster(cl) nodots saving(`bsr', double): cppmlhdfe y x1 x2, absorb(id t) nolog
matrix V2 = e(V)
bootstrap _b, reps(25) seed(45) cluster(cl) nodots saving(`bsr', double replace): ppmlhdfe y x1 x2, absorb(id t)
matrix V3 = e(V)
if mreldif(V1, V2) < 1e-8 & mreldif(V1, V3) < 1e-6 test_pass "fweighted clusters: e(V) equals the prefix on the expanded data"
else test_fail "fweighted clusters: e(V) equals the prefix on the expanded data" "mreldif `=mreldif(V1, V2)' (ppmlhdfe `=mreldif(V1, V3)')"

* fweighted rows: the observations they stand for are drawn, and a row
* weighs what was drawn of it (drawing each row as one unit weighted by its
* fweight gave an SE 3.7 times the expanded data's here). The draws are
* bsample's on the expanded data in expand's order, so the replicates are the
* prefix's there, around ppmlhdfe.
sysuse auto, clear
gen fw = cond(mod(_n, 4) == 0, 30, 1)
cppmlhdfe price mpg weight [fw=fw], absorb(foreign) vce(bootstrap, reps(300) seed(1) nodots)
matrix V1 = e(V)
matrix B1 = e(b_bs)
local s1 = c(rngstate)
expand fw
bootstrap _b, reps(300) seed(1) nodots: ppmlhdfe price mpg weight, absorb(foreign)
local s2 = c(rngstate)
if mreldif(V1, e(V)) < 1e-6 & mreldif(B1, e(b_bs)) < 1e-6 & "`s1'" == "`s2'" ///
    test_pass "fweighted rows: replicates centered on e(b), SEs as the expanded data's"
else test_fail "fweighted rows: replicates centered on e(b), SEs as the expanded data's" "V `=mreldif(V1, e(V))' b_bs `=mreldif(B1, e(b_bs))' rng `=("`s1'" == "`s2'")'"

* Refusals
foreach bad in "absorb(id t) vce(bootstrap, seed(1)) tagsep(ts)" ///
    "absorb(id t) vce(bootstrap, seed(1) cluster(cl t))" {
    _pb_data
    capture cppmlhdfe y x1 x2, `bad'
    if _rc == 198 test_pass "refuses: `bad'"
    else test_fail "refuses: `bad'" "rc=`=_rc'"
}
_pb_data
capture cppmlhdfe y, absorb(id t) vce(bootstrap, seed(1))
if _rc == 198 test_pass "refuses: no regressor"
else test_fail "refuses: no regressor" "rc=`=_rc'"

noi print_summary "cppmlhdfe_bootstrap"
}

    global CTOOLS_TEST_COMPLETE "checks"
