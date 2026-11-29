* cppmlhdfe, vce(bootstrap).
* Oracle: the bootstrap prefix on cppmlhdfe itself with the same seed
* (draws(stata) reproduces bsample's draws), saving the replicates in
* double. The prefix refits each replicate from scratch; the plugin
* warm-starts from the full fit, so the two agree to the IRLS tolerance.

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

print_section "Parity with the bootstrap prefix (draws(stata))"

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
    local popts = cond(`"`design'"' == "", "", `"`design'"')
    bootstrap _b, reps(25) seed(41) `popts' nodots saving(`bsr', double): cppmlhdfe `model' nolog
    matrix V2 = e(V)
    local reps2 = e(N_reps)
    local mis2 = e(N_misreps)
    local state2 = c(rngstate)
    if mreldif(V1, V2) < 1e-8 & `reps1' == `reps2' & `mis1' == `mis2' & "`state1'" == "`state2'" ///
        test_pass "`label': e(V), N_reps, N_misreps and RNG state equal the prefix's"
    else test_fail "`label'" "mreldif `=mreldif(V1, V2)'; reps `reps1'/`reps2'; misreps `mis1'/`mis2'; state `=("`state1'"=="`state2'")'"
}

* An independent estimator: the prefix on ppmlhdfe (its own IRLS, cold
* starts and convergence rule), equal to its tolerance
capture which ppmlhdfe
if _rc test_skip "parity with ppmlhdfe" "ppmlhdfe is not installed"
else {
    _pb_data
    cppmlhdfe y x1 x2, absorb(id t) vce(bootstrap, reps(25) seed(44) draws(stata) cluster(cl) nodots)
    matrix V1 = e(V)
    tempfile bsr
    bootstrap _b, reps(25) seed(44) cluster(cl) nodots saving(`bsr', double): ppmlhdfe y x1 x2, absorb(id t)
    matrix V2 = e(V)
    if mreldif(V1, V2) < 1e-6 test_pass "clusters: e(V) equals the prefix on ppmlhdfe (mreldif `=string(mreldif(V1, V2), "%9.2e")')"
    else test_fail "ppmlhdfe parity" "mreldif `=mreldif(V1, V2)'"
}

print_section "Outputs, modes and errors"

* draws(fast): reproducible from the seed, independent of threads
_pb_data
cppmlhdfe y x1 x2, absorb(id t) vce(bootstrap, reps(30) seed(42) draws(fast) nodots)
matrix Va = e(V)
cppmlhdfe y x1 x2, absorb(id t) vce(bootstrap, reps(30) seed(42) draws(fast) nodots) threads(1)
matrix Vb = e(V)
if mreldif(Va, Vb) == 0 test_pass "draws(fast): same seed, same e(V), with any thread count"
else test_fail "draws(fast)" "mreldif `=mreldif(Va, Vb)'"

* e(): what vce(bootstrap) posts; e(b) is the fit's
cppmlhdfe y x1 x2, absorb(id t)
matrix b0 = e(b)
matrix V0 = e(V)
cppmlhdfe y x1 x2, absorb(id t) vce(bootstrap, reps(30) seed(43) nodots)
local ok = mreldif(b0, e(b)) == 0 & mreldif(V0, e(V_modelbased)) == 0 & "`e(vce)'" == "bootstrap" & ///
    "`e(vcetype)'" == "Bootstrap" & e(N_reps) == 30 & "`e(prefix)'" == "bootstrap" & "`e(rngstate)'" != ""
capture noisily estat bootstrap, percentile
local rc1 = _rc
capture noisily cppmlhdfe
if `ok' & `rc1' == 0 & _rc == 0 test_pass "e(b) the fit's, e(V_modelbased) the robust V; estat bootstrap and replay"
else test_fail "posted results" "ok `ok' estat `rc1' replay `=_rc'"

* mse: the variance about e(b)
cppmlhdfe y x1 x2, absorb(id t) vce(bootstrap, reps(30) seed(43) nodots)
matrix Vd = e(V)
cppmlhdfe y x1 x2, absorb(id t) vce(bootstrap, reps(30) seed(43) mse nodots)
matrix Vm = e(V)
matrix bias = e(bias)
local x = Vm[1, 1] - Vd[1, 1] * 29 / 30 - bias[1, 1]^2
if abs(`x') < 1e-12 * Vm[1, 1] test_pass "mse: V = (R-1)/R V + bias^2"
else test_fail "mse" "difference `x'"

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
if mreldif(V1, V2) < 1e-8 test_pass "fweighted clusters: e(V) equals the prefix on the expanded data"
else test_fail "fweighted clusters" "mreldif `=mreldif(V1, V2)'"

* fweighted rows: the observations they stand for are drawn, and a row
* weighs what was drawn of it (drawing each row as one unit weighted by its
* fweight gave an SE 3.7 times the expanded data's here)
sysuse auto, clear
gen fw = cond(mod(_n, 4) == 0, 30, 1)
cppmlhdfe price mpg weight [fw=fw], absorb(foreign) vce(bootstrap, reps(300) seed(1) nodots)
local bias = el(e(bias), 1, 1)
local se = _se[mpg]
expand fw
cppmlhdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(300) seed(1) nodots)
if abs(`bias') < 4 * `se' / sqrt(300) & abs(`se' / _se[mpg] - 1) < 0.2 ///
    test_pass "fweighted rows: replicates centered on e(b), SEs as the expanded data's"
else test_fail "fweighted rows" "bias `bias' se `se' vs expanded `=_se[mpg]'"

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
