* cppmlhdfe, wildbootstrap(): the score bootstrap.
* Reference: boottest 4.5.5 after poisson
* with the effects as dummies, same seed: p-values must be equal. boottest
* takes the ML scores unweighted, which with fweights disagrees with its
* own result on the expanded data; cppmlhdfe weights them, and is compared
* with boottest on the expanded data. boottest computes no intervals after
* ML; the bounds are checked through its p-value just inside and outside.

do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/bootstrap_reference.do"

quietly {

noi di as text "Running cppmlhdfe wildbootstrap() checks..."

capture program drop _pw_data
program define _pw_data
    clear
    set seed 82
    set obs 360
    gen id = ceil(_n / 6)
    gen t = mod(_n - 1, 6) + 1
    gen cl = ceil(id / 2)
    gen x1 = rnormal()
    gen x2 = rnormal() + id / 60
    gen off = rnormal() / 5
    gen fw = 1 + mod(_n, 3)
    gen obs = _n
    gen double y = rpoisson(exp(0.08 * x1 - 0.04 * x2 + mod(id, 5) / 4 + t / 10 + off))
end

capture which boottest
if _rc {
    test_skip "wildbootstrap() against boottest" "boottest is not installed"
}
else {

    * label | cppmlhdfe model | poisson model | options for both
    local d1 "clusters|absorb(id) vce(cluster cl)|i.id, vce(cluster cl)|weighttype(rademacher)"
    local d2 "two effects, Webb|absorb(id t) vce(cluster cl)|i.id i.t, vce(cluster cl)|weighttype(webb)"
    local d3 "offset, normal|absorb(id) vce(cluster cl) offset(off)|i.id, vce(cluster cl) offset(off)|weighttype(normal)"
    * (boottest 4.5.5 fails with r(3200) after poisson, vce(robust); a
    * cluster per observation is the same bootstrap)
    local d4 "observation clusters, Mammen|absorb(t) vce(cluster obs)|i.t, vce(cluster obs)|weighttype(mammen)"
    local d5 "equal-tailed, gamma|absorb(id) vce(cluster cl)|i.id, vce(cluster cl)|weighttype(gamma) ptype(equaltail)"
    forvalues d = 1/5 {
        gettoken label rest : d`d', parse("|")
        gettoken bar rest : rest, parse("|")
        gettoken cmodel rest : rest, parse("|")
        gettoken bar rest : rest, parse("|")
        gettoken pmodel rest : rest, parse("|")
        gettoken bar opts : rest, parse("|")
        _pw_data
        cppmlhdfe y x1 x2, `cmodel' wildbootstrap(reps(199) seed(61) `opts' nodots)
        matrix P = e(wb_p)
        poisson y x1 x2 `pmodel'
        bsref_boottest, coef(x1) opts(reps(199) seed(61) `opts')
        local p1 = r(p)
        bsref_boottest, coef(x2) opts(reps(199) seed(61) `opts')
        if abs(`p1' - P[1, 1]) < 1e-12 & abs(r(p) - P[1, 2]) < 1e-12 ///
            test_pass "`label': p-values equal boottest's"
        else test_fail "`label'" "p `=P[1,1]' `=P[1,2]' vs `p1' `r(p)'"
    }

    * vce(robust) is the bootstrap with a cluster per observation
    _pw_data
    cppmlhdfe y x1 x2, absorb(t) vce(robust) wildbootstrap(reps(199) seed(61) weighttype(mammen) nodots)
    matrix Pr = e(wb_p)
    cppmlhdfe y x1 x2, absorb(t) vce(cluster obs) wildbootstrap(reps(199) seed(61) weighttype(mammen) nodots)
    if mreldif(Pr, e(wb_p)) == 0 & e(wb_N_clust) == _N test_pass "vce(robust): one weight per observation, as vce(cluster obs)"
    else test_fail "robust" "mreldif `=mreldif(Pr, e(wb_p))'"

    * fweights: boottest on the expanded data
    _pw_data
    cppmlhdfe y x1 x2 [fw=fw], absorb(id) vce(cluster cl) wildbootstrap(reps(199) seed(62) nodots)
    matrix P = e(wb_p)
    expand fw
    poisson y x1 x2 i.id, vce(cluster cl)
    bsref_boottest, coef(x1) opts(reps(199) seed(62))
    local p1 = r(p)
    bsref_boottest, coef(x2) opts(reps(199) seed(62))
    if abs(`p1' - P[1, 1]) < 1e-12 & abs(r(p) - P[1, 2]) < 1e-12 ///
        test_pass "fweights: p-values equal boottest's on the expanded data"
    else test_fail "fweights" "p `=P[1,1]' `=P[1,2]' vs `p1' `r(p)'"

    * Enumeration: 8 clusters, all 256 sign vectors, no draw
    _pw_data
    keep if cl <= 8
    set seed 63
    local state0 = c(rngstate)
    cppmlhdfe y x1 x2, absorb(id) vce(cluster cl) wildbootstrap(nodots)
    local same = (c(rngstate) == "`state0'")
    matrix P = e(wb_p)
    local reps = e(wb_reps)
    local enum = e(wb_enumerated)
    poisson y x1 x2 i.id, vce(cluster cl)
    bsref_boottest, coef(x1) opts(reps(999))
    if `enum' == 1 & `reps' == 256 & r(reps) == 256 & `same' & abs(r(p) - P[1, 1]) < 1e-12 ///
        test_pass "enumeration: 256 sign vectors, RNG state unchanged, p equals boottest's"
    else test_fail "enumeration" "enum `enum' reps `reps'/`r(reps)' same `same' p `=P[1,1]' vs `r(p)'"

    * Intervals (ci): boottest's p-value 1e-3 se inside each bound exceeds
    * the level, and 1e-3 se outside does not
    _pw_data
    cppmlhdfe y x1 x2, absorb(id) vce(cluster cl) wildbootstrap(reps(199) seed(64) ci coefs(x1) nodots)
    matrix CI = e(wb_ci)
    local se = _se[x1]
    poisson y x1 x2 i.id, vce(cluster cl)
    local bad
    foreach side in 1 2 {
        local x = CI[1, `side']
        local dir = cond(`side' == 1, 1, -1)
        bsref_boottest, coef(x1) value(`=string(`x' + `dir' * 1e-3 * `se', "%21.17g")') opts(reps(199) seed(64))
        local pin = r(p)
        bsref_boottest, coef(x1) value(`=string(`x' - `dir' * 1e-3 * `se', "%21.17g")') opts(reps(199) seed(64))
        * a failed boottest call returns p = ., which must not count as inside
        if !(`pin' < . & `pin' > 0.05 & r(p) <= 0.05) local bad `bad' side`side'=`pin'/`r(p)'
    }
    if "`bad'" == "" test_pass "ci: the bounds are where boottest's p-value crosses the level"
    else test_fail "ci bounds" "`bad'"
}


_pw_data
cppmlhdfe y x1 x2, absorb(id) vce(cluster cl)
matrix b0 = e(b)
matrix V0 = e(V)
cppmlhdfe y x1 x2, absorb(id) vce(cluster cl) wildbootstrap(reps(49) seed(65) coefs(x2) nodots) nowildtable
local ok = mreldif(b0, e(b)) == 0 & mreldif(V0, e(V)) == 0 & "`e(wb_coefs)'" == "x2" & ///
    colsof(e(wb_p)) == 1 & "`e(wb_method)'" == "score" & e(wb_reps) == 49
capture confirm matrix e(wb_ci)
local noci = _rc != 0
set seed 65
local s65 = c(rngstate)
local ok = `ok' & "`e(wb_rngstate)'" == "`s65'"
capture noisily cppmlhdfe
local rc1 = _rc
capture noisily cppmlhdfe, nowildtable
if `ok' & `noci' & `rc1' == 0 & _rc == 0 ///
    test_pass "e(b), e(V) unchanged; coefs(); no intervals by default; e(wb_rngstate); replay"
else test_fail "outputs" "ok `ok' noci `noci' replay `rc1' `=_rc'"

* With fevce(bootstrap): the score bootstrap first, then the pairs
* replicates, each as alone
cppmlhdfe y x1 x2, absorb(fid=id) vce(cluster cl) fevce(bootstrap, reps(20) seed(66) nodots)
rename fid_se se_alone
drop fid
cppmlhdfe y x1 x2, absorb(id) vce(cluster cl) wildbootstrap(reps(99) seed(67) nodots)
matrix Pw = e(wb_p)
cppmlhdfe y x1 x2, absorb(fid=id) vce(cluster cl) wildbootstrap(reps(99) seed(67) nodots) ///
    fevce(bootstrap, reps(20) seed(66) nodots)
count if reldif(fid_se, se_alone) > 1e-12
if r(N) == 0 & mreldif(Pw, e(wb_p)) == 0 test_pass "wildbootstrap() with fevce(bootstrap): each as alone"
else test_fail "wild with fevce" "rows `r(N)'; p `=mreldif(Pw, e(wb_p))'"

* Refusals
local e1 "absorb(id) vce(bootstrap, reps(10) seed(1)) wildbootstrap(seed(1))"
local e2 "absorb(id) vce(cluster cl) wildbootstrap(seed(1) nonull)"
local e3 "absorb(id) vce(cluster cl t) wildbootstrap(seed(1))"
local e4 "absorb(t) vce(robust) wildbootstrap(seed(1)) [fw=fw]"
local e5 "absorb(id) vce(cluster cl) wildbootstrap(seed(1) weighttype(uniform))"
local e6 "absorb(id) vce(cluster cl) wildbootstrap(seed(1) coefs(off))"
forvalues e = 1/6 {
    local opts `e`e''
    local wexp
    if strpos("`opts'", "[fw=fw]") {
        local wexp [fw=fw]
        local opts = subinstr("`opts'", "[fw=fw]", "", 1)
    }
    _pw_data
    capture cppmlhdfe y x1 x2 `wexp', `opts'
    if _rc == 198 test_pass "refuses: `e`e''"
    else test_fail "refuses: `e`e''" "rc=`=_rc'"
}

* fweights under vce(robust) with bootcluster(): each row stands for its
* weight's copies, each a vce() group of its own, so the wild bootstrap must
* equal the same model on the expanded data (it used to square the weights).
clear
set seed 12345
set obs 400
gen g = ceil(_n/10)
gen id = ceil(_n/20)
gen f = 1 + mod(_n, 3)
gen z = rnormal()
gen z2 = rnormal()
gen u = rnormal()
gen x = z + 0.5*z2 + u + rnormal()
gen x2 = rnormal()
gen y = 1 + 0.5*x + x2 + u + rnormal()*(1 + abs(z))
gen cnt = rpoisson(exp(0.1*x + 0.3*x2))
preserve
quietly cppmlhdfe cnt x x2 [fw=f], absorb(id) vce(robust) wildbootstrap(bootcluster(g) reps(999) seed(7) ci)
matrix fw_p = e(wb_p)
matrix fw_ci = e(wb_ci)
expand f
quietly cppmlhdfe cnt x x2, absorb(id) vce(robust) wildbootstrap(bootcluster(g) reps(999) seed(7) ci)
matrix ex_p = e(wb_p)
matrix ex_ci = e(wb_ci)
restore
if mreldif(fw_p, ex_p) < 1e-7 & mreldif(fw_ci, ex_ci) < 1e-6 test_pass "robust wild bootstrap with fweights equals expanded data"
else test_fail "robust wild bootstrap with fweights equals expanded data" "p `=mreldif(fw_p, ex_p)' ci `=mreldif(fw_ci, ex_ci)'"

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
foreach spec in "wildbootstrap(bootcluster(hd_g) reps(19) seed(1) nodots)" {
    capture cppmlhdfe y x, absorb(id) vce(robust) `spec'
    local rc_in = _rc
    capture cppmlhdfe y x if _n > 2, absorb(id) vce(robust) `spec'
    if `rc_in' == 459 & _rc == 0 test_pass "missing resampling values: `spec'"
    else test_fail "missing resampling values: `spec'" "rc `rc_in' and `=_rc'"
}

noi print_summary "cppmlhdfe_wild"
}

    global CTOOLS_TEST_COMPLETE "checks"
