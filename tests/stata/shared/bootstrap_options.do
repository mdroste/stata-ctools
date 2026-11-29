* The pairs-bootstrap options added last:
* saving(), the hidden _bsdraws(), draws(stata) with fweighted rows and with
* observations resampled within strata, fevce(bootstrap, ci), heterogeneous
* slopes in absorb() for every bootstrap, and civreghdfe's savefe and fevce()
* with partial(). Oracles: the bootstrap prefix (same seed), reghdfe and
* ppmlhdfe fitted on each replicate's draws, and the same model without the
* option.

do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/bootstrap_reference.do"

capture program drop _bo_pf_data
program define _bo_pf_data
    clear
    set seed 78
    set obs 480
    gen id = ceil(_n / 6)
    gen t = mod(_n - 1, 6) + 1
    gen cl = ceil(id / 4)
    gen x1 = rnormal()
    gen double y = rpoisson(exp(0.3 * x1 + mod(id, 7) / 5 + t / 10))
end

capture program drop _bo_pctile
program define _bo_pctile
    * Percentile bounds over the replicates f_1..f_R of each row (as
    * e(ci_percentile): _pctile at (100 - level) / 2 and (100 + level) / 2,
    * over the replicates that are not missing) into o_lb and o_ub
    syntax, stub(name) reps(integer) [level(real 95)]
    quietly generate double o_lb = .
    quietly generate double o_ub = .
    mata: _bo_pctile_rows("`stub'", `reps', `level')
end
capture mata: mata drop _bo_pctile_rows()
mata:
void _bo_pctile_rows(string scalar stub, real scalar R, real scalar level)
{
    real matrix F
    real colvector x
    real scalar i, n, p, k
    real rowvector q
    string rowvector names

    names = J(1, R, "")
    for (k = 1; k <= R; k++) names[k] = stub + strofreal(k)
    F = st_data(., names)
    q = ((100 - level) / 2, (100 + level) / 2)
    for (i = 1; i <= rows(F); i++) {
        x = select(F[i, .], F[i, .] :< .)'
        n = rows(x)
        if (n < 2) continue
        x = sort(x, 1)
        // _pctile's default definition
        for (k = 1; k <= 2; k++) {
            p = n * q[k] / 100
            if (p == floor(p)) st_store(i, (k == 1 ? "o_lb" : "o_ub"), (x[p] + x[p + 1]) / 2)
            else st_store(i, (k == 1 ? "o_lb" : "o_ub"), x[floor(p) + 1])
        }
    }
}
end

quietly {

noi di as text "Running bootstrap option checks..."

local have_reghdfe = 1
capture which reghdfe
if _rc local have_reghdfe = 0
local have_ppmlhdfe = 1
capture which ppmlhdfe
if _rc local have_ppmlhdfe = 0

tempfile f1 f2

print_section "saving()"

if `have_reghdfe' {
    * The replicates, names, labels and characteristics bootstrap writes
    * (an omitted regressor included), and bstat reads the file
    sysuse auto, clear
    drop if missing(rep78)
    gen m2 = 2 * mpg
    creghdfe price mpg m2 weight, absorb(rep78) ///
        vce(bootstrap, reps(6) seed(3) draws(stata) cluster(rep78) strata(foreign) saving(`f1', replace) nodots)
    matrix V1 = e(V)
    bootstrap _b, reps(6) seed(3) cluster(rep78) strata(foreign) nodots saving(`f2', replace): ///
        reghdfe price mpg m2 weight, absorb(rep78)
    matrix V2 = e(V)
    preserve
    use `f1', clear
    local n1 = _N
    local v1 : char _dta[N_cluster]
    local s1 : char _dta[N_strata]
    local l1 : variable label _bs_2
    local c1 : char _b_weight[colname]
    unab names1 : _all
    mkmat _all, matrix(R1)
    use `f2', clear
    unab names2 : _all
    mkmat _all, matrix(R2)
    restore
    local ok = ("`names1'" == "`names2'" & `n1' == 6 & "`v1'" == "8" & "`s1'" == "2" & ///
        "`l1'" == "_b[o.m2]" & "`c1'" == "weight")
    if `ok' & mreldif(R1, R2) < 1e-6 & mreldif(V1, V2) < 1e-6 ///
        test_pass "creghdfe saving(): the prefix's replicates, names, labels and characteristics"
    else test_fail "creghdfe saving()" "names `names1' | `names2', N `n1', clusters `v1', strata `s1', label `l1', reps `=mreldif(R1, R2)'"
    capture noisily bstat using `f1'
    if !_rc & mreldif(e(V), V1) < 1e-6 test_pass "bstat reads the saving() file"
    else test_fail "bstat" "rc=`=_rc'"
}

* double: the file's covariance is e(V); every(); more replicates than a
* chunk; a regressor dropped in some replicates is missing there
sysuse auto, clear
gen rare = _n <= 3
creghdfe price mpg rare, absorb(foreign) vce(bootstrap, reps(120) seed(4) saving(`f1', replace double every(7)) nodots)
matrix V1 = e(V)
local nm = e(N_misreps)
preserve
use `f1', clear
local n1 = _N
count if missing(_b_rare) & missing(_b_mpg) & missing(_b_cons)
local nmiss = r(N)
local type : type _b_mpg
drop if missing(_b_rare)
mata: st_matrix("Vf", variance(st_data(., .)))
restore
if `n1' == 120 & `nmiss' == `nm' & `nm' > 0 & "`type'" == "double" & mreldif(V1, Vf) < 1e-12 ///
    test_pass "saving(, double every()): 120 replicates over chunks, failed ones missing, variance = e(V)"
else test_fail "saving(double)" "N `n1' missing `nmiss' vs `nm' type `type' V `=mreldif(V1, Vf)'"
* without replace, an existing file is an error before any work
capture creghdfe price mpg, absorb(foreign) vce(bootstrap, reps(5) seed(4) saving(`f1'))
if _rc == 602 test_pass "saving() without replace refuses an existing file"
else test_fail "saving() replace" "rc=`=_rc'"
* noconstant: no _cons in e(b) or in the file
creghdfe price mpg weight, absorb(foreign) noconstant vce(bootstrap, reps(5) seed(4) saving(`f1', replace) nodots)
local cn : colnames e(b)
preserve
use `f1', clear
unab vars : _all
restore
if "`cn'" == "mpg weight" & "`vars'" == "_b_mpg _b_weight" test_pass "saving() with noconstant"
else test_fail "saving() noconstant" "e(b) `cn', file `vars'"

if `have_ppmlhdfe' {
    sysuse auto, clear
    drop if missing(rep78)
    cppmlhdfe price mpg weight, absorb(rep78) ///
        vce(bootstrap, reps(5) seed(3) draws(stata) strata(foreign) saving(`f1', replace double) nodots)
    matrix V1 = e(V)
    local s1 = c(rngstate)
    bootstrap _b, reps(5) seed(3) strata(foreign) nodots saving(`f2', replace double): ///
        ppmlhdfe price mpg weight, absorb(rep78)
    matrix V2 = e(V)
    local s2 = c(rngstate)
    preserve
    use `f1', clear
    mkmat _all, matrix(R1)
    use `f2', clear
    mkmat _all, matrix(R2)
    restore
    if mreldif(R1, R2) < 1e-7 & mreldif(V1, V2) < 1e-7 & "`s1'" == "`s2'" ///
        test_pass "cppmlhdfe saving(): the prefix's replicates and RNG state"
    else test_fail "cppmlhdfe saving()" "reps `=mreldif(R1, R2)' V `=mreldif(V1, V2)'"
}

webuse nlswork, clear
keep if idcode <= 300
civreghdfe ln_wage (ttl_exp = age hours) tenure, absorb(idcode) ///
    vce(bootstrap, reps(8) seed(8) draws(stata) cluster(idcode) saving(`f1', replace double) nodots)
matrix V1 = e(V)
local cn : colnames e(b)
preserve
use `f1', clear
unab vars : _all
mata: st_matrix("Vf", variance(st_data(., .)))
restore
if "`vars'" == "_b_ttl_exp _b_tenure" & "`cn'" == "ttl_exp tenure" & mreldif(V1, Vf) < 1e-12 ///
    test_pass "civreghdfe saving(): e(b)'s terms, variance = e(V)"
else test_fail "civreghdfe saving()" "vars `vars' V `=mreldif(V1, Vf)'"

print_section "draws(stata): strata and fweighted rows"

if `have_reghdfe' {
    * Within strata, bsample as the prefix calls it takes U more uniforms
    * after a replicate's draws when a stratum drew a row twice; the
    * replicates and the final RNG state match from the second replicate on
    * only when they are taken too
    sysuse auto, clear
    drop if missing(rep78)
    creghdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(8) seed(11) draws(stata) strata(rep78) nodots)
    matrix V1 = e(V)
    local s1 = c(rngstate)
    bootstrap _b, reps(8) seed(11) strata(rep78) nodots: reghdfe price mpg weight, absorb(foreign)
    matrix V2 = e(V)
    local s2 = c(rngstate)
    if mreldif(V1, V2) < 1e-6 & "`s1'" == "`s2'" test_pass "observations within strata: the prefix's replicates and RNG state"
    else test_fail "strata draws(stata)" "V `=mreldif(V1, V2)' rng `=("`s1'" == "`s2'")'"

    * The default is draws(stata): without draws() the results are the
    * prefix's for the same seed
    sysuse auto, clear
    creghdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(10) seed(14) nodots)
    matrix V1 = e(V)
    local dr `e(draws)'
    local s1 = c(rngstate)
    bootstrap _b, reps(10) seed(14) nodots: reghdfe price mpg weight, absorb(foreign)
    matrix V2 = e(V)
    local s2 = c(rngstate)
    if "`dr'" == "stata" & mreldif(V1, V2) < 1e-6 & "`s1'" == "`s2'" ///
        test_pass "default draws(stata): the prefix's replicates and RNG state without draws()"
    else test_fail "default draws" "draws `dr' V `=mreldif(V1, V2)' rng `=("`s1'" == "`s2'")'"

    * fweighted rows: bsample on the fweight-expanded data, in expand's
    * order; large weights split the replicates into several chunks
    foreach design in "" "strata(rep78)" {
        sysuse auto, clear
        drop if missing(rep78)
        gen fw = cond(mod(_n, 5) == 0, 120, 1 + mod(_n, 3))
        creghdfe price mpg weight [fw=fw], absorb(foreign) vce(bootstrap, reps(12) seed(12) draws(stata) `design' nodots)
        matrix V1 = e(V)
        local s1 = c(rngstate)
        expand fw
        bootstrap _b, reps(12) seed(12) `design' nodots: reghdfe price mpg weight, absorb(foreign)
        matrix V2 = e(V)
        local s2 = c(rngstate)
        if mreldif(V1, V2) < 1e-6 & "`s1'" == "`s2'" ///
            test_pass "creghdfe fweighted rows `design': the prefix on the expanded data"
        else test_fail "creghdfe fweighted rows `design'" "V `=mreldif(V1, V2)' rng `=("`s1'" == "`s2'")'"
    }
}
if `have_ppmlhdfe' {
    sysuse auto, clear
    gen fw = 1 + mod(_n, 3)
    cppmlhdfe price mpg weight [fw=fw], absorb(foreign) vce(bootstrap, reps(6) seed(5) draws(stata) nodots)
    matrix V1 = e(V)
    expand fw
    bootstrap _b, reps(6) seed(5) nodots: ppmlhdfe price mpg weight, absorb(foreign)
    matrix V2 = e(V)
    if mreldif(V1, V2) < 1e-6 test_pass "cppmlhdfe fweighted rows: the prefix on the expanded data"
    else test_fail "cppmlhdfe fweighted rows" "V `=mreldif(V1, V2)'"
}
* civreghdfe (which the prefix cannot run): the same draws through
* bsample on the expanded data, passed as _bsdraws()
webuse nlswork, clear
keep if idcode <= 300
gen w = 1 + mod(idcode, 3)
civreghdfe ln_wage (ttl_exp = age hours) tenure [fw=w], absorb(idcode) vce(bootstrap, reps(4) seed(8) draws(stata) nodots)
matrix V1 = e(V)
keep if e(sample)
expand w
gen long obs = _n
set seed 8
forvalues r = 1/4 {
    sort obs
    gen m`r' = .
    bsample, weight(m`r')
}
sort obs
civreghdfe ln_wage (ttl_exp = age hours) tenure, absorb(idcode) vce(bootstrap, reps(4) _bsdraws(m1-m4) nodots)
if mreldif(V1, e(V)) < 1e-10 test_pass "civreghdfe fweighted rows: bsample on the expanded data"
else test_fail "civreghdfe fweighted rows" "V `=mreldif(V1, e(V))'"

print_section "_bsdraws()"

* The prefix's cluster draws (bsref_draws) give draws(stata)'s replicates
sysuse auto, clear
gen cl = mod(_n * 7, 11)
creghdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(10) seed(13) draws(stata) cluster(cl) nodots)
matrix V1 = e(V)
set seed 13
bsref_draws, reps(10) generate(m) cluster(cl)
creghdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(10) _bsdraws(m1-m10) cluster(cl) nodots)
local dr `e(draws)'
if mreldif(V1, e(V)) < 1e-12 & "`dr'" == "supplied" test_pass "_bsdraws(): the multiplicities of draws(stata)"
else test_fail "_bsdraws()" "V `=mreldif(V1, e(V))' draws `dr'"
replace m1 = m1 + 1 in 1
capture creghdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(10) _bsdraws(m1-m10) cluster(cl) nodots)
local rc1 = _rc
replace m1 = -1 in 1
capture creghdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(10) _bsdraws(m1-m10) nodots)
if `rc1' == 198 & _rc == 198 test_pass "_bsdraws(): a cluster's rows must agree, multiplicities nonnegative"
else test_fail "_bsdraws() checks" "rc `rc1' `=_rc'"

print_section "fevce(bootstrap, ci)"

if `have_reghdfe' {
    sysuse auto, clear
    drop if missing(rep78)
    gen cl = mod(_n * 7, 11)
    set seed 21
    bsref_draws, reps(30) generate(m) cluster(cl)
    creghdfe price mpg weight, absorb(rep78, savefe) ///
        fevce(bootstrap, reps(30) _bsdraws(m1-m30) cluster(cl) ci level(90) nodots)
    local names `e(fe_lb)' `e(fe_ub)'
    local lev = e(fe_level)
    gen long obs = _n
    forvalues r = 1/30 {
        preserve
        quietly keep if m`r' > 0
        quietly expand m`r'
        quietly reghdfe price mpg weight, absorb(f=rep78) tolerance(1e-12)
        quietly collapse (firstnm) f, by(rep78)
        rename f f_`r'
        tempfile lv
        quietly save `lv'
        restore
        quietly merge m:1 rep78 using `lv', nogenerate
    }
    sort obs
    _bo_pctile, stub(f_) reps(30) level(90)
    gen double d1 = abs(o_lb - __felb1__) / (1 + abs(o_lb))
    gen double d2 = abs(o_ub - __feub1__) / (1 + abs(o_ub))
    sum d1
    local m1 = r(max)
    sum d2
    local m2 = r(max)
    if "`names'" == "__felb1__ __feub1__" & `lev' == 90 & `m1' < 1e-6 & `m2' < 1e-6 ///
        test_pass "creghdfe ci: percentile bounds of reghdfe's effects on the same draws"
    else test_fail "creghdfe ci" "names `names' level `lev' lb `m1' ub `m2'"
}
if `have_ppmlhdfe' {
    _bo_pf_data
    quietly cppmlhdfe y x1, absorb(id)
    keep if e(sample)
    set seed 22
    bsref_draws, reps(20) generate(m) cluster(cl)
    cppmlhdfe y x1, absorb(fid=id) fevce(bootstrap, reps(20) _bsdraws(m1-m20) cluster(cl) ci nodots)
    local names `e(fe_lb)' `e(fe_ub)'
    gen long obs = _n
    forvalues r = 1/20 {
        preserve
        quietly keep if m`r' > 0
        quietly ppmlhdfe y x1 [fw=m`r'], absorb(f=id) tolerance(1e-12)
        quietly collapse (firstnm) f, by(id)
        rename f f_`r'
        tempfile lv
        quietly save `lv'
        restore
        quietly merge m:1 id using `lv', nogenerate
    }
    sort obs
    _bo_pctile, stub(f_) reps(20)
    gen double d1 = abs(o_lb - fid_lb) / (1 + abs(o_lb))
    gen double d2 = abs(o_ub - fid_ub) / (1 + abs(o_ub))
    sum d1
    local m1 = r(max)
    sum d2
    local m2 = r(max)
    if "`names'" == "fid_lb fid_ub" & `m1' < 1e-5 & `m2' < 1e-5 ///
        test_pass "cppmlhdfe ci: percentile bounds of ppmlhdfe's effects on the same draws"
    else test_fail "cppmlhdfe ci" "names `names' lb `m1' ub `m2'"
}
* civreghdfe: its own savefe on each replicate (fweights)
webuse nlswork, clear
keep if idcode <= 200
quietly civreghdfe ln_wage (ttl_exp = age hours) tenure, absorb(idcode)
keep if e(sample)
keep ln_wage ttl_exp age hours tenure idcode
gen grp = ceil(idcode / 10)
set seed 23
bsref_draws, reps(15) generate(m) cluster(grp)
civreghdfe ln_wage (ttl_exp = age hours) tenure, absorb(idcode, savefe) ///
    fevce(bootstrap, reps(15) _bsdraws(m1-m15) cluster(grp) ci sestub(cs) nodots)
local names `e(fe_lb)' `e(fe_ub)'
rename __hdfe1__ fe_main
gen long obs = _n
forvalues r = 1/15 {
    preserve
    quietly keep if m`r' > 0
    quietly civreghdfe ln_wage (ttl_exp = age hours) tenure [fw=m`r'], absorb(f=idcode)
    quietly collapse (firstnm) f, by(idcode)
    rename f f_`r'
    tempfile lv
    quietly save `lv'
    restore
    quietly merge m:1 idcode using `lv', nogenerate
}
sort obs
_bo_pctile, stub(f_) reps(15)
gen double d1 = abs(o_lb - cs1_lb) / (1 + abs(o_lb))
gen double d2 = abs(o_ub - cs1_ub) / (1 + abs(o_ub))
sum d1
local m1 = r(max)
sum d2
local m2 = r(max)
if "`names'" == "cs1_lb cs1_ub" & `m1' < 1e-6 & `m2' < 1e-6 ///
    test_pass "civreghdfe ci: percentile bounds of its own savefe on the same draws"
else test_fail "civreghdfe ci" "names `names' lb `m1' ub `m2'"

print_section "Heterogeneous slopes"

if `have_reghdfe' {
    webuse nlswork, clear
    keep if idcode <= 120
    keep ln_wage age ttl_exp tenure idcode year
    drop if missing(ln_wage, age, ttl_exp, tenure)
    quietly creghdfe ln_wage age tenure, absorb(idcode##c.ttl_exp year)
    keep if e(sample)
    gen long obs = _n
    set seed 77
    bsref_draws, reps(6) generate(m) cluster(idcode)
    creghdfe ln_wage age tenure, absorb(idcode##c.ttl_exp year) vce(bootstrap, reps(6) _bsdraws(m1-m6) cluster(idcode) nodots)
    matrix Vc = e(V)
    matrix B = J(6, 3, .)
    forvalues r = 1/6 {
        quietly reghdfe ln_wage age tenure [fw=m`r'] if m`r' > 0, absorb(idcode##c.ttl_exp year) tolerance(1e-12)
        matrix B[`r', 1] = e(b)
    }
    mata: st_matrix("Vo", variance(st_matrix("B")))
    if mreldif(Vc, Vo) < 1e-8 test_pass "creghdfe slopes: e(V) from reghdfe on the same draws"
    else test_fail "creghdfe slopes V" "`=mreldif(Vc, Vo)'"

    * One effect with a slope: per-level intercept and slope SEs and d's SE
    quietly creghdfe ln_wage age tenure, absorb(idcode##c.ttl_exp)
    keep if e(sample)
    creghdfe ln_wage age tenure, absorb(idcode##c.ttl_exp, savefe) ///
        fevce(bootstrap, reps(6) _bsdraws(m1-m6) cluster(idcode) dse(dse) nodots)
    local names `e(fe_se)'
    local warn = e(fe_norm_warning)
    forvalues r = 1/6 {
        quietly reghdfe ln_wage age tenure [fw=m`r'] if m`r' > 0, absorb(a`r'=idcode##c.ttl_exp) tolerance(1e-12)
        gen double d`r' = a`r' + a`r'Slope1 * ttl_exp
    }
    egen double o_a = rowsd(a1 a2 a3 a4 a5 a6)
    egen double o_s = rowsd(a1Slope1 a2Slope1 a3Slope1 a4Slope1 a5Slope1 a6Slope1)
    egen double o_d = rowsd(d1 d2 d3 d4 d5 d6)
    local worst = 0
    foreach p in "o_a __fese1__" "o_s __fese1__Slope1" "o_d dse" {
        gettoken o c : p
        gen double dd = abs(`o' - `c') / (1 + abs(`o'))
        sum dd
        local worst = max(`worst', r(max))
        drop dd
    }
    if "`names'" == "__fese1__ __fese1__Slope1" & `warn' == 0 & `worst' < 1e-6 ///
        test_pass "creghdfe slopes: intercept, slope and d SEs from reghdfe on the same draws"
    else test_fail "creghdfe slopes fevce" "names `names' warn `warn' worst `worst'"

    * Slopes alone (no constant)
    creghdfe ln_wage age tenure, absorb(idcode#c.ttl_exp) vce(bootstrap, reps(6) _bsdraws(m1-m6) cluster(idcode) nodots)
    matrix Vc = e(V)
    local cn : colnames e(b)
    matrix B = J(6, 2, .)
    forvalues r = 1/6 {
        quietly reghdfe ln_wage age tenure [fw=m`r'] if m`r' > 0, absorb(idcode#c.ttl_exp) tolerance(1e-12)
        matrix B[`r', 1] = e(b)
    }
    mata: st_matrix("Vo", variance(st_matrix("B")))
    if "`cn'" == "age tenure" & mreldif(Vc, Vo) < 1e-8 test_pass "creghdfe slopes alone: no constant, e(V) from reghdfe"
    else test_fail "creghdfe slopes alone" "`cn' `=mreldif(Vc, Vo)'"

    * Slopes alone with fevce(): the replicates subtract no constant before
    * recovering the slopes, as the full fit
    capture drop __hdfe*
    capture drop __fese*
    creghdfe ln_wage age tenure, absorb(idcode#c.ttl_exp, savefe) ///
        fevce(bootstrap, reps(6) _bsdraws(m1-m6) cluster(idcode) dse(dse0) nodots)
    local se1 : word 1 of `e(fe_se)'
    forvalues r = 1/6 {
        quietly reghdfe ln_wage age tenure [fw=m`r'] if m`r' > 0, absorb(b`r'=idcode#c.ttl_exp) tolerance(1e-12)
        gen double e`r' = b`r'Slope1 * ttl_exp
    }
    egen double o_b = rowsd(b1Slope1 b2Slope1 b3Slope1 b4Slope1 b5Slope1 b6Slope1)
    egen double o_e = rowsd(e1 e2 e3 e4 e5 e6)
    local worst = 0
    foreach p in "o_b `se1'" "o_e dse0" {
        gettoken o c : p
        gen double dd = abs(`o' - `c') / (1 + abs(`o'))
        sum dd
        local worst = max(`worst', r(max))
        drop dd
    }
    if "`se1'" != "" & `worst' < 1e-6 test_pass "creghdfe slopes alone: slope and d SEs from reghdfe on the same draws"
    else test_fail "creghdfe slopes alone fevce" "`se1' worst `worst'"
}

* Wild bootstrap: absorbing the slopes or adding them as regressors gives
* the same restricted model, so the same p-values and intervals (nested
* and projected paths)
webuse nlswork, clear
keep if idcode <= 120
drop if missing(ln_wage, age, ttl_exp, tenure)
local a1 idcode##c.ttl_exp
local x1 i.idcode#c.ttl_exp
local e1 idcode
local a2 year##c.ttl_exp
local x2 i.year#c.ttl_exp
local e2 year
forvalues j = 1/2 {
    creghdfe ln_wage age tenure, absorb(`a`j'') vce(cluster idcode) wildbootstrap(reps(199) seed(3) coefs(age) nodots)
    matrix P1 = e(wb_p), e(wb_ci)
    creghdfe ln_wage age tenure `x`j'', absorb(`e`j'') vce(cluster idcode) wildbootstrap(reps(199) seed(3) coefs(age) nodots)
    matrix P2 = e(wb_p), e(wb_ci)
    if mreldif(P1, P2) < 1e-7 test_pass "creghdfe wild, absorb(`a`j''): as the slopes as regressors"
    else test_fail "creghdfe wild `a`j''" "`=mreldif(P1, P2)'"
}

if `have_ppmlhdfe' {
    clear
    set seed 31
    set obs 600
    gen id = ceil(_n / 6)
    gen t = mod(_n - 1, 6) + 1
    gen z = rnormal()
    gen x1 = rnormal()
    gen x2 = rnormal() + id / 100
    gen double y = rpoisson(exp(0.03 * x1 - 0.2 * x2 + mod(id, 7) / 5 + (mod(id, 3) - 1) * z / 4 + t / 10))
    gen cl = ceil(id / 4)
    quietly cppmlhdfe y x1 x2, absorb(id##c.z)
    keep if e(sample)
    set seed 9
    bsref_draws, reps(5) generate(m) cluster(cl)
    cppmlhdfe y x1 x2, absorb(id##c.z, savefe) d(dd) vce(bootstrap, reps(5) _bsdraws(m1-m5) cluster(cl) nodots) fevce(bootstrap)
    matrix Vc = e(V)
    local names `e(fe_se)'
    matrix B = J(5, 3, .)
    forvalues r = 1/5 {
        quietly ppmlhdfe y x1 x2 [fw=m`r'] if m`r' > 0, absorb(a`r'=id##c.z) tolerance(1e-12)
        matrix B[`r', 1] = e(b)
        gen double d`r' = a`r' + a`r'Slope1 * z
    }
    mata: st_matrix("Vo", variance(st_matrix("B")))
    egen double o_a = rowsd(a1 a2 a3 a4 a5)
    egen double o_s = rowsd(a1Slope1 a2Slope1 a3Slope1 a4Slope1 a5Slope1)
    egen double o_d = rowsd(d1 d2 d3 d4 d5)
    local worst = 0
    foreach p in "o_a __fese1__" "o_s __fese1__Slope1" "o_d dd_se" {
        gettoken o c : p
        gen double dd2 = abs(`o' - `c') / (1 + abs(`o'))
        sum dd2
        local worst = max(`worst', r(max))
        drop dd2
    }
    if "`names'" == "__fese1__ __fese1__Slope1" & mreldif(Vc, Vo) < 1e-6 & `worst' < 1e-4 ///
        test_pass "cppmlhdfe slopes: e(V), intercept, slope and d SEs from ppmlhdfe on the same draws"
    else test_fail "cppmlhdfe slopes" "names `names' V `=mreldif(Vc, Vo)' worst `worst'"
    cppmlhdfe y x1 x2, absorb(id##c.z) vce(cluster cl) wildbootstrap(reps(199) seed(3) coefs(x1) nodots)
    matrix P1 = e(wb_p)
    cppmlhdfe y x1 x2 i.id#c.z, absorb(id) vce(cluster cl) wildbootstrap(reps(199) seed(3) coefs(x1) nodots)
    matrix P2 = e(wb_p)
    if mreldif(P1, P2) < 1e-7 & P1[1, 1] > 0.01 test_pass "cppmlhdfe score bootstrap with slopes: as the slopes as regressors"
    else test_fail "cppmlhdfe wild slopes" "p `=P1[1, 1]' vs `=P2[1, 1]'"
}

print_section "civreghdfe: savefe and fevce() with partial()"

webuse nlswork, clear
keep if idcode <= 400
civreghdfe ln_wage (ttl_exp = hours wks_ue) tenure age, absorb(idcode year, savefe) ///
    fevce(bootstrap, reps(10) seed(3) sestub(s0) nodots)
rename (__hdfe1__ __hdfe2__) (a1 a2)
civreghdfe ln_wage (ttl_exp = hours wks_ue) tenure age, absorb(idcode year, savefe) partial(age) ///
    fevce(bootstrap, reps(10) seed(3) sestub(s1) nodots)
local worst = 0
foreach p in "a1 __hdfe1__" "a2 __hdfe2__" "s01 s11" "s02 s12" {
    gettoken o c : p
    gen double dd = abs(`o' - `c') / (1 + abs(`o'))
    sum dd
    local worst = max(`worst', r(max))
    drop dd
}
if `worst' < 1e-9 test_pass "partial(): the effects and their bootstrap SEs of the model without it"
else test_fail "civreghdfe partial() savefe" "worst `worst'"

* A partial() variable the effects absorb gets no coefficient in the
* replicates' effects either. Constant within
* year, the second effect, it is partialled to rounding noise rather than
* exactly zero (a variable constant within the first effect is exactly
* zero after the first sweep)
webuse nlswork, clear
keep if idcode <= 400
gen byte grp = mod(year, 3) == 0
civreghdfe ln_wage (ttl_exp = hours wks_ue) tenure age, absorb(idcode year, savefe) ///
    fevce(bootstrap, reps(10) seed(3) sestub(t0) nodots)
rename (__hdfe1__ __hdfe2__) (b1 b2)
civreghdfe ln_wage (ttl_exp = hours wks_ue) tenure age grp, absorb(idcode year, savefe) partial(grp) ///
    fevce(bootstrap, reps(10) seed(3) sestub(t1) nodots)
local worst = 0
foreach p in "b1 __hdfe1__" "b2 __hdfe2__" "t01 t11" "t02 t12" {
    gettoken o c : p
    gen double dd = abs(`o' - `c') / (1 + abs(`o'))
    sum dd
    local worst = max(`worst', r(max))
    drop dd
}
if `worst' < 1e-9 test_pass "partial() of an absorbed variable: the effects and SEs of the model without it"
else test_fail "civreghdfe absorbed partial() fevce" "worst `worst'"

print_section "creghdfe: fevce() after the singleton refit, and its options"

* A factor level only on singleton rows makes creghdfe refit on the final
* sample; fevce()'s outputs are created again
clear
set seed 12
set obs 200
gen id = ceil(_n / 5)
gen x = rnormal()
gen cat = mod(_n, 3)
replace id = 1000 in 200
replace cat = 3 in 200
gen y = x + id / 50 + rnormal()
capture noisily creghdfe y x i.cat, absorb(id, savefe) fevce(bootstrap, reps(5) seed(1) nodots)
local rc = _rc
capture confirm variable __fese1__
if !`rc' & !_rc & e(fe_N_reps) == 5 test_pass "fevce(bootstrap) after the singleton refit"
else test_fail "creghdfe refit fevce" "rc `rc'"

* fevce() may repeat vce(bootstrap)'s level(), mse and dots(), not change
* them
capture drop __hdfe*
capture drop __fese*
capture creghdfe y x, absorb(id, savefe) vce(bootstrap, reps(5) seed(1) level(90) nodots) fevce(bootstrap, ci level(95))
local rc1 = _rc
capture drop __hdfe*
capture drop __fese*
capture drop __felb*
capture drop __feub*
capture creghdfe y x, absorb(id, savefe) vce(bootstrap, reps(5) seed(1) level(90) nodots) fevce(bootstrap, ci level(90))
local rc2 = _rc
local lev = e(fe_level)
capture drop __hdfe*
capture drop __fese*
capture drop __felb*
capture drop __feub*
capture creghdfe y x, absorb(id, savefe) vce(bootstrap, reps(5) seed(1) nodots) fevce(bootstrap, mse)
local rc3 = _rc
capture drop __hdfe*
capture drop __fese*
capture creghdfe y x, absorb(id, savefe) vce(bootstrap, reps(5) seed(1) level(90) nodots) fevce(bootstrap)
local rc4 = _rc
if `rc1' == 198 & `rc2' == 0 & `lev' == 90 & `rc3' == 198 & `rc4' == 0 ///
    test_pass "fevce(bootstrap) with vce(bootstrap): level() and mse given once"
else test_fail "fevce() options with vce(bootstrap)" "rc `rc1' `rc2' `rc3' `rc4' level `lev'"

if `have_reghdfe' {
    print_section "draws(stata): strata of two rows"

    * bsample takes its extra uniforms within strata only when a stratum
    * drew one of its rows twice; with three strata of two rows, about one
    * replicate in eight draws none twice
    clear
    set obs 6
    gen st = ceil(_n / 2)
    gen x = _n
    gen y = 2 * x + mod(_n * 7, 5)
    gen g = 1
    creghdfe y x, absorb(g) vce(bootstrap, reps(50) seed(11) draws(stata) strata(st) nodots)
    matrix V1 = e(V)
    local s1 `"`c(rngstate)'"'
    bootstrap _b, reps(50) seed(11) strata(st) nodots: reghdfe y x, absorb(g)
    matrix V2 = e(V)
    local s2 `"`c(rngstate)'"'
    local same = (`"`s1'"' == `"`s2'"')
    if mreldif(V1, V2) < 1e-6 & `same' test_pass "draws(stata), strata of two rows: the prefix's replicates and RNG state"
    else test_fail "tiny strata draws(stata)" "V `=mreldif(V1, V2)' rng `same'"
}

print_section "Results as bootstrap posts them"

* mse: e(vcetype) Bstrap * and e(mse), as _bs_sum; the level() of the
* command sets the bootstrap's, as for bootstrap
webuse nlswork, clear
keep if idcode <= 200
local bad
foreach cmd in creghdfe cppmlhdfe civreghdfe {
    if "`cmd'" == "civreghdfe" local spec ln_wage (tenure = union) age
    else if "`cmd'" == "cppmlhdfe" local spec hours age tenure
    else local spec ln_wage age tenure
    quietly `cmd' `spec', absorb(idcode) vce(bootstrap, reps(5) seed(2) mse nodots)
    if "`e(vcetype)'" != "Bstrap *" | "`e(mse)'" != "mse" local bad `bad' `cmd':mse
    quietly `cmd' `spec', absorb(idcode) vce(bootstrap, reps(5) seed(2) level(90) nodots)
    matrix C1 = e(ci_normal)
    local l1 = e(level)
    quietly `cmd' `spec', absorb(idcode) vce(bootstrap, reps(5) seed(2) nodots) level(90)
    matrix C2 = e(ci_normal)
    if `l1' != 90 | e(level) != 90 | mreldif(C1, C2) > 1e-12 local bad `bad' `cmd':level
    capture `cmd' `spec', absorb(idcode) vce(bootstrap, reps(5) seed(2) level(80) nodots) level(90)
    if _rc != 198 local bad `bad' `cmd':conflict
    capture `cmd' `spec', absorb(idcode) vce(bootstrap, reps(5) seed(2) level(90) nodots) level(90)
    if _rc local bad `bad' `cmd':same
    if "`cmd'" == "cppmlhdfe" {
        quietly cppmlhdfe `spec', absorb(idcode) vce(bootstrap, reps(5) seed(2) nodots)
        if reldif(e(p), chi2tail(e(df_m), e(chi2))) > 1e-12 | missing(e(p)) local bad `bad' cppmlhdfe:p
    }
}
if "`bad'" == "" test_pass "mse labels, e(p), and level() as bootstrap treats them"
else test_fail "bootstrap e() parity" "`bad'"

* cppmlhdfe: d() alone has no normalization caveat
quietly cppmlhdfe hours age tenure, absorb(idcode year) d(dd) fevce(bootstrap, reps(4) seed(1) nodots)
if e(fe_norm_warning) == 0 test_pass "cppmlhdfe fevce() with d() alone: no normalization warning"
else test_fail "cppmlhdfe d() warning" "fe_norm_warning `=e(fe_norm_warning)'"
capture drop dd dd_se

* wildbootstrap(coefs()) may name a regressor noci
gen double noci = age
quietly creghdfe ln_wage noci tenure, absorb(idcode) vce(cluster idcode) ///
    wildbootstrap(reps(19) seed(1) coefs(noci) nodots)
if "`e(wb_coefs)'" == "noci" & colsof(e(wb_p)) == 1 test_pass "wildbootstrap(coefs(noci)): a regressor named noci"
else test_fail "coefs(noci)" "coefs `e(wb_coefs)'"
drop noci

* civreghdfe: partial() with more than 64 columns and fevce() (L3): the
* effects and SEs of the model with them as regressors
clear
set seed 4
set obs 3000
gen id = ceil(_n / 30)
gen g = 1 + mod(_n * 7, 70)
forvalues j = 1/70 {
    gen byte p`j' = g == `j'
}
gen double z = rnormal()
gen double x = z + rnormal()
gen double y = x + g / 70 + id / 100 + rnormal()
civreghdfe y (x = z) p2-p70, absorb(id, savefe) fevce(bootstrap, reps(4) seed(3) sestub(q0) nodots)
rename __hdfe1__ c1
capture noisily civreghdfe y (x = z) p2-p70, absorb(id, savefe) partial(p2-p70) ///
    fevce(bootstrap, reps(4) seed(3) sestub(q1) nodots)
local rc = _rc
local worst = .
if !`rc' {
    local worst = 0
    foreach p in "c1 __hdfe1__" "q01 q11" {
        gettoken o c : p
        gen double dd = abs(`o' - `c') / (1 + abs(`o'))
        sum dd
        local worst = max(`worst', r(max))
        drop dd
    }
}
if !`rc' & `worst' < 1e-8 test_pass "partial() of 69 columns with fevce(): the effects and SEs of the model without it"
else test_fail "civreghdfe partial() > 64 fevce" "rc `rc' worst `worst'"

noi print_summary "bootstrap_options"
}

    global CTOOLS_TEST_COMPLETE "checks"
