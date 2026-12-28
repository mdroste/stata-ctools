* civreghdfe, wildbootstrap(): the WRE bootstrap.
* Reference: boottest 4.5.5 after ivreg2 with
* the absorbed effects as dummies, with the same seed: p-values must be
* equal, and interval bounds are checked through boottest's p-value just
* inside and just outside each bound (boottest stops its own search within
* one replicate step of the level). boottest after ivreghdfe with absorb()
* is not a reference: its WRE statistic for an exogenous coefficient is not
* the regression's. With LIML, boottest's p-value function steps up to
* about 1e-4 standard errors away from the exact one (its LIML replicates
* are less precise), so its bounds are checked at 1e-3 standard errors and
* the Mata WRE checks them at 1e-6. Fuller, k-class and coarser bootstrap
* clusters, which boottest does not take, use the replicate-by-replicate
* WRE in Mata (_bsref_wre_t) on the same draws.

do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/bootstrap_reference.do"

quietly {

noi di as text "Running civreghdfe wildbootstrap() checks..."

* 30 firms of 20 rows, years crossing them, weak effects
capture program drop _civwb_data
program define _civwb_data
    clear
    set seed 2027
    set obs 600
    gen firm = ceil(_n / 20)
    gen year = mod(_n * 7, 11) + 1
    gen grp = ceil(firm / 4)
    gen uu = rnormal()
    gen ff = rnormal()
    gen yy = rnormal() * .5
    sort year, stable
    by year: replace yy = yy[1]
    gen z1 = rnormal() + .3 * ff
    gen z2 = rnormal()
    gen z3 = rnormal()
    gen wx = rnormal() + .2 * ff
    gen x = .6 * z1 + .4 * z2 + .2 * wx + .5 * uu + rnormal() + ff + yy
    gen x2 = .5 * z2 - .4 * z3 + .3 * z1 + .4 * uu + rnormal() - .5 * ff
    gen y = 1 + .03 * x + .02 * wx + 2 * uu + ff + yy
    gen y2 = 1 + .03 * x - .02 * x2 + .02 * wx + 2 * uu + ff + yy
    gen aw = .5 + mod(_n * 13, 7) / 4
    gen fw = 1 + mod(_n, 3)
    sort firm year, stable
    drop uu ff yy
end

local oldsort = c(sortseed)
set sortseed 1101
_civwb_data
datasignature
local first `r(datasignature)'
set sortseed 1102
_civwb_data
datasignature
local second `r(datasignature)'
set sortseed `oldsort'
if "`first'" == "`second'" test_pass "IV bootstrap fixture is invariant to the sort seed"
else test_fail "IV bootstrap fixture is invariant to the sort seed" "data signatures differ"

* One design: civreghdfe against boottest after the reference fit. Returns
* r(bad) (empty when every p-value and bound agrees) and r(path).
capture program drop _civwb_design
program define _civwb_design, rclass
    syntax, civ(string asis) ref(string asis) btopts(string) [noci tol(real 1e-5)]
    civreghdfe `civ'
    matrix P = e(wb_p)
    local names : colnames P
    local path `e(wb_fe_path)'
    local hasci = "`ci'" == ""
    if `hasci' matrix CI = e(wb_ci)
    `ref'
    local bad
    local j 0
    foreach c of local names {
        local ++j
        bsref_boottest, coef(`c') opts(`btopts')
        if !(abs(r(p) - P[1, `j']) < 1e-12) local bad `bad' p(`c')=`=P[1,`j']'/`r(p)'
        if !`hasci' continue
        local s = _se[`c']
        foreach side in 1 2 {
            local x = CI[`j', `side']
            local dir = cond(`side' == 1, 1, -1)
            bsref_boottest, coef(`c') value(`=string(`x' + `dir' * `tol' * `s', "%21.17g")') opts(`btopts')
            local pin = r(p)
            bsref_boottest, coef(`c') value(`=string(`x' - `dir' * `tol' * `s', "%21.17g")') opts(`btopts')
            local pout = r(p)
            if missing(`pin', `pout') | !(`pin' > 0.05 & `pout' <= 0.05) local bad `bad' ci(`c',`side')=`pin'/`pout'
        }
    }
    return local bad `bad'
    return local path `path'
end

capture which boottest
local have_bt = !_rc
capture which ivreg2
local have_bt = `have_bt' & !_rc
if !`have_bt' {
    test_skip "wildbootstrap() against boottest" "boottest or ivreg2 is not installed"
}
else {

    local m1 "y (x = z1 z2) wx"
    local m2 "y2 (x x2 = z1 z2 z3) wx"
    * label | civreghdfe | ivreg2 | boottest options | noci
    local d1 "nested, Rademacher|`m1', absorb(firm) vce(cluster firm)|`m1' i.firm, cluster(firm)|reps(199) seed(1)|"
    local d2 "crossed (projected), Webb|`m1', absorb(year) vce(cluster firm)|`m1' i.year, cluster(firm)|reps(199) seed(2) weighttype(webb)|"
    local d3 "LIML, Mammen|`m1', absorb(firm) vce(cluster firm) liml|`m1' i.firm, cluster(firm) liml|reps(199) seed(3) weighttype(mammen)|"
    local d4 "aweights, normal|`m1' [aw=aw], absorb(firm) vce(cluster firm)|`m1' i.firm [aw=aw], cluster(firm)|reps(199) seed(4) weighttype(normal)|"
    local d5 "robust, each observation (projected), gamma|`m1', absorb(firm) vce(robust)|`m1' i.firm, robust|reps(99) seed(5) weighttype(gamma)|"
    local d6 "two endogenous|`m2', absorb(firm) vce(cluster firm)|`m2' i.firm, cluster(firm)|reps(199) seed(8)|"
    // Check the LIML p-values against boottest here. Its test inversion can
    // cross at different points with two endogenous regressors. The Mata WRE
    // below checks both sides of all four interval bounds directly.
    local d7 "two endogenous, LIML (projected)|`m2', absorb(year) vce(cluster firm) liml|`m2' i.year, cluster(firm) liml|reps(199) seed(11)|noci"
    local d8 "equal-tailed|`m1', absorb(year) vce(cluster firm)|`m1' i.year, cluster(firm)|reps(199) seed(7) ptype(equaltail)|"
    local d9 "two absorbed effects|`m1', absorb(firm year) vce(cluster firm)|`m1' i.firm i.year, cluster(firm)|reps(199) seed(9)|noci"
    local d10 "pweights|`m1' [pw=aw], absorb(year) vce(cluster firm)|`m1' i.year [pw=aw], cluster(firm)|reps(199) seed(12)|noci"
    local d11 "unrestricted (WUE)|`m1', absorb(firm) vce(cluster firm)|`m1' i.firm, cluster(firm)|reps(199) seed(6) nonull|noci"
    local d12 "partial(wx), as with wx a regressor|`m1', absorb(year) vce(cluster firm) partial(wx)|`m1' i.year, cluster(firm)|reps(199) seed(2) weighttype(webb)|noci"
    forvalues d = 1/12 {
        gettoken lab rest : d`d', parse("|")
        gettoken bar rest : rest, parse("|")
        gettoken civ rest : rest, parse("|")
        gettoken bar rest : rest, parse("|")
        gettoken ref rest : rest, parse("|")
        gettoken bar rest : rest, parse("|")
        gettoken bto rest : rest, parse("|")
        gettoken bar noci : rest, parse("|")
        _civwb_data
        local tol = cond(strpos("`civ'", "liml"), 1e-3, 1e-5)
        _civwb_design, civ(`civ' wildbootstrap(`bto' nodots)) ref(quietly ivreg2 `ref') btopts(`bto') `noci' tol(`tol')
        if "`r(bad)'" == "" test_pass "`lab' (`r(path)'): p-values`=cond("`noci'" == "", " and interval bounds", "")' equal boottest's"
        else test_fail "`lab'" "`r(bad)'"
    }

    * Enumeration with 9 clusters: 512 sign vectors, no draw
    _civwb_data
    keep if firm <= 9
    set seed 34
    local state0 = c(rngstate)
    civreghdfe y (x = z1 z2) wx, absorb(firm) vce(cluster firm) wildbootstrap(nodots)
    local same = (c(rngstate) == "`state0'")
    matrix P = e(wb_p)
    local reps = e(wb_reps)
    local enum = e(wb_enumerated)
    local C = e(wb_N_clust)
    quietly ivreg2 y (x = z1 z2) wx i.firm, cluster(firm)
    bsref_boottest, coef(x) opts(reps(999))
    local p1 = r(p)
    local r1 = r(reps)
    bsref_boottest, coef(wx) opts(reps(999))
    if `enum' == 1 & `reps' == 2^`C' & `r1' == `reps' & `same' & abs(`p1' - P[1, 1]) < 1e-12 & ///
        abs(r(p) - P[1, 2]) < 1e-12 ///
        test_pass "enumeration: all 2^`C' sign vectors, RNG state unchanged, p equals boottest's"
    else test_fail "enumeration" "enum `enum' reps `reps'/`r1' same `same' p `=P[1,1]' `=P[1,2]' vs `p1' `r(p)'"
}

* The firm effects as dummies, the draws regenerated from the seed
* label | options | est | kc | bootcluster
local o1 "Fuller(1)|fuller(1)|2|`=1 / (600 - 3)'|"
local o2 "k-class(0.8)|kclass(.8)|3|.8|"
local o3 "LIML, bootcluster(grp): 8 groups|liml|1|0|grp"
forvalues o = 1/3 {
    gettoken lab rest : o`o', parse("|")
    gettoken bar rest : rest, parse("|")
    gettoken eopt rest : rest, parse("|")
    gettoken bar rest : rest, parse("|")
    gettoken est rest : rest, parse("|")
    gettoken bar rest : rest, parse("|")
    gettoken kc rest : rest, parse("|")
    gettoken bar bcv : rest, parse("|")
    local bcopt = cond("`bcv'" != "", "bootcluster(`bcv')", "")
    _civwb_data
    civreghdfe y (x = z1 z2) wx, absorb(firm) vce(cluster firm) `eopt' ///
        wildbootstrap(reps(199) seed(41) weighttype(webb) `bcopt' nodots)
    matrix P = e(wb_p)
    local C = e(wb_N_clust)
    capture drop D_*
    quietly tabulate firm, generate(D_)
    if "`bcv'" == "" local bcv firm
    set seed 41
    _ctools_hdfe_boot wilddraw, clusters(`C') reps(199) type(webb)
    local bad
    forvalues k = 1/2 {
        mata: _wb_t = _bsref_wre_t(st_data(., "y"), st_data(., "x"), (st_data(., "wx"), st_data(., "D_*")), ///
            st_data(., "z1 z2"), J(st_nobs(), 1, 1), st_data(., "firm"), st_data(., "`bcv'"), `k', 0, `est', `kc', _ctools_wild_v)
        mata: st_local("p", strofreal(sum(abs(_wb_t[|2 \ .|]) :> abs(_wb_t[1])) / 199, "%21.17g"))
        if !(abs(`p' - P[1, `k']) < 1e-12) local bad `bad' p`k'=`=P[1,`k']'/`p'
    }
    mata: mata drop _wb_t
    _ctools_hdfe_boot wildclear
    if "`bad'" == "" test_pass "`lab': p-values equal the Mata WRE's"
    else test_fail "`lab'" "`bad'; clusters `C'"
}

* Interval bounds of the two-endogenous LIML design (projected), exactly:
* the Mata WRE's p-value just inside and just outside each bound
_civwb_data
civreghdfe y2 (x x2 = z1 z2 z3) wx, absorb(year) vce(cluster firm) liml ///
    wildbootstrap(reps(199) seed(11) nodots)
matrix CI = e(wb_ci)
local C = e(wb_N_clust)
capture drop D_*
quietly tabulate year, generate(D_)
set seed 11
_ctools_hdfe_boot wilddraw, clusters(`C') reps(199) type(rademacher)
local bad
forvalues k = 1/2 {
    local s = _se[`: word `k' of x x2']
    foreach side in 1 2 {
        local dir = cond(`side' == 1, 1, -1)
        foreach w in in out {
            local b0 = CI[`k', `side'] + cond("`w'" == "in", 1, -1) * `dir' * 1e-6 * `s'
            mata: _wb_t = _bsref_wre_t(st_data(., "y2"), st_data(., "x x2"), (st_data(., "wx"), st_data(., "D_*")), ///
                st_data(., "z1 z2 z3"), J(st_nobs(), 1, 1), st_data(., "firm"), st_data(., "firm"), `k', `b0', 1, 0, _ctools_wild_v)
            mata: st_local("p`w'", strofreal(sum(abs(_wb_t[|2 \ .|]) :> abs(_wb_t[1])) / 199, "%21.17g"))
        }
        if missing(`pin', `pout') | !(`pin' > 0.05 & `pout' <= 0.05) local bad `bad' ci(`k',`side')=`pin'/`pout'
    }
}
mata: mata drop _wb_t
_ctools_hdfe_boot wildclear
if "`bad'" == "" test_pass "LIML, two endogenous (projected): interval bounds exact against the Mata WRE (1e-6 se)"
else test_fail "LIML interval bounds" "`bad'"

* The projected path on a nested design gives the aggregate path's results
_civwb_data
civreghdfe y (x = z1 z2) wx, absorb(firm) vce(cluster firm) wildbootstrap(reps(99) seed(35) nodots)
matrix Pa = e(wb_p)
matrix Ca = e(wb_ci)
local pa `e(wb_fe_path)'
civreghdfe y (x = z1 z2) wx, absorb(firm) vce(cluster firm) wildbootstrap(reps(99) seed(35) nodots _projected)
matrix Pp = e(wb_p)
matrix Cp = e(wb_ci)
local pp `e(wb_fe_path)'
if mreldif(Pa, Pp) == 0 & mreldif(Ca, Cp) < 1e-8 & "`pa'" == "nested" & "`pp'" == "projected" ///
    test_pass "projected and aggregate paths agree on a nested design"
else test_fail "path agreement" "p `=mreldif(Pa, Pp)' ci `=mreldif(Ca, Cp)' paths `pa' `pp'"

* fedgp(partialled) on a crossed design takes the aggregate path
civreghdfe y (x = z1 z2) wx, absorb(year) vce(cluster firm) wildbootstrap(reps(49) seed(36) fedgp(partialled) noci nodots)
if "`e(wb_fe_path)'" == "partialled" & colsof(e(wb_p)) == 2 test_pass "fedgp(partialled): the partialled path"
else test_fail "fedgp(partialled)" "path `e(wb_fe_path)'"

* e(b), e(V) and the diagnostics are unchanged; coefs(), noci, replay
civreghdfe y (x = z1 z2) wx, absorb(firm) vce(cluster firm)
matrix b0 = e(b)
matrix V0 = e(V)
local j0 = e(j)
civreghdfe y (x = z1 z2) wx, absorb(firm) vce(cluster firm) ///
    wildbootstrap(reps(49) seed(36) coefs(wx) noci nodots) nowildtable
local ok = mreldif(b0, e(b)) == 0 & mreldif(V0, e(V)) == 0 & reldif(`j0', e(j)) == 0 & ///
    "`e(wb_coefs)'" == "wx" & colsof(e(wb_p)) == 1 & "`e(wb_method)'" == "wre" & e(wb_reps) == 49 & ///
    reldif(el(e(wb_t), 1, 1), _b[wx] / _se[wx]) < 1e-12
capture confirm matrix e(wb_ci)
local noci = _rc != 0
capture noisily civreghdfe
if `ok' & `noci' & _rc == 0 test_pass "e(b), e(V), e(j) unchanged; coefs(), noci, nowildtable, replay"
else test_fail "outputs" "ok `ok' noci `noci' replay rc `=_rc'"

* nonull posts the WUE label
civreghdfe y (x = z1 z2) wx, absorb(firm) vce(cluster firm) wildbootstrap(reps(49) seed(36) nonull noci nodots)
if "`e(wb_method)'" == "wue" test_pass "nonull: e(wb_method) wue"
else test_fail "nonull label" "`e(wb_method)'"

* With fevce(bootstrap): both run on one fit, each as alone
civreghdfe y (x = z1 z2) wx, absorb(firm, savefe) vce(cluster firm) fevce(bootstrap, reps(20) seed(37) nodots)
rename __fese1__ se_alone
drop __hdfe1__
civreghdfe y (x = z1 z2) wx, absorb(firm) vce(cluster firm) wildbootstrap(reps(99) seed(38) nodots)
matrix Pw = e(wb_p)
civreghdfe y (x = z1 z2) wx, absorb(firm, savefe) vce(cluster firm) ///
    wildbootstrap(reps(99) seed(38) nodots) fevce(bootstrap, reps(20) seed(37) nodots)
count if reldif(__fese1__, se_alone) > 1e-12
if r(N) == 0 & mreldif(Pw, e(wb_p)) == 0 & "`e(fevce)'" == "bootstrap" ///
    test_pass "wildbootstrap() with fevce(bootstrap): each as when run alone"
else test_fail "wild with fevce" "SE rows differ `r(N)'; p `=mreldif(Pw, e(wb_p))'"
drop __hdfe1__ __fese1__ se_alone

* wildbootstrap without options, in all three commands
_civwb_data
capture civreghdfe y (x = z1 z2) wx, absorb(firm) vce(cluster firm) wildbootstrap
local r1 = _rc
local m1 `e(wb_method)'
capture creghdfe y x wx, absorb(firm) vce(cluster firm) wildbootstrap
local r2 = _rc
local m2 `e(wb_method)'
gen ey = exp(y / 4)
capture cppmlhdfe ey x wx, absorb(firm) vce(cluster firm) wildbootstrap
local r3 = _rc
local m3 `e(wb_method)'
if `r1' == 0 & `r2' == 0 & `r3' == 0 & "`m1' `m2' `m3'" == "wre wcr score" ///
    test_pass "wildbootstrap without options: civreghdfe, creghdfe, cppmlhdfe"
else test_fail "bare wildbootstrap" "rc `r1' `r2' `r3'; methods `m1' `m2' `m3'"

* Refusals (plan 4.6)
local e1 "absorb(firm) wildbootstrap(seed(1))"
local e2 "absorb(firm) vce(bootstrap, reps(10) seed(1)) wildbootstrap(seed(1))"
local e3 "absorb(year) vce(robust) wildbootstrap(seed(1)) [fw=fw]"
local e4 "absorb(firm) vce(cluster firm) wildbootstrap(seed(1) coefs(z1))"
local e5 "absorb(firm) vce(cluster firm) gmm2s wildbootstrap(seed(1))"
local e6 "absorb(firm) vce(cluster firm) cue wildbootstrap(seed(1))"
local e7 "absorb(firm) vce(cluster firm year) wildbootstrap(seed(1))"
local e8 "absorb(firm) vce(cluster firm) wildbootstrap(seed(1) bootcluster(grp year))"
forvalues e = 1/8 {
    local opts `e`e''
    local wexp
    if strpos("`opts'", "[fw=fw]") {
        local wexp [fw=fw]
        local opts = subinstr("`opts'", "[fw=fw]", "", 1)
    }
    capture civreghdfe y (x = z1 z2) wx `wexp', `opts'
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
quietly civreghdfe y (x = z z2) [fw=f], absorb(id) vce(robust) wildbootstrap(bootcluster(g) reps(999) seed(7))
matrix fw_p = e(wb_p)
matrix fw_ci = e(wb_ci)
expand f
quietly civreghdfe y (x = z z2), absorb(id) vce(robust) wildbootstrap(bootcluster(g) reps(999) seed(7))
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
gen y = 0.3*x + rnormal()
gen hd_g = ceil(_n/8)
quietly replace hd_g = . in 1/2
foreach spec in "wildbootstrap(bootcluster(hd_g) reps(19) seed(1) nodots)" {
    capture civreghdfe y (x = z), absorb(id) vce(robust) `spec'
    local rc_in = _rc
    capture civreghdfe y (x = z) if _n > 2, absorb(id) vce(robust) `spec'
    if `rc_in' == 459 & _rc == 0 test_pass "missing resampling values: `spec'"
    else test_fail "missing resampling values: `spec'" "rc `rc_in' and `=_rc'"
}

noi print_summary "civreghdfe_wild"
}

    global CTOOLS_TEST_COMPLETE "checks"
