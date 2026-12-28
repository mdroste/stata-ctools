* creghdfe, wildbootstrap().
* Reference: boottest 4.5.5, with the same seed. p-values must be equal;
* interval bounds are checked through boottest's own p-value just inside and
* just outside each bound (boottest's bounds stop within one replicate step
* of the level, so they are not compared directly).

do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/bootstrap_reference.do"

quietly {

noi di as text "Running creghdfe wildbootstrap() checks..."

* The data: 60 women of nlswork, no singleton panels
capture program drop _wb_data
program define _wb_data
    ctools_fixture nlswork, clear
    keep if inrange(idcode, 1, 60) & !missing(ln_wage, tenure, ttl_exp, year)
    bysort idcode: keep if _N >= 2
    sort idcode year
    gen w = 0.5 + mod(idcode * 7 + year, 11) / 10
    gen grp = ceil(idcode / 4)
end

capture which boottest
local have_bt = !_rc
capture which reghdfe
local have_bt = `have_bt' & !_rc
if !`have_bt' {
    test_skip "wildbootstrap() against boottest" "boottest or reghdfe is not installed"
}
else {

    * designs: label | creghdfe and reghdfe options | boottest options | ptype
    local d1 "nested|absorb(idcode) vce(cluster idcode)|weighttype(rademacher)"
    local d2 "crossed (projected)|absorb(year) vce(cluster idcode)|weighttype(webb)"
    local d3 "aweights|absorb(idcode) vce(cluster idcode) [aw=w]|weighttype(mammen)"
    local d4 "unrestricted|absorb(year) vce(cluster idcode)|weighttype(rademacher) nonull"
    local d5 "robust|absorb(year) vce(robust)|weighttype(normal)"
    local d6 "equal-tailed|absorb(year) vce(cluster idcode)|weighttype(gamma) ptype(equaltail)"
    forvalues d = 1/6 {
        gettoken label rest : d`d', parse("|")
        gettoken bar rest : rest, parse("|")
        gettoken model rest : rest, parse("|")
        gettoken bar btopts : rest, parse("|")
        local wexp
        if strpos("`model'", "[aw=w]") {
            local wexp [aw=w]
            local model = subinstr("`model'", "[aw=w]", "", 1)
        }
        _wb_data
        creghdfe ln_wage tenure ttl_exp `wexp', `model' wildbootstrap(reps(199) seed(31) `btopts' nodots)
        matrix P = e(wb_p)
        matrix CI = e(wb_ci)
        matrix t = e(wb_t)
        local path `e(wb_fe_path)'
        local nonull = strpos("`btopts'", "nonull") > 0
        reghdfe ln_wage tenure ttl_exp `wexp', `model'
        local bad
        local j 0
        foreach c in tenure ttl_exp {
            local ++j
            bsref_boottest, coef(`c') opts(reps(199) seed(31) `btopts')
            if abs(r(p) - P[1, `j']) > 1e-12 local bad `bad' p(`c')=`=P[1,`j']'/`r(p)'
            * the interval: boottest's p just inside and just outside each bound
            if !`nonull' {
                local se = _se[`c']
                foreach side in 1 2 {
                    local x = CI[`j', `side']
                    local dir = cond(`side' == 1, 1, -1)
                    bsref_boottest, coef(`c') value(`=string(`x' + `dir' * 1e-5 * `se', "%21.17g")') opts(reps(199) seed(31) `btopts')
                    local pin = r(p)
                    bsref_boottest, coef(`c') value(`=string(`x' - `dir' * 1e-5 * `se', "%21.17g")') opts(reps(199) seed(31) `btopts')
                    local pout = r(p)
                    if missing(`pin', `pout') | !(`pin' > 0.05 & `pout' <= 0.05) local bad `bad' ci(`c',`side')=`pin'/`pout'
                }
            }
        }
        if "`bad'" == "" test_pass "`label' (`path'): p-values and interval bounds agree with boottest"
        else test_fail "`label'" "`bad'"
    }

    * Coarser bootstrap clusters (bootcluster()): boottest 4.5.5 fails with
    * r(3301) in crosstabCapstarMinus whenever bootcluster() is coarser than
    * the clusters, so the oracle is the replicate-by-replicate WCR in Mata
    * (the effect as dummies) on the weights drawn for the same seed
    _wb_data
    creghdfe ln_wage tenure ttl_exp, absorb(idcode) vce(cluster idcode) ///
        wildbootstrap(reps(199) seed(39) bootcluster(grp) nodots)
    matrix P = e(wb_p)
    local C = e(wb_N_clust)
    egen long cl = group(idcode)
    egen long bc = group(grp)
    quietly tabulate idcode, generate(D_)
    set seed 39
    _ctools_hdfe_boot wilddraw, clusters(`C') reps(199) type(rademacher)
    mata: _wb_X = st_data(., "tenure ttl_exp"), st_data(., "D_*")
    local bad
    forvalues k = 1/2 {
        mata: _wb_t = _bsref_wild_t2(_wb_X, st_data(., "ln_wage"), st_data(., "cl"), st_data(., "bc"), `k', _ctools_wild_v)
        mata: st_local("p", strofreal(sum(abs(_wb_t[|2 \ .|]) :> abs(_wb_t[1]) * (1 + 1e-10)) / 199, "%21.17g"))
        if abs(`p' - P[1, `k']) > 1e-12 local bad `bad' p`k'=`=P[1,`k']'/`p'
    }
    mata: mata drop _wb_X _wb_t
    _ctools_hdfe_boot wildclear
    if "`bad'" == "" & `C' == 15 test_pass "bootcluster(): 15 coarser clusters, p-values equal the Mata oracle's"
    else test_fail "bootcluster" "`bad'; clusters `C'"

    * Two absorbed effects: boottest after areg with the second as dummies
    _wb_data
    creghdfe ln_wage tenure ttl_exp, absorb(idcode year) vce(cluster idcode) ///
        wildbootstrap(reps(199) seed(32) weighttype(webb) nodots)
    matrix P = e(wb_p)
    local path `e(wb_fe_path)'
    areg ln_wage tenure ttl_exp i.year, absorb(idcode) vce(cluster idcode)
    bsref_boottest, coef(tenure) opts(reps(199) seed(32) weighttype(webb))
    local p1 = r(p)
    bsref_boottest, coef(ttl_exp) opts(reps(199) seed(32) weighttype(webb))
    if abs(`p1' - P[1, 1]) < 1e-12 & abs(r(p) - P[1, 2]) < 1e-12 & "`path'" == "projected" ///
        test_pass "two effects (projected): p-values equal boottest after areg with year dummies"
    else test_fail "two effects" "p `=P[1,1]' `=P[1,2]' vs `p1' `r(p)'; path `path'"

    * fedgp(partialled): the bootstrap of the demeaned regression
    _wb_data
    creghdfe ln_wage tenure ttl_exp, absorb(year) vce(cluster idcode) ///
        wildbootstrap(reps(199) seed(33) fedgp(partialled) nodots)
    matrix P = e(wb_p)
    local path `e(wb_fe_path)'
    foreach v in ln_wage tenure ttl_exp {
        egen double m_`v' = mean(`v'), by(year)
        gen double d_`v' = `v' - m_`v'
    }
    regress d_ln_wage d_tenure d_ttl_exp, nocons vce(cluster idcode)
    bsref_boottest, coef(d_tenure) opts(reps(199) seed(33))
    local p1 = r(p)
    bsref_boottest, coef(d_ttl_exp) opts(reps(199) seed(33))
    if abs(`p1' - P[1, 1]) < 1e-12 & abs(r(p) - P[1, 2]) < 1e-12 & "`path'" == "partialled" ///
        test_pass "fedgp(partialled): p-values equal boottest on the demeaned regression"
    else test_fail "fedgp(partialled)" "p `=P[1,1]' `=P[1,2]' vs `p1' `r(p)'; path `path'"

    * Enumeration with 8 clusters: 256 sign vectors, no draw
    _wb_data
    keep if idcode <= 9
    set seed 34
    local state0 = c(rngstate)
    creghdfe ln_wage tenure ttl_exp, absorb(idcode) vce(cluster idcode) wildbootstrap(nodots)
    local same = (c(rngstate) == "`state0'")
    matrix P = e(wb_p)
    local reps = e(wb_reps)
    local enum = e(wb_enumerated)
    local C = e(wb_N_clust)
    reghdfe ln_wage tenure ttl_exp, absorb(idcode) vce(cluster idcode)
    bsref_boottest, coef(tenure) opts(reps(999))
    if `enum' == 1 & `reps' == 2^`C' & r(reps) == `reps' & `same' & abs(r(p) - P[1, 1]) < 1e-12 ///
        test_pass "enumeration: all 2^`C' sign vectors, RNG state unchanged, p equals boottest's"
    else test_fail "enumeration" "enum `enum' reps `reps'/`r(reps)' same `same' p `=P[1,1]' vs `r(p)'"
}


* The projected path on a nested design gives the aggregate path's results
_wb_data
creghdfe ln_wage tenure ttl_exp, absorb(idcode) vce(cluster idcode) wildbootstrap(reps(99) seed(35) nodots)
matrix Pa = e(wb_p)
matrix Ca = e(wb_ci)
local pa `e(wb_fe_path)'
creghdfe ln_wage tenure ttl_exp, absorb(idcode) vce(cluster idcode) wildbootstrap(reps(99) seed(35) nodots _projected)
matrix Pp = e(wb_p)
matrix Cp = e(wb_ci)
local pp `e(wb_fe_path)'
if mreldif(Pa, Pp) == 0 & mreldif(Ca, Cp) < 1e-8 & "`pa'" == "nested" & "`pp'" == "projected" ///
    test_pass "projected and aggregate paths agree on a nested design"
else test_fail "path agreement" "p `=mreldif(Pa, Pp)' ci `=mreldif(Ca, Cp)' paths `pa' `pp'"

* e(b), e(V) and the analytic table are unchanged; replay and nowildtable
creghdfe ln_wage tenure ttl_exp, absorb(idcode) vce(cluster idcode)
matrix b0 = e(b)
matrix V0 = e(V)
creghdfe ln_wage tenure ttl_exp, absorb(idcode) vce(cluster idcode) ///
    wildbootstrap(reps(49) seed(36) coefs(ttl_exp) noci nodots) nowildtable
local ok = mreldif(b0, e(b)) == 0 & mreldif(V0, e(V)) == 0 & "`e(wb_coefs)'" == "ttl_exp" & ///
    colsof(e(wb_p)) == 1 & "`e(wb_method)'" == "wcr" & e(wb_reps) == 49
capture confirm matrix e(wb_ci)
local noci = _rc != 0
capture noisily creghdfe
if `ok' & `noci' & _rc == 0 test_pass "e(b), e(V) unchanged; coefs(), noci, nowildtable, replay"
else test_fail "outputs" "ok `ok' noci `noci' replay rc `=_rc'"

* With fevce(bootstrap): both run on one fit, each as alone
creghdfe ln_wage tenure ttl_exp, absorb(idcode, savefe) vce(cluster idcode) ///
    fevce(bootstrap, reps(20) seed(37) nodots)
rename __fese1__ se_alone
drop __hdfe1__
creghdfe ln_wage tenure ttl_exp, absorb(idcode) vce(cluster idcode) wildbootstrap(reps(99) seed(38) nodots)
matrix Pw = e(wb_p)
creghdfe ln_wage tenure ttl_exp, absorb(idcode, savefe) vce(cluster idcode) ///
    wildbootstrap(reps(99) seed(38) nodots) fevce(bootstrap, reps(20) seed(37) nodots)
count if reldif(__fese1__, se_alone) > 1e-12
if r(N) == 0 & mreldif(Pw, e(wb_p)) == 0 & "`e(fevce)'" == "bootstrap" ///
    test_pass "wildbootstrap() with fevce(bootstrap): each as when run alone"
else test_fail "wild with fevce" "SE rows differ `r(N)'; p `=mreldif(Pw, e(wb_p))'"

* Refusals (plan 4.6)
gen fw = 1 + mod(_n, 3)
local e1 "absorb(idcode) wildbootstrap(seed(1))"
local e2 "absorb(idcode) vce(bootstrap, reps(10) seed(1)) wildbootstrap(seed(1))"
local e3 "absorb(year) vce(robust) wildbootstrap(seed(1)) [fw=fw]"
local e4 "absorb(idcode) vce(cluster idcode) wildbootstrap(seed(1) coefs(hours))"
local e5 "absorb(idcode) vce(cluster idcode) wildbootstrap(seed(1) weighttype(uniform))"
local e6 "absorb(idcode) vce(cluster idcode) wildbootstrap(seed(1) bootcluster(grp year))"
local e7 "absorb(idcode) vce(cluster idcode) wildbootstrap(seed(1) fedgp(other))"
forvalues e = 1/7 {
    local opts `e`e''
    local wexp
    if strpos("`opts'", "[fw=fw]") {
        local wexp [fw=fw]
        local opts = subinstr("`opts'", "[fw=fw]", "", 1)
    }
    capture creghdfe ln_wage tenure ttl_exp `wexp', `opts'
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
quietly creghdfe y x x2 [fw=f], absorb(id) vce(robust) wildbootstrap(bootcluster(g) reps(999) seed(7))
matrix fw_p = e(wb_p)
matrix fw_ci = e(wb_ci)
expand f
quietly creghdfe y x x2, absorb(id) vce(robust) wildbootstrap(bootcluster(g) reps(999) seed(7))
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
    capture creghdfe y x, absorb(id) vce(robust) `spec'
    local rc_in = _rc
    capture creghdfe y x if _n > 2, absorb(id) vce(robust) `spec'
    if `rc_in' == 459 & _rc == 0 test_pass "missing resampling values: `spec'"
    else test_fail "missing resampling values: `spec'" "rc `rc_in' and `=_rc'"
}

noi print_summary "creghdfe_wild"
}

    global CTOOLS_TEST_COMPLETE "checks"
