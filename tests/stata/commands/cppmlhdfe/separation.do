* Separation: the sample and row alignment after it, guards and recovery,
* slope-only absorbed terms and fweight singletons on the refit, as ppmlhdfe;
* only separated observations dropped by the ReLU check.
do tests/stata/lib/validate_setup.do
* ppmlhdfe and cppmlhdfe both converge to 1e-8 in the deviance; their
* estimates agree far closer than that on these fits
global PPML_SEP_TOL 1e-9
capture noisily {
    foreach zero in 1 10 20 {
        clear
        set obs 402
        set seed 45681
        gen g = ceil(_n/20)
        replace g = 99 in 401
        gen double cl = mod(_n,37)/100
        gen double x = rnormal()
        gen double off = rnormal()/10
        gen double w = 1+runiform()
        gen double y = rpoisson(exp(.3*x+off))
        replace y = 0 if g == `zero'
        * ppmlhdfe refuses aweights (r(101)); with the same weights as
        * pweights it gives the aweighted fit (parity.do, Section 7)
        ppmlhdfe y x if _n <= 401 [pw=w], absorb(g) vce(cluster cl) offset(off)
        local rN = e(N)
        local rnc = e(N_clust)
        matrix RB = e(b)
        matrix RV = e(V)
        tempvar rs
        gen byte `rs' = e(sample)
        cppmlhdfe y x if _n <= 401 [aw=w], absorb(g) vce(cluster cl) offset(off)
        assert e(N) == `rN' & e(N_clust) == `rnc'
        assert e(sample) == `rs'
        assert mreldif(RB, e(b)) < $PPML_SEP_TOL & mreldif(RV, e(V)) < $PPML_SEP_TOL
        matrix B = e(b)
        matrix V = e(V)
        local nc = e(N_clust)
        drop if _n > 400 | g == `zero'
        cppmlhdfe y x [aw=w], absorb(g) vce(cluster cl) offset(off)
        assert e(N_clust) == `nc'
        mata: assert(mreldif(st_matrix("B"),st_matrix("e(b)")) < 1e-7)
        mata: assert(mreldif(st_matrix("V"),st_matrix("e(V)")) < 1e-7)
    }
}
if _rc test_fail "S06 PPML separation and row alignment" "r(`=_rc')"
else test_pass "S06 PPML separation and row alignment"

capture noisily {
    clear
    set obs 200
    set seed 922
    gen g = ceil(_n/20)
    gen double x = rnormal()
    gen y = (_n < 110)
    gen byte one = 1
    * One retained cluster: ppmlhdfe posts a zero covariance (rc 0, every SE
    * 0, as the one cluster's scores sum to zero); cppmlhdfe deliberately
    * refuses the fit instead (r(459)), as creghdfe does with r(498).
    quietly ppmlhdfe y x, absorb(g) vce(cluster one)
    assert e(N_clust) == 1 & _se[x] == 0
    capture cppmlhdfe y x, absorb(g) vce(cluster one)
    assert _rc == 459
    * A deliberately large guard threshold must fail, not count retained rows
    * as repeatedly dropped. A subsequent ordinary fit must remain usable.
    capture cppmlhdfe y x, absorb(g) septolerance(10)
    assert _rc == 0
    ppmlhdfe y x, absorb(g)
    local rN = e(N)
    local rsing = e(num_singletons)
    local rsep = e(num_separated)
    matrix RB = e(b)
    tempvar rs
    gen byte `rs' = e(sample)
    cppmlhdfe y x, absorb(g)
    assert e(N) == `rN' & e(num_singletons) == `rsing' & e(num_separated) == `rsep'
    assert e(sample) == `rs'
    assert mreldif(RB, e(b)) < $PPML_SEP_TOL
}
if _rc test_fail "S05/S06 PPML guards and recovery" "r(`=_rc')"
else test_pass "S05/S06 PPML guards and recovery"
* slope-only absorbed terms are screened for separation, as ppmlhdfe
capture noisily {
    clear
    set seed 3
    set obs 400
    generate id = ceil(_n/8)
    generate year = mod(_n, 8)
    generate t = year - 3.5
    generate x = rnormal()
    generate y = rpoisson(exp(.3*x))
    replace y = 0 if id == 5
    quietly ppmlhdfe y x, absorb(year id#c.t)
    local rN = e(N)
    matrix RB = e(b)
    matrix RV = e(V)
    quietly cppmlhdfe y x, absorb(year id#c.t)
    assert e(N) == `rN'
    assert mreldif(RB, e(b)) < $PPML_SEP_TOL & mreldif(RV, e(V)) < $PPML_SEP_TOL
}
if _rc test_fail "slope-only absorbed terms are screened for separation, as ppmlhdfe" "r(`=_rc')"
else test_pass "slope-only absorbed terms are screened for separation, as ppmlhdfe"

* fweight singletons on the separation refit, as ppmlhdfe
capture noisily {
    clear
    set seed 11
    set obs 270
    generate i = ceil(_n/9)
    generate t = mod(_n-1, 9) + 1
    generate x = rnormal()
    generate w = 1 + mod(_n, 3)
    generate y = rpoisson(exp(0.5 + 0.3*x))
    generate d = 0
    replace d = 1 if inlist(_n, 5, 50, 100)
    replace y = 0 if d == 1
    set obs 272
    replace i = 1 in 271
    replace t = 10 in 271
    replace x = 0.2 in 271
    replace d = 1 in 271
    replace y = 0 in 271
    replace w = 1 in 271
    replace i = 2 in 272
    replace t = 10 in 272
    replace x = -0.4 in 272
    replace d = 0 in 272
    replace y = 4 in 272
    replace w = 3 in 272
    quietly ppmlhdfe y x d [fw=w], absorb(i t)
    local rN = e(N)
    local rsing = e(num_singletons)
    matrix RB = e(b)
    matrix RV = e(V)
    quietly cppmlhdfe y x d [fw=w], absorb(i t)
    assert e(N) == `rN' & e(num_singletons) == `rsing'
    assert mreldif(RB, e(b)) < $PPML_SEP_TOL & mreldif(RV, e(V)) < $PPML_SEP_TOL
}
if _rc test_fail "fweight singletons on the separation refit, as ppmlhdfe" "r(`=_rc')"
else test_pass "fweight singletons on the separation refit, as ppmlhdfe"

* The ReLU check drops only separated observations. On these three-way panels
* with 86 to 91% zeros nothing is left to separate after the all-zero groups:
* the fit with separation(fe) converges, its scores sum to zero and every zero
* outcome keeps a positive fitted mean. ppmlhdfe's check drops observations
* on some of them.
capture program drop _sep_trade
program define _sep_trade
    args seed zeros
    clear
    set seed `seed'
    set obs 16
    generate int ex = _n
    generate double aex = rnormal()*.7
    expand 16
    bysort ex: generate int im = _n
    drop if ex == im
    generate double pr = rnormal()
    expand 5
    bysort ex im: generate int yr = _n
    generate double tar = rnormal() + .3*pr
    generate byte rta = runiform() < .2
    if "`zeros'" == "" generate double y = rpoisson(exp(-3 + aex + pr + .4*tar + .2*rta))
    else generate double y = exp(aex + pr + .4*tar + .2*rta + rnormal())*(runiform() > `zeros')
end
foreach panel in "9001" "9003" "9001 .85" "9004 .9" {
    capture noisily {
        quietly _sep_trade `panel'
        quietly cppmlhdfe y tar rta, absorb(ex#yr im#yr ex#im) separation(fe) d(sumfe)
        local rN = e(N)
        local rdev = e(deviance)
        matrix RB = e(b)
        predict double mu if e(sample), mu
        summarize mu if y == 0, meanonly
        assert r(min) > 1e-10
        generate double score = y - mu
        summarize score, meanonly
        assert abs(r(sum)) < 1e-5
        quietly cppmlhdfe y tar rta, absorb(ex#yr im#yr ex#im) tagsep(tag) zvarname(z)
        count if tag == 1 | (z > 0 & z < .)
        assert r(N) == 0
        quietly cppmlhdfe y tar rta, absorb(ex#yr im#yr ex#im)
        assert e(N) == `rN' & reldif(e(deviance), `rdev') < $PPML_SEP_TOL
        assert mreldif(RB, e(b)) < 1e-7
    }
    if _rc test_fail "ReLU drops only separated observations: panel `panel'" "r(`=_rc')"
    else test_pass "ReLU drops only separated observations: panel `panel'"
}

* Small samples with rows of negligible weight. The predictor of a row that
* separation(mu) flagged is arbitrary and must not enter the deviance, nor may a
* regressor that only such rows identify; and the final refit of the fixed
* effects must not throw a row far off. With separation(none) the separated
* rows' means still fall when the fit stops, so its deviance depends on the
* number of iterations and is compared to 1e-4.
capture program drop _sep_small
program define _sep_small
    args seed
    clear
    set seed `seed'
    local n = 20+int(150*runiform())
    set obs `n'
    gen id = ceil(runiform()*`n'/(2+int(5*runiform())))
    gen t = ceil(runiform()*(2+int(8*runiform())))
    gen g = ceil(runiform()*4)
    gen x = rnormal()
    gen z = runiform()<.2
    gen q = round(rnormal())
    gen d1 = runiform()<.1
    gen y = cond(runiform()<.7*runiform()+.2, 0, rpoisson(exp(.5*x)))
    replace y = 0 if d1 & runiform()<.95
    gen fw = 1+int(3*runiform())
    gen aw = exp(2*rnormal())
    gen off = rnormal()
    local u = runiform()
    gen x2 = rnormal()+t/3
end
foreach fit in "1029 1e-6 y x z, absorb(g t id) separation(mu)" ///
    "1065 1e-6 y x z d1, absorb(id t) separation(mu)" ///
    "1065 1e-6 y x z d1, absorb(id t) separation(all)" ///
    "5016 1e-6 y x z, absorb(id#g t) separation(mu)" ///
    "2034 1e-4 y x z, absorb(id#g t) separation(none)" {
    gettoken seed model : fit
    gettoken tol model : model
    capture noisily {
        quietly _sep_small `seed'
        quietly ppmlhdfe `model'
        local rN = e(N)
        local rsep = e(num_separated)
        local rdev = e(deviance)
        local rb = _b[x]
        quietly cppmlhdfe `model' d(sumfe)
        assert e(N) == `rN' & e(num_separated) == `rsep'
        assert reldif(e(deviance), `rdev') < `tol' & reldif(_b[x], `rb') < 1e-6
        predict double mu if e(sample), mu
        summarize y if e(sample), meanonly
        local sum_y = r(sum)
        summarize mu, meanonly
        assert reldif(r(sum), `sum_y') < 1e-6
    }
    if _rc test_fail "rows of negligible weight: seed `fit'" "r(`=_rc')"
    else test_pass "rows of negligible weight: seed `fit'"
}

print_summary "separation"
    global CTOOLS_TEST_COMPLETE "checks"
