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

* Worker-firm panels of few moves: a worker's rows at a firm where every
* outcome of theirs is zero are separated by the two effects between them
* when no other row links the two groups of workers and firms the other way.
* cppmlhdfe finds those rows from the graph of the positive outcomes
* (ppml_pair_separated) and drops them. ppmlhdfe's ReLU check misses them
* (its regression leaves rows of negligible weight unsolved) and its fit
* then sends their means toward zero: they are its rows with a fitted mean
* below 1e-2 at a tight tolerance, where every other mean is 100 times
* larger. The check here is independent of both: the certificate that
* tagsep() and zvarname() return is zero on every other row, positive on
* these, and reghdfe leaves nothing of it on the two effects.
capture program drop _sep_moves
program define _sep_moves
    args seed workers firms moves
    clear
    set seed `seed'
    quietly set obs `workers'
    gen w = _n
    quietly expand 6
    bysort w: gen t = _n
    gen long f = 1 + mod(w, `firms')
    bysort w (t): gen byte mv = runiform() < `moves'
    bysort w (t): replace f = cond(mv, 1 + floor(runiform()*`firms'), f[_n-1]) if _n > 1
    bysort w (t): gen wa = rnormal() if _n == 1
    bysort w (t): replace wa = wa[_n-1] if _n > 1
    gen x = rnormal()
    gen y = rpoisson(exp(1 + .3*x + .2*wa + mod(f,7)/7))
end
foreach design in "2 1000 100 .01" "3 2000 200 .01" "77 400 40 .02" {
    capture noisily {
        quietly _sep_moves `design'
        quietly ppmlhdfe y x, absorb(w f) d(ref_d) tolerance(1e-12)
        local ref_N = e(N)
        quietly predict double ref_mu, mu
        gen byte limit = ref_mu < 1e-2 if e(sample)
        quietly count if limit == 1
        local limit_rows = r(N)
        assert `limit_rows' > 0
        quietly count if limit == 1 & y != 0
        assert r(N) == 0
        quietly cppmlhdfe y x, absorb(w f) tagsep(sep) zvarname(z)
        assert sep == limit if limit < .
        assert z > 0 if sep == 1
        assert z == 0 if sep == 0
        quietly reghdfe z, absorb(w f) resid(z_left) keepsingletons tolerance(1e-12)
        quietly summarize z_left
        * (reghdfe's own residual on this panel is 1.5e-8 at any tolerance;
        * the certificate's values are whole numbers of 1 or more)
        assert max(abs(r(min)), abs(r(max))) < 1e-6
        quietly cppmlhdfe y x, absorb(w f)
        assert e(N) == `ref_N' - `limit_rows' & e(num_separated) == `limit_rows'
        matrix moves_b = e(b)
        quietly ppmlhdfe y x if limit == 0, absorb(w f) tolerance(1e-12)
        assert e(N) == `ref_N' - `limit_rows'
        assert mreldif(moves_b, e(b)) < 1e-7
    }
    if _rc test_fail "rows two effects separate: panel `design'" "r(`=_rc')"
    else test_pass "rows two effects separate: panel `design'"
}

* Three effects that separate rows which no two of them do: positive
* outcomes in the cells (1,1,1), (1,2,2) and (2,1,2), zeros in (1,1,2). The
* ReLU check finds them; ppmlhdfe is the reference.
capture noisily {
    clear
    set seed 4127
    set obs 400
    gen byte cell = 1 + mod(_n, 4)
    gen byte a = cond(cell == 3, 2, 1)
    gen byte b = cond(cell == 2, 2, 1)
    gen byte c = cond(cell == 1, 1, 2)
    gen double x = rnormal()
    gen double y = cond(cell == 4, 0, 1 + rpoisson(exp(.3*x)))
    quietly ppmlhdfe y x, absorb(a b c)
    local ref_N = e(N)
    local ref_sep = e(num_separated)
    matrix three_b = e(b)
    assert `ref_N' == 300
    quietly cppmlhdfe y x, absorb(a b c)
    assert e(N) == `ref_N' & e(num_separated) == `ref_sep'
    assert mreldif(three_b, e(b)) < $PPML_SEP_TOL
}
if _rc test_fail "rows three effects separate together" "r(`=_rc')"
else test_pass "rows three effects separate together"

* A worker-firm panel with year, occupation and county effects, where the
* county changes only with some of the moves: rows are separated by two
* effects and by more than two together. Every row dropped has a certificate
* that reghdfe confirms: zero where the outcome is positive, positive on the
* rows dropped, and with nothing left of it on the regressors and the
* effects. ppmlhdfe's ReLU check stops at its limit of iterations on this
* panel and keeps the rows; without them it gives the same sample and fit.
capture noisily {
    clear
    set seed 20261224
    set obs 20000
    gen long worker = ceil(_n/10)
    gen byte t = mod(_n-1, 10)
    gen long firm = ceil(runiform()*1000) if t == 0
    gen double u1 = runiform()
    gen double u2 = runiform()
    gen double u3 = runiform()
    replace firm = cond(u1 >= .05, firm[_n-1], cond(u2 < .01, ceil(u3*1000), ///
        floor((firm[_n-1]-1)/20)*20 + ceil(u3*20))) if t > 0
    gen byte s0 = ceil(runiform()*11) if t == 0
    replace s0 = s0[_n-1] if t > 0
    gen int year = s0 + t
    gen double wfe = rnormal() if t == 0
    replace wfe = wfe[_n-1] if t > 0
    gen double ffe = invnormal(mod(firm*0.6180339887498949,1)*0.998+0.001)
    gen double x1 = rnormal() + 0.5*wfe + 0.5*ffe
    gen double x2 = rnormal() + 0.3*wfe
    gen double y = rpoisson(exp(0.3*x1 + 0.2*x2 + 0.5*wfe + 0.5*ffe + 0.05*year))
    gen int occ = ceil(runiform()*300) if t == 0
    replace u1 = runiform()
    replace u2 = runiform()
    replace occ = cond(u1 < .03, min(300, max(1, occ[_n-1] + ceil(u2*11) - 6)), occ[_n-1]) if t > 0
    gen int county = ceil(runiform()*3000) if t == 0
    replace u1 = runiform()
    replace u2 = runiform()
    replace county = cond(firm != firm[_n-1] & u1 < .3, ceil(u2*3000), county[_n-1]) if t > 0
    local effects worker firm year occ county
    quietly cppmlhdfe y x1 x2, absorb(`effects') tagsep(sep) zvarname(z)
    quietly count if sep == 1
    local tagged = r(N)
    assert `tagged' > 300
    assert y == 0 & z > 0 if sep == 1
    assert z == 0 if sep == 0
    quietly reghdfe z x1 x2 if sep < ., absorb(`effects') resid(z_left) keepsingletons tolerance(1e-12)
    quietly summarize z_left
    assert max(abs(r(min)), abs(r(max))) < 1e-6
    quietly cppmlhdfe y x1 x2, absorb(`effects')
    local five_N = e(N)
    matrix five_b = e(b)
    assert e(num_separated) > 150
    quietly ppmlhdfe y x1 x2 if sep == 0, absorb(`effects')
    assert e(N) == `five_N' & e(num_separated) == 0
    assert mreldif(five_b, e(b)) < 1e-7
    * nothing more in what is left
    quietly keep if sep == 0
    drop sep z
    quietly cppmlhdfe y x1 x2, absorb(`effects') tagsep(sep)
    assert sep == 0
}
if _rc test_fail "rows several effects separate: certificate and sample" "r(`=_rc')"
else test_pass "rows several effects separate: certificate and sample"

print_summary "separation"
    global CTOOLS_TEST_COMPLETE "checks"
