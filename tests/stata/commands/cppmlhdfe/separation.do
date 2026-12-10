/* Regression contracts for SEP22_ASTRA_AUDIT.md. No network data required. */
do tests/stata/lib/validate_setup.do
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
        cppmlhdfe y x if _n <= 401 [aw=w], absorb(g) vce(cluster cl) offset(off)
        assert e(N) == 380
        assert e(sample) == (_n <= 400 & g != `zero')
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
    capture cppmlhdfe y x, absorb(g) vce(cluster one)
    assert _rc == 459
    * A deliberately large guard threshold must fail, not count retained rows
    * as repeatedly dropped. A subsequent ordinary fit must remain usable.
    capture cppmlhdfe y x, absorb(g) septolerance(10)
    assert _rc == 0
    cppmlhdfe y x, absorb(g)
    assert e(num_singletons) == 80
    assert e(num_separated) == 0
    assert e(sample) == (g <= 6)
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
    local rb = _b[x]
    quietly cppmlhdfe y x, absorb(year id#c.t)
    assert e(N) == `rN'
    assert reldif(_b[x], `rb') < 1e-7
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
    local rse = _se[x]
    quietly cppmlhdfe y x d [fw=w], absorb(i t)
    assert e(N) == `rN' & e(num_singletons) == 0
    assert reldif(_se[x], `rse') < 1e-7
}
if _rc test_fail "fweight singletons on the separation refit, as ppmlhdfe" "r(`=_rc')"
else test_pass "fweight singletons on the separation refit, as ppmlhdfe"

print_summary "separation"
if $TESTS_FAILED > 0 exit 9

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
