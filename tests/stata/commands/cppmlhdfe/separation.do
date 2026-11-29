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
print_summary "separation"
if $TESTS_FAILED > 0 exit 9

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
