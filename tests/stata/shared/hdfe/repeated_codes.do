do tests/stata/lib/validate_setup.do
quietly ctools, threads(4)
clear
set obs 140000
set seed 34823
gen double x = rnormal()
gen double z = rnormal()
gen long y = rpoisson(exp(.2*x - .1*z))
gen double g = mod(_n, 100)
gen int h = floor(50*runiform())

* A code missed by the prefix and the spaced samples must still be
* counted. Relabeling above the small table's range preserves every group.
foreach late in 0 101 2.5 50000 {
    quietly replace g = `late' in 135678
    gen double big = 20000 + 2*g
    foreach cmd in creghdfe cppmlhdfe {
        capture noisily {
            quietly `cmd' y x z, absorb(g h)
            assert e(N) == _N - (`late' != 0)
            gen byte kept = e(sample)
            matrix b = e(b)
            matrix V = e(V)
            quietly `cmd' y x z, absorb(big h)
            assert kept == e(sample)
            mata: assert(mreldif(st_matrix("b"), st_matrix("e(b)")) == 0)
            mata: assert(mreldif(st_matrix("V"), st_matrix("e(V)")) == 0)
        }
        if _rc test_fail "`cmd' late code `late'" "r(`=_rc')"
        else test_pass "`cmd' late code `late'"
        capture drop kept
    }
    drop big
}
print_summary "repeated fixed effect codes"
global CTOOLS_TEST_COMPLETE "checks"
