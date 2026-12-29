do tests/stata/lib/validate_setup.do
clear
set obs 170000
set seed 2193
gen int firm = mod(_n, 850)
gen int group = floor(100*runiform())
gen int year = mod(floor((_n-1)/850), 20)
gen byte w = mod(_n, 3) + 1
forvalues j = 1/5 {
    gen double x`j' = rnormal()
}
gen double y = 7 + x1 - .4*x2 + rnormal()

* Six columns cross the threshold for sums during FE setup. Removing even
* one singleton must invalidate those sums and any scales derived from them.
foreach singleton in 0 1 {
    if `singleton' replace firm = 999 in 150001
    foreach spec in one two three weighted {
        local fe firm
        if "`spec'" != "one" local fe firm group
        if "`spec'" == "three" local fe firm group year
        local weight
        if "`spec'" == "weighted" local weight [aw=w]
        capture noisily {
            quietly ctools, threads(1)
            quietly creghdfe y x1-x5 `weight', absorb(`fe')
            assert e(N) == _N - `singleton'
            gen byte kept = e(sample)
            matrix b = e(b)
            matrix V = e(V)
            scalar total = e(tss)
            quietly ctools, threads(8)
            quietly creghdfe y x1-x5 `weight', absorb(`fe')
            assert kept == e(sample)
            assert e(tss) == scalar(total)
            mata: assert(mreldif(st_matrix("b"), st_matrix("e(b)")) == 0)
            mata: assert(mreldif(st_matrix("V"), st_matrix("e(V)")) == 0)
        }
        if _rc test_fail "column moments, `spec', singleton `singleton'" "r(`=_rc')"
        else test_pass "column moments, `spec', singleton `singleton'"
        capture drop kept
    }
}
print_summary "column moments during fixed effect setup"
global CTOOLS_TEST_COMPLETE "checks"
