do tests/stata/lib/validate_setup.do
clear
set obs 180000
set seed 72510
gen int firm = mod(_n, 900)
gen int group = runiformint(1, 100)
gen double x = rnormal()
gen double z = rnormal()
gen double y = 1 + x - .5*z + rnormal()
gen double w = .5 + runiform()
replace y = . in 1
replace w = 0 in 2

* Three columns can be prepared during indexing at this size. The second
* sample loses a singleton after loading, invalidating the early sums.
foreach drop in 0 1 {
    if `drop' replace firm = 901 in 170001
    foreach wt in aw pw {
        capture noisily {
            global CTOOLS_creghdfe_async off
            quietly ctools, threads(1)
            quietly creghdfe y x z [`wt'=w], absorb(firm group) dof(all)
            matrix b = e(b)
            matrix V = e(V)
            local methods "`e(dofmethod)'"
            scalar total = e(tss)
            global CTOOLS_creghdfe_async trace
            global CTOOLS_creghdfe_async_last
            quietly ctools, threads(4)
            quietly creghdfe y x z [`wt'=w], absorb(firm group)
            assert "$CTOOLS_creghdfe_async_last" == "1 0"
            assert e(sample) == (_n > 2 & firm != 901)
            assert e(N) == _N - 2 - `drop'
            assert "`e(dofmethod)'" == "`methods'"
            assert e(tss) == scalar(total)
            assert mreldif(b, e(b)) == 0 & mreldif(V, e(V)) == 0
        }
        if _rc test_fail "sample overlap, `wt', singleton `drop'" "r(`=_rc')"
        else test_pass "sample overlap, `wt', singleton `drop'"
    }
}
global CTOOLS_creghdfe_async
global CTOOLS_creghdfe_async_last
print_summary "weighted column preparation and sample posting"
global CTOOLS_TEST_COMPLETE "checks"
