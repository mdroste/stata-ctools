/* Regression contracts for SEP22_ASTRA_AUDIT.md. No network data required. */
do tests/stata/lib/validate_setup.do
capture noisily {
    clear
    set obs 400
    set seed 45678
    gen g = ceil(_n/20)
    gen double cl = g + cond(mod(_n,2), .1, .2)
    egen cid = group(cl)
    gen double x = rnormal()
    gen double y = .4*x + g/10 + rnormal()
    gen double yp = rpoisson(exp(.3*x+g/100))
    foreach cmd in creghdfe cppmlhdfe {
        local dep = cond("`cmd'" == "creghdfe", "y", "yp")
        `cmd' `dep' x, absorb(g) vce(cluster cl)
        assert e(N_clust) == 40
        matrix V = e(V)
        `cmd' `dep' x, absorb(g) vce(cluster cid)
        assert e(N_clust) == 40
        mata: assert(mreldif(st_matrix("V"),st_matrix("e(V)")) < 1e-7)
    }
}
if _rc test_fail "S03 cluster partition invariance" "r(`=_rc')"
else test_pass "S03 cluster partition invariance"
print_summary "cluster_partition_invariance"
if $TESTS_FAILED > 0 exit 9

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
