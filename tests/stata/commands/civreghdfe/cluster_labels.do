* civreghdfe vce(cluster) gives the same e(V) for any labelling of the same
* clusters (fractional, large, negative, string), and refuses one cluster.
do tests/stata/lib/validate_setup.do
capture noisily {
    clear
    set obs 400
    set seed 45679
    gen g = ceil(_n/20)
    gen double frac = g/100
    gen double large = 1e12+g
    gen double neg = -g/100
    gen str8 strcl = string(g)
    gen h = mod(_n,17)
    gen double hfrac = h/100
    gen double z = rnormal()
    gen double x = z + rnormal()
    gen double y = .4*x + g/10 + rnormal()
    civreghdfe y (x=z), absorb(g) vce(cluster g)
    matrix V = e(V)
    foreach cl in frac large neg strcl {
        civreghdfe y (x=z), absorb(g) vce(cluster `cl')
        mata: assert(mreldif(st_matrix("V"),st_matrix("e(V)")) < 1e-7)
    }
    civreghdfe y (x=z), absorb(g) vce(cluster g h)
    matrix V = e(V)
    civreghdfe y (x=z), absorb(g) vce(cluster frac hfrac)
    mata: assert(mreldif(st_matrix("V"),st_matrix("e(V)")) < 1e-7)
    gen byte one_cluster = 1
    capture civreghdfe y (x=z), absorb(g) vce(cluster one_cluster)
    assert _rc == 459
    capture civreghdfe y (x=z), absorb(g) vce(cluster g one_cluster)
    assert _rc == 459
}
if _rc test_fail "S04 IV cluster labels" "r(`=_rc')"
else test_pass "S04 IV cluster labels"
print_summary "cluster_labels"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
