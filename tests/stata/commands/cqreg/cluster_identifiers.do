/* Targeted regression tests for audit findings A18--A29. */
do tests/stata/lib/validate_setup.do
set seed 516083
program p2_clusters
    clear
    set seed 45021
    set obs 400
    gen double x = rnormal()
    gen double y = .7*x+rnormal()
    gen long g = ceil(_n/20)
    gen double fraction = g/100
    gen double large = 1e12+g
    gen str20 textgroup = string(g)
    cqreg y x, vce(cluster g)
    tempname original_b original_V
    matrix `original_b' = e(b)
    matrix `original_V' = e(V)
    foreach group in fraction large textgroup {
        cqreg y x, vce(cluster `group')
        assert e(N_clust) == 20
        assert_matrix_equal `original_b' e(b) $DEFAULT_SIGFIGS "cluster relabeling coefficients"
        assert_matrix_equal `original_V' e(V) $DEFAULT_SIGFIGS "cluster relabeling covariance"
    }
end

capture noisily p2_clusters
if _rc test_fail "A18-A29: clusters" "r(`=_rc')"
else test_pass "A18-A29: clusters"
print_summary "cluster_identifiers"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
