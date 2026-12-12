* Small end-to-end checks of cqreg's fast paths (at most 603 obs): the
* density methods at three quantiles against qreg, robust and cluster
* variances, tie-aware order statistics and the iteration limit.
* An optional argument puts a plugin/ado build directory first on the adopath.
args builddir
do "tests/stata/lib/validate_setup.do"
if `"`builddir'"' != "" adopath ++ `"`builddir'"'
set seed 81273
set obs 603
generate double x1 = rnormal()
generate double x2 = rnormal()
generate double y = 2*x1 - 3*x2 + 4 + rnormal()
generate long cluster = ceil(_n/9)
generate byte keep = mod(_n,7) != 0

foreach q in .1 .5 .9 {
    foreach density in fitted residual kernel {
        capture noisily {
            quietly qreg y x1 x2 if keep, quantile(`q') vce(iid, `density')
            matrix expected_b = e(b)
            matrix expected_V = e(V)
            scalar expected_obj = e(sum_adev)
            scalar expected_q = e(q_v)
            quietly cqreg y x1 x2 if keep, quantile(`q') denmethod(`density')
            assert e(convcode) == 0
            assert e(N) == 517
            assert mreldif(e(b),expected_b) < 1e-6
            assert mreldif(e(V),expected_V) < 1e-6
            assert abs(e(sum_adev)-expected_obj) < 1e-6
            assert abs(e(q_v)-expected_q) < 1e-12*(1+abs(expected_q))
        }
        if _rc test_fail "cqreg q(`q') denmethod(`density'): converged, N, e(b), e(V), objective and q_v as qreg's" "r(`=_rc')"
        else test_pass "cqreg q(`q') denmethod(`density'): converged, N, e(b), e(V), objective and q_v as qreg's"
    }
}
* robust and cluster variances against qreg's vce(robust) and vce(excluster)
foreach vce in robust "cluster cluster" {
    local qvce = cond("`vce'" == "robust", "robust", "excluster cluster")
    capture noisily {
        quietly qreg y x1 x2, vce(`qvce')
        matrix expected_V = e(V)
        quietly cqreg y x1 x2, vce(`vce')
        assert e(convcode) == 0
        assert e(N) == 603
        matrix V = e(V)
        assert mreldif(V, expected_V) < 1e-7
        forvalues j=1/3 {
            assert V[`j',`j'] > 0 & V[`j',`j'] < .
        }
    }
    if _rc test_fail "cqreg vce(`vce'): converged, variances as qreg's vce(`qvce')" "r(`=_rc')"
    else test_pass "cqreg vce(`vce'): converged, variances as qreg's vce(`qvce')"
}
* Repeated responses and residuals exercise tie-aware order statistics.
replace y = mod(_n,3)-1
replace x1 = ceil(_n/3)/100
* Both residual quantiles coincide: zero sparsity must reject the VCE.
capture cqreg y x1, denmethod(residual)
if _rc == 498 test_pass "cqreg denmethod(residual) refuses zero sparsity with r(498)"
else test_fail "cqreg denmethod(residual) refuses zero sparsity with r(498)" "rc=`=_rc'"
* Kernel density remains defined for this tied-response case.
capture noisily {
    quietly cqreg y x1, denmethod(kernel)
    assert abs(_b[_cons]) < 1e-8
    assert e(convcode) == 0
}
if _rc test_fail "cqreg denmethod(kernel) with tied responses: _cons 0, converged" "r(`=_rc')"
else test_pass "cqreg denmethod(kernel) with tied responses: _cons 0, converged"
capture cqreg y x1 x2, maxiter(1)
if _rc == 430 test_pass "cqreg maxiter(1) returns r(430)"
else test_fail "cqreg maxiter(1) returns r(430)" "rc=`=_rc'"
print_summary "cqreg performance paths"
global CTOOLS_TEST_COMPLETE "checks"
