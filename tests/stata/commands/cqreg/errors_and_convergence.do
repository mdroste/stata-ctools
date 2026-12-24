/* Targeted regression tests for audit findings A01--A17. Run from the root. */
do tests/stata/lib/validate_setup.do
set seed 530467
program p1_quantile
    clear
    set seed 54321
    set obs 400
    gen group = ceil(_n/20)
    gen double x = rnormal()
    gen double y = 2*x + rnormal()
    capture cqreg y x, absorb(group)
    assert _rc == 198
    capture cqreg y x, maxiter(1)
    assert _rc == 430
    cqreg y x
    assert e(convcode) == 0
    assert e(iterations) >= 0 & e(iterations) <= 200
    qreg y x
    scalar expected = _b[x]
    cqreg y x
    assert reldif(_b[x],expected) < 1e-7
end

capture noisily p1_quantile
if _rc test_fail "P1 quantile" "r(`=_rc')"
else test_pass "P1 quantile"

* Tail quantiles of heavy-tailed responses, at the default maxiter(): each fit
* converges to qreg's sum of deviations and standard errors, both when the main
* fit and when an auxiliary fit of the VCE is the hard one.
capture program drop tail_quantiles
program tail_quantiles
    args errors
    forvalues seed = 11/14 {
        clear
        set seed `seed'
        quietly set obs 20000
        gen double x = runiform()
        gen double u = cond("`errors'" == "t2", rt(2), runiform()^(-1/1.5))
        gen double y = 2 + x + (1 + x)*u
        foreach q in .01 .99 .995 {
            quietly qreg y x, quantile(`q')
            scalar adev = e(sum_adev)
            scalar se = _se[x]
            quietly cqreg y x, quantile(`q')
            assert e(convcode) == 0 & e(iterations) <= 200
            assert reldif(e(sum_adev), adev) < 1e-10
            assert reldif(_se[x], se) < 1e-6
        }
    }
end
foreach errors in t2 pareto {
    capture noisily tail_quantiles `errors'
    if _rc test_fail "tail quantiles, `errors' errors" "r(`=_rc')"
    else test_pass "tail quantiles, `errors' errors"
}
print_summary "errors_and_convergence"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
