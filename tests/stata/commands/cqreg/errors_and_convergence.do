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
print_summary "errors_and_convergence"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
