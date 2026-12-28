* A weight column and an equivalent expression must use the same rows and
* arithmetic. Repeated outcomes with different weights require tie handling.
do tests/stata/lib/validate_setup.do
clear
set seed 172962
quietly set obs 36000
gen double x = rnormal()
gen double y = round(.4*x + rnormal(), .01)
gen int w = 1 + mod(_n, 5)
replace w = 0 if mod(_n, 32) == 0
replace w = . if mod(_n, 45) == 0
foreach wt in fw pw iw {
    capture noisily {
        quietly cqreg y x [`wt'=w+0], threads(1)
        matrix b = e(b)
        matrix V = e(V)
        gen byte used = e(sample)
        foreach s in N q_v sum_adev sum_rdev {
            scalar ref_`s' = e(`s')
        }
        quietly cqreg y x [`wt'=w], threads(1)
        assert used == e(sample)
        assert mreldif(e(b), b) == 0 & mreldif(e(V), V) == 0
        foreach s in N q_v sum_adev sum_rdev {
            assert e(`s') == ref_`s'
        }
    }
    if _rc test_fail "cqreg `wt' column and expression" "r(`=_rc')"
    else test_pass "cqreg `wt' column and expression"
    capture drop used
}
print_summary "cqreg weight sources"
global CTOOLS_TEST_COMPLETE "checks"
