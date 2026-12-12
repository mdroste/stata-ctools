* Every prediction honors if and in, and a failed prediction creates no
* variable.
version 14.1
do "tests/stata/lib/validate_setup.do"

clear
set obs 100
gen double x = _n/100
gen double y = mod(_n,4)
cppmlhdfe y x, d(dsum)
foreach opt in mu eta xbd response scores pearson deviance anscombe working xb d stdp {
    capture noisily {
        predict double all_`opt', `opt'
        predict double sub_`opt' if _n < 3 in 1/5, `opt'
        assert all_`opt' == sub_`opt' in 1/2
        assert missing(sub_`opt') in 3/100
    }
    if _rc test_fail "cppmlhdfe predict `opt' honors if and in" "r(`=_rc')"
    else test_pass "cppmlhdfe predict `opt' honors if and in"
}
drop dsum
capture noisily {
    capture noisily predict double unfinished if _n < 3, mu
    assert _rc != 0
    capture confirm variable unfinished
    assert _rc != 0
}
if _rc test_fail "cppmlhdfe predict after the d() variable is dropped fails and creates nothing" "r(`=_rc')"
else test_pass "cppmlhdfe predict after the d() variable is dropped fails and creates nothing"

print_summary "cppmlhdfe predict if/in"
global CTOOLS_TEST_COMPLETE "checks"
