* A nested second dimension cancels its own intersection. A nonnested
* partition can change the VCE but cannot make slopes depend on the origin.
do tests/stata/lib/validate_setup.do
clear
set seed 82716
set obs 20000
gen double x = rnormal()
gen double z = rnormal()
gen double y = rpoisson(exp(.3*x+.2*z))
gen byte g = mod(_n,25)
gen int gf = 4*g+mod(_n,4)
gen byte h = mod(_n,17)
foreach cl in "g gf" "gf g" "g h" {
    local base = cond("`cl'"=="g h","g h","g")
    capture noisily {
        quietly cppmlhdfe y x z, vce(cluster `base')
        scalar bx = _b[x]
        scalar sx = _se[x]
        scalar sz = _se[z]
        foreach team in 1 4 {
            foreach shift in 1e7 1e8 {
                gen double big = x + `shift'
                quietly cppmlhdfe y big z, vce(cluster `cl') threads(`team')
                assert abs(_b[big]/bx-1)<1e-7
                assert abs(_se[big]/sx-1)<1e-7 & abs(_se[z]/sz-1)<1e-7
                drop big
            }
        }
    }
    if _rc test_fail "PPML cluster `cl' slope and SE translation" "r(`=_rc')"
    else test_pass "PPML cluster `cl' slope and SE translation"
    capture drop big
}
print_summary "cppmlhdfe_cluster_translation"
global CTOOLS_TEST_COMPLETE "checks"
