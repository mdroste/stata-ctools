* A collinear control (z2 = 2*z) changes neither the bins nor the fixed-effect
* offsets.
do "tests/stata/lib/validate_setup.do"

capture noisily {
    clear
    set obs 1000
    set seed 324
    gen double x = rnormal()
    gen double z = x + rnormal()
    gen double z2 = 2*z
    gen double y = 2*x + 3*z + rnormal()
    gen g = mod(_n,10)
    foreach adjustment in "" "absorb(g)" {
        cbinscatter y x, controls(z) method(binsreg) nograph `adjustment'
        matrix reference=e(bindata)
        cbinscatter y x, controls(z z2) method(binsreg) nograph `adjustment'
        mata: assert(max(abs(st_matrix("reference")-st_matrix("e(bindata)"))) < 1e-7)
    }
}
if _rc test_fail "cbinscatter controls and FE offsets" "r(`=_rc')"
else test_pass "cbinscatter controls and FE offsets"

print_summary "cbinscatter collinear controls"
global CTOOLS_TEST_COMPLETE "checks"
