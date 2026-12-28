do "tests/stata/lib/validate_setup.do"

* The control and the absorbed effect are balanced at every level of x.
* The raw discrete matrix gives the expected bins before and after resizing.
foreach levels in 128 129 {
    capture noisily {
        clear
        quietly set obs `=8*`levels''
        gen double x = 2 * mod(_n-1, `levels') - (`levels' - 1)
        gen byte d = 2 * mod(floor((_n-1)/`levels'), 2) - 1
        gen byte g = ceil(_n/(4*`levels'))
        gen double y = 2*x
        quietly cbinscatter y x, discrete by(g) nograph
        matrix expected = e(bindata)
        assert rowsof(expected) == 2 * `levels'
        foreach method in "controls(d)" "absorb(d)" {
            quietly cbinscatter y x, discrete by(g) `method' nograph verbose threads(2)
            assert e(N) == _N & e(num_groups) == 2 & e(discrete) == 1
            assert rowsof(e(bindata)) == rowsof(expected)
            assert mreldif(e(bindata), expected) == 0
            confirm matrix e(y1_coefs)
            capture confirm matrix __cbinscatter_bins
            assert _rc != 0
        }
    }
    if _rc test_fail "residualized discrete bins with `levels' levels by group" "r(`=_rc')"
    else test_pass "residualized discrete bins with `levels' levels by group"
}
print_summary "cbinscatter discrete matrix capacity"
global CTOOLS_TEST_COMPLETE "checks"
