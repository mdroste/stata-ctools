* cbinscatter's bins do not change with redundant or rescaled controls,
* factor controls written as dummies, or a weight expression.
do tests/stata/lib/validate_setup.do
capture noisily {
    clear
    set obs 1000
    set seed 296519
    gen double x = rnormal()
    gen double z = x+rnormal()
    gen double z2 = 2*z
    gen double tiny_z = 1e-9*z
    gen double y = .3*x+4*z+rnormal()
    gen g = mod(_n,10)
    foreach absorb in "" "absorb(g)" {
        cbinscatter y x, controls(z) method(binsreg) nograph `absorb'
        matrix one = e(bindata)
        cbinscatter y x, controls(tiny_z) method(binsreg) nograph `absorb'
        matrix scaled = e(bindata)
        mata: assert(max(abs(st_matrix("one")-st_matrix("scaled"))) < 1e-7)
        cbinscatter y x, controls(z z2) method(binsreg) nograph `absorb'
        matrix dup = e(bindata)
        mata: assert(max(abs(st_matrix("one")-st_matrix("dup"))) < 1e-7)
    }
    gen double w = 1+abs(z)
    cbinscatter y x [aw=w], nograph
    matrix one = e(bindata)
    cbinscatter y x [aw=1+abs(z)], nograph
    matrix dup = e(bindata)
    mata: assert(max(abs(st_matrix("one")-st_matrix("dup"))) < 1e-10)
    gen byte category = mod(_n,4)
    quietly tab category, gen(dummy)
    cbinscatter y x, controls(dummy2 dummy3 dummy4) nograph
    matrix one = e(bindata)
    cbinscatter y x, controls(i.category) nograph
    matrix dup = e(bindata)
    mata: assert(max(abs(st_matrix("one")-st_matrix("dup"))) < 1e-7)
}
if _rc test_fail "A03/A16 redundant and factor controls, weight expressions" "r(`=_rc')"
else test_pass "A03/A16 redundant and factor controls, weight expressions"
print_summary "controls_and_weights"
    global CTOOLS_TEST_COMPLETE "checks"
