do "tests/stata/lib/validate_setup.do"

clear
quietly set obs 20480
gen long id = _n
gen byte g = mod(id, 32)
gen str2 gs = string(g, "%02.0f")
gen double x = mod(id, 251)
gen float y = cond(mod(id,7), x/3, .z)
gen double w = 1 + mod(id,3)
foreach key in g gs {
    foreach opt in "" "trim" {
        capture noisily {
            sort id
            cwinsor x y if mod(id,11) [aw=w], by(`key') cuts(10 90) suffix(_ref) `opt'
            sort `key' id
            cwinsor x y if mod(id,11) [aw=w], by(`key') cuts(10 90) suffix(_got) `opt'
            assert x_got == x_ref & y_got == y_ref
            assert y_got == . if y == .z
            drop *_ref *_got
        }
        if _rc test_fail "ordered weighted winsor `key' `opt'" "r(`=_rc')"
        else test_pass "ordered weighted winsor `key' `opt'"
    }
}
print_summary "cwinsor ordered groups"
global CTOOLS_TEST_COMPLETE "checks"
