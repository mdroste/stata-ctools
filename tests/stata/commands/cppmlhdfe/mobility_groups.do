* Requested mobility groups use the final sample and reference numbering.
do tests/stata/lib/validate_setup.do
clear
set seed 719
set obs 600
gen long a = mod(_n,6)
gen long b = mod(_n,8)
gen long c = mod(_n,5)
gen double x = rnormal()
gen double y = rpoisson(exp(.2*x))
replace y = 0 if a==0
foreach fe in "a b" "b a" "a b c" "a" {
    foreach vce in "" "vce(cluster a)" {
        foreach dof in "" "dof(none)" "dof(firstpair)" {
            quietly ppmlhdfe y x if _n<590, absorb(`fe') groupvar(ref) `vce' `dof' nolog
            gen byte refsamp = e(sample)
            capture confirm variable ref, exact
            local exists = !_rc
            quietly cppmlhdfe y x if _n<590, absorb(`fe') groupvar(actual) `vce' `dof' nolog
            assert e(sample) == refsamp
            capture confirm variable actual, exact
            assert (!_rc) == `exists'
            if `exists' {
                assert actual == ref
                assert "`: type actual'" == "`: type ref'"
                assert "`: format actual'" == "`: format ref'"
                assert `"`: variable label actual'"' == `"`: variable label ref'"'
                drop actual ref
            }
            drop refsamp
        }
    }
}
test_pass "PPML mobility groups: separation, qualifiers, FE order, nesting and dof"
gen long occupied = 123
capture cppmlhdfe y x, absorb(a b) groupvar(occupied) nolog
assert _rc == 110
assert occupied == 123
capture cppmlhdfe y x, absorb(a b) groupvar(failed) iterate(1) nolog
assert _rc != 0
capture confirm variable failed
assert _rc == 111
test_pass "PPML mobility output collisions and failed-fit cleanup"
print_summary "cppmlhdfe mobility groups"
global CTOOLS_TEST_COMPLETE "checks"
