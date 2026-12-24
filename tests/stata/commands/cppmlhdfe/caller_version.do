* A do-file that sets version 14.1: vce(bootstrap) posts the results it posts
* without one. (Below version 16 of the caller Stata refuses matrix functions
* of e() in expressions, whatever version the ado-file sets.)
do tests/stata/lib/validate_setup.do
sysuse auto, clear
version 16
cppmlhdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(20) seed(3) nodots)
matrix B = e(b)
matrix V = e(V)
matrix R = e(reps)
local k = e(k_eexp)

version 14.1
foreach vce in "" "vce(robust)" "vce(cluster foreign rep78)" {
    capture noisily cppmlhdfe price mpg weight, absorb(foreign) `vce'
    if _rc == 0 test_pass "version 14.1: `vce'"
    else test_fail "version 14.1: `vce'" "r(`=_rc')"
}
capture noisily {
    cppmlhdfe price mpg weight, absorb(foreign) vce(bootstrap, reps(20) seed(3) nodots)
    matrix B1 = e(b)
    matrix V1 = e(V)
    matrix R1 = e(reps)
    assert mreldif(B, B1) == 0 & mreldif(V, V1) == 0 & mreldif(R, R1) == 0
    assert `k' == 3 & e(k_eexp) == `k' & "`e(prefix)'" == "bootstrap"
    estat bootstrap, all
}
if _rc test_fail "version 14.1: vce(bootstrap)" "r(`=_rc')"
else test_pass "version 14.1: vce(bootstrap)"

print_summary "caller_version"
    global CTOOLS_TEST_COMPLETE "checks"
