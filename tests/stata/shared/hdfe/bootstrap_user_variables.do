* The pairs and wild bootstraps of creghdfe, civreghdfe and cppmlhdfe leave
* user variables named like their internal ones (with labels and
* characteristics) as they were.
do "tests/stata/lib/validate_setup.do"
set seed 613
clear
set obs 100
gen g = ceil(_n/10)
gen double x = rnormal()
gen double z = rnormal()
gen double d = z + rnormal()
gen double y = x + d + rnormal()
gen double yp = rpoisson(exp(.2*x+.1*d))
gen double __ctools_bsu1 = _n
gen str9 __ctools_bsu_user = "original"
gen double __ctools_wbv1 = -_n
gen str9 __ctools_wbv_user = "original"
label variable __ctools_bsu1 "retain label"
char __ctools_wbv1[audit] "retain char"
foreach cmd in creghdfe civreghdfe cppmlhdfe {
    local model "y x"
    if "`cmd'" == "civreghdfe" local model "y x (d=z)"
    if "`cmd'" == "cppmlhdfe" local model "yp x"
    foreach mode in pairs wild enum {
        local options "vce(bootstrap, reps(9) seed(71) nodots)"
        if "`mode'" == "wild" local options "vce(cluster g) wildbootstrap(reps(9) seed(71) noenum nodots)"
        if "`mode'" == "enum" local options "vce(cluster g) wildbootstrap(reps(1024) seed(71) nodots)"
        capture noisily `cmd' `model', absorb(g) `options'
        local rc = _rc
        capture assert __ctools_bsu1 == _n & __ctools_wbv1 == -_n & __ctools_bsu_user == "original" & __ctools_wbv_user == "original"
        if !`rc' & !_rc & "`: variable label __ctools_bsu1'" == "retain label" & "`: char __ctools_wbv1[audit]'" == "retain char" test_pass "ASTRA-16 `cmd' `mode' retains user variables"
        else test_fail "ASTRA-16 `cmd' `mode'" "rc=`rc' or user data changed"
    }
}
print_summary "hdfe_bootstrap_user_variables"
global CTOOLS_TEST_COMPLETE "checks"
