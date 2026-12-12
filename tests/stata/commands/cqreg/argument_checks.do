/* cqreg refuses what it does not support (absorb(), tolerance and
   preprocessing values out of range) without changing the data, and screens
   collinear regressors before rejecting a sample as too small. */
do tests/stata/lib/validate_setup.do
do tests/stata/lib/coverage_helpers.do
quietly {
/* These parsed options explicitly reject unsupported interfaces. Such a test
   proves rejection, not output equivalence or feature implementation. */
coverage_fixture 1
foreach command in "cqreg y x, absorb(g)" {
    tempfile before
    save `before', replace
    capture `command'
    local rc=_rc
    capture cf _all using `before'
    if `rc'==198 & !_rc test_pass "unsupported interface rejected: `command'"
    else test_fail "unsupported interface rejected: `command'" "rc=`rc' (198), data unchanged=`=!_rc'"
}
}

clear
set obs 20
gen double x = _n
gen double y = x^2
gen double key = 21-_n
gen str8 payload = string(x)
foreach tol in 0 -1 2 . {
    capture cqreg y x, tolerance(`tol')
    if _rc == 198 test_pass "ASTRA-21 rejects tolerance `tol'"
    else test_fail "ASTRA-21 rejects tolerance `tol'" "rc=`=_rc'"
}
capture cqreg y x, nopreprocess(-2)
if _rc == 198 test_pass "ASTRA-21 rejects negative preprocessing"
else test_fail "ASTRA-21 rejects negative preprocessing" "rc=`=_rc'"

* The fit has raw K >= N, but only two independent columns including constant.
clear
set obs 10
gen double x = _n
gen double y = 2*x + mod(_n,3)
forvalues j=1/10 {
    gen double x`j' = x
}
capture noisily {
    qreg y x1-x10
    matrix ref=e(b)
    local ref_names : colfullnames e(b)
    cqreg y x1-x10
    assert mreldif(e(b),ref)<1e-10
    assert "`: colfullnames e(b)'"=="`ref_names'"
    assert e(N)==10
}
if _rc test_fail "ASTRA-20 rank screen precedes sample-size rejection" "r(`=_rc')"
else test_pass "ASTRA-20 rank screen precedes sample-size rejection"
print_summary "cqreg argument checks"
global CTOOLS_TEST_COMPLETE "checks"
