/* Output names that alias an input (creghdfe residuals(), crangestat) or
   each other (crangestat) are refused without changing the data. */
do tests/stata/lib/validate_setup.do
capture noisily {
    sysuse auto, clear
    quietly datasignature
    local before "`r(datasignature)'"
    capture creghdfe price mpg, residuals(mpg)
    assert _rc == 110
    capture crangestat (mean) mpg=mpg, interval(weight -100 100)
    assert _rc == 110
    capture crangestat (mean) out=mpg (sum) out=price, interval(weight -100 100)
    assert _rc == 110
    quietly datasignature
    assert "`before'" == "`r(datasignature)'"
    capture confirm variable out
    assert _rc == 111
}
if _rc test_fail "A02 output aliases and duplicates preserve data" "r(`=_rc')"
else test_pass "A02 output aliases and duplicates preserve data"
print_summary "output_aliases"
global CTOOLS_TEST_COMPLETE "checks"
