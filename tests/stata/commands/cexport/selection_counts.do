/* cexport spss, sas, sasxport5, sasxport8 and dbase with an if condition that
   uses r(): the right observations are written and counted. */
do "tests/stata/lib/validate_setup.do"
set seed 611
clear
set obs 20
gen double x = _n
gen byte x_w = 99
label variable x_w "original output"
char x_w[audit] "keep me"
format x_w %8.0g
sort x
tempfile base out
save `base'
foreach kind in spss sas sasxport5 sasxport8 dbase {
    foreach op in < > <= == {
        use `base', clear
        summarize x, meanonly
        gen byte expected = x `op' r(mean)
        quietly count if expected
        local want = r(N)
        summarize x, meanonly
        summarize x, meanonly
        capture noisily cexport `kind' x if x `op' r(mean) using "`out'", replace
        local rc = _rc
        if !`rc' & r(N) == `want' test_pass "ASTRA-10 `kind' selection `op'"
        else test_fail "ASTRA-10 `kind' selection `op'" "wrong exported count or status `rc'"
    }
}
print_summary "cexport selection counts"
global CTOOLS_TEST_COMPLETE "checks"
