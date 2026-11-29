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
summarize x, meanonly
_ctools_undo record ASTRA_test_
if r(mean) == 10.5 test_pass "ASTRA-17 undo preserves incoming r()"
else test_fail "ASTRA-17 undo preserves incoming r()" "mean lost"
_ctools_undo clear ASTRA_test_
csort x, nosortedby
if "`: sortedby'" == "" & r(N) == 20 & "`r(cmd)'" == "csort" test_pass "ASTRA-02 shortcut results and nosortedby"
else test_fail "ASTRA-02 shortcut results and nosortedby" "marker or results incorrect"
foreach phase in outputs bounds store post {
    global CTOOLS_cwinsor_fault `phase'
    capture noisily cwinsor x, suffix(_w) replace
    local rc = _rc
    capture assert x_w == 99
    local bad = _rc
    if `rc' != 0 & !`bad' & "`: type x_w'" == "byte" & "`: variable label x_w'" == "original output" & "`: char x_w[audit]'" == "keep me" test_pass "ASTRA-34 `phase' restores existing target"
    else test_fail "ASTRA-34 `phase' restores existing target" "data or metadata changed"
    drop x_w
    gen byte x_w = 99
    label variable x_w "original output"
    char x_w[audit] "keep me"
}
macro drop CTOOLS_cwinsor_fault
foreach mode in "" snapshot fast {
    foreach op in < > <= == {
        summarize x, meanonly
        gen byte expected = x `op' r(mean)
        summarize x, meanonly
        capture noisily cwinsor x if x `op' r(mean), gen(got) `mode'
        local rc = _rc
        quietly count if expected
        if r(N) == 0 {
            if `rc' == 2000 test_pass "ASTRA-17 empty selection `op' `mode'"
            else test_fail "ASTRA-17 empty selection `op' `mode'" "wrong status"
        }
        else {
            capture assert !missing(got) == expected
            if !`rc' & !_rc test_pass "ASTRA-17 winsor selection `op' `mode'"
            else test_fail "ASTRA-17 winsor selection `op' `mode'" "wrong sample"
        }
        capture drop got
        drop expected
    }
}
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
print_summary "astra_nov6_wrappers"
if $TESTS_FAILED exit 9
global CTOOLS_TEST_COMPLETE "asserts"
