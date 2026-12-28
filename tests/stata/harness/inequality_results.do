do tests/stata/lib/validate_setup.do
do tests/stata/lib/coverage_helpers.do
clear
set obs 4
generate double income=_n
program define _inequality_fixture, rclass
    args mode
    if "`mode'"=="error" error 199
    if "`mode'"=="metadata" label variable income "different"
    return scalar gini=.25
    if "`mode'"!="omit" return scalar ge2=.1
end
foreach mode in error omit missing metadata success {
    local reference full
    local candidate `mode'
    if inlist("`mode'","error","omit") local reference `mode'
    if "`mode'"=="missing" local candidate omit
    local before=$TESTS_FAILED
    coverage_inequality, reference(_inequality_fixture `reference') candidate(_inequality_fixture `candidate') name(`mode')
    local ok_`mode' = ($TESTS_FAILED-`before')==("`mode'"!="success")
}
reset_counters
foreach mode in error omit missing metadata success {
    if `ok_`mode'' test_pass "inequality comparator: `mode'"
    else test_fail "inequality comparator: `mode'" "incorrect verdict"
}
print_summary "inequality results"
global CTOOLS_TEST_COMPLETE "checks"
