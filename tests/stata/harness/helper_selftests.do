/* Targeted regression tests for audit findings A01--A17. Run from the root. */
do tests/stata/lib/validate_setup.do
set seed 530467
program p1_helpers
    capture noisily do tests/stata/lib/validation_helpers.do
    local rc = _rc
    * Even a failed mutation assertion must not leak stubs into later cases.
    foreach cmd in csort cimport qreg cqreg ppmlhdfe cppmlhdfe crangestat rangestat helper_ppml_result helper_expect {
        capture program drop `cmd'
    }
    macro drop HELPER_MUTATION
    exit `rc'
end

/* The helper self-tests intentionally record failures, then reset the counters. */
clear
set obs 1
gen a = .
gen b = 42
assert_var_equal a b 7 "missing mismatch"
local f1 = $TESTS_FAILED
matrix a = (1,2)
matrix b = (1,2,3)
assert_matrix_equal a b 7 "dimension mismatch"
local f2 = $TESTS_FAILED
matrix_min_sigfigs a b
local sf = r(min_sigfigs)
capture print_summary "expected helper failures"
local rc = _rc
reset_counters
local own_ok = `f1' == 1 & `f2' == 2 & `sf' == 0 & `rc' == 9
local own_why "failures `f1' `f2' (1 2), sigfigs `sf' (0), print_summary r(`rc') (9)"

* (the P1 self-tests count from zero: the verdict above is recorded after)
capture noisily p1_helpers
local p1_rc = _rc
reset_counters
if `own_ok' test_pass "helpers report a missing value, a dimension mismatch and the summary"
else test_fail "helpers report a missing value, a dimension mismatch and the summary" "`own_why'"
if `p1_rc' test_fail "P1 helpers" "r(`p1_rc')"
else test_pass "P1 helpers"
print_summary "helper_selftests"

* Reached only after the complete component script.
global CTOOLS_TEST_COMPLETE "checks"
