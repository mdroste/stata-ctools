/* Targeted regression tests for audit findings A01--A17. Run from the root. */
do tests/stata/lib/validate_setup.do
set seed 530467
program p1_helpers
    capture noisily do tests/stata/lib/cases/validation_helpers.do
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
assert $TESTS_FAILED == 1
matrix a = (1,2)
matrix b = (1,2,3)
assert_matrix_equal a b 7 "dimension mismatch"
assert $TESTS_FAILED == 2
matrix_min_sigfigs a b
assert r(min_sigfigs) == 0
capture print_summary "expected helper failures"
assert _rc == 9
global TESTS_PASSED = 0
global TESTS_FAILED = 0
global TESTS_TOTAL = 0
global FAILURE_COUNT = 0


capture noisily p1_helpers
if _rc test_fail "P1 helpers" "r(`=_rc')"
else test_pass "P1 helpers"
print_summary "helper_selftests"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
