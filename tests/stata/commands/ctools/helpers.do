/* Package helpers used by many commands: _ctools_undo keeps the caller's r(),
   and a failed _ctools_group leaves no output variable. */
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

* A failed group numbering (here too many labels) leaves no output variable.
clear
quietly set obs 70000
gen long key = _n
capture _ctools_group key, generate(grp) label
local rc = _rc
capture confirm variable grp
local kept = !_rc
if `rc' == 134 & !`kept' test_pass "failed _ctools_group drops its output"
else test_fail "failed _ctools_group" "rc=`rc' output kept=`kept'"
print_summary "ctools helpers"
global CTOOLS_TEST_COMPLETE "checks"
