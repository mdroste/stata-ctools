/* Boundary regressions: invalid wire arguments must not mutate observations. */
do tests/stata/lib/validate_setup.do
clear
set obs 3
gen double result = 17
_ctools_load
program p1_contracts_plugin, plugin using("`__ctools_plugin'")
foreach args in "1 0 count=18446744073709551616" "1 0 percent=nan" "2147483648 0 count=1" "1 -1 count=1" "1 0 count=1 count=2" "1 0 seedhi=1 count=1" {
    capture plugin call p1_contracts_plugin result, "csample `args'"
    local rc = _rc
    if `rc' == 198 test_pass "rejected malformed sampling arguments"
    else test_fail "malformed sampling arguments" "expected 198, got `rc'"
    assert result == 17
}
foreach cmd in "csplit write" "crangejoin prepare 1" "crangejoin write" "cmerge execute" "cio column 1" ///
    "cjoinby plan 1 0 0" "cjoinby write 1 0" "creshape schema" "creshape store" "cfuzzyjoin match_using" "cfuzzyjoin link_store" ///
    "cgeonear using" "cgeonear compute wide sphere nearcount=1" "cgeonear compute long sphere nearcount=1" "cgeonear store" ///
    "cineq fetch" "cineq store" {
    capture plugin call p1_contracts_plugin result, "`cmd'"
    local rc = _rc
    if `rc' == 198 test_pass "rejected stale command phase"
    else test_fail "stale command phase" "expected 198, got `rc'"
    assert result == 17
}
* Failure recovery and repeated cleanup remain safe in the real dispatcher.
foreach cmd in "cimport clear" "cio clear" "cmerge clear" "csplit clear" "crangejoin clear" ///
    "cjoinby clear" "cjoinby rollback" "creshape clear" "cfuzzyjoin clear" "cgeonear clear" "cineq clear" {
    plugin call p1_contracts_plugin, "`cmd'"
    plugin call p1_contracts_plugin, "`cmd'"
    test_pass "repeated cleanup"
}
set seed 340127
csample 100
assert _N == 3 & result == 17
test_pass "successful command after malformed calls"
program drop p1_contracts_plugin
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
print_summary "contracts"
    global CTOOLS_TEST_COMPLETE "checks"
