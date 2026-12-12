/* csort on data already in order (its shortcut) still honours nosortedby and
   returns its results. */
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
csort x, nosortedby
if "`: sortedby'" == "" & r(N) == 20 & "`r(cmd)'" == "csort" test_pass "ASTRA-02 shortcut results and nosortedby"
else test_fail "ASTRA-02 shortcut results and nosortedby" "marker or results incorrect"
print_summary "csort nosortedby shortcut"
global CTOOLS_TEST_COMPLETE "checks"
