/* Regression contracts for the silently wrong (S1) functionality gaps fixed on
   4 Nov 2026. Each
   check compares with the command ctools replaces where it can. No fixtures:
   auto.dta and generated data only. */
do tests/stata/lib/validate_setup.do
set seed 20261104
* -------------------------------------------------------------------------
* HDFE-10: group() is reghdfe's group fixed effects, not groupvar()
* -------------------------------------------------------------------------
capture noisily {
    sysuse auto, clear
    * group() is reghdfe's (HDFE-05): its variables must be constant
    * within the groups, its variable must exist, individual() needs it,
    * and aggregation() alone is ignored, as in reghdfe
    foreach c in "498|group(rep78)" "111|group(newgroupvar)" "198|individual(rep78)" "0|aggregation(sum)" {
        gettoken r opt : c, parse("|")
        local opt : subinstr local opt "|" ""
        capture creghdfe price weight, absorb(rep78) `opt'
        assert _rc == `r'
    }
    capture confirm variable newgroupvar
    assert _rc == 111
    quietly creghdfe price weight, absorb(rep78 foreign) groupvar(mobility)
    confirm numeric variable mobility
}
if _rc test_fail "HDFE-10 creghdfe group() is not groupvar()" "r(`=_rc')"
else test_pass "HDFE-10 creghdfe group() is not groupvar()"
print_summary "group_option"
if $TESTS_FAILED > 0 exit 9
    global CTOOLS_TEST_COMPLETE "checks"
