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
* group(): base levels after rows with a missing group id, as reghdfe
capture noisily {
    sysuse auto, clear
    generate gid = _n
    replace gid = . if rep78 == 1
    quietly reghdfe price i.rep78 weight, absorb(foreign) group(gid)
    matrix rb = e(b)
    local rn : colfullnames rb
    quietly creghdfe price i.rep78 weight, absorb(foreign) group(gid)
    local cn : colfullnames e(b)
    assert "`rn'" == "`cn'"
    assert mreldif(e(b), rb) < 1e-7
}
if _rc test_fail "group(): base levels after rows with a missing group id, as reghdfe" "r(`=_rc')"
else test_pass "group(): base levels after rows with a missing group id, as reghdfe"

print_summary "group_option"
if $TESTS_FAILED > 0 exit 9
    global CTOOLS_TEST_COMPLETE "checks"
