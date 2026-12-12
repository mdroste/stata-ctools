/* A cbinscatter call that fails on a bad graph option leaves no genxq()
   variable and no working matrices behind, and the next call works. */
do "tests/stata/lib/validate_setup.do"
set obs 40
gen double x=_n
gen double y=x*x
gen byte qty=42
capture cbinscatter y x, genxq(q) badgraphoption
local rc=_rc
capture noisily {
    assert `rc'!=0
    confirm variable qty, exact
    capture confirm variable q, exact
    assert _rc==111
    local matrices : all matrices "__cbinscatter_*"
    assert "`matrices'"==""
}
if _rc test_fail "failed call leaves no outputs or matrices" "r(`=_rc')"
else test_pass "failed call leaves no outputs or matrices"
capture noisily quietly cbinscatter y x, genxq(q) nograph
if _rc test_fail "genxq() works after a failed call" "r(`=_rc')"
else test_pass "genxq() works after a failed call"
print_summary "cbinscatter failure cleanup"
global CTOOLS_TEST_COMPLETE "checks"
