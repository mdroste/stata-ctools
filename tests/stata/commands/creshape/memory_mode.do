do tests/stata/lib/validate_setup.do
clear
set obs 40
gen id = _n
gen x1 = id
gen x2 = id + 100
label variable x1 "Response 1"
tempfile orig expected
quietly save "`orig'"
capture noisily {
    quietly reshape long x, i(id) j(j) favor(memory)
    quietly save "`expected'"
    quietly use "`orig'", clear
    quietly creshape long x, i(id) j(j) favor(memory) compat(reshape)
    assert "`r(cmd)'" == "reshape"
    assert "`: char _dta[ReS_favor]'" == "memory"
    cf _all using "`expected'", all
    quietly creshape wide, compat(reshape)
    assert "`r(cmd)'" == "reshape"
    assert "`: char _dta[ReS_favor]'" == "memory"
    cf _all using "`orig'", all
    quietly creshape long
    assert "`r(cmd)'" == "creshape"
    cf _all using "`expected'", all
    quietly creshape wide, compat(reshape)
    quietly creshape long x, i(id) j(j) favor(speed)
    assert "`: char _dta[ReS_favor]'" == "speed"
}
if _rc test_fail "memory preference across reversals" "r(`=_rc')"
else test_pass "memory preference across reversals"
print_summary "memory mode"
global CTOOLS_TEST_COMPLETE "checks"
