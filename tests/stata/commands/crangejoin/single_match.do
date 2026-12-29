* At most one match per master row. Some group keys can be looked up
* directly, others are fractional, absent or extended missing.
do tests/stata/lib/validate_setup.do
do tests/stata/lib/rollback_helpers.do
tempfile offers master
clear
input double g byte key int price
1     5  11
2     5  12
3.25  5  13
31    5  14
.a    5  15
end
quietly save `offers'
clear
set obs 25000
generate long id = _n
generate str40 note = "row " + string(id)
generate float g = mod(id, 7) + 1
replace g = 3.25 if g == 3
replace g = 31 if g == 4
replace g = .a if g == 5
replace g = .b if g == 6
generate byte key = cond(mod(id, 11), 5, 6)
sort id
quietly save `master'
local join crangejoin key 0 0 using `offers', by(g) keepusing(price) threads(4)
capture noisily {
    `join'
    assert _N == 25000
    assert id == _n & note == "row " + string(id)
    assert price == cond(key == 5 & mod(id, 7) < 5, 11 + mod(id, 7), .)
    assert "`: type g'" == "double"
}
if _rc test_fail "zero or one match, sparse group keys" "r(`=_rc')"
else test_pass "zero or one match, sparse group keys"

foreach fault in store widen {
    quietly use `master', clear
    local rc = cond("`fault'" == "store", 920, 1)
    _ctools_rb_case, cmd(`join') global(CTOOLS_crangejoin_fault) fault(`fault') ///
        rc(`rc') testname("zero or one match, `fault'")
}
print_summary "crangejoin single match"
global CTOOLS_TEST_COMPLETE "checks"
