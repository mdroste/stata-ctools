do "tests/stata/lib/validate_setup.do"
* Keep the held observations until a retry in the original empty dataset.
tempfile master
set obs 2
gen t = 2 * _n
gen float x = 1
tsset t
quietly save `master'
foreach dirty in 0 1 {
    quietly use `master', clear
    if `dirty' quietly replace x = 2 in 2
    local original : sortedby
    global CTOOLS_ctsfill_route stage
    foreach fault in grow drop setobs write restore {
        global CTOOLS_ctsfill_fault `fault'
        capture ctsfill, generate(added)
        local rc = _rc
        global CTOOLS_ctsfill_fault
        if "`fault'" == "restore" {
            assert `rc' != 0 & _N == 0
            if c(stata_version) >= 16 {
                tempname other
                frame copy `c(frame)' `other'
                frame `other' {
                    capture ctsfill, restore
                    assert _rc == 198 & _N == 0
                    set obs 2
                    quietly replace x = 222
                    capture ctsfill, restore
                    assert _rc == 198 & _N == 2 & x == 222
                }
                frame drop `other'
                test_pass "deferred restore refuses another frame, dirty `dirty'"
            }
            preserve
            quietly use `master', clear
            quietly drop in 1/l
            capture ctsfill, restore
            assert _rc == 198 & _N == 0
            restore
            recast double x
            capture ctsfill, restore
            assert _rc == 198 & _N == 0 & "`: type x'" == "double"
            recast float x
            set obs 1
            quietly replace x = 222
            capture ctsfill, restore
            assert _rc == 198 & _N == 1 & x == 222
            quietly drop in 1/l
            ctsfill, restore
            assert "$CTOOLS_ctsfill_held_N" == ""
            test_pass "deferred restore rejects replacement, storage change and new rows, dirty `dirty'"
        }
        capture noisily {
            assert `rc' != 0 & c(changed) == `dirty' & _N == 2 & c(k) == 2
            assert t == 2 * _n & x == 1 + (`dirty' & _n == 2)
            assert "`: sortedby'" == "`original'"
        }
        if _rc test_fail "recover `fault', dirty `dirty'" "r(`rc') or state changed"
        else test_pass "recover `fault', dirty `dirty'"
    }
    global CTOOLS_ctsfill_route
}

* An empty sort between attempts must not stamp unsorted rows as sorted.
quietly use `master', clear
quietly replace t = 6 - t
assert "`: sortedby'" == ""
global CTOOLS_ctsfill_route stage
global CTOOLS_ctsfill_fault restore
capture ctsfill
local rc = _rc
global CTOOLS_ctsfill_fault
global CTOOLS_ctsfill_route
assert `rc' != 0 & _N == 0
sort t
ctsfill, restore
assert t == 6 - 2 * _n & "`: sortedby'" == ""
test_pass "restore clears a sort marker added after the original observations were held"

print_summary "ctsfill recovery identity"
global CTOOLS_TEST_COMPLETE "checks"
