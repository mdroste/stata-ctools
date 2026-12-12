* cmerge called from a frame other than default: it merges into that frame,
* leaves the others alone, and fails as merge does
do tests/stata/lib/validate_setup.do
set seed 530467
program p1_merge
    clear
    set obs 2
    gen id = _n
    gen val = 100 + _n
    tempfile usingdata
    save `usingdata'
    replace val = 999
    tempname master sentinel
    frame copy default `master'
    frame create `sentinel'
    frame change `master'
    drop val
    cmerge 1:1 id using `usingdata'
    assert "`c(frame)'" == "`master'"
    assert val == 100 + id
    frame default: assert val == 999
    drop _merge
    preserve
    capture merge 1:1 id using `usingdata', keepusing(not_a_variable)
    local want = _rc
    restore
    capture cmerge 1:1 id using `usingdata', keepusing(not_a_variable)
    assert _rc == `want' & `want' != 0
    assert "`c(frame)'" == "`master'"
    frame default: assert val == 999
    frame change default
end

capture noisily p1_merge
if _rc test_fail "P1 merge" "r(`=_rc')"
else test_pass "P1 merge"
print_summary "frames"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
