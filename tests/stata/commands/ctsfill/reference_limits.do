do tests/stata/lib/validate_setup.do
set seed 15213


capture noisily {
    clear
    set obs 2
    gen id=1
    gen t=_n
    xtset id t
    drop if 1
    preserve
    capture tsfill
    local rc = _rc
    restore
    capture ctsfill, compat(tsfill)
    assert _rc==`rc' & _N==0
    ctsfill
    assert r(N_added)==0
}
if _rc test_fail "empty panels follow native errors in reference mode" "r(`=_rc')"
else test_pass "empty panels follow native errors in reference mode"

capture noisily {
    clear
    set obs 4
    gen id=ceil(_n/2)
    gen t=cond(mod(_n,2),1,3)+id
    gen original=_n
    xtset id t
    tempfile ref
    preserve
    tsfill, full
    local order : sortedby
    save `ref'
    restore
    ctsfill, full gen(newrow) compat(tsfill)
    assert r(N_added)==4 & "`: sortedby'"=="`order'"
    assert newrow==missing(original)
    cf id t original using `ref'
}
if _rc test_fail "reference route generates a marker for new observations and retains the native sort order" "r(`=_rc')"
else test_pass "reference route generates a marker for new observations and retains the native sort order"

capture noisily {
    clear
    set obs 2
    gen double t = (_n-1)*2147483647
    tsset t
    capture ctsfill, gen(newrow)
    assert _rc==901 & _N==2 & t==(_n-1)*2147483647
    confirm new variable newrow
}
if _rc test_fail "growth beyond the plugin limit is caught before the input changes" "r(`=_rc')"
else test_pass "growth beyond the plugin limit is caught before the input changes"

print_summary "panel limits and ties"
global CTOOLS_TEST_COMPLETE "checks"
