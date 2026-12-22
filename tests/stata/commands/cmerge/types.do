* Shared variables are promoted as merge promotes them (the result is merge's,
* types included), and a string key against a numeric one fails with r(106)
* leaving the master as it was
do tests/stata/lib/validate_setup.do
capture noisily {
    tempfile using_data
    clear
    set obs 2
    gen long id = 1000 + _n
    gen double value = 1000.125
    gen str20 text = "abcdefghijklmnopqrst"
    save `using_data', replace
    foreach option in "" "update" "update replace" {
        clear
        set obs 1
        gen byte id = 1
        gen byte value = .
        gen str1 text = ""
        merge_vs_cmerge 1:1 id using `using_data', `option'
        assert `cm_rc' == 0
        assert id == 1000 + _n - 1 if _n > 1
        assert value == 1000.125 if _merge == 2
        assert text == "abcdefghijklmnopqrst" if _merge == 2
        local vt : type value
        local st : type text
        assert "`vt'" == "double" & "`st'" == "str20"
    }
    clear
    set obs 1
    gen str4 id = "1001"
    gen row = _n
    quietly datasignature
    local before "`r(datasignature)'"
    foreach option in "" "force" {
        merge_vs_cmerge 1:1 id using `using_data', `option'
        assert `cm_rc' == 106
        quietly datasignature
        assert "`before'" == "`r(datasignature)'"
    }
}
if _rc test_fail "A01/A08 merge promotion and type safety" "r(`=_rc')"
else test_pass "A01/A08 merge promotion and type safety"
* the r(106) messages name both storage types, as merge's do
capture noisily {
    tempfile u_x u_id log106
    clear
    set obs 2
    gen float id = _n
    gen str1 x = "a"
    quietly save `u_x'
    clear
    set obs 2
    gen str1 id = string(_n)
    quietly save `u_id'
    clear
    set obs 2
    gen float id = _n
    gen float x = 1
    capture log close _cm106
    quietly log using `log106', text replace name(_cm106)
    capture noisily cmerge 1:1 id using `u_x', noreport
    local rc_x = _rc
    capture noisily cmerge 1:1 id using `u_id', noreport
    local rc_id = _rc
    quietly log close _cm106
    assert `rc_x' == 106 & `rc_id' == 106
    local found_x 0
    local found_id 0
    tempname fh
    file open `fh' using `log106', read text
    file read `fh' line
    while r(eof) == 0 {
        if strpos(`"`macval(line)'"', "variable x is float in master but str1 in using data") local found_x 1
        if strpos(`"`macval(line)'"', "key variable id is float in master but str1 in using data") local found_id 1
        file read `fh' line
    }
    file close `fh'
    assert `found_x' & `found_id'
}
if _rc {
    capture log close _cm106
    test_fail "r(106) messages name the storage types" "r(`=_rc')"
}
else test_pass "r(106) messages name the storage types"
print_summary "types"
    global CTOOLS_TEST_COMPLETE "checks"
