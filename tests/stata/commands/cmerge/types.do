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
print_summary "types"
    global CTOOLS_TEST_COMPLETE "checks"
