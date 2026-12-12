* cwinsor output policy and option aliases
do tests/stata/lib/validate_setup.do
do tests/stata/lib/logged_output.do

capture noisily {
    clear
    set obs 100
    gen double x = _n
    tempfile output
    foreach spec in "compat(gstats)" "compat(winsor2) trim" "replace" "" {
        run_logged `output' : cwinsor x, cuts(25 75) `spec'
        log_lines `output' "changes source variables in place"
        assert r(n) == ("`spec'" == "")
        if "`spec'" == "" | "`spec'" == "replace" {
            assert x[1] == 25.5
            replace x = _n
        }
        else assert x == _n
    }
}
if _rc test_fail "the implicit overwrite note appears only for implicit in-place use" "r(`=_rc')"
else test_pass "the implicit overwrite note appears only for implicit in-place use"

capture noisily {
    clear
    set obs 12
    gen int x = _n
    foreach op in "" "trim" "replace" "trim replace" {
        capture cwinsor x, cuts(90 10) compat(winsor2) `op'
        assert _rc == 111
        cwinsor x, cuts(100 0) compat(winsor2) `op'
        assert x == _n & c(k) == 1
    }
    foreach op in p pr pre prefix {
        capture cwinsor x, `op'(other_) compat(winsor2)
        assert _rc == 198
        assert x == _n & c(k) == 1
    }
}
if _rc test_fail "winsor2 rejects reversed interior cuts and every prefix spelling before mutation" "r(`=_rc')"
else test_pass "winsor2 rejects reversed interior cuts and every prefix spelling before mutation"

capture noisily {
    clear
    set obs 12
    gen int x = _n
    label var x "Source"
    gen x_w = -77
    gen x_tr = -88
    foreach ref in winsor2 gstats {
        foreach op in "" "trim" {
            capture cwinsor x in 2/11, cuts(25 75) compat(`ref') `op'
            assert _rc != 0
            assert x == _n & x_w == -77 & x_tr == -88
            assert "`: variable label x'" == "Source" & "`: type x'" == "int"
        }
    }
    gstats winsor x in 2/11, pr(ref_) cuts(20 80)
    cwinsor x in 2/11, pr(actual_) cuts(20 80) compat(gstats)
    assert x == _n & actual_x == ref_x
    assert "`: type actual_x'" == "`: type ref_x'"
}
if _rc test_fail "default suffix collisions leave source and targets untouched and pr() matches gstats" "r(`=_rc')"
else test_pass "default suffix collisions leave source and targets untouched and pr() matches gstats"

print_summary "cwinsor output policy and option aliases"
global CTOOLS_TEST_COMPLETE "checks"
