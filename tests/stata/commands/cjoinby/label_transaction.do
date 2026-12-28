do "tests/stata/lib/validate_setup.do"
* Quotes in a user label must never become part of an expression.
tempfile master other
foreach count in 1 8 {
    clear
    set obs `count'
    gen id = 2
    gen payload = _n
    quietly save `other', replace
    clear
    set obs 4
    gen id = _n
    gen n = _n
    gen strL text = "row " + string(id)
    label define __MERGE 9999 `"12" units"'
    label values n __MERGE
    sort id
    quietly save `master', replace
    foreach mode in "" "snapshot" {
        foreach fault in label labeled {
            quietly use `master', clear
            quietly replace n = 1234 in 4
            global CTOOLS_cjoinby_fault `fault'
            capture cjoinby id using `other', `mode'
            local rc = _rc
            global CTOOLS_cjoinby_fault
            capture noisily {
                assert `rc' == 1 & _N == 4 & c(k) == 3 & c(changed)
                assert `"`c(filename)'"' == `"`master'"' & "`: sortedby'" == "id"
                assert id == _n & n == cond(_n == 4, 1234, _n)
                assert text == "row " + string(id)
                assert `"`: label __MERGE 9999'"' == `"12" units"'
            }
            if _rc test_fail "label rollback `count' `mode' `fault'" "r(`rc') or master changed"
            else test_pass "label rollback `count' `mode' `fault'"
        }
        quietly use `master', clear
        capture noisily {
            cjoinby id using `other', `mode'
            assert _N == `count' & id == 2 & n == 2 & text == "row 2"
            assert `"`: label __MERGE 9999'"' == `"12" units"'
        }
        if _rc test_fail "quoted user label `count' `mode'" "r(`=_rc')"
        else test_pass "quoted user label `count' `mode'"
    }
    * A prior join's label is replaceable and must survive a later failure.
    quietly use `master', clear
    label define __MERGE 1 "old" 9999 "signature", replace
    if c(stata_version) >= 16 {
        foreach fault in labeled finalize {
            global CTOOLS_cjoinby_fault `fault'
            capture cjoinby id using `other', unmatched(using) update
            local rc = _rc
            global CTOOLS_cjoinby_fault
            capture noisily {
                assert `rc' == 1 & _N == 4 & c(k) == 3
                assert id == _n & text == "row " + string(id)
                assert "`: label __MERGE 1'" == "old"
            }
            if _rc test_fail "old label and strL rollback `count' `fault'" "r(`rc') or master changed"
            else test_pass "old label and strL rollback `count' `fault'"
        }
    }
}

print_summary "cjoinby label transaction"
global CTOOLS_TEST_COMPLETE "checks"
