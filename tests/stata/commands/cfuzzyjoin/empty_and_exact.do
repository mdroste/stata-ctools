do "tests/stata/lib/validate_setup.do"
* Empty results retain the original string types, even when only one
* side uses strL. A positive match still copies the original text.
tempfile other master
foreach left in str8 strL {
    foreach right in str8 strL {
        clear
        set obs 1
        gen uid = 1
        gen `right' uname = "Hello"
        quietly save `other', replace
        clear
        set obs 1
        gen id = 1
        gen `left' name = "World"
        quietly save `master', replace
        capture noisily {
            cfuzzyjoin match id name using `other', idusing(uid) txtusing(uname) threshold(1)
            assert r(N) == 0 & _N == 0 & c(k) == 5
            confirm variable id name uid uname similscore
            assert "`: type name'" == "`left'" & "`: type uname'" == "`right'"
            quietly use `master', clear
            quietly replace name = "Hello"
            quietly save `master', replace
            cfuzzyjoin match id name using `other', idusing(uid) txtusing(uname) threshold(.9)
            assert r(N) == 1 & _N == 1 & c(k) == 5
            assert name == "Hello" & uname == name & similscore == 1
        }
        if _rc test_fail "empty and positive match `left' `right'" "r(`=_rc')"
        else test_pass "empty and positive match `left' `right'"
    }
}
clear
set obs 1
gen str30 surname = "Smythe"
gen long uid = 2
gen byte code = 1
quietly save `other', replace
rename uid id
quietly replace surname = "Smyth"
gen str10 extra = "control"
quietly save `master', replace
foreach names in surname surn surn* {
    quietly use `master', clear
    capture noisily {
        cfuzzyjoin link surname using `other', idmaster(id) idusing(uid) gen(score) exactstr(`names')
        assert r(matched) == 0 & r(unmatched) == 1 & _merge == 1
    }
    if _rc test_fail "exactstr(`names') enforces equality" "r(`=_rc')"
    else test_pass "exactstr(`names') enforces equality"
}
foreach names in typo extra code {
    quietly use `master', clear
    local want = cond("`names'" == "typo", 111, cond("`names'" == "extra", 198, 7))
    capture cfuzzyjoin link surname code using `other', idmaster(id) idusing(uid) gen(score) exactstr(`names')
    local rc = _rc
    capture assert `rc' == `want' & _N == 1 & c(k) == 4 & surname == "Smyth"
    if _rc test_fail "reject invalid exactstr(`names')" "expected `want', got `rc'"
    else test_pass "reject invalid exactstr(`names')"
}

print_summary "cfuzzyjoin empty and exact"
global CTOOLS_TEST_COMPLETE "checks"
