* crangejoin reference execution
do "tests/stata/lib/validate_setup.do"

capture noisily {
    clear
    input long id double key str8 area
    10 .a "A"
    20 2 "A"
    30 3 "A"
    40 2 "B"
    end
    label var id "Using key"
    tempfile u expected m
    save `u'
    clear
    input long row double(lo hi) str8 area
    1 .a 4 "A"
    2 2 2 "B"
    3 10 20 "B"
    end
    save `m'
    foreach spec in "" "all" {
        use `m', clear
        rangejoin key lo hi using `u', by(area) keepusing(id) prefix(right_) `spec'
        save `expected', replace
        use `m', clear
        crangejoin key lo hi using `u', by(area) keepusing(id) prefix(right_) `spec' compat(rangejoin)
        cf _all using `expected', all
        local payload = cond("`spec'"=="all","right_id","id")
        assert "`: variable label `payload''"=="Using key"
        assert _N==4 & missing(`payload'[4])
    }
}
if _rc test_fail "rangejoin controls exact pair order, extended missing and unmatched observations" "r(`=_rc')"
else test_pass "rangejoin controls exact pair order, extended missing and unmatched observations"

print_summary "crangejoin reference execution"
global CTOOLS_TEST_COMPLETE "checks"
