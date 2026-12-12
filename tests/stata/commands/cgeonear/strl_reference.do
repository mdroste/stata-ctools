* cgeonear reference strL identifiers
do tests/stata/lib/validate_setup.do

capture noisily {
    foreach width in 1 2056 {
        foreach form in wide long {
            clear
            set obs 3
            gen strL uid = "a" * `width' + string(_n)
            label var uid "Neighbor ID"
            gen double lat = _n
            gen double lon = _n
            tempfile neighbors expected
            save `neighbors'
            drop in 3
            rename uid id
            if "`form'" == "wide" {
                drop id
                gen str8 id = "a" + string(_n)
            }
            local spec id lat lon using `neighbors', n(uid lat lon) `form' ignoreself
            preserve
            quietly geonear `spec'
            local neighbor = cond("`form'"=="long", "uid", "nid")
            local label : variable label `neighbor'
            save `expected'
            restore
            quietly cgeonear `spec' compat(geonear)
            assert strlen(`neighbor') == `width' + 1
            assert "`: variable label `neighbor''" == "`label'"
            assert "`: type `neighbor''" == "strL"
            cf _all using `expected'
        }
    }
}
if _rc test_fail "wide and long outputs retain short and long strL neighbor IDs without truncation" "r(`=_rc')"
else test_pass "wide and long outputs retain short and long strL neighbor IDs without truncation"

capture noisily {
    clear
    set obs 2
    gen strL uid = string(_n)
    gen double lat = _n
    gen double lon = _n
    tempfile neighbors
    save `neighbors'
    rename uid id
    capture cgeonear id lat lon using `neighbors', n(uid lat lon) wide compat(geonear)
    assert _rc == 106 & c(k) == 3
    assert id == string(_n)
}
if _rc test_fail "wide strL base keys report the geonear error without replacing the base" "r(`=_rc')"
else test_pass "wide strL base keys report the geonear error without replacing the base"

print_summary "cgeonear reference strL identifiers"
global CTOOLS_TEST_COMPLETE "checks"
