do "tests/stata/lib/validate_setup.do"
* Test the one-pass join, its using-only tail and the unsorted fallback.
tempfile other master reference
foreach relation in 1:1 m:1 {
    foreach tail in 0 1 {
        clear
        set obs `=3 + 2 * `tail''
        gen id = _n
        gen payload = 3 * id
        quietly save `other', replace
        foreach order in sorted unsorted {
            clear
            set obs 4
            gen id = cond("`order'" == "sorted", _n, 5 - _n)
            quietly save `master', replace
            capture noisily {
                quietly cmerge `relation' id using `other'
                local count = r(N)
                local only = r(N_2)
                quietly save `reference', replace
                quietly use `master', clear
                cmerge `relation' id using `other', verbose
                assert r(N) == `count' & r(N_2) == `only' & r(N_2) == `tail'
                assert r(time) >= 0 & r(time) < .
                cf _all using `reference', all
            }
            if _rc test_fail "verbose `relation' `order' tail `tail'" "r(`=_rc')"
            else test_pass "verbose `relation' `order' tail `tail'"
        }
    }
}

print_summary "cmerge verbose stream"
global CTOOLS_TEST_COMPLETE "checks"
