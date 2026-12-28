do "tests/stata/lib/validate_setup.do"
tempfile master other
set obs 3
gen id = 4 - _n
gen x = _n
quietly save `master'
quietly replace x = id
quietly save `other'
foreach mode in "" "snapshot" {
    foreach keep in "" "keep(3)" {
        quietly use `master', clear
        capture cmerge 1:1 id using `other', nogenerate update replace assert(3) `keep' `mode'
        local rc = _rc
        capture noisily {
            assert `rc' == 9 & _N == 3 & c(changed)
            assert x == id
            capture use `master'
            assert _rc == 4
        }
        if _rc test_fail "failed assert keeps edits `mode' `keep'" "r(`rc') or reload not guarded"
        else test_pass "failed assert keeps edits `mode' `keep'"
    }
}

print_summary "cmerge assert commit"
global CTOOLS_TEST_COMPLETE "checks"
