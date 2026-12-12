do tests/stata/lib/validate_setup.do
set seed 7901
clear
set obs 36
gen byte id = mod(_n,3)
gen byte payload = _n
tempfile usingdata master expected
quietly save "`usingdata'"
rename payload row
quietly drop in 30/l
quietly save "`master'"
foreach seed in 1234 97 2024 {
    capture noisily {
        quietly use "`master'", clear
        set sortseed `seed'
        merge m:m id using "`usingdata'", gen(source)
        local matched = r(N_match)
        quietly save "`expected'", replace
        quietly use "`master'", clear
        set sortseed `seed'
        cmerge m:m id using "`usingdata'", gen(source) compat(merge)
        assert r(N_match) == `matched'
        cf _all using "`expected'", all
    }
    if _rc test_fail "m:m pairs under sort seed `seed'" "r(`=_rc')"
    else test_pass "m:m pairs under sort seed `seed'"
}
print_summary "reference pairs"
global CTOOLS_TEST_COMPLETE "checks"
