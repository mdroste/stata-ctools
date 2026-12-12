do "tests/stata/lib/validate_setup.do"
* keep() with a master or using dataset that has no observations: the result
* is merge's (rows, variables and their metadata), with the counts expected
tempfile empty full
clear
set obs 2
gen id = _n
gen str10 text = "example"
save `full', replace
drop in 1/2
save `empty', replace
foreach nogenerate in "" "nogenerate" {
    local name = cond("`nogenerate'" == "", "with _merge", "nogenerate")
    capture noisily {
        use `full', clear
        merge_vs_cmerge 1:1 id using `empty', keep(match) `nogenerate'
        assert _N == 0
        use `empty', clear
        merge_vs_cmerge 1:1 id using `full', keep(master) `nogenerate'
        assert _N == 0
        use `empty', clear
        merge_vs_cmerge 1:1 id using `full', keep(using) `nogenerate'
        assert _N == 2
        local typ : type text
        assert "`typ'" == "str10"
    }
    if _rc test_fail "empty master or using with keep(match), keep(master), keep(using): `name'" "r(`=_rc')"
    else test_pass "empty master or using with keep(match), keep(master), keep(using): `name'"
}
print_summary "cmerge empty inputs"
global CTOOLS_TEST_COMPLETE "checks"
