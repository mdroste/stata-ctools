/* Regression contracts for SEP22_ASTRA_AUDIT.md. No network data required. */
do tests/stata/lib/validate_setup.do
capture noisily {
    tempfile empty full
    clear
    set obs 2
    gen id = _n
    gen str10 text = "example"
    save `full', replace
    drop in 1/2
    save `empty', replace
    foreach nogenerate in "" "nogenerate" {
        use `full', clear
        cmerge 1:1 id using `empty', keep(match) `nogenerate'
        assert _N == 0
        use `empty', clear
        cmerge 1:1 id using `full', keep(master) `nogenerate'
        assert _N == 0
        use `empty', clear
        cmerge 1:1 id using `full', keep(using) `nogenerate'
        assert _N == 2
        local typ : type text
        assert "`typ'" == "str10"
    }
    * genxq() is supported since 4 Nov 2026: binscatter's bin variable
    sysuse auto, clear
    quietly binscatter price mpg, genxq(q_ref)
    quietly cbinscatter price mpg, genxq(q) nograph
    assert q == q_ref
}
if _rc test_fail "S12/S15 empty-side filtering and genxq()" "r(`=_rc')"
else test_pass "S12/S15 empty-side filtering and genxq()"
print_summary "empty_inputs"
if $TESTS_FAILED > 0 exit 9

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
