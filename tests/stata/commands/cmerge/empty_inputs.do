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
* an empty using file whose types widen the master's: the storage-type
* notes print once, as merge prints them
capture noisily {
    clear
    set obs 0
    generate int id = .
    generate int x = .
    tempfile u0 notes_log
    save `u0'
    clear
    set obs 3
    generate byte id = _n
    generate byte x = 1
    quietly log using `notes_log', text replace name(_cmerge_notes)
    noisily cmerge 1:1 id using `u0', noreport
    quietly log close _cmerge_notes
    local n_notes 0
    tempname fh
    file open `fh' using `notes_log', read text
    file read `fh' line
    while r(eof) == 0 {
        if strpos(`"`macval(line)'"', "(variable x was byte, now int") local ++n_notes
        file read `fh' line
    }
    file close `fh'
    assert `n_notes' == 1
}
if _rc {
    capture log close _cmerge_notes
    test_fail "empty using file prints each storage-type note once" "r(`=_rc')"
}
else test_pass "empty using file prints each storage-type note once"
print_summary "cmerge empty inputs"
global CTOOLS_TEST_COMPLETE "checks"
