do "tests/stata/lib/validate_setup.do"
tempfile master
foreach n in 0 4 {
    clear
    if `n' set obs `n'
    gen id = _n
    gen x = -_n
    sort id
    quietly save `master', replace
    foreach dirty in 0 1 {
        foreach key in id x {
            quietly use `master', clear
            if `dirty' char id[source] "edited"
            capture noisily {
                assert c(changed) == `dirty'
                csort `key', nosortedby
                assert c(changed) == `dirty' & "`: sortedby'" == "" & _N == `n'
                if `n' assert id == cond("`key'" == "id", _n, _N + 1 - _n)
            }
            if _rc test_fail "nosortedby `n' `key' dirty `dirty'" "r(`=_rc')"
            else test_pass "nosortedby `n' `key' dirty `dirty'"
        }
    }
}
if c(stata_version) >= 18 {
    clear
    set obs 4
    gen id = _n
    tempname linked
    frame copy `c(frame)' `linked'
    frame `linked': gen z = 5 - id
    frlink 1:1 id, frame(`linked')
    fralias add z, from(`linked')
    foreach mode in "" "nosortedby" {
        foreach key in id z {
            sort z
            capture noisily {
                csort `key', `mode'
                assert "`: sortedby'" == cond("`mode'" == "", "`key'", "")
                assert id == cond("`key'" == "id", _n, 5 - _n) & z == 5 - id
                csort z
                assert z == _n & id == 5 - _n
            }
            if _rc test_fail "alias marker `key' `mode'" "r(`=_rc')"
            else test_pass "alias marker `key' `mode'"
        }
    }
    clear
    frame drop `linked'
}

print_summary "csort marker state"
global CTOOLS_TEST_COMPLETE "checks"
