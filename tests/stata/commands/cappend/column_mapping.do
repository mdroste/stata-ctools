do "tests/stata/lib/validate_setup.do"
* Neither file's user metadata may be consumed as an internal column number.
tempfile first second marked master
set obs 20000
gen double y = -_n
gen double x = 1000 + _n
gen z = 1
gen w = .
quietly save `first'
order x y
gen v = 1
quietly save `second'
char x[ctools_cappend_src] "using"
quietly save `marked'
clear
set obs 2
gen double x = 1
gen double y = 3
quietly save `master'
foreach keep in "" "keep(x)" {
    quietly use `master', clear
    char x[ctools_cappend_src] "2"
    char y[ctools_cappend_src] "1"
    capture noisily {
        cappend using `second', `keep'
        assert _N == 20002 & x == 1000 + _n - 2 if _n > 2
        assert y == cond("`keep'" == "", 2 - _n, .) if _n > 2
        assert "`: char x[ctools_cappend_src]'" == "2"
        assert "`: char y[ctools_cappend_src]'" == "1"
    }
    if _rc test_fail "master marker collision `keep'" "r(`=_rc')"
    else test_pass "master marker collision `keep'"
}
quietly use `master', clear
capture noisily {
    cappend using `marked'
    assert "`: char x[ctools_cappend_src]'" == "using"
    assert x == 1000 + _n - 2 & y == 2 - _n if _n > 2
}
if _rc test_fail "using marker collision" "r(`=_rc')"
else test_pass "using marker collision"
quietly use `master', clear
global CTOOLS_cappend_fault schema
capture cappend using `first', fast
local rc = _rc
global CTOOLS_cappend_fault
capture noisily {
    assert `rc' == 1
    cappend using `second', keep(x)
    assert _N == 20002
    assert x == 1000 + _n - 2 & missing(y) if _n > 2
}
if _rc test_fail "interrupted fast append cannot swap a later file's columns" "r(`=_rc')"
else test_pass "interrupted fast append cannot swap a later file's columns"

if c(stata_version) >= 18 {
    clear
    set obs 80000
    gen id = _n
    quietly save `first', replace
    keep in 1/3
    tempname linked
    frame copy `c(frame)' `linked'
    frame `linked': gen z = 4 - id
    frlink 1:1 id, frame(`linked')
    fralias add z, from(`linked')
    sort z
    capture noisily {
        cappend using `first'
        assert _N == 80003 & "`: sortedby'" == ""
        assert z == _n & id == 4 - _n in 1/3
        assert id == _n - 3 & missing(z) in 4/l
    }
    if _rc test_fail "append clears an alias sort marker" "r(`=_rc')"
    else test_pass "append clears an alias sort marker"
    clear
    frame drop `linked'
}

print_summary "cappend column mapping"
global CTOOLS_TEST_COMPLETE "checks"
