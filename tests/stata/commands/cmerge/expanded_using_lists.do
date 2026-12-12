* keepusing() with an expanded using varlist, a 1:1 _n merge into data with no
* observations, and assert() checked before keep() drops observations; each
* result is also merge's (rows, variables and their metadata)
do "tests/stata/lib/validate_setup.do"
version 16
clear
set obs 3
gen id=_n
gen a1=10*_n
gen a2=20*_n
gen extra=99
tempfile usingfile
save `usingfile'
foreach keepvars in "a*" "a1-a2" {
    capture noisily {
        clear
        set obs 3
        gen id=_n
        merge_vs_cmerge 1:1 id using `usingfile', keepusing(`keepvars')
        assert a1==10*id & a2==20*id
        capture confirm variable extra
        assert _rc==111
    }
    if _rc test_fail "keepusing(`keepvars') takes exactly the using variables it names" "r(`=_rc')"
    else test_pass "keepusing(`keepvars') takes exactly the using variables it names"
}
capture noisily {
    clear
    gen master=.
    merge_vs_cmerge 1:1 _n using `usingfile', keepusing(a1)
    assert _N==3
    capture confirm variable extra
    assert _rc==111
    capture confirm variable id
    assert _rc==111
}
if _rc test_fail "1:1 _n merge into data with no observations keeps only keepusing()" "r(`=_rc')"
else test_pass "1:1 _n merge into data with no observations keeps only keepusing()"
capture noisily {
    clear
    set obs 0
    gen id=.
    merge_vs_cmerge 1:1 id using `usingfile', assert(match) keep(match)
    assert `cm_rc'==9
    assert _N==3 & _merge==2
}
if _rc test_fail "assert(match) fails before keep(match) drops observations" "r(`=_rc')"
else test_pass "assert(match) fails before keep(match) drops observations"
print_summary "cmerge expanded using lists"
global CTOOLS_TEST_COMPLETE "checks"
