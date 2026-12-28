/* crangejoin keeps the characteristics and notes of a by() key that comes
   from the using data. */
do "tests/stata/lib/validate_setup.do"
tempfile usingdata
clear
set obs 2
gen byte id=_n
gen double t=_n
char id[source] "range using key"
char id[notebook] "ordinary"
char id[noteorigin] "using"
notes id: range using note
quietly save `usingdata', replace
clear
set obs 2
gen byte id=_n
gen double t=_n
char id[noteorigin] "master"
quietly crangejoin t 0 0 using `usingdata', by(id)
capture noisily {
    assert `"`: char id[source]'"'=="range using key"
    assert "`: char id[notebook]'" == "ordinary"
    assert "`: char id[noteorigin]'" == "master"
    assert strpos(`"`: char id[note1]'"',"range using note")>0
}
if _rc test_fail "by() key keeps the using characteristics and notes" "r(`=_rc')"
else test_pass "by() key keeps the using characteristics and notes"
* a note deleted with notes drop leaves a gap, which is not copied
capture noisily {
    use `usingdata', clear
    notes id: second
    notes id: third
    quietly notes drop id in 2
    quietly save `usingdata', replace
    clear
    set obs 2
    gen byte id=_n
    gen double t=_n
    quietly crangejoin t 0 0 using `usingdata', by(id)
    assert "`: char id[note0]'"=="2"
    assert strpos(`"`: char id[note1]'"',"range using note")>0
    assert `"`: char id[note2]'"'=="third"
    assert `"`: char id[note3]'"'==""
}
if _rc test_fail "by() key leaves out deleted using notes" "r(`=_rc')"
else test_pass "by() key leaves out deleted using notes"
* the metadata of the 1,000th by() key
clear
set obs 3
forvalues j = 1/1000 {
    quietly gen byte k`j' = 1
}
gen double t = _n
quietly save `usingdata', replace
char k1000[source] "last key"
notes k1000: last note
tempfile many
quietly save `many'
use `usingdata', clear
capture noisily {
    quietly crangejoin t 0 0 using `many', by(k1-k1000)
    assert _N == 3
    assert `"`: char k1000[source]'"' == "last key"
    assert strpos(`"`: char k1000[note1]'"', "last note") > 0
}
if _rc test_fail "1,000 by() keys" "r(`=_rc')"
else test_pass "1,000 by() keys"
print_summary "crangejoin using metadata"
global CTOOLS_TEST_COMPLETE "checks"
