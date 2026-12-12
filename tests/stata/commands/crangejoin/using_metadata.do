/* crangejoin keeps the characteristics and notes of a by() key that comes
   from the using data. */
do "tests/stata/lib/validate_setup.do"
tempfile usingdata
clear
set obs 2
gen byte id=_n
gen double t=_n
char id[source] "range using key"
notes id: range using note
quietly save `usingdata', replace
clear
set obs 2
gen byte id=_n
gen double t=_n
quietly crangejoin t 0 0 using `usingdata', by(id)
capture noisily {
    assert `"`: char id[source]'"'=="range using key"
    assert strpos(`"`: char id[note1]'"',"range using note")>0
}
if _rc test_fail "by() key keeps the using characteristics and notes" "r(`=_rc')"
else test_pass "by() key keeps the using characteristics and notes"
print_summary "crangejoin using metadata"
global CTOOLS_TEST_COMPLETE "checks"
