* ignore() removes whole Unicode characters, as destring does, and the
* outputs of generate and replace keep the source's label and characteristics
do "tests/stata/lib/validate_setup.do"
version 16
set seed 9854
clear
set obs 2
gen str20 s=cond(_n==1,"12©","12é")
clonevar expected=s
clonevar actual=s
capture noisily {
    quietly destring expected, ignore("é¢") replace
    quietly cdestring actual, ignore("é¢") replace
    assert actual==expected
    assert "`: type actual'"=="`: type expected'"
}
if _rc test_fail "Unicode ignore(): replace matches destring" "r(`=_rc')"
else test_pass "Unicode ignore(): replace matches destring"
replace s="12é"
label var s "Original label"
char s[note1] "Original characteristic"
capture noisily {
    quietly destring s, gen(expected_num) ignore("é¢")
    quietly cdestring s, gen(actual_num) ignore("é¢")
    assert actual_num==expected_num
    assert "`: type actual_num'"=="`: type expected_num'"
    assert `"`: variable label actual_num'"'==`"`: variable label expected_num'"'
    assert `"`: char actual_num[note1]'"'==`"`: char expected_num[note1]'"'
}
if _rc test_fail "Unicode ignore(): generate values, label and note match destring" "r(`=_rc')"
else test_pass "Unicode ignore(): generate values, label and note match destring"
capture noisily {
    quietly cdestring s, replace ignore("é¢")
    assert s==12
    assert `"`: variable label s'"'=="Original label"
    assert `"`: char s[note1]'"'=="Original characteristic"
}
if _rc test_fail "Unicode ignore(): replace keeps the label and note" "r(`=_rc')"
else test_pass "Unicode ignore(): replace keeps the label and note"
print_summary "cdestring unicode"
global CTOOLS_TEST_COMPLETE "checks"
