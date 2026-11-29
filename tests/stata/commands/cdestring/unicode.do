* Regression coverage for audit A01-A29. Run from the repository root.
version 16
clear all
set more off
set seed 9854
adopath ++ build
local candidate : environment CTOOLS_TEST_PLUGIN_DIR
if `"`candidate'"' != "" adopath ++ `"`candidate'"'
args fixtures
if `"`fixtures'"' == "" local fixtures "tests/data/oct22"
* A06/A07: Unicode codepoint removal and metadata for generate/replace.
clear
set obs 2
gen str20 s=cond(_n==1,"12©","12é")
clonevar expected=s
clonevar actual=s
quietly destring expected, ignore("é¢") replace
quietly cdestring actual, ignore("é¢") replace
assert actual==expected
replace s="12é"
label var s "Original label"
char s[note1] "Original characteristic"
quietly destring s, gen(expected_num) ignore("é¢")
quietly cdestring s, gen(actual_num) ignore("é¢")
assert actual_num==expected_num
assert `"`: variable label actual_num'"'==`"`: variable label expected_num'"'
assert `"`: char actual_num[note1]'"'==`"`: char expected_num[note1]'"'
quietly cdestring s, replace ignore("é¢")
assert s==12
assert `"`: variable label s'"'=="Original label"
assert `"`: char s[note1]'"'=="Original characteristic"
    global CTOOLS_TEST_COMPLETE "asserts"
