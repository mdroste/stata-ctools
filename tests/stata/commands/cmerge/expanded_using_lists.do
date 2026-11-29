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
* A17-A19: expanded using varlists, empty _n merge and assert before keep.
clear
set obs 3
gen id=_n
gen a1=10*_n
gen a2=20*_n
gen extra=99
tempfile usingfile
save `usingfile'
foreach keepvars in "a*" "a1-a2" {
    clear
    set obs 3
    gen id=_n
    cmerge 1:1 id using `usingfile', keepusing(`keepvars')
    assert a1==10*id & a2==20*id
    capture confirm variable extra
    assert _rc==111
}
clear
gen master=.
cmerge 1:1 _n using `usingfile', keepusing(a1)
assert _N==3
capture confirm variable extra
assert _rc==111
capture confirm variable id
assert _rc==111
clear
set obs 0
gen id=.
capture cmerge 1:1 id using `usingfile', assert(match) keep(match)
assert _rc==9
assert _N==3 & _merge==2
    global CTOOLS_TEST_COMPLETE "asserts"
