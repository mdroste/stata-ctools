do "tests/stata/lib/validate_setup.do"
set seed 615
clear
set obs 1
gen id=1
gen x=2
gen z=3
label define omitted 3 "omitted-variable label"
label values z omitted
tempfile usingdata
save `usingdata'
foreach noframes in 0 1 {
    clear
    set obs 1
    gen id=1
    global CTOOLS_cmerge_noframes `noframes'
    cmerge 1:1 id using `usingdata', keepusing(x)
    global CTOOLS_cmerge_noframes
    assert "`: label omitted 3'"=="omitted-variable label"
    test_pass "ASTRA-05 keepusing label definitions noframes=`noframes'"
}
clear
set obs 1
gen str3 s="a:b"
local delimiters ""
forvalues j=1/2046 {
    local delimiters "`delimiters' :"
    if `j'>=2044 {
        split s, parse(`delimiters') gen(ref)
        csplit s, parse(`delimiters') gen(got)
        assert ref1==got1 & ref2==got2
        drop ref* got*
        test_pass "ASTRA-42 `j' delimiter entries"
    }
}
clear
csample, count(0)
assert _csample_nobs==0 & _csample_kept==0 & _csample_ngroups==0
test_pass "ASTRA-45 zero-row count shortcut"
print_summary "zero_row_counts"
if $TESTS_FAILED exit 9
global CTOOLS_TEST_COMPLETE "asserts"
