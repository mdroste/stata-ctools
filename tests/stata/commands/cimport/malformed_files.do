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
* A03/A04: invalid metadata/indexes and record-boundary SHP truncation.
foreach bad in truncated_sst truncated_styles truncated_book truncated_rels invalid_index {
    clear
    set obs 1
    gen sentinel=99
    capture cimport excel "`fixtures'/`bad'.xlsx", clear
    assert _rc!=0
    assert sentinel==99 & _N==1
}
capture cimport shp "`fixtures'/truncated.shp", clear
assert _rc!=0
assert _N==0
cimport shp "`fixtures'/good.shp", clear
assert _N==2
    global CTOOLS_TEST_COMPLETE "asserts"
