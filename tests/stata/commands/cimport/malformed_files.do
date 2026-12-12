* Malformed Excel and shapefile input fails and keeps the data. Run from the
* repository root.
version 16
args fixtures
do "tests/stata/lib/validate_setup.do"
if `"`fixtures'"' == "" local fixtures "tests/data/oct22"
* Invalid metadata and indexes, and shapefiles truncated at a record boundary.
foreach bad in truncated_sst truncated_styles truncated_book truncated_rels invalid_index {
    clear
    set obs 1
    gen sentinel=99
    capture cimport excel "`fixtures'/`bad'.xlsx", clear
    local rc=_rc
    capture noisily {
        assert `rc'!=0
        assert sentinel==99 & _N==1
    }
    if _rc test_fail "xlsx `bad' fails and keeps the data" "r(`=_rc')"
    else test_pass "xlsx `bad' fails and keeps the data"
}
capture cimport shp "`fixtures'/truncated.shp", clear
local rc=_rc
capture noisily {
    assert `rc'!=0
    assert _N==0
}
if _rc test_fail "shp truncated at a record boundary fails" "r(`=_rc')"
else test_pass "shp truncated at a record boundary fails"
capture noisily {
    cimport shp "`fixtures'/good.shp", clear
    assert _N==2
}
if _rc test_fail "shp with two records imports" "r(`=_rc')"
else test_pass "shp with two records imports"
print_summary "cimport malformed files"
global CTOOLS_TEST_COMPLETE "checks"
