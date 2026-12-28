do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/byte_files.do"

clear
set obs 20000
gen long id = _n
gen str20 token = "row " + string(id)
gen strL payload = "é" * mod(id, 29) + token
replace payload = "a" * 2900 in 505
tempfile csv reference base expected
quietly save `base'
local eol = cond(c(os) == "Windows", "crlf", "")
foreach qual in "" "if mod(id, 3) == 1" {
    quietly use `base', clear
    capture noisily {
        quietly export delimited `qual' in 113/19500 using "`reference'", replace
        quietly cexport delimited `qual' in 113/19500 using "`csv'", replace `eol'
        mata: assert(cio_same_file(st_local("reference"), st_local("csv")))
    }
    if _rc test_fail "CSV with strL in a range `qual'" "r(`=_rc')"
    else test_pass "CSV with strL in a range `qual'"
    capture noisily {
        quietly cexport parquet using "`csv'.parquet" `qual' in 113/19500, replace rowgroupsize(701)
        quietly keep in 113/19500
        if "`qual'" != "" quietly keep `qual'
        quietly save `expected', replace
        quietly cimport parquet using "`csv'.parquet", clear
        cf _all using `expected'
    }
    if _rc test_fail "Parquet row groups with strL in a range `qual'" "r(`=_rc')"
    else test_pass "Parquet row groups with strL in a range `qual'"
    capture erase "`csv'.parquet"
}
print_summary "cexport ranges"
global CTOOLS_TEST_COMPLETE "checks"
