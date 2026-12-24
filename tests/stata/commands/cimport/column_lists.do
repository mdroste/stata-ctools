/* cimport excel with a list of columns: names without a column take A, B, C,
   ... counting only such names, as import excel does. They once took the
   column at their place in the whole list, so v in id=B v was read from B. */
do "tests/stata/lib/validate_setup.do"

tempfile base
clear
set obs 5
forvalues j = 1/4 {
    generate v`j' = 100 * `j' + _n
}
foreach kind in xlsx xls {
    quietly export excel using "`base'.`kind'", replace
    foreach list in "v w" "id=B v" "id=C v w=A" "p q=D r" "x=D y z" "v=A w" {
        preserve
        capture import excel `list' using "`base'.`kind'", clear
        local want_rc = _rc
        quietly describe, varlist
        local want `r(varlist)'
        tempfile native
        quietly save "`native'"
        capture cimport excel `list' using "`base'.`kind'", clear
        local got_rc = _rc
        quietly describe, varlist
        local got `r(varlist)'
        capture cf _all using "`native'"
        local differ = _rc
        restore
        if `want_rc' == `got_rc' & "`want'" == "`got'" & !`differ' test_pass "`kind' column list [`list']"
        else test_fail "`kind' column list [`list']" "rc `got_rc' (native `want_rc'), variables `got' (`want'), values differ `differ'"
    }
}

print_summary "cimport excel column lists"
global CTOOLS_TEST_COMPLETE "checks"
