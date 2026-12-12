/* cmerge with strL variables (the native fallback path) with keep() and with
   nogenerate: r() counts describe the categories before keep(). */
do "tests/stata/lib/validate_setup.do"
* Force the strL/native path; counts describe categories before keep().
clear
set obs 2
gen id = _n+1
gen strL s = "using"
tempfile usingdata
save `usingdata'
foreach extra in "" "nogenerate" {
    clear
    set obs 2
    gen id = _n
    gen strL s = "master"
    cmerge 1:1 id using `usingdata', keep(match) `extra'
    if r(N)==1 & r(N_1)==1 & r(N_2)==1 & r(N_3)==1 & r(N_4)==0 & r(N_5)==0 & missing(r(time)) test_pass "ASTRA-04 fallback category counts `extra'"
    else test_fail "ASTRA-04 fallback `extra'" "wrong category counts"
}
print_summary "cmerge strL fallback counts"
global CTOOLS_TEST_COMPLETE "checks"
