do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/rollback_helpers.do"

* every dataset below is drawn from this seed
set seed 20261219

* cstatsby changes nothing in memory before the result dataset replaces the
* data: a failure at any stage (the hook CTOOLS_cstatsby_fault fails the
* call there with r(1), as Break would) leaves the data, the sort order,
* c(changed), the frames and e() as they were. cstatsby has no snapshot or
* fast mode.
clear
set obs 3000
gen long id = _n
gen int g = ceil(20 * runiform())
gen str2 s = char(97 + floor(3 * runiform()))
gen double x = rnormal()
gen double y = x + rnormal()
label define gl 1 "one"
label values g gl
note: a note
char x[unit] "kg"
sort s id
quietly save "temp/cstatsby_rollback.dta", replace

foreach fault in plan store groups swap {
    use "temp/cstatsby_rollback.dta", clear
    _ctools_rb_case, cmd(cstatsby, by(g) clear :summarize y,) global(CTOOLS_cstatsby_fault) ///
        fault(`fault') testname("fast route, `fault'") modes(default)
    _ctools_rb_case, cmd(cstatsby _b _se, by(g) clear : regress y x,) global(CTOOLS_cstatsby_fault) ///
        fault(`fault') testname("fast route with regress, `fault'") modes(default)
    _ctools_rb_case, cmd(cstatsby _b, by(s g) clear : mean y,) global(CTOOLS_cstatsby_fault) ///
        fault(`fault') testname("generic route, `fault'") modes(default)
}
use "temp/cstatsby_rollback.dta", clear
_ctools_rb_case, cmd(cstatsby _b, by(g) clear : mean y,) global(CTOOLS_cstatsby_fault) ///
    fault(rows) testname("generic route, rows") modes(default)

* e() is put back after a failure of the fast route with regress
use "temp/cstatsby_rollback.dta", clear
quietly regress y x
tempname b0
matrix `b0' = e(b)
global CTOOLS_cstatsby_fault groups
capture cstatsby _b, by(g) clear : regress y x
global CTOOLS_cstatsby_fault
local rc = _rc
capture assert mreldif(e(b), `b0') == 0 & "`e(cmd)'" == "regress"
if `rc' == 1 & !_rc test_pass "e() kept after a failure"
else test_fail "e() kept after a failure" "r(`rc'), e(cmd) `e(cmd)'"

* a command that stops with r(1) in a group stops cstatsby as Break would
capture program drop _csb_break
program define _csb_break, rclass
    syntax varlist(max=1) [if] [in]
    marksample touse
    quietly count if `touse'
    if r(N) < 3000 & r(N) > 0 exit 1
    return scalar n = r(N)
end
use "temp/cstatsby_rollback.dta", clear
_ctools_rb_case, cmd(cstatsby n=r(n), by(g) clear : _csb_break y,) global(CTOOLS_cstatsby_fault) ///
    testname("r(1) from the command in a group") modes(default)

erase "temp/cstatsby_rollback.dta"
print_summary "cstatsby rollback"
global CTOOLS_TEST_COMPLETE "checks"
