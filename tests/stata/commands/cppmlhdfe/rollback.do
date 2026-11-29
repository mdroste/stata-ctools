do tests/stata/lib/validate_setup.do
clear
set seed 2411
set obs 200
generate double x = rnormal()
generate g = ceil(_n/10)
generate double y = rpoisson(exp(.4 + .3*x + .02*g))
generate double _ppmlhdfe_d = 777 + _n
generate double __hdfe1__ = -_n
label variable _ppmlhdfe_d "previous fixed effects"
format _ppmlhdfe_d %20.8f
label variable __hdfe1__ "previous individual effects"
sort x
tempfile original before_failure
save `original'
foreach failure in negative absorb vce empty nonconvergence publish {
    use `original', clear
    local opts absorb(g, savefe) d2
    local qualifier
    if "`failure'" == "negative" replace y = -1 in 1
    if "`failure'" == "absorb" local opts absorb(no_such_effect) d2
    if "`failure'" == "vce" local opts `opts' vce(no_such_vce)
    if "`failure'" == "empty" local qualifier if 0
    if "`failure'" == "nonconvergence" local opts `opts' irlsmaxiter(1)
    if "`failure'" == "publish" global CTOOLS_cppmlhdfe_fault publish
    unab names_before : _all
    local sort_before : sortedby
    save `before_failure', replace
    capture noisily cppmlhdfe y x `qualifier', `opts'
    local failed_rc = _rc
    macro drop CTOOLS_cppmlhdfe_fault
    assert `failed_rc' != 0
    if "`failure'" == "publish" assert `failed_rc' == 459
    cf _all using `before_failure', all
    unab names_after : _all
    local sort_after : sortedby
    assert "`names_before'" == "`names_after'"
    assert "`sort_before'" == "`sort_after'"
    assert "`: variable label _ppmlhdfe_d'" == "previous fixed effects"
    assert "`: format _ppmlhdfe_d'" == "%20.8f"
    assert "`: type _ppmlhdfe_d'" == "double"
    assert "`: variable label __hdfe1__'" == "previous individual effects"
    test_pass "failed `failure' preserves automatic PPML outputs"
}
use `original', clear
quietly cppmlhdfe y x, absorb(g, savefe) d2
assert "`e(d)'" == "_ppmlhdfe_d"
assert _ppmlhdfe_d != 777 + _n if e(sample)
quietly predict double fitted, mu
assert fitted > 0 & !missing(fitted) if e(sample)
quietly cppmlhdfe y x, absorb(g, savefe) d2
test_pass "successful reruns replace automatic PPML outputs"
* An interruption after posting (a Break during the display, simulated by
* the display fault) leaves the new e() with the new automatic outputs
quietly cppmlhdfe y x, absorb(g, savefe) d2
generate double first_d = _ppmlhdfe_d
global CTOOLS_cppmlhdfe_fault display
capture cppmlhdfe y x if _n > 20, absorb(g, savefe) d2
local display_rc = _rc
macro drop CTOOLS_cppmlhdfe_fault
quietly count if _ppmlhdfe_d != first_d & !missing(_ppmlhdfe_d)
local display_changed = r(N)
quietly count if !missing(_ppmlhdfe_d)
if `display_rc' == 1 & e(N) == 180 & `display_changed' == 180 & r(N) == 180 ///
    test_pass "interrupted display: new e() with the new automatic outputs"
else test_fail "interrupted display: new e() with the new automatic outputs" ///
    "rc=`display_rc' N=`=e(N)' changed=`display_changed'"
print_summary "cppmlhdfe output publication"
global CTOOLS_TEST_COMPLETE "checks"
