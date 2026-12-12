* A failed cpsmatch (a missing score, an empty sample, a failed score model,
* a failure after the plugin wrote its outputs) leaves the data, the
* previous outputs' labels and formats, the sort order and e() as they were.
do tests/stata/lib/validate_setup.do
clear
set seed 271201
set obs 100
gen byte treated=mod(_n,2)
gen double x=rnormal()
gen double score=.2+.6*runiform()
gen double y=3*treated+x+rnormal()
quietly cpsmatch treated, pscore(score) outcome(y)
label variable _weight "previous weights"
format _weight %20.8f
label define _treated 0 "old controls" 1 "old treated", replace
sort x
quietly regress y x
matrix previous_b=e(b)
gen byte previous_sample=e(sample)
tempfile original before
save `original'
foreach failure in missing qualifier model {
    use `original', clear
    quietly regress y x
    local call cpsmatch treated, pscore(score) outcome(y)
    if "`failure'"=="missing" replace score=.
    if "`failure'"=="qualifier" local call cpsmatch treated if 0, pscore(score) outcome(y)
    if "`failure'"=="model" {
        replace treated=1
        local call cpsmatch treated x, outcome(y)
    }
    * psmatch2's return code for the same failure
    preserve
    capture drop _*
    capture quietly psmatch2 `: subinstr local call "cpsmatch" ""'
    local ref_rc=_rc
    restore
    * psmatch2's score model replaced e()
    quietly regress y x
    unab names_before : _all
    local sort_before : sortedby
    save `before', replace
    capture noisily `call'
    local rc=_rc
    capture noisily {
        assert `ref_rc'!=0 & `rc'==`ref_rc'
        cf _all using `before', all
        unab names_after : _all
        assert "`names_before'"=="`names_after'"
        assert "`sort_before'"=="`: sortedby'"
        assert "`: variable label _weight'"=="previous weights"
        assert "`: format _weight'"=="%20.8f"
        assert "`: label _treated 0'"=="old controls"
        assert mreldif(e(b),previous_b)==0
        assert e(sample)==previous_sample
    }
    if _rc test_fail "cpsmatch rollback after a failure (`failure'): data, labels, format, sort and e() unchanged" "rc `rc' (psmatch2 `ref_rc'), r(`=_rc')"
    else test_pass "cpsmatch rollback after a failure (`failure'): data, labels, format, sort and e() unchanged"
}
* Force a failure after the matching plugin has written its outputs.
use `original', clear
quietly regress y x
save `before', replace
global CTOOLS_cpsmatch_fault publish
capture noisily cpsmatch treated, pscore(score) outcome(y)
local rc=_rc
macro drop CTOOLS_cpsmatch_fault
capture noisily {
    assert `rc'==459
    cf _all using `before', all
    assert mreldif(e(b),previous_b)==0
    assert e(sample)==previous_sample
    assert "`: variable label _weight'"=="previous weights"
    assert "`: label _treated 0'"=="old controls"
}
if _rc test_fail "cpsmatch rollback after a failure past the plugin's outputs: data, labels and e() unchanged" "rc `rc', r(`=_rc')"
else test_pass "cpsmatch rollback after a failure past the plugin's outputs: data, labels and e() unchanged"
* A subsequent successful call still replaces the old outputs.
use `original', clear
drop _*
quietly psmatch2 treated, pscore(score) outcome(y)
scalar expected=r(att)
use `original', clear
capture noisily {
    quietly cpsmatch treated, pscore(score) outcome(y)
    assert !missing(r(att))
    assert reldif(r(att),scalar(expected))<1e-10
}
if _rc test_fail "cpsmatch runs after rolled-back failures" "r(`=_rc')"
else test_pass "cpsmatch runs after rolled-back failures"
print_summary "cpsmatch_rollback"
global CTOOLS_TEST_COMPLETE "checks"
