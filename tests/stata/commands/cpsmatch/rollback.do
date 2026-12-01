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
    unab names_before : _all
    local sort_before : sortedby
    save `before', replace
    capture noisily `call'
    local rc=_rc
    assert `rc'!=0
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
* Force a failure after the matching plugin has written its outputs.
use `original', clear
quietly regress y x
save `before', replace
global CTOOLS_cpsmatch_fault publish
capture noisily cpsmatch treated, pscore(score) outcome(y)
local rc=_rc
macro drop CTOOLS_cpsmatch_fault
assert `rc'==459
cf _all using `before', all
assert mreldif(e(b),previous_b)==0
assert e(sample)==previous_sample
assert "`: variable label _weight'"=="previous weights"
assert "`: label _treated 0'"=="old controls"
* A subsequent successful call still replaces the old outputs.
use `original', clear
quietly cpsmatch treated, pscore(score) outcome(y)
assert !missing(r(att))
global CTOOLS_TEST_COMPLETE "asserts"
