do "tests/stata/lib/validate_setup.do"
* ctsfill leaves the last model's e(sample) as it was
set seed 281105
clear
set obs 30000
gen id=ceil(_n/3000)
bysort id: gen t=_n
drop if mod(t,10)==0
gen double y=runiform()
tsset id t
quietly regress y t
quietly count if e(sample)
local oldsample=r(N)
capture noisily {
    ctsfill
    quietly count if e(sample)
    assert r(N)==`oldsample'
}
if _rc test_fail "ctsfill keeps e(sample)" "r(`=_rc')"
else test_pass "ctsfill keeps e(sample)"
print_summary "ctsfill e(sample)"
global CTOOLS_TEST_COMPLETE "checks"
