* weight() inside a quoted if condition stays data, not an option.
version 16
do "tests/stata/lib/validate_setup.do"
set seed 9854

clear
set obs 6
gen str30 s=cond(_n<=3,"weight(w)","other")
gen w=42
capture noisily {
    cbsample if s=="weight(w)"
    assert _N==3 & w==42 & s=="weight(w)"
}
if _rc test_fail "cbsample reads weight(w) in a quoted if condition as data" "r(`=_rc')"
else test_pass "cbsample reads weight(w) in a quoted if condition as data"
capture noisily {
    cbsample, weight(w)
    quietly summarize w
    assert r(sum)==3
}
if _rc test_fail "cbsample, weight() then stores counts that sum to _N" "r(`=_rc')"
else test_pass "cbsample, weight() then stores counts that sum to _N"

print_summary "cbsample quoted weight condition"
global CTOOLS_TEST_COMPLETE "checks"
