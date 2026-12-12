do "tests/stata/lib/validate_setup.do"
* The counts cdestring leaves: a numeric source converts nothing; a strL source
* with force counts what it converted and what it could not
input str3 s
"Yes"
"No"
end
label define yn2 -9 "Refused" -8 "Unknown"
encode s, gen(actual) label(yn2)
capture noisily {
    cdestring actual, replace
    assert _cdestring_n_converted==0 & _cdestring_n_failed==0
}
if _rc test_fail "numeric source: nothing converted, nothing failed" "r(`=_rc')"
else test_pass "numeric source: nothing converted, nothing failed"
clear
set obs 3
gen strL s=cond(_n==3,"bad",string(_n))
capture noisily {
    cdestring s, gen(x) force
    assert _cdestring_n_converted==2 & _cdestring_n_failed==1
}
if _rc test_fail "strL source with force: 2 converted, 1 failed" "r(`=_rc')"
else test_pass "strL source with force: 2 converted, 1 failed"
print_summary "cdestring result scalars"
global CTOOLS_TEST_COMPLETE "checks"
