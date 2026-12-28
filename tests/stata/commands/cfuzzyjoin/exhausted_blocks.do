do "tests/stata/lib/validate_setup.do"

tempfile usingdata
* Both exact masters consume the same combination. Its two using records
* expand both masters, leaving no candidates for the third master.
clear
set obs 2
gen uid = 3 - _n
gen str8 name = "smith"
gen str2 region = "CA"
quietly save `usingdata', replace
drop uid
set obs 3
replace name = "smyth" in 3
replace region = "CA" in 3
gen mid = _n
capture noisily {
    quietly cfuzzyjoin link name region using `usingdata', idm(mid) idu(uid) gen(score) required(region)
    assert r(perfect) == 2 & r(unmatched) == 1 & _N == 5
    assert mid == mod(_n - 1, 2) + 1 & uid == ceil(_n/2) & score == 1 in 1/4
    assert mid == 3 & missing(uid) in 5
}
if _rc test_fail "exact ties exhaust the using combinations" "r(`=_rc')"
else test_pass "exact ties exhaust the using combinations"

print_summary "cfuzzyjoin exhausted blocks"
global CTOOLS_TEST_COMPLETE "checks"
