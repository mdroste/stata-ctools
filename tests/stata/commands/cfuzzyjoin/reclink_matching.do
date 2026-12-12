do "tests/stata/lib/validate_setup.do"
* link against reclink: required() with other master variables kept, debug()
* naming an existing file, and exact matches taken before reclink trims spaces
tempfile usingdata
clear
input long uid str20 name str10 st
1 "john smith" "NY"
2 "jon smyth" "NY"
3 "john smith" "CA"
end
quietly save `usingdata'
clear
input long mid str20 name str10 st
1 "john smithe" " NY"
end
gen byte scorex=7
preserve
quietly reclink name st using `usingdata', idmaster(mid) idusing(uid) gen(score) required(st)
scalar wantscore=score[1]
scalar wantuid=uid[1]
restore
capture noisily {
    quietly cfuzzyjoin link name st using `usingdata', idmaster(mid) idusing(uid) gen(score) required(st)
    assert score==wantscore & uid==wantuid & scorex==7
    drop uid score Uname Ust _merge
}
if _rc test_fail "required() matches reclink and keeps other master variables" "r(`=_rc')"
else test_pass "required() matches reclink and keeps other master variables"
capture cfuzzyjoin link name st using `usingdata', idmaster(mid) idusing(uid) gen(score) debug(`usingdata')
if _rc==602 test_pass "debug() naming an existing file: r(602)"
else test_fail "debug() naming an existing file: r(602)" "r(`=_rc')"
* The perfect-match merge must run before reclink's fuzzy macro trimming.
clear
input str12 name
"ab cd"
"abxcd"
end
gen uid=_n+4
quietly save `usingdata', replace
clear
input str12 name
"ab  cd"
" ab cd"
"ab_cd"
"abcd  "
end
replace name=subinstr(name,"_",char(9),.)
gen mid=_n
tempfile expected
preserve
quietly reclink name using `usingdata', idm(mid) idu(uid) gen(score) minscore(.1)
sort mid uid
quietly save `expected'
restore
capture noisily {
    quietly cfuzzyjoin link name using `usingdata', idm(mid) idu(uid) gen(score) minscore(.1)
    sort mid uid
    cf _all using `expected'
}
if _rc test_fail "exact matches come before reclink trims spaces" "r(`=_rc')"
else test_pass "exact matches come before reclink trims spaces"
print_summary "cfuzzyjoin reclink matching"
global CTOOLS_TEST_COMPLETE "checks"
