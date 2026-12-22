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

* string idusing: reclink's sort by idusing puts the unmatched masters first
capture noisily {
    clear
    input str3 uid str20 name
    "u1" "john smith"
    "u2" "mary jones"
    "u3" "peter brown"
    end
    tempfile u9
    save `u9'
    clear
    input mid str20 name
    1 "zzzz qqqq"
    2 "john smyth"
    3 "xxxx yyyy"
    4 "mary jonas"
    end
    tempfile m9
    save `m9'
    quietly reclink name using `u9', idmaster(mid) idusing(uid) gen(s)
    assert uid[1] == "" & uid[2] == "" & uid[3] == "u1" & uid[4] == "u2"
    use `m9', clear
    quietly cfuzzyjoin link name using `u9', idmaster(mid) idusing(uid) gen(s)
    assert mid[1] == 1 & mid[2] == 3 & mid[3] == 2 & mid[4] == 4
    assert uid[1] == "" & uid[2] == "" & uid[3] == "u1" & uid[4] == "u2"
}
if _rc test_fail "string idusing lists unmatched masters first, as reclink" "r(`=_rc')"
else test_pass "string idusing lists unmatched masters first, as reclink"

* more than 64 matching variables: a message before the plugin is called
capture noisily {
    clear
    set obs 2
    gen id = _n
    forvalues j = 1/65 {
        gen str1 v`j' = "a"
    }
    tempfile u65
    save `u65'
    rename id mid
    capture noisily cfuzzyjoin link v1-v65 using `u65', idm(mid) idu(id) gen(s)
    assert _rc == 103
    confirm new variable s
}
if _rc test_fail "link rejects more than 64 matching variables with a message" "r(`=_rc')"
else test_pass "link rejects more than 64 matching variables with a message"
print_summary "cfuzzyjoin reclink matching"
global CTOOLS_TEST_COMPLETE "checks"
