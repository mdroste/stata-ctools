do tests/stata/lib/validate_setup.do
set seed 15213


capture noisily {
    foreach n in 244 2045 65535 {
        clear
        set obs 4
        gen strL key = "a"*`n'+cond(_n<3,"é","ö")
        cfuzzyjoin group key, gen(g) threshold(.000001) longtext
        assert g[1]==g[2] & g[1]!=g[3] & g[3]==g[4]
        assert strlen(key)==`n'+2
    }
}
if _rc test_fail "group uses bytes after 244, 2045 and 65535" "r(`=_rc')"
else test_pass "group uses bytes after 244, 2045 and 65535"

capture noisily {
    foreach n in 2044 2045 65537 {
        clear
        set obs 2
        gen uid = _n
        gen strL key = "k"*`n'+string(_n)
        * Enough unequal suffix bytes to distinguish the score from 1 in float.
        local tail = ceil(`n'/50)
        gen strL text = "a"*`n'+"z"*`tail'
        gen strL note = "π"*`n'
        tempfile usingdata
        save `usingdata'
        drop note
        rename uid mid
        replace text = "a"*`n'+"x"*`tail'
        cfuzzyjoin link key text using `usingdata', idm(mid) idu(uid) gen(sc) required(key) minscore(.1)
        assert _N==2 & uid==mid & sc>.95 & sc<1
        assert Ukey==key & Utext=="a"*`n'+"z"*`tail' & note=="π"*`n'
    }
}
if _rc test_fail "wide bigram counts, long exact blocking keys and strL payload" "r(`=_rc')"
else test_pass "wide bigram counts, long exact blocking keys and strL payload"

capture noisily {
    clear
    set obs 2
    gen strL key = "b"*2100
    mata: st_sstore(2,"key","a"+char(0)+"b")
    capture cfuzzyjoin group key, gen(g) threshold(.1) longtext
    assert _rc != 0
    confirm new variable g
    assert strlen(key[1])==2100
}
if _rc test_fail "binary values fail without replacing an existing string column" "r(`=_rc')"
else test_pass "binary values fail without replacing an existing string column"

capture noisily {
    clear
    set obs 2
    generate uid = _n
    generate float x = .1
    generate str20 a = cond(_n==1, `"A"B"', "other")
    generate str4 blank = ""
    tempfile u
    save `u'
    rename uid mid
    capture cfuzzyjoin link a x using `u', idm(mid) idu(uid) gen(s) wnomatch(bad 1)
    assert _rc==198
    confirm new variable s
    preserve
    quietly cfuzzyjoin link a x using `u', idm(mid) idu(uid) gen(s) minscore(.99)
    assert _N==2 & s==1 & mid==uid
    restore
    replace a="third"
    quietly cfuzzyjoin link a x blank using `u', idm(mid) idu(uid) gen(s) orblock(blank) minscore(.99)
    assert _N==2 & missing(uid)
}
if _rc test_fail "link handles embedded quotes, numeric equality and missing blocks" "r(`=_rc')"
else test_pass "link handles embedded quotes, numeric equality and missing blocks"

* link with string ids has no numeric column for the strL stand-in
capture noisily {
    clear
    set obs 2
    gen str3 uid = "u" + string(_n)
    gen strL name = "a"*3000 + string(_n)
    tempfile usingdata
    save `usingdata'
    rename uid mid
    cfuzzyjoin link name using `usingdata', idmaster(mid) idusing(uid) gen(s)
    assert _N==2 & mid==uid & s==1
    assert Uname==name & strlen(name)==3001
}
if _rc test_fail "link with string ids reads strL text over 2045 bytes" "r(`=_rc')"
else test_pass "link with string ids reads strL text over 2045 bytes"

print_summary "long grouping and linkage"
global CTOOLS_TEST_COMPLETE "checks"
