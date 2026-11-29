    clear all
    adopath ++ build
    local candidate : environment CTOOLS_TEST_PLUGIN_DIR
    if `"`candidate'"'!="" adopath ++ `"`candidate'"'
    input str3 s
    "Yes"
    "No"
    end
    label define yn -9 "Refused" -8 "Unknown"
    label define yn2 -9 "Refused" -8 "Unknown"
    encode s, gen(expected) label(yn)
    cencode s, gen(actual) label(yn2)
    assert actual==expected
    capture cencode s, gen(bad) label(nonexistent) noextend
    assert _rc==459
    cdestring actual, replace
    assert _cdestring_n_converted==0 & _cdestring_n_failed==0
    clear
    set obs 3
    gen strL s=cond(_n==3,"bad",string(_n))
    cdestring s, gen(x) force
    assert _cdestring_n_converted==2 & _cdestring_n_failed==1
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
    quietly cfuzzyjoin link name st using `usingdata', idmaster(mid) idusing(uid) gen(score) required(st)
    assert score==wantscore & uid==wantuid & scorex==7
    drop uid score Uname Ust _merge
    capture cfuzzyjoin link name st using `usingdata', idmaster(mid) idusing(uid) gen(score) debug(`usingdata')
    assert _rc==602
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
    quietly cfuzzyjoin link name using `usingdata', idm(mid) idu(uid) gen(score) minscore(.1)
    sort mid uid
    cf _all using `expected'
    global CTOOLS_TEST_COMPLETE "asserts"
