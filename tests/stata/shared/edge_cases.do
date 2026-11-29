    clear all
    adopath ++ build
    local candidate : environment CTOOLS_TEST_PLUGIN_DIR
    if `"`candidate'"'!="" adopath ++ `"`candidate'"'
    tempfile usingdata
    set obs 2
    gen uid=_n
    gen str20 name="john smith"
    gen byte q=1
    mata: st_vlmodify("qlabel",1,"income in "+char(36)+"USD"+char(10)+"line two")
    label define qlabel 0 "", add
    label values q qlabel
    quietly save `usingdata'
    clear
    set obs 1
    gen mid=_n
    gen str20 name="john smith"
    quietly cfuzzyjoin link name using `usingdata', idmaster(mid) idusing(uid) gen(score)
    mata: assert(st_vlmap("qlabel",1)=="income in "+char(36)+"USD"+char(10)+"line two")
    mata: st_vlload("qlabel",v=.,t=""); assert(rows(v)==2 & v[1]==0 & t[1]=="")
    clear
    set obs 1
    gen uid=_n
    gen strL name="a"*3200
    quietly save `usingdata', replace
    rename uid mid
    capture noisily cfuzzyjoin match mid name using `usingdata', idu(uid) txtu(name)
    assert _rc!=0
    assert strlen(name)==3200 & _N==1
    clear
    set obs 2
    gen str5 s=""
    capture csplit s, gen(part)
    assert _rc==2000
    replace s="abc"
    capture csplit s if 0, gen(part)
    assert _rc==2000
    * AGG-06: deterministic tolerance is explicit at mixed decimal boundaries.
    clear
    input double(x w)
    1 .1
    2 .3
    3 .1
    4 .3
    end
    quietly ccollapse (p50) x [aw=w]
    assert x==2.5
    * AGG-07: expressions with observation subscripts evaluate within group.
    clear
    input byte(g x)
    1 10
    1 20
    2 30
    2 40
    end
    cegen double result=median(x[_n-1]), by(g)
    assert result==10 if g==1
    assert result==30 if g==2
    * Long geonear metadata: native deliberately drops unrelated value labels.
    clear
    set obs 2
    gen uid=_n
    gen double lat=0
    gen double lon=_n
    label define neighbor_label 1 "near one" 2 "near two"
    label values uid neighbor_label
    quietly save `usingdata', replace
    rename uid mid
    label define base_label 1 "base one" 2 "base two"
    label values mid base_label
    gen byte payload=1
    label define other_label 1 "unretained payload"
    label values payload other_label
    label define orphan_label 1 "unattached"
    label data "geo master label"
    char _dta[source] "geo master source"
    notes: geo master note
    preserve
    quietly geonear mid lat lon using `usingdata', neighbors(uid lat lon) long nearcount(1)
    quietly label dir
    local expected_labels `r(names)'
    local expected_data : data label
    local expected_note : char _dta[note1]
    local expected_char : char _dta[source]
    restore
    quietly cgeonear mid lat lon using `usingdata', neighbors(uid lat lon) long nearcount(1)
    quietly label dir
    assert "`r(names)'"=="`expected_labels'"
    assert `"`: data label'"'==`"`expected_data'"'
    assert `"`: char _dta[note1]'"'==`"`expected_note'"'
    assert `"`: char _dta[source]'"'==`"`expected_char'"'
    global CTOOLS_TEST_COMPLETE "asserts"
