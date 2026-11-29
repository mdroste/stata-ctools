gettoken __case 0 : 0

if "`__case'" == "audit_nov28_metadata" {
    clear all
    adopath ++ build
    local candidate : environment CTOOLS_TEST_PLUGIN_DIR
    if `"`candidate'"'!="" adopath ++ `"`candidate'"'
    tempfile usingdata master expected
    set obs 3
    gen byte id=_n
    gen byte x=_n
    char id[source] "using key characteristic"
    char x[source] "using shared characteristic"
    notes id: using key note
    notes x: using shared note
    label variable x "using variable label"
    label define xl 1 "one" 2 "two" 3 "three"
    label values x xl
    quietly save `usingdata'
    clear
    set obs 3
    gen byte id=_n
    gen byte x=.
    label variable x "master label"
    quietly save `master'
    quietly merge 1:1 id using `usingdata', update nogenerate
    local vlabel : variable label x
    local value : value label x
    local keychar : char id[source]
    local sharedchar : char x[source]
    local keynote : char id[note1]
    local sharednote : char x[note1]
    quietly use `master', clear
    quietly cmerge 1:1 id using `usingdata', update nogenerate
    assert `"`: variable label x'"'==`"`vlabel'"'
    assert `"`: value label x'"'==`"`value'"'
    assert `"`: char id[source]'"'==`"`keychar'"'
    assert `"`: char x[source]'"'==`"`sharedchar'"'
    assert `"`: char id[note1]'"'==`"`keynote'"'
    assert `"`: char x[note1]'"'==`"`sharednote'"'
    clear
    set obs 2
    gen byte id=_n
    gen double t=_n
    char id[source] "range using key"
    notes id: range using note
    quietly save `usingdata', replace
    clear
    set obs 2
    gen byte id=_n
    gen double t=_n
    quietly crangejoin t 0 0 using `usingdata', by(id)
    assert `"`: char id[source]'"'=="range using key"
    assert strpos(`"`: char id[note1]'"',"range using note")>0
    clear
    set obs 2
    forvalues j=1/33 {
        gen k`j'=_n
    }
    quietly save `usingdata', replace
    quietly cmerge 1:1 k1-k33 using `usingdata'
    assert _merge==3
    * Native fallback must not create an unused _merge value label.
    clear
    set obs 0
    gen byte id=.
    quietly save `usingdata', replace
    clear
    set obs 2
    gen byte id=3-_n
    quietly cmerge 1:1 id using `usingdata', nogenerate
    assert r(N_1)==2 & r(N_2)==0 & r(N_3)==0
    mata: assert(!st_vlexists("_merge"))
    clear
    set obs 0
    gen byte id=.
    preserve
    capture merge 1:1 id using `usingdata', sorted nogenerate
    local expectedrc=_rc
    restore
    capture cmerge 1:1 id using `usingdata', sorted nogenerate
    assert _rc==`expectedrc' 
    * Empty using assert() leaves the same sorted master as native merge.
    set obs 2
    replace id=3-_n
    capture cmerge 1:1 id using `usingdata', assert(match)
    assert _rc==9
    assert id==_n
    clear
    set obs 2
    gen str1 id=char(64+_n)
    capture cmerge 1:1 id using `usingdata'
    assert _rc==106
    * update fills missing labels, while existing master labels take precedence.
    clear
    set obs 2
    gen byte id=_n
    gen byte x=_n
    label var x "using variable label"
    label define xl 1 "one" 2 "two"
    label values x xl
    mata: st_local("dlabel","income "+char(36)+"USD")
    label data `"`macval(dlabel)'"' 
    quietly save `usingdata', replace
    clear
    set obs 2
    gen byte id=_n
    gen byte x=.
    mata: st_local("dlabel","master "+char(36)+"USD")
    label data `"`macval(dlabel)'"' 
    quietly cmerge 1:1 id using `usingdata', update tempdta nogenerate
    assert "`: variable label x'"=="using variable label"
    assert "`: value label x'"=="xl"
    local dlabel : data label
    mata: assert(st_local("dlabel")=="master "+char(36)+"USD")
    global CTOOLS_CASE_COMPLETE "audit_nov28_metadata"
    exit
}

if "`__case'" == "audit_nov28_rollback" {
    clear all
    adopath ++ build
    local candidate : environment CTOOLS_TEST_PLUGIN_DIR
    if `"`candidate'"'!="" adopath ++ `"`candidate'"'
    tempfile usingdata master good
    set obs 4
    gen byte g=ceil(_n/2)
    gen strL payload="using"+string(_n)
    quietly save `usingdata'
    clear
    set obs 2
    gen byte g=_n
    gen strL original="master"+string(_n)
    quietly save `master'
    quietly cjoinby g using `usingdata'
    quietly save `good'
    quietly use `master', clear
    global CTOOLS_cjoinby_fault committed
    capture cjoinby g using `usingdata'
    local rc=_rc
    global CTOOLS_cjoinby_fault
    assert `rc'==1
    cf _all using `good'
    clear
    set obs 2
    gen byte g=_n
    gen double t=_n
    gen strL payload="using"+string(_n)
    quietly save `usingdata', replace
    clear
    set obs 2
    gen byte g=_n
    gen double t=_n
    gen strL original="master"+string(_n)
    quietly save `master', replace
    quietly crangejoin t 0 0 using `usingdata', by(g)
    quietly save `good', replace
    quietly use `master', clear
    global CTOOLS_crangejoin_fault committed
    capture crangejoin t 0 0 using `usingdata', by(g)
    local rc=_rc
    global CTOOLS_crangejoin_fault
    assert `rc'==1
    cf _all using `good'
    clear
    set seed 281106
    set obs 100
    gen id=ceil(_n/2)
    gen j=mod(_n,2)+1
    gen double x=rnormal()
    quietly regress x j
    local N=e(N)
    global CTOOLS_creshape_fault schema
    capture creshape wide x, i(id) j(j)
    local rc=_rc
    global CTOOLS_creshape_fault
    assert `rc'==1
    quietly count if e(sample)
    assert r(N)==`N'
    assert _N==100
    clear
    set obs 10
    gen id=1
    gen t=2*_n
    tsset id t
    local before : sortedby
    global CTOOLS_ctsfill_route stage
    global CTOOLS_ctsfill_fault grow
    capture ctsfill
    local rc=_rc
    global CTOOLS_ctsfill_route
    global CTOOLS_ctsfill_fault
    assert `rc'==909
    assert `"`: sortedby'"'==`"`before'"'
    assert _N==10 & t==2*_n
    sysuse auto, clear
    global CTOOLS_ccollapse_fault computed
    capture ccollapse (mean) price, by(foreign)
    local rc=_rc
    global CTOOLS_ccollapse_fault
    assert `rc'==1
    assert _N==74 & price[1]==4099
    ccollapse (mean) price, by(foreign)
    assert _N==2
    clear
    set obs 2
    gen uid=_n
    gen lat=_n
    gen lon=_n
    quietly save `usingdata', replace
    rename uid id
    global CTOOLS_cgeonear_fault outputs
    capture cgeonear id lat lon using `usingdata', neighbors(uid lat lon) long nearcount(1)
    local rc=_rc
    global CTOOLS_cgeonear_fault
    assert `rc'==909
    assert _N==2 & id==_n & lat==_n & lon==_n
    clear
    set obs 2
    gen double g=_n
    gen double t=_n
    quietly save `usingdata', replace
    clear
    set obs 2
    gen byte g=_n
    gen double t=_n
    global CTOOLS_crangejoin_fault widen
    capture crangejoin t 0 0 using `usingdata', by(g)
    local rc=_rc
    global CTOOLS_crangejoin_fault
    assert `rc'==1
    assert "`: type g'"=="byte"
    assert _N==2 & g==_n & t==_n
    clear
    set obs 3
    gen byte g=_n
    gen double x=_n
    global CTOOLS_ccollapse_fault outputs
    capture ccollapse (mean) x, by(g)
    local rc=_rc
    global CTOOLS_ccollapse_fault
    assert `rc'==909
    assert _N==3 & g==_n & x==_n
    global CTOOLS_CASE_COMPLETE "audit_nov28_rollback"
    exit
}

if "`__case'" == "audit_nov28_output" {
    clear all
    adopath ++ build
    local candidate : environment CTOOLS_TEST_PLUGIN_DIR
    if `"`candidate'"'!="" adopath ++ `"`candidate'"'
    tempfile logfile usingdata
    set obs 40
    gen double x=_n
    gen double y=x*x
    gen byte qty=42
    capture cbinscatter y x, genxq(q) badgraphoption
    assert _rc!=0
    confirm variable qty, exact
    capture confirm variable q, exact
    assert _rc==111
    local matrices : all matrices "__cbinscatter_*"
    assert "`matrices'"==""
    quietly cbinscatter y x, genxq(q) nograph
    clear
    set obs 4
    gen double income=_n
    gen str40 g=""
    mata: st_sstore(.,"g",J(4,1,"literal"+char(36)+"AUDIT_LITERAL"))
    global AUDIT_LITERAL EXPANDED
    log using `logfile', text replace name(auditliteral)
    cineq income, by(g) stats(mean)
    log close auditliteral
    tempname captured
    scalar `captured'=fileread("`logfile'")
    mata: assert(strpos(st_strscalar(st_local("captured")),"literal"+char(36)+"AUDIT_LITERAL")>0)
    mata: assert(strpos(st_strscalar(st_local("captured")),"literalEXPANDED")==0)
    global AUDIT_LITERAL
    clear
    set obs 3
    gen str3 s=""
    cencode s, gen(empty)
    decode empty, gen(text)
    assert text==""
    replace s=string(_n)
    cencode s if _n==1, replace
    assert s==1 in 1
    assert missing(s) in 2/3
    label define digits 1 "one"
    label values s digits
    cdecode s if _n==1, replace
    assert s=="one" in 1
    assert s=="" in 2/3
    replace s=string(_n)
    cdestring s if _n==1, replace
    assert s==1 in 1
    assert missing(s) in 2/3
    capture ctools, update verbose
    assert _rc==198
    capture ctools, update threads(2)
    assert _rc==198
    global CTOOLS_CASE_COMPLETE "audit_nov28_output"
    exit
}

if "`__case'" == "audit_nov28_psm_dimensions" {
    clear all
    adopath ++ build
    local candidate : environment CTOOLS_TEST_PLUGIN_DIR
    if `"`candidate'"'!="" adopath ++ `"`candidate'"'
    set seed 281107
    set obs 1000
    gen byte d=mod(_n,2)
    gen double y=d+rnormal()
    forvalues j=1/129 {
        gen double x`j'=rnormal()
    }
    quietly psmatch2 d, outcome(y) mahalanobis(x1-x65)
    scalar expected=r(att)
    quietly cpsmatch d, outcome(y) mahalanobis(x1-x65) threads(2)
    assert reldif(r(att),expected)<1e-10
    quietly cpsmatch d x1-x129, outcome(y) ai(1) threads(2)
    assert r(att)<. & r(seatt)<.
    global CTOOLS_CASE_COMPLETE "audit_nov28_psm_dimensions"
    exit
}



if "`__case'" == "audit_nov28_minor" {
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
    global CTOOLS_CASE_COMPLETE "audit_nov28_minor"
    exit
}


display as error "unknown audit edge case: `__case'"
exit 198
