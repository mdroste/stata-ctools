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
    global CTOOLS_TEST_COMPLETE "asserts"
