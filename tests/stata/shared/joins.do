    clear all
    adopath ++ build
    local candidate : environment CTOOLS_TEST_PLUGIN_DIR
    if `"`candidate'"'!="" adopath ++ `"`candidate'"'
    tempfile usingdata
    set obs 2
    gen id=_n
    gen byte q=1
    mata: st_vlmodify("qlabel",1,"income in "+char(36)+"USD"+char(10)+"line two")
    label define qlabel 0 "", add
    label values q qlabel
    quietly save `usingdata'
    clear
    set obs 2
    gen id=_n
    cmerge 1:1 id using `usingdata', nogenerate
    mata: assert(st_vlmap("qlabel",1)=="income in "+char(36)+"USD"+char(10)+"line two")
    mata: st_vlload("qlabel",v=.,t=""); assert(rows(v)==2 & v[1]==0 & t[1]=="")
    clear
    set seed 281105
    set obs 30000
    gen id=ceil(_n/3000)
    bysort id: gen t=_n
    drop if mod(t,10)==0
    gen double y=runiform()
    tsset id t
    quietly regress y t
    quietly count if e(sample)
    local oldsample=r(N)
    ctsfill
    quietly count if e(sample)
    assert r(N)==`oldsample'
    clear
    input id j x
    1 1 10
    1 2 20
    end
    capture creshape wide x, i(id) j(j 3 4)
    assert _rc==2000
    assert _N==2 & x[1]==10 & x[2]==20
    global CTOOLS_TEST_COMPLETE "asserts"
