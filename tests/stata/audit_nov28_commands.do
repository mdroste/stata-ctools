* Regressions for the November 28 audit. Assertions are fatal to the runner.
gettoken __case 0 : 0

if "`__case'" == "audit_nov28_sort" {
    clear all
    adopath ++ build
    local candidate : environment CTOOLS_TEST_PLUGIN_DIR
    if `"`candidate'"'!="" adopath ++ `"`candidate'"'
    set seed 281101
    set obs 250010
    gen strL key = string(mod(_n,4))
    gen double x = _n
    gen double y = 2*x
    gen double w = 0
    forvalues repeat=1/2 {
        cdistinct key, threads(2)
        assert r(ndistinct) == 4
        cinterpolate y x, by(key) gen(yi) threads(2)
        assert yi == y
        drop yi
        crangestat (mean) yr=y, interval(x 0 0) by(key) threads(2)
        assert yr == y
        drop yr
        cbsample, strata(key) weight(w) threads(2)
        quietly summarize w, meanonly
        assert r(sum) == _N
        cdestring key, gen(k) threads(2)
        assert k == real(key)
        drop k
        preserve
        csample 10, by(key) threads(2)
        assert inrange(_N,24999,25004)
        restore
    }
    capture csample 10 in 1/20, by(key)
    assert _rc == 190
    foreach opt in "threads(-3)" "stream(-5)" {
        capture csort x, `opt'
        assert _rc == 198
    }
    global CTOOLS_CASE_COMPLETE "audit_nov28_sort"
    exit
}

if "`__case'" == "audit_nov28_agg" {
    clear all
    adopath ++ build
    local candidate : environment CTOOLS_TEST_PLUGIN_DIR
    if `"`candidate'"'!="" adopath ++ `"`candidate'"'
    sysuse auto, clear
    local N = _N
    local K = c(k)
    capture ccollapse (mean) _cons=price, by(foreign)
    assert _rc != 0
    assert _N == `N' & c(k) == `K'
    assert price[1] == 4099
    clear
    set obs 6
    gen g = mod(_n,2)
    gen price = _n
    gen price2 = 1000*_n
    cegen a=mean(price*2), by(g)
    egen b=mean(price*2), by(g)
    assert a == b
    cegen int cr=rank(g)
    egen int er=rank(g)
    assert cr == er
    clear
    input byte g int x
    1 1
    1 2
    1 10
    1 20
    2 3
    2 4
    2 30
    2 41
    end
    gen w=1
    cwinsor x [aw=w], cuts(25 75) by(g)
    assert x[1] == 1.5 & x[4] == 15 & x[5] == 3.5 & x[8] == 35.5
    clear
    set obs 3000
    gen double x=_n
    _pctile x, p(33.3)
    scalar wanted=r(r1)
    cegen p=pctile(x), p(33.3)
    assert p == wanted
    cwinsor x, cuts(33.3 100)
    assert x[1] == wanted
    clear
    set obs 4
    gen byte g=1
    gen double x=123456791
    cwinsor x, by(g) gen(out)
    assert out == x
    * Staged output preserves orphan label bytes, without parsing source text.
    clear
    set obs 4
    gen byte g=mod(_n,2)
    gen double x=_n
    mata: st_vlmodify("unused_audit",-1,"literal "+char(36)+"USD "+char(96)+char(34)+"quoted"+char(34)+char(39)+char(10)+"line2")
    label define empty_orphan 1 ""
    label define empty_attached 0 "" 1 "one"
    label values g empty_attached
    mata: st_local("literal","literal "+char(36)+"USD "+char(96)+char(34)+"q"+char(34)+char(39))
    label define missing_label .a `"`macval(literal)'"'
    quietly ccollapse (mean) x, by(g)
    mata: st_vlload("empty_orphan",v=.,t=""); assert(rows(v)==1 & v[1]==1 & t[1]=="")
    mata: st_vlload("empty_attached",v=.,t=""); assert(rows(v)==2 & v[1]==0 & t[1]=="")
    mata: st_vlload("missing_label",v=.,t=""); assert(rows(v)==1 & v[1]==.a & t[1]==st_local("literal"))
    mata: assert(st_vlmap("unused_audit",-1)=="literal "+char(36)+"USD "+char(96)+char(34)+"quoted"+char(34)+char(39)+char(10)+"line2")
    global CTOOLS_CASE_COMPLETE "audit_nov28_agg"
    exit
}

if "`__case'" == "audit_nov28_psm" {
    clear all
    adopath ++ build
    local candidate : environment CTOOLS_TEST_PLUGIN_DIR
    if `"`candidate'"'!="" adopath ++ `"`candidate'"'
    set seed 281102
    set obs 400
    gen double x=rnormal()
    gen byte d=runiform()<invlogit(x)
    gen double y=x+rnormal()+d
    forvalues j=1/150 {
        gen double z`j'=y+`j'
    }
    quietly psmatch2 d, outcome(z150) mahalanobis(x)
    scalar expected=r(att)
    quietly cpsmatch d, outcome(z1-z150) mahalanobis(x) threads(1)
    assert reldif(r(att_z150),expected)<1e-10
    assert reldif(_z150,_z1+149)<1e-12 if _treated==1 & _support==1
    quietly cpsmatch d, outcome(z1-z150) mahalanobis(x) neighbor(150) threads(2)
    assert reldif(_z150,_z1+149)<1e-12 if _treated==1 & _support==1
    foreach method in kernel "llr kerneltype(normal)" {
        quietly cpsmatch d x, outcome(z1-z150) `method' threads(1)
        assert reldif(_z150,_z1+149)<1e-10 if _treated==1 & _support==1
    }
    gen byte _self_y_run1=42
    gen byte _s_y_keep=43
    quietly cpsmatch d x, outcome(y) ai(1) threads(1)
    assert _self_y_run1==42
    quietly cpsmatch d x, outcome(y) llr kerneltype(normal) threads(1)
    assert _s_y_keep==43
    quietly cpsmatch d x, outcome(y) kernel neighbor(0)
    global CTOOLS_CASE_COMPLETE "audit_nov28_psm"
    exit
}

if "`__case'" == "audit_nov28_binineq" {
    clear all
    adopath ++ build
    local candidate : environment CTOOLS_TEST_PLUGIN_DIR
    if `"`candidate'"'!="" adopath ++ `"`candidate'"'
    set seed 281103
    set obs 2000
    gen double c=1e8+rnormal()
    gen double c0=c-1e8
    gen double x=rnormal()+c0
    gen double y=x+3*c0+rnormal()
    quietly cbinscatter y x, controls(c0) nograph
    matrix expected=e(bindata)
    quietly cbinscatter y x, controls(c) nograph
    assert mreldif(expected,e(bindata))<1e-6
    clear
    set obs 30
    gen double x=_n
    gen double y=x
    gen double w=.1
    quietly cbinscatter y x [aw=w], nq(5) genxq(q) nograph
    forvalues j=1/5 {
        quietly count if q==`j'
        assert r(N)==6
    }
    crangestat (median) med=x [aw=w], interval(y . .)
    assert med==15.5
    clear
    set seed 281104
    set obs 50
    gen s=_n
    gen mu=10*runiform()
    expand 4
    bysort s: gen psu=_n
    expand 10
    gen double y=exp(mu/5+rnormal(0,.3))
    egen uid=group(s psu)
    quietly cineq y, stats(mean gini) cluster(psu) strata(s) reps(50) seed(1) noprint
    matrix repeated=r(se)
    quietly cineq y, stats(mean gini) cluster(uid) strata(s) reps(50) seed(1) noprint
    assert mreldif(repeated,r(se))<1e-12
    assert repeated[1,1]>0 & repeated[1,2]>0
    capture cineq y, stats(q(1/4) q(1/5)) noprint
    assert _rc==198
    global CTOOLS_CASE_COMPLETE "audit_nov28_binineq"
    exit
}

if "`__case'" == "audit_nov28_strings" {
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
    global CTOOLS_CASE_COMPLETE "audit_nov28_strings"
    exit
}

if "`__case'" == "audit_nov28_joins" {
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
    global CTOOLS_CASE_COMPLETE "audit_nov28_joins"
    exit
}

display as error "unknown audit case: `__case'"
exit 198
