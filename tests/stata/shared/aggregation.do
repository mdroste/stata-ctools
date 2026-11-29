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
    global CTOOLS_TEST_COMPLETE "asserts"
