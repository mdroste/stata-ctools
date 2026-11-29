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
    global CTOOLS_TEST_COMPLETE "asserts"
