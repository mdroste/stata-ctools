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
    global CTOOLS_TEST_COMPLETE "asserts"
