do tests/stata/lib/validate_setup.do
set seed 15213
do tests/stata/lib/logged_output.do

capture noisily {
    clear
    set obs 6
    gen str24 text = cond(_n==1,"",cond(_n==2," NY ",cond(_n<=4,"NY","NJ")))
    gen byte g = 1 + (_n>4)
    sort g
    by g: strgroup text, gen(a) threshold(.25) first
    by g: cfuzzyjoin group text, gen(b) threshold(.25) first compat(strgroup)
    assert missing(a)==missing(b)
    forvalues i=1/6 {
        assert (a==a[`i'])==(b==b[`i']) if g==g[`i']
    }
    cfuzzyjoin group text, gen(c) threshold(.25)
    assert c[2]==c[3]
    cfuzzyjoin group text, gen(d) threshold(.25) noclean
    assert d[2]!=d[3]
}
if _rc test_fail "strgroup legacy treatment of spaces, blanks and first-letter partitions" "r(`=_rc')"
else test_pass "strgroup legacy treatment of spaces, blanks and first-letter partitions"

capture noisily {
    clear
    set obs 60
    gen str20 a = "bridge"+string(_n)
    gen str20 b = a
    tempfile log
    run_logged `log' : cfuzzyjoin match a b, gen(sc) time flag(20) keepmata compat(matchit)
    assert sc==1
    mata: assert(FLAG==20)
    mata: assert(findexternal("similfunc_p")==NULL)
    mata: assert(findexternal("scorefunc_p")==NULL)
    capture cfuzzyjoin match a b, gen(oops) score(missing_callback)
    assert _rc==3499
    mata: assert(findexternal("similfunc_p")==NULL)
    mata: scorefunc_p = 37
    cfuzzyjoin match a b, gen(repeated) compat(matchit)
    mata: assert(scorefunc_p==37)
    mata: mata drop scorefunc_p
    log_lines `log' "20%"
    assert r(n)>=1
}
if _rc test_fail "matchit progress and retained Mata state" "r(`=_rc')"
else test_pass "matchit progress and retained Mata state"

capture noisily {
    clear
    set obs 1
    gen str2 grams = "ab"
    gen freq = 2
    tempfile weights u
    save `weights'
    clear
    set obs 1
    gen uid=11
    gen str8 utext="abc"
    save `u'
    rename uid id
    rename utext text
    local spec id text using `u', idu(uid) txtu(utext) weights(simple) wgtfile(`weights') override
    quietly datasignature
    local sig "`r(datasignature)'"
    capture noisily cfuzzyjoin match `spec' strictweights
    assert _rc!=0
    quietly datasignature
    assert "`r(datasignature)'"=="`sig'"
    cfuzzyjoin match `spec' gen(id)
    assert r(N_imputed)==1
    assert id==11 & text=="abc" & utext==text
    assert c(k)==5
}
if _rc test_fail "missing gram frequency policy and collision-safe output" "r(`=_rc')"
else test_pass "missing gram frequency policy and collision-safe output"

print_summary "matching controls"
global CTOOLS_TEST_COMPLETE "checks"
