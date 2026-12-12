* cgeonear tie, convergence and collision diagnostics
do "tests/stata/lib/validate_setup.do"

capture noisily {
    clear
    input long nid double(lat lon)
    20 0 1
    10 0 -1
    30 0 179.9
    end
    tempfile u
    save `u'
    foreach form in wide long {
        foreach n in 1 3 {
            clear
            set obs 2
            gen id=1
            gen lat=0
            gen lon=0
            local opts = cond(`n'==1, "", "ellipsoid")
            cgeonear id lat lon using `u', n(nid lat lon) `form' near(`n') `opts' verbose
            assert r(tied_bases)==(`n'==1) & r(failed_pairs)==(`n'==3)
            if `n'==1 assert nid==10
            else if "`form'"=="wide" assert nid1==10 & nid2==20 & nid3==30 & missing(km_to_nid3)
            else assert nid==10*_n & missing(km_to_nid)==(_n==3)
        }
    }
}
if _rc test_fail "a split tie is counted once per distinct base and selected failures rank last" "r(`=_rc')"
else test_pass "a split tie is counted once per distinct base and selected failures rank last"

capture noisily {
    clear
    set obs 2
    gen id=_n
    gen lat=0
    gen lon=0
    gen str6 nid="old"
    label var nid "Existing identifier"
    tempfile notice
    log using `notice', text name(collision)
    noisily cgeonear id lat lon using `u', n(nid lat lon)
    assert "`r(skipped)'"=="nid"
    log close collision
    assert strpos(fileread("`notice'"),"kept existing master values in nid")>0
    assert nid=="old" & "`: variable label nid'"=="Existing identifier"
    assert km_to_nid>0 & !missing(km_to_nid)
    replace km_to_nid=-2
    cgeonear id lat lon using `u', n(nid lat lon)
    assert "`r(skipped)'"=="nid km_to_nid"
    assert nid=="old" & km_to_nid==-2
}
if _rc test_fail "wide collisions report retained master names and leave their contents intact" "r(`=_rc')"
else test_pass "wide collisions report retained master names and leave their contents intact"

print_summary "cgeonear tie, convergence and collision diagnostics"
global CTOOLS_TEST_COMPLETE "checks"
