* cfuzzyjoin duplicate best values
do tests/stata/lib/validate_setup.do
do tests/stata/lib/logged_output.do

capture noisily {
    foreach direction in 1 -1 {
        clear
        set obs 3
        gen uid = 10 + `direction' * _n
        gen str12 name = "John Smith"
        gen payload = uid + 100
        tempfile usingdata expected output
        save `usingdata'
        drop uid payload
        drop in 3
        gen id = _n
        local spec name using `usingdata', idm(id) idu(uid) gen(sc)
        preserve
        run_logged `output' : cfuzzyjoin link `spec'
        log_lines `output' "retaining all tied best matches"
        assert r(n) == 1
        assert _N == 6 & sc == 1 & _merge == 3
        isid id uid
        restore, preserve
        set sortseed 47
        quietly reclink `spec'
        save `expected'
        restore
        set sortseed 47
        quietly cfuzzyjoin link `spec' compat(reclink)
        assert _N == 3 & sc == 1 & _merge == 3
        cf _all using `expected'
    }
}
if _rc test_fail "all best pairs and reference pairing differ for repeated names" "r(`=_rc')"
else test_pass "all best pairs and reference pairing differ for repeated names"

capture noisily {
    clear
    set obs 2
    gen uid = _n
    gen str12 name = "John Smith"
    tempfile usingdata
    save `usingdata'
    rename uid id
    capture cfuzzyjoin link name using `usingdata', idm(id) idu(uid) gen(sc) debug(`usingdata') compat(reclink)
    assert _rc == 602 & c(k) == 2
}
if _rc test_fail "reference pairing retains the debug file collision guard" "r(`=_rc')"
else test_pass "reference pairing retains the debug file collision guard"


* group parts: one per by-group without first, 27 per by-group with first
capture noisily {
    clear
    set obs 3000
    gen long firm = ceil(_n/3)
    gen str8 name = cond(mod(_n,3)==0, "bcme", "acme") + string(mod(_n,2))
    gen long obs = _n
    bysort firm (obs): cfuzzyjoin group name, gen(g1) threshold(.5)
    bysort firm (obs): cfuzzyjoin group name, gen(g2) threshold(.5) first
    sort g1 obs
    by g1: assert firm == firm[1]
    sort g2 obs
    by g2: assert g1 == g1[1] & substr(name,1,1) == substr(name[1],1,1)
    quietly tab g1
    assert r(r) == 1000
    quietly tab g2
    assert r(r) == 2000
}
if _rc test_fail "group parts with many by-groups, with and without first" "r(`=_rc')"
else test_pass "group parts with many by-groups, with and without first"
print_summary "cfuzzyjoin duplicate best values"
global CTOOLS_TEST_COMPLETE "checks"
