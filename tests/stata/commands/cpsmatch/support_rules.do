* cpsmatch treatment and support rules
do "tests/stata/lib/validate_setup.do"

capture noisily {
    clear
    set obs 110
    gen int id = _n
    gen byte t = mod(_n,2)
    replace t=-1 in 2
    replace t=2 in 3
    gen double p = _n/120
    gen double y = p*2+t
    gen double _weight = 42
    foreach mode in "" "compat(psmatch2)" {
        capture cpsmatch t, pscore(p) outcome(y) strict `mode'
        assert _rc == 459
        assert _weight == 42 & _n == id
        confirm new variable _pscore
    }
    quietly cpsmatch t if id>3, pscore(p) outcome(y) strict
    assert missing(_treated) if id<=3
}
if _rc test_fail "strict refuses nonbinary codes before replacing any data and respects qualifiers" "r(`=_rc')"
else test_pass "strict refuses nonbinary codes before replacing any data and respects qualifiers"

capture noisily {
    replace p=0 in 4
    replace p=1 in 5
    replace p=. in 6
    foreach option in "common ate" "trim(10)" {
        cpsmatch t, pscore(p) outcome(y) odds verbose `option'
        assert r(n_undefined_odds)==2 & r(n_missing_score)==1
        assert r(n_negative_treatment)==1 & r(n_other_treatment)==1
        assert missing(_treated) & missing(_support) if inrange(id,4,6)
        assert _treated==t if inlist(id,2,3)
    }
}
if _rc test_fail "odds reporting separates missing scores, invalid odds and unsupported codes" "r(`=_rc')"
else test_pass "odds reporting separates missing scores, invalid odds and unsupported codes"

capture noisily {
    tempfile source original
    keep id t p y
    save `source'
    foreach opts in "common ate" "odds common" "trim(10)" {
        use `source', clear
        set seed 4523
        set sortseed 6135
        quietly psmatch2 t, pscore(p) outcome(y) `opts'
        sort id
        keep id _treated _support _weight
        save `original', replace
        use `source', clear
        set seed 4523
        set sortseed 6135
        quietly cpsmatch t, pscore(p) outcome(y) `opts' compat(psmatch2)
        sort id
        cf id _treated _support _weight using `original'
    }
}
if _rc test_fail "installed support and weight conventions for invalid codes and endpoint scores" "r(`=_rc')"
else test_pass "installed support and weight conventions for invalid codes and endpoint scores"

print_summary "cpsmatch treatment and support rules"
global CTOOLS_TEST_COMPLETE "checks"
