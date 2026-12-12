do tests/stata/lib/validate_setup.do
set seed 15213


capture noisily {
    clear
    set obs 18
    gen id=_n
    gen g=mod(id,2)
    gen x=mod(id,3)
    sort g x id
    cegen r=rank(x), unique by(g)
    by g: assert r==_n
    cegen s=seq() if id>3, by(g)
    by g: assert s==sum(id>3) if id>3
    assert missing(s) if id<=3
    cegen m=mode(x), by(g)
    assert missing(m)
    cegen m2=mode(x), minmode by(g)
    assert m2==0
}
if _rc test_fail "stable unique ranks and filtered grouped sequence numbers" "r(`=_rc')"
else test_pass "stable unique ranks and filtered grouped sequence numbers"

capture noisily {
    foreach order in 1 -1 {
        clear
        set obs 24
        gen id=_n*`order'
        gen g=mod(_n,2)
        gen double x=cond(mod(_n,3)==0,1, cond(mod(_n,3)==1,1e16,-1e16))
        sort id
        foreach f in total rank {
            local extra
            if "`f'"=="rank" local extra unique
            set sortseed 5432
            egen double expected = `f'(x), by(g) `extra'
            set sortseed 5432
            cegen double actual = `f'(x), by(g) `extra' compat(egen)
            assert actual==expected
            drop actual expected
        }
    }
}
if _rc test_fail "installed egen controls cancellation and tie permutations on request" "r(`=_rc')"
else test_pass "installed egen controls cancellation and tie permutations on request"

print_summary "egen tie and sum policy"
global CTOOLS_TEST_COMPLETE "checks"
