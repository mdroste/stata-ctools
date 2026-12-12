do tests/stata/lib/validate_setup.do
set seed 15213


capture noisily {
    foreach range in "" "in 3/90" {
        clear
        set obs 100
        gen id=_n
        gen key=mod(id,3)
        tempfile ref
        preserve
        set sortseed 9347
        sort key `range'
        local marker : sortedby
        save `ref'
        restore
        set sortseed 9347
        quietly summarize id in 1/4
        csort key `range', compat(sort) unstable
        assert r(N)==4 & "`: sortedby'"=="`marker'"
        cf _all using `ref', all
        sort id
        capture csort key `range', compat(sort) unstable stable
        assert _rc==198 & id==_n
        csort key `range', stable
        local l=cond("`range'"=="",1,3)
        local h=cond("`range'"=="",100,90)
        assert id>id[_n-1] if _n>`l' & _n<=`h' & key==key[_n-1]
        assert id==_n if !inrange(_n,`l',`h')
    }
}
if _rc test_fail "unstable sorting replays native sort seeds and leaves outside rows alone" "r(`=_rc')"
else test_pass "unstable sorting replays native sort seeds and leaves outside rows alone"

print_summary "native tie order"
global CTOOLS_TEST_COMPLETE "checks"
