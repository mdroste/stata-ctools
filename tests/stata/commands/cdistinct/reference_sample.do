do tests/stata/lib/validate_setup.do
set seed 15213


capture noisily {
    foreach spec in "in 2/5, minimum(0) sort(distinct)" "if 0, minimum(0)" "in 1/6, joint missing" "if 1, sort(total)" {
        clear
        set obs 9
        gen a = cond(mod(_n,3)==0,.,10-_n)
        gen b = cond(mod(_n,3)==1,.,mod(_n,2))
        gen c = cond(mod(_n,3)==2,.,_n)
        preserve
        set sortseed 9224
        distinct a b c `spec'
        local n=r(N)
        local d=r(ndistinct)
        restore
        set sortseed 9224
        cdistinct a b c `spec' compat(distinct)
        assert r(N)==`n' & r(ndistinct)==`d'
        gen useit = inrange(_n,2,5)
        cdistinct a b c in 2/5, min(0)
        local n=r(N)
        local d=r(ndistinct)
        cdistinct c if useit, min(0)
        assert r(N)==`n' & r(ndistinct)==`d'
    }
}
if _rc test_fail "fixed observations by default and original sample order in distinct mode" "r(`=_rc')"
else test_pass "fixed observations by default and original sample order in distinct mode"

capture noisily {
    clear
    gen a=.
    foreach opt in "" joint {
        capture distinct a, `opt'
        local rc=_rc
        capture cdistinct a, `opt' compat(distinct)
        assert _rc==`rc' & _N==0
    }
}
if _rc test_fail "empty nonjoint data and joint data follow distinct on request" "r(`=_rc')"
else test_pass "empty nonjoint data and joint data follow distinct on request"

capture noisily {
    sysuse auto, clear
    sort foreign
    foreach opt in "" "joint missing" {
        quietly by foreign: distinct mpg rep78 if weight>2000, `opt'
        local n=r(N)
        local d=r(ndistinct)
        quietly by foreign: cdistinct mpg rep78 if weight>2000, `opt' compat(distinct)
        assert r(N)==`n' & r(ndistinct)==`d'
    }
}
if _rc test_fail "reference counts restrict each by-group" "r(`=_rc')"
else test_pass "reference counts restrict each by-group"

print_summary "selection and display"
global CTOOLS_TEST_COMPLETE "checks"
