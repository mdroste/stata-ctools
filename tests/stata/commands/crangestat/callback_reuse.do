* crangestat callback order and repeated windows
do "tests/stata/lib/validate_setup.do"

set seed 123456
mata:
real rowvector crs_rngdraw(real matrix X)
{
    st_numscalar("crs_calls", st_numscalar("crs_calls")+1)
    return((runiform(1,1),rows(X)))
}
end
capture noisily {
    clear
    set obs 24
    gen double x = mod(_n*7,24)+1
    gen double v = cond(mod(x,5)==0,.,x)
    gen byte g = mod(x,2)
    gen double lo = cond(mod(x,3)==0,2,.)
    gen double hi = cond(mod(x,4)==0,21,24)

    foreach window in ". ." "lo hi" {
        foreach opts in "" "nocheck" "casewise" "excludeself" {
            set seed 123456
            scalar crs_calls = 0
            quietly rangestat (crs_rngdraw) v if x!=12, interval(x `window') by(g) `opts'
            local calls = scalar(crs_calls)
            local state = c(rngstate)
            rename (crs_rngdraw1 crs_rngdraw2) (ref width)
            set seed 123456
            scalar crs_calls = 0
            quietly crangestat (crs_rngdraw) v if x!=12, interval(x `window') by(g) `opts' compat(rangestat)
            assert scalar(crs_calls) == `calls'
            assert c(rngstate) == "`state'"
            assert crs_rngdraw1 == ref & crs_rngdraw2 == width
            drop ref width crs_rngdraw1 crs_rngdraw2
        }
    }
    scalar drop crs_calls
    mata: mata drop crs_rngdraw()
}
if _rc test_fail "identical bounds use the last eligible row in key order, nocheck evaluates every row" "r(`=_rc')"
else test_pass "identical bounds use the last eligible row in key order, nocheck evaluates every row"

print_summary "crangestat callback order and repeated windows"
global CTOOLS_TEST_COMPLETE "checks"
