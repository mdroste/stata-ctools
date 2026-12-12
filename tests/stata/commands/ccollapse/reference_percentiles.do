do tests/stata/lib/validate_setup.do
set seed 507
clear
input double(x w)
1 .1
2 .3
1000 .1
2000 .3
end
expand 2
gen byte g = _n>4
tempfile original expected
foreach delta in 0 -0.000001 0.000001 -0.000002 0.000002 {
    capture noisily {
        gen double wt = w + `delta'*(x==1)
        gen double seq = runiform()
        sort seq
        quietly save "`original'", replace
        set sortseed 112
        collapse (p50) med=x [aw=wt], by(g)
        quietly save "`expected'", replace
        quietly use "`original'", clear
        set sortseed 112
        ccollapse (p50) med=x [aw=wt], by(g) compat(collapse)
        cf _all using "`expected'", all
        quietly use "`original'", clear
        drop seq wt
    }
    if _rc test_fail "weighted percentile gap `delta'" "r(`=_rc')"
    else test_pass "weighted percentile gap `delta'"
}
print_summary "reference percentiles"
global CTOOLS_TEST_COMPLETE "checks"
