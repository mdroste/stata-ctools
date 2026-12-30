* Check the sample after small shifts in either direction, class changes,
* jumps, empty intervals and chunk boundaries against fresh Stata selections.
do "tests/stata/lib/validate_setup.do"
clear
set seed 73612
quietly {
    set obs 20480
    gen long id = _n
    gen int g = ceil(id / 1024)
    gen int t = ceil(id / 2)
    gen byte firm = mod(id, 3)
    gen double x = cond(mod(id, 13), floor(runiform() * 23), .a)
    gen byte f = cond(mod(id, 17), mod(id, 5) + 1, 0)
    gen double lo = t - 43 + mod(id, 4)
    gen double hi = t + mod(id, 3)
    replace hi = t - 1 if mod(id, 11) == 0
    replace lo = t + 100 if mod(id, 139) == 0
    replace lo = .z if mod(id, 307) == 0
    replace hi = . if mod(id, 197) == 0
    replace t = .a if mod(id, 113) == 0
}

foreach option in "excludeself" "excludeby(firm) by(g)" {
    foreach wt in "" "[fw=f]" {
        capture noisily {
            quietly crangestat (p25) q1=x (median) q2=x (p75) q3=x (iqr) d=x `wt', ///
                interval(t lo hi) `option' threads(4)
            foreach i in 2 19 96 113 139 140 197 198 307 308 511 512 513 1024 1025 5119 5120 5121 17539 20480 {
                local keep "id != `i'"
                if "`option'" != "excludeself" local keep "g == g[`i'] & firm != firm[`i']"
                if "`wt'" != "" local keep "`keep' & f > 0"
                local keep "`keep' & t < . & inrange(t, lo[`i'], hi[`i']) & x < ."
                quietly count if `keep'
                if !r(N) | missing(t[`i']) {
                    assert q1 == . & q2 == . & q3 == . & d == . in `i'
                }
                else {
                    quietly _pctile x if `keep' `wt', p(25 50 75)
                    assert q1 == r(r1) & q2 == r(r2) & q3 == r(r3) & d == r(r3)-r(r1) in `i'
                }
            }
        }
        if _rc test_fail "rolling percentiles `option' `wt'" "r(`_rc')"
        else test_pass "rolling percentiles `option' `wt'"
        capture drop q1 q2 q3 d
    }
}
print_summary "crangestat rolling percentiles"
global CTOOLS_TEST_COMPLETE "checks"
