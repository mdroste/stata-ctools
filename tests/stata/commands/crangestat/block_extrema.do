* Full and partial blocks, class gaps and short queries in a wide group.
do "tests/stata/lib/validate_setup.do"
clear
quietly {
    set obs 20560
    gen long id = _n
    gen int g = ceil(id / 257)
    replace g = .a if g == 79
    replace g = .z if g == 80
    gen int t = mod(id - 1, 257) + 1
    gen int firm = 3 * mod(t, 7) - 9
    gen double x = cond(mod(id, 11), mod(id * 97, 173), .b)
    replace x = .a if g == 2
    gen int lo = max(1, t - 128)
    gen int hi = min(257, t + 95)
    replace lo = t - 1 if inrange(t, 14, 19)
    replace hi = t + 1 if inrange(t, 14, 19)
    replace t = .a if t == 257 & g == 3
}

foreach opt in "excludeself" "excludeby(firm)" {
    capture noisily {
        quietly crangestat (min) a=x (max) b=x, interval(t lo hi) by(g) `opt' threads(4)
        foreach i in 1 14 15 16 17 18 19 32 33 128 129 144 145 256 257 300 771 1025 20200 20560 {
            local keep "id != `i'"
            if "`opt'" != "excludeself" local keep "firm != firm[`i']"
            quietly summarize x if `keep' & g == g[`i'] & inrange(t,lo[`i'],hi[`i']) & t[`i'] < ., meanonly
            assert a == r(min) & b == r(max) in `i'
        }
    }
    if _rc test_fail "block min/max `opt'" "r(`_rc')"
    else test_pass "block min/max `opt'"
    capture drop a b
}
print_summary "crangestat block extrema"
global CTOOLS_TEST_COMPLETE "checks"
