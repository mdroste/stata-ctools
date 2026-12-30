* Check a single arrival and departure in tied values. The first nonmissing
* value must also survive missing runs, shrinking windows and backward jumps.
do "tests/stata/lib/validate_setup.do"
clear
set seed 271529
quietly {
    set obs 20480
    gen long t = _n
    gen double x = cond(mod(t, 11), floor(7 * runiform()), .b)
    gen double y = cond(mod(t, 101), .a, t)
    gen long lo = t - 30
    gen long hi = t
    replace lo = t - 240 if mod(t, 127) == 0
    replace hi = t - 50 if mod(t, 149) == 0
    replace hi = t - 20 if mod(t, 37) == 0
}

capture noisily {
    quietly crangestat (median) m=x (firstnm) f=y, interval(t lo hi) threads(4)
    foreach i in 1 11 31 32 33 34 35 36 37 38 100 101 127 128 132 149 150 253 254 255 5120 5121 10240 10241 20480 {
        local use "inrange(t, lo[`i'], hi[`i'])"
        quietly summarize y if `use', meanonly
        assert f == r(min) in `i'
        quietly count if `use' & x < .
        if r(N) == 0 {
            assert m == . in `i'
        }
        else {
            quietly _pctile x if `use', p(50)
            assert m == r(r1) in `i'
        }
    }
}
if _rc test_fail "sliding median and sparse endpoints" "r(`_rc')"
else test_pass "sliding median and sparse endpoints"
print_summary "crangestat sliding windows"
global CTOOLS_TEST_COMPLETE "checks"
