* One-row windows by group on eight threads give each row its own value; a
* thread count past the bound is refused.
do "tests/stata/lib/validate_setup.do"

capture noisily {
    clear
    set obs 512
    gen long key = _n
    gen byte g = floor((_n-1)/64)
    gen double x = mod(_n, 10)
    crangestat (min) lo=x (max) hi=x (median) med=x (mean) avg=x, ///
        interval(key 0 0) by(g) threads(8)
    assert lo==x & hi==x & med==x & avg==x
    drop lo hi med avg
    crangestat (median) med=x (mean) avg=x, interval(key 0 0) threads(8)
    assert med==x & avg==x
    capture crangestat (mean) invalid=x, interval(key 0 0) threads(2147483647)
    assert _rc==198
}
if _rc test_fail "range scratch paths and thread bound" "r(`=_rc')"
else test_pass "range scratch paths and thread bound"

print_summary "crangestat thread counts"
global CTOOLS_TEST_COMPLETE "checks"
