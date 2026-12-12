* Six commands take turns on one dataset with a strL key and threads(2),
* twice over, so whatever one call leaves behind (plugin state, scalars, the
* sort marker) meets the next command's call. The commands' own folders run
* each of them alone on the same data.
do "tests/stata/lib/validate_setup.do"
set seed 281101
set obs 250010
gen strL key = string(mod(_n,4))
gen double x = _n
gen double y = 2*x
gen double w = 0
forvalues repeat = 1/2 {
    local r "round `repeat' of 2"
    capture noisily {
        cdistinct key, threads(2)
        assert r(ndistinct) == 4
    }
    if _rc test_fail "interleaved, `r': cdistinct counts 4 key values" "r(`=_rc')"
    else test_pass "interleaved, `r': cdistinct counts 4 key values"
    capture noisily {
        cinterpolate y x, by(key) gen(yi) threads(2)
        assert yi == y
    }
    if _rc test_fail "interleaved, `r': cinterpolate keeps known values" "r(`=_rc')"
    else test_pass "interleaved, `r': cinterpolate keeps known values"
    capture drop yi
    capture noisily {
        crangestat (mean) yr=y, interval(x 0 0) by(key) threads(2)
        assert yr == y
    }
    if _rc test_fail "interleaved, `r': crangestat zero-width mean" "r(`=_rc')"
    else test_pass "interleaved, `r': crangestat zero-width mean"
    capture drop yr
    capture noisily {
        cbsample, strata(key) weight(w) threads(2)
        quietly summarize w, meanonly
        assert r(sum) == _N
    }
    if _rc test_fail "interleaved, `r': cbsample weights sum to _N" "r(`=_rc')"
    else test_pass "interleaved, `r': cbsample weights sum to _N"
    capture noisily {
        cdestring key, gen(k) threads(2)
        assert k == real(key)
    }
    if _rc test_fail "interleaved, `r': cdestring values" "r(`=_rc')"
    else test_pass "interleaved, `r': cdestring values"
    capture drop k
    preserve
    capture noisily {
        csample 10, by(key) threads(2)
        assert inrange(_N,24999,25004)
    }
    if _rc test_fail "interleaved, `r': csample keeps 10% of each key" "r(`=_rc')"
    else test_pass "interleaved, `r': csample keeps 10% of each key"
    restore
}
print_summary "strL key commands interleaved"
global CTOOLS_TEST_COMPLETE "checks"
