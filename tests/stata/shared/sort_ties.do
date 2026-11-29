    clear all
    adopath ++ build
    local candidate : environment CTOOLS_TEST_PLUGIN_DIR
    if `"`candidate'"'!="" adopath ++ `"`candidate'"'
    set seed 281101
    set obs 250010
    gen strL key = string(mod(_n,4))
    gen double x = _n
    gen double y = 2*x
    gen double w = 0
    forvalues repeat=1/2 {
        cdistinct key, threads(2)
        assert r(ndistinct) == 4
        cinterpolate y x, by(key) gen(yi) threads(2)
        assert yi == y
        drop yi
        crangestat (mean) yr=y, interval(x 0 0) by(key) threads(2)
        assert yr == y
        drop yr
        cbsample, strata(key) weight(w) threads(2)
        quietly summarize w, meanonly
        assert r(sum) == _N
        cdestring key, gen(k) threads(2)
        assert k == real(key)
        drop k
        preserve
        csample 10, by(key) threads(2)
        assert inrange(_N,24999,25004)
        restore
    }
    capture csample 10 in 1/20, by(key)
    assert _rc == 190
    foreach opt in "threads(-3)" "stream(-5)" {
        capture csort x, `opt'
        assert _rc == 198
    }
    global CTOOLS_TEST_COMPLETE "asserts"
