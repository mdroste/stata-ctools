do "tests/stata/lib/validate_setup.do"
clear
set obs 5
gen double x = cond(_n==1,.3,cond(_n==2,.1+.2,cond(_n==3,.5,cond(_n==4,.7,.1*7))))
gen double y = 100 if _n != 3
capture noisily {
    cinterpolate y x, gen(z) cubic
    assert z==100
    replace x = round(x,.1)
    cinterpolate y x, gen(tie) cubic
    assert missing(tie[3])
}
if _rc test_fail "cubic constants on distinct adjacent anchors and exact ties" "r(`=_rc')"
else test_pass "cubic constants on distinct adjacent anchors and exact ties"

foreach scale in 1e-150 1e150 {
    capture noisily {
        replace x = _n * `scale'
        replace y = cond(_n==3,.,_n^3)
        cinterpolate y x, gen(scaled) cubic
        assert reldif(scaled,_n^3)<1e-14
        drop scaled
    }
    if _rc test_fail "cubic spacing `scale'" "r(`=_rc')"
    else test_pass "cubic spacing `scale'"
}

capture noisily {
    replace x = 1
    foreach sign in -1 1 {
        replace y = `sign'*8e307
        cinterpolate y x, gen(mean)
        local n = r(N)
        count if missing(mean)
        assert r(N) == `n' & `n' == 0
        assert reldif(mean,y) < 1e-15
        drop mean
    }
}
if _rc test_fail "finite tied means and stored missing counts" "r(`=_rc')"
else test_pass "finite tied means and stored missing counts"

capture noisily {
    scalar _cinterpolate_rows = 123
    scalar _cinterpolate_time_total = "prior"
    cinterpolate y x, gen(v) verbose
    assert scalar(_cinterpolate_rows)==123 & scalar(_cinterpolate_time_total)=="prior"
    capture confirm scalar _cinterpolate_groups
    assert _rc==111
}
if _rc test_fail "verbose preserves numeric and string scalars" "r(`=_rc')"
else test_pass "verbose preserves numeric and string scalars"

capture noisily {
    gen strL key = "a"
    foreach n in 5 0 {
        if !`n' drop in 1/l
        capture cinterpolate y x if 0, by(key) gen(invalid) threads(257)
        assert _rc==198
        confirm new variable invalid
        cinterpolate y x if 0, by(key) gen(valid) threads(256)
        drop valid
    }
}
if _rc test_fail "thread limits before empty-data paths" "r(`=_rc')"
else test_pass "thread limits before empty-data paths"

global ct_literal OTHER
foreach n in 6 100002 {
    clear
    quietly set obs `n'
    gen long g = ceil(_n/6)
    gen long x = _n
    gen double y = x
    gen str20 tag = cond(mod(x,2),"OTHER",char(36)+"ct_literal")
    sort g x
    capture noisily {
        cinterpolate y x if tag=="\$ct_literal", gen(a) by(g)
        by g: cinterpolate y x if tag=="\$ct_literal", gen(b)
        assert a==b & a==cond(mod(x,2),.,x)
    }
    if _rc test_fail "literal qualifier at `n' rows" "r(`=_rc')"
    else test_pass "literal qualifier at `n' rows"
}
macro drop ct_literal
print_summary "interpolation boundary cases"
global CTOOLS_TEST_COMPLETE "checks"
