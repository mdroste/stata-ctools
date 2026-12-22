* cbinscatter by(): groups binned on the pooled quantiles, numeric and string
* group values, and a qfit group of two observations.
do tests/stata/lib/validate_setup.do
set seed 530467
program p1_bins
    clear
    set obs 40
    gen double x = _n
    gen double y = 2*x + mod(_n,3)
    gen double g = cond(_n<=20,10,20)
    cbinscatter y x, by(g) nquantiles(4) nograph
    assert e(N) == 40 & e(num_groups) == 2
    matrix bins = e(bindata)
    * binscatter bins every group on the pooled quartiles of x (10, 20, 30, 40):
    * the groups' disjoint x ranges each fill two of them, and the remaining
    * rows of the 4-bins-per-group matrix stay missing
    assert rowsof(bins) == 8
    scalar total = 0
    scalar filled = 0
    forvalues i=1/8 {
        if missing(bins[`i',1]) continue
        scalar filled = filled + 1
        assert !missing(bins[`i',3],bins[`i',4],bins[`i',5])
        assert bins[`i',1] == 1 + (`i' > 2) & bins[`i',5] == 10
        scalar total = total + bins[`i',5]
    }
    assert filled == 4
    assert total == 40
    replace g = cond(_n<=20,-.1,1e12)
    cbinscatter y x, by(g) nquantiles(4) nodraw
    assert e(num_groups) == 2
    gen str1 gs = cond(_n<=20,"A","B")
    cbinscatter y x, by(gs) nquantiles(4) nograph
    assert e(num_groups) == 2
end

capture noisily p1_bins
if _rc test_fail "P1 bins" "r(`=_rc')"
else test_pass "P1 bins"
* a qfit group of two observations is fitted, as binscatter
capture noisily {
    clear
    set obs 12
    generate g = cond(_n <= 2, 1, 2)
    generate x = _n
    generate y = x^2 + mod(_n, 3)
    quietly binscatter y x, by(g) linetype(qfit)
    matrix rc = e(y1_coefs)
    quietly cbinscatter y x, by(g) linetype(qfit) nograph
    assert mreldif(e(y1_coefs), rc) < 1e-7
}
if _rc test_fail "a qfit group of two observations is fitted, as binscatter" "r(`=_rc')"
else test_pass "a qfit group of two observations is fitted, as binscatter"

* BIN-03 (bughunt): discrete with nquantiles() is refused, as binscatter
capture noisily {
    sysuse auto, clear
    capture cbinscatter price rep78, discrete nquantiles(10) nograph
    assert _rc == 198
    quietly cbinscatter price rep78, discrete nograph
}
if _rc test_fail "BIN-03 discrete with nquantiles() refused" "r(`=_rc')"
else test_pass "BIN-03 discrete with nquantiles() refused"
* BIN-04 (bughunt): discrete bins sit at the value itself, not at a mean of
* copies an ulp away; by() with weights gives binscatter's CSV row count
capture noisily {
    clear
    set obs 30
    gen double x = 0.1*(1+mod(_n,3))
    gen y = _n
    gen w = 1 + mod(_n, 7)
    gen g = mod(_n, 2)
    quietly cbinscatter y x, nograph
    assert el(e(bindata),1,3) == 0.1 & el(e(bindata),2,3) == 0.2
    assert el(e(bindata),3,3) == 0.1*3
    quietly cbinscatter y x [aw=w], by(g) nograph
    tempname B
    matrix `B' = e(bindata)
    forval r = 1/`=rowsof(`B')' {
        if !missing(`B'[`r',3]) assert inlist(`B'[`r',3], 0.1, 0.1*2, 0.1*3)
    }
}
if _rc test_fail "BIN-04 discrete bin x equals the value" "r(`=_rc')"
else test_pass "BIN-04 discrete bin x equals the value"

print_summary "grouped_bins"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
