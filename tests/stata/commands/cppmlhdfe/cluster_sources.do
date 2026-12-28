* Repeated factor sources precede the effect, clusters, weight and offset.
* Equivalence to explicit columns, including a separated group and a cluster
* read from an effect. Noncompact labels select the large numeric order.
do tests/stata/lib/validate_setup.do
capture noisily {
    clear
    set seed 41836
    quietly set obs 40000
    gen int g = ceil(_n/100)
    gen byte f = 1 + floor(4*runiform())
    gen byte h = 1 + floor(50*runiform())
    gen double j = 100000003 * ceil(130*runiform()) + .25
    gen double w = .5 + runiform()
    gen double off = .1 * runiform()
    gen double x = rnormal()
    gen int y = rpoisson(exp(.2*x + .1*f + off))
    replace y = 0 if g == 1
    replace y = . if mod(_n, 73) == 0
    forvalues k = 2/4 {
        gen byte f`k' = f == `k'
    }
    egen jcode = group(j)
    gen long gcopy = g
    local opts absorb(g) offset(off) nolog threads(1)
    quietly cppmlhdfe y x f2 f3 f4 [pw=w], `opts' vce(cluster gcopy h jcode)
    matrix b = e(b)
    matrix V = e(V)
    gen byte used = e(sample)
    assert !used if g == 1 | missing(y)
    quietly cppmlhdfe y x i.f [pw=w], `opts' vce(cluster g h j)
    assert used == e(sample)
    assert e(N_clust1) == 399 & e(N_clust2) == 50 & e(N_clust3) == 130
    * The factor fit also posts 1b.f. Its coefficient and covariance
    * row/column are zero. The other five entries match the manual fit.
    mata: assert(all(st_matrix("e(b)") :== (st_matrix("b")[1,1], 0, st_matrix("b")[1,2..5])))
    mata: assert(all(st_matrix("e(V)")[2,.] :== 0) & all(st_matrix("e(V)")[.,2] :== 0))
    mata: assert(all(st_matrix("e(V)")[(1,3..6),(1,3..6)] :== st_matrix("V")))
}
if _rc test_fail "PPML repeated sources and three retained cluster dimensions" "r(`=_rc')"
else test_pass "PPML repeated sources and three retained cluster dimensions"
print_summary "cppmlhdfe clustered factor sources"
global CTOOLS_TEST_COMPLETE "checks"
