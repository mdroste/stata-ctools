* SW changes V and the auxiliary IV statistics, not just displayed SEs.
do tests/stata/lib/validate_setup.do
clear
set seed 9271
set obs 800
gen long id = ceil(_n/8)
by id, sort: gen byte t = _n
gen double z = rnormal()
gen double u = rnormal()
gen double x = z + u
gen double y = 2*x + u + rnormal()
xtset id t
foreach opts in "" "robust" "small" {
    quietly ivreghdfe y (x=z), sw `opts'
    matrix b = e(b)
    matrix V = e(V)
    scalar F = e(F)
    scalar idstat = e(idstat)
    gen byte sample = e(sample)
    quietly civreghdfe y (x=z), sw `opts' threads(2)
    assert mreldif(e(b), b) == 0 & mreldif(e(V), V) == 0
    assert e(F) == F & e(idstat) == idstat
    assert e(sample) == sample
    assert "`e(cmd)'" == "ivreghdfe" & "`e(ctools_cmd)'" == "civreghdfe"
    quietly civreghdfe
    drop sample
}
xtset, clear
capture ivreghdfe y (x=z), sw
local rc = _rc
capture civreghdfe y (x=z), sw
assert _rc == `rc'
test_pass "Stock-Watson results, replay and panel-declaration errors"
print_summary "civreghdfe Stock-Watson"
global CTOOLS_TEST_COMPLETE "checks"
