* Keep the full coefficient layout while storing S on the estimated coordinates.
do tests/stata/lib/validate_setup.do
set seed 912271
set obs 720
gen long id = ceil(_n/8)
gen byte t = mod(_n, 11)
gen byte a = mod(_n, 3)
gen byte b = floor(4*runiform())
gen double z = rnormal()
gen double v = rnormal()
gen double vk = 2*v
gen double x = z + v + rnormal()
gen double y = 2*x + rnormal()
foreach options in "" "bvclean" "cluster(id)" "absorb(id)" "absorb(id) robust" {
    local ref = cond(strpos("`options'","absorb"),"ivreghdfe","ivreg2")
    foreach cmd in `ref' civreghdfe {
        quietly `cmd' y i.a (x=z i.b v vk), `options' savesfirst
        quietly estimates restore `e(sfirsteq)'
        foreach mat in b V S {
            if "`cmd'" == "`ref'" {
                matrix ref_`mat' = e(`mat')
                local cols_`mat' : colfullnames e(`mat')
                local rows_`mat' : rowfullnames e(`mat')
            }
            else {
                assert "`: colfullnames e(`mat')'" == "`cols_`mat''"
                if "`mat'" != "b" assert "`: rowfullnames e(`mat')'" == "`rows_`mat''"
                assert mreldif(e(`mat'),ref_`mat') < 1e-7
            }
        }
        if "`cmd'" == "civreghdfe" quietly civreghdfe
        estimates clear
    }
}
test_pass "saved first-stage systems preserve the pin's full b and V and compact S"

foreach opts in "accel(none)" "transform(cim) accel(sd)" "transform(kac) accel(none)" ///
        "technique(map)" "technique(lsmr)" "technique(lsqr) precond(diag)" {
    quietly ivreghdfe y (x=z v), absorb(id t) `opts'
    matrix ref_b = e(b)
    matrix ref_V = e(V)
    quietly civreghdfe y (x=z v), absorb(id t) `opts' threads(1)
    assert mreldif(e(b),ref_b) < 1e-7 & mreldif(e(V),ref_V) < 1e-7
    if strpos("`opts'","technique(ls") {
        assert "`e(cmd)' `e(ctools_cmd)'" == "ivreghdfe civreghdfe"
    }
    else {
        assert "`e(cmd)'" == "civreghdfe"
        local tr = cond(strpos("`opts'","cim"),"cimmino",cond(strpos("`opts'","kac"),"kaczmarz","symmetric_kaczmarz"))
        local ac = cond(strpos("`opts'","none"),"none",cond(strpos("`opts'","sd"),"steepest_descent","conjugate_gradient"))
        assert "`e(transform)' `e(acceleration)'" == "`tr' `ac'"
    }
    quietly civreghdfe
}
test_pass "explicit IV projection methods and replay"
capture civreghdfe y (x=z v), absorb(id t) accel(none) iterate(1)
assert _rc == 430
quietly civreghdfe y (x=z v), absorb(id t) accel(none) tolerance(1e-12) ///
    residuals(r) savefirst saverf
local stages `e(firsteqs)' `e(rfeq)'
assert `: word count `stages'' == 2
foreach g in id t {
    bysort `g': egen double mean_`g' = mean(r)
    assert abs(mean_`g') < 1e-7
}
foreach stage in `stages' {
    quietly estimates restore `stage'
    assert "`e(transform)' `e(acceleration)'" == "symmetric_kaczmarz none"
}
estimates clear
test_pass "IV projection stopping, orthogonality and auxiliary settings"

print_summary "civreghdfe systems and solvers"
global CTOOLS_TEST_COMPLETE "checks"
