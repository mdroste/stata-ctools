* Weight expressions must remain usable after the estimation temporaries go
* out of scope, including a second estimation pass for collinearity.
do tests/stata/lib/validate_setup.do
set seed 7925232
set obs 720
gen long id = ceil(_n/8)
gen double z = rnormal()
gen double v = rnormal()
gen double x = z + v + rnormal()
gen double y = 2*x + rnormal()
gen double w = .2 + runiform()
gen double wt = w + .1
gen double duplicate = 2*v

foreach controls in "v" "v duplicate" {
    quietly civreghdfe y `controls' (x=z) [aw=wt] if _n<=700, partial(v)
    matrix ref = e(b)
    predict double wanted, residuals
    quietly civreghdfe y `controls' (x=z) [aw=w+.1] if _n<=700, partial(v)
    assert mreldif(e(b), ref) == 0
    assert strtrim("`e(wexp)'") == "=w+.1"
    estimates store weighted
    quietly regress y x
    quietly estimates restore weighted
    predict double got, residuals
    predict double subset if _n>680, residuals
    assert wanted == got
    assert subset == got if _n>680
    assert missing(subset) if _n<=680
    predict double score, score
    assert score == got
    quietly civreghdfe y v (x=z) [aw=wt] if _n<=700
    predict double full, residuals
    assert reldif(got, full) < 1e-7
    drop wanted got subset score full
    estimates clear
}
test_pass "partial IV prediction after restoring an expression weight"

quietly civreghdfe y v (x=z) [aw=w+.1], partial(v) savefirst saverf
local stages `e(firsteqs)' `e(rfeq)'
assert `: word count `stages'' == 2
foreach stage in `stages' {
    quietly estimates restore `stage'
    assert "`e(wexp)'" == "=w+.1"
}
estimates clear
test_pass "stored first-stage and reduced-form expression weights"

quietly civreghdfe y v (x=z) [aw=1+runiform()], partial(v)
capture predict double volatile, residuals
assert _rc == 198
capture confirm variable volatile
assert _rc == 111
test_pass "partial IV prediction refuses to redraw random weights"

gen double idcopy = id
quietly civreghdfe y idcopy (x=z v), absorb(id)
assert "`e(rank_omitted_x)'" == "idcopy"
assert "`e(rank_omitted_z)'" == ""
assert colnumb(e(b),"o.idcopy") == 2
quietly civreghdfe y (x=z idcopy), absorb(id)
assert "`e(rank_omitted_z)'" == "idcopy"
gen double shifted = id*1e13+v
quietly civreghdfe y shifted (x=z), absorb(id)
assert "`e(rank_omitted_x)'" == "shifted"
assert e(rankxx) == 1 & _b[o.shifted] == 0
quietly civreghdfe y v (x=z), absorb(id)
assert "`e(rank_omitted_x)'`e(rank_omitted_z)'" == ""
assert e(rankxx) == 2
gen double square = id^2
quietly civreghdfe y (idcopy=z) square, absorb(id)
assert "`: colnames e(b)'" == "idcopy square"
assert "`e(rank_omitted_x)'" == "idcopy square"
assert e(rankxx) == 0 & e(df_m) == 0 & e(rankV) == 0
quietly ivreghdfe y idcopy (x=z v), absorb(id)
matrix b = e(b)
matrix V = e(V)
local names : colfullnames e(b)
quietly civreghdfe y idcopy (x=z v), absorb(id) compat(ivreghdfe)
assert "`e(cmd)' `e(ctools_cmd)'" == "ivreghdfe civreghdfe"
assert "`: colfullnames e(b)'" == "`names'"
assert mreldif(b,e(b)) == 0 & mreldif(V,e(V)) == 0
quietly civreghdfe
capture civreghdfe y (x=z), compat(unknown)
assert _rc == 198
test_pass "post-projection rank omissions and requested ivreghdfe conventions"

print_summary "civreghdfe weights and rank"
global CTOOLS_TEST_COMPLETE "checks"
