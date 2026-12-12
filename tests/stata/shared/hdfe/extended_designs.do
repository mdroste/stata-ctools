* Ten expanded effects still fit the native path. Larger models use the
* corresponding original estimator with its native postestimation commands.
do tests/stata/lib/validate_setup.do
set seed 7925232
set obs 720
gen double z = rnormal()
gen double v = rnormal()
gen double x = z + v + rnormal()
gen double y = rpoisson(5)
forvalues j=1/11 {
    gen byte h`j' = floor(5*runiform())
}
foreach cmd in reghdfe ivreghdfe ppmlhdfe {
    local rhs = cond("`cmd'"=="ivreghdfe","(x=z v)","x")
    quietly c`cmd' y `rhs', absorb(h1-h10)
    assert "`e(cmd)'" == "c`cmd'"
    foreach effects in "h1-h11" "h1 h2 h3 h4 h5 h6 h7 h8 h9 h10##c.v" {
        quietly `cmd' y `rhs' if _n<=700, absorb(`effects')
        matrix b = e(b)
        matrix V = e(V)
        gen byte used = e(sample)
        capture c`cmd' y `rhs' if _n<=700, absorb(`effects')
        assert _rc == 198
        quietly c`cmd' y `rhs' if _n<=700, absorb(`effects') threads(1) compat(`cmd')
        assert "`e(cmd)' `e(ctools_cmd)'" == "`cmd' c`cmd'"
        assert mreldif(e(b),b)==0 & mreldif(e(V),V)==0
        assert used == e(sample)
        quietly c`cmd'
        quietly predict double fitted, xb
        assert !missing(fitted) if used
        drop used fitted
    }
}
test_pass "ten native effects, expanded effects and reference replay"

clear
set obs 400
gen p = _n
gen y = rnormal()
gen x = rnormal()
gen z = rnormal()
gen a = floor(runiform()*9)
gen b = floor(runiform()*13)
expand 2
by p, sort: gen j = mod(p*3+_n*ceil(p/26),31)
isid p j
foreach opts in "absorb(a##c.z j)" "absorb(a#c.z j) aggregation(sum)" ///
        "absorb(a b j) groupvar(mob)" "absorb(a j) groupvar(mob)" {
    quietly reghdfe y x, group(p) individual(j) keepsingletons `opts'
    matrix rb = e(b)
    matrix rV = e(V)
    capture confirm variable mob
    local found = !_rc
    if `found' rename mob reference
    capture creghdfe y x, group(p) individual(j) keepsingletons `opts'
    assert _rc == 198
    quietly creghdfe y x, group(p) individual(j) keepsingletons `opts' threads(1) compat(reghdfe)
    assert "`e(cmd)' `e(ctools_cmd)'" == "reghdfe creghdfe"
    assert mreldif(e(b),rb)==0 & mreldif(e(V),rV)==0
    capture confirm variable mob
    assert (!_rc)==`found'
    if `found' {
        assert mob==reference
        drop mob reference
    }
    quietly creghdfe
}
test_pass "individual effects with slopes or mobility groups"
print_summary "extended HDFE designs"
global CTOOLS_TEST_COMPLETE "checks"
