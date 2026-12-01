do tests/stata/lib/validate_setup.do
* Positive small relative incomes must not turn into log(0).
clear
set obs 2
gen byte row=_n
foreach units in 1e-100 1 1e100 {
    gen double income=cond(_n==1,1,1e20)*`units'
    quietly cineq income, stats(ge0 gem1 ge1 a1 a2 ede1 ede2 vlog) noprint
    assert reldif(r(ge0),ln((1+1e20)/2)-ln(1e20)/2)<1e-12
    assert reldif(r(gem1),1.25e19)<1e-12
    assert reldif(r(vlog),(ln(1e20)/2)^2)<1e-12
    assert reldif(r(a1),1-2e-10)<1e-12
    assert reldif(r(ede1),1e10*`units')<1e-12
    assert reldif(r(ede2),2*`units')<1e-12
    drop income
}
* The domain distinction must not damage near-equality calculations.
gen double income=1+cond(_n==1,-1e-6,1e-6)
quietly cineq income, stats(ge0 gem1 ge2) noprint
assert abs(r(ge0)-5e-13)<1e-21
assert abs(r(gem1)-5e-13)<1e-21
* Source validity must not depend on the units, including float rounding.
drop income
foreach units in 1e-100 1e-8 1 1e100 {
    gen double income=_n*`units'
    gen double source=2*income
    capture cineq income, sources(source) stats(gini) noprint
    assert _rc==459
    replace source=income
    quietly cineq income, sources(source) stats(gini) noprint
    matrix s=r(sources)
    assert abs(s[1,2]-1)<1e-12
    assert abs(s[1,7]-r(gini))<1e-12
    drop income source
}
gen float a=_n*1e-8
gen float b=_n*3e-8
gen float income=a+b
quietly cineq income, sources(a b) noprint
matrix s=r(sources)
assert abs(s[1,2]+s[2,2]-1)<1e-6
global CTOOLS_TEST_COMPLETE "asserts"
