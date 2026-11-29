* Regression coverage for audit A01-A29. Run from the repository root.
version 16
clear all
set more off
set seed 9854
adopath ++ build
local candidate : environment CTOOLS_TEST_PLUGIN_DIR
if `"`candidate'"' != "" adopath ++ `"`candidate'"'
args fixtures
if `"`fixtures'"' == "" local fixtures "tests/data/oct22"
* A02/A16: fitted and kernel cluster covariance, omitted/base rank.
clear
set obs 2000
set seed 9854
gen double x=5*runiform()
gen double y=2+.5*x+(1+4*x)*rnormal()
gen cl=ceil(_n/20)
foreach density in fitted kernel(gaussian) {
    quietly qreg y x, vce(excluster cl, `density')
    matrix expected=e(V)
    quietly cqreg y x, vce(cluster cl) denmethod(`density')
    matrix actual=e(V)
    assert mreldif(actual,expected)<1e-7
}
gen double duplicate=x
gen category=mod(_n,3)
foreach rhs in "x duplicate" "x i.category" {
    quietly qreg y `rhs'
    scalar expected_rank=e(rank)
    quietly cqreg y `rhs'
    assert e(rank)==expected_rank
}
replace cl=1
quietly cqreg y x, vce(cluster cl)
matrix actual=e(V)
scalar undefined_v=actual[1,1]
* qreg posts a zero covariance with rank 0 for one cluster
assert undefined_v==0 & e(rank)==0 & e(df_r)==e(N)
    global CTOOLS_TEST_COMPLETE "asserts"
