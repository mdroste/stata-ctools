* cqreg's cluster covariance and rank against qreg: vce(cluster) with the
* fitted and kernel densities (qreg's vce(excluster)), omitted and base
* columns, and one cluster.
do "tests/stata/lib/validate_setup.do"
version 16
clear
set obs 2000
set seed 9854
gen double x=5*runiform()
gen double y=2+.5*x+(1+4*x)*rnormal()
gen cl=ceil(_n/20)
foreach density in fitted kernel(gaussian) {
    capture noisily {
        quietly qreg y x, vce(excluster cl, `density')
        matrix expected=e(V)
        quietly cqreg y x, vce(cluster cl) denmethod(`density')
        matrix actual=e(V)
        assert mreldif(actual,expected)<1e-7
    }
    if _rc test_fail "cqreg vce(cluster) denmethod(`density'): e(V) as qreg's vce(excluster)" "r(`=_rc')"
    else test_pass "cqreg vce(cluster) denmethod(`density'): e(V) as qreg's vce(excluster)"
}
* the bandwidth counts the estimation sample, not the rows outside it (which
* qreg's vce(excluster) does count): if and keep if agree
capture noisily {
    quietly cqreg y x if x>0, vce(cluster cl)
    matrix actual=e(V)
    preserve
    quietly keep if x>0
    quietly qreg y x, vce(excluster cl)
    matrix expected=e(V)
    restore
    assert mreldif(actual,expected)<1e-7
}
if _rc test_fail "cqreg vce(cluster) with if: e(V) as qreg's after keep if" "r(`=_rc')"
else test_pass "cqreg vce(cluster) with if: e(V) as qreg's after keep if"
gen double duplicate=x
gen category=mod(_n,3)
foreach rhs in "x duplicate" "x i.category" {
    capture noisily {
        quietly qreg y `rhs'
        scalar expected_rank=e(rank)
        quietly cqreg y `rhs'
        assert e(rank)==expected_rank
    }
    if _rc test_fail "cqreg e(rank) as qreg's: `rhs'" "r(`=_rc')"
    else test_pass "cqreg e(rank) as qreg's: `rhs'"
}
replace cl=1
capture noisily {
    quietly qreg y x, vce(excluster cl)
    matrix expected=e(V)
    scalar expected_rank=e(rank)
    scalar expected_df_r=e(df_r)
    scalar expected_N=e(N)
    quietly cqreg y x, vce(cluster cl)
    matrix actual=e(V)
    * qreg posts a zero covariance with rank 0 for one cluster
    assert mreldif(actual,expected)==0 & e(rank)==expected_rank & e(df_r)==expected_df_r
    assert expected[1,1]==0 & expected_rank==0 & expected_df_r==expected_N
}
if _rc test_fail "cqreg one cluster: zero e(V), rank 0 and df_r = N, as qreg" "r(`=_rc')"
else test_pass "cqreg one cluster: zero e(V), rank 0 and df_r = N, as qreg"
print_summary "cqreg cluster covariance"
global CTOOLS_TEST_COMPLETE "checks"
