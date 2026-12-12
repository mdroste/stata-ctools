* cqreg at extreme quantiles, and its factor-variable column names and base
* levels (after a creghdfe fit with a lagged factor on the same data).
do "tests/stata/lib/validate_setup.do"
set varabbrev on

clear
set obs 20000
set seed 28112026
gen double x=rnormal()
gen double y=2*x+rnormal()
capture noisily {
    foreach tau in .01 .99 {
        quietly qreg y x, quantile(`tau')
        matrix reference=e(b)
        quietly cqreg y x, quantile(`tau')
        assert mreldif(reference,e(b))<1e-5
    }
}
if _rc test_fail "QR-01 extreme quantiles converge" "r(`=_rc')"
else test_pass "QR-01 extreme quantiles converge"

clear
set obs 1000
set seed 28112029
gen id=ceil(_n/10)
gen t=mod(_n-1,10)+1
xtset id t
gen double z1=rnormal()
gen double z2=rnormal()
gen double z4=2*z1
gen double x=.7*L.z1+.4*z2+rnormal()
gen double y=2*x+rnormal()
gen double ex=rnormal()
gen double ex2=2*ex
gen byte f=mod(_n,3)+1
capture noisily {
    quietly creghdfe y x L.i.f, absorb(id)
    quietly qreg y x i.f
    matrix reference=e(b)
    quietly cqreg y x i.f
    local ref_names : colnames reference
    local got_names : colnames e(b)
    assert "`ref_names'"=="`got_names'"
    assert _b[1b.f]==0
}
if _rc test_fail "PPML-09 QR-02 lagged base markers and FV posting" "r(`=_rc')"
else test_pass "PPML-09 QR-02 lagged base markers and FV posting"

print_summary "cqreg_extreme_quantiles_and_factors"
global CTOOLS_TEST_COMPLETE "checks"
