* transform(kaczmarz) is not symmetric: creghdfe and chdfe must either reach
* the symmetric solver's answer or report nonconvergence, never stop early
* with a wrong one. chdfe, clear keepvars() keeps exactly the variables named.
do "tests/stata/lib/validate_setup.do"
set varabbrev on

clear
set obs 2000
set seed 28112026
gen long id=ceil(_n/10)
gen long firm=cond(mod(_n,10)==0,mod(id,17),mod(id,20))
gen double x=rnormal()+id/20
gen double y=x+rnormal()+id/10+firm
* reghdfe, transform(kaczmarz) converges here (hdfe's does not, r(430)):
* both must converge to the symmetric solver's answer (reghdfe's; hdfe's
* plain projections for chdfe)
capture noisily {
    quietly reghdfe y x, absorb(id firm)
    matrix expected_b=e(b)
    matrix expected_V=e(V)
    creghdfe y x, absorb(id firm) transform(kaczmarz)
    assert mreldif(e(b),expected_b)<1e-9 & mreldif(e(V),expected_V)<1e-9
    * at the default tolerance(1e-8) the residuals are within 2e-7 (measured);
    * at tolerance(1e-12), within 3e-9, the reference's own accuracy
    quietly hdfe y x, absorb(id firm) gen(ref_) tol(1e-12) accel(none)
    chdfe y x, absorb(id firm) gen(got_) transform(kaczmarz)
    assert reldif(got_y,ref_y)<1e-6 & reldif(got_x,ref_x)<1e-6
    chdfe y x, absorb(id firm) gen(t12_) transform(kaczmarz) tol(1e-12)
    assert reldif(t12_y,ref_y)<1e-8 & reldif(t12_x,ref_x)<1e-8
}
if _rc test_fail "HDFE-01 nonsymmetric projection cannot falsely converge" "r(`=_rc')"
else test_pass "HDFE-01 nonsymmetric projection cannot falsely converge"

preserve
gen double x_keep=123
gen double y_old=456
capture noisily {
    quietly chdfe y x, absorb(id firm) clear keepvars(x_keep y_old)
    assert x_keep==123 & y_old==456
}
if _rc test_fail "HDFE-02 exact destination drops" "r(`=_rc')"
else test_pass "HDFE-02 exact destination drops"

restore
confirm variable id firm

* keepids creates __ID#__ and __CL#__: not over a requested variable
gen double __ID1__=rnormal()
gen double __CL1__=rnormal()
datasignature set
foreach spec in "y __ID1__, absorb(id firm) clear keepids" ///
    "y, absorb(id firm) clear keepids keepvars(__ID1__)" ///
    "y, absorb(id firm) clear keepids clusterv(firm) keepvars(__CL1__)" {
    capture noisily {
        capture chdfe `spec'
        assert _rc==110
        datasignature confirm
    }
    if _rc test_fail "chdfe `spec'" "r(`=_rc')"
    else test_pass "chdfe `spec'"
}

print_summary "chdfe_kaczmarz_and_keepvars"
global CTOOLS_TEST_COMPLETE "checks"
