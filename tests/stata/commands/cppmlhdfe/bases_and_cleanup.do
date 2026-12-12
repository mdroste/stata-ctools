* cppmlhdfe: refusals (negative tolerances, a guess() variable the output
* would replace), no abbreviated dependent variable in predict, factor bases
* after separation and with lags, the same estimable columns throughout IRLS,
* the null likelihood of tiny means, margins, and no internal scalars or
* matrices left behind on any exit.
do "tests/stata/lib/validate_setup.do"
set varabbrev on

clear
set obs 3000
set seed 28112026
gen double z1=rnormal()
gen double z2=rnormal()
gen double u=rnormal()
gen double x=.7*z1+.4*z2+u
gen long id=ceil(_n/10)
gen double yp=rpoisson(exp(.2*x+.1))
* irlstolerance(-2) is r(198) in ppmlhdfe too; ppmlhdfe accepts
* itolerance(-2) (r(0)), which cppmlhdfe deliberately refuses.
capture noisily {
    foreach opt in "irlstolerance(-2)" "itolerance(-2)" {
        capture cppmlhdfe yp x, absorb(id) `opt'
        assert _rc==198
    }
}
if _rc test_fail "PPML-06 rejects negative tolerances" "r(`=_rc')"
else test_pass "PPML-06 rejects negative tolerances"

* With varabbrev on, predict must not take yp_suffix for the dropped yp.
capture noisily {
    quietly cppmlhdfe yp x, absorb(id) nolog d(dd)
    confirm matrix r(table)
    drop yp
    gen yp_suffix=1
    capture predict double py, response
    assert _rc!=0
}
if _rc test_fail "PPML-10 no dependent variable abbreviation" "r(`=_rc')"
else test_pass "PPML-10 no dependent variable abbreviation"

clear
set obs 1000
set seed 28112031
gen id=ceil(_n/10)
gen t=mod(_n,10)
gen double x1=rnormal()
gen double x2=runiform()
gen x3=x1+x2
gen g=cond(id<=10,1,2+mod(_n,3))
gen double y=rpoisson(exp(.3*x1-.5*x2+.2*g))
replace y=0 if id<=10
capture noisily {
    quietly ppmlhdfe y x1 i.g, absorb(id t) nolog
    matrix reference=e(b)
    local names : colnames reference
    quietly cppmlhdfe y x1 i.g, absorb(id t) nolog
    local got : colnames e(b)
    assert "`names'"=="`got'"
    assert mreldif(reference,e(b))<1e-10
}
if _rc test_fail "PPML-01 re-expand bases after separation" "r(`=_rc')"
else test_pass "PPML-01 re-expand bases after separation"

capture noisily {
    quietly cppmlhdfe y x1 x2 x3, absorb(id t) nolog
    matrix reference=e(b)
    foreach option in "use_exact_solver(1)" "remove_collinear_variables(0)" {
        quietly cppmlhdfe y x1 x2 x3, absorb(id t) nolog `option'
        assert mreldif(reference,e(b))<1e-6
    }
}
if _rc test_fail "PPML-02 same estimable columns throughout IRLS" "r(`=_rc')"
else test_pass "PPML-02 same estimable columns throughout IRLS"

gen double tiny=y*1e-25
capture noisily {
    quietly cppmlhdfe tiny x1 x2, absorb(id t) nolog
    scalar ll0=e(ll_0)
    quietly summarize tiny if e(sample), meanonly
    scalar ym=r(mean)
    gen double null_ll=tiny*ln(ym)-ym-lngamma(tiny+1) if e(sample)
    quietly summarize null_ll, meanonly
    assert abs(ll0-r(sum))<1e-10*max(abs(ll0),abs(r(sum)))
}
if _rc test_fail "PPML-04 null likelihood retains tiny positive means" "r(`=_rc')"
else test_pass "PPML-04 null likelihood retains tiny positive means"

gen double huge=x1*1e200
capture noisily {
    capture noisily cppmlhdfe y huge x2, absorb(id t) nolog
    local rc=_rc
    if !`rc' assert e(chi2)<.
    local leftovers : all scalars "__cppmlhdfe_*"
    local matrices : all matrices "__cppmlhdfe_*"
    assert "`leftovers'`matrices'"==""
}
if _rc test_fail "PPML-03 all exits release scalar and matrix state" "r(`=_rc')"
else test_pass "PPML-03 all exits release scalar and matrix state"

gen double _ppmlhdfe_d=1
capture noisily {
    capture cppmlhdfe y x1, absorb(id) d2 guess(_ppmlhdfe_d)
    assert _rc==198
    assert _ppmlhdfe_d==1
}
if _rc test_fail "PPML-07 automatic output cannot replace guess input" "r(`=_rc')"
else test_pass "PPML-07 automatic output cannot replace guess input"

clear
set obs 500
set seed 28112040
gen t=_n
tsset t
gen id=ceil(_n/10)
gen f=mod(_n,3)+1
gen double x=rnormal()
gen double y=rpoisson(exp(.2*x+.3*f))
capture noisily {
    quietly cppmlhdfe y x L.i.f, absorb(id) nolog
    matrix bp=e(b)
    quietly ppmlhdfe y x L.i.f, absorb(id) nolog
    assert mreldif(bp,e(b))<1e-10
}
if _rc test_fail "PPML-09 lagged factor base in Poisson estimation" "r(`=_rc')"
else test_pass "PPML-09 lagged factor base in Poisson estimation"

capture noisily {
    quietly cppmlhdfe y x i.f, absorb(id) nolog d(audit_d)
    quietly margins f
    confirm matrix r(b)
    assert colsof(r(b))==3
}
if _rc test_fail "PPML-08 factor information supports margins" "r(`=_rc')"
else test_pass "PPML-08 factor information supports margins"

capture noisily {
    capture noisily cppmlhdfe y x i.f, absorb(id) nolog maxiter(1)
    assert _rc==430
    local leftovers : all scalars "__cppmlhdfe_*"
    local matrices : all matrices "__cppmlhdfe_*"
    assert "`leftovers'`matrices'"==""
    quietly cppmlhdfe y x i.f, absorb(id) nolog
    assert e(converged)==1
}
if _rc test_fail "PPML-05 explicit nonconvergence cleans up and permits reuse" "r(`=_rc')"
else test_pass "PPML-05 explicit nonconvergence cleans up and permits reuse"

print_summary "cppmlhdfe_bases_and_cleanup"
global CTOOLS_TEST_COMPLETE "checks"
