* cpsmatch with many covariates: a Mahalanobis metric over 65 variables
* (psmatch2's result) and ai(1) over 129.
do "tests/stata/lib/validate_setup.do"
set seed 281107
set obs 1000
gen byte d=mod(_n,2)
gen double y=d+rnormal()
forvalues j=1/129 {
    gen double x`j'=rnormal()
}
quietly psmatch2 d, outcome(y) mahalanobis(x1-x65)
scalar expected=r(att)
capture noisily {
    quietly cpsmatch d, outcome(y) mahalanobis(x1-x65) threads(2)
    assert reldif(r(att),expected)<1e-10
}
if _rc test_fail "cpsmatch mahalanobis() over 65 covariates: psmatch2's ATT" "r(`=_rc')"
else test_pass "cpsmatch mahalanobis() over 65 covariates: psmatch2's ATT"
drop _*
quietly psmatch2 d x1-x129, outcome(y) ai(1)
scalar expected=r(att)
scalar expected_se=r(seatt)
drop _*
capture noisily {
    quietly cpsmatch d x1-x129, outcome(y) ai(1) threads(2)
    assert r(att)<. & r(seatt)<.
    assert reldif(r(att),expected)<1e-10 & reldif(r(seatt),expected_se)<1e-10
}
if _rc test_fail "cpsmatch ai(1) over 129 covariates: ATT and standard error" "r(`=_rc')"
else test_pass "cpsmatch ai(1) over 129 covariates: ATT and standard error"
print_summary "cpsmatch_matrix_dimensions"
    global CTOOLS_TEST_COMPLETE "checks"
