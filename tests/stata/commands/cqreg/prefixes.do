/* Regression contracts for the S2 functionality gaps closed on 4 Nov 2026.
   Each check compares with the
   command ctools replaces. */
do tests/stata/lib/validate_setup.do
set seed 20261105
* -------------------------------------------------------------------------
* QREG-03, QREG-04, QREG-06: by:, statsby, stepwise, nestreg, mi estimate
* and quantile() as a percentage, as with qreg
* -------------------------------------------------------------------------
capture noisily {
    sysuse auto, clear
    tempfile ref
    preserve
    statsby _b, by(foreign) saving(`ref') nodots: qreg price weight
    statsby _b, by(foreign) clear nodots: cqreg price weight
    rename _b_* c_*
    merge 1:1 foreign using `ref', nogenerate
    assert reldif(c_weight, _b_weight) < 1e-6 & reldif(c_cons, _b_cons) < 1e-6
    restore
    by foreign, sort: cqreg price weight
    assert e(N) == 22
    capture by foreign: cqreg
    assert _rc == 190
    tempname b
    quietly stepwise, pr(.2): qreg price weight mpg length turn
    matrix `b' = e(b)
    quietly stepwise, pr(.2): cqreg price weight mpg length turn
    assert mreldif(e(b), `b') < 1e-6
    quietly nestreg: cqreg price (weight) (mpg length)
    quietly cqreg price weight, quantile(25)
    assert e(q) == .25
    mi set wide
    replace mpg = . in 1/10
    mi register imputed mpg
    quietly mi impute regress mpg = weight price, add(3) rseed(2)
    quietly mi estimate: qreg price weight mpg
    matrix `b' = e(b_mi)
    quietly mi estimate: cqreg price weight mpg
    assert mreldif(e(b_mi), `b') < 1e-6
}
if _rc test_fail "QREG-03/04/06 cqreg by:, stepwise, nestreg, mi, percent quantile" "r(`=_rc')"
else test_pass "QREG-03/04/06 cqreg by:, stepwise, nestreg, mi, percent quantile"
print_summary "prefixes"
if $TESTS_FAILED > 0 exit 9
    global CTOOLS_TEST_COMPLETE "checks"
