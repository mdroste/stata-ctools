* Mutation tests for the estimator comparators in assert_same_estimates.do.
* Stand-ins for creghdfe, cqreg and civreghdfe run the reference command and
* then post one wrong thing that the comparators used to miss:
*   - a coefficient label or a base marker changed (the comparators compared
*     the number of columns only);
*   - civreghdfe's e(partial_r2_k) wrong (ivreghdfe posts no
*     e(partial_r2_k), so the comparator compared a missing value with
*     anything);
*   - Hansen's J wrong under vce(robust) (only e(sargan) was compared, and
*     ivreghdfe posts it only without robust or cluster);
*   - an orthog() statistic the reference leaves missing (it was skipped).
* Each mutation must be reported, and a faithful stand-in must pass.
do "tests/stata/lib/validate_setup.do"

* _ecmut_verdict name reject : command
* runs the command with the counters reset and records whether it reported a
* failure (or stopped) and whether that was expected
capture program drop _ecmut_verdict
program define _ecmut_verdict
    gettoken name 0 : 0
    gettoken reject 0 : 0
    gettoken colon 0 : 0
    reset_counters
    capture noisily `0'
    local rejected = (_rc != 0 | $TESTS_FAILED != 0)
    reset_counters
    global ECMUT_N = $ECMUT_N + 1
    global ECMUT_NAME_$ECMUT_N `"`name'"'
    global ECMUT_OK_$ECMUT_N = (`rejected' == `reject')
end
global ECMUT_N = 0

* _ecmut_rename from to: reposts e(b) and e(V) with the column (and V's row)
* name from replaced by to
capture program drop _ecmut_rename
program define _ecmut_rename, eclass
    args from to
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colfullnames `b'
    local names : subinstr local names "`from'" "`to'", word
    matrix colnames `b' = `names'
    matrix colnames `V' = `names'
    matrix rownames `V' = `names'
    ereturn repost b = `b' V = `V', rename
end

* The stand-ins run the reference command, then the mutation in $ECMUT
capture program drop creghdfe
program define creghdfe, eclass
    reghdfe `0'
    _ecmut_mutate
end

capture program drop cqreg
program define cqreg, eclass
    qreg `0'
    _ecmut_mutate
end

* civreghdfe: ivreghdfe with civreghdfe's e(partial_r2_k) posting
capture program drop civreghdfe
program define civreghdfe, eclass
    ivreghdfe `0'
    capture confirm matrix e(first)
    if !_rc {
        tempname f
        matrix `f' = e(first)
        local pr2 = rownumb(`f', "pr2")
        forvalues k = 1/`=colsof(`f')' {
            local v = `f'[`pr2', `k']
            if "$ECMUT" == "pr2" & `k' == 1 local v = `v' / 2
            ereturn scalar partial_r2_`k' = `v'
        }
        if "$ECMUT" == "first" {
            matrix `f'[`pr2', 1] = `f'[`pr2', 1] / 2
            ereturn matrix first = `f'
        }
    }
    if "$ECMUT" == "j" ereturn scalar j = 2 * e(j)
    if inlist("$ECMUT","rankxx","rankzz","rankV","rankS") ereturn scalar $ECMUT = e($ECMUT) + 1
    _ecmut_mutate
    ereturn local cmd "civreghdfe"
end

capture program drop _ecmut_mutate
program define _ecmut_mutate, eclass
    local a : word 1 of $ECMUT_SWAP
    local b : word 2 of $ECMUT_SWAP
    if "$ECMUT" == "swap" {
        _ecmut_rename `a' __ecmut_tmp
        _ecmut_rename `b' `a'
        _ecmut_rename __ecmut_tmp `b'
    }
    if "$ECMUT" == "base" _ecmut_rename 1b.rep78 1.rep78
end

sysuse auto, clear
global ECMUT_SWAP mpg weight
foreach m in correct swap base {
    global ECMUT `m'
    local reject = ("`m'" != "correct")
    _ecmut_verdict "assert_same_reghdfe: `m'" `reject' : ///
        assert_same_reghdfe price mpg weight i.rep78, absorb(foreign) testname("mutation `m'")
    _ecmut_verdict "assert_same_qreg: `m'" `reject' : ///
        assert_same_qreg price mpg weight i.rep78, testname("mutation `m'")
}

clear
set seed 20261210
set obs 500
gen firm = ceil(_n / 10)
gen double z1 = rnormal()
gen double z2 = rnormal()
gen double z3 = rnormal()
gen double x_exog = rnormal()
gen double u = rnormal()
gen double x_endog = z1 + z2 + z3 + u + rnormal()
gen double x_endog2 = z1 - z2 + rnormal()
gen double y = x_endog + x_exog + u + rnormal()
global ECMUT_SWAP x_endog x_exog
foreach m in correct pr2 first {
    global ECMUT `m'
    _ecmut_verdict "assert_same_ivreghdfe ffirst: `m'" `=("`m'" != "correct")' : ///
        assert_same_ivreghdfe y (x_endog x_endog2 = z1 z2 z3) x_exog, absorb(firm) ffirst testname("mutation `m'")
}
foreach m in correct j swap rankxx rankzz rankV rankS {
    global ECMUT `m'
    _ecmut_verdict "assert_same_ivreghdfe robust: `m'" `=("`m'" != "correct")' : ///
        assert_same_ivreghdfe y (x_endog x_endog2 = z1 z2 z3) x_exog, absorb(firm) vce(robust) testname("mutation `m'")
}
gen double collinear = 2*x_exog
foreach m in correct rankxx rankzz rankV rankS {
    global ECMUT `m'
    _ecmut_verdict "assert_same_ivreghdfe collinear: `m'" `=("`m'" != "correct")' : ///
        assert_same_ivreghdfe y (x_endog = z1 z2 z3) x_exog collinear, ///
        absorb(firm) vce(cluster firm) testname("mutation `m'")
}
foreach p in creghdfe cqreg civreghdfe {
    capture program drop `p'
}

* A reference that leaves the orthog() statistic missing: the stand-in for
* ivreghdfe is the real civreghdfe with e(cstat) set missing
capture program drop ivreghdfe
program define ivreghdfe, eclass
    civreghdfe `0'
    * ivreghdfe's names for civreghdfe's e(cstat_p) and e(cstat_df)
    ereturn scalar cstatp = e(cstat_p)
    ereturn scalar cstatdf = e(cstat_df)
    if "$ECMUT" == "missing" {
        ereturn scalar cstat = .
        ereturn scalar cstatp = .
    }
end
foreach m in correct missing {
    global ECMUT `m'
    _ecmut_verdict "assert_same_ivreghdfe orthog(): reference `m'" `=("`m'" != "correct")' : ///
        assert_same_ivreghdfe y (x_endog = z1 z2 z3) x_exog, absorb(firm) orthog(z3) testname("mutation `m'")
}
capture program drop ivreghdfe
global ECMUT
global ECMUT_SWAP

forvalues i = 1/$ECMUT_N {
    if ${ECMUT_OK_`i'} test_pass `"${ECMUT_NAME_`i'}"'
    else test_fail `"${ECMUT_NAME_`i'}"' "the comparator's verdict was not the expected one"
}
do tests/stata/lib/bootstrap_reference.do
capture noisily {
    matrix A = I(2)
    matrix B = 2*I(2)
    bsref_seed_check A A B
    capture bsref_seed_check A A A
    assert _rc
    matrix B[1,1] = .
    capture bsref_seed_check A A B
    assert _rc
}
if _rc test_fail "Bootstrap comparator requires finite different covariance" "r(`=_rc')"
else test_pass "Bootstrap comparator requires finite different covariance"
print_summary "estimate_comparisons"
global CTOOLS_TEST_COMPLETE "checks"
