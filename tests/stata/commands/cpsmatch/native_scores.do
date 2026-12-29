* A native score fit may round differently. Check every donor and effect
* against matching on Stata's predictions, including near-tied scores.
do tests/stata/lib/validate_setup.do
clear
set seed 95183
set obs 140000
generate long id = _n
generate double x = rnormal()
generate float z = rnormal()
generate byte d = runiform() < invlogit(.2*x - .1*z)
generate double y = x + z + d + rnormal()
tempfile original inputs expected
quietly save `original'
foreach model in logit probit {
    foreach design in ordinary restricted close boundary {
        capture noisily {
            quietly use `original', clear
            local qual
            local opts neighbor(1)
            if "`design'" == "restricted" {
                local qual if id > 500
                local opts neighbor(5) ate
                replace y = . if mod(id, 23) == 0
                replace x = . if mod(id, 31) == 0
            }
            if "`design'" == "close" {
                * Triplets contain a target between two controls whose
                * fitted probabilities differ by only a few ulps.
                replace x = (ceil(id/3)-1250)/500 + (mod(id,3)-1)*1e-15 in 1/7500
                replace z = 0 in 1/7500
                replace d = mod(id,3)==1 in 1/7500
            }
            if "`design'" == "boundary" {
                * Distinct scores, but donors five and six almost equidistant.
                local opts neighbor(5)
                replace x = sign(x)*(abs(x)+.01)
                replace z = 0
                replace d = id == 1 in 1/7
                replace x = (id-1)*2e-8 in 1/6
                replace x = -1e-7 in 7
                replace z = .01*rnormal() if id > 7
            }
            quietly `model' d x z if !missing(y) & ("`design'" != "restricted" | id > 500), nolog
            quietly predict double reference if e(sample)
            quietly save `inputs', replace
            quietly cpsmatch d, pscore(reference) outcome(y) `opts' threads(1)
            matrix want = r(table)
            quietly save `expected', replace
            quietly use `inputs', clear
            quietly cpsmatch d x z `qual', `model' outcome(y) `opts' threads(4)
            assert mreldif(want, r(table)) == 0
            assert missing(_pscore) == missing(reference)
            assert reldif(_pscore, reference) < 10^(-$DEFAULT_SIGFIGS) if !missing(reference)
            if inlist("`design'", "close", "boundary") {
                cf _all using `expected'
            }
            else {
                drop _pdif _pscore
                cf _all using `expected'
            }
        }
        if _rc test_fail "`model' matched observations and effects, `design'" "r(`=_rc')"
        else test_pass "`model' matched observations and effects, `design'"
    }
}
print_summary "cpsmatch native propensity scores"
global CTOOLS_TEST_COMPLETE "checks"
