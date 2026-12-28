do tests/stata/lib/validate_setup.do
clear
set seed 12893
set obs 2000
gen double x = rnormal()
gen double z = rnormal()
gen byte f = 1 + mod(_n,4)
replace f = . in 16
gen byte y = f==2 if !missing(f)
gen long g = mod(_n,25)
foreach cmd in creghdfe cppmlhdfe {
    local opts = cond("`cmd'"=="creghdfe","residuals","d")
    local stats = cond("`cmd'"=="creghdfe","d dresiduals xbd","response pearson deviance anscombe")
    capture noisily {
        quietly `cmd' 2.f x z, absorb(g) `opts'(s1)
        estimates store indicator
        quietly `cmd' y x z, absorb(g) `opts'(s2)
        foreach stat of local stats {
            predict double ref_`stat' if x<1 in 1/1500, `stat'
        }
        quietly estimates restore indicator
        foreach stat of local stats {
            predict double out if x<1 in 1/1500, `stat'
            assert out == ref_`stat'
            drop out ref_`stat'
        }
        estimates clear
        drop s1 s2
    }
    if _rc test_fail "`cmd' factor outcome after restore" "r(`=_rc')"
    else test_pass "`cmd' factor outcome after restore"
}
print_summary "factor_outcome_prediction"
global CTOOLS_TEST_COMPLETE "checks"
