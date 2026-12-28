* Compare a plugin qualifier with Stata's marker on the same incomplete
* rows. Also compare an unfilled binary marker with an explicit all-rows if.
do tests/stata/lib/validate_setup.do
clear
set seed 9183
quietly set obs 100100
gen int g = ceil(_n / 100)
gen str4 tag = cond(mod(_n, 4), "yes", "no")
gen double z = rnormal()
gen double x = .5*z + rnormal()
gen double y = .25*x + rnormal()
gen byte d = y > 0
gen int p = rpoisson(exp(.1*x))
replace x = .z if mod(_n, 211) == 1
gen byte allrows = 1
local prior : copy global CTOOLS_mark
foreach cmd in cregress creghdfe civreghdfe cppmlhdfe clogistic cprobit {
    local model y x
    local fe absorb(g)
    if "`cmd'" == "civreghdfe" local model y (x=z)
    if "`cmd'" == "cppmlhdfe" local model p x
    if inlist("`cmd'", "clogistic", "cprobit") local model d x
    if inlist("`cmd'", "cregress", "clogistic", "cprobit") local fe
    capture noisily {
        global CTOOLS_mark stata
        quietly `cmd' `model' if tag == "yes" & z < 1 in 15/-2, `fe' threads(1)
        matrix b = e(b)
        matrix V = e(V)
        gen byte used = e(sample)
        global CTOOLS_mark
        quietly `cmd' `model' if tag == "yes" & z < 1 in 15/-2, `fe' threads(1)
        assert used == e(sample)
        assert mreldif(b, e(b)) == 0 & mreldif(V, e(V)) == 0
        if inlist("`cmd'", "clogistic", "cprobit") {
            quietly `cmd' `model', threads(1)
            matrix b = e(b)
            matrix V = e(V)
            replace used = e(sample)
            quietly `cmd' `model' if allrows, threads(1)
            assert used == e(sample)
            assert mreldif(b, e(b)) == 0 & mreldif(V, e(V)) == 0
        }
    }
    if _rc test_fail "`cmd' qualifier and screened sample" "r(`=_rc')"
    else test_pass "`cmd' qualifier and screened sample"
    capture drop used
}
global CTOOLS_mark `macval(prior)'
print_summary "estimator sample markers"
global CTOOLS_TEST_COMPLETE "checks"
