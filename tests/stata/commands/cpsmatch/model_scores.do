* A change in the last bit of a model prediction can change the donor.
* Compare to Stata's fitted scores and to matching on those scores directly.
do tests/stata/lib/validate_setup.do
clear
set seed 33292
set obs 105000
generate double x = rnormal()
generate float z = runiform()
generate byte w = mod(_n, 3)
generate byte d = runiform() < invlogit(.45*x + .2*w - z)
generate double y = d + x + z + rnormal()
generate str100 unused = "wide record"
tempfile original want
quietly save `original'
foreach model in logit probit {
    foreach sample in full partial {
        capture noisily {
            quietly use `original', clear
            local qual
            if "`sample'" == "partial" {
                replace x = . if mod(_n, 17) == 0
                replace y = . if mod(_n, 31) == 0
                local qual if w != 1
            }
            quietly `model' d x z w if !missing(y) & ("`sample'" == "full" | w != 1), nolog
            quietly predict double expected if e(sample)
            quietly cpsmatch d, pscore(expected) outcome(y) common neighbor(5) ate threads(1)
            matrix results = r(table)
            quietly save `want', replace
            drop _pscore _id _treated _support _weight _nn _n1 _n2 _n3 _n4 _n5 _pdif _y
            quietly cpsmatch d x z w `qual', outcome(y) `model' common neighbor(5) ate threads(4)
            assert mreldif(results, r(table)) == 0
            assert _pscore == expected
            cf _all using `want'
        }
        if _rc test_fail "`model' scores, donors and effects, `sample' sample" "r(`=_rc')"
        else test_pass "`model' scores, donors and effects, `sample' sample"
    }
}
print_summary "cpsmatch model scores"
global CTOOLS_TEST_COMPLETE "checks"
