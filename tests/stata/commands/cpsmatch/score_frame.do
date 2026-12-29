* Unused columns must not change the score model, its exclusions or the
* matching order. Compare the same fit on narrow and wide records.
do tests/stata/lib/validate_setup.do
set seed 58210
clear
set obs 120000
generate double x = rnormal()
generate float z = rnormal()
generate byte d = runiform() < invlogit(.3*x - .2*z)
generate float y = x + z + d
generate byte predicts = mod(_n, 83) == 0
replace d = 1 if predicts
tempfile input expected original
quietly save `original'
foreach model in logit probit {
    quietly use `original', clear
    local sample
    if "`model'" == "probit" {
        replace y = . if mod(_n, 29) == 0
        local sample if x < 2
    }
    quietly save `input', replace
    foreach rhs in "x z" "x z predicts" {
        capture noisily {
            quietly use `input', clear
            quietly cpsmatch d `rhs' `sample', outcome(y) `model' neighbor(3) ate threads(1)
            matrix want = r(table)
            local fmt : format _pscore
            quietly save `expected', replace
            quietly use `input', clear
            generate str120 unused = "wide record"
            quietly cpsmatch d `rhs' `sample', outcome(y) `model' neighbor(3) ate threads(4)
            assert mreldif(want, r(table)) == 0
            assert "`: format _pscore'" == "`fmt'"
            assert unused == "wide record"
            drop unused
            cf _all using `expected'
        }
        if _rc test_fail "matching with wide records, `model' `rhs'" "r(`=_rc')"
        else test_pass "matching with wide records, `model' `rhs'"
    }
}
print_summary "cpsmatch score frame"
global CTOOLS_TEST_COMPLETE "checks"
