do tests/stata/lib/validate_setup.do
clear
set obs 65537
set seed 41136
gen double q = runiform()

* Start and stop inside mt64 blocks. Exercise both rejection and direct
* mappings, including constants that consume no words and a partial range.
foreach threads in 1 4 {
    quietly ctools, threads(`threads')
    foreach exp in "runiform(-3,7.5)" "runiformint(1,6)" "runiformint(1,8)" ///
        "runiformint(-1.5,8.1)" "rexponential(2)" "rlogistic()" "rlogistic(3)" ///
        "rlogistic(2,3)" "rlogistic(2,3) in 113/55000" "q + rexponential(3)" ///
        "q if rlogistic()>.5" "runiform(1,1)" "rexponential(.)" "rlogistic(5,0)" {
        capture noisily {
            local start = c(rngstate)
            quietly generate double expected = `exp'
            local finish = c(rngstate)
            set rngstate `start'
            quietly cgenerate double actual = `exp'
            assert actual == expected
            assert c(rngstate) == "`finish'"
        }
        if _rc test_fail "`exp' with `threads' threads" "r(`=_rc')"
        else test_pass "`exp' with `threads' threads"
        capture drop expected
        capture drop actual
    }
}
print_summary "fixed-argument random draws"
global CTOOLS_TEST_COMPLETE "checks"
