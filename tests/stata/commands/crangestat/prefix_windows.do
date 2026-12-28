* Prefix sums next to a 1e16 value: single-row windows and excludeself in
* three-row windows stay exact
do "tests/stata/lib/validate_setup.do"
version 16
set seed 9854
clear
set obs 64
gen double x=_n-1
replace x=1e16 in 1
gen key=_n
capture noisily {
    crangestat (mean) m=x (sum) s=x, interval(key 0 0)
    assert m==x & s==x
}
if _rc test_fail "single-row windows return each value next to 1e16" "r(`=_rc')"
else test_pass "single-row windows return each value next to 1e16"
capture noisily {
    crangestat (mean) m2=x (sum) s2=x, interval(key -1 1) excludeself
    assert m2==x & s2==2*x if inrange(_n,3,63)
}
if _rc test_fail "excludeself sums stay exact once 1e16 leaves the window" "r(`=_rc')"
else test_pass "excludeself sums stay exact once 1e16 leaves the window"
* The prefix group starts at a nonzero value outside the query. The two
* large terms cancel exactly, independently of which summation path runs.
foreach rows in 63 64 65 {
    foreach sign in -1 1 {
        clear
        set obs `rows'
        gen t = _n
        gen double x = 1
        quietly replace x = `sign' * 1e16 in 2
        quietly replace x = -`sign' * 1e16 in 3
        gen byte w = 1
        foreach wt in "" "[fw=w]" {
            foreach exclude in "" "excludeself" "excludeby(t)" {
                local row = cond("`exclude'" == "", 3, 4)
                local low = 2 - `row'
                capture noisily {
                    crangestat (sum) alone=x `wt', interval(t `low' 0) `exclude'
                    crangestat (sum) s=x (mean) m=x (count) n=x `wt', interval(t `low' 0) `exclude'
                    assert alone == 0 & s == 0 & n == 2 & s == m * n in `row'
                }
                if _rc test_fail "exact cancellation `rows' `sign' `wt' `exclude'" "r(`=_rc')"
                else test_pass "exact cancellation `rows' `sign' `wt' `exclude'"
                capture drop alone s m n
            }
        }
    }
}
print_summary "crangestat prefix windows"
global CTOOLS_TEST_COMPLETE "checks"
