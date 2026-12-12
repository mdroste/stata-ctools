/* crangestat refuses thread counts out of range, takes extended missing
   values as unbounded constant bounds, and runs flexible statistics alone
   with verbose. */
do "tests/stata/lib/validate_setup.do"
set seed 612
clear
set obs 20
gen double x = _n
gen double y = x^2
gen double key = 21-_n
gen str8 payload = string(x)
foreach thread in -1 257 {
    capture crangestat (mean) x, interval(key -1 1) threads(`thread')
    if _rc == 198 test_pass "ASTRA-30 range rejects threads `thread'"
    else test_fail "ASTRA-30 range threads" "wrong status"
}
capture noisily {
    foreach miss in . .a .z {
        crangestat (mean) result=x, interval(key `miss' `miss')
        assert result == 10.5
        drop result
    }
}
if _rc test_fail "ASTRA-29 extended missing constant bounds" "r(`=_rc')"
else test_pass "ASTRA-29 extended missing constant bounds"
capture noisily {
    crangestat (cov) x y, interval(key . .) verbose
    assert !missing(cov_x)
}
if _rc test_fail "ASTRA-28 flexible-only verbose succeeds" "r(`=_rc')"
else test_pass "ASTRA-28 flexible-only verbose succeeds"
print_summary "crangestat argument checks"
global CTOOLS_TEST_COMPLETE "checks"
