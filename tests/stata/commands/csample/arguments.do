/* csample refuses thread counts out of range, and its verbose counts describe
   the current call when nothing is selected. */
do "tests/stata/lib/validate_setup.do"
set seed 612
clear
set obs 20
gen double x = _n
gen double y = x^2
gen double key = 21-_n
gen str8 payload = string(x)
foreach thread in -1 257 {
    capture csample 50, threads(`thread')
    if _rc == 198 test_pass "ASTRA-30 sample rejects threads `thread'"
    else test_fail "ASTRA-30 sample threads" "wrong status"
}
scalar _csample_kept = 999
csample 50 if 0, verbose
if _csample_kept == 0 & _csample_nobs == 0 & _csample_ngroups == 0 & _csample_threads == 0 test_pass "ASTRA-45 empty sample current counts"
else test_fail "ASTRA-45 empty sample" "stale counts"
print_summary "csample arguments"
global CTOOLS_TEST_COMPLETE "checks"
