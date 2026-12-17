do "tests/stata/lib/validate_setup.do"
set seed 12345
* count() on data with no observations
clear
capture noisily {
    csample, count(0)
    assert _csample_nobs==0 & _csample_kept==0 & _csample_ngroups==0
}
if _rc test_fail "ASTRA-45 zero-row count shortcut" "r(`=_rc')"
else test_pass "ASTRA-45 zero-row count shortcut"

* A selection with no observations, which the plugin finds after the seed
* is drawn: the data, their sort order and the random-number state are left
* as they were, and the counts are zero
capture noisily {
    clear
    set obs 100
    gen x = _n
    gen y = -_n
    sort y
    set seed 99
    local rng_before `c(rngstate)'
    csample 10 if x > 1000
    assert "`c(rngstate)'" == "`rng_before'"
    assert _N == 100 & "`: sortedby'" == "y" & x == 101 - _n
    assert _csample_nobs == 0 & _csample_kept == 0 & _csample_dropped == 0
    assert _csample_ngroups == 0 & _csample_threads == 0
    csample 10 if x > 1000, by(y)
    assert "`c(rngstate)'" == "`rng_before'" & _N == 100
}
if _rc test_fail "empty selection leaves data and RNG state" "r(`=_rc')"
else test_pass "empty selection leaves data and RNG state"
print_summary "csample zero rows"
global CTOOLS_TEST_COMPLETE "checks"
