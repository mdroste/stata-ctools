do "tests/stata/lib/validate_setup.do"

* Changing the order of groups leaves draw order within groups and the
* final RNG state unchanged. A marker alone must give the same draws as
* restricting the dataset before sampling.
clear
quietly set obs 20480
gen long id = _n
gen byte g = floor(mod(id, 64)/4)
gen str1 s = string(mod(id, 4))
gen long cl = 1000 * mod(id, 64) + floor((id-1)/256)
gen byte eligible = mod(id, 5) != 0
gen double w = 0
tempfile base expected
quietly save `base'
foreach mode in sample strata cluster marker_sample marker_boot {
    capture noisily {
        foreach variant in base alternative {
            quietly use `base', clear
            local marked if eligible
            if "`variant'" == "alternative" {
                if substr("`mode'", 1, 6) == "marker" {
                    quietly keep if eligible
                    local marked
                }
                else sort g s cl id
            }
            set seed 77126
            if "`mode'" == "sample" csample `marked', count(20) by(g s)
            if "`mode'" == "strata" cbsample 20 `marked', strata(g s) weight(w)
            if "`mode'" == "cluster" cbsample 20 `marked', strata(g s) cluster(cl) weight(w)
            if "`mode'" == "marker_sample" csample `marked', count(2000)
            if "`mode'" == "marker_boot" cbsample 2000 `marked', weight(w)
            local state_`variant' = c(rngstate)
            if substr("`mode'", 1, 6) == "marker" quietly keep if eligible
            sort id
            if "`variant'" == "base" quietly save `expected', replace
            else cf _all using `expected'
        }
        assert "`state_base'" == "`state_alternative'"
    }
    if _rc test_fail "stable `mode' draws and RNG state" "r(`=_rc')"
    else test_pass "stable `mode' draws and RNG state"
}
print_summary "sampling permutation and selection"
global CTOOLS_TEST_COMPLETE "checks"
