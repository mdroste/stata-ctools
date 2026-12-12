* cineq by() in decomposition modes
do tests/stata/lib/validate_setup.do

capture noisily {
    foreach ref in ineqdeco ineqdec0 {
        foreach wt in "" "[aw=w]" {
            clear
            set obs 12
            generate double x = _n
            generate byte g = mod(_n,2)
            replace g = . in 1
            generate w = 1 + mod(_n,3)
            if "`ref'" == "ineqdec0" replace x = 0 in 3
            quietly `ref' x `wt', by(g)
            local levels "`r(levels)'"
            local stats N mean ge2 ge2_0 ge2_1 mean_0 mean_1 within_ge2 between_ge2
            foreach v of local stats {
                local expected_`v' = r(`v')
            }
            cineq x `wt', by(g) compat(`ref') noprint
            assert r(N) == 11 & "`r(levels)'" == "`levels'"
            foreach v of local stats {
                assert reldif(r(`v'), `expected_`v'') < $DEFAULT_TOL
            }
        }
    }
}
if _rc test_fail "by() selects the same decomposition, subgroup levels and sample as each reference" "r(`=_rc')"
else test_pass "by() selects the same decomposition, subgroup levels and sample as each reference"

capture noisily {
    clear
    set obs 12
    generate double x = _n
    generate byte g = cond(_n==1, ., mod(_n,2))
    cineq x, by(g) noprint
    assert r(N) == 12 & r(N_groups) == 3 & missing(r(within_ge2))
    foreach spec in "by(g) bygroup(g)" "by(g x)" "nonpositive" {
        capture cineq x, compat(ineqdeco) `spec' noprint
        assert _rc == 198
    }
}
if _rc test_fail "separate estimates still include missing keys and conflicting modes are rejected" "r(`=_rc')"
else test_pass "separate estimates still include missing keys and conflicting modes are rejected"

print_summary "cineq by() in decomposition modes"
global CTOOLS_TEST_COMPLETE "checks"
