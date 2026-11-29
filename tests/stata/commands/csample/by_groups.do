/* Targeted regression tests for audit findings A18--A29. */
do tests/stata/lib/validate_setup.do
set seed 516083
program p2_sample_by
    foreach pct in 30 100 {
        clear
        set obs 100
        gen long id = _n
        gen byte g = ceil(_n/10)
        tempfile data expected
        save `data'
        sample `pct', by(g)
        collapse (count) n=id, by(g)
        save `expected'
        use `data', clear
        csample `pct', by(g)
        collapse (count) n=id, by(g)
        cf _all using `expected'
    }
end

capture noisily p2_sample_by
if _rc test_fail "A18-A29: sample_by" "r(`=_rc')"
else test_pass "A18-A29: sample_by"
print_summary "by_groups"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
