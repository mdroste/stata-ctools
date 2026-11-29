/* Targeted regression tests for audit findings A01--A17. Run from the root. */
do tests/stata/lib/validate_setup.do
set seed 530467
program p1_sample
    foreach qualifier in "if id<=5" "in 1/5" "if id<=7 in 1/5" {
        foreach pct in 0 100 {
            clear
            set obs 10
            gen id = _n
            gen __csample_keep__ = 123
            csample `pct' `qualifier'
            assert __csample_keep__ == 123
            count if id > 5
            assert r(N) == 5
            assert _N == 5 + (`pct' == 100)*5
        }
    }
end

capture noisily p1_sample
if _rc test_fail "P1 sample" "r(`=_rc')"
else test_pass "P1 sample"
print_summary "qualifiers"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
