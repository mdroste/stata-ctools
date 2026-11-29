/* Regression contracts for the 21 SEP24_ASTRA_AUDIT findings. */
do tests/stata/lib/validate_setup.do
capture noisily {
    foreach n in 31 32 100 30000 {
        clear
        set obs `n'
        gen str8 key = cond(mod(_n,3)==0,"",cond(mod(_n,2),"az","ba"))
        gen long row = _n
        csort key, algorithm(merge) nosortedby threads(2)
        assert key >= key[_n-1] if _n > 1
        assert row > row[_n-1] if _n > 1 & key == key[_n-1]
    }
}
if _rc test_fail "A12 merge lexicographic order and stable ties" "r(`=_rc')"
else test_pass "A12 merge lexicographic order and stable ties"
print_summary "stable_ties"
if $TESTS_FAILED > 0 exit 9
    global CTOOLS_TEST_COMPLETE "checks"
