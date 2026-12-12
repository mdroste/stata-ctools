* csort algorithm(merge) with threads(2): lexicographic string order with
* ties kept in their original order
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
    global CTOOLS_TEST_COMPLETE "checks"
