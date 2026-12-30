* The default in-place path writes only the tails. Compare with a full
* write and exercise rollback both during the write and after it.
do "tests/stata/lib/validate_setup.do"
quietly {
    set seed 39179
    set obs 131073
    gen double x = cond(mod(_n, 31), rnormal(), .a)
    gen float y = cond(mod(_n, 19), runiform(), .z)
    gen byte keep = mod(_n, 7) != 0
    foreach opt in "" trim {
        clonevar a = x
        clonevar b = y
        foreach phase in store post {
            global CTOOLS_cwinsor_fault `phase'
            capture cwinsor a b if keep, cuts(1 99) replace `opt' threads(4)
            local rc = _rc
            macro drop CTOOLS_cwinsor_fault
            capture assert `rc' == cond("`phase'" == "store", 920, 1) & a == x & b == y
            if _rc test_fail "cwinsor rollback `phase' `opt'" "rc=`rc' or data changed"
            else test_pass "cwinsor rollback `phase' `opt'"
        }
        clonevar c = x
        clonevar d = y
        capture noisily {
            cwinsor a b if keep, cuts(1 99) replace `opt' threads(4)
            cwinsor c d if keep, cuts(1 99) replace `opt' fast threads(1)
            assert a == c & b == d
            assert a == x & b == y if !keep
            count if a != x | b != y
            assert r(N) > 0
        }
        if _rc test_fail "cwinsor in-place tails `opt'" "r(`=_rc')"
        else test_pass "cwinsor in-place tails `opt'"
        drop a b c d
    }
}
print_summary "cwinsor in-place tails"
global CTOOLS_TEST_COMPLETE "checks"
