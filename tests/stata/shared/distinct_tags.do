* Tag the first selected row of each tuple and count the same tuples.
do "tests/stata/lib/validate_setup.do"
quietly {
    clear
    set seed 81613
    set obs 100003
    gen long id = _n
    gen int a = runiformint(-128, 128)
    gen int b = runiformint(31, 127)
    gen byte keep = mod(id, 7) != 0
    gen double sparse = mod(id * 7919, 40009) + .25
    gen str12 text = "key" + string(sparse, "%09.2f")
    replace sparse = .z if mod(id, 101) == 0
    replace text = "" if mod(id, 157) == 0
    foreach keys in "a" "a b" "sparse text" {
        foreach opt in "" missing {
            gen byte selected = keep
            if "`opt'" == "" markout selected `keys', strok
            bysort `keys' (id): gen byte first = selected & sum(selected) == 1
            sort id
            count if first
            local groups = r(N)
            count if selected
            local rows = r(N)
            foreach threads in 1 4 {
                capture noisily {
                    cegen got = tag(`keys') if keep, `opt' threads(`threads')
                    assert got == first
                    drop got
                    cdistinct `keys' if keep, joint `opt' threads(`threads')
                    assert r(N) == `rows' & r(ndistinct) == `groups'
                    assert id == _n
                }
                if _rc test_fail "distinct and tag `keys' `opt' threads(`threads')" "r(`=_rc')"
                else test_pass "distinct and tag `keys' `opt' threads(`threads')"
                capture drop got
            }
            drop selected first
        }
    }
}
print_summary "distinct counts and first observations"
global CTOOLS_TEST_COMPLETE "checks"
