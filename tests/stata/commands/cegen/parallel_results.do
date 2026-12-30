* Compare parallel output with independently ordered rows and serial sums.
do "tests/stata/lib/validate_setup.do"
quietly {
    clear
    set obs 100003
    set seed 92071
    gen long id = _n
    gen int g = mod(id, 127) - 50
    gen int h = 2 * runiformint(-36, 36)
    gen double x = cond(mod(id, 5), h, 0)
    replace x = .z if mod(id, 11) == 0
    replace x = .a if mod(id, 13) == 0
    gen byte keep = mod(id, 17) != 0

    * Leave gaps in both dimensions of the key space.
    capture noisily {
        egen long expected = group(g h) if keep
        cegen long got = group(g h) if keep, threads(4)
        assert expected == got & id == _n
    }
    if _rc test_fail "number occupied integer tuples in key order" "r(`=_rc')"
    else test_pass "number occupied integer tuples in key order"
    capture drop expected got

    * The long tie at zero spans several partitions. With by(), stable
    * ranks within a tie must follow the original observation numbers.
    foreach key in "" g {
        local by
        if "`key'" != "" local by by(g)
        sort `key' x id
        gen long pos = _n if x < .
        if "`key'" != "" by g: replace pos = _n if x < .
        by `key' x: gen double mid = (pos[1] + pos[_N]) / 2
        sort id
        capture noisily {
            cegen double u = rank(x), unique `by' threads(4)
            cegen double r = rank(x), `by' threads(4)
            assert u == pos & r == mid & id == _n
        }
        if _rc test_fail "tied and unique ranks `by'" "r(`=_rc')"
        else test_pass "tied and unique ranks `by'"
        capture drop u r
        drop pos mid
    }

    replace x = rnormal() if x < .
    replace x = .z if g == 2
    foreach fn in sd std skew kurt mdev {
        capture noisily {
            cegen double serial = `fn'(x) if keep, by(g) threads(1)
            cegen double parallel = `fn'(x) if keep, by(g) threads(4)
            assert serial == parallel & id == _n
        }
        if _rc test_fail "exact grouped `fn' with missing values" "r(`=_rc')"
        else test_pass "exact grouped `fn' with missing values"
        capture drop serial parallel
    }
}
print_summary "cegen parallel results"
global CTOOLS_TEST_COMPLETE "checks"
