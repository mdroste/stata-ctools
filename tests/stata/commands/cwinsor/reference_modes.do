* Output policy, storage, grouped sample replacement, and endpoint no-op.
do tests/stata/lib/validate_setup.do
capture noisily {
    foreach mode in winsor2 gstats {
        foreach trim in "" "trim" {
            clear
            set obs 100
            gen double x = _n
            local suffix = cond("`trim'" == "", "_w", "_tr")
            local ref = cond("`mode'" == "winsor2", "winsor2", "gstats winsor")
            `ref' x, cuts(25 75) `trim'
            rename x`suffix' expected
            cwinsor x, compat(`mode') cuts(25 75) `trim'
            assert x == _n
            assert x`suffix' == expected
        }
    }
}
if _rc test_fail "reference modes create the default suffix without changing sources" "r(`=_rc')"
else test_pass "reference modes create the default suffix without changing sources"

capture noisily {
    foreach storage in byte int long float double {
        foreach by in "" "by(g)" {
            foreach trim in "" "trim" {
                foreach wt in "" "[aw=w]" {
                    clear
                    set obs 12
                    gen `storage' x = cond(mod(_n,4)==0,100,mod(_n,4))
                    gen byte g = ceil(_n/4)
                    gen double w = 1 + mod(_n,3)
                    format x %10.2f
                    label var x "Source"
                    gstats winsor x `wt', gen(expected) cuts(25 75) `by' `trim'
                    cwinsor x `wt', gen(actual) compat(gstats) cuts(25 75) `by' `trim'
                    assert expected == actual
                    assert "`: type expected'" == "`: type actual'"
                    assert "`: format expected'" == "`: format actual'"
                    assert `"`: variable label expected'"' == `"`: variable label actual'"'
                }
            }
        }
    }
}
if _rc test_fail "gstats generated values, storage, format and label with and without weights" "r(`=_rc')"
else test_pass "gstats generated values, storage, format and label with and without weights"

capture noisily {
    foreach trim in "" "trim" {
        foreach qualifier in "if x<100" "in 1/3" {
            clear
            set obs 4
            gen double x = cond(_n==4,100,_n)
            gen byte g = 1
            clonevar expected = x
            winsor2 expected `qualifier', by(g) cuts(25 75) replace `trim'
            cwinsor x `qualifier', compat(winsor2) by(g) cuts(25 75) replace `trim'
            assert x == expected
        }
    }
}
if _rc test_fail "winsor2 grouped replace uses the reference outside-sample policy" "r(`=_rc')"
else test_pass "winsor2 grouped replace uses the reference outside-sample policy"

capture noisily {
    clear
    set obs 4
    gen double x = _n
    gen byte g = 1
    gen x_w = 999
    cwinsor x, compat(winsor2) cuts(0 100)
    assert x_w == 999 & x == _n
    drop x_w
    cwinsor x, compat(winsor2) cuts(100 0) by(g) trim
    capture confirm variable x_tr
    assert _rc == 111
    capture cwinsor x, compat(winsor2) suffix(_w) replace
    assert _rc == 198
    cwinsor x, suffix(_w)
    capture cwinsor x, compat(winsor2)
    assert _rc == 111
}
if _rc test_fail "winsor2 no-op, reversed cuts and output validation" "r(`=_rc')"
else test_pass "winsor2 no-op, reversed cuts and output validation"

* compat(winsor2) by() replace turns extended missings into ., as winsor2
capture noisily {
    sysuse auto, clear
    replace price = .a in 1/3
    replace price = .b in 4
    clonevar p2 = price
    quietly winsor2 price, by(foreign) replace
    quietly cwinsor p2, by(foreign) replace compat(winsor2)
    assert price == p2 | (price >= . & p2 >= . & missing(price) == missing(p2))
    count if price != p2
    assert r(N) == 0
}
if _rc test_fail "compat(winsor2) by() replace turns extended missings into ., as winsor2" "r(`=_rc')"
else test_pass "compat(winsor2) by() replace turns extended missings into ., as winsor2"

print_summary "cwinsor reference modes"
global CTOOLS_TEST_COMPLETE "checks"
