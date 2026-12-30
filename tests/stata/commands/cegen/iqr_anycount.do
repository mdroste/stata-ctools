do "tests/stata/lib/validate_setup.do"
quietly {
    clear
    set seed 59381

    * Group sizes 1 through 480 exercise all four quartile remainders.
    set obs 115440
    gen long id = _n
    gen int g = ceil((sqrt(8 * id + 1) - 1) / 2)
    gen double x = rnormal()
    replace x = round(x) if mod(g, 7) == 0
    replace x = 1 if mod(g, 11) == 0
    replace x = .a if mod(g, 13) == 0
    replace x = .z if mod(id, 17) == 0
    gen byte include = mod(id, 19) != 0
    gen double shuffle = runiform()
    egen double ref = iqr(x) if include, by(g)
    foreach layout in sorted shuffled {
        if "`layout'" == "sorted" sort g x id
        else sort shuffle id
        capture noisily {
            cegen double serial = iqr(x) if include, by(g) threads(1)
            cegen double parallel = iqr(x) if include, by(g) threads(4)
            assert ref == serial & ref == parallel
        }
        if _rc test_fail "grouped iqr with `layout' rows" "r(`=_rc')"
        else test_pass "grouped iqr with `layout' rows"
        capture drop serial parallel
    }

    * Eight distinct values use column blocks. Nine use binary search.
    gen byte y = mod(id, 9) - 4
    foreach list in "1 1 1" "-4/3 -1 0" "-4/4 -1 0" {
        capture noisily {
            egen expected = anycount(x y) if include, values(`list')
            cegen got = anycount(x y) if include, values(`list') threads(4)
            assert expected == got
            assert "`: type got'" == "`: type expected'"
        }
        if _rc test_fail "anycount with values(`list')" "r(`=_rc')"
        else test_pass "anycount with values(`list')"
        capture drop expected got
    }

    * Count repetitions across sources. A large upper bound alone must
    * not cause promotion when the observed maximum still fits in a byte.
    keep in 1/100
    replace x = 1
    replace y = 1
    local ones
    forvalues j = 1/50 {
        local ones `ones' 1
    }
    capture noisily {
        cegen atlimit = anycount(x y), values(`ones')
        cegen over = anycount(x y), values(`ones' 1)
        cegen fits = anycount(x y), values(`ones' 0)
        assert atlimit == 100 & "`: type atlimit'" == "byte"
        assert over == 102 & "`: type over'" == "int"
        assert fits == 100 & "`: type fits'" == "byte"
    }
    if _rc test_fail "anycount byte promotion" "r(`=_rc')"
    else test_pass "anycount byte promotion"
}
print_summary "cegen grouped iqr and anycount"
global CTOOLS_TEST_COMPLETE "checks"
