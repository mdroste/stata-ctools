* cpsmatch reference donor multiplicities
do tests/stata/lib/validate_setup.do

capture noisily {
    foreach opts in "n(2) ties" "n(1) ties ate" "n(2) ties ate ai(2)" "noreplacement" {
        clear
        set obs 18
        gen byte g = mod(_n,2)
        gen double ps = _n/19
        gen double x = ceil(_n/2)
        tempfile expected
        preserve
        quietly psmatch2 g, p(ps) out(x) `opts'
        tempname tab
        matrix `tab' = r(table)
        foreach s in att atu ate seatt seatu seate {
            local ref_`s' = r(`s')
        }
        save `expected'
        restore
        quietly cpsmatch g, p(ps) out(x) `opts' compat(psmatch2)
        foreach s in att atu ate seatt seatu seate {
            assert r(`s') == `ref_`s'' | reldif(r(`s'), `ref_`s'') < $DEFAULT_TOL
        }
        assert mreldif(r(table), `tab') < $DEFAULT_TOL
        cf _all using `expected'
    }
}
if _rc test_fail "reference distances reproduce ATT, SEs, matching table and generated variables" "r(`=_rc')"
else test_pass "reference distances reproduce ATT, SEs, matching table and generated variables"

capture noisily {
    clear
    set obs 18
    gen byte g = mod(_n,2)
    gen double _weight = _n/19
    capture cpsmatch g, p(_weight) compat(psmatch2)
    assert _rc == 111 & c(k) == 2
    assert _weight == _n/19
}
if _rc test_fail "reference mode rejects an input that aliases a generated variable" "r(`=_rc')"
else test_pass "reference mode rejects an input that aliases a generated variable"

print_summary "cpsmatch reference donor multiplicities"
global CTOOLS_TEST_COMPLETE "checks"
