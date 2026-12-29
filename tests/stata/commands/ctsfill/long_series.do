* Worker boundaries within a panel do not terminate it or start a new
* lead-in. Every boundary crosses a gap, including in a single series.
do tests/stata/lib/validate_setup.do
tempfile source expected
foreach panel in 0 1 {
    clear
    set obs 100008
    generate long id = _n
    generate byte p = 1 + (_n > 90001)
    generate long t = 2*_n
    generate double v = cond(mod(_n, 7), -_n, .z)
    generate str12 text = string(_n)
    local keys t
    local opts
    if `panel' {
        replace t = 2*(_n - 90000) if p == 2
        local keys p t
        local opts full
    }
    quietly tsset `keys'
    quietly save `source', replace
    quietly tsfill, `opts'
    generate byte added = missing(id)
    quietly save `expected', replace
    foreach threads in 1 4 {
        quietly use `source', clear
        capture noisily {
            quietly ctsfill, `opts' threads(`threads') generate(added)
            assert "`: sortedby'" == "`keys'"
            cf _all using `expected'
        }
        if _rc test_fail "long series, `keys' threads(`threads')" "r(`=_rc')"
        else test_pass "long series, `keys' threads(`threads')"
    }
}
print_summary "ctsfill long series"
global CTOOLS_TEST_COMPLETE "checks"
