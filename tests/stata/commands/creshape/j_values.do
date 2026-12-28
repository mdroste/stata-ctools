do "tests/stata/lib/validate_setup.do"
* j() values that are not in the data: reshape's r(2000), data unchanged
clear
input id j x
1 1 10
1 2 20
end
capture creshape wide x, i(id) j(j 3 4)
local rc = _rc
capture assert `rc'==2000 & _N==2 & x[1]==10 & x[2]==20
if _rc test_fail "j() values absent from the data: r(2000), data unchanged" "r(`rc')"
else test_pass "j() values absent from the data: r(2000), data unchanged"
* Duplicate values must name one column in both the dense and sparse
* lookup paths. Preserve the sole explicit padded spelling.
foreach hi in 2 100000 {
    foreach list in "1 01" "01 1" "1 1" "01" {
        clear
        set obs 4
        gen id = ceil(_n / 2)
        gen j = cond(mod(_n, 2), 1, `hi')
        gen x = _n * 10
        local first = cond("`list'" == "01", "x01", "x1")
        capture noisily {
            quietly creshape wide x, i(id) j(j `list' `hi')
            assert _N == 2 & c(k) == 3
            assert `first' == 20 * id - 10 & x`hi' == 20 * id
            quietly creshape long
            assert _N == 4 & c(k) == 3
            assert id == ceil(_n / 2) & j == cond(mod(_n, 2), 1, `hi') & x == _n * 10
        }
        if _rc test_fail "wide j(`list' `hi') round trip" "r(`=_rc')"
        else test_pass "wide j(`list' `hi') round trip"
    }
}
foreach hold in 0 1 {
    clear
    set obs 8
    gen id__HOLD__key = ceil(_n / 2)
    gen j = 2 - mod(_n, 2)
    gen x__HOLD__test = 10 * _n
    if `hold' quietly regress x__HOLD__test j
    capture noisily {
        quietly creshape wide x__HOLD__test, i(id__HOLD__key) j(j)
        assert x__HOLD__test1 == 20 * _n - 10 & x__HOLD__test2 == 20 * _n
        quietly creshape long
        assert _N == 8 & x__HOLD__test == 10 * _n
        if `hold' assert e(N) == 8
    }
    if _rc test_fail "stub and identifier containing __HOLD__, estimates `hold'" "r(`=_rc')"
    else test_pass "stub and identifier containing __HOLD__, estimates `hold'"
}
print_summary "creshape j() values"
global CTOOLS_TEST_COMPLETE "checks"
