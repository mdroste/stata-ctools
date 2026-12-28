* A percent sign in one worker's slice affects the entire selected column.
* The adjacent column keeps its extended missing values and its own type.
do "tests/stata/lib/validate_setup.do"
capture noisily {
    clear
    set obs 32768
    gen str32 s = "  -12_345.6789012345  "
    replace s = "  .12345678901234567" in 1
    replace s = "1.8e38" in 2
    replace s = ".a" in 3
    replace s = "1 2" in 4
    replace s = "100%" in l
    gen str8 t = cond(_n == 3, ".z", "100")
    quietly destring s t, gen(a b) percent float force ignore("_")
    quietly cdestring s t, gen(x y) percent float force ignore("_") threads(4)
    assert x == a & y == b
    assert x[2] == . & x[3] == . & x[4] == . & y[3] == .z
    assert "`: type x'" == "`: type a'" & "`: type y'" == "`: type b'"
    assert scalar(_cdestring_n_failed) == 2
    assert scalar(_cdestring_n_converted) == 2 * _N - 2
    quietly cdestring s if _n < _N, gen(z) percent force ignore("_") threads(4)
    assert z[1] == real(".12345678901234567") & z[3] == .a
    assert z[5] == real("-12345.6789012345") & z[_N] == .
}
if _rc test_fail "fixed decimals and column-specific percent conversion" "r(`=_rc')"
else test_pass "fixed decimals and column-specific percent conversion"

print_summary "cdestring fixed decimals"
global CTOOLS_TEST_COMPLETE "checks"
