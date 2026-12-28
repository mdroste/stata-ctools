do "tests/stata/lib/validate_setup.do"

* Two published columns share row slices. Keep extended missings on both
* sides of every slice boundary, even with a skipped source in between.
clear
set obs 200000
gen str8 s = cond(mod(_n, 5), string(_n), ".a")
gen str3 bad = "bad"
gen str8 t = cond(mod(_n, 7), string(-_n), ".z")
capture noisily {
    quietly cdestring s bad t, gen(a b c) threads(4)
    confirm new variable b
    assert a == cond(mod(_n, 5), _n, .a)
    assert c == cond(mod(_n, 7), -_n, .z)
}
if _rc test_fail "multiple destinations retain extended missings" "r(`=_rc')"
else test_pass "multiple destinations retain extended missings"

print_summary "cdestring row slices"
global CTOOLS_TEST_COMPLETE "checks"
