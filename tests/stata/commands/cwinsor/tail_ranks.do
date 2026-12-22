do tests/stata/lib/validate_setup.do
set seed 927431
set obs 131072
generate double x = floor(100000 * runiform()) / 8
foreach shape in random tied biased missing {
    if "`shape'" == "tied" quietly replace x = mod(_n, 23)
    * The regular sample alternates between extremes, with almost all
    * observations strictly inside its proposed bounds.
    if "`shape'" == "biased" quietly replace x = cond(mod(_n - 1, 512), x, cond(mod(_n - 1, 1024), -1000, 1000))
    if "`shape'" == "missing" quietly replace x = .a if mod(_n - 1, 512) == 0
    foreach cuts in "0 100" "1 99" "12.5 87.5" "50 50" "49.9999 50" "0 0" "100 100" {
        quietly gstats winsor x, cuts(`cuts') gen(ref)
        quietly cwinsor x, compat(gstats) cuts(`cuts') gen(got)
        * exact, missing codes included: gstats winsor keeps .a, and so does
        * compat(gstats)
        capture assert got == ref
        if _rc test_fail "gstats tail ranks `shape' cuts(`cuts')" "r(`=_rc')"
        else test_pass "gstats tail ranks `shape' cuts(`cuts')"
        drop got ref
    }
}
print_summary "cwinsor tail ranks"
global CTOOLS_TEST_COMPLETE "checks"
