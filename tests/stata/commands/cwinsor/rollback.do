/* Regression contracts for SEP22_ASTRA_AUDIT.md. No network data required. */
do tests/stata/lib/validate_setup.do
capture noisily {
    sysuse auto, clear
    gen str8 group = cond(foreign, "foreign", "domestic")
    clonevar price_before = price
    cwinsor price, suffix(_w) by(foreign group)
    assert price == price_before
    assert !missing(price_w)
    drop price_w
    order price, last
    cwinsor price if mpg > 20, suffix(_w)
    assert missing(price_w) if mpg <= 20
    cwinsor price, replace
    assert !missing(price)
    * A later invalid target cannot leave an earlier generated variable behind.
    drop price_w
    gen mpg_w = 1
    capture cwinsor price mpg, suffix(_w)
    assert _rc == 110
    capture confirm variable price_w
    assert _rc == 111
    assert mpg_w == 1
}
if _rc test_fail "S02 winsor destinations and rollback" "r(`=_rc')"
else test_pass "S02 winsor destinations and rollback"
print_summary "rollback"
if $TESTS_FAILED > 0 exit 9

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
