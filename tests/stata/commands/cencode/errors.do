/* Regression contracts for the 21 SEP24_ASTRA_AUDIT findings. */
do tests/stata/lib/validate_setup.do
capture noisily {
    * The second variable fails after the first was encoded: it has more
    * distinct values than a value label holds (encode's r(134)). A strL value
    * over 2,045 bytes no longer fails: cencode hands it to encode.
    clear
    set obs 70000
    gen str1 a = "x"
    gen str8 b = "v" + string(_n)
    quietly datasignature
    local before "`r(datasignature)'"
    capture cencode a b, replace
    assert _rc == 134
    quietly datasignature
    assert "`before'" == "`r(datasignature)'"
    label define first 1 "old"
    capture cencode a b, gen(first second)
    assert _rc == 134
    local old : label first 1
    local added : label first 2, strict
    assert "`old'" == "old" & "`added'" == ""
    gen byte target=9
    quietly drop in 1/l
    capture cencode a, gen(target)
    assert _rc == 110
    local vt : type target
    assert "`vt'" == "byte"
    capture cencode a b, gen(new new)
    assert _rc == 198
    capture cencode target, gen(new)
    assert _rc == 107
    cencode a, gen(new)
    confirm numeric variable new
}
if _rc test_fail "A15 encoding failure and empty data contracts" "r(`=_rc')"
else test_pass "A15 encoding failure and empty data contracts"
* No internal scalar stays in the session
capture noisily {
    clear
    set obs 3
    gen str2 a = "a" + string(_n)
    cencode a, gen(b)
    local left : all scalars "_cencode_*"
    assert "`left'" == ""
    capture cencode a, gen(b)
    local left : all scalars "_cencode_*"
    assert "`left'" == ""
}
if _rc test_fail "cencode leaves no internal scalars" "r(`=_rc')"
else test_pass "cencode leaves no internal scalars"
print_summary "errors"
    global CTOOLS_TEST_COMPLETE "checks"
