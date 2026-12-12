* Unicode whitespace around a number matches native destring without
* discarding interior text.
version 14.1
do "tests/stata/lib/validate_setup.do"

capture noisily {
    clear
    set obs 10
    gen str30 s = ""
    local i 0
    foreach cp in 9 160 5760 8192 8195 8201 8232 8239 8287 12288 {
        local ++i
        replace s = uchar(`cp') + "123" + uchar(`cp') in `i'
    }
    destring s, gen(native) force
    cdestring s, gen(ct) force
    assert native == ct
}
if _rc test_fail "cdestring Unicode whitespace around numbers matches destring" "r(`=_rc')"
else test_pass "cdestring Unicode whitespace around numbers matches destring"

print_summary "cdestring Unicode whitespace"
global CTOOLS_TEST_COMPLETE "checks"
