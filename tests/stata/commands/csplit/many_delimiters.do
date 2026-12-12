do "tests/stata/lib/validate_setup.do"
* parse() with 2,044 to 2,046 delimiter entries gives split's result
clear
set obs 1
gen str3 s="a:b"
local delimiters ""
forvalues j=1/2046 {
    local delimiters "`delimiters' :"
    if `j'>=2044 {
        split s, parse(`delimiters') gen(ref)
        capture noisily {
            csplit s, parse(`delimiters') gen(got)
            assert ref1==got1 & ref2==got2
        }
        if _rc test_fail "ASTRA-42 `j' delimiter entries" "r(`=_rc')"
        else test_pass "ASTRA-42 `j' delimiter entries"
        drop ref*
        capture drop got*
    }
}
print_summary "csplit many delimiters"
global CTOOLS_TEST_COMPLETE "checks"
