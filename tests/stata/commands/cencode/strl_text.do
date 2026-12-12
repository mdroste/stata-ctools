do "tests/stata/lib/validate_setup.do"
* strL sources: short text round-trips through decode, and text over 2,045
* bytes is handed to encode, which encodes it
clear
set obs 3
gen strL text = "long string"
gen id = _n
capture noisily {
    cencode text, gen(encoded)
    decode encoded, gen(decoded)
    assert decoded == text
}
if _rc test_fail "strL text round-trips through decode" "r(`=_rc')"
else test_pass "strL text round-trips through decode"
capture drop encoded decoded
capture label drop encoded
mata: st_sstore(., "text", J(3,1,invtokens(J(1,3000,"x"),"")))
capture noisily {
    cencode text, gen(encoded)
    encode text, gen(expected)
    assert encoded == expected & "`: value label encoded'" == "encoded"
    assert strlen(text) == 3000 & id == _n
}
if _rc test_fail "strL text over 2,045 bytes is encoded as encode does" "r(`=_rc')"
else test_pass "strL text over 2,045 bytes is encoded as encode does"
print_summary "cencode strL text"
global CTOOLS_TEST_COMPLETE "checks"
