/* Targeted regression tests for audit findings A18--A29. */
do tests/stata/lib/validate_setup.do
set seed 516083
program p2_io
    clear
    set obs 3
    gen strL text = "long string"
    gen id = _n
    cencode text, gen(encoded)
    decode encoded, gen(decoded)
    assert decoded == text
    drop encoded decoded
    label drop encoded
    * csort sorts data with strL variables through sort itself
    csort id, stream(1) nosortedby
    assert text == "long string" & id == _n
    csort id, nosortedby
    assert text == "long string" & id == _n
    mata: st_sstore(., "text", J(3,1,invtokens(J(1,3000,"x"),"")))
    * Text over 2,045 bytes is handed to encode, which encodes it
    cencode text, gen(encoded)
    encode text, gen(expected)
    assert encoded == expected & "`: value label encoded'" == "encoded"
    assert strlen(text) == 3000 & id == _n
end

capture noisily p2_io
if _rc test_fail "A18-A29: io" "r(`=_rc')"
else test_pass "A18-A29: io"
print_summary "encode_sort_roundtrip"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
