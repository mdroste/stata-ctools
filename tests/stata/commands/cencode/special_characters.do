/* Targeted regression tests for audit findings A18--A29. */
do tests/stata/lib/validate_setup.do
set seed 516083
program p2_labels
    clear
    set obs 8
    gen str2045 source = ""
    global AUDIT_WORD changed
    replace source = char(36)+"AUDIT_WORD" in 1
    replace source = char(96)+"local_name"+char(39) in 2
    replace source = char(96)+char(34)+"quoted"+char(34)+char(39) in 3
    replace source = "a"+char(9)+"b"+char(10)+"c"+char(13)+"d" in 4
    replace source = "café 日本語" in 5
    replace source = char(34)+"plain quotes"+char(34) in 6
    mata: st_sstore(7,"source",invtokens(J(1,2045,"x"),""))
    cencode source, gen(code)
    encode source, gen(expected)
    assert code == expected
    mata: st_local("same", strofreal(_asd_same_vl("code", "expected")))
    assert `same'
    decode code, gen(roundtrip)
    assert source == roundtrip
    macro drop AUDIT_WORD
    clear
    set obs 4
    gen str1 s = char(64+_n)
    label define signed -10 "A" 0 "B" 7 "C"
    capture encode s, gen(expected) label(signed) noextend
    local native_rc = _rc
    capture cencode s, gen(actual) label(signed) noextend
    assert _rc == `native_rc' & `native_rc' == 459
    capture drop expected actual
    drop in 4
    encode s, gen(expected) label(signed) noextend
    cencode s, gen(actual) label(signed) noextend
    assert actual == expected
end

capture noisily p2_labels
if _rc test_fail "A18-A29: labels" "r(`=_rc')"
else test_pass "A18-A29: labels"
print_summary "special_characters"

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
