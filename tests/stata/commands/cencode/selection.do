do "tests/stata/lib/validate_setup.do"

global codec_group OTHER
foreach n in 99999 100000 {
    capture noisily {
        clear
        set obs `n'
        gen byte chosen = mod(_n,2) == 0
        gen str14 tag = cond(chosen, char(36)+"codec_group", "OTHER")
        gen str4 a = "one"
        gen byte b = 1
        label define codes 1 "one"
        label values b codes
        cencode a if tag=="\$codec_group", gen(e)
        cdecode b if tag=="\$codec_group", gen(d)
        assert e == cond(chosen,1,.) & d == cond(chosen,"one","")
        cencode a if tag=="\$codec_group", replace
        cdecode b if tag=="\$codec_group", replace
        assert a == cond(chosen,1,.) & b == cond(chosen,"one","")
    }
    if _rc test_fail "literal dollar in encode and decode qualifiers at `n' rows" "r(`=_rc')"
    else test_pass "literal dollar in encode and decode qualifiers at `n' rows"
}
macro drop codec_group

capture noisily {
    clear
    set obs 6
    gen str1 a = cond(_n<=3,substr("abc",_n,1),"")
    gen str1 other = "a"
    label define codes 8 "a" .b "b" .a "c"
    encode a, label(codes) gen(ref)
    cencode a, label(codes) gen(full)
    assert r(N_unique) == 3
    assert full == ref
    cencode a if a=="b", label(codes) gen(single)
    assert r(N_unique) == 1
    assert single == cond(a=="b",.b,.)
    cencode other a, label(codes) gen(first last)
    assert r(N_unique) == 3 & r(N_vars) == 2
    assert first == 8 & last == ref
}
if _rc test_fail "selected strings count even with extended missing labels" "r(`=_rc')"
else test_pass "selected strings count even with extended missing labels"
print_summary "cencode and cdecode selection"
global CTOOLS_TEST_COMPLETE "checks"
