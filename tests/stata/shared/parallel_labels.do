do "tests/stata/lib/validate_setup.do"

* Every worker encounters the same strings in a different order. Codes
* depend on byte order, including when the selection omits some categories.
capture noisily {
    set obs 98304
    gen long k = mod(_n * 7919, 10007)
    gen str12 s = "L" + string(k, "%05.0f")
    replace s = "" if !mod(_n, 17)
    encode s if mod(k, 7), gen(expected)
    foreach t in 1 4 8 {
        cencode s if mod(k, 7), gen(code`t') threads(`t')
        assert code`t' == expected
        cdecode code`t', gen(text`t') threads(`t')
        assert r(N_plugin) == 1
        assert text`t' == cond(mod(k, 7), s, "")
    }
}
if _rc test_fail "concurrent label numbering and lookup" "r(`=_rc')"
else test_pass "concurrent label numbering and lookup"

* Exercise sparse signed codes and full-width decimal formatting of both
* signs. Preserve the label text literally across both plugin calls.
capture noisily {
    clear
    set obs 32768
    gen long code = cond(mod(_n, 3) == 0, -2147483647, cond(mod(_n, 3) == 1, 0, 2147483620))
    mata: st_vlmodify("wide", (-2147483647\0\2147483620), ("café"\("a "+char(36)+"b")\("c"+char(10)+"d")))
    label values code wide
    decode code, generate(want)
    cdecode code, generate(text) threads(4)
    assert r(N_plugin) == 1
    assert text == want
    cencode text, generate(back) label(wide) noextend threads(4)
    assert back == code
}
if _rc test_fail "signed sparse label round trip" "r(`=_rc')"
else test_pass "signed sparse label round trip"
print_summary "parallel labels"
global CTOOLS_TEST_COMPLETE "checks"
