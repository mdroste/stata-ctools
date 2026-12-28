do "tests/stata/lib/validate_setup.do"
quietly ctools, threads(4)

* Alternate short values with longer ones that leave bytes in the same
* buffer. Include a common seven-byte prefix across the word boundary.
capture noisily {
    set obs 49157
    gen long id = _n
    gen str32 s = substr("abcdefghijk", 1, mod(_n, 12))
    replace s = "café" if mod(_n, 17) == 0
    replace s = "abc" + char(1) if mod(_n, 23) == 0
    replace s = "abc" + char(1) + char(1) if mod(_n, 29) == 0
    encode s, gen(expected)
    foreach t in 1 4 {
        cencode s, gen(code`t') threads(`t')
        assert code`t' == expected
        cdecode code`t', gen(text`t') threads(`t')
        assert r(N_plugin) == 1
        assert text`t' == s
    }
}
if _rc test_fail "short and long strings share a dictionary" "r(`=_rc')"
else test_pass "short and long strings share a dictionary"

capture noisily {
    gen double x = mod(id, 7) - 3
    replace x = .c if !mod(id, 11)
    replace x = .5 if !mod(id, 13)
    label define small -2 "negative" 0 "zero" 1 "one" 3 "three" .c "unknown"
    label values x small
    decode x, gen(want)
    cdecode x, gen(full)
    assert r(N_plugin) == 1
    assert full == want
    cdecode x if mod(id, 2) in 23/48001, gen(partial)
    assert r(N_plugin) == 1
    assert partial == cond(mod(id, 2) & inrange(id, 23, 48001), want, "")
}
if _rc test_fail "dense label gaps and fractional codes" "r(`=_rc')"
else test_pass "dense label gaps and fractional codes"
print_summary "short labels"
global CTOOLS_TEST_COMPLETE "checks"
