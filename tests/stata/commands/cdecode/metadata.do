/* Regression contracts for SEP22_ASTRA_AUDIT.md. No network data required. */
do tests/stata/lib/validate_setup.do
capture noisily {
    clear
    set obs 8
    gen double x = _n
    replace x = .a in 7
    replace x = .z in 8
    mata: st_vlmodify("lab", (1\2\3\4\5\6\.a\.z), ("plain"\(char(96)+"literal"+char(39))\("quote "+char(34)+" text")\("tabs"+char(9)+"line"+char(10)+char(13))\"café 文"\(3000*"x")\"refused"\"unknown"))
    label values x lab
    decode x, gen(native)
    cdecode x, gen(actual)
    assert r(N_vars) == 1
    assert actual == native
    assert strlen(actual[6]) == 3000
    cdecode x, gen(short) maxlength(4)
    decode x, gen(native_short) maxlength(4)
    assert short == native_short
    cdecode x, replace
    assert x == native
    * All variables are staged before replacing any input.
    gen y = 1
    label values y lab
    gen unlabeled = 2
    capture cdecode y unlabeled, replace
    assert _rc == 182
    confirm numeric variable y
}
if _rc test_fail "S07 literal labels and long strings" "r(`=_rc')"
else test_pass "S07 literal labels and long strings"
print_summary "metadata"
if $TESTS_FAILED > 0 exit 9

* Reached only after the complete component script.
    global CTOOLS_TEST_COMPLETE "checks"
