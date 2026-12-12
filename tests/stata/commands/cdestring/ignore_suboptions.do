* ignore() suboptions (illegal, asbytes, aschars) parsed as destring parses them
do tests/stata/lib/validate_setup.do
set seed 20261104
capture noisily {
    clear
    set obs 6
    gen str20 s = ""
    replace s = "1e5" in 1
    replace s = "$1,234" in 2
    replace s = "7" + char(255) + "8" in 3
    replace s = "12" in 4
    replace s = "€5€" in 5
    replace s = "9" + char(226) + char(130) + "1" in 6
    foreach opt in `"ignore("$,", illegal)"' `"ignore("$,")"' `"ignore("$,", asbytes)"' ///
        `"ignore("$,", aschars illegal)"' `"ignore("€", asbytes)"' `"ignore("€")"' ///
        `"ignore("$,€", illegal) "' `"ignore("1", asbytes)"' {
        capture drop n_ref n_ct
        quietly destring s, generate(n_ref) `opt' force
        quietly cdestring s, generate(n_ct) `opt' force
        * exact, extended missing codes included, and the same storage type
        assert n_ref == n_ct
        assert "`: type n_ref'" == "`: type n_ct'"
        local c_ref : char n_ref[destring]
        local c_ct : char n_ct[destring]
        assert `"`c_ref'"' == `"`c_ct'"'
    }
    * the suboptions are not characters to remove: "1e5" stays 100000
    capture drop n_ct
    quietly cdestring s, generate(n_ct) ignore("$,", illegal) force
    assert n_ct[1] == 100000 & n_ct[2] == 1234 & n_ct[3] == 78
    * destring's errors: unquoted comma, asbytes with illegal or aschars
    foreach opt in "ignore($,)" `"ignore("$", asbytes illegal)"' `"ignore("$", asbytes aschars)"' {
        capture destring s, generate(n_bad) `opt'
        local rc_ref = _rc
        capture cdestring s, generate(n_bad) `opt'
        assert _rc == `rc_ref' & `rc_ref' == 198
    }
}
if _rc test_fail "DESTR-01 cdestring ignore() suboptions match destring" "r(`=_rc')"
else test_pass "DESTR-01 cdestring ignore() suboptions match destring"
print_summary "ignore_suboptions"
    global CTOOLS_TEST_COMPLETE "checks"
