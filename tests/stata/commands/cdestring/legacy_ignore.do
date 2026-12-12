do tests/stata/lib/validate_setup.do
set seed 15213


capture noisily {
    foreach v in 13 14 19 {
        if c(stata_version)<`v' continue
        foreach opt in "ignore(,)" `"ignore(",")"' `"ignore(",", asbytes)"' "ignore($)" {
            clear
            set obs 2
            gen str9 money = cond(_n==1,"1,234","5,678")
            label variable money "Amount"
            capture version `v': destring money, gen(expected) `opt'
            local rc = _rc
            capture version `v': cdestring money, gen(actual) `opt'
            assert _rc==`rc'
            capture confirm variable expected
            if !_rc {
                assert actual == expected
                assert "`: variable label actual'"=="`: variable label expected'"
            }
            else confirm new variable actual
        }
    }
}
if _rc test_fail "commas and byte syntax under caller versions 13 and later" "r(`=_rc')"
else test_pass "commas and byte syntax under caller versions 13 and later"

capture noisily {
    clear
    set obs 1
    gen str8 s = char(255)+"14"
    version 13: destring s, gen(n) force
    version 13: cdestring s, gen(m) force
    assert n==m
    version 13: cdestring s if 0, gen(z) force
    assert missing(z)
}
if _rc test_fail "version 13 byte strings retain the original error and output rules" "r(`=_rc')"
else test_pass "version 13 byte strings retain the original error and output rules"

print_summary "legacy destring"
global CTOOLS_TEST_COMPLETE "checks"
