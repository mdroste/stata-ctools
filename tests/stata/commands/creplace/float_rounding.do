do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/logged_output.do"
do "tests/stata/lib/creplace_compare.do"
quietly ctools, threads(4)
set seed 782901
foreach n in 499999 500001 1000001 {
    foreach source_type in float double {
        clear
        quietly set obs `n'
        quietly gen `source_type' y = (runiform() - .5) * 1000
        quietly gen float x = y
        quietly gen byte flag = mod(_n, 3)
        _cr_missing_rows y
        foreach expr in "y" "x * 1.1 + .25" "x + y / 1.5" "y * 2 + 1" "y / 3" "sqrt(abs(y))" "abs(y)" "floor(y)" "ceil(y)" "int(y)" "sign(y)" "missing(y)" "min(y,100)" "max(y,-100)" "cond(flag,y,-y)" "inrange(y,-10,10)" "y < ." {
            quietly replace x = y
            _cr_compare "x = `expr'"
        }
        _cr_compare "x = y / 1.1 if flag"
        _cr_compare "x = y / 1.1 if inrange(y,-100.25,100.25) in 2/l"
        _cr_compare "x = 0.1"
        _cr_compare "x = 0.1"
        _cr_compare "x = y + 1e40"
        _cr_compare "x = y - 1e40, nopromote"
    }
}
* Values near float rounding, range and underflow boundaries; raw double
* arithmetic also produces finite values outside the documented double range.
clear
quietly set obs 500001
quietly gen double y = (runiform() - .5) * 10^(floor(runiform() * 640) - 320)
quietly gen float x = 0
quietly gen double expected = 0
local row 0
foreach expr in "c(maxfloat)" "-c(maxfloat)" "c(maxfloat)*(1+2^-25)" "-c(maxfloat)*(1+2^-25)" "2^127" "-2^127" "2^-149" "2^-150" "-2^-150" "1+2^-24" "1+3*2^-24" "8e307*2" "-8e307*2" {
    local ++row
    quietly replace y = `expr' in `row'
}
foreach expr in "y" "y * 1.1 + .1" "x + y / 1.5" "abs(y)" "sqrt(abs(y))" "floor(y)" "cond(y,y,-y)" {
    foreach option in "" ", nopromote" {
        * Compare in memory: cf reports a mismatch for some noncanonical float
        * encodings even when comparing native output with its own saved file.
        quietly replace x = 0
        _ct_output replace x = `expr' `option'
        local native_output `"`r(text)'"'
        local native_rc = r(rc)
        quietly replace expected = x
        quietly replace x = 0
        _ct_output creplace x = `expr' `option'
        local candidate_rc = r(rc)
        local candidate_output `"`r(text)'"'
        capture noisily {
            assert `native_rc' == 0
            assert `candidate_rc' == 0
            assert `"`native_output'"' == `"`candidate_output'"'
            assert x == expected
            assert "`: type x'" == "float"
        }
        if _rc test_fail "float extremes: `expr' `option'" "r(`=_rc')"
        else test_pass "float extremes: `expr' `option'"
    }
}
clear
quietly set obs 500001
quietly gen float x = 0
tempfile unchanged
quietly save "`unchanged'"
creplace x = 1e-40
capture noisily {
    assert x == 0
    assert c(changed) == 0
}
if _rc test_fail "float underflow no-op retains changed flag" "r(`=_rc')"
else test_pass "float underflow no-op retains changed flag"
creplace x = .1
quietly save "`unchanged'", replace
creplace x = .1
capture assert c(changed) == 0
if _rc test_fail "float rounding no-op retains changed flag" "r(`=_rc')"
else test_pass "float rounding no-op retains changed flag"
print_summary "creplace float rounding"
global CTOOLS_TEST_COMPLETE "checks"
