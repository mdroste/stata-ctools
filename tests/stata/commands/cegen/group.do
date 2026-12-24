* Repeated mixed keys across worker boundaries, including keys that first
* occur late in the sample and missing groups interleaved in key order.
do "tests/stata/lib/validate_setup.do"
clear
set obs 360000
gen long row = _n
gen str32 s = cond(mod(row,3)==0, "common prefix é", "common prefix 東京")
replace s = "" if mod(row,17)==0
replace s = "late" if row>300000 & mod(row,19)==0
gen double x = mod(row,11)-5
replace x = .a if mod(row,7)==0
replace x = .z if mod(row,13)==0
sort row

foreach opt in "" "missing" {
    local o = cond("`opt'" == "", "", " `opt'")
    quietly egen long ref = group(s x) if mod(row,5) in 31/350000, label `opt'
    quietly decode ref, gen(reftext)
    foreach th in 1 4 {
        capture noisily {
            quietly cegen long got = group(s x) if mod(row,5) in 31/350000, label `opt' threads(`th')
            assert "`: sortedby'" == "row"
            assert row == _n
            assert got == ref
            quietly decode got, gen(text)
            assert text == reftext
        }
        if _rc test_fail "group(s x) if, label`o' threads(`th'): order, values and texts match egen" "r(`=_rc')"
        else test_pass "group(s x) if, label`o' threads(`th'): order, values and texts match egen"
        capture drop got text
        capture label drop got
    }
    drop ref reftext
    label drop ref
}

* Many observed pairs in a small grid, with holes and distinct missing codes.
gen str8 cell = string(mod(row,211),"%03.0f")
gen int period = mod(floor(row/211),67)
replace period = .z if period > 58
replace period = .a if period == 9
replace cell = "" if mod(row,7)==0
foreach opt in "" "missing" {
    local o = cond("`opt'" == "", "", "`opt' ")
    quietly egen long ref = group(cell period) if mod(period,3)!=1, `opt'
    capture noisily {
        quietly cegen long got = group(cell period) if mod(period,3)!=1, `opt' threads(4)
        assert got == ref
    }
    if _rc test_fail "group(cell period) if, `o'threads(4) matches egen" "r(`=_rc')"
    else test_pass "group(cell period) if, `o'threads(4) matches egen"
    capture drop got
    drop ref
}

* A long repeated prefix followed by unique strings exhausts the hash budget.
gen str12 wide = cond(row<250000, s, string(_N-row,"%09.0f"))
quietly egen long ref = group(wide x), missing
capture noisily {
    quietly cegen long got = group(wide x), missing threads(4)
    assert got == ref
    assert row == _n
}
if _rc test_fail "group(wide x), missing threads(4) past the hash budget matches egen" "r(`=_rc')"
else test_pass "group(wide x), missing threads(4) past the hash budget matches egen"
* _all with a key only egen can read: the labels do not name the sample marker
clear
quietly set obs 4
gen id = _n
gen strL L = "k"
quietly replace L = 3000*"x" in 2
capture noisily {
    egen e1 = group(_all) if id > 1, label
    local text1 : label (e1) 3
    local label1 : variable label e1
    drop e1
    label drop e1
    egen e2 = tag(_all) if id > 1
    local label2 : variable label e2
    drop e2
    cegen e1 = group(_all) if id > 1, label
    assert `"`: label (e1) 3'"' == `"`text1'"'
    assert `"`: variable label e1'"' == `"`label1'"'
    drop e1
    label drop e1
    cegen e2 = tag(_all) if id > 1
    assert `"`: variable label e2'"' == `"`label2'"'
}
if _rc test_fail "group(_all) and tag(_all) if, with a long strL key, are labeled as egen labels them" "r(`=_rc')"
else test_pass "group(_all) and tag(_all) if, with a long strL key, are labeled as egen labels them"
print_summary "cegen group"
global CTOOLS_TEST_COMPLETE "checks"
