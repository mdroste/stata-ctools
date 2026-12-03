* Repeated mixed keys across worker boundaries, including keys that first
* occur late in the sample and missing groups interleaved in key order.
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
    quietly egen long ref = group(s x) if mod(row,5) in 31/350000, label `opt'
    quietly decode ref, gen(reftext)
    foreach th in 1 4 {
        quietly cegen long got = group(s x) if mod(row,5) in 31/350000, label `opt' threads(`th')
        assert "`: sortedby'" == "row"
        assert row == _n
        assert got == ref
        quietly decode got, gen(text)
        assert text == reftext
        drop got text
        label drop got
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
    quietly egen long ref = group(cell period) if mod(period,3)!=1, `opt'
    quietly cegen long got = group(cell period) if mod(period,3)!=1, `opt' threads(4)
    assert got == ref
    drop got ref
}

* A long repeated prefix followed by unique strings exhausts the hash budget.
gen str12 wide = cond(row<250000, s, string(_N-row,"%09.0f"))
quietly egen long ref = group(wide x), missing
quietly cegen long got = group(wide x), missing threads(4)
assert got == ref
assert row == _n
global CTOOLS_TEST_COMPLETE "asserts"
