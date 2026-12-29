do tests/stata/lib/validate_setup.do
do tests/stata/lib/logged_output.do
do tests/stata/lib/creplace_compare.do
quietly ctools, threads(4)
quietly set obs 65539
gen long id = _n
gen byte flag = mod(id, 7) == 0
gen double y = id / 13
quietly replace y = .z in 1/20
quietly replace y = .a if mod(id, 71) == 0
gen int medium = 300
gen long wide = 90000
global CTOOLS_creplace_min 1

* The first fractional update can round back to the old value. Stata
* counts that row once, even if all subsequent values also round to it.
foreach type in byte int long {
    foreach rhs in "y" "y if flag in 101/l" "x + 0.5" "y * 2 - x" ///
        "1.0000000001" "0.1" "1e40" "medium" "wide" "50000" {
        quietly gen `type' x = 1
        label variable x "Old value"
        format x %14.2f
        _cr_compare "x = `rhs'"
        assert "$CTOOLS_creplace_used" == "c"
        assert "`: variable label x'" == "Old value" & "`: format x'" == "%14.2f"
        drop x
    }
}
* The first widening is not always the last. A long followed by a
* fraction becomes double, while a fraction followed by a long stays float.
foreach order in 0 1 {
    quietly gen byte x = 0
    quietly replace y = cond(`order', 90000, 0.1) in 1
    quietly replace y = cond(`order', 0.1, 90000) in 50000
    _cr_compare "x = y"
    drop x
}
foreach rhs in "y, nopromote" "x + .5 if flag, nop" "y if id > 55000" ///
    "y if 0" "x + 0.5 in 1/10000" "1.5 if id == 256" "1.5 if id == 257" {
    quietly gen byte x = 1
    _cr_compare "x = `rhs'"
    drop x
}
* The two ends may execute concurrently. Every segment must run once
* on a successful update, and rollback must restore x before Stata
* evaluates x + 1 again. Exercise odd and even segment counts.
foreach last in 65536 65539 {
    foreach rhs in "x + 1" "cond(id == `last', y, x + 1)" "cond(id == 30001, y, x + 1)" {
        quietly gen byte x = mod(id, 73)
        _cr_compare "x = `rhs' in 1/`last'"
        drop x
    }
}
quietly gen byte x = 0
sort x id
_cr_compare "x = y if flag"
global CTOOLS_creplace_min
global CTOOLS_creplace_used
print_summary "integer storage promotion"
global CTOOLS_TEST_COMPLETE "checks"
