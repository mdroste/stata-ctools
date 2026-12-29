do tests/stata/lib/validate_setup.do
do tests/stata/lib/logged_output.do
do tests/stata/lib/creplace_compare.do
quietly ctools, threads(4)
quietly set obs 60017
gen long id = _n
gen double y = 0.5
gen byte flag = 0
global CTOOLS_creplace_min 1

* Start inside the dataset. Values before the range, excluded rows and
* extended missings cannot affect the first widening within the range.
foreach type in byte int long {
    local lo = cond("`type'" == "byte", -127, cond("`type'" == "int", -32767, -2147483647))
    local hi = cond("`type'" == "byte", 100, cond("`type'" == "int", 32740, 2147483620))
    quietly replace y = cond(mod(id, 2), `lo', `hi') in 1001/1255
    quietly replace y = .z in 1001
    quietly replace y = .a in 1254
    quietly gen `type' x = 1
    _cr_compare "x = y in 1001/l"
    assert "$CTOOLS_creplace_used" == "c"
    drop x
}

foreach offset in 1 2 127 256 257 {
    quietly replace flag = id >= 1000 + `offset'
    gen byte x = 1
    _cr_compare "x = x + .5 if flag in 1001/l"
    assert "$CTOOLS_creplace_used" == cond(`offset' <= 256, "c", "replace")
    drop x
}

* A wide integer from a double source can be followed by a fraction.
* The first such integer requires native promotion, even after a gap.
gen byte x = 1
quietly replace y = 50000 in 1255
_cr_compare "x = y in 1001/l"
assert "$CTOOLS_creplace_used" == "replace"
drop x

* A count inside the probe must preserve caller results.
gen byte x = 1
quietly replace flag = id >= 1256
quietly summarize id in 2/17, meanonly
quietly creplace x = y if flag in 1001/l
assert r(N) == 16 & r(mean) == 9.5
assert "$CTOOLS_creplace_used" == "c"
test_pass "Promotion probe preserves r()"
global CTOOLS_creplace_min
global CTOOLS_creplace_used
print_summary "Ordered integer promotion"
global CTOOLS_TEST_COMPLETE "checks"
