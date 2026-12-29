do tests/stata/lib/validate_setup.do
do tests/stata/lib/logged_output.do
do tests/stata/lib/creplace_compare.do
do tests/stata/lib/cgenerate_compare.do
quietly ctools, threads(4)
quietly set obs 150037
gen double y = _n / 13
gen double x = mod(_n, 37)
quietly replace y = .z in 3
foreach bounds in "1" "f" "l" "f/l" "1/1" "3/1026" "101/10100" ///
    "10004/30003" "2/30001" "150000/l" "-15/l" "-200/-100" {
    _cr_compare "x = y * 2 + 1 in `bounds'"
    _cg_compare "double v = x + y in `bounds'" "" "" c
}
foreach bounds in "0" "12/3" "150038" "20/150038" "1//2" {
    _cr_compare "x = y in `bounds'" "" error
    _cg_compare "double v = x in `bounds'" "" error
}
_cr_compare "x = y[_n-1] in 10/20009"
_cr_compare "x = sum(y) in 21000/41000"
_cr_compare "x = x[_n-1] in 101/30100"
_cg_compare "double v = x + y if y < 100 in 1/20, after(x)"
* exact is a cgenerate option. Compare it with the plain native command.
quietly generate double reference = x + y in 1/20
quietly cgenerate double actual = x + y in 1/20, exact
assert actual == reference
_cg_compare "double v = x + y in 1/20" "by x:" error
quietly cgen double v = x + y in 1/3
assert v == cond(_n <= 3, x + y, .)
print_summary "short observation ranges"
global CTOOLS_TEST_COMPLETE "checks"
