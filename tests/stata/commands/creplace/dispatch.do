do tests/stata/lib/validate_setup.do
do tests/stata/lib/logged_output.do
do tests/stata/lib/creplace_compare.do
quietly ctools, threads(4)
quietly set obs 100037
gen long id = _n
gen int g = ceil(id / 100)
gen double y = id / 13
gen double x = 0
gen byte small = 0
gen str20 label = ""
sort g id

* The selected length, including both endpoints, controls dispatch.
* A division or logical OR earlier in the statement must not split the range.
foreach bounds in "l" "50001/50020" "-20/l" "2/10000" "2/10001" "2/10002" {
    _cr_compare "x = x + y / 2 if id == 2 | id > 7 in `bounds'"
    _cr_compare "small = mod(id, 10) + 2 in `bounds'"
}
_cr_compare "small = id + 200 in -5/l, nopromote"
_cr_compare "small = id + 200 in -5/l"
_cr_compare `"label = " in 1/3 " in -2/l"'
_cr_compare "x = y + 1 in 1/20" "by g:" error
_cr_compare "x = y + _n" "by g:"
_cr_compare "x = y + 1 in -20/l" "version 13:"

* Forcing C must still exercise the kernel on the shortest selections.
global CTOOLS_creplace_min 1
foreach bounds in "1" "-20/l" "50001/50020" {
    _cr_compare "x = y * 2 + 1 in `bounds'"
    assert "$CTOOLS_creplace_used" == "c"
}
global CTOOLS_creplace_min 10000
_cr_compare "x = y + 1 in 2/10000"
assert "$CTOOLS_creplace_used" == "replace"
_cr_compare "x = y + 1 in 2/10001"
assert "$CTOOLS_creplace_used" == "c"
global CTOOLS_creplace_min
global CTOOLS_creplace_used
print_summary "creplace dispatch"
global CTOOLS_TEST_COMPLETE "checks"
