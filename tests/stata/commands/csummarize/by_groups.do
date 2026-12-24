do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/csummarize_compare.do"
set seed 210856

* by: every group's table and header, and r() of the last group
sysuse auto, clear
quietly gen str5 word = cond(foreign, "abc", "")
quietly gen strL text = cond(foreign, 3 * "xyz ", "")
quietly gen float half = mod(_n, 3) / 2
quietly gen double day = 20000 + mod(_n, 2)
format day %td
foreach keys in "foreign" "rep78" "foreign rep78" "word" "text" "half" "day" "rep78 word half" {
    quietly sort `keys' price
    _csu_same "by `keys'" text by(`keys') : price mpg make
    _csu_same "by `keys', detail" text by(`keys') : price, detail
    _csu_same "by `keys' with aweights" text by(`keys') : price mpg [aw=weight], format
    _csu_same "by `keys' with if" text by(`keys') : price if mpg > 20
    _csu_same "by `keys', meanonly" text by(`keys') : price, meanonly
    * _n, _N and subscripts count within the group
    _csu_same "by `keys' with _n" text by(`keys') : price if _n <= 2
    _csu_same "by `keys' with _N" text by(`keys') : price if _n == _N
    _csu_same "by `keys' with a subscript" text by(`keys') : price if price[_n-1] < 6000
    _csu_same "by `keys' with _n in the weight" text by(`keys') : price [aw=_n]
}

* Many small groups, a few large ones, and both together: with every number
* of workers each group's results are those of summarize on it alone. More
* groups than one window of the result matrix (400 rows).
foreach layout in small large mixed {
    clear
    if "`layout'" == "small" quietly set obs 20000
    else quietly set obs 260000
    if "`layout'" == "small" quietly gen long g = ceil(_n / 7)
    if "`layout'" == "large" quietly gen long g = ceil(_n / 100000)
    if "`layout'" == "mixed" quietly gen long g = cond(_n <= 90000, 0, ceil(_n / 1000))
    quietly gen double x = rnormal()
    quietly gen double y = cond(runiform() < .3, ., round(rnormal() * 10))
    quietly gen double w = runiform()
    quietly sort g
    foreach o in "" "detail" "meanonly" {
        _csu_same "`layout' groups `o'" by(g) : x y, `o'
        _csu_same "`layout' groups `o', aweights" by(g) : x y [aw=w], `o'
        _csu_same "`layout' groups `o', if" by(g) : y x if x > 0, `o'
    }
}
clear
quietly set obs 4500
quietly gen long g = ceil(_n / 5)
quietly gen double x = rnormal()
quietly gen double y = runiform()
_csu_same "900 groups of two variables" text by(g) : x y
_csu_same "900 groups, detail" text by(g) : x, detail

* data that are not sorted, and in with by
sysuse auto, clear
capture noisily by mpg: csummarize price
if _rc == 5 test_pass "by on unsorted data is r(5)"
else test_fail "by on unsorted data is r(5)" "r(`=_rc')"
capture noisily by foreign: csummarize price in 1/5
if _rc == 190 test_pass "by with in is r(190)"
else test_fail "by with in is r(190)" "r(`=_rc')"
quietly bysort rep78 (price): csummarize price
if "`: sortedby'" == "rep78 price" test_pass "bysort sorts as Stata does"
else test_fail "bysort sorts as Stata does" "sorted by `: sortedby'"

print_summary "csummarize by-groups"
global CTOOLS_TEST_COMPLETE "checks"
