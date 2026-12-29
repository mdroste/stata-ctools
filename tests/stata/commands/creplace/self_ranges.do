do tests/stata/lib/validate_setup.do
do tests/stata/lib/logged_output.do
do tests/stata/lib/creplace_compare.do
quietly ctools, threads(4)
global CTOOLS_creplace_min 1
quietly set obs 57349
gen long id = _n
gen double y = mod(id, 13)/7 - .75
gen byte flag = mod(id, 5) & !inrange(id, 4000, 12999)

* Fixed sources, runs whose first value precedes the selection, and
* leads that read across a worker boundary. Reset x before each case.
foreach type in byte int long float double {
    gen `type' x = .
    foreach rhs in "x[1]" "x[_N] if flag" "x[4097] if missing(x)" "x[0]" ///
        "x[_n-1]" "x[_n-1] if _n>1" "x[_n-1] if _n>=3.5 in 19/51999" ///
        "x[_n-1] in 8194/l" "x[_n+1]" "x[_n+17] if flag in 23/50003" {
        quietly replace x = mod(id, 99)
        quietly replace x = .z if mod(id, 47) == 0
        quietly replace x = .a in 8193
        _cr_compare "x = `rhs'"
        assert "$CTOOLS_creplace_used" == "c"
    }
    drop x
}

* The lagged operand sees the previous result. The other operand sees
* the original value at the current row. A second lag or a gap in the
* range must keep the general ordered evaluation.
gen double x = .
foreach rhs in "x[_n-1]+1 if _n>1" "x-x[_n-1] in 2/l" "y+x[_n-1] if _n>=2" ///
    "x[_n-1]-y[_n+1] in 3/50001" "x[_n-1]*1.00001 if _n>1" ///
    "x[_n-1]/1.01 if _n>1" "y/x[_n-1] in 3/l" "x[_n-1]+x[_n-2] in 3/l" ///
    "x[_n-1]+1 if flag" "x[_n-1]+1 if _n>1 & flag" "sum(y) if flag in 9111/51000" {
    quietly replace x = y
    _cr_compare "x = `rhs'"
}
global CTOOLS_creplace_min
global CTOOLS_creplace_used
print_summary "self references across ranges"
global CTOOLS_TEST_COMPLETE "checks"
