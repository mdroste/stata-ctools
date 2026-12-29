do tests/stata/lib/validate_setup.do
do tests/stata/lib/logged_output.do
do tests/stata/lib/cgenerate_compare.do
do tests/stata/lib/creplace_compare.do
quietly ctools, threads(4)
global CTOOLS_creplace_min 1

quietly set obs 40963
gen long id = _n
gen double x = (id - 20482) / 13
gen double y = mod(id, 17) - 9
_cg_missing_rows x
quietly replace x = 8e307 in 8193
quietly replace y = -8e307 in 8193
quietly replace y = .z in 16384
foreach type in float double {
    gen `type' dst = y
    foreach exp in "x+y" "x-y" "x*y" "x/y" "x*2+y" "x+x" {
        _cg_compare "`type' v = `exp'" "" "" c
        _cr_compare "dst = `exp'"
    }
    foreach exp in "x+dst" "dst-x" "dst*2+x" "x*2+dst" "dst/dst" {
        _cr_compare "dst = `exp'"
    }
    _cg_compare "`type' v = x*2+y in 11200/22132" "" "" c
    _cr_compare "dst = x/y if y!=0 & x<."
    drop dst
}

* Long runs cross worker boundaries and end next to short runs.
gen double key = cond(id <= 17219, 0, cond(id < 17225, id, cond(id < 33000, ., .a)))
sort key id
_cg_compare "double v = _n + _N" "by key:" "" c
_cg_compare "double v = sum(y)" "by key:" "" c
_cr_compare "y = x[_n-1]" "by key:"
global CTOOLS_creplace_min
print_summary "paired arithmetic and long runs"
global CTOOLS_TEST_COMPLETE "checks"
