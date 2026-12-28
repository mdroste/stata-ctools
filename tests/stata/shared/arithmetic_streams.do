do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/logged_output.do"
do "tests/stata/lib/cgenerate_compare.do"
do "tests/stata/lib/creplace_compare.do"
quietly ctools, threads(4)
global CTOOLS_creplace_min 1

* The source, target and plugin positions differ. Check both sides of
* segment boundaries, a short final segment and all extended missings.
quietly set obs 40963
quietly gen long id = _n
quietly gen double x = (_n - 20482) / 13
_cg_missing_rows x
quietly replace x = -0 in 8192
quietly replace x = 8e307 in 8193
quietly replace x = 2^511 in 16384
quietly replace x = -2^511 in 16385
quietly replace x = 2^511 - 2^458 in 16386
quietly replace x = 0 in l
foreach type in float double {
    quietly gen `type' dst = cond(mod(id, 2), .a, 1)
    foreach exp in "x" "x*2+1" "1+x*2" "2*x+1" "1+2*x" ".25+1.1*x" ///
        "x*2e154+1" "x*2+.a" "17-x" "17/x" "x/0" {
        _cg_compare "`type' v = `exp'" "" "" c
        _cr_compare "dst = `exp'"
    }
    drop dst
}
_cg_compare "double v = x*2+1 in 20/38000" "" "" c
_cg_compare "double v = x*2+1 if x < 0" "" "" c
global CTOOLS_creplace_min
print_summary "arithmetic streams"
global CTOOLS_TEST_COMPLETE "checks"
