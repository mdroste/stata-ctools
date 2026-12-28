do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/logged_output.do"
do "tests/stata/lib/cgenerate_compare.do"
do "tests/stata/lib/creplace_compare.do"
global CTOOLS_EXACT on
global CTOOLS_creplace_min 1
quietly ctools, threads(4)
set seed 7431
set obs 49319
gen long id = _n
gen long g = ceil(id / 521)
gen double x = cond(mod(id, 31), rnormal(), .c)
gen double y = rnormal()
gen double dst = y
* Leave whole segments, groups and tiles empty. The following group can
* start with a rejected row. The two passes of creplace use different tiles.
gen byte take = !inrange(id, 8011, 16421) & mod(g, 4) & mod(id, 7) > 2
sort g id
foreach prefix in "" "by g:" {
    foreach expr in "sum(x) - sum(y) + x" "x - x[_n-1]" "x + x[_n+2]" {
        _cg_compare "double v = `expr' if take" "`prefix'" "" c
        _cr_compare "dst = `expr' if take" "`prefix'"
    }
}
_cg_compare "double v = sum(runiform()) if take in 47/49191" "" "" c
_cg_compare "double v = sum(x) if runiform() < .3 in 59/49191" "" "" c
_cr_compare "dst = sum(x) + sum(y) in 771/48888"
_cr_compare "dst = x * 2 + 1 if take & x > 0 & dst < 0"
_cr_compare "dst = dst + x / 2 if x < 0 & dst < ."
_cr_compare "dst = sqrt(dst) if dst >= 0"
global CTOOLS_creplace_min
print_summary "selected expressions"
global CTOOLS_TEST_COMPLETE "checks"
