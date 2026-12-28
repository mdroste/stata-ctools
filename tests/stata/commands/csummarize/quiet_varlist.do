do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/csummarize_compare.do"
clear
quietly set obs 80000
gen long id = _n
gen double x = cond(mod(id,9), id / 13, .b)
gen double y = 1e9 + mod(id,7) / 17
gen double z = .z
gen str1 s = "x"
foreach mode in "" "meanonly" "detail" {
    _csu_same "quiet last numeric `mode'" : id x z y, `mode'
    _csu_same "quiet repeated source `mode'" : y id x y in 103/69001, `mode'
    _csu_same "quiet all missing `mode'" : y x z, `mode'
    _csu_same "quiet string `mode'" : y s id s, `mode'
    _csu_same "quiet empty selection `mode'" : x id y if id < 0, `mode'
}
print_summary "csummarize quiet varlists"
global CTOOLS_TEST_COMPLETE "checks"
