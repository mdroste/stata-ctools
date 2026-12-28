do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/ccollapse_helpers.do"
clear
quietly set obs 5000
gen int g = mod(_n, 30)
gen double x = _n
gen double y = mod(_n, 13)
gen double z = cond(mod(_n,11), y, .a)
gen byte w = mod(_n, 4)
gen str1 s = "a"
foreach weight in "" "[fw=w]" {
    _cc_pair "clean numeric casewise sources `weight'" 0 : (mean) x y (p50) med=x `weight', by(g) cw
    _cc_pair "mixed casewise sources `weight'" 0 : (mean) x y z (p50) med=x `weight', by(g) cw
}
_cc_error "casewise with string" : (mean) x (first) s, by(g) cw
replace w = -1 in 10
_cc_error "weight error before string casewise sample" : (mean) x (first) s [aw=w], by(g) cw
print_summary "ccollapse casewise sources"
global CTOOLS_TEST_COMPLETE "checks"
