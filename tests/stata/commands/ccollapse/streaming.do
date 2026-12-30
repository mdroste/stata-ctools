do tests/stata/lib/validate_setup.do
do tests/stata/lib/ccollapse_helpers.do
clear
set seed 91457
quietly set obs 40000
gen double g = mod(_n, 40)
gen str8 key = "S" + string(mod(_n, 1000))
gen double x = cond(g == 3 | mod(_n, 83) == 0, .a, mod(_n, 67))
gen double y = mod(_n, 37)
gen byte w = mod(_n, 7)
local pct (p25) a=x (median) b=x (p75) c=x (iqr) d=x
foreach t in 1 4 {
    _cc_pair "periodic keys, missing group, threads(`t')" 0 threads(`t') : `pct' [fw=w], by(g)
    _cc_pair "filtered tiles, threads(`t')" 0 threads(`t') : (sum) y `pct' if y>1 [fw=w], by(g) cw
    _cc_pair "casewise string groups, threads(`t')" 0 threads(`t') : (sum) y (first) x, by(key) cw
}

* A rare fraction must remain distinct from zero even if subtracting
* the minimum of the dense key range would round it to an integer.
replace g = 1e-18 in 2
_cc_pair "fraction outside the key sample" 0 : (count) y, by(g)

* Equal values in different runs, an uneven number of workers, and a
* constant source whose range cannot define bins.
clear
quietly set obs 150001
gen double x = floor(3000 * runiform())
gen double z = 1
gen double w = .5 + runiform()
foreach t in 1 5 {
    _cc_pair "pooled weighted quartiles, threads(`t')" 0 threads(`t') : `pct' (median) z [aw=w]
}
print_summary "ccollapse streaming and weighted percentiles"
global CTOOLS_TEST_COMPLETE "checks"
