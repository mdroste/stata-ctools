do tests/stata/lib/validate_setup.do
do tests/stata/lib/ccollapse_helpers.do
clear
quietly set obs 160003
gen int g = 3 * mod(_n, 919)
gen byte k = mod(_n, 2)
gen byte w = mod(_n, 7)
gen double x = cond(g == 6 | mod(_n, 5) == 0, .a, mod(_n, 101) - 50)
gen str6 s = string(mod(_n, 97))

* Holes within and between partitions, including all-missing groups.
* Combine the same groups with targets that use a different row order.
foreach t in 1 4 8 {
    _cc_pair "sparse grouped sd, threads(`t')" 0 threads(`t') : (sd) x, by(g)
    _cc_pair "sparse weighted sd, threads(`t')" 0 threads(`t') : ///
        (sd) d=x (count) n=x (semean) se=x if g < 600 | g > 1800 [fw=w], by(g)
    _cc_pair "sparse combined targets, threads(`t')" 0 threads(`t') : ///
        (sd) d=x (p50) q=x (firstnm) a=x (last) b=s, by(g)
}

* Compare the low bits directly when each group's additions must stay
* in their original order. The by() columns also check the output mapping.
set seed 49751
gen double y = cond(missing(x), .z, 1e8 + rnormal())
gen double aweight = .5 + runiform()
local cmd (sd) d=y (mean) m=y (count) n=y [aw=aweight], by(g)
preserve
quietly ccollapse `cmd' threads(1)
tempfile serial
quietly save `serial'
foreach t in 4 8 {
    restore, preserve
    quietly ccollapse `cmd' threads(`t')
    capture cf _all using `serial'
    if _rc test_fail "weighted grouped sd, threads(`t') matches one thread" "r(`=_rc')"
    else test_pass "weighted grouped sd, threads(`t') matches one thread"
}
restore

sort g k
_cc_pair "short ordered sample" 0 : (sd) d=x (count) n=x in 2/40001, by(g k)
_cc_pair "ordered groups split between workers" 0 threads(4) : (sd) x, by(g k)
_cc_pair "short pooled count" 0 : (count) x in 2/40001
print_summary "ccollapse grouped standard deviations"
global CTOOLS_TEST_COMPLETE "checks"
