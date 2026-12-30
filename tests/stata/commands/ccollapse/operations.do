do tests/stata/lib/validate_setup.do
do tests/stata/lib/ccollapse_helpers.do
clear
quietly set obs 40000
gen int g = 3*mod(_n, 41)
gen double x = cond(g == 3 | mod(_n, 5) == 0, cond(_n < 20000, .z, .a), mod(_n, 83)-40)
gen double rare = cond(_n == 22000, 17, .b)
gen str8 s = cond(g == 6 | mod(_n, 3), "", string(_n))
gen byte w = mod(_n, 7)
local ends (first) a=x (last) b=x (firstnm) c=x (lastnm) d=x (firstnm) e=s (lastnm) f=s
local stats (count) n=x (min) lo=x (max) hi=x (sum) total=x (sd) sd=x
foreach t in 1 4 {
    _cc_pair "row targets with excluded observations, threads(`t')" 0 threads(`t') : ///
        `ends' if mod(_n, 4) in 5/39001 [fw=w], by(g)
    _cc_pair "combined statistics and row targets, threads(`t')" 0 threads(`t') : ///
        `stats' (firstnm) c=x (lastnm) d=x (first) s, by(g)
    _cc_pair "pooled endpoints within range, threads(`t')" 0 threads(`t') : `ends' in 5/39001
    _cc_pair "pooled endpoints far from either end, threads(`t')" 0 threads(`t') : ///
        (firstnm) c=rare (lastnm) d=rare
}
foreach wt in aw fw {
    _cc_pair "counts and percentages `wt'" 0 : (count) n=x (percent) pct=x [`wt'=w], by(g)
    _cc_pair "raw sum and count `wt'" 0 : (rawsum) r=x (count) n=x [`wt'=w], by(g)
    _cc_pair "weighted and raw sums `wt'" 0 : (sum) total=x (rawsum) r=x [`wt'=w], by(g)
}
sort g
_cc_pair "ordered weighted counts and percentages" 0 : (count) n=x (percent) pct=x [aw=w], by(g)
_cc_pair "pooled counts and percentages" 0 : (count) n=x (percent) pct=x

* A large, unordered source with enough scans to share groups across
* threads. Some groups have no numbers and some have no valid binary data.
expand 4
replace g = mod(_n, 800)
replace x = .a if g == 1
gen byte b = cond(missing(x), ., x > 0)
replace b = 2 if g == 2
foreach t in 1 4 {
    _cc_pair "many groups with weights and row targets, threads(`t')" 0 threads(`t') : ///
        `stats' (rawsum) r=x (firstnm) c=x (lastnm) d=x (lastnm) e=s [fw=w], by(g)
    _cc_pair "standard errors with missing and invalid values, threads(`t')" 0 threads(`t') : ///
        (sebinomial) binary=b (sepoisson) poisson=x (semean) se=x, by(g)
}
print_summary "ccollapse counts, sums, extrema and row targets"
global CTOOLS_TEST_COMPLETE "checks"
