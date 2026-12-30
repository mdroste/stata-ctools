do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/cstatsby_helpers.do"
set seed 218754

* Group results after the generic first call. Include an empty sample,
* a singleton, a constant, a missing key and a failed last estimation.
clear
quietly set obs 40000
generate long id = _n
generate int g = mod(id, 20)
generate byte h = mod(id, 3)
generate double x = rnormal()
generate double y = 2 + x + rnormal()
generate double w = cond(mod(id, 11), runiform() + .1, 0)
generate byte f = mod(id, 5) + 1
quietly replace y = .a if g == 0 | g == 19 | (g == 1 & id > 1)
quietly replace x = . if mod(id, 17) == 0
quietly replace w = . if mod(id, 37) == 0
quietly replace y = 3 if g == 5
quietly replace g = . if mod(id, 31) == 0
* Keep the same summation order for both estimators. For the constant
* outcome in g=5 even Stata's own weighted slope varies around 1e-30
* when statsby breaks ties randomly.
sort id

_csb_pair "ci means default scalars" generic : , by(g) clear double : ci means y
generate double z = cond(id == 1, ., x)
_csb_pair "ci means first observation missing" generic : r(lb) r(ub) r(mean), by(g) clear double : ci means z
_csb_pair "ci means level and aweights" generic : , by(g, missing) clear double : ci means y [aw=w], level(92.5)
_csb_pair "ci means selected scalars and fweights" generic : hi=r(ub) lo=r(lb) se=r(se) n=r(N) l=r(level), by(g) clear : ci means y [fw=f] if h in 1/35000, level(90)
_csb_pair "ci means interval width" generic : d=(r(ub)-r(lb)) r(se) r(mean), by(g) total clear double : ci means y
_csb_pair "ci means Poisson intervals" generic : r(lb) r(ub), by(g) clear double : ci means f, poisson
_csb_pair "summarize expressions" generic : d=(r(max)-r(min)) se=(r(sd)/sqrt(r(N))) r(N), by(g) clear double : summarize y
_csb_pair "summarize percentile expressions" generic : iqr=(r(p75)-r(p25)) r(p50), by(g) total clear double : summarize y [fw=f], detail
_csb_pair "summarize general expressions" generic : m=(cond(r(N)>1,r(mean),0)), by(g) clear double : summarize y
_csb_pair "weighted mean, reordered results" generic : n=e(N) _se[x] _b[y] e(df_r) _b[x], by(g) clear double : mean x y [aw=w]
generate double offset = cond(g == 6, 1e9 + x / 100000, x)
_csb_pair "weighted mean with a near-constant group" generic : _b _se e(N), by(g) clear double : mean offset [aw=w]
_csb_pair "robust regression with missing groups" generic : _b _se e(N) e(r2), by(g) clear double : regress y x, robust
_csb_pair "weighted robust regression" generic : _b _se e(N), by(g) clear double : regress y x [aw=w], vce(robust)
_csb_pair "cluster and factor inputs" generic : _b _se, by(g) clear double : regress y x i.h, vce(cluster f)
_csb_pair "correlation with missing pairs" generic : r(N) r(rho) again=r(N), by(g) clear double : correlate y x
noisily _csb_print "ci means dots" : r(mean) r(lb) r(ub), by(g) clear dots(3) : ci means y

* The four large groups use csummarize's bucket selection. Moving the
* cumulative weight across a boundary also exercises its equality rule.
generate byte few = mod(id, 4)
local pct hi=r(p90) med=r(p50) lo=r(p10)
foreach threads in 1 3 {
    _csb_pair "weighted selection, threads(`threads')" fast threads(`threads') : `pct', by(few) total clear double : summarize y [aw=w], detail
    _csb_pair "tied frequency weights, threads(`threads')" fast threads(`threads') : `pct', by(few) clear double : summarize h [fw=f], detail
}
quietly keep in 1/12
quietly replace g = ceil(id/4)
quietly replace w = .25 + cond(mod(id,4)==1,1,cond(mod(id,4)==0,-1,0)) * (g-2)*.5e-7
_csb_pair "near weighted cutoffs" fast : r(p25) r(p50) r(p75), by(g) clear double : summarize id [aw=w], detail

print_summary "cstatsby group results"
global CTOOLS_TEST_COMPLETE "checks"
