do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/cstatsby_helpers.do"

* every dataset below is drawn from this seed
set seed 20261216

* Groups of every size (one observation to several hundred), a numeric key
* with value labels, a second key with ordinary and extended missing values,
* a string key with empty values, variables with missing values, weights
* with zeros and missing values, and an all-missing group.
capture program drop _csb_data
program define _csb_data
    args n
    clear
    set obs `n'
    gen long id = _n
    gen int g = ceil(60 * runiform()^2)
    gen byte g2 = floor(4 * runiform())
    replace g2 = . if runiform() < .03
    replace g2 = .b if runiform() < .02
    gen str3 s = char(97 + floor(4 * runiform()))
    replace s = "" if runiform() < .04
    gen double x = rnormal()
    gen double x2 = rnormal() + .3 * x
    gen double y = 2 + x - .5 * x2 + rnormal() * 2
    replace y = . if runiform() < .03
    replace x = .a if runiform() < .02
    gen float f = 100 * runiform()
    gen double w = 3 * runiform()
    replace w = 0 if runiform() < .02
    replace w = . if runiform() < .01
    gen byte fw = 1 + floor(4 * runiform())
    gen double big = 1e9 + rnormal()
    * an all-missing group and a group of one observation
    replace y = . if g == 13
    replace x = . if g == 13
    replace big = . if g == 13
    replace g = 61 in 1
    label define gl 1 "one" 2 "two" 61 "sixty-one"
    label values g gl
    label variable g "the group"
    label variable s "a string key"
    format g %6.0f
    char g[source] "survey"
end

_csb_data 20000

* summarize
_csb_pair "summarize, default results" fast : , by(g) clear : summarize y
_csb_pair "summarize, two keys" fast : , by(g s) clear : summarize y
_csb_pair "summarize, detail" fast : , by(g) clear : summarize y, detail
_csb_pair "summarize, detail, double" fast : , by(g) clear double : summarize y, detail
_csb_pair "summarize, meanonly" fast : , by(s) clear : summarize y, meanonly
_csb_pair "summarize of the last variable" fast : , by(g) clear : summarize x y f
_csb_pair "summarize, aweights" fast : , by(g) clear double : summarize y [aw=w]
_csb_pair "summarize, fweights" fast : , by(g) clear double : summarize y [fw=fw]
_csb_pair "summarize, iweights" fast : , by(g) clear double : summarize y [iw=w]
_csb_pair "summarize, detail, aweights" fast : , by(g) clear double : summarize y [aw=w], detail
_csb_pair "summarize, detail, fweights" fast : , by(g) clear double : summarize y [fw=fw], detail
_csb_pair "summarize, weights given to statsby" fast : [aw=w], by(g) clear double : summarize y
_csb_pair "summarize, chosen results" fast : mean=r(mean) sd=r(sd) r(N) r(p50) r(skewness), by(g) clear double : summarize y, detail
_csb_pair "summarize, results it does not return" fast : r(mean) r(p50) r(Var) r(nothing), by(g) clear : summarize y, meanonly
_csb_pair "summarize, equations" fast : (m: r(mean) r(min)) (s: r(sd)), by(g) clear : summarize y
_csb_pair "summarize, missing keys" fast : , by(g2 s, missing) clear : summarize y
_csb_pair "summarize, total" fast : , by(g2) total clear : summarize y
* statsby cannot post the total row with a string by() variable: r(109)
_csb_pair "summarize, total and missing keys" fast/ties : , by(g2, missing) total clear : summarize y
_csb_pair "summarize, subsets" fast : , by(g2 s) subsets clear : summarize y
_csb_pair "summarize, if and in" fast : , by(g) clear : summarize y if x > 0 in 101/15000
_csb_pair "summarize, if given to statsby" fast : if f < 50, by(g) clear : summarize y
_csb_pair "summarize, a large mean" fast : , by(g) clear double : summarize big, detail
_csb_pair "summarize, format and separator" fast : , by(g) clear : summarize y, format separator(2)
_csb_pair "summarize, nodots" fast : , by(g) clear nodots : summarize y
_csb_pair "summarize, threads(1)" fast threads(1) : , by(g) clear : summarize y, detail
_csb_pair "summarize, threads(3)" fast threads(3) : , by(g) clear : summarize y, detail

* count
_csb_pair "count" fast : , by(g) clear : count
_csb_pair "count, if" fast : , by(g s) clear : count if y > 2
_csb_pair "count, subsets and missing keys" fast/ties : , by(g2 s, mis) subsets clear : count
_csb_pair "count, total" fast : , by(g2) total clear : count in 1/5000

* regress
_csb_pair "regress, default results" fast : , by(g) clear : regress y x x2
_csb_pair "regress, every scalar" fast : _b _se e(N) e(df_m) e(df_r) e(F) e(r2) e(rmse) e(mss) e(rss) e(r2_a) e(ll) e(ll_0) e(rank), by(g) clear double : regress y x x2
_csb_pair "regress, named results" fast : b=_b[x] se=_se[x2] c=_b[_cons] n=e(N), by(g) clear double : regress y x x2
_csb_pair "regress, string key" fast : _b _se, by(s) clear double : regress y x
_csb_pair "regress, aweights" fast : _b _se e(N) e(r2) e(ll) e(ll_0) e(rmse), by(g) clear double : regress y x x2 [aw=w]
_csb_pair "regress, fweights" fast : _b _se e(N) e(df_r) e(r2_a) e(ll), by(g) clear double : regress y x x2 [fw=fw]
_csb_pair "regress, negative aweights" fast : _b _se e(N) e(ll), by(g) clear double : regress y x2 [aw=x]
_csb_pair "regress, iweights" fast : _b _se e(N) e(df_r) e(rmse) e(ll), by(g) clear double : regress y x [iw=w]
_csb_pair "regress, noconstant" fast : _b _se e(r2) e(r2_a) e(ll) e(ll_0) e(F), by(g) clear double : regress y x x2, noconstant
_csb_pair "regress, level()" fast : _b, by(g) clear : regress y x, level(90)
_csb_pair "regress, total" fast : _b _se, by(g2) total clear double : regress y x x2
_csb_pair "regress, subsets" fast : _b e(N), by(g2 s) subsets clear double : regress y x
_csb_pair "regress, if and in" fast : _b _se, by(g) clear double : regress y x x2 if f > 20 in 1/18000
_csb_pair "regress, equations" fast : _b (stats: e(N) e(r2)), by(g) clear double : regress y x

* mean
_csb_pair "mean, default results" fast : , by(g) clear : mean y
_csb_pair "mean, two variables, _b and _se" fast : _b _se e(N) e(df_r), by(g s) clear double : mean y x
_csb_pair "mean, fweights" fast : _b _se e(N), by(g) clear double : mean y x2 [fw=fw]
_csb_pair "mean, missing keys and total" fast/ties : _b _se, by(g2, missing) total clear double : mean y
_csb_pair "mean, subsets" fast : _b, by(g2 s) subsets clear double : mean f
_csb_pair "mean, if and in" fast : _b _se, by(g) clear double : mean y x if f > 50 in 1/15000
_csb_pair "mean, level()" fast : _se, by(s) clear double : mean y, level(90)
_csb_pair "mean of a large mean" fast : _b _se, by(g) clear double : mean big

* groups the plugin leaves to regress: one observation, as many as the
* coefficients, a collinear regressor, a constant regressor, y constant, a
* perfect fit
_csb_data 4000
gen double xc = 2 * x
replace xc = x2 if g != 5
replace x2 = 1 if g == 6
replace y = 3 if g == 7
replace y = 1 + 2 * x - x2 if g == 8
replace y = . if g == 9 & _n > 40
_csb_pair "regress, difficult groups" fast : _b _se e(N) e(df_r) e(r2) e(rmse) e(F), by(g) clear double : regress y x xc
_csb_pair "regress, difficult groups, total" fast : _b _se e(N), by(g) total clear double : regress y x x2

* a model collinear on the whole sample: regress names the omitted term,
* so cstatsby runs statsby's own steps
replace xc = 2 * x
_csb_pair "regress collinear on the whole sample" generic : _b _se, by(g) clear double : regress y x xc

* the whole sample has no observations of y: summarize's default results
* are r(N), r(sum_w) and r(sum)
_csb_data 3000
replace y = .
_csb_pair "summarize, nothing on the whole sample" generic : , by(g) clear : summarize y


* mean with one usable row: mean itself fails when a row with weight 0
* stands beside it, and has results without one
clear
input byte g double(y x) byte fw
1 1 2 1
1 5 3 2
1 7 9 0
2 4 3 2
2 9 9 0
3 6 1 2
end
_csb_pair "mean, one row with and without a zero weight" fast : _b _se e(N), by(g) clear : mean y x [fw=fw]
print_summary "cstatsby fast route"
global CTOOLS_TEST_COMPLETE "checks"
