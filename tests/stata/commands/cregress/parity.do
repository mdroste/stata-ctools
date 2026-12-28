* cregress against regress: coefficients, covariances, the stored scalars,
* macros and e(sample) across weights, covariance types, constant forms,
* factor variables, collinearity and time-series operators.
do tests/stata/lib/validate_setup.do
set seed 20261214

* _cr_same <regress arguments> [if] [in] [weight], testname() [opts() copts()]:
* fits regress and cregress (opts() to both, copts() to cregress only) and
* compares e(b), e(V), e(V_modelbased), e(beta) and their names, the
* scalars, the vce macros and e(sample)
capture program drop _cr_same
program define _cr_same
    syntax anything(equalok) [if] [in] [aw fw iw pw], TESTname(string) [opts(string) copts(string)]
    if "`weight'" != "" local wgt [`weight'`exp']
    local names N sum_w df_m df_r F r2 r2_a rmse mss rss ll ll_0 rank N_clust
    global ASE_DIFFS
    tempvar s_ref s_cand
    _ase_fit ref "`names'" "`testname'" : regress `anything' `if' `in' `wgt', `opts'
    if `failed' exit
    foreach m in beta V_modelbased {
        local ref_has_`m' = ("`e(`m')'" == "matrix")
        if `ref_has_`m'' matrix ref_`m' = e(`m')
    }
    foreach mac in vce vcetype clustvar depvar wtype wexp model title {
        local ref_`mac' `"`e(`mac')'"'
    }
    quietly generate byte `s_ref' = e(sample)
    _ase_fit cand "`names'" "`testname'" : cregress `anything' `if' `in' `wgt', `opts' `copts'
    if `failed' exit
    if "`e(cmd)'" != "cregress" global ASE_DIFFS $ASE_DIFFS e(cmd)=`e(cmd)'
    foreach m in beta V_modelbased {
        local has = ("`e(`m')'" == "matrix")
        if `has' matrix cand_`m' = e(`m')
        if `has' != `ref_has_`m'' global ASE_DIFFS $ASE_DIFFS e(`m'):presence
        else if `has' & "`m'" == "beta" {
            * missing for omitted terms: the same positions missing, the
            * others to the default precision
            mata: st_local("bad", strofreal(_cr_beta_differs("ref_beta", "cand_beta")))
            if `bad' global ASE_DIFFS $ASE_DIFFS e(beta)
            _ase_names ref_`m' cand_`m' `m'
        }
        else if `has' {
            _ase_matrix ref_`m' cand_`m' $DEFAULT_SIGFIGS `m' cancel
            _ase_names ref_`m' cand_`m' `m'
        }
    }
    foreach mac in vce vcetype clustvar depvar wtype wexp model title {
        if `"`ref_`mac''"' != `"`e(`mac')'"' global ASE_DIFFS $ASE_DIFFS e(`mac'):`ref_`mac''|`e(`mac')'
    }
    quietly generate byte `s_cand' = e(sample)
    quietly count if `s_ref' != `s_cand'
    if r(N) global ASE_DIFFS $ASE_DIFFS e(sample):`r(N)'
    _ase_scalars ref cand, minsf($DEFAULT_SIGFIGS) both exact(N df_m df_r rank N_clust) ///
        sigfigs(sum_w F rmse mss rss ll ll_0) cancel(r2 r2_a)
    _ase_matrix ref_b cand_b $DEFAULT_SIGFIGS b
    _ase_matrix ref_V cand_V $DEFAULT_SIGFIGS V cancel
    _ase_names ref_b cand_b b
    _ase_names ref_V cand_V V
    _ase_report `"`testname'"'
end

capture mata: mata drop _cr_beta_differs()
mata:
real scalar _cr_beta_differs(string scalar a, string scalar b)
{
    real rowvector x, y
    x = st_matrix(a)
    y = st_matrix(b)
    if (cols(x) != cols(y)) return(1)
    if (any((x :>= .) :!= (y :>= .))) return(1)
    return(any((abs(x - y) :> 1e-7 * (abs(x) :+ 1e-300)) :& (x :< .)))
}
end
capture noisily {
    matrix a = (1,.,3)
    matrix b = (1,.,3)
    mata: assert(!_cr_beta_differs("a","b"))
    matrix b = (99,.,-150)
    mata: assert(_cr_beta_differs("a","b"))
    matrix b = (.,2,3)
    mata: assert(_cr_beta_differs("a","b"))
}
if _rc test_fail "beta comparator checks each missing and finite entry" "r(`=_rc')"
else test_pass "beta comparator checks each missing and finite entry"

* -------------------------------------------------------------------------
* Weights by covariance type (auto)
* -------------------------------------------------------------------------
sysuse auto, clear
foreach w in "" "[aw=trunk]" "[fw=rep78]" "[pw=gear_ratio]" "[iw=gear_ratio]" {
    foreach v in "" "vce(robust)" "vce(hc2)" "vce(hc3)" "vce(cluster rep78)" "robust" "hc2" "hc3" "cluster(foreign)" {
        if strpos("`w'", "pw") & strpos("`v'", "hc3") continue
        _cr_same price mpg weight foreign `w', opts(`v') testname("weights `w' `v'")
    }
}
* pweights with hc3: both refuse
capture regress price mpg weight [pw=gear_ratio], vce(hc3)
local r1 = _rc
capture cregress price mpg weight [pw=gear_ratio], vce(hc3)
if _rc == `r1' & `r1' test_pass "pweights with vce(hc3) refused as regress"
else test_fail "pweights with vce(hc3) refused as regress" "regress `r1', cregress `=_rc'"
capture regress price mpg weight [pw=gear_ratio], vce(ols)
local r1 = _rc
capture cregress price mpg weight [pw=gear_ratio], vce(ols)
if _rc == `r1' & `r1' test_pass "pweights with vce(ols) refused as regress"
else test_fail "pweights with vce(ols) refused as regress" "regress `r1', cregress `=_rc'"

* -------------------------------------------------------------------------
* Constant forms
* -------------------------------------------------------------------------
sysuse auto, clear
generate byte one = 1
generate byte dom = !foreign
foreach v in "" "vce(robust)" "vce(cluster rep78)" {
    _cr_same price mpg weight, opts(noconstant `v') testname("noconstant `v'")
    _cr_same price mpg weight one, opts(noconstant tsscons `v') testname("noconstant tsscons `v'")
    _cr_same price mpg weight foreign dom, opts(hascons `v') testname("hascons with dummies `v'")
    _cr_same price mpg weight, opts(hascons `v') testname("hascons false `v'")
    _cr_same price, opts(`v') testname("constant only `v'")
    _cr_same price mpg weight [aw=trunk], opts(noconstant `v') testname("noconstant aweights `v'")
}
_cr_same price mpg weight one, opts(hascons) testname("hascons with a constant regressor")
_cr_same price ibn.rep78, opts(noconstant) testname("ibn. noconstant")
_cr_same price mpg weight, opts(mse1) testname("mse1")
_cr_same price mpg weight, opts(mse1 vce(robust)) testname("mse1 robust")

* -------------------------------------------------------------------------
* Factor variables, interactions and collinearity
* -------------------------------------------------------------------------
sysuse auto, clear
generate mpg2 = 2 * mpg
generate mpg3 = mpg
generate x12 = mpg + weight
generate ten = 10
local i 0
foreach spec in "mpg i.rep78" "i.rep78##c.mpg weight" "i.rep78#i.foreign mpg" ///
    "c.mpg#c.mpg c.weight##c.weight" "ib3.rep78 i.foreign" "mpg weight mpg2 foreign" ///
    "mpg weight mpg2 i.rep78 foreign" "mpg mpg2" "mpg2 mpg" "mpg mpg3" "mpg3 mpg" ///
    "weight mpg mpg2" "mpg weight x12" "x12 mpg weight" "weight x12 mpg" "mpg ten weight" ///
    "i.rep78 mpg mpg2" "mpg2 mpg i.rep78" "c.mpg c.mpg2" "mpg mpg mpg weight" ///
    "ibn.rep78 mpg" {
    local ++i
    _cr_same price `spec', testname("terms `i': `spec'")
    _cr_same price `spec', opts(vce(robust)) testname("terms `i' robust: `spec'")
}
* a continuous regressor dropped in a model without factor variables, with
* a subsample and weights (posted without the estimability information)
_cr_same price mpg weight mpg2 if foreign [aw=trunk], testname("collinear without factor variables, if, aweights")
_cr_same price mpg2 weight mpg in 5/70 [fw=rep78], opts(vce(robust)) testname("collinear without factor variables, in, fweights")
_cr_same price i.rep78 mpg [fw=rep78], opts(vce(cluster foreign)) testname("factor variables, fweights, clusters")
* a variable that is a regressor and a factor too (its column is not
* centered where it was loaded, as the factor reads it)
_cr_same price weight rep78 i.rep78, testname("a regressor and its factor")
_cr_same price weight rep78 i.rep78, opts(vce(robust)) testname("a regressor and its factor, robust")
_cr_same price weight foreign i.foreign mpg, opts(noconstant) testname("a regressor and its factor, noconstant")
* the covariances of i.f indicators taken by level (not formed)
generate byte grp = cond(foreign, 1 + (mpg > 25), 3)
foreach v in "vce(hc2)" "vce(hc3)" "vce(cluster rep78)" "vce(cluster foreign)" {
    foreach w in "" "[aw=trunk]" "[fw=rep78]" "[pw=gear_ratio]" "[iw=gear_ratio]" {
        if strpos("`w'", "pw") & strpos("`v'", "hc3") continue
        _cr_same price mpg i.rep78 weight `w', opts(`v') testname("i.f by level `w' `v'")
    }
    _cr_same price mpg i.foreign i.grp, opts(`v') testname("collinear factors by level `v'")
    _cr_same price i.rep78 i.grp mpg, opts(`v') testname("two factors by level `v'")
    _cr_same price ibn.rep78 mpg, opts(`v' noconstant) testname("ibn. by level, noconstant `v'")
}
* A group of two observations with its own intercept and slope is fitted
* exactly: covariances that are zero in exact arithmetic come out as
* rounding noise of different size in the two commands (about 1e-14 of
* the standard errors' product), so they are compared at that scale. The
* robust covariance of such a design is singular in exact arithmetic;
* regress's noise falls below invsym's threshold and cregress's may not, so
* e(rank) and e(df_m) can differ there (a documented difference).
quietly regress price i.rep78 i.rep78#c.mpg
matrix ref_b = e(b)
matrix ref_V = e(V)
quietly cregress price i.rep78 i.rep78#c.mpg
capture mata: mata drop _cr_same_cov()
mata:
real scalar _cr_same_cov(real matrix V, real matrix R)
{
    real matrix scale
    if (rows(V)!=rows(R) | cols(V)!=cols(R) | missing(V) | missing(R)) return(0)
    scale = sqrt(diagonal(R)) * sqrt(diagonal(R))'
    // An omitted coefficient has a zero row and column, exactly.
    return(!any((scale :== 0) :& (V :!= 0)) & max(abs(V-R) :/ (scale :+ 1e-300)) < 1e-11)
}
end
mata: st_local("ok", strofreal(mreldif(st_matrix("e(b)"), st_matrix("ref_b")) < 1e-9 & ///
    _cr_same_cov(st_matrix("e(V)"), st_matrix("ref_V"))))
if `ok' test_pass "exactly fitted subgroup: coefficients and covariance"
else test_fail "exactly fitted subgroup: coefficients and covariance" "differ beyond rounding"
matrix bad_V = ref_V
matrix bad_V[1,1] = 12345
capture mata: assert(!_cr_same_cov(st_matrix("bad_V"), st_matrix("ref_V")))
if _rc test_fail "OLS comparison rejects a changed omitted variance" "accepted altered e(V)"
else test_pass "OLS comparison rejects a changed omitted variance"
* indicators built by the plugin (i.f) and by fvrevar (ts operators) together
generate t = _n
tsset t
_cr_same price L.mpg i.rep78 weight, testname("lag and factor variable")
_cr_same D.price L(0/2).mpg weight, opts(vce(robust)) testname("differenced outcome, lags")
_cr_same price L.mpg mpg, testname("lag collinear with nothing")

* -------------------------------------------------------------------------
* if, in and missing values
* -------------------------------------------------------------------------
sysuse auto, clear
_cr_same price mpg weight if foreign, testname("if")
_cr_same price mpg weight in 10/60, opts(vce(robust)) testname("in")
replace mpg = . in 5
replace weight = .a in 9
replace trunk = . in 12
_cr_same price mpg weight [aw=trunk], opts(vce(cluster rep78)) testname("missing regressors, weights, clusters")
* without qualifiers or weights the plugin drops these rows and fills e(sample)
_cr_same price mpg weight, testname("missing regressors, no qualifiers")
_cr_same price mpg weight trunk, opts(vce(cluster rep78)) testname("missing regressors and clusters, no qualifiers")
generate double w0 = cond(_n < 6, 0, gear_ratio)
_cr_same price mpg [aw=w0], testname("zero aweights")
_cr_same price mpg [iw=w0], testname("zero iweights")
generate double wneg = cond(_n < 4, -1, trunk + 0.7)
_cr_same price mpg [iw=wneg], testname("negative iweights")
* negative weights drop out but for iweights; a missing one too
_cr_same price mpg [aw=wneg], testname("negative aweights")
_cr_same price mpg [pw=wneg], testname("negative pweights")
generate double wnegi = cond(_n < 4, -2, rep78)
_cr_same price mpg [fw=wnegi], testname("negative and missing fweights")
generate str8 sc = string(rep78)
_cr_same price mpg weight, opts(vce(cluster sc)) testname("string cluster variable")

* i.f terms whose levels the plugin finds before it drops the missing values
sysuse auto, clear
generate double p1 = cond(rep78 == 1, ., price)
_cr_same p1 mpg i.rep78, testname("base level only where the outcome is missing")
generate double p4 = cond(rep78 == 4, ., price)
_cr_same p4 mpg i.rep78, testname("a level only where the outcome is missing")
_cr_same p4 mpg ib4.rep78, testname("ib#. base only where the outcome is missing")
generate double fneg = cond(_n <= 3, -1, rep78)
generate double pneg = cond(_n <= 3, ., price)
_cr_same pneg mpg i.fneg, testname("negative levels only where the outcome is missing")
_cr_same price mpg i.rep78 i.foreign, testname("missing values in a factor variable")
_cr_same price mpg i.foreign if foreign, testname("a factor with its base level alone")
_cr_same price mpg i.rep78 [aw=trunk] if weight > 2000, opts(vce(cluster foreign)) ///
    testname("i.f terms with if, weights and clusters")
generate double mpgm = cond(mod(_n, 5) == 0, ., mpg)
_cr_same price mpgm ib(last).rep78, opts(vce(robust)) testname("ib(last). with missing regressors")

* -------------------------------------------------------------------------
* A larger design: many regressors, clusters, scale and location
* -------------------------------------------------------------------------
clear
set obs 4000
generate long firm = ceil(_n / 40)
generate byte yr = mod(_n, 9)
generate double w = 0.5 + runiform()
generate long fwt = 1 + mod(_n, 4)
forvalues j = 1/12 {
    generate double x`j' = rnormal() + `j' * (firm / 100)
}
generate double y = 3 + x1 - 0.5 * x2 + 0.25 * x3 + firm / 50 + rnormal()
_cr_same y x1-x12 i.yr, testname("twelve regressors and a factor")
_cr_same y x1-x12 i.yr [aw=w], opts(vce(cluster firm)) testname("twelve regressors, aweights, clusters")
* i.f indicators taken by level, not formed: HC2, HC3 and clusters too
_cr_same y x1-x3 i.yr i.firm, opts(vce(hc3)) testname("two factors by level, hc3")
_cr_same y x1-x3 i.yr i.firm [aw=w], opts(vce(hc2)) testname("two factors by level, aweights, hc2")
_cr_same y x1-x3 i.yr i.firm [fw=fwt], opts(vce(cluster firm)) testname("two factors by level, fweights, clusters")
_cr_same y x1-x3 i.firm, opts(vce(cluster yr)) testname("a factor by level, few clusters")
_cr_same y x1-x12 [fw=fwt], opts(vce(hc3)) testname("twelve regressors, fweights, hc3")
_cr_same y x1-x12 [pw=w], opts(vce(hc2)) testname("twelve regressors, pweights, hc2")
* more regressors than clusters: rank, df_m and a missing F as regress
_cr_same y x1-x12 if firm <= 8, opts(vce(cluster firm)) testname("more regressors than clusters")
* regressors far from zero, and a small outcome: the centering keeps the digits
generate double tstamp = 1.7e12 + 1e9 * rnormal()
generate double yr2 = 2000 + yr
generate double ytiny = 1e-8 * y
_cr_same y tstamp yr2 x1, testname("large location")
_cr_same ytiny tstamp yr2 x1, opts(vce(robust)) testname("small outcome, large location")
generate double ybig = 1e9 * y
_cr_same ybig x1-x4 [aw=w], opts(vce(cluster firm)) testname("large outcome")
* a perfect fit
generate double yfit = 2 + 3 * x1 - x2
_cr_same yfit x1 x2, testname("perfect fit")

* -------------------------------------------------------------------------
* hc2/hc3 with a leverage-one row (a singleton factor level): regress gives
* the row no contribution instead of dividing by 1 - h = 0
* -------------------------------------------------------------------------
sysuse auto, clear
generate g = rep78
replace g = 9 in 1
_cr_same price mpg weight i.g, opts(vce(hc2)) testname("hc2, singleton factor level")
* hc3: regress's own variance of the singleton level (and with it e(rank),
* which counts that noise as a full-rank V) is rounding noise from that row,
* so compare the coefficients and the variance of the terms the other rows
* identify
quietly regress price mpg weight i.g, vce(hc3)
matrix ref_b = e(b)
local ref_rank = e(rank)
local terms mpg weight 3.g
forvalues j = 1/3 {
    local ref_se`j' = _se[`: word `j' of `terms'']
}
quietly cregress price mpg weight i.g, vce(hc3)
* written as two-sided bounds so a NaN fails each comparison
local ok = mreldif(e(b), ref_b) < 1e-7 & e(rank) > 0 & _se[9.g] > 0 & _se[9.g] < .
forvalues j = 1/3 {
    local se = _se[`: word `j' of `terms'']
    local ok = `ok' & `se' > (1 - 1e-7) * `ref_se`j'' & `se' < (1 + 1e-7) * `ref_se`j''
}
if `ok' test_pass "hc3, singleton factor level"
else test_fail "hc3, singleton factor level" "rank `=e(rank)' against `ref_rank', se(mpg) `=_se[mpg]' against `ref_se1'"

* -------------------------------------------------------------------------
* absorb() with between-group variation far above the residual: areg floors
* rss at 0 but its robust and cluster covariances use the actual residuals
* -------------------------------------------------------------------------
clear
set obs 1000
set seed 1
generate g = ceil(_n / 10)
generate x = rnormal()
generate double y = 1e8 * g + x + rnormal()
foreach v in "" "vce(robust)" "vce(cluster g)" {
    quietly areg y x, absorb(g) `v'
    local ref_se = _se[x]
    local ref_rss = e(rss)
    quietly cregress y x, absorb(g) `v'
    if reldif(_se[x], `ref_se') < 1e-7 & reldif(e(rss), `ref_rss') < 1e-7 ///
        test_pass "absorb() perfect-fit floor `v'"
    else test_fail "absorb() perfect-fit floor `v'" "se `=_se[x]' against `ref_se', rss `=e(rss)' against `ref_rss'"
}

* -------------------------------------------------------------------------
* depname() and level()
* -------------------------------------------------------------------------
sysuse auto, clear
quietly regress price mpg weight, depname(cost) level(90)
matrix ref_b = e(b)
local ref_dep `e(depvar)'
quietly cregress price mpg weight, depname(cost) level(90)
if "`e(depvar)'" == "`ref_dep'" & mreldif(e(b), ref_b) < 1e-12 test_pass "depname()"
else test_fail "depname()" "e(depvar) `e(depvar)' against `ref_dep'"

* -------------------------------------------------------------------------
* hc2/hc3 with a very influential row: 1 - h is about 1e-10, but the row is
* not fitted exactly and counts. 1 - h then has about six digits: regress's
* hc3 se(z) is 5e-6 from the one the 120 leave-one-out fits give (cregress's
* 2e-7), so the bound is 1e-5
* -------------------------------------------------------------------------
clear
set seed 77
quietly set obs 120
generate double x = rnormal()
generate double z = runiform()
generate double y = 2 * x - z + rnormal()
quietly replace x = 1e6 in 3
foreach v in hc2 hc3 {
    foreach c in regress cregress {
        quietly `c' y x z, vce(`v')
        local se_`c' = _se[x]
        local sz_`c' = _se[z]
    }
    if reldif(`se_cregress', `se_regress') < 1e-5 & reldif(`sz_cregress', `sz_regress') < 1e-5 ///
        test_pass "`v', very influential row"
    else test_fail "`v', very influential row" "se(x) `se_cregress' against `se_regress', se(z) `sz_cregress' against `sz_regress'"
}

* -------------------------------------------------------------------------
* Negative iweights: regress drops their rows when the covariance is robust,
* hc2, hc3 or clustered by one variable
* -------------------------------------------------------------------------
sysuse auto, clear
generate double iw = cond(mod(_n, 9) == 0, -2, 1.5)
foreach v in "" "vce(robust)" "vce(hc2)" "vce(hc3)" "vce(cluster rep78)" {
    _cr_same price mpg weight [iw=iw], opts(`v') testname("negative iweights `v'")
}
_cr_same price mpg i.foreign [iw=iw], opts(vce(robust)) testname("negative iweights, i.foreign, robust")
_cr_same price mpg weight if turn > 34 [iw=iw * 2], opts(vce(robust)) testname("negative iweight expression, if, robust")

* -------------------------------------------------------------------------
* ib(freq). takes the level with the largest sum of weights
* -------------------------------------------------------------------------
clear
set seed 9
quietly set obs 60
generate g = cond(_n <= 30, 1, cond(_n <= 45, 2, 3))
generate gg = cond(_n <= 40, 1, 2)
generate w = cond(g == 3, 9, 1)
generate double x = rnormal()
generate double y = g + x + rnormal()
foreach w in "" "[aw=w]" "[fw=w]" "[pw=w]" "[iw=w]" {
    _cr_same y ib(freq).g x `w', testname("ib(freq). `w'")
}
_cr_same y ib(freq).g##c.x ib(freq).gg [aw=w], testname("ib(freq). in an interaction [aw=w]")

* -------------------------------------------------------------------------
* Factor variables: a later regressor is omitted when the earlier ones leave
* less than 1e-8 of its variance
* -------------------------------------------------------------------------
clear
set seed 5
quietly set obs 400
generate g = mod(_n, 3)
generate double p = rnormal()
generate double u = rnormal()
generate double y = p + g + rnormal()
foreach s in 3e-5 7e-5 3e-4 {
    generate double q = p + `s' * u
    quietly regress y p q i.g
    local ref = _se[q] == 0
    quietly cregress y p q i.g
    if (_se[q] == 0) == `ref' test_pass "nearly collinear, noise `s'"
    else test_fail "nearly collinear, noise `s'" "omitted `=_se[q] == 0' against `ref'"
    drop q
}

* -------------------------------------------------------------------------
* noconstant with hascons (hascons wins); hascons with as few clusters as
* regressors less one; base and empty cells of ## models; saturated fits;
* mse1 without a constant and with iweights
* -------------------------------------------------------------------------
sysuse auto, clear
foreach v in "" "vce(robust)" "vce(hc3)" {
    _cr_same price mpg weight, opts(noconstant hascons `v') testname("noconstant hascons `v'")
    _cr_same price mpg ibn.foreign, opts(noconstant hascons `v') testname("noconstant hascons, dummies, `v'")
}
_cr_same price i.rep78##i.foreign mpg, testname("## with empty cells")
_cr_same price mpg in 1/2, testname("saturated")
_cr_same price mpg in 1/2, opts(vce(robust)) testname("saturated, robust")
foreach o in "noconstant" "noconstant tsscons" "hascons" {
    _cr_same price weight, opts(mse1 `o') testname("mse1 `o'")
    _cr_same price weight [iw=gear_ratio], opts(mse1 `o') testname("mse1 `o', iweights")
}
_cr_same price weight [iw=gear_ratio], opts(mse1) testname("mse1, iweights")
_cr_same price weight [aw=turn], opts(mse1 noconstant vce(robust)) testname("mse1 noconstant, aweights, robust")
clear
set seed 21
quietly set obs 300
generate g = 1 + mod(_n, 3)
generate c4 = runiformint(1, 4)
generate c5 = runiformint(1, 5)
generate double x = rnormal()
generate double z = rnormal()
generate double y = g + x + rnormal()
_cr_same y ibn.g x, opts(vce(cluster c4) hascons) testname("hascons, 4 regressors, 4 clusters")
_cr_same y ibn.g x z, opts(vce(cluster c5) hascons) testname("hascons, 5 regressors, 5 clusters")
_cr_same y ibn.g x z, opts(vce(cluster c4) hascons) testname("hascons, 5 regressors, 4 clusters")

print_summary "cregress parity"
global CTOOLS_TEST_COMPLETE "checks"
