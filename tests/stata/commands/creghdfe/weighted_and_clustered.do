* Weighted membership shares in disconnected teams, and two-way inference.
do tests/stata/lib/validate_setup.do
set seed 10991
set obs 300
gen team = _n
gen wave = mod(team,7)
gen double x = rnormal()
gen double y = .4*x + rnormal()
gen double w = .3+runiform()
gen size = 2+mod(team,2)
expand size
bysort team: gen i = 1+mod(team+_n,9)+9*(team>150)
isid team i
foreach method in mean sum {
    quietly creghdfe y x [aw=w], group(team) individual(i) absorb(wave i) ///
        aggregation(`method') keepsingletons tolerance(1e-12)
    scalar b = _b[x]
    scalar rss = e(rss)
    quietly creghdfe y x [pw=w], group(team) individual(i) absorb(wave i) ///
        aggregation(`method') keepsingletons tolerance(1e-12)
    assert reldif(_b[x],b)<1e-7
    preserve
    forvalues j=1/18 {
        gen double share`j'=(i==`j')/cond("`method'"=="mean",size,1)
    }
    collapse (first) y x w wave (sum) share*, by(team)
    quietly regress y x i.wave share* [aw=w]
    assert reldif(_b[x],b)<1e-7 & reldif(e(rss),rss)<1e-7
    restore
}
expand 2 in 1
capture creghdfe y x [aw=w], group(team) individual(i) absorb(wave i) keepsingletons
assert _rc==459
test_pass "weighted individual means and sums against explicit shares and duplicate IDs"

clear
set obs 180
gen g = mod(_n,6)
gen a = runiformint(1,4)
gen b = runiformint(1,5)
gen double x=2+rnormal()
gen double z=1+rnormal()
gen double y=x+z+rnormal()
foreach order in "a b" "b a" {
    quietly reghdfe y x z, absorb(g) vce(cluster `order') noconstant
    matrix slopes=e(V)
    quietly creghdfe y x z, absorb(g) vce(cluster `order')
    matrix V=e(V)
    matrix got=V[1..2,1..2]
    assert mreldif(got,slopes)<1e-7
    mata: assert(min(symeigenvalues(st_matrix("V")))>=-epsilon(1)*cols(st_matrix("V"))*norm(st_matrix("V")))
    quietly predict double se, stdp
    gen double model_var = V[1,1]*x^2 + V[2,2]*z^2 + V[3,3] + ///
        2*(V[1,2]*x*z + V[1,3]*x + V[2,3]*z)
    assert !missing(se) & reldif(se^2,model_var)<1e-7
    if "`order'"=="a b" matrix first=V
    else assert mreldif(first,V)<1e-7
    drop se model_var
}
test_pass "slope covariance, PSD, intercept and stdp in both cluster orders"
* A design where independently clipping the slope and full blocks can
* cause Stata to clear the whole covariance on posting.
sysuse auto, clear
foreach order in "turn foreign" "foreign turn" {
    quietly creghdfe price weight length, absorb(turn) vce(cluster `order')
    matrix V=e(V)
    assert V[3,3]>0
    quietly predict double se, stdp
    gen double model_var = V[1,1]*weight^2 + V[2,2]*length^2 + V[3,3] + ///
        2*(V[1,2]*weight*length + V[1,3]*weight + V[2,3]*length)
    assert !missing(se) & reldif(se^2,model_var)<1e-7
    drop se model_var
}
test_pass "prediction variance includes the repaired constant row and column"
* LA-01: the weighted cross products are compensated like the unweighted
* ones, so unit aweights reproduce the unweighted fit of a near-collinear
* design and general aweights stay within the 7-digit contract of reghdfe
clear
set obs 20000
set seed 1
gen id = ceil(_n/20)
gen t = mod(_n,20)
gen double x1 = rnormal()+id
gen double x2 = x1+1e-4*rnormal()
gen double y = x1+x2+rnormal()
gen double w1 = 1
gen double w2 = 1+runiform()
capture noisily {
    quietly creghdfe y x1 x2, absorb(id t)
    matrix b_unw = e(b)
    matrix V_unw = e(V)
    quietly creghdfe y x1 x2 [aw=w1], absorb(id t)
    assert mreldif(e(b), b_unw) < 1e-9
    assert mreldif(e(V), V_unw) < 1e-9
    quietly reghdfe y x1 x2 [aw=w2], absorb(id t)
    matrix b_ref = e(b)
    quietly creghdfe y x1 x2 [aw=w2], absorb(id t)
    * the slopes (the constant, near zero, is compared unweighted elsewhere)
    assert reldif(_b[x1], b_ref[1,1]) < 1e-7 & reldif(_b[x2], b_ref[1,2]) < 1e-7
}
if _rc test_fail "LA-01 compensated weighted cross products" "r(`=_rc')"
else test_pass "LA-01 compensated weighted cross products"
* RHD-02: with weights too, the negative eigenvalues of a multi-way
* clustered e(V) are clipped in reghdfe's units (regressors divided by their
* unweighted standard deviations)
sysuse auto, clear
set seed 24
gen c1 = ceil(6*runiform())
gen c2 = ceil(5*runiform())
gen w = ceil(4*runiform())
foreach wtype in fw aw pw {
    capture noisily {
        quietly reghdfe price weight mpg turn trunk [`wtype'=w], absorb(foreign) vce(cluster c1 c2)
        matrix ref = e(V)
        matrix ref = ref[1..4,1..4]
        quietly creghdfe price weight mpg turn trunk [`wtype'=w], absorb(foreign) vce(cluster c1 c2)
        matrix got = e(V)
        matrix got = got[1..4,1..4]
        assert mreldif(got, ref) < 1e-7
        assert reldif(got[1,1], ref[1,1]) < 1e-7 & reldif(got[4,4], ref[4,4]) < 1e-7
    }
    if _rc test_fail "RHD-02 weighted multi-way clusters `wtype'" "r(`=_rc')"
    else test_pass "RHD-02 weighted multi-way clusters `wtype'"
}
print_summary "OLS numerical conventions"
global CTOOLS_TEST_COMPLETE "checks"
