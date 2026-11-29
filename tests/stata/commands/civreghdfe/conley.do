do tests/stata/lib/validate_setup.do
* vce(conley) of the IV fit: the Conley meat over the projected regressors
* P_Z X with the structural residuals and the bread (X'P_Z X)^-1, no
* small-sample factor. A brute-force reference in Mata over every pair, for
* both conventions (ols_spatial_HAC's and acreg's, whose V keeps the lower
* triangle in e(b)'s order); identities with vce(robust), vce(cluster) and
* creghdfe. Checked against acreg (December 2020) 2SLS itself when this was
* written (within 1e-14, with and without pfe1()/pfe2()).
capture mata mata drop _civcz_ref()
mata:
real matrix _civcz_ref(real colvector e, real matrix X, real colvector lat,
    real colvector lon, real colvector t, real colvector p, real scalar cut,
    real scalar bart, real scalar lag, real scalar acreg, real scalar ld,
    real scalar hac)
{
    real scalar N, K, i, j, w, d, gap, ls, ola, olo
    real matrix M, D, V
    real rowvector g
    real colvector olat, olon, first
    N = rows(X)
    K = cols(X)
    olat = lat
    olon = lon
    if (acreg) {
        for (i = 1; i <= N; i++) {
            first = selectindex(p :== p[i])
            first = first[order(t[first], 1)]
            olat[i] = lat[first[1]]
            olon[i] = lon[first[1]]
        }
    }
    M = J(K, K, 0)
    for (i = 1; i <= N; i++) {
        g = J(1, K, 0)
        ola = olat[i]
        olo = olon[i]
        ls = cos(ola * pi() / 180) * 111
        for (j = 1; j <= N; j++) {
            w = 0
            gap = abs(t[i] - t[j])
            if (!acreg) {
                if (t[i] == t[j]) {
                    d = sqrt((111 * (lat[i] - lat[j]))^2 + (cos(lat[i] * pi() / 180) * 111 * (lon[i] - lon[j]))^2)
                    if (d <= cut) w = bart ? 1 - d / cut : 1
                }
                else if (p[i] == p[j] & gap <= lag) w = 1 - gap / (lag + 1)
            }
            else if (p[i] == p[j]) {
                if (lag > 0) {
                    if (gap <= lag) w = hac ? 1 - gap / (lag + 1) : 1
                }
                else w = (t[i] == t[j])
            }
            else if (gap <= ld) {
                d = sqrt((111 * (ola - lat[j]))^2 + (ls * (olo - lon[j]))^2)
                if (d <= cut) {
                    w = hac ? 1 - gap / (ld + 1) : 1
                    if (bart) w = w * (1 - abs(d / cut))
                }
            }
            if (w != 0) g = g + w * e[j] * X[j, .]
        }
        M = M + (X[i, .]' * e[i]) * g
    }
    D = invsym(cross(X, X))
    V = D * M * D
    if (acreg) {
        V = V'
        _makesymmetric(V)
    }
    else V = (V + V') / 2
    return(V)
}
end

clear
set seed 20261128
set obs 60
generate long unit = _n
generate double lat0 = 30 + 15 * runiform()
generate double lon0 = -100 + 20 * runiform()
expand 5
bysort unit: generate int period = 2000 + _n
* a few units move a little over time (acreg places a unit at its first
* observation, ols_spatial_HAC uses each row's own point)
generate double lat = lat0 + cond(mod(unit, 7) == 0, 0.3 * rnormal(), 0)
generate double lon = lon0 + cond(mod(unit, 7) == 0, 0.3 * rnormal(), 0)
generate double f = sin(lat / 2 + period) + cos(lon / 3)
generate double z1 = f + rnormal()
generate double z2 = cos(lat - period) + rnormal()
generate double w = 0.3 * z2 + rnormal()
generate double v = 0.5 * f + rnormal()
generate double x = z1 + 0.5 * z2 + 0.3 * w + v
generate double y = 1 + 0.5 * x - 0.3 * w + f + v + rnormal()
* two-way demeaned variables (a balanced panel: exact)
foreach var in y x w z1 z2 {
    bysort unit: egen double _mu = mean(`var')
    bysort period: egen double _mt = mean(`var')
    quietly summarize `var', meanonly
    generate double dm_`var' = `var' - _mu - _mt + r(mean)
    drop _mu _mt
}
sort unit period
xtset unit period
* the 2SLS residuals and projected regressors [x w] of the demeaned data
capture mata mata drop _civcz_fit()
mata:
void _civcz_fit(string scalar yv, string scalar xv, string scalar zv, string scalar touse)
{
    real matrix X, Z, Xh
    real colvector y, b
    y = st_data(., yv, touse); X = st_data(., xv, touse); Z = st_data(., zv, touse)
    Xh = Z * invsym(cross(Z, Z)) * cross(Z, X)
    b = invsym(cross(Xh, X)) * cross(Xh, y)
    st_matrix("_civcz_e", y - X * b)
    st_matrix("_civcz_Xh", Xh)
}
end
generate byte _civcz_in = 1
mata: _civcz_fit("dm_y", "dm_x dm_w", "dm_z1 dm_z2 dm_w", "_civcz_in")

local cases ""
local cases `"`cases' "400 0 0 0 0 0" "400 0 1 0 0 0" "250 2 0 0 0 0" "250 2 1 0 0 0""'
local cases `"`cases' "400 0 0 1 0 0" "400 0 1 1 0 0" "250 2 0 1 0 0" "250 2 1 1 0 1""'
local cases `"`cases' "600 1 0 1 1 0" "600 3 1 1 2 1""'
foreach c of local cases {
    tokenize `c'
    local opts lat(lat) lon(lon) lagcutoff(`2')
    if `3' local opts `opts' bartlett
    if `4' local opts `opts' acreg
    if `5' local opts `opts' lagdistcutoff(`5')
    if `6' local opts `opts' hac
    capture quietly civreghdfe y (x = z1 z2) w, absorb(unit period) vce(conley `1', `opts')
    if _rc {
        test_fail "civreghdfe conley `c'" "rc=`=_rc'"
        continue
    }
    tempname V R
    matrix `V' = e(V)
    mata: st_matrix("`R'", _civcz_ref(st_matrix("_civcz_e"), st_matrix("_civcz_Xh"), ///
        st_data(., "lat"), st_data(., "lon"), st_data(., "period"), st_data(., "unit"), ///
        `1', `3', `2', `4', `5', `6'))
    local rd = mreldif(`V', `R')
    if `rd' < 1e-9 test_pass "IV vce(conley `1', `opts') vs pairwise reference (reldif `: di %8.1e `rd'')"
    else test_fail "IV vce(conley `1', `opts') vs pairwise reference" "reldif `rd'"
}

* no absorbed effects: the whole V, constant included, with and without
* small (which changes df_r and the t statistics, not V)
generate byte _cs = period == 2003
generate byte _one = 1
preserve
quietly keep if _cs
generate long _rowid = _n
mata: _civcz_fit("y", "x w _one", "z1 z2 w _one", "_cs")
local V_cs
foreach a in 0 1 {
    local opts lat(lat) lon(lon) notime nopanel
    if `a' local opts `opts' acreg
    tempname R
    mata: st_matrix("`R'", _civcz_ref(st_matrix("_civcz_e"), st_matrix("_civcz_Xh"), ///
        st_data(., "lat"), st_data(., "lon"), J(st_nobs(), 1, 1), st_data(., "_rowid"), ///
        500, 0, 0, `a', 0, 0))
    foreach sm in "" small {
        capture quietly civreghdfe y (x = z1 z2) w, `sm' vce(conley 500, `opts')
        if _rc {
            test_fail "IV conley cross-section acreg=`a' `sm'" "rc=`=_rc'"
            continue
        }
        local rd = mreldif(e(V), `R')
        if `rd' < 1e-9 test_pass "IV cross-section vce(conley 500, `opts') `sm' vs reference (reldif `: di %8.1e `rd'')"
        else test_fail "IV cross-section vce(conley 500, `opts') `sm'" "reldif `rd'"
    }
}
restore

* identities: a cutoff below every distance is vce(robust) without its
* small-sample factor (absorb() implies small: N/df_r), weights included
generate double wt = 0.5 + runiform()
generate double rlat = -60 + 0.01 * _n
generate double rlon = 0
foreach wgt in "" "[aw=wt]" "[pw=wt]" {
    quietly civreghdfe y (x = z1 z2) w `wgt', absorb(unit period) vce(robust)
    tempname Vr Va
    matrix `Vr' = e(V)
    local adj = e(N) / e(df_r)
    quietly civreghdfe y (x = z1 z2) w `wgt', absorb(unit period) vce(conley 0.1, lat(rlat) lon(rlon) notime nopanel)
    matrix `Va' = e(V) * `adj'
    local rd = mreldif(`Va', `Vr')
    if `rd' < 1e-12 test_pass "IV tiny cutoff `wgt' = vce(robust) / N/df_r (reldif `: di %8.1e `rd'')"
    else test_fail "IV tiny cutoff `wgt' = vce(robust) / factor" "reldif `rd'"
}
* without absorb() and small, vce(robust) has no factor: equal
quietly civreghdfe y (x = z1 z2) w, vce(robust)
tempname Vr
matrix `Vr' = e(V)
local df_rob = e(df_r)
quietly civreghdfe y (x = z1 z2) w, vce(conley 0.1, lat(rlat) lon(rlon) notime nopanel)
local rd = mreldif(e(V), `Vr')
if `rd' < 1e-12 & e(df_r) == `df_rob' test_pass "IV tiny cutoff = vce(robust) without absorb() (reldif `: di %8.1e `rd'')"
else test_fail "IV tiny cutoff = vce(robust) without absorb()" "reldif `rd'"
* clusters at one point each, far apart: vce(cluster) (no factor without
* absorb() and small)
generate int cl = 1 + mod(_n, 12)
generate double clat = -60 + 10 * cl
generate double clon = 0
quietly civreghdfe y (x = z1 z2) w, vce(cluster cl)
tempname Vc
matrix `Vc' = e(V)
quietly civreghdfe y (x = z1 z2) w, vce(conley 100, lat(clat) lon(clon) notime nopanel)
local rd = mreldif(e(V), `Vc')
if `rd' < 1e-12 test_pass "IV clusters at points = vce(cluster) (reldif `: di %8.1e `rd'')"
else test_fail "IV clusters at points = vce(cluster)" "reldif `rd'"
* without endogenous regressors: creghdfe's vce(conley)
foreach o in "lag(2)" "lag(2) acreg bartlett" "lag(1) acreg lagdistcutoff(1) hac" {
    foreach wgt in "" "[aw=wt]" {
        quietly creghdfe y x w `wgt', absorb(unit period) vce(conley 400, lat(lat) lon(lon) `o')
        tempname Vo
        * (creghdfe also posts the constant)
        matrix `Vo' = e(V)
        matrix `Vo' = `Vo'[1..2, 1..2]
        quietly civreghdfe y x w `wgt', absorb(unit period) vce(conley 400, lat(lat) lon(lon) `o')
        local rd = mreldif(e(V), `Vo')
        if `rd' < 1e-12 test_pass "OLS civreghdfe `wgt' vce(conley 400, `o') = creghdfe (reldif `: di %8.1e `rd'')"
        else test_fail "OLS civreghdfe `wgt' vce(conley 400, `o') = creghdfe" "reldif `rd'"
    }
}

* results, df_r as with vce(robust), the estimation sample
quietly civreghdfe y (x = z1 z2) w, absorb(unit period) vce(robust)
local df_rob = e(df_r)
local kp_rob = e(widstat)
local j_rob = e(j)
quietly civreghdfe y (x = z1 z2) w, absorb(unit period) vce(conley 300, lat(lat) lon(lon) lag(2) bartlett)
if "`e(vce)'" == "conley" & "`e(vcetype)'" == "Conley" & e(conley_cutoff) == 300 & e(conley_lag) == 2 & ///
    "`e(conley_kernel)'" == "bartlett" & "`e(conley_method)'" == "hsiang" & "`e(conley_time)'" == "period" & ///
    "`e(conley_panel)'" == "unit" & e(conley_periods) == 5 & e(conley_units) == 60 & e(conley_pairs) >= e(N) & ///
    e(df_r) == `df_rob' & e(widstat) == `kp_rob' & e(j) == `j_rob' {
    test_pass "IV vce(conley) e() results; df_r and diagnostics as vce(robust)"
}
else test_fail "IV vce(conley) e() results" "vce=`e(vce)' df_r=`e(df_r)' widstat=`e(widstat)'"
tempname V1
matrix `V1' = e(V)
quietly civreghdfe y (x = z1 z2) w, absorb(unit period) vce(conley 300, lat(lat) lon(lon) lag(2) bartlett) threads(1)
if mreldif(e(V), `V1') == 0 test_pass "IV vce(conley) V does not depend on threads()"
else test_fail "IV vce(conley) V does not depend on threads()" "V differs"
quietly civreghdfe y (x = z1 z2) w, absorb(unit period) vce(conl, distcutoff(300) latitude(lat) longitude(lon) time(period) panel(unit) lagcutoff(2) bartlett)
if mreldif(e(V), `V1') == 0 test_pass "vce(conl, distcutoff() latitude() ...) = vce(conley #, lat() lon())"
else test_fail "vce(conley) spellings" "V differs"
* the word in any case
capture quietly civreghdfe y (x = z1 z2) w, absorb(unit period) vce(Conley 300, lat(lat) lon(lon) lag(2) bartlett)
if !_rc & mreldif(e(V), `V1') == 0 test_pass "vce(Conley ...) = vce(conley ...)"
else test_fail "vce(Conley ...) = vce(conley ...)" "rc=`=_rc'"
* the xtset time counts periods of its delta
generate int p5 = 5 * period
quietly xtset unit p5, delta(5)
quietly civreghdfe y (x = z1 z2) w, absorb(unit period) vce(conley 300, lat(lat) lon(lon) lag(2) bartlett)
if mreldif(e(V), `V1') == 0 & e(conley_tdelta) == 5 test_pass "xtset delta(5): the lags count periods"
else test_fail "xtset delta(5): the lags count periods" "reldif `=mreldif(e(V), `V1')'"
quietly xtset unit period
drop p5
* LIML: the k-class bread of the robust sandwich
quietly civreghdfe y (x = z1 z2) w, absorb(unit period) vce(conley 300, lat(lat) lon(lon)) liml
if "`e(vce)'" == "conley" & "`e(model)'" == "liml" test_pass "IV vce(conley) with liml"
else test_fail "IV vce(conley) with liml" "vce=`e(vce)' model=`e(model)'"
* first-stage fits run with vce(conley) too
capture quietly civreghdfe y (x = z1 z2) w, absorb(unit period) vce(conley 300, lat(lat) lon(lon)) savefirst
local ok = !_rc
if `ok' {
    local eq : word 1 of `e(firsteqs)'
    tempname hold
    _estimates hold `hold', restore copy
    capture estimates restore `eq'
    local ok = !_rc & "`e(vce)'" == "conley" & "`e(vcetype)'" == "Conley"
    _estimates unhold `hold'
}
if `ok' test_pass "savefirst: the first stage has Conley standard errors"
else test_fail "savefirst: the first stage has Conley standard errors" "eq=`eq'"
capture quietly civreghdfe y (x = z1 z2) w, absorb(unit period) vce(conley 300, lat(lat) lon(lon)) first ffirst
if !_rc test_pass "IV vce(conley) with first ffirst"
else test_fail "IV vce(conley) with first ffirst" "rc=`=_rc'"
quietly replace lat = . in 7
quietly civreghdfe y (x = z1 z2) w, absorb(unit period) vce(conley 300, lat(lat) lon(lon))
if e(N) == _N - 1 test_pass "missing coordinates leave the IV sample"
else test_fail "missing coordinates leave the IV sample" "N=`e(N)'"
quietly replace lat = lat0 in 7

* errors: what needs a Conley moment covariance, another kernel VCE, a
* bootstrap, dofminus(); the specification itself
foreach o in gmm2s cue "bw(2)" "kernel(bartlett) bw(2)" kiefer "dkraay(2)" center ///
    "dofminus(1)" wildbootstrap sfirst savesfirst "fevce(bootstrap)" robust "cluster(unit)" {
    capture civreghdfe y (x = z1 z2) w, absorb(unit period) vce(conley 300, lat(lat) lon(lon)) `o'
    if _rc == 198 test_pass "vce(conley) with `o' exits with 198"
    else test_fail "vce(conley) with `o' exits with 198" "rc=`=_rc'"
}
foreach bad in "conley" "conley 0, lat(lat) lon(lon)" "conley 100, lat(lat)" ///
    "conley 100, lat(lat) lon(lon) hac" "conley 100 200, lat(lat) lon(lon)" ///
    "conley 100, lat(lat) lon(lon) panel(unit) nopanel" {
    capture civreghdfe y (x = z1 z2) w, absorb(unit period) vce(`bad')
    if _rc == 198 test_pass "vce(`bad') exits with 198"
    else test_fail "vce(`bad') exits with 198" "rc=`=_rc'"
}
* vce(con) and vce(conv) keep their old meaning (not Conley)
foreach v in con conv {
    capture civreghdfe y (x = z1 z2) w, absorb(unit period) vce(`v')
    if _rc == 198 test_pass "vce(`v') is not vce(conley)"
    else test_fail "vce(`v') is not vce(conley)" "rc=`=_rc'"
}
capture matrix drop _civcz_e _civcz_Xh
print_summary "civreghdfe vce(conley)"
global CTOOLS_TEST_COMPLETE "checks"
