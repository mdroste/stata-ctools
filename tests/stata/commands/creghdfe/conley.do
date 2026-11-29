do tests/stata/lib/validate_setup.do
* vce(conley): a brute-force reference in Mata over every pair, for both
* conventions (ols_spatial_HAC's and acreg's), and the identities with
* vce(robust) and vce(cluster). Checked against ols_spatial_HAC 3 and acreg
* (December 2020) themselves when this was written (within 2e-13 and 1e-12).
capture mata mata drop _cz_ref()
mata:
real matrix _cz_ref(real colvector e, real matrix X, real colvector lat,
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
    // acreg: every unit at its first observation in (panel, time) order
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
set seed 20261127
set obs 60
generate long unit = _n
generate double lat0 = 30 + 15 * runiform()
generate double lon0 = -100 + 20 * runiform()
expand 5
bysort unit: generate int period = 2000 + _n
* locations that move a little over time in a few units (acreg places a
* unit at its first observation, ols_spatial_HAC uses each row's own)
generate double lat = lat0 + cond(mod(unit, 7) == 0, 0.3 * rnormal(), 0)
generate double lon = lon0 + cond(mod(unit, 7) == 0, 0.3 * rnormal(), 0)
generate double f = sin(lat / 2 + period) + cos(lon / 3)
generate double x1 = f + rnormal()
generate double x2 = 0.5 * x1 + cos(lat - period) + rnormal()
generate double y = 1 + 0.5 * x1 - 0.3 * x2 + f + rnormal()
* two-way demeaned regressors (a balanced panel: exact)
foreach v in y x1 x2 {
    bysort unit: egen double _mu = mean(`v')
    bysort period: egen double _mt = mean(`v')
    quietly summarize `v', meanonly
    generate double dm_`v' = `v' - _mu - _mt + r(mean)
    drop _mu _mt
}
sort unit period
xtset unit period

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
    capture quietly creghdfe y x1 x2, absorb(unit period) vce(conley `1', `opts')
    if _rc {
        test_fail "conley `c'" "rc=`=_rc'"
        continue
    }
    tempname V R
    matrix `V' = e(V)
    matrix `V' = `V'[1..2, 1..2]
    quietly regress dm_y dm_x1 dm_x2, noconstant
    tempvar res
    quietly predict double `res', residuals
    mata: st_matrix("`R'", _cz_ref(st_data(., "`res'"), st_data(., "dm_x1 dm_x2"), ///
        st_data(., "lat"), st_data(., "lon"), st_data(., "period"), st_data(., "unit"), ///
        `1', `3', `2', `4', `5', `6'))
    local rd = mreldif(`V', `R')
    if `rd' < 1e-9 test_pass "vce(conley `opts') vs pairwise reference (reldif `: di %8.1e `rd'')"
    else test_fail "vce(conley `opts') vs pairwise reference" "reldif `rd'"
}

* no absorbed effects: the whole V, constant included
foreach a in 0 1 {
    local opts lat(lat) lon(lon) notime nopanel
    if `a' local opts `opts' acreg
    capture quietly creghdfe y x1 x2 if period == 2003, noabsorb vce(conley 500, `opts')
    if _rc {
        test_fail "conley cross-section acreg=`a'" "rc=`=_rc'"
        continue
    }
    tempname V R
    matrix `V' = e(V)
    quietly regress y x1 x2 if period == 2003
    tempvar res one
    quietly predict double `res' if e(sample), residuals
    generate byte `one' = 1
    preserve
    quietly keep if period == 2003
    generate long _rowid = _n
    mata: st_matrix("`R'", _cz_ref(st_data(., "`res'"), st_data(., "x1 x2 `one'"), ///
        st_data(., "lat"), st_data(., "lon"), J(st_nobs(), 1, 1), st_data(., "_rowid"), ///
        500, 0, 0, `a', 0, 0))
    restore
    local rd = mreldif(`V', `R')
    if `rd' < 1e-9 test_pass "cross-section vce(conley 500, `opts') vs reference (reldif `: di %8.1e `rd'')"
    else test_fail "cross-section vce(conley 500, `opts')" "reldif `rd'"
}

* identities: a cutoff below every distance is vce(robust) without its
* small-sample factor N/(N - df_m - df_a), weights included; clusters placed
* at one point each, far apart, are vce(cluster) without its factor
generate double w = 0.5 + runiform()
* a point of its own for every row (rows of a unit share a location)
generate double rlat = -60 + 0.01 * _n
generate double rlon = 0
generate int fw = 1 + mod(_n, 3)
* (with fweights the copies of a row share its point, so they are one
* cluster: vce(cluster) on the row, as acreg counts them)
generate long rowid = _n
foreach wt in "" "[aw=w]" "[pw=w]" "[fw=fw]" {
    if "`wt'" == "[fw=fw]" quietly creghdfe y x1 x2 `wt', absorb(unit period) vce(cluster rowid)
    else quietly creghdfe y x1 x2 `wt', absorb(unit period) vce(robust)
    tempname Vr
    matrix `Vr' = e(V)
    local N = e(N)
    if "`wt'" == "[fw=fw]" local adj = (`N' - 1) / (`N' - e(df_m) - e(df_a)) * _N / (_N - 1)
    else local adj = `N' / (`N' - e(df_m) - e(df_a))
    quietly creghdfe y x1 x2 `wt', absorb(unit period) vce(conley 0.1, lat(rlat) lon(rlon) notime nopanel)
    tempname Va
    matrix `Va' = e(V) * `adj'
    local rd = mreldif(`Va', `Vr')
    if `rd' < 1e-12 test_pass "tiny cutoff `wt' = vce(robust), fw: vce(cluster row), / factor (reldif `: di %8.1e `rd'')"
    else test_fail "tiny cutoff `wt' = vce(robust) / factor" "reldif `rd'"
}
* clusters across units and periods, so that no absorbed effect is nested
generate int cl = 1 + mod(_n, 12)
generate double clat = -60 + 10 * cl
generate double clon = 0
quietly creghdfe y x1 x2, absorb(unit period) vce(cluster cl)
tempname Vc
matrix `Vc' = e(V)
local G = e(N_clust)
local adj = (e(N) - 1) / (e(N) - e(df_m) - e(df_a)) * `G' / (`G' - 1)
quietly creghdfe y x1 x2, absorb(unit period) vce(conley 100, lat(clat) lon(clon) notime nopanel)
tempname Va
matrix `Va' = e(V) * `adj'
local rd = mreldif(`Va', `Vc')
if `rd' < 1e-12 test_pass "clusters at points = vce(cluster) / factor (reldif `: di %8.1e `rd'')"
else test_fail "clusters at points = vce(cluster) / factor" "reldif `rd'"

* results and the estimation sample
quietly creghdfe y x1 x2, absorb(unit period) vce(conley 300, lat(lat) lon(lon) lag(2) bartlett)
if "`e(vce)'" == "conley" & "`e(vcetype)'" == "Conley" & e(conley_cutoff) == 300 & e(conley_lag) == 2 & ///
    "`e(conley_kernel)'" == "bartlett" & "`e(conley_method)'" == "hsiang" & "`e(conley_time)'" == "period" & ///
    "`e(conley_panel)'" == "unit" & e(conley_periods) == 5 & e(conley_units) == 60 & e(conley_pairs) >= e(N) & ///
    e(df_r) == e(N) - e(df_m) - e(df_a) {
    test_pass "vce(conley) e() results"
}
else test_fail "vce(conley) e() results" "vce=`e(vce)' kernel=`e(conley_kernel)' pairs=`e(conley_pairs)'"
quietly replace lat = . in 7
quietly creghdfe y x1 x2, absorb(unit period) vce(conley 300, lat(lat) lon(lon))
if e(N) == _N - 1 test_pass "missing coordinates leave the sample"
else test_fail "missing coordinates leave the sample" "N=`e(N)'"
* the spelling distcutoff() and abbreviations
quietly creghdfe y x1 x2, absorb(unit period) vce(conley 300, lat(lat) lon(lon))
tempname V1
matrix `V1' = e(V)
quietly creghdfe y x1 x2, absorb(unit period) vce(conl, distcutoff(300) latitude(lat) longitude(lon) time(period) panel(unit))
if mreldif(e(V), `V1') == 0 test_pass "vce(conl, distcutoff() latitude() ...) = vce(conley #, lat() lon())"
else test_fail "vce(conley) spellings" "V differs"

* errors
foreach bad in "conley" "conley 0, lat(lat) lon(lon)" "conley -5, lat(lat) lon(lon)" ///
    "conley 100, lat(lat)" "conley 100, lat(lat) lon(lon) hac" ///
    "conley 100, lat(lat) lon(lon) lagdistcutoff(2)" "conley 100, lat(lat) lon(lon) lag(2) nopanel" ///
    "conley 100, lat(lat) lon(lon) acreg hac" "conley 100, lat(lat) lon(lon) lag(1.5)" ///
    "conley 100, lat(lat) lon(lon) bartlett uniform" "conley 100 200, lat(lat) lon(lon)" {
    capture creghdfe y x1 x2, absorb(unit period) vce(`bad')
    if _rc == 198 test_pass "vce(`bad') exits with 198"
    else test_fail "vce(`bad') exits with 198" "rc=`=_rc'"
}
capture creghdfe y x1 x2, absorb(unit period) vce(conley 100, lat(lat) lon(lon)) wildbootstrap
if _rc == 198 test_pass "wildbootstrap() with vce(conley) exits with 198"
else test_fail "wildbootstrap() with vce(conley) exits with 198" "rc=`=_rc'"
* a typed panel with nopanel, also the xtset panel itself
foreach bad in "panel(unit) nopanel" "id(unit) nopanel" "panel(rowid) nopanel" {
    capture creghdfe y x1 x2, absorb(unit period) vce(conley 100, lat(lat) lon(lon) `bad')
    if _rc == 198 test_pass "vce(conley, `bad') exits with 198"
    else test_fail "vce(conley, `bad') exits with 198" "rc=`=_rc'"
}
* creghdfe reads vce() as reghdfe does: case matters
capture creghdfe y x1 x2, absorb(unit period) vce(Conley 100, lat(lat) lon(lon))
if _rc == 9 test_pass "vce(Conley ...) exits with 9 (case matters, as in reghdfe)"
else test_fail "vce(Conley ...) exits with 9" "rc=`=_rc'"
* row 7's coordinate back (its unit does not move)
assert mod(unit[7], 7) != 0
quietly replace lat = lat0 in 7

* times that are not binary fractions (0.1 steps): the spatial pairs
* lagdistcutoff() periods apart, whose gaps are cutoff exactly, all count
generate double tf = 0.1 * (4 + 5 * (period - 2001))
foreach c in "600 0 0 1 0" "600 1 0 1 1" "400 1 1 1 1" {
    tokenize `c'
    local opts lat(lat) lon(lon) time(tf) panel(unit) lagcutoff(`2') acreg lagdistcutoff(`4')
    if `3' local opts `opts' bartlett
    if `5' local opts `opts' hac
    capture quietly creghdfe y x1 x2, absorb(unit period) vce(conley `1', `opts')
    if _rc {
        test_fail "conley tf `c'" "rc=`=_rc'"
        continue
    }
    tempname V R
    matrix `V' = e(V)
    matrix `V' = `V'[1..2, 1..2]
    quietly regress dm_y dm_x1 dm_x2, noconstant
    tempvar res
    quietly predict double `res', residuals
    mata: st_matrix("`R'", _cz_ref(st_data(., "`res'"), st_data(., "dm_x1 dm_x2"), ///
        st_data(., "lat"), st_data(., "lon"), st_data(., "tf"), st_data(., "unit"), ///
        `1', `3', `2', 1, `4', `5'))
    local rd = mreldif(`V', `R')
    if `rd' < 1e-9 test_pass "time 0.1 steps, vce(conley `1', `opts') vs pairwise reference (reldif `: di %8.1e `rd'')"
    else test_fail "time 0.1 steps, vce(conley `1', `opts') vs pairwise reference" "reldif `rd'"
}

* the tsset/xtset time counts periods of its delta; time() its own units
generate int p5 = 5 * period
quietly xtset unit p5, delta(5)
quietly creghdfe y x1 x2, absorb(unit period) vce(conley 400, lat(lat) lon(lon) lag(2) acreg lagdist(1) hac)
tempname Vd
matrix `Vd' = e(V)
local tdelta = e(conley_tdelta)
local pd = e(conley_pairs)
quietly creghdfe y x1 x2, absorb(unit period) vce(conley 400, lat(lat) lon(lon) lag(2) acreg lagdist(1) hac time(period) panel(unit))
if mreldif(e(V), `Vd') == 0 & e(conley_pairs) == `pd' & `tdelta' == 5 & missing(e(conley_tdelta)) {
    test_pass "xtset delta(5): the lags count periods (= time(period)), e(conley_tdelta) = 5"
}
else test_fail "xtset delta(5): lags count periods" "reldif `=mreldif(e(V), `Vd')' tdelta `tdelta'"
quietly creghdfe y x1 x2, absorb(unit period) vce(conley 400, lat(lat) lon(lon) lag(2) time(p5))
local p2 = e(conley_pairs)
quietly creghdfe y x1 x2, absorb(unit period) vce(conley 400, lat(lat) lon(lon) lag(0) time(p5))
if `p2' == e(conley_pairs) test_pass "time(p5): lagcutoff() in units of p5 (gaps of 5 > 2: no serial pairs)"
else test_fail "time(p5): lagcutoff() in units of p5" "pairs `p2' vs `=e(conley_pairs)'"
quietly xtset unit period

* rows in another order: the same V up to rounding (the order of the sums)
quietly creghdfe y x1 x2, absorb(unit period) vce(conley 400, lat(lat) lon(lon) lag(2) acreg hac)
tempname Vs
matrix `Vs' = e(V)
local ps = e(conley_pairs)
preserve
set seed 4
generate double _u = runiform()
sort _u
quietly creghdfe y x1 x2, absorb(unit period) vce(conley 400, lat(lat) lon(lon) time(period) panel(unit) lag(2) acreg hac)
local rd = mreldif(e(V), `Vs')
if `rd' < 1e-12 & e(conley_pairs) == `ps' test_pass "unsorted rows: same V (reldif `: di %8.1e `rd'') and pairs"
else test_fail "unsorted rows: same V" "reldif `rd' pairs `=e(conley_pairs)' vs `ps'"
restore

* the same V with any number of threads
quietly creghdfe y x1 x2, absorb(unit period) vce(conley 400, lat(lat) lon(lon) lag(2)) threads(1)
tempname V1
matrix `V1' = e(V)
quietly creghdfe y x1 x2, absorb(unit period) vce(conley 400, lat(lat) lon(lon) lag(2)) threads(4)
if mreldif(e(V), `V1') == 0 test_pass "vce(conley) does not depend on the thread count"
else test_fail "vce(conley) thread count" "reldif `=mreldif(e(V), `V1')'"

print_summary "creghdfe conley"
global CTOOLS_TEST_COMPLETE "checks"
