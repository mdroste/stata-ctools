* vce(conley): no reference implementation exists for PPML, so the checks
* are identities with the robust and cluster VCEs, an independent
* computation of the sandwich in Mata (scores = x partialled with the IRLS
* weights times y - mu), the e() results and the refusals.
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/logged_output.do"

capture mata: mata drop _cc_relv() _cc_partial() _cc_conley()
mata:
real scalar _cc_relv(real matrix A, real matrix R)
{
    real scalar i, j, m, s
    if (rows(R)!=cols(R) | rows(A)!=rows(R) | cols(A)!=cols(R) | missing(A) | missing(R)) return(1)
    m = 0
    for (i = 1; i <= rows(R); i++) {
        for (j = 1; j <= cols(R); j++) {
            s = sqrt(abs(R[i, i] * R[j, j]))
            if (s > 0) m = max((m, abs(A[i, j] - R[i, j]) / s))
            else if (A[i,j] != R[i,j]) return(1)
        }
    }
    return(m)
}
real matrix _cc_partial(real matrix X, real matrix F, real colvector W)
{
    real matrix D, sw
    real colvector lv
    real scalar g, l
    D = J(rows(X), 0, .)
    for (g = 1; g <= cols(F); g++) {
        lv = uniqrows(F[., g])
        for (l = 1; l <= rows(lv); l++) D = D, (F[., g] :== lv[l])
    }
    sw = sqrt(W)
    return(X - D * qrsolve(sw :* D, sw :* X))
}
// slope covariance with the Conley meat (Hsiang's or acreg's convention)
void _cc_conley(string scalar xv, string scalar fev, string scalar wv, string scalar tv,
    string scalar pv, real scalar cutoff, real scalar bart, real scalar lag, real scalar acreg,
    real scalar lagdist, real scalar hac, string scalar touse, string scalar out)
{
    real colvector y, mu, w, lat, lon, t, p, W, lat0, lon0, first
    real matrix Xt, S, B, K, M, V
    real scalar N, i, j, d, dt, sameu, wij, sc
    y = st_data(., "y", touse)
    mu = st_data(., "mu", touse)
    N = rows(y)
    w = (wv == "" ? J(N, 1, 1) : st_data(., wv, touse))
    lat = st_data(., "lat", touse)
    lon = st_data(., "lon", touse)
    t = (tv == "" ? J(N, 1, 0) : st_data(., tv, touse))
    p = (pv == "" ? (1::N) : st_data(., pv, touse))
    W = w :* mu
    Xt = _cc_partial(st_data(., tokens(xv), touse), st_data(., tokens(fev), touse), W)
    S = (w :* (y - mu)) :* Xt
    B = invsym(quadcross(Xt, W, Xt))
    lat0 = lat
    lon0 = lon
    if (acreg) {
        for (i = 1; i <= N; i++) {
            first = selectindex(p :== p[i])
            first = first[order((t[first], first), (1, 2))]
            lat0[i] = lat[first[1]]
            lon0[i] = lon[first[1]]
        }
    }
    K = J(N, N, 0)
    for (i = 1; i <= N; i++) {
        sc = cos(lat0[i] * pi() / 180)
        for (j = 1; j <= N; j++) {
            d = sqrt((111 * (lat0[i] - lat[j]))^2 + (111 * sc * (lon0[i] - lon[j]))^2)
            dt = abs(t[i] - t[j])
            sameu = (pv != "" & p[i] == p[j]) | i == j
            wij = 0
            if (!acreg) {
                if (dt == 0) {
                    if (d <= cutoff) wij = (bart ? 1 - d / cutoff : 1)
                }
                else if (pv != "" & p[i] == p[j] & dt <= lag) wij = 1 - dt / (lag + 1)
            }
            else if (!sameu) {
                if (dt <= lagdist & d <= cutoff) {
                    wij = (bart ? 1 - abs(d / cutoff) : 1)
                    if (hac) wij = wij * (1 - dt / (lagdist + 1))
                }
            }
            else if (lag > 0) {
                if (dt <= lag) wij = (hac ? 1 - dt / (lag + 1) : 1)
            }
            else if (dt == 0) wij = 1
            K[i, j] = wij
        }
    }
    M = quadcross(S, K * S)
    if (!acreg) {
        V = B * M * B
        V = (V + V') / 2
    }
    else {
        V = B * M' * B
        _makesymmetric(V)
    }
    st_matrix(out, V)
}
end

capture noisily {
    mata: assert(_cc_relv(I(2), I(2))==0)
    mata: assert(_cc_relv(J(2,2,.), I(2))>0)
    mata: assert(_cc_relv(I(3), I(2))>0)
    mata: assert(_cc_relv(diag((2,200)), diag((2,0)))>0)
    mata: assert(_cc_relv(J(2,2,1), I(2))>0)
}
if _rc test_fail "Conley comparator rejects invalid covariance matrices" "r(`=_rc')"
else test_pass "Conley comparator rejects invalid covariance matrices"
quietly {

clear
set seed 271127
set obs 400
gen id = ceil(_n / 5)
gen year = mod(_n - 1, 5) + 1
gen double lat = 30 + 10 * runiform()
gen double lon = -100 + 15 * runiform()
gen double x1 = rnormal()
gen double x2 = 0.5 * x1 + rnormal()
gen double a = rnormal() / 2
bysort id (year): replace a = a[1]
gen double y = rpoisson(exp(0.3 * x1 - 0.2 * x2 + a + year / 10))
gen double aw = 0.5 + runiform()
gen fw = 1 + floor(3 * runiform())
gen row = _n
gen region = mod(id, 17) + 1
gen double rlat = -40 + 4 * region
gen double rlon = 10 + mod(region, 3) * 7

* (a) a cutoff below every distance (no time, no panel) leaves the pairs
* (i, i): the robust VCE without its N/(N-1). With fweights a row's copies
* share its location and are pairs, as on the expanded data: the cluster
* VCE by row without its G/(G-1).
local worst = 0
foreach wt in "" "[aw=aw]" "[pw=aw]" "[fw=fw]" {
    foreach k in "" "bartlett" "acreg" {
        if "`wt'" == "[fw=fw]" {
            quietly cppmlhdfe y x1 x2 `wt', absorb(id year) vce(cluster row)
            local n = e(N_clust)
        }
        else {
            quietly cppmlhdfe y x1 x2 `wt', absorb(id year)
            local n = e(N)
        }
        matrix _cc_R = e(V) * ((`n' - 1) / `n')
        quietly cppmlhdfe y x1 x2 `wt', absorb(id year) vce(conley 1e-6, lat(lat) lon(lon) notime nopanel `k')
        matrix _cc_C = e(V)
        mata: st_local("rel", strofreal(_cc_relv(st_matrix("_cc_C"), st_matrix("_cc_R")), "%21.0g"))
        local worst = max(`worst', `rel')
    }
}
if `worst' < 1e-12 test_pass "conley: tiny cutoff is the robust VCE without N/(N-1)"
else test_fail "conley: tiny cutoff is the robust VCE without N/(N-1)" "rel `worst'"

* (b) the observations of each cluster at one point, far from the others:
* the one-way cluster VCE without its G/(G-1)
local worst = 0
foreach wt in "" "[aw=aw]" "[fw=fw]" {
    foreach k in "" "acreg" {
        foreach abs in "absorb(id year)" "absorb(year)" "" {
            quietly cppmlhdfe y x1 x2 `wt', `abs' vce(cluster region)
            local G = e(N_clust)
            matrix _cc_R = e(V) * ((`G' - 1) / `G')
            quietly cppmlhdfe y x1 x2 `wt', `abs' vce(conley 100, lat(rlat) lon(rlon) notime nopanel `k')
            matrix _cc_C = e(V)
            mata: st_local("rel", strofreal(_cc_relv(st_matrix("_cc_C"), st_matrix("_cc_R")), "%21.0g"))
            local worst = max(`worst', `rel')
        }
    }
}
if `worst' < 1e-12 test_pass "conley: clusters at separate points give the cluster VCE without G/(G-1)"
else test_fail "conley: clusters at separate points give the cluster VCE without G/(G-1)" "rel `worst'"

* (c) the sandwich computed independently, at the fit's means, with both
* conventions, both kernels, serial lags and weights
clear
set seed 271128
set obs 60
gen id = _n
gen double lat = 30 + 8 * runiform()
gen double lon = -100 + 12 * runiform()
gen double a = rnormal() / 2
expand 5
bysort id: gen year = _n
replace lat = lat + 0.5 * rnormal() if mod(id, 4) == 0 & year > 1
replace lon = lon + 0.5 * rnormal() if mod(id, 4) == 0 & year > 1
gen double f = sin(lat) + cos(lon / 2)
gen double x1 = f + rnormal()
gen double x2 = 0.5 * x1 + rnormal()
gen double y = rpoisson(exp(0.3 * x1 - 0.2 * x2 + a + year / 10 + f / 2))
gen double aw = 0.5 + runiform()
gen fw = 1 + floor(3 * runiform())
xtset id year
local worst = 0
local n = 0
foreach wt in "" "[pw=aw]" "[fw=fw]" {
    local wv
    if "`wt'" != "" local wv = substr("`wt'", 5, strlen("`wt'") - 5)
    foreach spec in "300" "300 bartlett" "500 lag(2)" "200 bartlett lag(3)" "800 notime nopanel" ///
        "300 acreg" "500 acreg lag(2) hac" "300 acreg lagdist(1) bartlett" "300 acreg notime nopanel" {
        local cut : word 1 of `spec'
        local bart = strpos("`spec'", "bartlett") > 0
        local acr = strpos("`spec'", "acreg") > 0
        local hac = strpos("`spec'", "hac") > 0
        local lag 0
        if regexm("`spec'", " lag\(([0-9]+)\)") local lag = regexs(1)
        local ld 0
        if regexm("`spec'", "lagdist\(([0-9]+)\)") local ld = regexs(1)
        local opts = subinstr(substr("`spec'", strlen("`cut'") + 1, .), "lag(", "lagcutoff(", .)
        local opts = subinstr("`opts'", "lagdist(", "lagdistcutoff(", .)
        local tv year
        local pv id
        if strpos("`spec'", "notime") local tv
        if strpos("`spec'", "nopanel") local pv
        capture drop _cc_d mu _cc_s
        quietly cppmlhdfe y x1 x2 `wt', absorb(id year) d(_cc_d) tolerance(1e-13) ///
            vce(conley `cut', lat(lat) lon(lon) `opts')
        matrix _cc_C = e(V)
        matrix _cc_C = _cc_C[1..2, 1..2]
        quietly predict double mu, mu
        quietly gen byte _cc_s = e(sample)
        mata: _cc_conley("x1 x2", "id year", "`wv'", "`tv'", "`pv'", `cut', `bart', `lag', `acr', `ld', `hac', "_cc_s", "_cc_R")
        mata: st_local("rel", strofreal(_cc_relv(st_matrix("_cc_C"), st_matrix("_cc_R")), "%21.0g"))
        local worst = max(`worst', `rel')
        local ++n
    }
}
capture drop _cc_d mu _cc_s
if `worst' < 1e-10 test_pass "conley: e(V) matches an independent PPML sandwich"
else test_fail "conley: e(V) matches an independent PPML sandwich" "rel `worst' over `n' specs"

* e() results and the header
capture noisily {
    quietly cppmlhdfe y x1 x2, absorb(id year) vce(conley 300, lat(lat) lon(lon) lagcutoff(2) bartlett)
    assert "`e(vce)'" == "conley" & "`e(vcetype)'" == "Conley"
    assert "`e(conley_lat)'" == "lat" & "`e(conley_lon)'" == "lon"
    assert "`e(conley_time)'" == "year" & "`e(conley_panel)'" == "id"
    assert "`e(conley_kernel)'" == "bartlett" & "`e(conley_method)'" == "hsiang"
    assert e(conley_cutoff) == 300 & e(conley_lag) == 2
    quietly levelsof id if e(sample)
    assert e(conley_periods) == 5 & e(conley_units) == r(r) & e(conley_pairs) > e(N)
    assert e(df) == e(N) - e(df_a) - e(rank)
    assert "`e(title4)'" == "and spatial and serial correlation (Conley)"
    assert "`e(clustvar)'" == "" & missing(e(N_clust))
    quietly cppmlhdfe y x1 x2, absorb(id year) vce(conl 300, lat(lat) lon(lon) acreg lagcutoff(1) hac)
    assert "`e(conley_method)'" == "acreg" & e(conley_hac) == 1 & e(conley_lagdist) == 0
}
if _rc test_fail "conley: e() results" "r(`=_rc')"
else test_pass "conley: e() results"

* missing coordinates leave the sample; refusals; vce(con) and vce(conv)
* keep their old meaning (r(9))
capture noisily {
    quietly cppmlhdfe y x1 x2, absorb(id year)
    local N0 = e(N)
    replace lat = . in 1
    quietly cppmlhdfe y x1 x2, absorb(id year) vce(conley 300, lat(lat) lon(lon))
    assert e(N) < `N0'
    quietly count if e(sample) & missing(lat)
    assert r(N) == 0
    replace lat = 31 in 1
    foreach bad in "conley, lat(lat) lon(lon)" "conley 0, lat(lat) lon(lon)" "conley 100, lat(lat)" ///
        "conley 100, lat(lat) lon(lon) notime nopanel lagcutoff(1)" "conley 100, lat(lat) lon(lon) hac" ///
        "conley 100, lat(lat) lon(lon) lagdistcutoff(1)" "conley 100, lat(lat) lon(lon) bogus" {
        capture cppmlhdfe y x1 x2, absorb(id year) vce(`bad')
        assert _rc == 198
    }
    capture cppmlhdfe y x1 x2, absorb(id year, savefe) vce(conley 100, lat(lat) lon(lon)) fevce(bootstrap, reps(2))
    assert _rc == 198
    capture cppmlhdfe y x1 x2, absorb(id year) vce(conley 100, lat(lat) lon(lon)) wildbootstrap
    assert _rc == 198
    capture cppmlhdfe y x1 x2, absorb(id year) vce(conley 100, lat(lat) lon(lon)) cluster(id)
    assert _rc == 198
    foreach v in con conv {
        capture cppmlhdfe y x1 x2, absorb(id year) vce(`v')
        assert _rc == 9
    }
    quietly cppmlhdfe y x1 x2, absorb(id year) vce(conventional)
    assert "`e(vce)'" == "robust"
    capture drop __hdfe*
}
if _rc test_fail "conley: sample, refusals and vce(con)/vce(conv)" "r(`=_rc')"
else test_pass "conley: sample, refusals and vce(con)/vce(conv)"

* the word in any case; a typed panel with nopanel; the xtset time counts
* periods of its delta
capture noisily {
    tempname Vc
    quietly cppmlhdfe y x1 x2, absorb(id year) vce(conley 300, lat(lat) lon(lon) lagcutoff(2) acreg lagdist(1) hac)
    matrix `Vc' = e(V)
    assert missing(e(conley_tdelta))
    quietly cppmlhdfe y x1 x2, absorb(id year) vce(Conley 300, lat(lat) lon(lon) lagcutoff(2) acreg lagdist(1) hac)
    assert mreldif(e(V), `Vc') == 0
    capture cppmlhdfe y x1 x2, absorb(id year) vce(conley 300, lat(lat) lon(lon) panel(id) nopanel)
    assert _rc == 198
    generate int _y5 = 5 * year
    quietly xtset id _y5, delta(5)
    quietly cppmlhdfe y x1 x2, absorb(id year) vce(conley 300, lat(lat) lon(lon) lagcutoff(2) acreg lagdist(1) hac)
    assert mreldif(e(V), `Vc') == 0 & e(conley_tdelta) == 5 & "`e(conley_time)'" == "_y5"
    quietly xtset id year
    drop _y5
}
if _rc test_fail "conley: vce(Conley), panel() with nopanel, xtset delta" "r(`=_rc')"
else test_pass "conley: vce(Conley), panel() with nopanel, xtset delta"
capture mata: mata drop _cc_relv() _cc_partial() _cc_conley()
capture matrix drop _cc_R _cc_C

* vce(conley): the header shows the distance and lag cutoffs, at estimation
* and on replay
clear
set seed 5
set obs 400
gen id = ceil(_n / 4)
gen year = mod(_n - 1, 4) + 1
gen double lat = 30 + 5 * runiform()
gen double lon = -90 + 5 * runiform()
gen double x = rnormal()
gen double y = rpoisson(exp(1 + .3 * x))
xtset id year
tempfile conley_log conley_replay
capture noisily run_logged `"`conley_log'"' : cppmlhdfe y x, absorb(id year) vce(conley 300, lat(lat) lon(lon) lagcutoff(1))
local conley_rc = _rc
local conley_found = 0
if !`conley_rc' {
    capture noisily run_logged `"`conley_replay'"' : cppmlhdfe
    local conley_rc = _rc
    foreach item in "Conley cutoff (km)" "Conley lag cutoff" {
        log_lines `"`conley_log'"' "`item'"
        local conley_found = `conley_found' + r(n)
        log_lines `"`conley_replay'"' "`item'"
        local conley_found = `conley_found' + r(n)
    }
}
if `conley_rc' == 0 & `conley_found' == 4 test_pass "conley: the header shows the cutoffs"
else test_fail "conley: the header shows the cutoffs" "rc=`conley_rc' lines found=`conley_found' of 4"

}

print_summary "cppmlhdfe_conley"
global CTOOLS_TEST_COMPLETE "checks"
