* excludeby() and weights, ctools additions to rangestat. Every statistic is
* checked against a brute-force Mata reference over the same windows; the
* weighted formulas against collapse and summarize, detail on the kept rows of
* sampled windows; excludeby() of a unique variable against excludeself; unit
* weights against no weights; and the results for one thread against several.
capture do "tests/stata/lib/validate_setup.do"
if _rc do "validate_setup.do"

capture mata: mata drop _crx_pct()
capture mata: mata drop _crx_ref()
capture mata: mata drop _crx_store()
mata:
/* The columns of R as new double variables ref_1, ref_2, ... */
void _crx_store(real matrix R)
{
    string rowvector names
    names = "ref_" :+ strofreal(1..cols(R))
    (void) st_addvar("double", names)
    st_store(., names, R)
}

/* Percentile p of values x with weights w, sorted by value and equal values
   by weight: _pctile's rule as collapse applies it (with a negative weight
   and a total of zero or less, collapse's rescaled rule) */
real scalar _crx_pct(real colvector x, real colvector w, real scalar p)
{
    real colvector xs, ws
    real scalar W, P, G, cum, i, n, neg, a, b, j, k, t, total, m

    n = rows(x)
    if (n == 0) return(.)
    xs = x
    ws = w
    W = 0
    for (i = 1; i <= n; i++) W = W + ws[i]
    neg = any(ws :< 0)
    if (neg & !(W > 0)) {
        if (W == 0) return(.)
        a = 1
        while (a <= n) {
            b = a
            while (b < n) {
                if (xs[b + 1] != xs[a]) break
                b++
            }
            for (j = a; j < b - (j - a); j++) {
                k = b - (j - a)
                t = xs[j]; xs[j] = xs[k]; xs[k] = t
                t = ws[j]; ws[j] = ws[k]; ws[k] = t
            }
            a = b + 1
        }
        m = n
        total = 0
        for (i = 1; i <= n; i++) total = total + ws[i] * m / W
        G = total * p / 100
        cum = 0
        for (i = 1; i <= n; i++) {
            cum = cum + ws[i] * m / W
            if (cum >= G - 1e-6) break
        }
        if (i > n) i = n
        if (abs(cum - G) <= 1e-6 & i < n) return((xs[i] + xs[i + 1]) / 2)
        return(xs[i])
    }
    P = W * p / 100
    i = 1
    cum = ws[1]
    while (i < n & cum < P) {
        i++
        cum = cum + ws[i]
    }
    if (cum == P & !neg) {
        while (i < n) {
            if (cum + ws[i + 1] != P) break
            i++
            cum = cum + ws[i]
        }
    }
    if (cum == P & i < n) return((xs[i] + xs[i + 1]) / 2)
    return(xs[i])
}

/* The statistics codes of every row: windows of rows with a key in
   [L, H] (missing: unbounded) within group G, in key order (ties in row
   order); rows of the current row's class C left out (C missing: none),
   or the current row under exself; rows with a missing or zero weight
   join no window */
real matrix _crx_ref(real colvector K, real colvector L, real colvector H,
    real colvector G, real colvector C, real scalar exself, real colvector X,
    real colvector W, real scalar wtype, real rowvector codes)
{
    real scalar N, i, r, s, m, n, code, Wt, mean, ss, df, v, d2
    real colvector ord, idx, ex, wv, xv, valid, xs, ws, d, Ks, o, xu
    real matrix R, info
    real scalar g, a, b, e, lo, hi, ws0, we0, l, u, mid

    N = rows(K)
    R = J(N, cols(codes), .)
    ord = order((G, K, (1::N)), (1, 2, 3))
    Ks = K[ord]
    info = panelsetup(G[ord], 1)
    for (g = 1; g <= rows(info); g++) {
        a = info[g, 1]
        b = info[g, 2]
        /* rows with a key are a..e; missing keys sort last */
        e = b
        while (e >= a) {
            if (Ks[e] < .) break
            e--
        }
        for (r = a; r <= e; r++) {
            i = ord[r]
            lo = L[i]
            hi = H[i]
            /* the window: keys in [lo, hi] among a..e, by binary search */
            l = a
            u = e + 1
            if (lo < .) {
                while (l < u) {
                    mid = floor((l + u) / 2)
                    if (Ks[mid] < lo) l = mid + 1
                    else u = mid
                }
            }
            ws0 = l
            l = ws0
            u = e + 1
            if (hi < .) {
                while (l < u) {
                    mid = floor((l + u) / 2)
                    if (Ks[mid] <= hi) l = mid + 1
                    else u = mid
                }
            }
            else l = e + 1
            we0 = l - 1
            if (we0 < ws0) continue
            idx = ord[ws0..we0]
            m = rows(idx)
            if (C[i] < .) ex = C[idx] :== C[i]
            else if (exself) ex = idx :== i
            else ex = J(m, 1, 0)
            wv = (W[idx] :< .) :& (W[idx] :!= 0)
            xv = X[idx]
            valid = (!ex) :& wv :& (xv :< .)
            xs = select(xv, valid)
            ws = select(W[idx], valid)
            n = rows(xs)
            if (n == 0 | cols(xs) == 0) {
                n = 0
                xs = J(0, 1, .)
                ws = J(0, 1, .)
                xu = xs
            }
            else {
                xu = xs
                /* by value, equal values by weight, as collapse orders them;
                   first/last use xv, which keeps the window's order */
                o = order((xs, ws), (1, 2))
                xs = xs[o]
                ws = ws[o]
            }
            Wt = n ? quadsum(ws) : 0
            mean = n ? quadsum(ws :* xs) / Wt : .
            for (s = 1; s <= cols(codes); s++) {
                code = codes[s]
                v = .
                if (code == 0) v = n == 0 ? 0 : ((wtype <= 1) ? n : Wt)
                else if (code == 1) v = mean
                else if (code == 2) v = n == 0 ? 0 : (wtype == 1 ? quadsum(ws :* xs) * n / Wt : quadsum(ws :* xs))
                else if (code == 3) v = n ? min(xs) : .
                else if (code == 4) v = n ? max(xs) : .
                else if (code == 5 | code == 6) {
                    if (n) {
                        d = xs :- mean
                        ss = quadsum(ws :* d :* d)
                        if (wtype == 0) df = n - 1
                        else if (wtype == 1) {
                            df = n - 1
                            ss = ss * (n / Wt)
                        }
                        else df = Wt - 1
                        if (df > 0) v = ss / df
                        if (code == 5 & v < .) v = sqrt(v)
                    }
                }
                else if (code == 7) v = _crx_pct(xs, ws, 50)
                else if (code == 8) {
                    if (n) v = _crx_pct(xs, ws, 75) - _crx_pct(xs, ws, 25)
                }
                else if (code == 9) v = (ex[1] | !wv[1]) ? . : xv[1]
                else if (code == 10) v = (ex[m] | !wv[m]) ? . : xv[m]
                else if (code == 11) v = n ? xu[1] : .
                else if (code == 12) v = n ? xu[n] : .
                else if (code >= 13 & code <= 20) {
                    v = _crx_pct(xs, ws, (1, 5, 10, 25, 75, 90, 95, 99)[code - 12])
                }
                else if (code == 21 | code == 22) {
                    if (n >= 2) {
                        d = xs :- mean
                        d2 = quadsum(ws :* d :* d) / Wt
                        if (d2 > 0) {
                            if (code == 21) v = (quadsum(ws :* d :* d :* d) / Wt) / d2^1.5
                            else v = (quadsum(ws :* d :* d :* d :* d) / Wt) / d2^2
                        }
                    }
                }
                else if (code == 23) v = m
                else if (code == 24) v = m - n
                else if (code == 25) v = n
                R[i, s] = v
            }
        }
    }
    return(R)
}
end

* _crx_data n seed groups: keys with ties and missing values, values with
* missing codes, weights with zeros and missing values, classes with several
* rows each (and missing codes), as numbers and strings
capture program drop _crx_data
program define _crx_data
    args n seed groups
    clear
    set seed `seed'
    set obs `n'
    gen long id = _n
    gen long g = floor(runiform() * `groups')
    gen str3 gs = "g" + string(g)
    gen double t = floor(runiform() * 25)
    replace t = . if runiform() < .03
    gen double x = round(rnormal() * 10, .25)
    replace x = . if runiform() < .08
    replace x = .a if runiform() < .02
    gen double y = round(rnormal() * 3 + x / 4, .5)
    replace y = . if runiform() < .05
    gen double w = floor(runiform() * 5)
    replace w = . if runiform() < .03
    gen double wh = w / 2
    gen double wi = w - 1.5
    gen double one = 1
    gen long firm = floor(runiform() * max(2, `n' / 4))
    replace firm = . if runiform() < .05
    replace firm = .b if runiform() < .02
    gen str8 sfirm = cond(firm == ., "", cond(firm == .b, "b", "f" + string(firm)))
    gen double lo = t - floor(runiform() * 4)
    replace lo = . if runiform() < .05
    gen double hi = t + floor(runiform() * 4) - 1
    replace hi = . if runiform() < .05
end

* _crx_run "label" wtype exself classvar "crangestat options" "weight": runs
* crangestat with every statistic the weight allows and compares each with
* the reference. Data from _crx_data (variables bounds lo/hi when the
* interval names them; group g when by(g) is given).
capture program drop _crx_run
program define _crx_run
    args label wtype exself classvar opts wexp ifexp
    local codes 0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24
    local spec
    local keep
    local names
    local j = 0
    foreach s of local codes {
        local ++j
        local name : word `j' of count mean sum min max sd variance median iqr first last firstnm lastnm p1 p5 p10 p25 p75 p90 p95 p99 skewness kurtosis obs missing
        if `wtype' == 4 & inlist(`s', 5, 6, 21, 22) continue
        if `wtype' == 3 & inlist(`s', 21, 22) continue
        local spec `spec' (`name') r_`name'=x
        local keep `keep' `s'
        local names `names' `name'
    }
    capture drop r_*
    capture drop ref_*
    capture noisily crangestat `spec' `ifexp' `wexp', `opts'
    if _rc {
        test_fail "`label'" "crangestat failed with r(`=_rc')"
        exit
    }
    * the reference over the same sample and windows
    tempvar K L H G C W
    quietly {
        gen double `K' = t
        if `"`ifexp'"' != "" replace `K' = . if !(`=substr(`"`ifexp'"', 4, .)')
        local interval = substr(`"`opts'"', strpos(`"`opts'"', "interval(") + 9, .)
        local interval = substr(`"`interval'"', 1, strpos(`"`interval'"', ")") - 1)
        tokenize `interval'
        foreach b in L H {
            local bound = cond("`b'" == "L", "`2'", "`3'")
            capture confirm numeric variable `bound'
            if !_rc gen double ``b'' = `bound'
            else if "`bound'" == "." gen double ``b'' = .
            else gen double ``b'' = `K' + `bound'
        }
        if strpos(`"`opts'"', "by(g)") egen long `G' = group(g), missing
        else gen byte `G' = 1
        if "`classvar'" != "" egen long `C' = group(`classvar'), missing
        else gen byte `C' = .
        if `"`wexp'"' != "" {
            local wv = substr(`"`wexp'"', strpos(`"`wexp'"', "=") + 1, .)
            local wv = subinstr(`"`wv'"', "]", "", .)
            gen double `W' = `wv'
        }
        else gen double `W' = 1
    }
    mata: _crx_store(_crx_ref(st_data(., "`K'"), st_data(., "`L'"), st_data(., "`H'"), ///
        st_data(., "`G'"), st_data(., "`C'"), `exself', st_data(., "x"), st_data(., "`W'"), ///
        `wtype', strtoreal(tokens("`keep'"))))
    local bad
    local j = 0
    foreach s of local keep {
        local ++j
        local name : word `j' of `names'
        capture assert (r_`name' == ref_`j') | (!missing(r_`name', ref_`j') & ///
            reldif(r_`name', ref_`j') < cond(inlist(`s', 21, 22), 1e-8, 1e-10))
        if _rc local bad `bad' `name'
    }
    drop ref_*
    if "`bad'" == "" test_pass "`label'"
    else test_fail "`label'" "differs from the reference: `bad'"
end

quietly {
    print_section "excludeby() and weights against the reference"
    local w0 ""
    local w1 "[aw=w]"
    local w2 "[fw=w]"
    local w3 "[iw=wi]"
    local w4 "[pw=wh]"
    foreach n in 300 1000 {
        _crx_data `n' `=1000 + `n'' 3
        foreach interval in "t 0 0" "t -3 2" "t . ." "t -2 ." "t lo hi" {
            foreach wt in 0 1 2 3 4 {
                * excludeby() of a number; of a string and of two variables
                _crx_run "n=`n' interval(`interval') by(g) excludeby(firm) wt`wt'" ///
                    `wt' 0 firm "interval(`interval') by(g) excludeby(firm)" "`w`wt''"
                if `wt' <= 1 & inlist("`interval'", "t -3 2", "t lo hi") {
                    _crx_run "n=`n' interval(`interval') excludeby(sfirm) wt`wt'" ///
                        `wt' 0 sfirm "interval(`interval') excludeby(sfirm)" "`w`wt''"
                    _crx_run "n=`n' interval(`interval') by(g) excludeby(gs firm) wt`wt'" ///
                        `wt' 0 "gs firm" "interval(`interval') by(g) excludeby(gs firm)" "`w`wt''"
                }
                * weights alone, and with excludeself
                if `wt' & inlist("`interval'", "t -3 2", "t . .", "t lo hi") {
                    _crx_run "n=`n' interval(`interval') by(g) wt`wt'" ///
                        `wt' 0 "" "interval(`interval') by(g)" "`w`wt''"
                    _crx_run "n=`n' interval(`interval') excludeself wt`wt'" ///
                        `wt' 1 "" "interval(`interval') excludeself" "`w`wt''"
                }
            }
        }
        * if, with excludeby() and weights
        _crx_run "n=`n' if, excludeby(firm) aw" 1 0 firm ///
            "interval(t -4 1) by(g) excludeby(firm)" "[aw=w]" "if mod(id, 5) != 0"
    }

    * Large by-groups: prefix sums, sparse tables and rows shared out in
    * chunks (one group of 12,000 rows); many small groups across threads
    clear
    _crx_data 12000 77 1
    replace t = floor(runiform() * 1500) if !missing(t)
    replace lo = t - floor(runiform() * 4) if !missing(lo)
    replace hi = t + floor(runiform() * 4) - 1 if !missing(hi)
    _crx_run "one large group excludeby(firm)" 0 0 firm "interval(t -1 1) excludeby(firm)" ""
    _crx_run "one large group excludeby(firm) bounds" 0 0 firm "interval(t lo hi) excludeby(firm)" ""
    _crx_run "one large group excludeby(firm) aw" 1 0 firm "interval(t -1 0) excludeby(firm)" "[aw=w]"
    _crx_run "one large group fw" 2 0 "" "interval(t 0 1)" "[fw=w]"
    _crx_data 6000 78 400
    _crx_run "many groups excludeby(firm)" 0 0 firm "interval(t -6 6) by(g) excludeby(firm)" ""
    _crx_run "many groups excludeby(firm) iw" 3 0 firm "interval(t . .) by(g) excludeby(firm)" "[iw=wi]"
}

quietly {
    print_section "excludeby() of a unique variable is excludeself"
    local base (count) a1=x (mean) a2=x (sum) a3=x (min) a4=x (max) a5=x
    local base `base' (median) a8=x (iqr) a9=x (first) a10=x (last) a11=x
    local base `base' (firstnm) a12=x (lastnm) a13=x (p10) a14=x (p90) a15=x
    local base `base' (obs) a18=x (missing) a19=x
    local spread (sd) a6=x (variance) a7=x
    local shape (skewness) a16=x (kurtosis) a17=x
    local all `base' `spread' `shape'
    foreach n in 200 5000 {
        foreach interval in "t -2 2" "t . ." "t lo hi" {
            _crx_data `n' `=50 + `n'' 4
            crangestat `all', interval(`interval') by(g) excludeself
            rename a* s*
            crangestat `all', interval(`interval') by(g) excludeby(id)
            local bad
            forvalues j = 1/19 {
                capture assert (a`j' == s`j') | reldif(a`j', s`j') < 1e-13
                if _rc local bad `bad' `j'
            }
            if "`bad'" == "" test_pass "excludeby(id) is excludeself, n=`n' interval(`interval')"
            else test_fail "excludeby(id) is excludeself, n=`n' interval(`interval')" "statistics `bad'"
        }
    }

    print_section "Unit weights are no weights"
    _crx_data 3000 91 3
    crangestat `all', interval(t -3 3) by(g) excludeby(firm)
    rename a* u*
    foreach wt in aw fw iw pw {
        local stats `all'
        if "`wt'" == "pw" local stats `base'
        if "`wt'" == "iw" local stats `base' `spread'
        capture drop a*
        crangestat `stats' [`wt'=one], interval(t -3 3) by(g) excludeby(firm)
        local bad
        forvalues j = 1/19 {
            capture confirm variable a`j'
            if _rc continue
            capture assert (a`j' == u`j') | reldif(a`j', u`j') < 1e-12
            if _rc local bad `bad' `j'
        }
        if "`bad'" == "" test_pass "[`wt'=1] is unweighted"
        else test_fail "[`wt'=1] is unweighted" "statistics `bad'"
    }

    print_section "Threads"
    foreach wexp in "" "[aw=w]" {
        _crx_data 40000 5 2
        crangestat `all' `wexp', interval(t -2 2) by(g) excludeby(firm) threads(1)
        rename a* s*
        crangestat `all' `wexp', interval(t -2 2) by(g) excludeby(firm) threads(4)
        local bad
        forvalues j = 1/19 {
            capture assert a`j' == s`j'
            if _rc local bad `bad' `j'
        }
        if "`bad'" == "" test_pass "one thread and four agree `wexp'"
        else test_fail "one thread and four agree `wexp'" "statistics `bad'"
    }
}

quietly {
    print_section "Weighted formulas against collapse and summarize"
    _crx_data 400 2024 2
    local sampled 0
    foreach wt in aw fw iw pw {
        local wv = cond("`wt'" == "iw", "wi", cond("`wt'" == "pw", "wh", "w"))
        local stats (count) c=x (sum) s=x (mean) m=x (min) mn=x (max) mx=x (median) md=x ///
            (p25) q1=x (p75) q3=x (p10) d1=x (p90) d9=x
        if "`wt'" != "pw" local stats `stats' (sd) sd=x
        capture drop c s m mn mx md q1 q3 d1 d9 sd
        crangestat `stats' [`wt'=`wv'], interval(t -3 3) by(g) excludeby(firm)
        local bad
        forvalues k = 1/25 {
            local i = 1 + mod(`k' * 37, _N)
            if missing(t[`i']) continue
            local ti = t[`i']
            local gi = g[`i']
            local fi = firm[`i']
            preserve
            keep if g == `gi' & t >= `ti' - 3 & t <= `ti' + 3 & !missing(t) & ///
                firm != `fi' & !missing(x) & !missing(`wv') & `wv' != 0
            if _N == 0 {
                restore
                continue
            }
            local ++sampled
            local cstats (count) c=x (sum) s=x (mean) m=x (min) mn=x (max) mx=x ///
                (median) md=x (p25) q1=x (p75) q3=x (p10) d1=x (p90) d9=x
            if "`wt'" != "pw" local cstats `cstats' (sd) sd=x
            collapse `cstats' [`wt'=`wv']
            foreach v in c s m mn mx md q1 q3 d1 d9 sd {
                if "`wt'" == "pw" & "`v'" == "sd" continue
                local want_`v' = `v'[1]
            }
            restore
            foreach v in c s m mn mx md q1 q3 d1 d9 sd {
                if "`wt'" == "pw" & "`v'" == "sd" continue
                local got = `v'[`i']
                if !((`got' == `want_`v'') | (!missing(`got', `want_`v'') & ///
                    reldif(`got', `want_`v'') < 1e-10)) local bad `bad' `v'@`i'
            }
        }
        if "`bad'" == "" test_pass "[`wt'] windows match collapse of their kept rows"
        else test_fail "[`wt'] windows match collapse of their kept rows" "`bad'"
    }
    foreach wt in aw fw {
        capture drop sk ku
        crangestat (skewness) sk=x (kurtosis) ku=x [`wt'=w], interval(t -3 3) by(g) excludeby(firm)
        local bad
        forvalues k = 1/20 {
            local i = 1 + mod(`k' * 53, _N)
            if missing(t[`i']) continue
            summarize x [`wt'=w] if g == g[`i'] & t >= t[`i'] - 3 & t <= t[`i'] + 3 & ///
                !missing(t) & firm != firm[`i'] & w != 0, detail
            if r(N) < 2 continue
            if !(reldif(sk[`i'], r(skewness)) < 1e-8 | (missing(sk[`i']) & missing(r(skewness)))) ///
                local bad `bad' sk@`i'
            if !(reldif(ku[`i'], r(kurtosis)) < 1e-8 | (missing(ku[`i']) & missing(r(kurtosis)))) ///
                local bad `bad' ku@`i'
        }
        if "`bad'" == "" test_pass "[`wt'] skewness and kurtosis match summarize, detail"
        else test_fail "[`wt'] skewness and kurtosis match summarize, detail" "`bad'"
    }
    if `sampled' >= 60 test_pass "collapse comparisons sampled `sampled' windows"
    else test_fail "collapse comparisons sampled `sampled' windows" "too few nonempty windows"
}

quietly {
    print_section "Peer statistics as in the motivating example"
    * firm-level panel: market-year cells, several establishments per firm
    clear
    set seed 4
    set obs 3000
    gen long market = floor(runiform() * 6)
    gen int year = 2000 + floor(runiform() * 4)
    gen long firm_id = floor(runiform() * 150)
    gen double wage = round(20 + rnormal() * 5, .01)
    gen double employment = 1 + floor(runiform() * 50)
    crangestat (mean) peer_wage=wage (sum) peer_employment=employment, ///
        interval(year 0 0) by(market) excludeby(firm_id)
    bysort market year: egen double S_g = total(wage)
    by market year: egen double N_g = count(wage)
    by market year: egen double E_g = total(employment)
    bysort market year firm_id: egen double S_f = total(wage)
    by market year firm_id: egen double N_f = count(wage)
    by market year firm_id: egen double E_f = total(employment)
    gen double want_wage = (S_g - S_f) / (N_g - N_f)
    gen double want_emp = E_g - E_f
    capture assert reldif(peer_wage, want_wage) < 1e-12 | (missing(peer_wage) & N_g == N_f)
    if _rc test_fail "leave-firm-out mean" "differs from the totals"
    else test_pass "leave-firm-out mean"
    capture assert peer_employment == want_emp
    if _rc test_fail "leave-firm-out sum" "differs from the totals"
    else test_pass "leave-firm-out sum"
    * weighted: employment-weighted mean wage of the other firms
    crangestat (mean) wpeer=wage [aw=employment], interval(year 0 0) by(market) excludeby(firm_id)
    gen double ew = employment * wage
    bysort market year: egen double EW_g = total(ew)
    bysort market year firm_id: egen double EW_f = total(ew)
    gen double want_w = (EW_g - EW_f) / (E_g - E_f)
    capture assert reldif(wpeer, want_w) < 1e-12 | (missing(wpeer) & N_g == N_f)
    if _rc test_fail "leave-firm-out weighted mean" "differs from the totals"
    else test_pass "leave-firm-out weighted mean"
}

quietly {
    print_section "Missing classes, strL classes, casewise, flexible statistics"
    * rows with a missing class share it; .b is a class of its own
    clear
    input double(t x) long firm
    1 1 .
    1 2 .
    1 4 .b
    1 8 3
    1 16 3
    end
    crangestat (sum) s=x, interval(t 0 0) excludeby(firm)
    capture assert s == cond(_n <= 2, 28, cond(_n == 3, 27, 7))
    if _rc test_fail "missing classes" "sums `=s[1]' `=s[2]' `=s[3]' `=s[4]' `=s[5]'"
    else test_pass "missing classes"

    * strL classes, also beyond what the plugin reads
    _crx_data 600 12 2
    gen strL lfirm = sfirm
    replace lfirm = lfirm + 3000 * "z" if mod(firm, 3) == 0
    gen str2045 dummy = ""
    drop dummy
    crangestat (mean) a=x (median) b=x, interval(t -2 2) by(g) excludeby(lfirm)
    egen long lclass = group(lfirm), missing
    crangestat (mean) a2=x (median) b2=x, interval(t -2 2) by(g) excludeby(lclass)
    capture assert a == a2 & b == b2
    if _rc test_fail "strL excludeby()" "differs from its class numbers"
    else test_pass "strL excludeby()"

    * casewise with weights: complete rows of x and y, the weight's zeros out
    _crx_data 800 31 2
    crangestat (mean) cm_x=x cm_y=y (obs) co=x y (missing) cmi=x y [aw=w], interval(t -2 2) ///
        by(g) excludeby(firm) casewise
    gen double xc = x if !missing(x, y)
    gen double yc = y if !missing(x, y)
    crangestat (mean) rx=xc ry=yc (count) rn=xc [aw=w], interval(t -2 2) by(g) excludeby(firm)
    gen double xr = xc if !missing(w) & w != 0
    crangestat (count) rawn=xr, interval(t -2 2) by(g) excludeby(firm)
    capture assert (cm_x == rx | reldif(cm_x, rx) < 1e-13) & (cm_y == ry | reldif(cm_y, ry) < 1e-13)
    local ok1 = !_rc
    capture assert co == cond(rawn > 0, rawn, .) | (missing(co) & missing(rawn))
    local ok2 = !_rc
    capture assert cmi == cond(rawn > 0, 0, .) | (missing(cmi) & missing(rawn))
    local ok3 = !_rc
    if `ok1' & `ok2' & `ok3' test_pass "casewise with weights and excludeby()"
    else test_fail "casewise with weights and excludeby()" "mean `ok1' obs `ok2' missing `ok3'"

    * flexible statistics leave the class out too
    _crx_data 300 8 1
    crangestat (corr) x y, interval(t -3 3) excludeby(firm)
    local bad 0
    forvalues i = 1(7)300 {
        if missing(t[`i']) continue
        quietly count if t >= t[`i'] - 3 & t <= t[`i'] + 3 & !missing(t) & firm != firm[`i'] & ///
            !missing(x, y)
        if r(N) < 2 continue
        correlate x y if t >= t[`i'] - 3 & t <= t[`i'] + 3 & !missing(t) & firm != firm[`i']
        if !(reldif(corr_x[`i'], r(rho)) < 1e-10 | (missing(corr_x[`i']) & missing(r(rho)))) local ++bad
        if corr_nobs[`i'] != r(N) local ++bad
    }
    if `bad' == 0 test_pass "(corr) with excludeby()"
    else test_fail "(corr) with excludeby()" "`bad' rows differ"
}

quietly {
    print_section "Errors"
    _crx_data 100 3 1
    gen double wfrac = w + .5
    gen double wneg = w - 1
    local i = 0
    foreach c in "(mean) a=x [fw=wfrac], interval(t -1 1)|401" ///
        "(mean) a=x [aw=wneg], interval(t -1 1)|402" ///
        "(mean) a=x [pw=wneg], interval(t -1 1)|402" ///
        "(sd) a=x [pw=w], interval(t -1 1)|135" ///
        "(variance) a=x [pw=w], interval(t -1 1)|135" ///
        "(skewness) a=x [iw=w], interval(t -1 1)|135" ///
        "(kurtosis) a=x [pw=w], interval(t -1 1)|135" ///
        "(corr) x y [aw=w], interval(t -1 1)|101" ///
        "(mean) a=x, interval(t -1 1) excludeby(nosuchvar)|111" {
        local ++i
        gettoken cmd want : c, parse("|")
        local want = substr("`want'", 2, .)
        capture crangestat `cmd'
        local rc = _rc
        capture confirm new variable a
        local clean = !_rc
        if `rc' == `want' & `clean' test_pass "error r(`want'): `cmd'"
        else test_fail "error r(`want'): `cmd'" "got r(`rc'), new variables left: `=!`clean''"
    }
    * iweights may be negative, and fweights of zero are fine
    capture crangestat (mean) a=x [iw=wneg], interval(t -1 1)
    if _rc test_fail "negative iweights" "r(`=_rc')"
    else test_pass "negative iweights"
}
print_summary "crangestat_excludeby"

    global CTOOLS_TEST_COMPLETE "checks"
