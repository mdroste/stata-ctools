* S-Gini, sumdist's quantile groups, the decomposition by income source and
* graph(). Reference: SSC sumdist 2.1.0; the S-Gini and the source terms
* against their definitions computed here with Stata commands.
do "tests/stata/lib/validate_setup.do"
which sumdist
which lorenz

capture program drop _cx_near
program define _cx_near
    args name a b tol
    if "`tol'" == "" local tol 1e-11
    local d = abs(`a' - `b') / max(abs(`b'), 1e-300)
    if missing(`a') & missing(`b') local d 0
    else if missing(`a') | missing(`b') local d .
    if `d' <= `tol' test_pass "`name'"
    else test_fail "`name'" "cineq `=string(`a', "%21.15g")' reference `=string(`b', "%21.15g")'"
end

capture program drop _cx_rc
program define _cx_rc
    gettoken name 0 : 0
    gettoken want 0 : 0
    capture `macval(0)'
    if _rc == `want' test_pass "`name'"
    else test_fail "`name'" "rc `=_rc', expected `want'"
end

* _cx_sgini x w nu: the S-Gini from its definition, 1 - sum d x / m with
* d = (1 - F_(i-1))^nu - (1 - F_i)^nu over the sorted values
capture program drop _cx_sgini
program define _cx_sgini, rclass
    args x w nu
    preserve
    quietly keep if !missing(`x', `w') & `w' > 0 & `x' > 0
    sort `x', stable
    quietly summarize `x' [aw=`w']
    local m = r(mean)
    tempvar F Fl d
    quietly generate double `F' = sum(`w')
    quietly replace `F' = `F' / `F'[_N]
    quietly generate double `Fl' = cond(_n == 1, 0, `F'[_n-1])
    quietly generate double `d' = (1 - `Fl')^`nu' - max(1 - `F', 0)^`nu'
    quietly replace `d' = `d' * (`m' - `x')
    quietly summarize `d', meanonly
    return scalar sgini = r(sum) / `m'
    restore
end

* _cx_curve k ref: serset k of the graph in memory (one curve: y, then the
* population share, a float) has 101 points at shares 0, .01, ..., 1 whose y values
* equal the 1 x 101 matrix ref (cineq writes them with %12.0g and the graph
* keeps them as floats, so to 2e-7 relative, a few float steps). r(bad) is
* the number of points that differ, r(N) the points.
capture program drop _cx_curve
program define _cx_curve, rclass
    args k ref
    preserve
    capture {
        serset set `k'
        serset use, clear
    }
    if _rc {
        return scalar N = 0
        return scalar bad = .
        restore
        exit
    }
    unab vars : _all
    local y : word 1 of `vars'
    local p : word 2 of `vars'
    tempvar want
    quietly generate double `want' = .
    if _N == colsof(`ref') {
        forvalues i = 1/`=_N' {
            quietly replace `want' = `ref'[1, `i'] in `i'
        }
    }
    quietly count if !(reldif(`y', `want') <= 2e-7 & `p' == float((_n - 1)/100))
    return scalar bad = r(N)
    return scalar N = _N
    restore
end

* _cx_reference type x [if]: matrix _cxR, the 101 points of the curve from
* the references: lorenz 1.0.3 (Lorenz and generalized Lorenz ordinates) or
* the minimum, _pctile's percentiles and the maximum (Pen's parade)
capture program drop _cx_reference
program define _cx_reference
    syntax anything(name=args) [if]
    gettoken type x : args
    if "`type'" == "lorenz" | "`type'" == "glorenz" {
        local gen = cond("`type'" == "glorenz", "generalized", "")
        quietly lorenz estimate `x' `if', nquantiles(100) `gen'
        matrix _cxR = e(b)
    }
    else {
        quietly summarize `x' `if'
        matrix _cxR = J(1, 101, .)
        matrix _cxR[1, 1] = r(min)
        matrix _cxR[1, 101] = r(max)
        quietly _pctile `x' `if', nquantiles(100)
        forvalues k = 1/99 {
            matrix _cxR[1, `k' + 1] = r(r`k')
        }
    }
end

* ---------------------------------------------------------------------------
* S-Gini
* ---------------------------------------------------------------------------
clear
set seed 271828
set obs 3000
generate double x = exp(rnormal(2, .8))
generate double w = runiformint(1, 9)
generate double xt = round(x, 2) + 1
foreach v in x xt {
    foreach wt in one w {
        if "`wt'" == "one" {
            capture drop one
            generate double one = 1
            local wexp
        }
        else local wexp [aw=w]
        cineq `v' `wexp', stats(gini sgini1.5 sgini2 sgini3 sgini(4.5)) noprint
        _cx_near "S-Gini(2) is the Gini, `v' `wt'" `=r(sgini2)' `=r(gini)' 1e-12
        foreach nu in 1.5 2 3 4.5 {
            local nm = "sgini" + subinstr("`nu'", ".", "_", .)
            local got_`nm' = r(`nm')
        }
        foreach nu in 1.5 2 3 4.5 {
            local nm = "sgini" + subinstr("`nu'", ".", "_", .)
            local got `got_`nm''
            _cx_sgini `v' `wt' `nu'
            _cx_near "S-Gini(`nu') `v' `wt'" `got' `=r(sgini)'
        }
    }
}
* by(): each group as on its own
generate byte g = mod(_n, 4)
cineq x [fw=w], by(g) stats(sgini3) noprint
matrix R = r(stats)
forvalues k = 0/3 {
    quietly cineq x [fw=w] if g == `k', stats(sgini3) noprint
    _cx_near "S-Gini by(), group `k'" `=R[`k' + 1, 1]' `=r(sgini3)' 1e-12
}
* bootstrap: S-Gini(2) replicates are the Gini's
cineq x [aw=w], stats(gini sgini2 sgini3) reps(40) seed(9) noprint
matrix SE = r(se)
_cx_near "bootstrap S-Gini(2) is the Gini" `=SE[1, 2]' `=SE[1, 1]' 1e-10
* S-Gini(3)'s bootstrap standard error against Stata's bootstrap of the
* definition above: two estimates from 1,000 replicates each, so they agree
* to sampling noise (about 3% apart on average; 15% allowed)
quietly cineq x [aw=w], stats(sgini3) reps(1000) seed(9) noprint
local se = r(se_sgini3)
quietly bootstrap r(sgini), reps(1000) seed(19): _cx_sgini x w 3
local ref = _se[_bs_1]
_cx_near "bootstrap S-Gini(3)" `se' `ref' 0.15
_cx_rc "S-Gini parameter must be positive" 198 cineq x, stats(sgini0)
_cx_rc "sgini() parameter must be positive" 125 cineq x, sgini(-1)

* ---------------------------------------------------------------------------
* sumdist's quantile groups
* ---------------------------------------------------------------------------
foreach data in nlsw fine ties {
    if "`data'" == "nlsw" {
        sysuse nlsw88, clear
        local v wage
        local wv hours
        local wtypes none aw fw pw
    }
    else if "`data'" == "fine" {
        clear
        set obs 2500
        generate double v = exp(rnormal())
        * sumdist copies the weights into a float
        generate float w = runiform() * 10
        local v v
        local wv w
        local wtypes none aw iw
    }
    else {
        * few distinct values: duplicate cut points leave empty groups
        clear
        set obs 400
        generate double v = runiformint(1, 4)
        generate double w = runiformint(1, 3)
        local v v
        local wv w
        local wtypes none fw
    }
    foreach wk of local wtypes {
        local wexp = cond("`wk'" == "none", "", "[`wk'=`wv']")
        foreach ng in 2 4 5 10 17 {
            quietly sumdist `v' `wexp', ngps(`ng')
            forvalues j = 1/`ng' {
                foreach s in sh cush gl {
                    local ref_`s'`j' = r(`s'`j')
                }
                if `j' < `ng' {
                    local ref_q`j' = r(q`j')
                    local ref_qrel`j' = r(qrel`j')
                }
            }
            quietly cineq `v' `wexp', sumdist(`ng') stats(mean) noprint
            local bad 0
            local worst 0
            forvalues j = 1/`ng' {
                local names sh cush gl
                if `j' < `ng' local names `names' q qrel
                foreach s of local names {
                    local a = r(`s'`j')
                    local b = `ref_`s'`j''
                    if missing(`a') != missing(`b') local ++bad
                    else if !missing(`a') local worst = max(`worst', abs(`a' - `b') / max(abs(`b'), 1e-300))
                }
            }
            if `bad' == 0 & `worst' <= 1e-12 & r(ngps) == `ng' test_pass "sumdist `data' `wexp' ngps(`ng')"
            else test_fail "sumdist `data' `wexp' ngps(`ng')" "missing mismatches `bad', worst reldif `worst'"
        }
    }
}
* bootstrap and by() keep the groups
sysuse nlsw88, clear
cineq wage, sumdist(5) by(race) noprint
matrix R = r(stats)
local sl `r(statlist)'
quietly sumdist wage if race == 2, ngps(5)
local ref = r(sh3)
local c : list posof "sh3" in sl
_cx_near "sumdist by() group 2" `=R[2, `c']' `ref' 1e-12
cineq wage, sumdist(4) reps(30) seed(3) noprint
matrix SE = r(se)
local sl `r(statlist)'
local c : list posof "cush2" in sl
* against Stata's bootstrap of sumdist, 1,000 replicates each (sampling
* noise, 15% allowed as above)
quietly cineq wage, sumdist(4) reps(1000) seed(3) noprint
local se = r(se_cush2)
quietly bootstrap r(cush2), reps(1000) seed(13): sumdist wage, ngps(4)
local ref = _se[_bs_1]
_cx_near "bootstrap cush2" `se' `ref' 0.15
_cx_rc "sumdist() range" 198 cineq wage, sumdist(1)
_cx_rc "q(n/n) is not a cut point" 198 cineq wage, stats(q(5/5))

* ---------------------------------------------------------------------------
* Decomposition by source
* ---------------------------------------------------------------------------
clear
set seed 31415
set obs 2000
generate double a = exp(rnormal(2, .5))
generate double b = exp(rnormal(1, 1))
generate double c = rnormal(0, 1)
generate double y = a + b + c
drop if y <= 0
generate double w = runiformint(1, 5)
generate byte g = mod(_n, 3)
cineq y [aw=w], sources(a b c) sgini(3) stats(gini sgini3) noprint
matrix X = r(sources)
local G = r(gini)
local G3 = r(sgini3)
local cols : colnames X
local sc 0
local s3 0
local sr 0
local sh 0
local se 0
local ss 0
forvalues r = 1/3 {
    local sc = `sc' + X[`r', colnumb(X, "contrib")]
    local s3 = `s3' + X[`r', colnumb(X, "contrib_sgini3")]
    local sr = `sr' + X[`r', colnumb(X, "relcontrib")]
    local sh = `sh' + X[`r', colnumb(X, "share")]
    local se = `se' + X[`r', colnumb(X, "elasticity")]
    local ss = `ss' + X[`r', colnumb(X, "shorrocks")]
}
_cx_near "contributions add up to the Gini" `sc' `G' 1e-12
_cx_near "contributions add up to the S-Gini(3)" `s3' `G3' 1e-12
_cx_near "shares of the Gini add up to one" `sr' 1 1e-12
_cx_near "income shares add up to one" `sh' 1 1e-12
_cx_near "Shorrocks shares add up to one" `ss' 1 1e-12
if abs(`se') < 1e-12 test_pass "elasticities add up to zero"
else test_fail "elasticities add up to zero" "`se'"
_cx_near "total row is the Gini" `=X[4, colnumb(X, "gini")]' `G' 1e-12
* each term from its definition
quietly summarize y [aw=w]
local m = r(mean)
local vy = r(Var)
local r 0
foreach s in a b c {
    local ++r
    quietly summarize `s' [aw=w]
    local mk = r(mean)
    _cx_near "mean of `s'" `=X[`r', colnumb(X, "mean")]' `mk' 1e-12
    _cx_near "share of `s'" `=X[`r', colnumb(X, "share")]' `=`mk' / `m'' 1e-12
    quietly correlate `s' y [aw=w], covariance
    _cx_near "Shorrocks share of `s'" `=X[`r', colnumb(X, "shorrocks")]' `=r(cov_12) / `vy'' 1e-10
    * the concentration index: the S-Gini formula on the source, ranked by y
    foreach nu in 2 3 {
        preserve
        sort y, stable
        quietly generate double F = sum(w)
        quietly replace F = F / F[_N]
        quietly generate double d = (1 - cond(_n == 1, 0, F[_n-1]))^`nu' - max(1 - F, 0)^`nu'
        quietly generate double t = d * (`mk' - `s')
        quietly summarize t, meanonly
        local conc = r(sum) / `mk'
        restore
        local cn = cond(`nu' == 2, "conc", "conc_sgini3")
        _cx_near "concentration of `s', nu = `nu'" `=X[`r', colnumb(X, "`cn'")]' `conc' 1e-10
    }
    * its own Gini, as cineq computes it
    quietly cineq `s' [aw=w], stats(gini) nonpositive noprint
    if "`s'" != "c" _cx_near "Gini of `s'" `=X[`r', colnumb(X, "gini")]' `=r(gini)' 1e-12
}
* by(): each group's rows as the group on its own
cineq y [aw=w], by(g) sources(a b c) stats(gini) noprint
matrix XB = r(sources)
quietly cineq y [aw=w] if g == 1, sources(a b c) stats(gini) noprint
matrix X1 = r(sources)
local worst 0
forvalues r = 1/4 {
    forvalues k = 1/`=colsof(X1)' {
        local worst = max(`worst', abs(XB[4 + `r', `k'] - X1[`r', `k']) / max(abs(X1[`r', `k']), 1e-300))
    }
}
if `worst' <= 1e-12 test_pass "sources by() group 1"
else test_fail "sources by() group 1" "worst reldif `worst'"
local rn : rownames XB
if "`: word 5 of `rn''" == "a" test_pass "sources by() row names"
else test_fail "sources by() row names" "`rn'"
* ties in total income: the result does not depend on the row order
replace y = round(y)
replace c = y - a - b
quietly cineq y, sources(a b c) stats(gini) noprint
matrix T1 = r(sources)
gsort -a
quietly cineq y, sources(a b c) stats(gini) noprint
matrix T2 = r(sources)
if mreldif(T1, T2) <= 1e-12 test_pass "sources with ties do not depend on row order"
else test_fail "sources with ties do not depend on row order" "mreldif `=mreldif(T1, T2)'"
* errors
generate double bad = a + 1
_cx_rc "sources that do not add up" 459 cineq y, sources(a b bad)
_cx_rc "sources with reps()" 198 cineq y, sources(a b c) reps(10)
_cx_rc "sources with bygroup()" 198 cineq y, sources(a b c) bygroup(g)
_cx_rc "income among its sources" 198 cineq y, sources(y a)

* ---------------------------------------------------------------------------
* graph()
* ---------------------------------------------------------------------------
sysuse nlsw88, clear
* each curve drawn is the reference's: the graph's sersets hold its points
foreach t in lorenz glorenz pen {
    graph drop _all
    serset clear
    capture noisily cineq wage, graph(`t', name(cx_`t', replace) nodraw) stats(gini) noprint
    local rc = _rc
    _cx_reference `t' wage
    _cx_curve 0 _cxR
    if `rc' == 0 & r(N) == 101 & r(bad) == 0 test_pass "graph(`t')"
    else test_fail "graph(`t')" "rc `rc', `=r(N)' points, `=r(bad)' differ from the reference"
}
* by(race): one curve per race, in order (then the diagonal)
graph drop _all
serset clear
capture noisily cineq wage, by(race) graph(lorenz, nodraw) stats(gini) noprint
local rc = _rc
local bad 0
local k 0
quietly levelsof race, local(levels)
foreach g of local levels {
    _cx_reference lorenz wage if race == `g'
    _cx_curve `k' _cxR
    if r(N) != 101 | r(bad) != 0 local bad = `bad' + 1
    local ++k
}
if `rc' == 0 & `bad' == 0 test_pass "graph() with by()"
else test_fail "graph() with by()" "rc `rc', `bad' of `k' curves differ from lorenz"
* bygroup(union): one curve per union subgroup, in order
graph drop _all
serset clear
capture noisily cineq wage, bygroup(union) graph(pen, nodraw) stats(gini) noprint
local rc = _rc
local bad 0
local k 0
quietly levelsof union, local(levels)
foreach g of local levels {
    _cx_reference pen wage if union == `g'
    _cx_curve `k' _cxR
    if r(N) != 101 | r(bad) != 0 local bad = `bad' + 1
    local ++k
}
if `rc' == 0 & `bad' == 0 test_pass "graph() with bygroup()"
else test_fail "graph() with bygroup()" "rc `rc', `bad' of `k' curves differ from the percentiles"
graph drop _all
serset clear
_cx_rc "graph() type" 198 cineq wage, graph(pie)
_cx_rc "graph() of more than 20 groups" 198 cineq wage, by(industry occupation) graph(lorenz, nodraw)
* the graph changes nothing in memory
datasignature
local sig `r(datasignature)'
quietly cineq wage, graph(lorenz, nodraw) noprint
datasignature
if "`r(datasignature)'" == "`sig'" test_pass "graph() leaves the data alone"
else test_fail "graph() leaves the data alone" "signature changed"

* results datasets carry the new columns
sysuse nlsw88, clear
* the values are sumdist's and the S-Gini definition's, group by group
local bad 0
forvalues g = 1/3 {
    quietly sumdist wage if race == `g', ngps(3)
    foreach s in sh1 cush2 gl3 q1 qrel2 {
        local ref_`s'_`g' = r(`s')
    }
    preserve
    quietly keep if race == `g'
    quietly generate double __one = 1
    _cx_sgini wage __one 3
    local ref_sgini3_`g' = r(sgini)
    restore
}
quietly levelsof race, local(levels)
cineq wage, by(race) stats(gini sgini3) sumdist(3) clear
capture confirm variable sgini3 sh1 cush2 gl3 q1 qrel2
local rc = _rc
local worst 0
if !`rc' & _N == 3 {
    forvalues g = 1/3 {
        foreach s in sgini3 sh1 cush2 gl3 q1 qrel2 {
            local worst = max(`worst', reldif(`s'[`g'], `ref_`s'_`g''))
        }
    }
}
if `rc' == 0 & _N == 3 & `worst' <= 1e-11 test_pass "results dataset with S-Gini and quantile groups"
else test_fail "results dataset with S-Gini and quantile groups" "rc `rc' N `=_N' worst reldif `worst'"

* seed(): forms the ado accepts reach the plugin as digits
sysuse auto, clear
quietly cineq price, stats(gini) reps(20) seed(5) noprint
scalar __cx_se5 = r(se_gini)
capture noisily cineq price, stats(gini) reps(20) seed(+5) noprint
local rc1 = _rc
local ok = !`rc1' & r(se_gini) == scalar(__cx_se5) & "`r(seed)'" == "5"
scalar drop __cx_se5
capture noisily cineq price, stats(gini) reps(20) seed(18446744073709551615) noprint
if _rc local ok 0
capture cineq price, stats(gini) reps(20) seed(99999999999999999999) noprint
if _rc != 198 local ok 0
if `ok' test_pass "seed(+5) and seed(2^64-1) accepted, larger seeds refused"
else test_fail "seed(+5) and seed(2^64-1) accepted, larger seeds refused" "rc `rc1'"

* a result name too long for a variable is refused before the data in
* memory or an existing frame are replaced
sysuse auto, clear
capture cineq price, stats(p12.34567890123p87.65432109876) reps(5) seed(1) clear
local rc1 = _rc
local ok = `rc1' == 198 & _N == 74 & c(k) == 12
if c(stata_version) >= 16 {
    capture frame drop __cx_keep
    frame create __cx_keep
    frame __cx_keep: quietly set obs 3
    frame __cx_keep: quietly generate z = _n
    capture cineq price, stats(p12.34567890123p87.65432109876) reps(5) seed(1) frame(__cx_keep, replace)
    if _rc != 198 local ok 0
    frame __cx_keep: if _N != 3 | c(k) != 1 local ok 0
    capture frame drop __cx_keep
}
quietly cineq price, stats(gini) noprint
if r(gini) >= . local ok 0
if `ok' test_pass "long derived result names refused before data or frame change"
else test_fail "long derived result names refused before data or frame change" "rc `rc1' N `=_N'"

* a by()/bygroup() key stored as -0 is named and listed as 0
clear
set obs 100
set seed 1
generate double y = 1 + runiform()
generate double g = cond(_n <= 50, 0, 1)
mata: st_store(1, "g", -1e-300*1e-300)
capture noisily cineq y, bygroup(g) noprint
local rc1 = _rc
if !`rc1' & "`r(levels)'" == "0 1" & r(gini_0) < . test_pass "negative-zero bygroup key named 0"
else test_fail "negative-zero bygroup key named 0" "rc `rc1' levels `r(levels)'"

print_summary "cineq_extensions"
global CTOOLS_TEST_COMPLETE "checks"
