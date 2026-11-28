* cineq (inequality and distributional statistics): named cases share this file, each do-call has its own local scope.
gettoken __case 0 : 0
macro shift
if "`__case'" == "" local __case "cineq"

if "`__case'" == "cineq" {
* Reference tests require SSC ineqdeco and ineqdec0 2.2.0, pshare 1.2.8 and
* lorenz 1.0.3 (with moremata).
do "validation/support/validate_setup.do"
which ineqdeco
which ineqdec0
which pshare
which lorenz
which cineq

* ---------------------------------------------------------------------------
* Helpers
* ---------------------------------------------------------------------------
* relative difference of a (cineq) from b (reference) within tol
capture program drop _ci_near
program define _ci_near
    args name a b tol
    if "`tol'" == "" local tol 1e-10
    local d = abs(`a' - `b') / max(abs(`b'), 1e-300)
    if missing(`a') & missing(`b') local d 0
    else if missing(`a') | missing(`b') local d .
    if `d' <= `tol' test_pass "`name'"
    else {
        local sa = string(`a', "%21.15g")
        local sb = string(`b', "%21.15g")
        test_fail "`name'" "cineq `sa' reference `sb' reldiff `d'"
    }
end
* every scalar of the reference's r() (kept as scalars _ci_r_*) against r()
capture program drop _ci_keep
program define _ci_keep
    capture scalar drop _all
    local names : r(scalars)
    global CINEQ_REFNAMES `names'
    foreach s of local names {
        scalar _ci_r_`s' = r(`s')
    }
end
capture program drop _ci_compare
program define _ci_compare
    args label tol
    foreach s of global CINEQ_REFNAMES {
        local t `tol'
        * ineqdeco makes A_k(1) with generate (a float): its last digits
        if regexm("`s'", "^a1_[0-9]+$") | "`s'" == "within_a1" local t 1e-6
        _ci_near "`label' r(`s')" r(`s') scalar(_ci_r_`s') `t'
    }
    foreach s in gem1 ge0 ge1 ge2 {
        capture confirm scalar _ci_r_within_`s'
        if !_rc _ci_near "`label' within + between = total, `s'" (r(within_`s')+r(between_`s')) r(`s') 1e-12
    }
end

* ---------------------------------------------------------------------------
* ineqdeco and ineqdec0: every stored result
* ---------------------------------------------------------------------------
* ineqdeco copies the weight with generate (a float): float weights make
* its results comparable to the last digits
clear
set seed 20261127
set obs 5000
gen double x = exp(rnormal(10, 0.9))
replace x = round(x, 100) in 1/2000
gen float w = 0.2 + 3*runiform()
gen int fw = 1 + floor(4*runiform())
gen byte g = mod(_n, 5)
gen str8 region = cond(mod(_n, 3) == 0, "north", cond(mod(_n, 3) == 1, "south", "west"))
gen double xz = x
replace xz = 0 in 1/150
replace xz = -500 * runiform() in 151/200
foreach wt in "" "[aw=w]" "[pw=w]" "[iw=w]" "[fw=fw]" {
    quietly ineqdeco x `wt'
    _ci_keep
    quietly cineq x `wt'
    _ci_compare "ineqdeco `wt'" 1e-10
}
foreach wt in "" "[aw=w]" "[fw=fw]" {
    quietly ineqdeco x `wt', bygroup(g) welfare
    _ci_keep
    local levels = r(levels)
    quietly cineq x `wt', bygroup(g) welfare
    _ci_compare "ineqdeco bygroup welfare `wt'" 1e-9
    if "`r(levels)'" == "`levels'" test_pass "ineqdeco bygroup levels `wt'"
    else test_fail "ineqdeco bygroup levels `wt'" "`r(levels)' vs `levels'"
}
quietly ineqdeco x [aw=w] if g < 3 in 100/4000
_ci_keep
quietly cineq x [aw=w] if g < 3 in 100/4000
_ci_compare "ineqdeco if in" 1e-10
quietly ineqdeco xz [aw=w]
_ci_keep
quietly cineq xz [aw=w]
_ci_compare "ineqdeco incomes <= 0 left out" 1e-10
* ineqdec0: zero and negative incomes kept. It sums the subgroups' weights
* into a float (egen nk = sum(wi)): its subgroup results to 1e-6, and the
* same subgroups exactly from cineq on each subgroup alone
quietly ineqdec0 xz [aw=w], bygroup(g)
_ci_keep
quietly cineq xz [aw=w], bygroup(g) nonpositive stats(gini ge2 p90p10 p90p50 p10p50 p75p25)
foreach s in mean Var sd sumw N min max p5 p10 p25 p50 p75 p90 p95 p90p10 p75p25 p90p50 p10p50 p25p50 p75p50 gini ge2 {
    _ci_near "ineqdec0 r(`s')" r(`s') scalar(_ci_r_`s') 1e-9
}
_ci_near "ineqdec0 r(within_ge2)" r(within_ge2) scalar(_ci_r_within_ge2) 1e-6
_ci_near "ineqdec0 r(between_ge2)" r(between_ge2) scalar(_ci_r_between_ge2) 1e-4
_ci_near "nonpositive within + between = total" (r(within_ge2)+r(between_ge2)) r(ge2) 1e-12
forvalues k = 0/4 {
    foreach s in ge2 gini mean theta lambda v sumw {
        _ci_near "ineqdec0 r(`s'_`k')" r(`s'_`k') scalar(_ci_r_`s'_`k') 1e-6
    }
}
forvalues k = 0/4 {
    quietly cineq xz [aw=w], bygroup(g) nonpositive stats(gini ge2 mean)
    local gk = r(gini_`k')
    local ek = r(ge2_`k')
    quietly cineq xz [aw=w] if g == `k', nonpositive stats(gini ge2 mean)
    _ci_near "subgroup `k' Gini = Gini of the subgroup" `gk' r(gini) 1e-13
    _ci_near "subgroup `k' GE(2) = GE(2) of the subgroup" `ek' r(ge2) 1e-13
}
* by(): each group's row against ineqdeco on the group
quietly cineq x [aw=w], by(region g) stats(gini ge0 ge1 ge2 gem1 ahalf a1 a2 p90p10 p75p25)
matrix _ciS = r(stats)
matrix _ciG = r(groups)
local row 0
foreach r in north south west {
    forvalues k = 0/4 {
        local ++row
        quietly ineqdeco x [aw=w] if region == "`r'" & g == `k'
        local j 0
        foreach s in gini ge0 ge1 ge2 gem1 ahalf a1 a2 p90p10 p75p25 {
            local ++j
            _ci_near "by() `r' `k' `s'" _ciS[`row',`j'] r(`s') 1e-10
        }
        _ci_near "by() `r' `k' N" _ciG[`row',1] r(N) 0
    }
}

* ---------------------------------------------------------------------------
* summarize's weighted percentiles: its tolerance of 1e-7 of the total weight,
* which applies only when one cumulative weight lies that close to the target
* ---------------------------------------------------------------------------
foreach n in 2 10 1000 {
    foreach m in 50 95 105 150 {
        foreach sgn in 1 -1 {
            clear
            quietly set obs `n'
            quietly gen long x = _n
            quietly gen double w = 1
            local d = 2*`m'*1e-9*`n'/(1 - `sgn'*2*`m'*1e-9)
            quietly replace w = 1 + `sgn'*`d' in `n'
            quietly summarize x [aw=w], detail
            local ref = r(p50)
            quietly cineq x [aw=w], stats(p50)
            _ci_near "summarize p50 n=`n' gap `m'e-9 side `sgn'" r(p50) `ref' 0
        }
    }
}
set seed 12345
forvalues rep = 1/200 {
    clear
    local n = 1 + floor(runiform()*40)
    quietly set obs `n'
    quietly gen double x = 1 + floor(runiform()*8)
    quietly gen double w = 0.1*(1 + floor(runiform()*5))
    quietly summarize x [aw=w], detail
    local same 1
    foreach p in 1 5 10 25 50 75 90 95 99 {
        local r`p' = r(p`p')
    }
    quietly cineq x [aw=w], stats(p1 p5 p10 p25 p50 p75 p90 p95 p99)
    foreach p in 1 5 10 25 50 75 90 95 99 {
        if r(p`p') != `r`p'' local same 0
    }
    if `same' test_pass "summarize percentiles, weights of tenths, case `rep'"
    else test_fail "summarize percentiles, weights of tenths, case `rep'" "differ"
}
* ineqdeco passes weights of one even without weights; with 6,999,999 of
* them summarize's tolerance spans 0.3 observations
clear
quietly set obs 6999999
quietly gen long x = _n
gen byte one = 1
quietly summarize x [aw=one], detail
foreach p in 1 25 50 75 99 {
    local s`p' = r(p`p')
}
quietly cineq x, stats(p1 p25 p50 p75 p99)
foreach p in 1 25 50 75 99 {
    _ci_near "summarize p`p', 6,999,999 unit weights" r(p`p') `s`p'' 0
}

* ---------------------------------------------------------------------------
* Statistics beyond ineqdeco: pshare, lorenz, and their definitions
* ---------------------------------------------------------------------------
clear
set seed 99
set obs 3001
gen double x = exp(rnormal(10, 1))
replace x = round(x, 1000) in 1/1000
gen float w = 0.5 + runiform()
foreach wt in "" "[pw=w]" {
    local we = cond("`wt'" == "", "", "[aw=w]")
    quietly pshare estimate x `wt', percentiles(10 50 90 99) proportion
    matrix _ciP = e(b)
    quietly cineq x `wt', stats(bottom10 share(10-50) share(50-90) share(90-99) top1 top10 bottom40 palma)
    _ci_near "pshare bottom10 `wt'" r(bottom10) _ciP[1,1]
    _ci_near "pshare share10_50 `wt'" r(share10_50) _ciP[1,2]
    _ci_near "pshare share50_90 `wt'" r(share50_90) _ciP[1,3]
    _ci_near "pshare share90_99 `wt'" r(share90_99) _ciP[1,4]
    _ci_near "pshare top1 `wt'" r(top1) _ciP[1,5]
    _ci_near "pshare top10 `wt'" r(top10) (_ciP[1,4]+_ciP[1,5])
    _ci_near "palma `wt'" r(palma) (r(top10)/r(bottom40))
    quietly lorenz estimate x `wt', nquantiles(10)
    matrix _ciL = e(b)
    quietly cineq x `wt', stats(mean) lorenz(10) glorenz(10)
    forvalues k = 1/9 {
        _ci_near "lorenz L(`k'0) `wt'" r(lorenz`k'0) _ciL[1,`k'+1]
        _ci_near "glorenz GL(`k'0) `wt'" r(glorenz`k'0) (r(lorenz`k'0)*r(mean)) 1e-13
    }
    * shares(4): the quarters' shares, from pshare's quartile shares
    quietly pshare estimate x `wt', nquantiles(4) proportion
    matrix _ciP = e(b)
    quietly cineq x `wt', stats(gini) shares(4)
    local k 0
    foreach s in share0_25 share25_50 share50_75 share75_100 {
        local ++k
        _ci_near "shares(4) `s' equals pshare's quartile share `wt'" r(`s') _ciP[1,`k']
    }
    quietly cineq x `wt', stats(ge3 ge(0.5) gem2 a1.5 ede1.5 w1.5 cv vlog hoover rmd mean)
    _ci_keep
    local m = scalar(_ci_r_mean)
    foreach a in 3 0.5 -2 {
        tempvar t
        quietly gen double `t' = ((x/`m')^`a' - 1)/(`a'*(`a'-1))
        quietly summarize `t' `we', meanonly
        local nm = cond(`a' < 0, "gem" + string(-`a'), "ge" + subinstr(string(`a', "%9.0g"), ".", "_", .))
        local nm = subinstr("`nm'", "ge_", "ge0_", .)
        _ci_near "GE(`a') `wt'" scalar(_ci_r_`nm') r(mean) 1e-9
    }
    tempvar t
    quietly gen double `t' = x^(-0.5)
    quietly summarize `t' `we', meanonly
    local ede = r(mean)^(-2)
    _ci_near "A(1.5) `wt'" scalar(_ci_r_a1_5) (1-`ede'/`m') 1e-9
    _ci_near "Yede(1.5) `wt'" scalar(_ci_r_ede1_5) `ede' 1e-9
    _ci_near "W(1.5) `wt'" scalar(_ci_r_w1_5) (r(mean)/(-0.5)) 1e-9
    tempvar d a l
    quietly gen double `d' = (x - `m')^2
    quietly summarize `d' `we', meanonly
    _ci_near "cv `wt'" scalar(_ci_r_cv) (sqrt(r(mean))/`m')
    quietly gen double `a' = abs(x - `m')
    quietly summarize `a' `we', meanonly
    _ci_near "hoover `wt'" scalar(_ci_r_hoover) (r(mean)/(2*`m'))
    _ci_near "rmd `wt'" scalar(_ci_r_rmd) (r(mean)/`m')
    quietly gen double `l' = log(x)
    quietly summarize `l' `we'
    _ci_near "vlog `wt'" scalar(_ci_r_vlog) (r(Var)*(r(N)-1)/r(N)) 1e-9
}

* ---------------------------------------------------------------------------
* The same results whatever the order of the observations and the team
* ---------------------------------------------------------------------------
clear
set seed 7
set obs 400000
gen double x = exp(rnormal(10, 0.9))
gen float w = 0.5 + runiform()
gen int s = 1 + floor(20*runiform())
gen byte b = mod(_n, 3)
quietly cineq x [aw=w], by(s) stats(gini ge0 ge1 ge2 a1 p90p10 top1 bottom50) bygroup(b) threads(1)
matrix _ciA = r(stats)
quietly cineq x [aw=w], by(s) stats(gini ge0 ge1 ge2 a1 p90p10 top1 bottom50) bygroup(b)
matrix _ciB = r(stats)
if mreldif(_ciA, _ciB) == 0 test_pass "threads(1) and the full team agree exactly"
else test_fail "threads(1) and the full team agree exactly" "mreldif `=mreldif(_ciA, _ciB)'"
quietly cineq x [aw=w], stats(gini ge0 ge1 ge2 a1 p90p10 top1) threads(1)
matrix _ciA = r(stats)
quietly cineq x [aw=w], stats(gini ge0 ge1 ge2 a1 p90p10 top1)
matrix _ciB = r(stats)
if mreldif(_ciA, _ciB) == 0 test_pass "one large group, threads(1) and the full team agree exactly"
else test_fail "one large group, threads(1) and the full team agree exactly" "mreldif `=mreldif(_ciA, _ciB)'"
gen double u = runiform()
sort u
quietly cineq x [aw=w], stats(gini ge0 ge1 ge2 a1 p90p10 top1)
matrix _ciC = r(stats)
if mreldif(_ciB, _ciC) < 1e-13 test_pass "order of the observations"
else test_fail "order of the observations" "mreldif `=mreldif(_ciB, _ciC)'"
quietly cineq x if s <= 3, stats(gini) by(s)
matrix _ciA = r(stats)
forvalues k = 1/3 {
    quietly cineq x if s == `k', stats(gini)
    _ci_near "by() row `k' = the group alone" _ciA[`k',1] r(gini) 0
}

* ---------------------------------------------------------------------------
* Bootstrap: reproducible on any team; fweights resampled as expanded data
* ---------------------------------------------------------------------------
clear
set seed 5
set obs 4000
gen double x = exp(rnormal(10, 0.8))
gen float w = 0.5 + runiform()
gen int fw = 1 + floor(3*runiform())
gen int cl = ceil(_n/20)
gen byte g = mod(_n, 4)
gen byte st = mod(cl, 3)
foreach opt in "" "cluster(cl)" "strata(st)" "cluster(cl) strata(st)" "percentile" {
    quietly cineq x [pw=w], stats(gini ge0 p90p10 top10 a1) bygroup(g) reps(30) seed(77) threads(1) `opt'
    matrix _ciA = r(se)
    matrix _ciL = r(lb)
    quietly cineq x [pw=w], stats(gini ge0 p90p10 top10 a1) bygroup(g) reps(30) seed(77) `opt'
    if mreldif(_ciA, r(se)) == 0 & mreldif(_ciL, r(lb)) == 0 test_pass "bootstrap on any team `opt'"
    else test_fail "bootstrap on any team `opt'" "differ"
}
set seed 1
quietly cineq x, stats(gini) reps(30)
scalar _cia = r(se_gini)
set seed 1
quietly cineq x, stats(gini) reps(30)
_ci_near "set seed governs the bootstrap" r(se_gini) scalar(_cia) 0
quietly cineq x [fw=fw], stats(gini ge2) reps(2000) seed(3)
matrix _ciA = r(se)
preserve
quietly expand fw
quietly cineq x, stats(gini ge2) reps(2000) seed(4)
matrix _ciB = r(se)
restore
_ci_near "fweight bootstrap = expanded data (sampling noise)" _ciA[1,1] _ciB[1,1] 0.08
_ci_near "fweight bootstrap = expanded data, GE(2)" _ciA[1,2] _ciB[1,2] 0.08
quietly cineq x, stats(gini) reps(400) seed(8) level(90)
matrix _ciA = r(lb)
_ci_near "level(90) sets the normal interval" _ciA[1,1] (r(gini)-invnormal(0.95)*r(se_gini)) 1e-12
local z = invnormal(0.975)
quietly cineq x, stats(gini) reps(400) seed(8)
matrix _ciA = r(lb)
_ci_near "normal lower bound in r(lb)" _ciA[1,1] (r(gini)-`z'*r(se_gini)) 1e-12

* ---------------------------------------------------------------------------
* The dataset of results
* ---------------------------------------------------------------------------
sysuse nlsw88, clear
quietly cineq wage [aw=hours], by(occupation married) stats(gini top10 p90p10)
matrix _ciA = r(stats)
matrix _ciG = r(groups)
local G = rowsof(_ciA)
tempfile res
quietly cineq wage [aw=hours], by(occupation married) stats(gini top10 p90p10) saving(`res') noprint
if c(stata_version) >= 16 {
    capture frame drop _cires
    quietly cineq wage [aw=hours], by(occupation married) stats(gini top10 p90p10) frame(_cires) noprint
    frame _cires {
        local ok = _N == `G'
        forvalues g = 1/`G' {
            if gini[`g'] != _ciA[`g',1] | top10[`g'] != _ciA[`g',2] | N[`g'] != _ciG[`g',1] local ok 0
        }
        if "`: value label occupation'" != "occlbl" local ok 0
        if "`: variable label gini'" != "Gini" local ok 0
    }
    frame drop _cires
    if `ok' test_pass "frame() holds r(stats), labels and formats"
    else test_fail "frame() holds r(stats), labels and formats" "differs"
}
quietly cineq wage [aw=hours], by(occupation married) stats(gini top10 p90p10) clear
local ok = _N == `G'
forvalues g = 1/`G' {
    if gini[`g'] != _ciA[`g',1] | p90p10[`g'] != _ciA[`g',3] | sumw[`g'] != _ciG[`g',2] local ok 0
}
if "`: value label married'" != "marlbl" | "`: variable label occupation'" != "Occupation" local ok 0
if `ok' test_pass "clear holds r(stats) and the by() metadata"
else test_fail "clear holds r(stats) and the by() metadata" "differs"
tempfile kept
quietly save `kept'
use `res', clear
capture cf _all using `kept'
if !_rc test_pass "saving() = clear"
else test_fail "saving() = clear" "files differ"
sysuse nlsw88, clear
quietly cineq wage, by(race) stats(gini) reps(20) seed(1) clear
capture confirm variable gini_se gini_lb gini_ub
if !_rc & _N == 3 test_pass "clear with the bootstrap"
else test_fail "clear with the bootstrap" "variables missing"

* ---------------------------------------------------------------------------
* Edge cases and errors
* ---------------------------------------------------------------------------
clear
set obs 10
gen double x = 5
gen str3 s = cond(_n <= 4, "a", "b")
gen double m = cond(_n <= 3, ., 1)
quietly cineq x, stats(gini ge0 ge2 a2 p90p10 top10 cv hoover)
local ok = r(gini) == 0 & r(ge0) == 0 & r(ge2) == 0 & r(a2) == 0 & r(p90p10) == 1 & abs(r(top10) - .1) < 1e-15 & r(cv) == 0
if `ok' test_pass "equal incomes"
else test_fail "equal incomes" "not zero"
quietly cineq x in 1, stats(gini var sd mean)
if r(gini) == 0 & missing(r(var)) & r(mean) == 5 test_pass "one observation"
else test_fail "one observation" "unexpected"
quietly cineq x, by(s) stats(N)
matrix _ciA = r(stats)
if _ciA[1,1] == 4 & _ciA[2,1] == 6 test_pass "string by()"
else test_fail "string by()" "counts"
quietly cineq x, by(m) stats(N)
matrix _ciA = r(stats)
if rowsof(_ciA) == 2 & _ciA[2,1] == 3 test_pass "missing by() values form a group"
else test_fail "missing by() values form a group" "counts"
quietly cineq x, bygroup(m) stats(gini)
if r(N) == 7 test_pass "missing bygroup() values are left out"
else test_fail "missing bygroup() values are left out" "N `r(N)'"
sysuse nlsw88, clear
gen double w = 1
foreach t in "stats(gini foo)/198" "stats(p100)/198" "stats(a0)/198" "seed(1)/198" "cluster(race)/198" ///
    "lorenz(1)/198" "by(race) bygroup(race)/198" {
    gettoken opt rc : t, parse("/")
    local rc = substr("`rc'", 2, .)
    capture cineq wage, `opt'
    if _rc == `rc' test_pass "error `opt'"
    else test_fail "error `opt'" "rc `=_rc', expected `rc'"
}
capture cineq wage if wage > 1000
if _rc == 2000 test_pass "error no observations"
else test_fail "error no observations" "rc `=_rc'"
replace w = -1 in 1
capture cineq wage [iw=w]
if _rc == 402 test_pass "error negative weight"
else test_fail "error negative weight" "rc `=_rc'"
replace w = 1.5 in 1
capture cineq wage [fw=w]
if _rc == 401 test_pass "error noninteger fweight"
else test_fail "error noninteger fweight" "rc `=_rc'"
gen strL big = "x"
capture cineq wage, by(big)
if _rc == 109 test_pass "error strL by()"
else test_fail "error strL by()" "rc `=_rc'"
gen gini = 1
capture cineq wage, by(gini) stats(gini) clear
if _rc == 110 & _N == 2246 test_pass "error result named as a by() variable, data unchanged"
else test_fail "error result named as a by() variable, data unchanged" "rc `=_rc'"
quietly cineq wage, stats(gini) reps(10) verbose
test_pass "verbose"

* Result names: Stata holds 32 characters. A subgroup value that would make
* <stat>_<value> longer numbers the subgroups instead; a statistic whose own
* name would be longer is refused before anything changes; parameters too
* small for plain notation still give valid names.
preserve
clear
set obs 100
set seed 2
gen double x = exp(rnormal())
gen double big = cond(_n <= 50, 123456789012345, 2)
capture noisily cineq x, bygroup(big) stats(gini) shares(3) noprint
local rc = _rc
local ok = `rc' == 0
if `ok' {
    capture confirm scalar r(gini_1)
    local ok = !_rc
    capture confirm scalar r(gini_2)
    local ok = `ok' & !_rc
    local ok = `ok' & `"`r(levels)'"' != ""
}
if `ok' test_pass "long subgroup values number the subgroup results"
else test_fail "long subgroup values number the subgroup results" "rc=`rc'"
gen keep = 1
capture cineq x, stats(share(33.33333333333-66.66666666666)) clear
if _rc == 198 & _N == 100 test_pass "statistic with a name over 32 characters refused, data unchanged"
else test_fail "statistic with a name over 32 characters refused, data unchanged" "rc=`=_rc' N=`=_N'"
capture noisily cineq x, stats(ge(0.00001)) noprint
local rc = _rc
local nm "`r(statlist)'"
capture confirm name `nm'
if !`rc' & !_rc test_pass "small parameter gives a valid result name (`nm')"
else test_fail "small parameter gives a valid result name" "rc=`rc' name=`nm'"
* Bootstrap of a group whose mean is not positive (nonpositive): the
* statistics that need logs come out missing, the others are estimated
clear
set obs 60
set seed 1
gen byte g = mod(_n, 2)
gen double x = cond(g == 0, rnormal() - 5, exp(rnormal()))
local ok 1
foreach s in ge0 ge1 a1 vlog sdlog {
    capture noisily cineq x, nonpositive by(g) stats(`s' gini) reps(5) seed(1) noprint
    if _rc local ok 0
    else {
        matrix S = r(se)
        if !(missing(S[1,1]) & !missing(S[2,1]) & !missing(S[2,2])) local ok 0
    }
}
capture noisily cineq x if g == 0, nonpositive stats(mean) reps(5) seed(1) noprint
if _rc local ok 0
else {
    matrix S = r(se)
    if missing(S[1,1]) local ok 0
}
if `ok' test_pass "bootstrap with a nonpositive group mean: log statistics missing, no crash"
else test_fail "bootstrap with a nonpositive group mean: log statistics missing, no crash" "rc or SE pattern"
clear
set obs 100
set seed 2
gen double x = exp(rnormal())
* by(): the by() values are r(byvalues); the names r(statlist)
gen byte g = mod(_n, 3)
cineq x, by(g) stats(gini mean) noprint
capture confirm matrix r(byvalues)
local ok = !_rc & "`r(statlist)'" == "gini mean" & "`r(by)'" == "g"
if `ok' test_pass "by() values in r(byvalues), names in r(statlist)"
else test_fail "by() values in r(byvalues), names in r(statlist)" "statlist=`r(statlist)' by=`r(by)'"
restore

print_summary "cineq"
global CTOOLS_COMPONENT_COMPLETE "cineq"
    global CTOOLS_CASE_COMPLETE "cineq"
    exit
}

if "`__case'" == "cineq_extensions" {
* S-Gini, sumdist's quantile groups, the decomposition by income source and
* graph(). Reference: SSC sumdist 2.1.0; the S-Gini and the source terms
* against their definitions computed here with Stata commands.
do "validation/support/validate_setup.do"
which sumdist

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
if SE[1, 3] > 0 & SE[1, 3] < . test_pass "bootstrap S-Gini(3)"
else test_fail "bootstrap S-Gini(3)" "se `=SE[1, 3]'"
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
if SE[1, `c'] > 0 & SE[1, `c'] < . test_pass "bootstrap cush2"
else test_fail "bootstrap cush2" "se `=SE[1, `c']'"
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
foreach t in lorenz glorenz pen {
    capture noisily cineq wage, graph(`t', name(cx_`t', replace) nodraw) stats(gini) noprint
    if _rc == 0 test_pass "graph(`t')"
    else test_fail "graph(`t')" "rc `=_rc'"
}
capture noisily cineq wage, by(race) graph(lorenz, nodraw) stats(gini) noprint
if _rc == 0 test_pass "graph() with by()"
else test_fail "graph() with by()" "rc `=_rc'"
capture noisily cineq wage, bygroup(union) graph(pen, nodraw) stats(gini) noprint
if _rc == 0 test_pass "graph() with bygroup()"
else test_fail "graph() with bygroup()" "rc `=_rc'"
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
cineq wage, by(race) stats(gini sgini3) sumdist(3) clear
capture confirm variable sgini3 sh1 cush2 gl3 q1 qrel2
if _rc == 0 & _N == 3 test_pass "results dataset with S-Gini and quantile groups"
else test_fail "results dataset with S-Gini and quantile groups" "rc `=_rc' N `=_N'"

print_summary "cineq_extensions"
global CTOOLS_COMPONENT_COMPLETE "cineq_extensions"
    global CTOOLS_CASE_COMPLETE "cineq_extensions"
    exit
}

di as error "Unknown cineq case: `__case'"
exit 198
