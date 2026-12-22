* cregress with several cluster variables against regress and, with
* absorb(), areg: every stored result, e(sample) and the clusters of each
* combination, across weights, constant forms, factor variables, nested,
* identical and constant cluster variables, cells of one and of many rows;
* the same bits at every thread count; postestimation and replay. (The
* printed output is compared in display.do, the refusals in errors.do.)
do tests/stata/lib/validate_setup.do
do tests/stata/lib/logged_output.do
set seed 20261222

* _cm_same "<regress|areg>" "<arguments>" ["not compared"]: the same results
* from both commands. The third argument names scalars left out.
capture program drop _cm_same
program define _cm_same
    args ref spec except
    local testname `"`ref' `spec'"'
    local whole N df_m df_r rank df_a k_absorb rc
    local hidden rmse_mb df_r_mb rank_mb r2_w mss_w tss_w
    global ASE_DIFFS
    tempvar s_ref s_cand
    capture quietly `ref' `spec'
    local rc = _rc
    if `rc' {
        test_fail `"`testname'"' "`ref' returned error `rc'"
        exit
    }
    local scalars : e(scalars)
    local macros : e(macros)
    local matrices : e(matrices)
    foreach s in `scalars' `hidden' {
        tempname r_`s'
        scalar `r_`s'' = e(`s')
    }
    foreach s of local macros {
        local m_`s' `"`e(`s')'"'
    }
    foreach s of local matrices {
        capture matrix drop ref_`s'
        matrix ref_`s' = e(`s')
    }
    quietly generate byte `s_ref' = e(sample)
    capture quietly cregress `spec'
    local rc = _rc
    if `rc' {
        test_fail `"`testname'"' "cregress returned error `rc'"
        exit
    }
    if "`e(cmd)'" != "cregress" | "`e(cregress_route)'" != "" {
        global ASE_DIFFS $ASE_DIFFS not_native(`e(cmd)')
    }
    * whatever the reference stores, cregress does
    local have : e(scalars)
    local lack : list scalars - have
    local have : e(macros)
    local lack2 : list macros - have
    local have : e(matrices)
    local lack3 : list matrices - have
    local lack `lack' `lack2' `lack3'
    local lack : list lack - except
    * areg's signature of the estimation sample (signestimationsample)
    local signature datasignature datasignaturevars
    local lack : list lack - signature
    if "`lack'" != "" global ASE_DIFFS $ASE_DIFFS not_stored(`lack')
    if "`e(kcluster)'" == "matrix" & "`e(N_clust)'" != "" global ASE_DIFFS $ASE_DIFFS e(N_clust):stored
    foreach s in `scalars' `hidden' {
        if `: list s in except' continue
        local a = `r_`s''
        local b = e(`s')
        if missing(`a') | missing(`b') {
            if missing(`a') != missing(`b') global ASE_DIFFS $ASE_DIFFS e(`s'):`a'|`b'
        }
        else if `: list s in whole' {
            if `a' != `b' global ASE_DIFFS $ASE_DIFFS e(`s'):`a'!=`b'
        }
        else {
            if inlist("`s'", "r2", "r2_a", "r2_w", "p", "ar2") sigfigs_cancellation `a' `b' 1
            else sigfigs `a' `b'
            if r(sigfigs) < $DEFAULT_SIGFIGS global ASE_DIFFS $ASE_DIFFS e(`s'):`a'|`b'
        }
    }
    foreach s of local macros {
        if inlist("`s'", "cmd", "cmdline", "predict", "estat_cmd", "datasignature", "datasignaturevars") continue
        if `"`m_`s''"' != `"`e(`s')'"' global ASE_DIFFS $ASE_DIFFS e(`s'):`m_`s''|`e(`s')'
    }
    foreach s of local matrices {
        capture matrix drop cand_`s'
        capture matrix cand_`s' = e(`s')
        if _rc continue
        _ase_names ref_`s' cand_`s' `s'
        if "`s'" == "kcluster" {
            if mreldif(ref_`s', cand_`s') != 0 global ASE_DIFFS $ASE_DIFFS e(kcluster)
        }
        else if "`s'" == "beta" {
            * missing for omitted terms in both
            mata: st_local("bad", strofreal(any((missing(st_matrix("ref_beta")) :!= missing(st_matrix("cand_beta"))) ///
                :| (abs(st_matrix("ref_beta") - st_matrix("cand_beta")) :> 1e-7 * (abs(st_matrix("ref_beta")) :+ 1e-300) ///
                :& (st_matrix("ref_beta") :< .)))))
            if `bad' global ASE_DIFFS $ASE_DIFFS e(beta)
        }
        else if inlist("`s'", "V", "V_modelbased") _ase_matrix ref_`s' cand_`s' $DEFAULT_SIGFIGS `s' cancel
        else _ase_matrix ref_`s' cand_`s' $DEFAULT_SIGFIGS `s'
    }
    quietly generate byte `s_cand' = e(sample)
    quietly count if `s_ref' != `s_cand'
    if r(N) global ASE_DIFFS $ASE_DIFFS e(sample):`r(N)'
    _ase_report `"`testname'"'
end

* -------------------------------------------------------------------------
* Weights, constant forms, terms and kinds of cluster variables (auto)
* -------------------------------------------------------------------------
sysuse auto, clear
generate str5 sturn = string(turn)
generate byte one = 1
generate byte dom = !foreign
generate trunk2 = 2 * trunk
generate double y0 = 3 + 2 * mpg
generate double rsq = headroom + 0.25
foreach w in "" "[aw=trunk]" "[pw=trunk]" "[fw=trunk]" "[pw=gear_ratio]" {
    _cm_same regress "price mpg weight foreign `w', vce(cluster rep78 turn)"
    _cm_same areg "price mpg weight foreign `w', absorb(rep78) vce(cluster turn headroom)"
    _cm_same areg "price mpg weight foreign `w', absorb(rep78) vce(cluster rep78 turn)"
    _cm_same areg "price mpg weight foreign `w', absorb(rep78) vce(cluster turn rep78)"
}
* iweights: regress scales them to sum to N and then truncates that sum, so
* rounding can cost its e(ll), e(ll_0) and e(r2_a) one observation (e(N) is
* put right afterwards)
_cm_same regress "price mpg weight foreign [iw=trunk], vce(cluster rep78 turn)" "ll ll_0 r2_a"
_cm_same regress "price mpg weight foreign [iw=gear_ratio], vce(cluster rep78 turn)" "ll ll_0 r2_a"
foreach o in "noconstant" "noconstant tsscons" "hascons" "mse1" {
    _cm_same regress "price mpg weight one, vce(cluster rep78 turn) `o'"
    _cm_same regress "price mpg weight, vce(cluster rep78 turn) `o'"
}
_cm_same regress "price mpg weight foreign dom, vce(cluster rep78 turn) hascons"
_cm_same regress "price, vce(cluster rep78 turn)"
_cm_same areg "price, absorb(rep78) vce(cluster foreign turn)"
_cm_same areg "price mpg weight, absorb(turn) vce(cluster rep78 foreign)"
_cm_same areg "price mpg weight [fw=foreign + 1], absorb(turn) vce(cluster rep78 foreign)"
_cm_same areg "price mpg weight [aw=trunk], absorb(turn) vce(cluster rep78 foreign)"
_cm_same areg "price mpg weight, absorb(rep78) vce(cluster turn one)"
* (one cluster variable on the same route of areg)
_cm_same areg "price, absorb(rep78) vce(cluster turn)"
_cm_same areg "price mpg weight, absorb(turn) vce(cluster rep78)"
* collinear terms, factor variables, interactions, time-series operators
_cm_same regress "price mpg trunk trunk2 weight, vce(cluster rep78 turn)"
_cm_same regress "price i.foreign##c.mpg weight, vce(cluster turn trunk)"
generate t = _n
tsset t
_cm_same regress "price L.mpg weight, vce(cluster rep78 turn)"
* string, noninteger, nested, identical and constant cluster variables, more
* of them, abbreviated names, and the outcome among them
_cm_same regress "price mpg weight, vce(cluster rep78 sturn)"
_cm_same regress "price mpg weight, vce(cluster sturn rsq)"
_cm_same areg "price mpg weight, absorb(sturn) vce(cluster sturn rep78)"
_cm_same regress "price mpg weight, vce(cluster turn make)"
_cm_same regress "price mpg weight, vce(cluster rep78 rep78)"
_cm_same regress "price mpg weight, vce(cluster rep78 one)"
_cm_same regress "price mpg weight, vce(cluster rep78 turn trunk)"
_cm_same regress "price mpg weight, vce(cluster rep78 turn trunk headroom)"
_cm_same areg "price mpg weight, absorb(foreign) vce(cluster rep78 turn trunk)"
_cm_same regress "price mpg weight, vce(cl rep7 tur)"
_cm_same regress "price mpg weight, vce(cluster mpg turn)"
* an outcome in units so large that every variance is below 1e-12, the
* bound of regress on the eigenvalues it counts: rank zero and no F
generate double ysmall = price * 1e-9
_cm_same regress "ysmall mpg weight, vce(cluster rep78 turn)"
_cm_same areg "ysmall mpg weight, absorb(rep78) vce(cluster foreign turn)"
generate double ytiny = price * 1e-12
_cm_same areg "ytiny mpg weight, absorb(foreign) vce(cluster rep78 turn)"
* A constant variable among three: the combinations cancel and leave the sum
* of all scores, zero but for rounding, which regress keeps
quietly regress price mpg weight, vce(cluster rep78 one turn)
matrix ref_k = e(kcluster)
matrix ref_V = e(V)
quietly cregress price mpg weight, vce(cluster rep78 one turn)
matrix zero = e(V)
matrix cand_k = e(kcluster)
if mreldif(ref_k, cand_k) == 0 & trace(zero) == 0 & ref_V[1, 1] < 1e-8 ///
    & e(rank) == 0 & e(df_r) == 0 & e(df_m) == 0 & missing(e(F)) test_pass "a constant variable among three"
else test_fail "a constant variable among three" "V, the counts or the test differ"
* A covariance that is not positive semidefinite, against the values in
* 60-digit arithmetic (negative eigenvalue -62.87 of largest 1.9e7 set to
* zero): regress has seven digits of F here
quietly cregress price mpg weight i.foreign, vce(cluster turn trunk)
matrix V = e(V)
if reldif(e(F), 418.831405798593158) < 1e-9 & reldif(V[2, 2], 0.638407954069787567) < 1e-11 ///
    & reldif(V[1, 2], 57.9394804555713867) < 1e-11 & e(rank) == 3 & e(df_m) == 3 test_pass "not positive semidefinite: exact values"
else test_fail "not positive semidefinite: exact values" "F `e(F)', V[2,2] `=V[2,2]', rank `e(rank)'"
quietly cregress price mpg weight, vce(cluster rep78 foreign)
matrix V2 = e(V)
if reldif(V2[2, 2], 2.48072204522898339) < 1e-11 & reldif(V2[1, 2], 201.371046317064028) < 1e-11 ///
    & e(rank) == 2 test_pass "not positive semidefinite, two and five clusters: exact values"
else test_fail "not positive semidefinite, two and five clusters: exact values" "V[2,2] `=V2[2,2]', rank `e(rank)'"
quietly regress price mpg weight i.foreign, vce(cluster turn trunk)
matrix ref_V = e(V)
if mreldif(V, ref_V) < 1e-7 & e(rank) == 3 & e(df_m) == 3 test_pass "not positive semidefinite: regress"
else test_fail "not positive semidefinite: regress" "mreldif `=mreldif(V, ref_V)'"
* a perfect fit, if, in and missing values in every role
_cm_same regress "y0 mpg, vce(cluster rep78 turn)"
_cm_same regress "price mpg weight if !foreign in 1/60, vce(cluster rep78 turn)"
replace mpg = . in 5
replace turn = . in 8
replace sturn = "" in 9
replace trunk = .a in 12
_cm_same regress "price mpg weight [aw=trunk], vce(cluster rep78 turn)"
_cm_same regress "price mpg weight, vce(cluster rep78 sturn)"
_cm_same regress "price mpg weight i.foreign, vce(cluster turn headroom)"

* more cluster variables than the plugin takes run regress
quietly cregress price mpg, vce(cluster rep78 turn trunk headroom foreign one dom length displacement)
if "`e(cmd)'" == "regress" test_pass "nine cluster variables run regress"
else test_fail "nine cluster variables run regress" "e(cmd) `e(cmd)'"

* -------------------------------------------------------------------------
* Every arrangement of the sums: few cells, a panel whose cells hold one row
* each, cells of a few rows, very many clusters, nested ones
* -------------------------------------------------------------------------
clear
set obs 24000
generate long firm = ceil(_n / 40)
generate long year = mod(_n - 1, 40) + 1
generate long state = mod(firm, 23) + 1
generate long worker = runiformint(1, 6000)
generate long shop = runiformint(1, 2500)
generate long pair = runiformint(1, 900)
generate byte half = ceil(year / 8)
generate byte grp = runiformint(1, 6)
generate byte cat = runiformint(0, 25)
generate double w = 0.5 + runiform()
generate double fe = rnormal()
bysort firm (year): replace fe = fe[1]
generate double ye = rnormal()
bysort year (firm): replace ye = ye[1]
forvalues j = 1/6 {
    generate double x`j' = rnormal() + 0.3 * fe - 0.2 * ye
}
generate double y = 1 + x1 - 0.5 * x2 + 0.1 * cat + fe + ye + rnormal()
sort firm year
foreach c in "firm year" "state half" "firm half" "worker firm" "worker shop" "pair year" ///
    "firm state" "worker firm year" "state half grp" "firm state year half" {
    _cm_same regress "y x1-x6, vce(cluster `c')"
    _cm_same regress "y x1 x2 i.grp i.cat [pw=w], vce(cluster `c')"
}
_cm_same areg "y x1-x3, absorb(firm) vce(cluster firm year)"
_cm_same areg "y x1-x3 [aw=w], absorb(firm) vce(cluster worker year)"
_cm_same areg "y x1-x3 i.grp, absorb(year) vce(cluster firm year)"
* rows in another order: the same results
generate double u = runiform()
sort u
_cm_same regress "y x1-x6, vce(cluster firm year)"
_cm_same areg "y x1-x3, absorb(firm) vce(cluster firm year)"

* -------------------------------------------------------------------------
* The same bits at every thread count, also where the sums run in parallel
* and the fit overlaps e(sample)
* -------------------------------------------------------------------------
clear
set obs 260000
generate long firm = runiformint(1, 1300)
generate long year = runiformint(1, 200)
generate long worker = runiformint(1, 90000)
generate byte grp = runiformint(1, 8)
forvalues j = 1/5 {
    generate double x`j' = rnormal() + firm / 1300
}
generate double y = 1 + x1 + firm / 500 + year / 100 + rnormal()
foreach spec in "y x1-x5, vce(cluster firm year)" "y x1-x5, vce(cluster worker firm)" ///
    "y x1-x5, vce(cluster firm grp)" "y x1-x3 i.grp, vce(cluster worker year)" ///
    "y x1-x5, absorb(firm) vce(cluster firm year)" "y x1-x5, vce(cluster worker firm year)" {
    quietly cregress `spec' threads(1)
    matrix ref_V = e(V)
    matrix ref_b = e(b)
    matrix ref_k = e(kcluster)
    local ref_F = strofreal(e(F), "%21x")
    local ok 1
    foreach n in 3 8 {
        quietly cregress `spec' threads(`n')
        if mreldif(e(V), ref_V) | mreldif(e(b), ref_b) | mreldif(e(kcluster), ref_k) ///
            | strofreal(e(F), "%21x") != "`ref_F'" local ok 0
    }
    if `ok' test_pass "threads(1), threads(3) and threads(8): `spec'"
    else test_fail "threads(1), threads(3) and threads(8): `spec'" "results differ"
}

* -------------------------------------------------------------------------
* After the fit
* -------------------------------------------------------------------------
clear
set obs 3000
generate long a = runiformint(1, 60)
generate long b = runiformint(1, 50)
generate byte g = runiformint(1, 3)
generate double x = rnormal() + a / 60
generate double z = rnormal() + b / 50
generate double y = 1 + x - z / 2 + g + a / 30 + b / 25 + rnormal()
* _cm_after "<command>" "<returned scalars>": the same after both fits
capture program drop _cm_after
program define _cm_after
    args command returned model
    quietly regress `model'
    quietly `command'
    foreach s of local returned {
        tempname r_`s'
        scalar `r_`s'' = r(`s')
    }
    quietly cregress `model'
    capture quietly `command'
    local rc = _rc
    local bad
    foreach s of local returned {
        if reldif(`r_`s'', r(`s')) > 1e-7 | missing(r(`s')) local bad `bad' r(`s')
    }
    if !`rc' & "`bad'" == "" test_pass "after cregress: `command'"
    else test_fail "after cregress: `command'" "rc `rc', `bad' differ"
end
local model y x z i.g, vce(cluster a b)
_cm_after "test x z" "F p df df_r" "`model'"
_cm_after "testparm i.g" "F p df df_r" "`model'"
* (after regress with several cluster variables lincom takes N - k degrees
* of freedom; here e(df_r))
_cm_after "lincom x + 2 * z" "estimate se t" "`model'"
quietly cregress `model'
quietly lincom x + 2 * z
if r(df) == e(df_r) & e(df_r) == 49 test_pass "after cregress: lincom's degrees of freedom"
else test_fail "after cregress: lincom's degrees of freedom" "`r(df)'"
_cm_after "estat ovtest" "F p df df_r" "`model'"
quietly regress `model'
quietly predict double xb1
quietly predict double se1, stdp
quietly predict double e1, residuals
quietly margins, dydx(x) at(z = 1) post
matrix ref_b = e(b)
matrix ref_V = e(V)
quietly cregress `model'
quietly predict double xb2
quietly predict double se2, stdp
quietly predict double e2, residuals
quietly margins, dydx(x) at(z = 1) post
if mreldif(ref_b, e(b)) < 1e-9 & mreldif(ref_V, e(V)) < 1e-9 test_pass "after cregress: margins"
else test_fail "after cregress: margins" "results differ"
quietly count if reldif(xb1, xb2) > 1e-9 | reldif(se1, se2) > 1e-8 | reldif(e1, e2) > 1e-7
if r(N) == 0 test_pass "after cregress: predict"
else test_fail "after cregress: predict" "`r(N)' predictions differ"
* replay, with the table of combinations
quietly cregress `model'
noisily _ct_output cregress, clustertable level(90)
local got `"`r(text)'"'
quietly regress `model'
noisily _ct_output regress, clustertable level(90)
if `"`macval(got)'"' == `"`r(text)'"' test_pass "replay with clustertable and level()"
else test_fail "replay with clustertable and level()" "the printed results differ"

print_summary "cregress multiway"
global CTOOLS_TEST_COMPLETE "checks"
