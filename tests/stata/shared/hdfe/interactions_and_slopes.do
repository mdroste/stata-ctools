* creghdfe and civreghdfe: interactions named by Stata from a few rows and made
* by the plugin (_ctools_fvcross), slopes solved for their coefficients, and
* string clusters, on samples large enough for the parallel routes. References:
* Stata's own fvexpand and fvrevar, the residuals' moments, encoded clusters.
do "tests/stata/lib/validate_setup.do"
version 16

clear
set seed 20261221
quietly set obs 60000
generate long firm = 1 + floor(400 * runiform())
generate long worker = 1 + floor(6000 * runiform())
generate byte g = 1 + floor(3 * runiform())
generate byte post = runiform() < .4
generate byte empty = cond(g == 2, 1, 1 + mod(_n, 3))
generate byte skip = cond(g == 3, 9, g)
label define glab 1 "one" 2 "two" 3 "three"
label values g glab
generate double x1 = rnormal()
generate double x2 = rnormal() + .1 * mod(firm, 7)
generate double z1 = rnormal()
generate double z2 = rnormal()
generate double d1 = .5 * z1 + .4 * z2 + rnormal()
generate double w = .5 + runiform()
generate double y = x1 + .3 * x2 + d1 + .2 * g * x1 + .1 * post + .05 * mod(worker, 9) + rnormal()
generate str8 sfirm = "f" + string(mod(firm * 37, 1009), "%05.0f")
encode sfirm, generate(nfirm)

foreach variable in g post empty skip x2 z2 {
    clonevar full_`variable' = `variable'
}

* the terms' names are fvexpand's, and the fit that of fvrevar's variables
local forms `""i.g##i.post" "i.g#i.post" "1.g#1.post" "i.g##c.x2" "ibn.g#c.x2" "ib2.g##c.x2" "ib(last).g##i.post" "c.x2##c.x2" "c.x1#c.x2" "i.g##i.empty" "i.g#i.empty" "i.g##i.empty##c.x2" "i.skip##c.x2" "i.g##c.(x2 z2)" "0.post#c.x2 1.post#c.x2" "'
foreach data in complete missing {
if "`data'" == "missing" {
    * a missing part makes the product missing: the row leaves the sample
    local k = 0
    foreach variable in g post empty skip x2 z2 {
        local ++k
        quietly replace `variable' = . if mod(_n, 11 + 2 * `k') == 0
    }
}
foreach command in creghdfe civreghdfe {
    local iv = cond("`command'" == "civreghdfe", "(d1 = z1 z2)", "")
    foreach form of local forms {
        foreach weight in "" "[aw=w]" {
            capture noisily {
                fvexpand x1 `form'
                local names `r(varlist)'
                fvrevar x1 `form'
                local made `r(varlist)'
                quietly describe
                local before = r(k)
                quietly `command' y x1 `form' `iv' `weight', absorb(firm)
                quietly describe
                assert r(k) == `before'
                local used = e(N)
                tempname b V
                matrix `b' = e(b)
                matrix `V' = e(V)
                local posted : colnames `b'
                quietly `command' y `made' `iv' `weight', absorb(firm)
                assert `used' == e(N) & (`used' == _N) == ("`data'" == "complete")
                * each term: posted under fvexpand's name (o. added when omitted)
                * with the coefficient and variance of its variable
                local n : word count `names'
                forvalues j = 1/`n' {
                    local name : word `j' of `names'
                    local variable : word `j' of `made'
                    local at = colnumb(`b', "`name'")
                    assert `at' < .
                    local other = colnumb(e(b), "`variable'")
                    if `other' >= . local other = colnumb(e(b), "o.`variable'")
                    if `other' >= . | `V'[`at', `at'] == 0 continue
                    assert reldif(`b'[1, `at'], _b[`variable']) < 1e-9
                    assert reldif(sqrt(`V'[`at', `at']), _se[`variable']) < 1e-9
                }
            }
            if _rc test_fail "FVX-01 `data' `command' `form' `weight'" "r(`=_rc')"
            else test_pass "FVX-01 `data' `command' `form' `weight'"
            * fvrevar gives its earlier variables again for a term it has met,
            * whatever has become of the data since
            foreach variable of local made {
                if substr("`variable'", 1, 2) == "__" capture drop `variable'
            }
        }
    }
}
}
foreach variable in g post empty skip x2 z2 {
    drop `variable'
    rename full_`variable' `variable'
}

* margins sees the interaction's cells, their labels and what is not estimable
capture noisily {
    quietly creghdfe y x1 i.g##i.empty, absorb(firm)
    quietly margins g
    matrix m = r(b)
    * g = 2 has one value of empty only: not estimable
    assert colsof(m) == 3
    matrix h = get(H)
    assert rowsof(h) == colsof(e(b))
    quietly count if e(sample)
    assert r(N) == _N
}
if _rc test_fail "FVX-02 margins after an interaction with empty cells" "r(`=_rc')"
else test_pass "FVX-02 margins after an interaction with empty cells"

* a refusal of Stata's stays Stata's, and leaves nothing behind
capture noisily {
    generate double bad = g + .5
    quietly describe
    local before = r(k)
    capture creghdfe y x1 i.bad##c.x2, absorb(firm)
    assert _rc == 452
    quietly describe
    assert r(k) == `before'
    drop bad
}
if _rc test_fail "FVX-03 noninteger factor values" "r(`=_rc')"
else test_pass "FVX-03 noninteger factor values"

* slopes: residuals orthogonal to every level's intercept and slope
foreach weight in "" "[aw=w]" {
    foreach absorb in "worker firm##c.x2" "firm##c.x2 worker##c.z2" "worker firm#c.x2" {
        capture noisily {
            capture drop r
            quietly creghdfe y x1 d1 `weight', absorb(`absorb') tolerance(1e-11) residuals(r)
            local weigh = cond("`weight'" == "", "1", "w")
            foreach unit in firm worker {
                if "`unit'" == "firm" & strpos("`absorb'", "firm#c") local loads x2
                else if "`unit'" == "firm" local loads 1 x2
                else if strpos("`absorb'", "worker##") local loads 1 z2
                else local loads 1
                foreach load of local loads {
                    tempvar part total
                    quietly generate double `part' = `weigh' * r * `load' if e(sample)
                    quietly bysort `unit': egen double `total' = total(`part')
                    summarize `total', meanonly
                    assert max(abs(r(min)), abs(r(max))) < 1e-5
                    drop `part' `total'
                }
            }
        }
        if _rc test_fail "FVX-04 absorb(`absorb') `weight'" "r(`=_rc')"
        else test_pass "FVX-04 absorb(`absorb') `weight'"
    }
}

* a string cluster variable is its encoded copy
foreach vce in "sfirm" "sfirm worker" "worker sfirm" {
    capture noisily {
        local coded : subinstr local vce "sfirm" "nfirm"
        quietly civreghdfe y x1 (d1 = z1 z2), absorb(worker) cluster(`vce')
        matrix V = e(V)
        local clusters = e(N_clust)
        quietly civreghdfe y x1 (d1 = z1 z2), absorb(worker) cluster(`coded')
        assert mreldif(V, e(V)) < 1e-12
        assert `clusters' == e(N_clust)
    }
    if _rc test_fail "FVX-05 cluster(`vce')" "r(`=_rc')"
    else test_pass "FVX-05 cluster(`vce')"
}
print_summary "interactions_and_slopes"
global CTOOLS_TEST_COMPLETE "checks"
