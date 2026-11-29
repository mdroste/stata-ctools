/* Regression contracts for the silently wrong (S1) functionality gaps fixed on
   4 Nov 2026. Each
   check compares with the command ctools replaces where it can. No fixtures:
   auto.dta and generated data only. */
do tests/stata/lib/validate_setup.do
set seed 20261104
do tests/stata/lib/logged_output.do
tempfile out1 out2
* -------------------------------------------------------------------------
* IV-17: savefprefix()/saverfprefix() imply savefirst/saverf
* -------------------------------------------------------------------------
capture noisily {
    make_iv_panel
    estimates clear
    quietly civreghdfe y w (x = z1 z2 z3), absorb(id) savefprefix(fs_) saverfprefix(rf_)
    estimates restore fs_x
    assert "`e(depvar)'" == "x" & "`e(model)'" == "first"
    estimates restore rf_y
    assert "`e(depvar)'" == "y" & "`e(model)'" == "rf"
    estimates clear
}
if _rc test_fail "IV-17 save prefixes imply savefirst and saverf" "r(`=_rc')"
else test_pass "IV-17 save prefixes imply savefirst and saverf"

* -------------------------------------------------------------------------
* IV-19, IV-20: stored first stage and reduced form use the main fit's VCE
* (kernels included), partial() and noconstant, as ivreg2 stores them
* -------------------------------------------------------------------------
local fails
foreach o in "" "robust" "cluster(cl)" "cluster(cl cl2)" "bw(2)" "bw(3) kernel(parzen) robust" ///
    "dkraay(2)" "kiefer" "small" "absorb(id)" "absorb(id) robust" "absorb(id) cluster(cl)" ///
    "absorb(id) bw(2)" "absorb(id) dkraay(2)" "absorb(id) kiefer" "absorb(id) partial(w)" ///
    "noconstant" "noconstant robust" "absorb(id) bw(2) partial(w)" {
    capture noisily {
        make_iv_panel
        estimates clear
        quietly ivreghdfe y w (x = z1 z2 z3), `o' savefirst saverf
        foreach eq in x y {
            quietly estimates restore _ivreg2_`eq'
            tempname rb_`eq' rV_`eq'
            matrix `rb_`eq'' = e(b)
            matrix `rV_`eq'' = e(V)
            local rdf_`eq' = e(df_r)
        }
        quietly civreghdfe y w (x = z1 z2 z3), `o' savefirst saverf
        foreach eq in x y {
            quietly estimates restore _ivreg2_`eq'
            assert mreldif(e(b), `rb_`eq'') < 1e-7
            assert mreldif(e(V), `rV_`eq'') < 1e-7
            assert e(df_r) == `rdf_`eq''
            * the stored equations carry their estimation sample
            quietly count if e(sample)
            assert r(N) > 0
        }
        estimates clear
    }
    if _rc local fails `"`fails' [`o']"'
}
if `"`fails'"' != "" test_fail "IV-19/20 stored first stage and reduced form match ivreg2" `"`fails'"'
else test_pass "IV-19/20 stored first stage and reduced form match ivreg2"

* -------------------------------------------------------------------------
* IV-19, IV-36: displayed first stage and reduced form match ivreg2's
* tables (kernel VCE, level(), the reduced form ahead of the main table)
* -------------------------------------------------------------------------
capture noisily {
    make_iv_panel
    run_logged `"`out1'"' : ivreghdfe y w (x = z1 z2 z3), bw(2) first rf level(90)
    run_logged `"`out2'"' : civreghdfe y w (x = z1 z2 z3), bw(2) first rf level(90)
    foreach text in "Reduced-form regression: y" "First-stage regression of x" ///
        "Statistics robust to" "[90% conf. interval]" "       z1 |" "       z2 |" "        w |" {
        log_lines `"`out1'"' `"`text'"'
        local ref `"`r(lines)'"'
        log_lines `"`out2'"' `"`text'"'
        assert `"`r(lines)'"' == `"`ref'"' & `"`ref'"' != ""
    }
}
if _rc test_fail "IV-19/36 first-stage and reduced-form tables match ivreg2" "r(`=_rc')"
else test_pass "IV-19/36 first-stage and reduced-form tables match ivreg2"

* -------------------------------------------------------------------------
* IV-33, IV-34: Stock-Yogo critical values and the estimator title
* -------------------------------------------------------------------------
local fails
foreach m in "(x = z1)" "(x = z1 z2)" "(x = z1 z2 z3)" "(x = z1 z2 z3 z4)" "(x = z1 z2 z3 z4 z5)" ///
    "(x = z1 z2 z3 z4), liml" "(x = z1 z2 z3 z4), fuller(1)" "(x = z1 z2 z3 z4), gmm2s robust" ///
    "(x = z1 z2 z3 z4), cue" "(x = z1 z2 z3 z4), kclass(.5)" "(x x2 = z1 z2 z3)" ///
    "(x x2 = z1 z2 z3 z4 z5)" "(x x2 = z1 z2 z3 z4 z5), liml" {
    capture noisily {
        make_iv_panel
        run_logged `"`out1'"' : ivreg2 y w `m'
        run_logged `"`out2'"' : civreghdfe y w `m'
        foreach text in "maximal" "Fuller" "<not available>" "estimation" "k               =" ///
            "lambda          =" {
            log_lines `"`out1'"' `"`text'"'
            local ref `"`r(lines)'"'
            log_lines `"`out2'"' `"`text'"'
            assert `"`r(lines)'"' == `"`ref'"'
        }
    }
    if _rc local fails `"`fails' [`m']"'
}
if `"`fails'"' != "" test_fail "IV-33/34 Stock-Yogo values and titles match ivreg2" `"`fails'"'
else test_pass "IV-33/34 Stock-Yogo values and titles match ivreg2"

* -------------------------------------------------------------------------
* IV-32: footer variable lists and ivreg2's total sums of squares
* -------------------------------------------------------------------------
local fails
local opts `" "" "absorb(id)" "partial(w)" "partial(w) nopartialsmall" "absorb(id) partial(w)" "noconstant" "" "" "noconstant" "absorb(id)" "'
local wgts `" "" "" "" "" "" "" "[aw=wt]" "[fw=fwt]" "[aw=wt]" "[aw=wt]" "'
forvalues i = 1/10 {
    local opt : word `i' of `opts'
    local wgt : word `i' of `wgts'
    local o "`opt' `wgt'"
    capture noisily {
        make_iv_panel
        gen fwt = round(5*wt)
        local ref_cmd = cond(strpos(`"`opt'"', "absorb("), "ivreghdfe", "ivreg2")
        run_logged `"`out1'"' : `ref_cmd' y w (x = z1 z2 z3) `wgt', `opt'
        foreach s in yy yyc r2u r2c {
            local ref_`s' = e(`s')
        }
        run_logged `"`out2'"' : civreghdfe y w (x = z1 z2 z3) `wgt', `opt'
        foreach s in yy yyc r2u r2c {
            assert reldif(e(`s'), `ref_`s'') < 1e-8
        }
        foreach text in "Instrumented:" "Included instruments:" "Excluded instruments:" ///
            "Partialled-out:" "small-sample adjustments" "regressor count K" ///
            "Total (uncentered) SS" "Total (centered) SS" {
            log_lines `"`out1'"' `"`text'"'
            local ref `"`r(lines)'"'
            log_lines `"`out2'"' `"`text'"'
            assert `"`r(lines)'"' == `"`ref'"'
        }
    }
    if _rc local fails `"`fails' [`o']"'
}
if `"`fails'"' != "" test_fail "IV-32 footer lists and sums of squares match ivreg2" `"`fails'"'
else test_pass "IV-32 footer lists and sums of squares match ivreg2"

* -------------------------------------------------------------------------
* IV-31: nooutput shows nothing and still stores the results
* -------------------------------------------------------------------------
capture noisily {
    make_iv_panel
    run_logged `"`out1'"' : civreghdfe y w (x = z1 z2 z3), absorb(id) nooutput first ffirst rf savefirst
    foreach text in "estimation" "Coefficient" "First-stage" "Reduced-form" "Stock-Yogo" ///
        "Instrumented" "Absorbed" "stored as" {
        log_lines `"`out1'"' `"`text'"'
        assert r(n) == 0
    }
    assert e(N) == 400 & !missing(e(partial_r2_1)) & !missing(e(widstat))
    estimates restore _ivreg2_x
    estimates clear
}
if _rc test_fail "IV-31 civreghdfe nooutput" "r(`=_rc')"
else test_pass "IV-31 civreghdfe nooutput"
print_summary "first_stage_and_footer"
if $TESTS_FAILED > 0 exit 9
    global CTOOLS_TEST_COMPLETE "checks"
