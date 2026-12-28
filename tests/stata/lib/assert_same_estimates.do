* assert_same_estimates.do: checks that a ctools estimator stores the same results as the command it replaces.
* Loaded by validate_setup.do through comparisons.do.
*
* The comparators below share four building blocks, which a case may also use
* for a one-off comparison:
*   _ase_fit tag "names" "testname" : command
*       clears e() and runs the command quietly; on an error, or when the
*       command posts no e(b) or e(V), records a failure for testname and
*       sets the caller's local failed to 1. Otherwise copies e(b) and e(V)
*       to the matrices tag_b and tag_V, and each e(name) to the global
*       ASE_tag_name.
*   _ase_scalars ref cand, minsf(#) [exact(names) sigfigs(names) cancel(names) strict both]
*       compares the stored results of two fits, exactly or to minsf
*       significant figures (cancel: as sigfigs, but a difference within
*       roundoff of zero passes, as for 1 - ll/ll_0). A name a=b compares the
*       reference's e(a) with the candidate's e(b). Missing values: by default
*       a result the reference leaves missing is not compared and one only
*       the candidate leaves missing fails; both: one only the reference
*       leaves missing fails too; strict: the values are compared as they
*       are (equal missing codes match exactly, a missing value never agrees
*       to any significant figure); required: a value either fit leaves
*       missing fails (for statistics an option asks for).
*   _ase_matrix ref cand minsf label [cancel]
*       requires the same shape and every element to minsf significant
*       figures. cancel: an off-diagonal element may also be zero within
*       roundoff at the scale SE_i*SE_j of ref (sigfigs_cancellation).
*   _ase_names ref cand label
*       requires the same full column names (equations, operators and the
*       1b./o. base and omitted markers) and, for a square matrix, the same
*       row names.
*   _ase_report "testname" ["failname"]
*       passes testname or fails failname (default testname). The
*       comparisons append to the global ASE_DIFFS, which the report reads
*       and clears.

capture program drop _ase_fit
program define _ase_fit
    gettoken tag 0 : 0
    gettoken names 0 : 0
    gettoken testname 0 : 0
    gettoken colon 0 : 0
    c_local failed 0
    * A command that posts nothing must not be compared with what the
    * previous one left in e().
    ereturn clear
    capture quietly `0'
    if _rc {
        local rc = _rc
        test_fail `"`testname'"' "`tag' returned error `rc'"
        c_local failed 1
        exit
    }
    foreach m in b V {
        capture confirm matrix e(`m')
        if _rc {
            test_fail `"`testname'"' "`tag' posted no e(`m')"
            c_local failed 1
            exit
        }
    }
    matrix `tag'_b = e(b)
    matrix `tag'_V = e(V)
    foreach s of local names {
        local v = e(`s')
        global ASE_`tag'_`s' `v'
    }
end

capture program drop _ase_scalars
program define _ase_scalars
    syntax namelist(min=2 max=2), minsf(real) [EXact(string) SIGfigs(string) ///
        CANcel(string) STRICT BOTH REQuired]
    gettoken ref cand : namelist
    local cand = strtrim("`cand'")
    foreach kind in exact sigfigs cancel {
        foreach item of local `kind' {
            gettoken a b : item, parse("=")
            local b = substr("`b'", 2, .)
            if "`b'" == "" local b `a'
            local v1 ${ASE_`ref'_`a'}
            local v2 ${ASE_`cand'_`b'}
            local d
            if "`required'" != "" & missing(`v1', `v2') {
                local d missing(`v1'|`v2')
            }
            else if "`strict'" != "" | !missing(`v1', `v2') {
                if "`kind'" == "exact" {
                    if `v1' != `v2' local d `v1'!=`v2'
                }
                else {
                    if "`kind'" == "cancel" sigfigs_cancellation `v1' `v2' 1
                    else sigfigs `v1' `v2'
                    local sf = r(sigfigs)
                    if `sf' < `minsf' local d sigfigs=`: display %4.1f `sf''
                }
            }
            else if !missing(`v1') local d missing_in_`cand'
            else if "`both'" != "" & !missing(`v2') local d missing_in_`ref'
            if "`d'" != "" global ASE_DIFFS $ASE_DIFFS e(`b'):`d'
        }
    }
end

capture program drop _ase_matrix
program define _ase_matrix
    args ref cand minsf label cancel
    local rows = rowsof(`ref')
    local cols = colsof(`ref')
    if `rows' != rowsof(`cand') | `cols' != colsof(`cand') {
        global ASE_DIFFS $ASE_DIFFS e(`label'):dim_mismatch(`rows'x`cols'!=`=rowsof(`cand')'x`=colsof(`cand')')
        exit
    }
    local min_sf = 15
    forvalues i = 1/`rows' {
        forvalues j = 1/`cols' {
            local v1 = `ref'[`i', `j']
            local v2 = `cand'[`i', `j']
            if "`cancel'" != "" & `i' != `j' {
                local scale = sqrt(`ref'[`i', `i'])*sqrt(`ref'[`j', `j'])
                sigfigs_cancellation `v1' `v2' `scale'
            }
            else sigfigs `v1' `v2'
            local sf = r(sigfigs)
            if `sf' < `min_sf' {
                local min_sf = `sf'
                local at `i',`j'
                if `rows' == 1 local at : word `j' of `: colnames `ref''
            }
        }
    }
    if `min_sf' < `minsf' {
        global ASE_DIFFS $ASE_DIFFS e(`label')[`at']:sigfigs=`: display %4.1f `min_sf''
    }
end

capture program drop _ase_names
program define _ase_names
    args ref cand label
    local r : colfullnames `ref'
    local c : colfullnames `cand'
    if `"`r'"' != `"`c'"' {
        global ASE_DIFFS $ASE_DIFFS e(`label'):colnames(`r'|`c')
        exit
    }
    if rowsof(`ref') > 1 {
        local r : rowfullnames `ref'
        local c : rowfullnames `cand'
        if `"`r'"' != `"`c'"' global ASE_DIFFS $ASE_DIFFS e(`label'):rownames(`r'|`c')
    }
end

capture program drop _ase_report
program define _ase_report
    args testname failname
    if `"`failname'"' == "" local failname `"`testname'"'
    local diffs = strtrim(`"$ASE_DIFFS"')
    global ASE_DIFFS
    if `"`diffs'"' == "" test_pass `"`testname'"'
    else test_fail `"`failname'"' `"`diffs'"'
end

/*******************************************************************************
 * assert_same_reghdfe - Compare creghdfe vs reghdfe
 *
 * e(N) and the counts e(df_r), e(df_m), e(rank), e(N_clust), e(N_hdfe) and
 * those in exact() must be equal; e(r2), e(r2_a), e(r2_within), e(rss),
 * e(tss), e(mss), e(F), e(rmse), e(b) and e(V) agree to minsf significant
 * figures, with the same column names (base and omitted markers included).
 * Without absorb() both commands absorb only the constant. opts()
 * goes to both commands, ropts() to reghdfe only, copts() to creghdfe only.
 * strict: missing values are compared as they are (see _ase_scalars).
 * failname() names the check when it fails (default testname()).
 *
 * Syntax: assert_same_reghdfe depvar indepvars [weight] [if] [in],
 *     [absorb(varlist) vce() testname() failname() minsf() opts() ropts()
 *     copts() exact(names) strict]
 ******************************************************************************/
capture program drop assert_same_reghdfe
program define assert_same_reghdfe
    syntax varlist(min=2 fv) [aw fw pw] [if] [in], [Absorb(varlist) vce(string) ///
        testname(string) FAILname(string) minsf(real 7) OPTS(string) ROPTS(string) ///
        COPTS(string) EXact(namelist) STRICT]
    gettoken depvar indepvars : varlist
    if "`testname'" == "" local testname "reghdfe `depvar' `indepvars', absorb(`absorb')"
    if `"`failname'"' == "" local failname `"`testname'"'
    local wtexp
    if "`weight'" != "" local wtexp "[`weight'`exp']"
    if "`absorb'" != "" local opts absorb(`absorb') `opts'
    if "`vce'" != "" local opts `opts' vce(`vce')
    local ropts = strtrim("`opts' `ropts'")
    local copts = strtrim("`opts' `copts'")
    if "`ropts'" != "" local ropts , `ropts'
    if "`copts'" != "" local copts , `copts'
    local ints df_r df_m rank N_clust N_hdfe `exact'
    local reals r2 r2_a r2_within rss tss mss F rmse
    global ASE_DIFFS
    preserve
    _ase_fit reghdfe "N `ints' `reals'" `"`failname'"' : ///
        reghdfe `depvar' `indepvars' `wtexp' `if' `in' `ropts'
    if `failed' exit
    ereturn clear
    _ase_fit creghdfe "N `ints' `reals'" `"`failname'"' : ///
        creghdfe `depvar' `indepvars' `wtexp' `if' `in' `copts'
    if `failed' exit
    restore
    _ase_scalars reghdfe creghdfe, minsf(`minsf') strict exact(N)
    _ase_scalars reghdfe creghdfe, minsf(`minsf') `strict' exact(`ints') sigfigs(`reals')
    _ase_names reghdfe_b creghdfe_b b
    _ase_names reghdfe_V creghdfe_V V
    _ase_matrix reghdfe_b creghdfe_b `minsf' b
    _ase_matrix reghdfe_V creghdfe_V `minsf' V
    _ase_report `"`testname'"' `"`failname'"'
end

/*******************************************************************************
 * assert_same_reghdfe_dof - Compare absorbed degrees of freedom, creghdfe vs reghdfe
 *
 * As assert_same_reghdfe with the same absorb(), vce() and dofadjustments(),
 * strict, and also requiring e(df_a) and e(df_a_nested) to be equal. extra()
 * holds further options given to both commands.
 *
 * Syntax: assert_same_reghdfe_dof varlist, absorb(varlist) [vce(string)
 *             dofadjustments(string) minsf(real) extra(string)]
 ******************************************************************************/
capture program drop assert_same_reghdfe_dof
program define assert_same_reghdfe_dof
    syntax varlist(min=2), Absorb(varlist) [vce(string) DOFadjustments(string) minsf(real 7) ///
        extra(string)]
    local opts "absorb(`absorb')"
    if "`vce'" != "" local opts "`opts' vce(`vce')"
    if "`dofadjustments'" != "" local opts "`opts' dofadjustments(`dofadjustments')"
    if "`extra'" != "" local opts "`opts' `extra'"
    assert_same_reghdfe `varlist', opts(`opts') exact(df_a df_a_nested) strict ///
        minsf(`minsf') testname("df_a: `opts'")
end

* The check-function objective of quantile tau at coefficients bmat over touse
capture program drop _ase_qreg_objective
program define _ase_qreg_objective, rclass
    args bmat depvar touse tau
    tempvar xb loss
    matrix score double `xb' = `bmat' if `touse'
    quietly gen double `loss' = cond(`depvar' - `xb' >= 0, `tau', `tau' - 1) ///
        * (`depvar' - `xb') if `touse'
    quietly summarize `loss' if `touse', meanonly
    return scalar objective = r(sum)
end

/*******************************************************************************
 * assert_same_qreg - Compare cqreg vs qreg
 *
 * e(N), e(df_r) and e(convcode) must be equal; e(q), e(sum_adev),
 * e(sum_rdev), e(q_v), e(f_r) (a result only one command leaves missing
 * fails), e(b) and e(V) agree to minsf significant figures, with the same
 * row and column names (base and omitted markers included). Orthogonal
 * regressors can have covariance zero up to roundoff, so off-diagonal
 * elements of e(V) may also be zero at the scale SE_i*SE_j.
 * denmethod()/bwmethod() go to cqreg and into qreg's vce(); ropts() to qreg
 * only, copts() to cqreg only.
 *
 * altopt, for models where the LP optimum is a set: with sparse dummy
 * regressors the quantile-regression LP can have a whole face of optimal
 * vertices. qreg's simplex reports whichever vertex its path reaches, and
 * that choice is not a property of the data: on these models qreg's own
 * e(b) changes with wlsiter() and with the row order while e(sum_adev)
 * stays identical. e(b) must then have qreg's column names; if it also
 * matches qreg's values to minsf the test passes outright. Otherwise the
 * check-function objective is recomputed from the data and each command's
 * posted e(b) (independently of either command's own e(sum_adev)): cqreg's
 * coefficients must reach qreg's converged minimum to minsf significant
 * figures, and cqreg's posted e(sum_adev) must be the objective of its
 * posted e(b). A non-optimal or inconsistent cqreg e(b) fails.
 *
 * Syntax: assert_same_qreg depvar indepvars [if] [in], [quantile(real)
 *     vce() testname() minsf() denmethod() bwmethod() ropts() copts() altopt]
 ******************************************************************************/
capture program drop assert_same_qreg
program define assert_same_qreg
    syntax varlist(min=2 fv) [if] [in], [Quantile(real 0.5) vce(string) testname(string) ///
        minsf(real 7) DENmethod(string) BWmethod(string) ROPTS(string) COPTS(string) ALTopt]
    gettoken depvar indepvars : varlist
    if "`testname'" == "" local testname "qreg `depvar' `indepvars', q(`quantile')"
    local vceopt
    if "`vce'" != "" local vceopt "vce(`vce')"
    local nativevce "`vceopt'"
    local ctoolsopts
    if "`denmethod'" != "" local ctoolsopts "denmethod(`denmethod')"
    if "`bwmethod'" != "" local ctoolsopts "`ctoolsopts' bwmethod(`bwmethod')"
    if strtrim("`denmethod' `bwmethod'") != "" {
        local basevce "`vce'"
        if "`basevce'" == "" local basevce "iid"
        local nativevce "vce(`basevce', `denmethod' `bwmethod')"
    }
    local names N df_r convcode q sum_adev sum_rdev q_v f_r
    global ASE_DIFFS
    preserve
    _ase_fit qreg "`names'" `"`testname'"' : ///
        qreg `depvar' `indepvars' `if' `in', quantile(`quantile') `nativevce' `ropts'
    if `failed' exit
    if "`altopt'" != "" {
        tempvar touse
        quietly gen byte `touse' = e(sample)
    }
    ereturn clear
    _ase_fit cqreg "`names'" `"`testname'"' : ///
        cqreg `depvar' `indepvars' `if' `in', quantile(`quantile') `vceopt' `ctoolsopts' `copts'
    if `failed' exit
    _ase_scalars qreg cqreg, minsf(`minsf') strict exact(N)
    _ase_scalars qreg cqreg, minsf(`minsf') exact(df_r convcode)
    _ase_scalars qreg cqreg, minsf(`minsf') both sigfigs(q sum_adev sum_rdev q_v f_r)
    _ase_names qreg_V cqreg_V V
    if "`altopt'" == "" {
        _ase_names qreg_b cqreg_b b
        _ase_matrix qreg_b cqreg_b `minsf' b
        _ase_matrix qreg_V cqreg_V `minsf' V cancel
    }
    else {
        local qnames : colfullnames qreg_b
        local cnames : colfullnames cqreg_b
        if `"`qnames'"' != `"`cnames'"' global ASE_DIFFS $ASE_DIFFS e(b):colnames_differ
        else {
            _ase_matrix qreg_V cqreg_V `minsf' V cancel
            matrix_min_sigfigs qreg_b cqreg_b
            if r(min_sigfigs) < `minsf' {
                * e(b) differs: cqreg's vertex must be an optimum of qreg's LP.
                local b_sf : display %4.1f r(min_sigfigs)
                _ase_qreg_objective qreg_b `depvar' `touse' `quantile'
                local obj_q = r(objective)
                _ase_qreg_objective cqreg_b `depvar' `touse' `quantile'
                local obj_c = r(objective)
                sigfigs `obj_q' `obj_c'
                if r(sigfigs) < `minsf' {
                    local sf_fmt : display %4.1f r(sigfigs)
                    global ASE_DIFFS $ASE_DIFFS e(b):sigfigs=`b_sf'_and_objective_at_e(b):sigfigs=`sf_fmt'
                }
                sigfigs `obj_c' ${ASE_cqreg_sum_adev}
                if r(sigfigs) < `minsf' {
                    local sf_fmt : display %4.1f r(sigfigs)
                    global ASE_DIFFS $ASE_DIFFS e(sum_adev)_vs_objective_at_e(b):sigfigs=`sf_fmt'
                }
            }
        }
    }
    restore
    _ase_report `"`testname'"'
end

/*******************************************************************************
 * assert_same_psmatch2 - Compare cpsmatch vs psmatch2
 *
 * psmatch2 returns no sample counts, so the treated and control rows on
 * support are counted from _treated and _support, and must be equal. With
 * outcome(), r(att) agrees to minsf significant figures and the standard
 * error and t-statistic are checked as "testname ATT inference". Every
 * propensity score (including small probabilities and missingness) is
 * checked as "testname propensity scores"; _treated, _support and the
 * treated rows' _weight must be equal, and the on-support controls' _weight
 * (their match frequency) agree to minsf significant figures.
 *
 * Syntax: assert_same_psmatch2 treatvar [varlist], [outcome(varname) options]
 ******************************************************************************/
capture program drop assert_same_psmatch2
program define assert_same_psmatch2
    syntax varlist(min=1 numeric) [if] [in], ///
        [OUTcome(varname numeric) Pscore(varname numeric) ///
         Logit Probit ///
         Neighbor(integer 1) Caliper(real 0) Radius Kernel ///
         Kerneltype(string) Bwidth(real 0.06) ///
         Common NOREPlacement Ties Descending ///
         testname(string) minsf(real 7)]
    gettoken depvar covars : varlist
    if "`testname'" == "" local testname "psmatch2 `depvar' `covars'"
    local opts
    foreach o in outcome pscore kerneltype {
        if "``o''" != "" local opts `opts' `o'(``o'')
    }
    foreach o in logit probit radius kernel common noreplacement ties descending {
        if "``o''" != "" local opts `opts' `o'
    }
    if `neighbor' != 1 local opts `opts' neighbor(`neighbor')
    if `caliper' != 0 local opts `opts' caliper(`caliper')
    if `bwidth' != 0.06 local opts `opts' bwidth(`bwidth')
    global ASE_DIFFS
    preserve

    capture quietly psmatch2 `depvar' `covars' `if' `in', `opts'
    if _rc {
        local rc = _rc
        test_fail "`testname'" "psmatch2 returned error `rc'"
        exit
    }
    local att = r(att)
    global ASE_psmatch2_att `att'
    local psmatch2_att_se = r(seatt)
    quietly count if _treated == 1 & _support == 1
    local n_treated = r(N)
    quietly count if _treated == 0 & _support == 1
    local n_controls = r(N)
    tempvar pscore_psm2 support_psm2 weight_psm2 treated_psm2
    quietly gen double `pscore_psm2' = _pscore
    quietly gen byte `support_psm2' = _support
    quietly gen double `weight_psm2' = _weight
    quietly gen byte `treated_psm2' = _treated
    capture drop _pscore _weight _treated _support _nn _id _n1 _pdif

    capture quietly cpsmatch `depvar' `covars' `if' `in', `opts'
    if _rc {
        local rc = _rc
        test_fail "`testname'" "cpsmatch returned error `rc'"
        exit
    }
    local att = r(att)
    global ASE_cpsmatch_att `att'
    local cpsmatch_att_se = r(att_se)
    local cpsmatch_att_t = r(att_t)

    * r(n_treated) counts all treated rows, on support or not
    quietly count if _treated == 1 & _support == 1
    if `n_treated' != r(N) global ASE_DIFFS $ASE_DIFFS n_treated_on_support:`n_treated'!=`r(N)'
    quietly count if _treated == 0 & _support == 1
    if `n_controls' != r(N) global ASE_DIFFS $ASE_DIFFS n_controls_on_support:`n_controls'!=`r(N)'
    if "`outcome'" != "" {
        _ase_scalars psmatch2 cpsmatch, minsf(`minsf') sigfigs(att)
        assert_psmatch_inference `cpsmatch_att_se' `cpsmatch_att_t' ///
            `psmatch2_att_se' ${ASE_psmatch2_att} `minsf' "`testname'"
    }

    * An absolute 1e-7 prefilter hid large relative errors near zero and
    * summarize silently omitted missing candidate scores.
    local failures_before = $TESTS_FAILED
    assert_var_equal _pscore `pscore_psm2' `minsf' "`testname' propensity scores"
    if $TESTS_FAILED > `failures_before' global ASE_DIFFS $ASE_DIFFS _pscore differs
    quietly count if _treated != `treated_psm2'
    if r(N) global ASE_DIFFS $ASE_DIFFS _treated differs
    quietly count if _support != `support_psm2'
    if r(N) global ASE_DIFFS $ASE_DIFFS _support:`r(N)'_differ

    * Both commands must actually assign unit weight to on-support treated
    * rows, rather than assuming the candidate does so.
    quietly count if `treated_psm2' == 1 & `support_psm2' == 1 & _weight != `weight_psm2'
    if r(N) global ASE_DIFFS $ASE_DIFFS _weight(treated) differs
    quietly count if `treated_psm2' == 0 & `support_psm2' == 1 & ///
        (missing(_weight) | missing(`weight_psm2')) & _weight != `weight_psm2'
    if r(N) global ASE_DIFFS $ASE_DIFFS _weight(ctrl) missingness differs
    quietly count if `treated_psm2' == 0 & `support_psm2' == 1 & !missing(`weight_psm2')
    if r(N) > 0 {
        tempvar wt_sf_var
        quietly gen double `wt_sf_var' = 15 if `treated_psm2' == 0 & `support_psm2' == 1 & _weight == `weight_psm2'
        quietly replace `wt_sf_var' = -log10(abs(_weight - `weight_psm2') / max(abs(_weight), abs(`weight_psm2'), 1e-300)) ///
            if `treated_psm2' == 0 & `support_psm2' == 1 & `wt_sf_var' == .
        quietly replace `wt_sf_var' = 0 if `wt_sf_var' < 0
        quietly replace `wt_sf_var' = 15 if `wt_sf_var' > 15 & !missing(`wt_sf_var')
        quietly replace `wt_sf_var' = 0 if missing(`wt_sf_var')
        quietly sum `wt_sf_var' if `treated_psm2' == 0 & `support_psm2' == 1 & !missing(`weight_psm2')
        if r(min) < `minsf' global ASE_DIFFS $ASE_DIFFS _weight(ctrl):sigfigs=`: display %4.1f r(min)'
    }
    restore
    _ase_report "`testname'"
end

* The ATT's standard error must agree with psmatch2's r(seatt), and the
* t-statistic with r(att)/r(seatt); both are missing when the reference is.
capture program drop assert_psmatch_inference
program define assert_psmatch_inference
    args actual_se actual_t reference_se reference_att minsf testname
    local expected_t = .
    if !missing(`reference_se') & `reference_se' > 0 {
        local expected_t = `reference_att'/`reference_se'
    }
    local bad = 0
    foreach result in se t {
        local expected = cond("`result'" == "se", `reference_se', `expected_t')
        local actual = `actual_`result''
        if missing(`expected') {
            if !missing(`actual') local bad = 1
        }
        else {
            sigfigs `actual' `expected'
            if r(sigfigs) < `minsf' local bad = 1
        }
    }
    if `bad' test_fail "`testname' ATT inference" ///
        "SE/t differ: SE=`actual_se' expected=`reference_se'; t=`actual_t' expected=`expected_t'"
    else test_pass "`testname' ATT inference"
end

/*******************************************************************************
 * assert_same_ivreghdfe - Compare civreghdfe vs ivreghdfe
 *
 * e(N) and the counts e(df_r), e(df_m), e(rank), e(N_clust), e(N_hdfe) must
 * be equal; e(r2), e(r2_a), e(rss), e(mss), e(F), e(rmse), the
 * identification statistics e(idstat), e(idp), e(widstat), e(sargan),
 * e(sarganp), Hansen's J e(j), e(jp) (posted under every vce(); e(jdf)
 * equal), e(b) and e(V) agree to minsf significant figures, with the same
 * names. With orthog(), endogtest() or redundant() the test's statistic and
 * p-value (ivreghdfe's e(cstat), e(cstatp), e(estat), e(estatp), e(redstat),
 * e(redp) against civreghdfe's e(cstat), e(cstat_p), e(endogtest),
 * e(endogtest_p), e(redund), e(redund_p)) agree and its degrees of freedom
 * are equal; a statistic either command leaves missing fails. With ffirst,
 * civreghdfe's e(partial_r2_k) against the pr2 row of ivreghdfe's e(first)
 * (ivreghdfe posts no e(partial_r2_k)), and every element of e(first) that
 * ivreghdfe posts, with the same row and column names.
 *
 * Syntax: assert_same_ivreghdfe spec [weight] [if] [in], absorb(varlist) [options]
 ******************************************************************************/
capture program drop assert_same_ivreghdfe
program define assert_same_ivreghdfe
    syntax anything(name=spec) [aw fw pw] [if] [in], Absorb(varlist) ///
        [vce(string) testname(string) minsf(real 7) ///
        FIRST FFIRst SMALL NOId ///
        ORTHog(string) ENDOGtest(string) REDundant(string) ///
        PARTial(string) FWL(string) ///
        TOLerance(string) MAXITer(string) ///
        LIML FULLER(real 0) Kclass(real 0) GMM2s CUE COVIV ///
        BW(integer 0) KERNEL(string) DKRAAY(integer 0) KIEFER ///
        b0(string)]
    if "`testname'" == "" local testname "ivreghdfe `spec' `if' `in', absorb(`absorb')"
    local wtexp
    if "`weight'" != "" local wtexp "[`weight'`exp']"
    local opts absorb(`absorb')
    foreach o in vce orthog endogtest redundant partial fwl tolerance maxiter kernel b0 {
        if `"``o''"' != "" local opts `opts' `o'(``o'')
    }
    foreach o in first ffirst small noid liml gmm2s cue coviv kiefer {
        if "``o''" != "" local opts `opts' `o'
    }
    foreach o in fuller kclass bw dkraay {
        if ``o'' != 0 local opts `opts' `o'(``o'')
    }
    * civreghdfe's HAC is robust (heteroskedasticity and autocorrelation
    * consistent): give ivreghdfe robust with bw() or kernel(), unless vce()
    * already has it
    if (`bw' != 0 | "`kernel'" != "") & `dkraay' == 0 & "`kiefer'" == "" & !regexm("`vce'", "robust") {
        local opts `opts' robust
    }
    local names N df_r df_m r2 r2_a rss mss F rmse rank rankxx rankzz rankV rankS N_clust N_hdfe idstat idp widstat ///
        sargan sarganp j jp jdf cstat cstatp cstatdf estat estatp estatdf redstat redp reddf ///
        cstat_p cstat_df endogtest endogtest_p endogtest_df redund redund_p redund_df
    local partial_r2
    forvalues k = 1/10 {
        local partial_r2 `partial_r2' partial_r2_`k'
    }
    global ASE_DIFFS
    preserve
    _ase_fit ivreghdfe "`names'" `"`testname'"' : ///
        ivreghdfe `spec' `wtexp' `if' `in', `opts'
    if `failed' exit
    local nfirst 0
    if "`ffirst'" != "" {
        capture confirm matrix e(first)
        if !_rc {
            matrix ivreghdfe_first = e(first)
            local nfirst = colsof(ivreghdfe_first)
            local pr2 = rownumb(ivreghdfe_first, "pr2")
            forvalues k = 1/`nfirst' {
                global ASE_ivreghdfe_partial_r2_`k' = cond(missing(`pr2'), ., ivreghdfe_first[`pr2', `k'])
            }
        }
        else global ASE_DIFFS $ASE_DIFFS ivreghdfe_posts_no_e(first)
    }
    ereturn clear
    _ase_fit civreghdfe "`names' `partial_r2'" `"`testname'"' : ///
        civreghdfe `spec' `wtexp' `if' `in', `opts'
    if `failed' exit
    if `nfirst' {
        capture confirm matrix e(first)
        if _rc global ASE_DIFFS $ASE_DIFFS civreghdfe_posts_no_e(first)
        else {
            matrix civreghdfe_first = e(first)
            _ase_names ivreghdfe_first civreghdfe_first first
            if rowsof(ivreghdfe_first) == rowsof(civreghdfe_first) & ///
                colsof(ivreghdfe_first) == colsof(civreghdfe_first) {
                forvalues i = 1/`=rowsof(ivreghdfe_first)' {
                    forvalues k = 1/`nfirst' {
                        local v1 = ivreghdfe_first[`i', `k']
                        local v2 = civreghdfe_first[`i', `k']
                        if missing(`v1') continue
                        sigfigs `v1' `v2'
                        if r(sigfigs) < `minsf' {
                            local row : word `i' of `: rownames ivreghdfe_first'
                            global ASE_DIFFS $ASE_DIFFS e(first)[`row',`k']:sigfigs=`: display %4.1f r(sigfigs)'
                        }
                    }
                }
            }
        }
    }
    restore
    local cmp ivreghdfe civreghdfe, minsf(`minsf')
    _ase_scalars `cmp' strict exact(N)
    _ase_scalars `cmp' exact(df_r df_m rank rankxx rankzz rankV rankS N_clust N_hdfe) ///
        sigfigs(r2 r2_a rss mss F rmse idstat idp widstat sargan sarganp j jp)
    _ase_scalars `cmp' exact(jdf)
    if "`orthog'" != "" {
        _ase_scalars `cmp' required exact(cstatdf=cstat_df) sigfigs(cstat cstatp=cstat_p)
    }
    if "`endogtest'" != "" {
        _ase_scalars `cmp' required exact(estatdf=endogtest_df) sigfigs(estat=endogtest estatp=endogtest_p)
    }
    if "`redundant'" != "" {
        _ase_scalars `cmp' required exact(reddf=redund_df) sigfigs(redstat=redund redp=redund_p)
    }
    if `nfirst' {
        local items
        forvalues k = 1/`nfirst' {
            local items `items' partial_r2_`k'
        }
        _ase_scalars `cmp' required sigfigs(`items')
    }
    _ase_names ivreghdfe_b civreghdfe_b b
    _ase_names ivreghdfe_V civreghdfe_V V
    _ase_matrix ivreghdfe_b civreghdfe_b `minsf' b
    _ase_matrix ivreghdfe_V civreghdfe_V `minsf' V
    _ase_report `"`testname'"'
end

/*******************************************************************************
 * assert_same_ppmlhdfe - Compare cppmlhdfe vs ppmlhdfe
 *
 * Runs both with the same options (referenceopts() goes to ppmlhdfe only).
 * e(sample), e(N), e(N_full), e(num_singletons), e(num_separated) and
 * e(N_clust) must be equal; e(ll), e(r2_p) (which subtracts a likelihood
 * ratio from one, so its numerical zero has an absolute roundoff bound),
 * the coefficient names (up to the o. Stata gives exact zero coefficients),
 * e(b), the standard errors and e(V) agree to minsf significant figures.
 *
 * Syntax: assert_same_ppmlhdfe depvar indepvars [weight], absorb(varlist)
 *         [vce(string) exposure(varname) offset(varname) testname(string) minsf(real)]
 ******************************************************************************/
capture program drop assert_same_ppmlhdfe
program define assert_same_ppmlhdfe
    syntax varlist(min=2 fv) [aw fw pw] [if] [in], ///
        Absorb(varlist) [vce(string) EXPosure(varname) OFFset(varname) ///
        testname(string) minsf(real $DEFAULT_SIGFIGS) TOLerance(real 1e-8) REFerenceopts(string)]
    gettoken depvar indepvars : varlist
    if "`testname'" == "" local testname "ppmlhdfe `depvar' `indepvars', absorb(`absorb')"
    local wtexp
    if "`weight'" != "" local wtexp "[`weight'`exp']"
    local opts absorb(`absorb')
    foreach o in vce exposure offset {
        if "``o''" != "" local opts `opts' `o'(``o'')
    }
    local opts `opts' tolerance(`tolerance')
    local names N ll r2_p N_clust N_full num_singletons num_separated
    global ASE_DIFFS
    preserve
    _ase_fit ppml "`names'" `"`testname'"' : ///
        ppmlhdfe `depvar' `indepvars' `wtexp' `if' `in', `opts' `referenceopts'
    if `failed' exit
    tempvar reference_sample
    quietly generate byte `reference_sample' = e(sample)
    ereturn clear
    _ase_fit cppml "`names'" `"`testname'"' : ///
        cppmlhdfe `depvar' `indepvars' `wtexp' `if' `in', `opts'
    if `failed' exit
    quietly count if `reference_sample' != e(sample)
    if r(N) global ASE_DIFFS $ASE_DIFFS e(sample):`r(N)' different rows
    restore

    _ase_scalars ppml cppml, minsf(`minsf') strict exact(N N_full num_singletons num_separated)
    _ase_scalars ppml cppml, minsf(`minsf') exact(N_clust) sigfigs(ll) cancel(r2_p)
    local pnames : colnames ppml_b
    local cnames : colnames cppml_b
    local pnames : subinstr local pnames "o." "", all
    local cnames : subinstr local cnames "o." "", all
    if "`pnames'" != "`cnames'" global ASE_DIFFS $ASE_DIFFS coefficient names/dimensions differ
    else {
        _ase_matrix ppml_b cppml_b `minsf' b
        local min_sf_se = 15
        forvalues j = 1/`=colsof(ppml_b)' {
            local se1 = sqrt(ppml_V[`j',`j'])
            local se2 = sqrt(cppml_V[`j',`j'])
            sigfigs `se1' `se2'
            local min_sf_se = min(`min_sf_se', r(sigfigs))
        }
        if `min_sf_se' < `minsf' global ASE_DIFFS $ASE_DIFFS SE:sigfigs=`min_sf_se'
        _ase_matrix ppml_V cppml_V `minsf' V
    }
    _ase_report `"`testname'"'
end
