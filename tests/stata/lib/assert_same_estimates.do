* assert_same_estimates.do: checks that a ctools estimator stores the same results as the command it replaces.
* Loaded by validate_setup.do through comparisons.do.

/*******************************************************************************
 * assert_same_reghdfe - Compare creghdfe vs reghdfe
 *
 * Comprehensively compares all e() scalars, vectors, and matrices:
 *   - e(N), e(df_r), e(df_m), e(rank) - counts and degrees of freedom
 *   - e(r2), e(r2_a), e(r2_within) - R-squared values
 *   - e(rss), e(tss), e(mss) - sum of squares
 *   - e(F) - F-statistic
 *   - e(rmse) - root mean squared error
 *   - e(N_clust) - number of clusters (if clustering)
 *   - e(b) - coefficient vector
 *   - e(V) - variance-covariance matrix
 *
 * All comparisons use significant figures (default 7 sigfigs).
 *
 * Syntax: assert_same_reghdfe depvar indepvars [weight], absorb(varlist) [options]
 ******************************************************************************/
capture program drop assert_same_reghdfe
program define assert_same_reghdfe
    syntax varlist(min=2 fv) [aw fw pw] [if] [in], Absorb(varlist) [vce(string) testname(string) minsf(real 7)]

    gettoken depvar indepvars : varlist

    if "`testname'" == "" local testname "reghdfe `depvar' `indepvars', absorb(`absorb')"

    * Build weight string
    local wtexp ""
    if "`weight'" != "" local wtexp "[`weight'`exp']"

    * Build vce option
    local vceopt ""
    if "`vce'" != "" local vceopt "vce(`vce')"

    preserve

    * Run reghdfe (quietly)
    capture quietly reghdfe `depvar' `indepvars' `wtexp' `if' `in', absorb(`absorb') `vceopt'
    local reghdfe_rc = _rc

    if `reghdfe_rc' != 0 {
        restore
        test_fail "`testname'" "reghdfe returned error `reghdfe_rc'"
        exit
    }

    * Store reghdfe results - matrices
    matrix reghdfe_b = e(b)
    matrix reghdfe_V = e(V)

    * Store reghdfe results - scalars (capture for optional values)
    local reghdfe_N = e(N)
    local reghdfe_df_r = e(df_r)
    local reghdfe_df_m = e(df_m)
    local reghdfe_r2 = e(r2)
    local reghdfe_r2_a = e(r2_a)
    local reghdfe_r2_within = e(r2_within)
    local reghdfe_rss = e(rss)
    local reghdfe_tss = e(tss)
    local reghdfe_mss = e(mss)
    local reghdfe_F = e(F)
    local reghdfe_rmse = e(rmse)
    local reghdfe_rank = e(rank)
    local reghdfe_N_clust = e(N_clust)
    local reghdfe_N_hdfe = e(N_hdfe)

    * Run creghdfe (quietly)
    ereturn clear
    capture quietly creghdfe `depvar' `indepvars' `wtexp' `if' `in', absorb(`absorb') `vceopt'
    local creghdfe_rc = _rc

    if `creghdfe_rc' != 0 {
        restore
        test_fail "`testname'" "creghdfe returned error `creghdfe_rc'"
        exit
    }

    * Store creghdfe results - matrices
    matrix creghdfe_b = e(b)
    matrix creghdfe_V = e(V)

    * Store creghdfe results - scalars
    local creghdfe_N = e(N)
    local creghdfe_df_r = e(df_r)
    local creghdfe_df_m = e(df_m)
    local creghdfe_r2 = e(r2)
    local creghdfe_r2_a = e(r2_a)
    local creghdfe_r2_within = e(r2_within)
    local creghdfe_rss = e(rss)
    local creghdfe_tss = e(tss)
    local creghdfe_mss = e(mss)
    local creghdfe_F = e(F)
    local creghdfe_rmse = e(rmse)
    local creghdfe_rank = e(rank)
    local creghdfe_N_clust = e(N_clust)
    local creghdfe_N_hdfe = e(N_hdfe)

    restore

    * Track all differences found
    local all_diffs ""
    local has_failure = 0

    * Compare N (must match exactly)
    if `reghdfe_N' != `creghdfe_N' {
        local has_failure = 1
        local all_diffs "`all_diffs' e(N):`reghdfe_N'!=`creghdfe_N'"
    }

    * Compare integer scalars (must match exactly)
    foreach scalar in df_r df_m rank N_clust N_hdfe {
        local val1 = `reghdfe_`scalar''
        local val2 = `creghdfe_`scalar''
        * Only compare if both are non-missing
        if !missing(`val1') & !missing(`val2') {
            if `val1' != `val2' {
                local has_failure = 1
                local all_diffs "`all_diffs' e(`scalar'):`val1'!=`val2'"
            }
        }
        else if !missing(`val1') & missing(`val2') {
            local has_failure = 1
            local all_diffs "`all_diffs' e(`scalar'):missing_in_creghdfe"
        }
    }

    * Compare continuous scalars using significant figures
    foreach scalar in r2 r2_a r2_within rss tss mss F rmse {
        local val1 = `reghdfe_`scalar''
        local val2 = `creghdfe_`scalar''
        * Only compare if both are non-missing
        if !missing(`val1') & !missing(`val2') {
            sigfigs `val1' `val2'
            local sf = r(sigfigs)
            if `sf' < `minsf' {
                local has_failure = 1
                local sf_fmt : display %4.1f `sf'
                local all_diffs "`all_diffs' e(`scalar'):sigfigs=`sf_fmt'"
            }
        }
        else if !missing(`val1') & missing(`val2') {
            local has_failure = 1
            local all_diffs "`all_diffs' e(`scalar'):missing_in_creghdfe"
        }
    }

    * Compare coefficients e(b) using significant figures
    * First check dimensions match
    local reghdfe_bcols = colsof(reghdfe_b)
    local creghdfe_bcols = colsof(creghdfe_b)

    if `reghdfe_bcols' != `creghdfe_bcols' {
        local has_failure = 1
        local all_diffs "`all_diffs' e(b):dim_mismatch(`reghdfe_bcols'!=`creghdfe_bcols')"
    }
    else {
        local cols = colsof(reghdfe_b)
        local min_sf_b = 15
        local min_sf_b_idx = 0
        forvalues j = 1/`cols' {
            local v1 = reghdfe_b[1, `j']
            local v2 = creghdfe_b[1, `j']
            sigfigs `v1' `v2'
            local sf = r(sigfigs)
            if `sf' < `min_sf_b' {
                local min_sf_b = `sf'
                local min_sf_b_idx = `j'
            }
        }

        if `min_sf_b' < `minsf' {
            local has_failure = 1
            local coefname : colnames reghdfe_b
            local badcoef : word `min_sf_b_idx' of `coefname'
            local sf_fmt : display %4.1f `min_sf_b'
            local all_diffs "`all_diffs' e(b)[`badcoef']:sigfigs=`sf_fmt'"
        }
    }

    * Compare VCE e(V) using significant figures
    * First check dimensions match
    local reghdfe_Vrows = rowsof(reghdfe_V)
    local creghdfe_Vrows = rowsof(creghdfe_V)

    if `reghdfe_Vrows' != `creghdfe_Vrows' {
        local has_failure = 1
        local all_diffs "`all_diffs' e(V):dim_mismatch(`reghdfe_Vrows'!=`creghdfe_Vrows')"
    }
    else {
        local rows = rowsof(reghdfe_V)
        local cols = colsof(reghdfe_V)
        local min_sf_V = 15
        local min_sf_V_i = 0
        local min_sf_V_j = 0
        forvalues i = 1/`rows' {
            forvalues j = 1/`cols' {
                local v1 = reghdfe_V[`i', `j']
                local v2 = creghdfe_V[`i', `j']
                sigfigs `v1' `v2'
                local sf = r(sigfigs)
                if `sf' < `min_sf_V' {
                    local min_sf_V = `sf'
                    local min_sf_V_i = `i'
                    local min_sf_V_j = `j'
                }
            }
        }

        if `min_sf_V' < `minsf' {
            local has_failure = 1
            local sf_fmt : display %4.1f `min_sf_V'
            local all_diffs "`all_diffs' e(V)[`min_sf_V_i',`min_sf_V_j']:sigfigs=`sf_fmt'"
        }
    }

    * Report result
    if `has_failure' == 0 {
        test_pass "`testname'"
    }
    else {
        * Trim leading space from all_diffs
        local all_diffs = trim("`all_diffs'")
        test_fail "`testname'" "`all_diffs'"
    }
end

/*******************************************************************************
 * assert_same_reghdfe_opts - Compare creghdfe (with extra options) vs reghdfe
 *
 * Thin wrapper for comparing reghdfe output against creghdfe with options
 * that reghdfe doesn't support (tolerance, iterate). Runs reghdfe first,
 * then creghdfe with the extra options, and compares e() results.
 *
 * Syntax: assert_same_reghdfe_opts varlist, absorb(varlist) creghdfe_opts(string) testname(string) [vce(string) minsf(real)]
 ******************************************************************************/
capture program drop assert_same_reghdfe_opts
program define assert_same_reghdfe_opts
    syntax varlist(min=2 fv) [aw fw pw] [if] [in], Absorb(varlist) creghdfe_opts(string) testname(string) [vce(string) minsf(real 7)]

    gettoken depvar indepvars : varlist

    * Build weight string
    local wtexp ""
    if "`weight'" != "" local wtexp "[`weight'`exp']"

    * Build vce option
    local vceopt ""
    if "`vce'" != "" local vceopt "vce(`vce')"

    * Run reghdfe (reference)
    quietly reghdfe `depvar' `indepvars' `wtexp' `if' `in', absorb(`absorb') `vceopt'
    local reghdfe_N = e(N)
    local reghdfe_df_r = e(df_r)
    matrix reghdfe_b = e(b)
    matrix reghdfe_V = e(V)
    foreach scalar in r2 rss F rmse {
        local reghdfe_`scalar' = e(`scalar')
    }

    * Run creghdfe with extra options
    ereturn clear
    quietly creghdfe `depvar' `indepvars' `wtexp' `if' `in', absorb(`absorb') `vceopt' `creghdfe_opts'
    local creghdfe_N = e(N)
    local creghdfe_df_r = e(df_r)
    matrix creghdfe_b = e(b)
    matrix creghdfe_V = e(V)
    foreach scalar in r2 rss F rmse {
        local creghdfe_`scalar' = e(`scalar')
    }

    * Compare results
    local all_diffs ""
    local has_failure = 0
    if `reghdfe_N' != `creghdfe_N' {
        local has_failure = 1
        local all_diffs "`all_diffs' e(N):`reghdfe_N'!=`creghdfe_N'"
    }
    if `reghdfe_df_r' != `creghdfe_df_r' {
        local has_failure = 1
        local all_diffs "`all_diffs' e(df_r):`reghdfe_df_r'!=`creghdfe_df_r'"
    }
    foreach scalar in r2 rss F rmse {
        sigfigs `reghdfe_`scalar'' `creghdfe_`scalar''
        if r(sigfigs) < `minsf' {
            local has_failure = 1
            local sf_fmt : display %4.1f r(sigfigs)
            local all_diffs "`all_diffs' e(`scalar'):sigfigs=`sf_fmt'"
        }
    }
    matrix_min_sigfigs reghdfe_b creghdfe_b
    if r(min_sigfigs) < `minsf' {
        local has_failure = 1
        local sf_fmt : display %4.1f r(min_sigfigs)
        local all_diffs "`all_diffs' e(b):sigfigs=`sf_fmt'"
    }
    matrix_min_sigfigs reghdfe_V creghdfe_V
    if r(min_sigfigs) < `minsf' {
        local has_failure = 1
        local sf_fmt : display %4.1f r(min_sigfigs)
        local all_diffs "`all_diffs' e(V):sigfigs=`sf_fmt'"
    }
    if `has_failure' == 0 {
        test_pass "`testname'"
    }
    else {
        test_fail "`testname'" "`=trim("`all_diffs'")'"
    }
end

/*******************************************************************************
 * assert_same_reghdfe_dof - Compare absorbed degrees of freedom, creghdfe vs reghdfe
 *
 * Runs both commands with the same absorb(), vce() and dofadjustments() and
 * requires e(N), e(df_a), e(df_a_nested) and e(df_r) to be equal, and
 * e(rmse), e(r2_a), e(F), e(b) and e(V), which all carry the count, to agree
 * to minsf significant figures.
 *
 * Syntax: assert_same_reghdfe_dof varlist, absorb(varlist) [vce(string)
 *             dofadjustments(string) minsf(real) extra(string)]
 *
 * extra() holds further options given to both commands.
 ******************************************************************************/
capture program drop assert_same_reghdfe_dof
program define assert_same_reghdfe_dof
    syntax varlist(min=2), Absorb(varlist) [vce(string) DOFadjustments(string) minsf(real 7) ///
        extra(string)]

    local opts "absorb(`absorb')"
    if "`vce'" != "" local opts "`opts' vce(`vce')"
    if "`dofadjustments'" != "" local opts "`opts' dofadjustments(`dofadjustments')"
    if "`extra'" != "" local opts "`opts' `extra'"
    local testname "df_a: `opts'"

    foreach cmd in reghdfe creghdfe {
        ereturn clear
        capture quietly `cmd' `varlist', `opts'
        if _rc {
            test_fail "`testname'" "`cmd' returned error `=_rc'"
            exit
        }
        matrix `cmd'_b = e(b)
        matrix `cmd'_V = e(V)
        foreach scalar in N df_a df_a_nested df_r rmse r2_a F {
            local `cmd'_`scalar' = e(`scalar')
        }
    }

    local all_diffs ""
    foreach scalar in N df_a df_a_nested df_r {
        if `reghdfe_`scalar'' != `creghdfe_`scalar'' {
            local all_diffs "`all_diffs' e(`scalar'):`reghdfe_`scalar''!=`creghdfe_`scalar''"
        }
    }
    foreach scalar in rmse r2_a F {
        sigfigs `reghdfe_`scalar'' `creghdfe_`scalar''
        if r(sigfigs) < `minsf' {
            local sf_fmt : display %4.1f r(sigfigs)
            local all_diffs "`all_diffs' e(`scalar'):sigfigs=`sf_fmt'"
        }
    }
    foreach matrix in b V {
        matrix_min_sigfigs reghdfe_`matrix' creghdfe_`matrix'
        if r(min_sigfigs) < `minsf' {
            local sf_fmt : display %4.1f r(min_sigfigs)
            local all_diffs "`all_diffs' e(`matrix'):sigfigs=`sf_fmt'"
        }
    }
    if "`all_diffs'" == "" {
        test_pass "`testname'"
    }
    else {
        test_fail "`testname'" "`=trim("`all_diffs'")'"
    }
end

/*******************************************************************************
 * assert_same_qreg - Compare cqreg vs qreg
 *
 * Comprehensively compares all e() scalars, vectors, and matrices:
 *   - e(N), e(df_r) - counts and degrees of freedom
 *   - e(q) - quantile
 *   - e(sum_adev) - sum of absolute deviations
 *   - e(sum_rdev) - sum of raw deviations
 *   - e(q_v), e(f_r) - quantile variance and pseudo F df
 *   - e(convcode) - convergence code
 *   - e(b) - coefficient vector
 *   - e(V) - variance-covariance matrix
 *
 * All comparisons use significant figures (default 7 sigfigs).
 *
 * Syntax: assert_same_qreg depvar indepvars [, quantile(real) options]
 ******************************************************************************/
capture program drop assert_same_qreg
program define assert_same_qreg
    syntax varlist(min=2 fv) [if] [in], [Quantile(real 0.5) vce(string) testname(string) minsf(real 7) DENmethod(string) BWmethod(string)]

    gettoken depvar indepvars : varlist

    if "`testname'" == "" local testname "qreg `depvar' `indepvars', q(`quantile')"

    * Build vce option
    local vceopt ""
    if "`vce'" != "" local vceopt "vce(`vce')"

    local densityopts "`denmethod' `bwmethod'"
    local nativevce "`vceopt'"
    local ctoolsopts ""
    if "`denmethod'" != "" local ctoolsopts "denmethod(`denmethod')"
    if "`bwmethod'" != "" local ctoolsopts "`ctoolsopts' bwmethod(`bwmethod')"
    if strtrim("`densityopts'") != "" {
        local basevce "`vce'"
        if "`basevce'" == "" local basevce "iid"
        local nativevce "vce(`basevce', `densityopts')"
    }
    preserve

    * Run qreg (quietly)
    capture quietly qreg `depvar' `indepvars' `if' `in', quantile(`quantile') `nativevce'
    local qreg_rc = _rc

    if `qreg_rc' != 0 {
        restore
        test_fail "`testname'" "qreg returned error `qreg_rc'"
        exit
    }

    * Store qreg results - matrices
    matrix qreg_b = e(b)
    matrix qreg_V = e(V)

    * Store qreg results - scalars
    local qreg_N = e(N)
    local qreg_df_r = e(df_r)
    local qreg_q = e(q)
    local qreg_sum_adev = e(sum_adev)
    local qreg_sum_rdev = e(sum_rdev)
    local qreg_q_v = e(q_v)
    local qreg_f_r = e(f_r)
    local qreg_convcode = e(convcode)

    * Run cqreg (quietly)
    ereturn clear
    capture quietly cqreg `depvar' `indepvars' `if' `in', quantile(`quantile') `vceopt' `ctoolsopts'
    local cqreg_rc = _rc

    if `cqreg_rc' != 0 {
        restore
        test_fail "`testname'" "cqreg returned error `cqreg_rc'"
        exit
    }

    * Store cqreg results - matrices
    matrix cqreg_b = e(b)
    matrix cqreg_V = e(V)

    * Store cqreg results - scalars
    local cqreg_N = e(N)
    local cqreg_df_r = e(df_r)
    local cqreg_q = e(q)
    local cqreg_sum_adev = e(sum_adev)
    local cqreg_sum_rdev = e(sum_rdev)
    local cqreg_q_v = e(q_v)
    local cqreg_f_r = e(f_r)
    local cqreg_convcode = e(convcode)

    restore

    * Track all differences found
    local all_diffs ""
    local has_failure = 0

    * Compare N (must match exactly)
    if `qreg_N' != `cqreg_N' {
        local has_failure = 1
        local all_diffs "`all_diffs' e(N):`qreg_N'!=`cqreg_N'"
    }

    * Compare integer scalars (must match exactly)
    foreach scalar in df_r convcode {
        local val1 = `qreg_`scalar''
        local val2 = `cqreg_`scalar''
        * Only compare if both are non-missing
        if !missing(`val1') & !missing(`val2') {
            if `val1' != `val2' {
                local has_failure = 1
                local all_diffs "`all_diffs' e(`scalar'):`val1'!=`val2'"
            }
        }
        else if !missing(`val1') & missing(`val2') {
            local has_failure = 1
            local all_diffs "`all_diffs' e(`scalar'):missing_in_cqreg"
        }
    }

    * Compare continuous scalars using significant figures
    foreach scalar in q sum_adev sum_rdev q_v f_r {
        local val1 = `qreg_`scalar''
        local val2 = `cqreg_`scalar''
        * Only compare if both are non-missing
        if !missing(`val1') & !missing(`val2') {
            sigfigs `val1' `val2'
            local sf = r(sigfigs)
            if `sf' < `minsf' {
                local has_failure = 1
                local sf_fmt : display %4.1f `sf'
                local all_diffs "`all_diffs' e(`scalar'):sigfigs=`sf_fmt'"
            }
        }
        else if !missing(`val1') & missing(`val2') {
            local has_failure = 1
            local all_diffs "`all_diffs' e(`scalar'):missing_in_cqreg"
        }
        else if missing(`val1') & !missing(`val2') {
            local has_failure = 1
            local all_diffs "`all_diffs' e(`scalar'):missing_in_qreg"
        }
    }

    * Compare coefficients e(b) using significant figures
    * First check dimensions match
    local qreg_cols = colsof(qreg_b)
    local cqreg_cols = colsof(cqreg_b)

    if `qreg_cols' != `cqreg_cols' {
        local has_failure = 1
        local all_diffs "`all_diffs' e(b):dim_mismatch(`qreg_cols'!=`cqreg_cols')"
    }
    else {
        local cols = colsof(qreg_b)
        local min_sf_b = 15
        local min_sf_b_idx = 0
        forvalues j = 1/`cols' {
            local v1 = qreg_b[1, `j']
            local v2 = cqreg_b[1, `j']
            sigfigs `v1' `v2'
            local sf = r(sigfigs)
            if `sf' < `min_sf_b' {
                local min_sf_b = `sf'
                local min_sf_b_idx = `j'
            }
        }

        if `min_sf_b' < `minsf' {
            local has_failure = 1
            local coefname : colnames qreg_b
            local badcoef : word `min_sf_b_idx' of `coefname'
            local sf_fmt : display %4.1f `min_sf_b'
            local all_diffs "`all_diffs' e(b)[`badcoef']:sigfigs=`sf_fmt'"
        }
    }

    * Compare VCE e(V) using significant figures
    * First check dimensions match (already checked via e(b) above)
    local qreg_Vrows = rowsof(qreg_V)
    local cqreg_Vrows = rowsof(cqreg_V)

    if `qreg_Vrows' != `cqreg_Vrows' | colsof(qreg_V) != colsof(cqreg_V) {
        local has_failure = 1
        local all_diffs "`all_diffs' e(V):dim_mismatch"
    }
    else {
        local rows = rowsof(qreg_V)
        local cols = colsof(qreg_V)
        local min_sf_V = 15
        local min_sf_V_i = 0
        local min_sf_V_j = 0
        forvalues i = 1/`rows' {
            forvalues j = 1/`cols' {
                local v1 = qreg_V[`i', `j']
                local v2 = cqreg_V[`i', `j']
                * Orthogonal regressors can have covariance zero up to
                * roundoff. Scale that bound by SE_i*SE_j, never raw units.
                local covscale = sqrt(qreg_V[`i',`i'])*sqrt(qreg_V[`j',`j'])
                if `i' != `j' sigfigs_cancellation `v1' `v2' `covscale'
                else sigfigs `v1' `v2'
                local sf = r(sigfigs)
                if `sf' < `min_sf_V' {
                    local min_sf_V = `sf'
                    local min_sf_V_i = `i'
                    local min_sf_V_j = `j'
                }
            }
        }

        if `min_sf_V' < `minsf' {
            local has_failure = 1
            local sf_fmt : display %4.1f `min_sf_V'
            local all_diffs "`all_diffs' e(V)[`min_sf_V_i',`min_sf_V_j']:sigfigs=`sf_fmt'"
        }
    }

    * Report result
    if `has_failure' == 0 {
        test_pass "`testname'"
    }
    else {
        * Trim leading space from all_diffs
        local all_diffs = trim("`all_diffs'")
        test_fail "`testname'" "`all_diffs'"
    }
end

/*******************************************************************************
 * assert_same_psmatch2 - Compare cpsmatch vs psmatch2
 *
 * Comprehensively compares propensity score matching results:
 *   - r(att) - ATT from psmatch2
 *   - r(att_se), r(att_t) - psmatch2 r(seatt) and its implied t-statistic
 *   - _pscore variable - propensity scores (must match)
 *   - Sample sizes computed from _treated/_support variables
 *
 * All continuous comparisons use significant figures (default 7 sigfigs).
 *
 * NOTE: psmatch2 does not return sample counts in r(), so we compute them
 * from the generated variables (_treated, _support) for comparison.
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

    * Build common options for both commands
    local opts ""
    if "`outcome'" != "" local opts "`opts' outcome(`outcome')"
    if "`pscore'" != "" local opts "`opts' pscore(`pscore')"
    if "`logit'" != "" local opts "`opts' logit"
    if "`probit'" != "" local opts "`opts' probit"
    if `neighbor' != 1 local opts "`opts' neighbor(`neighbor')"
    if `caliper' != 0 local opts "`opts' caliper(`caliper')"
    if "`radius'" != "" local opts "`opts' radius"
    if "`kernel'" != "" local opts "`opts' kernel"
    if "`kerneltype'" != "" local opts "`opts' kerneltype(`kerneltype')"
    if `bwidth' != 0.06 local opts "`opts' bwidth(`bwidth')"
    if "`common'" != "" local opts "`opts' common"
    if "`noreplacement'" != "" local opts "`opts' noreplacement"
    if "`ties'" != "" local opts "`opts' ties"
    if "`descending'" != "" local opts "`opts' descending"

    preserve

    * Run psmatch2 (quietly)
    capture quietly psmatch2 `depvar' `covars' `if' `in', `opts'
    local psmatch2_rc = _rc

    if `psmatch2_rc' != 0 {
        restore
        test_fail "`testname'" "psmatch2 returned error `psmatch2_rc'"
        exit
    }

    * Store psmatch2 ATT results (these are what psmatch2 returns)
    local psmatch2_att = r(att)
    local psmatch2_att_se = r(seatt)

    * Compute sample counts from psmatch2 variables
    quietly count if _treated == 1 & _support == 1
    local psmatch2_n_treated = r(N)
    quietly count if _treated == 0 & _support == 1
    local psmatch2_n_controls = r(N)
    quietly count if _weight != . & _weight > 0 & _treated == 1
    local psmatch2_n_matched = r(N)

    * Store psmatch2 propensity scores, support, and weight
    tempvar pscore_psm2 support_psm2 weight_psm2 treated_psm2
    quietly gen double `pscore_psm2' = _pscore
    quietly gen byte `support_psm2' = _support
    quietly gen double `weight_psm2' = _weight
    quietly gen byte `treated_psm2' = _treated

    * Drop psmatch2-created variables before running cpsmatch
    capture drop _pscore _weight _treated _support _nn _id _n1 _pdif

    * Run cpsmatch (quietly)
    capture quietly cpsmatch `depvar' `covars' `if' `in', `opts'
    local cpsmatch_rc = _rc

    if `cpsmatch_rc' != 0 {
        restore
        test_fail "`testname'" "cpsmatch returned error `cpsmatch_rc'"
        exit
    }

    * Store cpsmatch results
    local cpsmatch_att = r(att)
    local cpsmatch_att_se = r(att_se)
    local cpsmatch_att_t = r(att_t)

    * Compute comparable sample counts from cpsmatch's generated variables
    * (r(n_treated) counts ALL treated including off-support, so use _treated/_support)
    quietly count if _treated == 1 & _support == 1
    local cpsmatch_n_treated = r(N)
    quietly count if _treated == 0 & _support == 1
    local cpsmatch_n_controls = r(N)

    * Track all differences found
    local all_diffs ""
    local has_failure = 0

    * Compare sample sizes on support (must match exactly)
    if `psmatch2_n_treated' != `cpsmatch_n_treated' {
        local has_failure = 1
        local all_diffs "`all_diffs' n_treated_on_support:`psmatch2_n_treated'!=`cpsmatch_n_treated'"
    }

    if `psmatch2_n_controls' != `cpsmatch_n_controls' {
        local has_failure = 1
        local all_diffs "`all_diffs' n_controls_on_support:`psmatch2_n_controls'!=`cpsmatch_n_controls'"
    }

    * Compare ATT using significant figures (if outcome specified)
    if "`outcome'" != "" {
        if !missing(`psmatch2_att') & !missing(`cpsmatch_att') {
            sigfigs `psmatch2_att' `cpsmatch_att'
            local sf = r(sigfigs)
            if `sf' < `minsf' {
                local has_failure = 1
                local sf_fmt : display %4.1f `sf'
                local all_diffs "`all_diffs' att:sigfigs=`sf_fmt'"
            }
        }
        else if !missing(`psmatch2_att') & missing(`cpsmatch_att') {
            local has_failure = 1
            local all_diffs "`all_diffs' att:missing_in_cpsmatch"
        }

        assert_psmatch_inference `cpsmatch_att_se' `cpsmatch_att_t' ///
            `psmatch2_att_se' `psmatch2_att' `minsf' "`testname'"
    }

    * Compare every score, including small probabilities and missingness.
    * An absolute 1e-7 prefilter hid large relative errors near zero and
    * summarize silently omitted missing candidate scores.
    local failures_before = $TESTS_FAILED
    assert_var_equal _pscore `pscore_psm2' `minsf' "`testname' propensity scores"
    if $TESTS_FAILED > `failures_before' local has_failure = 1

    quietly count if _treated != `treated_psm2'
    if r(N) {
        local has_failure = 1
        local all_diffs "`all_diffs' _treated differs"
    }

    * Compare _support variable (exact match)
    quietly count if _support != `support_psm2'
    local support_diff = r(N)
    if `support_diff' > 0 {
        local has_failure = 1
        local all_diffs "`all_diffs' _support:`support_diff'_differ"
    }

    * Both commands must actually assign unit weight to on-support treated
    * rows, rather than assuming the candidate does so.
    quietly count if `treated_psm2' == 1 & `support_psm2' == 1 & _weight != `weight_psm2'
    if r(N) {
        local has_failure = 1
        local all_diffs "`all_diffs' _weight(treated) differs"
    }
    quietly count if `treated_psm2' == 0 & `support_psm2' == 1 & ///
        (missing(_weight) | missing(`weight_psm2')) & _weight != `weight_psm2'
    if r(N) {
        local has_failure = 1
        local all_diffs "`all_diffs' _weight(ctrl) missingness differs"
    }
    * Compare _weight for control observations on support.
    * For controls, _weight represents match frequency.
    quietly count if `treated_psm2' == 0 & `support_psm2' == 1 & !missing(`weight_psm2')
    local n_ctrl_compare = r(N)
    if `n_ctrl_compare' > 0 {
        tempvar wt_sf_var
        quietly gen double `wt_sf_var' = 15 if `treated_psm2' == 0 & `support_psm2' == 1 & _weight == `weight_psm2'
        quietly replace `wt_sf_var' = -log10(abs(_weight - `weight_psm2') / max(abs(_weight), abs(`weight_psm2'), 1e-300)) ///
            if `treated_psm2' == 0 & `support_psm2' == 1 & `wt_sf_var' == .
        quietly replace `wt_sf_var' = 0 if `wt_sf_var' < 0
        quietly replace `wt_sf_var' = 15 if `wt_sf_var' > 15 & !missing(`wt_sf_var')
        quietly replace `wt_sf_var' = 0 if missing(`wt_sf_var')
        quietly sum `wt_sf_var' if `treated_psm2' == 0 & `support_psm2' == 1 & !missing(`weight_psm2')
        local min_wt_sf = r(min)
        if `min_wt_sf' < `minsf' {
            local has_failure = 1
            local sf_fmt : display %4.1f `min_wt_sf'
            local all_diffs "`all_diffs' _weight(ctrl):sigfigs=`sf_fmt'"
        }
    }

    restore

    * Report result
    if `has_failure' == 0 {
        test_pass "`testname'"
    }
    else {
        * Trim leading space from all_diffs
        local all_diffs = trim("`all_diffs'")
        test_fail "`testname'" "`all_diffs'"
    }
end

/*******************************************************************************
 * assert_same_ivreghdfe - Compare civreghdfe vs ivreghdfe
 *
 * Comprehensively compares all e() scalars, vectors, and matrices:
 *   - e(N), e(df_r), e(df_m), e(rank) - counts and degrees of freedom
 *   - e(r2), e(r2_a) - R-squared values
 *   - e(rss), e(mss) - sum of squares
 *   - e(F) - F-statistic
 *   - e(rmse) - root mean squared error
 *   - e(N_clust) - number of clusters (if clustering)
 *   - e(idstat), e(idp) - underidentification test statistic and p-value
 *   - e(widstat) - weak identification (Kleibergen-Paap) statistic
 *   - e(sargan), e(sarganp) - overidentification test (if applicable)
 *   - Diagnostic tests: orthog (C-stat), endogtest, redundant
 *   - First-stage stats: partial_r2 (via ffirst)
 *   - e(b) - coefficient vector (with dimension check)
 *   - e(V) - variance-covariance matrix (with dimension check)
 *
 * All comparisons use significant figures (default 7 sigfigs).
 *
 * Syntax: assert_same_ivreghdfe spec [weight] [if] [in], absorb(varlist) [options]
 ******************************************************************************/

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

    * Build weight string
    local wtexp ""
    if "`weight'" != "" local wtexp "[`weight'`exp']"

    * Build vce option
    local vceopt ""
    if "`vce'" != "" local vceopt "vce(`vce')"

    * Build estimation display options
    local dispopts ""
    if "`first'" != "" local dispopts "`dispopts' first"
    if "`ffirst'" != "" local dispopts "`dispopts' ffirst"
    if "`small'" != "" local dispopts "`dispopts' small"
    if "`noid'" != "" local dispopts "`dispopts' noid"

    * Build diagnostic test options
    local diagopts ""
    if "`orthog'" != "" local diagopts "`diagopts' orthog(`orthog')"
    if "`endogtest'" != "" local diagopts "`diagopts' endogtest(`endogtest')"
    if "`redundant'" != "" local diagopts "`diagopts' redundant(`redundant')"

    * Build FWL/partial options
    local fwlopts ""
    if "`partial'" != "" local fwlopts "`fwlopts' partial(`partial')"
    if "`fwl'" != "" local fwlopts "`fwlopts' fwl(`fwl')"

    * Build solver options
    local solveropts ""
    if "`tolerance'" != "" local solveropts "`solveropts' tolerance(`tolerance')"
    if "`maxiter'" != "" local solveropts "`solveropts' maxiter(`maxiter')"

    * Build estimator options
    local estopts ""
    if "`liml'" != "" local estopts "`estopts' liml"
    if `fuller' != 0 local estopts "`estopts' fuller(`fuller')"
    if `kclass' != 0 local estopts "`estopts' kclass(`kclass')"
    if "`gmm2s'" != "" local estopts "`estopts' gmm2s"
    if "`cue'" != "" local estopts "`estopts' cue"
    if "`coviv'" != "" local estopts "`estopts' coviv"

    * Build HAC options
    * Note: civreghdfe implements robust HAC (heteroskedasticity + autocorrelation consistent)
    * so we add 'robust' to ivreghdfe when kernel or bw is specified to ensure matching VCE
    * But don't add robust if vce already contains "robust" to avoid duplicate specification
    local hacopts ""
    local hac_robust = 0
    if `bw' != 0 {
        local hacopts "`hacopts' bw(`bw')"
        local hac_robust = 1
    }
    if "`kernel'" != "" {
        local hacopts "`hacopts' kernel(`kernel')"
        local hac_robust = 1
    }
    * Add robust for HAC to match civreghdfe's robust HAC implementation
    * Only add if vce doesn't already contain robust
    local vce_has_robust = regexm("`vce'", "robust")
    if `hac_robust' & `dkraay' == 0 & "`kiefer'" == "" & !`vce_has_robust' {
        local hacopts "`hacopts' robust"
    }
    if `dkraay' != 0 local hacopts "`hacopts' dkraay(`dkraay')"
    if "`kiefer'" != "" local hacopts "`hacopts' kiefer"

    * Build b0 option (if specified)
    local b0opt ""
    if "`b0'" != "" local b0opt "b0(`b0')"

    preserve

    * Run ivreghdfe (quietly)
    capture quietly ivreghdfe `spec' `wtexp' `if' `in', absorb(`absorb') `vceopt' `dispopts' `diagopts' `fwlopts' `solveropts' `estopts' `hacopts' `b0opt'
    local ivreghdfe_rc = _rc

    if `ivreghdfe_rc' != 0 {
        restore
        test_fail "`testname'" "ivreghdfe returned error `ivreghdfe_rc'"
        exit
    }

    * Store ivreghdfe results - matrices
    matrix ivreghdfe_b = e(b)
    matrix ivreghdfe_V = e(V)

    * Store ivreghdfe results - scalars (capture for optional values)
    local ivreghdfe_N = e(N)
    local ivreghdfe_df_r = e(df_r)
    local ivreghdfe_df_m = e(df_m)
    local ivreghdfe_r2 = e(r2)
    local ivreghdfe_r2_a = e(r2_a)
    local ivreghdfe_rss = e(rss)
    local ivreghdfe_mss = e(mss)
    local ivreghdfe_F = e(F)
    local ivreghdfe_rmse = e(rmse)
    local ivreghdfe_rank = e(rank)
    local ivreghdfe_N_clust = e(N_clust)
    local ivreghdfe_idstat = e(idstat)
    local ivreghdfe_idp = e(idp)
    local ivreghdfe_widstat = e(widstat)
    local ivreghdfe_sargan = e(sargan)
    local ivreghdfe_sarganp = e(sarganp)
    local ivreghdfe_N_hdfe = e(N_hdfe)

    * Store diagnostic test results (ivreghdfe naming conventions)
    local ivreghdfe_cstat = e(cstat)
    local ivreghdfe_cstatp = e(cstatp)
    local ivreghdfe_cstatdf = e(cstatdf)
    local ivreghdfe_estat = e(estat)
    local ivreghdfe_estatp = e(estatp)
    local ivreghdfe_estatdf = e(estatdf)
    local ivreghdfe_redstat = e(redstat)
    local ivreghdfe_redp = e(redp)
    local ivreghdfe_reddf = e(reddf)

    * Store ffirst partial R² values (up to 10 endogenous vars)
    forvalues k = 1/10 {
        local ivreghdfe_partial_r2_`k' = e(partial_r2_`k')
    }

    * Run civreghdfe (quietly)
    ereturn clear
    capture quietly civreghdfe `spec' `wtexp' `if' `in', absorb(`absorb') `vceopt' `dispopts' `diagopts' `fwlopts' `solveropts' `estopts' `hacopts' `b0opt'
    local civreghdfe_rc = _rc

    if `civreghdfe_rc' != 0 {
        restore
        test_fail "`testname'" "civreghdfe returned error `civreghdfe_rc'"
        exit
    }

    * Store civreghdfe results - matrices
    matrix civreghdfe_b = e(b)
    matrix civreghdfe_V = e(V)

    * Store civreghdfe results - scalars
    local civreghdfe_N = e(N)
    local civreghdfe_df_r = e(df_r)
    local civreghdfe_df_m = e(df_m)
    local civreghdfe_r2 = e(r2)
    local civreghdfe_r2_a = e(r2_a)
    local civreghdfe_rss = e(rss)
    local civreghdfe_mss = e(mss)
    local civreghdfe_F = e(F)
    local civreghdfe_rmse = e(rmse)
    local civreghdfe_rank = e(rank)
    local civreghdfe_N_clust = e(N_clust)
    local civreghdfe_idstat = e(idstat)
    local civreghdfe_idp = e(idp)
    local civreghdfe_widstat = e(widstat)
    local civreghdfe_sargan = e(sargan)
    local civreghdfe_sarganp = e(sarganp)
    local civreghdfe_N_hdfe = e(N_hdfe)

    * Store diagnostic test results (civreghdfe naming conventions)
    local civreghdfe_cstat = e(cstat)
    local civreghdfe_cstat_p = e(cstat_p)
    local civreghdfe_cstat_df = e(cstat_df)
    local civreghdfe_endogtest = e(endogtest)
    local civreghdfe_endogtest_p = e(endogtest_p)
    local civreghdfe_endogtest_df = e(endogtest_df)
    local civreghdfe_redund = e(redund)
    local civreghdfe_redund_p = e(redund_p)
    local civreghdfe_redund_df = e(redund_df)

    * Store ffirst partial R² values
    forvalues k = 1/10 {
        local civreghdfe_partial_r2_`k' = e(partial_r2_`k')
    }

    restore

    * Track all differences found
    local all_diffs ""
    local has_failure = 0

    * Compare N (must match exactly)
    if `ivreghdfe_N' != `civreghdfe_N' {
        local has_failure = 1
        local all_diffs "`all_diffs' e(N):`ivreghdfe_N'!=`civreghdfe_N'"
    }

    * Compare integer scalars (must match exactly)
    foreach scalar in df_r df_m rank N_clust N_hdfe {
        local val1 = `ivreghdfe_`scalar''
        local val2 = `civreghdfe_`scalar''
        * Only compare if both are non-missing
        if !missing(`val1') & !missing(`val2') {
            if `val1' != `val2' {
                local has_failure = 1
                local all_diffs "`all_diffs' e(`scalar'):`val1'!=`val2'"
            }
        }
        else if !missing(`val1') & missing(`val2') {
            local has_failure = 1
            local all_diffs "`all_diffs' e(`scalar'):missing_in_civreghdfe"
        }
    }

    * Compare continuous scalars using significant figures
    * Main estimation results
    foreach scalar in r2 r2_a rss mss F rmse {
        local val1 = `ivreghdfe_`scalar''
        local val2 = `civreghdfe_`scalar''
        * Only compare if both are non-missing
        if !missing(`val1') & !missing(`val2') {
            sigfigs `val1' `val2'
            local sf = r(sigfigs)
            if `sf' < `minsf' {
                local has_failure = 1
                local sf_fmt : display %4.1f `sf'
                local all_diffs "`all_diffs' e(`scalar'):sigfigs=`sf_fmt'"
            }
        }
        else if !missing(`val1') & missing(`val2') {
            local has_failure = 1
            local all_diffs "`all_diffs' e(`scalar'):missing_in_civreghdfe"
        }
    }

    * Diagnostic statistics: use significant figures
    foreach scalar in idstat idp widstat sargan sarganp {
        local val1 = `ivreghdfe_`scalar''
        local val2 = `civreghdfe_`scalar''
        * Only compare if both are non-missing
        if !missing(`val1') & !missing(`val2') {
            sigfigs `val1' `val2'
            local sf = r(sigfigs)
            if `sf' < `minsf' {
                local has_failure = 1
                local sf_fmt : display %4.1f `sf'
                local all_diffs "`all_diffs' e(`scalar'):sigfigs=`sf_fmt'"
            }
        }
        else if !missing(`val1') & missing(`val2') {
            local has_failure = 1
            local all_diffs "`all_diffs' e(`scalar'):missing_in_civreghdfe"
        }
    }

    * Compare orthog (C-statistic) diagnostic test results
    * ivreghdfe: e(cstat), e(cstatp), e(cstatdf)
    * civreghdfe: e(cstat), e(cstat_p), e(cstat_df)
    if "`orthog'" != "" {
        * cstat: same name in both
        if !missing(`ivreghdfe_cstat') & !missing(`civreghdfe_cstat') {
            sigfigs `ivreghdfe_cstat' `civreghdfe_cstat'
            local sf = r(sigfigs)
            if `sf' < `minsf' {
                local has_failure = 1
                local sf_fmt : display %4.1f `sf'
                local all_diffs "`all_diffs' e(cstat):sigfigs=`sf_fmt'"
            }
        }
        else if !missing(`ivreghdfe_cstat') & missing(`civreghdfe_cstat') {
            local has_failure = 1
            local all_diffs "`all_diffs' e(cstat):missing_in_civreghdfe"
        }
        * cstatp → cstat_p
        if !missing(`ivreghdfe_cstatp') & !missing(`civreghdfe_cstat_p') {
            sigfigs `ivreghdfe_cstatp' `civreghdfe_cstat_p'
            local sf = r(sigfigs)
            if `sf' < `minsf' {
                local has_failure = 1
                local sf_fmt : display %4.1f `sf'
                local all_diffs "`all_diffs' e(cstat_p):sigfigs=`sf_fmt'"
            }
        }
        else if !missing(`ivreghdfe_cstatp') & missing(`civreghdfe_cstat_p') {
            local has_failure = 1
            local all_diffs "`all_diffs' e(cstat_p):missing_in_civreghdfe"
        }
        * cstatdf → cstat_df (integer)
        if !missing(`ivreghdfe_cstatdf') & !missing(`civreghdfe_cstat_df') {
            if `ivreghdfe_cstatdf' != `civreghdfe_cstat_df' {
                local has_failure = 1
                local all_diffs "`all_diffs' e(cstat_df):`ivreghdfe_cstatdf'!=`civreghdfe_cstat_df'"
            }
        }
        else if !missing(`ivreghdfe_cstatdf') & missing(`civreghdfe_cstat_df') {
            local has_failure = 1
            local all_diffs "`all_diffs' e(cstat_df):missing_in_civreghdfe"
        }
    }

    * Compare endogtest diagnostic test results
    * ivreghdfe: e(estat), e(estatp), e(estatdf)
    * civreghdfe: e(endogtest), e(endogtest_p), e(endogtest_df)
    if "`endogtest'" != "" {
        * estat → endogtest
        if !missing(`ivreghdfe_estat') & !missing(`civreghdfe_endogtest') {
            sigfigs `ivreghdfe_estat' `civreghdfe_endogtest'
            local sf = r(sigfigs)
            if `sf' < `minsf' {
                local has_failure = 1
                local sf_fmt : display %4.1f `sf'
                local all_diffs "`all_diffs' e(endogtest):sigfigs=`sf_fmt'"
            }
        }
        else if !missing(`ivreghdfe_estat') & missing(`civreghdfe_endogtest') {
            local has_failure = 1
            local all_diffs "`all_diffs' e(endogtest):missing_in_civreghdfe"
        }
        * estatp → endogtest_p
        if !missing(`ivreghdfe_estatp') & !missing(`civreghdfe_endogtest_p') {
            sigfigs `ivreghdfe_estatp' `civreghdfe_endogtest_p'
            local sf = r(sigfigs)
            if `sf' < `minsf' {
                local has_failure = 1
                local sf_fmt : display %4.1f `sf'
                local all_diffs "`all_diffs' e(endogtest_p):sigfigs=`sf_fmt'"
            }
        }
        else if !missing(`ivreghdfe_estatp') & missing(`civreghdfe_endogtest_p') {
            local has_failure = 1
            local all_diffs "`all_diffs' e(endogtest_p):missing_in_civreghdfe"
        }
        * estatdf → endogtest_df (integer)
        if !missing(`ivreghdfe_estatdf') & !missing(`civreghdfe_endogtest_df') {
            if `ivreghdfe_estatdf' != `civreghdfe_endogtest_df' {
                local has_failure = 1
                local all_diffs "`all_diffs' e(endogtest_df):`ivreghdfe_estatdf'!=`civreghdfe_endogtest_df'"
            }
        }
        else if !missing(`ivreghdfe_estatdf') & missing(`civreghdfe_endogtest_df') {
            local has_failure = 1
            local all_diffs "`all_diffs' e(endogtest_df):missing_in_civreghdfe"
        }
    }

    * Compare redundant instrument test results
    * ivreghdfe: e(redstat), e(redp), e(reddf)
    * civreghdfe: e(redund), e(redund_p), e(redund_df)
    if "`redundant'" != "" {
        * redstat → redund
        if !missing(`ivreghdfe_redstat') & !missing(`civreghdfe_redund') {
            sigfigs `ivreghdfe_redstat' `civreghdfe_redund'
            local sf = r(sigfigs)
            if `sf' < `minsf' {
                local has_failure = 1
                local sf_fmt : display %4.1f `sf'
                local all_diffs "`all_diffs' e(redund):sigfigs=`sf_fmt'"
            }
        }
        else if !missing(`ivreghdfe_redstat') & missing(`civreghdfe_redund') {
            local has_failure = 1
            local all_diffs "`all_diffs' e(redund):missing_in_civreghdfe"
        }
        * redp → redund_p
        if !missing(`ivreghdfe_redp') & !missing(`civreghdfe_redund_p') {
            sigfigs `ivreghdfe_redp' `civreghdfe_redund_p'
            local sf = r(sigfigs)
            if `sf' < `minsf' {
                local has_failure = 1
                local sf_fmt : display %4.1f `sf'
                local all_diffs "`all_diffs' e(redund_p):sigfigs=`sf_fmt'"
            }
        }
        else if !missing(`ivreghdfe_redp') & missing(`civreghdfe_redund_p') {
            local has_failure = 1
            local all_diffs "`all_diffs' e(redund_p):missing_in_civreghdfe"
        }
        * reddf → redund_df (integer)
        if !missing(`ivreghdfe_reddf') & !missing(`civreghdfe_redund_df') {
            if `ivreghdfe_reddf' != `civreghdfe_redund_df' {
                local has_failure = 1
                local all_diffs "`all_diffs' e(redund_df):`ivreghdfe_reddf'!=`civreghdfe_redund_df'"
            }
        }
        else if !missing(`ivreghdfe_reddf') & missing(`civreghdfe_redund_df') {
            local has_failure = 1
            local all_diffs "`all_diffs' e(redund_df):missing_in_civreghdfe"
        }
    }

    * Compare ffirst partial R² values
    if "`ffirst'" != "" {
        forvalues k = 1/10 {
            local val1 = `ivreghdfe_partial_r2_`k''
            local val2 = `civreghdfe_partial_r2_`k''
            if !missing(`val1') & !missing(`val2') {
                sigfigs `val1' `val2'
                local sf = r(sigfigs)
                if `sf' < `minsf' {
                    local has_failure = 1
                    local sf_fmt : display %4.1f `sf'
                    local all_diffs "`all_diffs' e(partial_r2_`k'):sigfigs=`sf_fmt'"
                }
            }
            else if !missing(`val1') & missing(`val2') {
                local has_failure = 1
                local all_diffs "`all_diffs' e(partial_r2_`k'):missing_in_civreghdfe"
            }
        }
    }

    * Compare coefficients e(b) using significant figures
    * First check dimensions match
    local ivreghdfe_bcols = colsof(ivreghdfe_b)
    local civreghdfe_bcols = colsof(civreghdfe_b)

    if `ivreghdfe_bcols' != `civreghdfe_bcols' {
        local has_failure = 1
        local all_diffs "`all_diffs' e(b):dim_mismatch(`ivreghdfe_bcols'!=`civreghdfe_bcols')"
    }
    else {
        local cols = colsof(ivreghdfe_b)
        local min_sf_b = 15
        local min_sf_b_idx = 0
        forvalues j = 1/`cols' {
            local v1 = ivreghdfe_b[1, `j']
            local v2 = civreghdfe_b[1, `j']
            sigfigs `v1' `v2'
            local sf = r(sigfigs)
            if `sf' < `min_sf_b' {
                local min_sf_b = `sf'
                local min_sf_b_idx = `j'
            }
        }

        if `min_sf_b' < `minsf' {
            local has_failure = 1
            local coefname : colnames ivreghdfe_b
            local badcoef : word `min_sf_b_idx' of `coefname'
            local sf_fmt : display %4.1f `min_sf_b'
            local all_diffs "`all_diffs' e(b)[`badcoef']:sigfigs=`sf_fmt'"
        }
    }

    * Compare VCE e(V) using significant figures
    * First check dimensions match
    local ivreghdfe_Vrows = rowsof(ivreghdfe_V)
    local civreghdfe_Vrows = rowsof(civreghdfe_V)

    if `ivreghdfe_Vrows' != `civreghdfe_Vrows' {
        local has_failure = 1
        local all_diffs "`all_diffs' e(V):dim_mismatch(`ivreghdfe_Vrows'!=`civreghdfe_Vrows')"
    }
    else {
        local rows = rowsof(ivreghdfe_V)
        local cols = colsof(ivreghdfe_V)
        local min_sf_V = 15
        local min_sf_V_i = 0
        local min_sf_V_j = 0
        forvalues i = 1/`rows' {
            forvalues j = 1/`cols' {
                local v1 = ivreghdfe_V[`i', `j']
                local v2 = civreghdfe_V[`i', `j']
                sigfigs `v1' `v2'
                local sf = r(sigfigs)
                if `sf' < `min_sf_V' {
                    local min_sf_V = `sf'
                    local min_sf_V_i = `i'
                    local min_sf_V_j = `j'
                }
            }
        }

        if `min_sf_V' < `minsf' {
            local has_failure = 1
            local sf_fmt : display %4.1f `min_sf_V'
            local all_diffs "`all_diffs' e(V)[`min_sf_V_i',`min_sf_V_j']:sigfigs=`sf_fmt'"
        }
    }

    * Report result
    if `has_failure' == 0 {
        test_pass "`testname'"
    }
    else {
        * Trim leading space from all_diffs
        local all_diffs = trim("`all_diffs'")
        test_fail "`testname'" "`all_diffs'"
    }
end

/*******************************************************************************
 * assert_same_ppmlhdfe - Compare cppmlhdfe vs ppmlhdfe
 *
 * Runs ppmlhdfe and cppmlhdfe with the same options and compares e() results.
 * Compares: N, N_clust (exact), ll, r2_p (sigfigs), e(b), e(V) (sigfigs).
 * Handles _cons column: ppmlhdfe may include _cons in e(b) while cppmlhdfe
 * absorbs it; comparison uses cppmlhdfe's dimension.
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

    * Build weight string
    local wtexp ""
    if "`weight'" != "" local wtexp "[`weight'`exp']"

    * Build options
    local vceopt ""
    if "`vce'" != "" local vceopt "vce(`vce')"

    local expopt ""
    if "`exposure'" != "" local expopt "exposure(`exposure')"

    local offopt ""
    if "`offset'" != "" local offopt "offset(`offset')"

    preserve

    * Run ppmlhdfe
    capture quietly ppmlhdfe `depvar' `indepvars' `wtexp' `if' `in', absorb(`absorb') `vceopt' `expopt' `offopt' tolerance(`tolerance') `referenceopts'
    local ppml_rc = _rc

    if `ppml_rc' != 0 {
        restore
        test_fail "`testname'" "ppmlhdfe returned error `ppml_rc'"
        exit
    }

    tempvar reference_sample
    quietly generate byte `reference_sample' = e(sample)
    matrix ppml_b = e(b)
    matrix ppml_V = e(V)
    local ppml_N = e(N)
    local ppml_ll = e(ll)
    local ppml_r2_p = e(r2_p)
    local ppml_N_clust = e(N_clust)
    foreach s in N_full num_singletons num_separated {
        local ppml_`s' = e(`s')
    }

    * Run cppmlhdfe
    ereturn clear
    capture quietly cppmlhdfe `depvar' `indepvars' `wtexp' `if' `in', absorb(`absorb') `vceopt' `expopt' `offopt' tolerance(`tolerance')
    local cppml_rc = _rc

    if `cppml_rc' != 0 {
        restore
        test_fail "`testname'" "cppmlhdfe returned error `cppml_rc'"
        exit
    }

    matrix cppml_b = e(b)
    matrix cppml_V = e(V)
    local cppml_N = e(N)
    local cppml_ll = e(ll)
    local cppml_r2_p = e(r2_p)
    local cppml_N_clust = e(N_clust)
    foreach s in N_full num_singletons num_separated {
        local cppml_`s' = e(`s')
    }

    quietly count if `reference_sample' != e(sample)
    local sample_diff = r(N)
    restore

    * Track differences
    local all_diffs ""
    local has_failure = 0

    if `sample_diff' {
        local has_failure = 1
        local all_diffs "`all_diffs' e(sample):`sample_diff' different rows"
    }

    * Compare N (exact)
    if `ppml_N' != `cppml_N' {
        local has_failure = 1
        local all_diffs "`all_diffs' e(N):`ppml_N'!=`cppml_N'"
    }

    * Compare N_clust whenever the reference reports it
    foreach s in N_full num_singletons num_separated {
        if `ppml_`s'' != `cppml_`s'' {
            local has_failure = 1
            local all_diffs "`all_diffs' e(`s'):`ppml_`s''!=`cppml_`s''"
        }
    }
    if !missing(`ppml_N_clust') {
        if `ppml_N_clust' != `cppml_N_clust' {
            local has_failure = 1
            local all_diffs "`all_diffs' e(N_clust):`ppml_N_clust'!=`cppml_N_clust'"
        }
    }

    * Compare continuous scalars (ll, r2_p)
    foreach scalar in ll r2_p {
        local val1 = `ppml_`scalar''
        local val2 = `cppml_`scalar''
        if !missing(`val1') {
            * r2_p subtracts a likelihood ratio from one. Its numerical
            * zero has an absolute roundoff bound in these dimensionless units.
            if "`scalar'" == "r2_p" sigfigs_cancellation `val1' `val2' 1
            else sigfigs `val1' `val2'
            local sf = r(sigfigs)
            if `sf' < `minsf' {
                local has_failure = 1
                local sf_fmt : display %4.1f `sf'
                local all_diffs "`all_diffs' e(`scalar'):sigfigs=`sf_fmt'"
            }
        }
    }

    * Compare coefficients e(b)
    * Compare the full coefficient vector, including the constant.
    local cppml_bcols = colsof(cppml_b)
    local ppml_bcols = colsof(ppml_b)
    local ncmp = min(`cppml_bcols', `ppml_bcols')
    local pnames : colnames ppml_b
    local cnames : colnames cppml_b
    * Stata marks exact zero coefficients omitted; allow that label difference
    * while still comparing the corresponding coefficients and covariances.
    local pnames : subinstr local pnames "o." "", all
    local cnames : subinstr local cnames "o." "", all
    if "`pnames'" != "`cnames'" {
        local has_failure = 1
        local all_diffs "`all_diffs' coefficient names/dimensions differ"
    }

    local min_sf_b = 15
    local min_sf_b_idx = 0
    forvalues j = 1/`ncmp' {
        local v1 = ppml_b[1, `j']
        local v2 = cppml_b[1, `j']
        sigfigs `v1' `v2'
        local sf = r(sigfigs)
        if `sf' < `min_sf_b' {
            local min_sf_b = `sf'
            local min_sf_b_idx = `j'
        }
    }

    if `min_sf_b' < `minsf' {
        local has_failure = 1
        local sf_fmt : display %4.1f `min_sf_b'
        local all_diffs "`all_diffs' e(b)[`min_sf_b_idx']:sigfigs=`sf_fmt'"
    }

    * Compare reported standard errors explicitly (including omitted columns).
    local min_sf_se = 15
    forvalues j = 1/`ncmp' {
        local se1 = sqrt(ppml_V[`j',`j'])
        local se2 = sqrt(cppml_V[`j',`j'])
        sigfigs `se1' `se2'
        local min_sf_se = min(`min_sf_se', r(sigfigs))
    }
    if `min_sf_se' < `minsf' {
        local has_failure = 1
        local all_diffs "`all_diffs' SE:sigfigs=`min_sf_se'"
    }

    * Compare VCE e(V) - use cppml dimension
    local Vdim = `cppml_bcols'
    local ppml_Vrows = rowsof(ppml_V)

    if `Vdim' <= `ppml_Vrows' {
        local min_sf_V = 15
        local min_sf_V_i = 0
        local min_sf_V_j = 0
        forvalues i = 1/`Vdim' {
            forvalues j = 1/`Vdim' {
                local v1 = ppml_V[`i', `j']
                local v2 = cppml_V[`i', `j']
                sigfigs `v1' `v2'
                local sf = r(sigfigs)
                if `sf' < `min_sf_V' {
                    local min_sf_V = `sf'
                    local min_sf_V_i = `i'
                    local min_sf_V_j = `j'
                }
            }
        }

        if `min_sf_V' < `minsf' {
            local has_failure = 1
            local sf_fmt : display %4.1f `min_sf_V'
            local all_diffs "`all_diffs' e(V)[`min_sf_V_i',`min_sf_V_j']:sigfigs=`sf_fmt'"
        }
    }
    else {
        local has_failure = 1
        local all_diffs "`all_diffs' e(V):dim_mismatch(`ppml_Vrows'<`cppml_bcols')"
    }

    * Report
    if `has_failure' == 0 {
        test_pass "`testname'"
    }
    else {
        test_fail "`testname'" "`=trim("`all_diffs'")'"
    }
end
