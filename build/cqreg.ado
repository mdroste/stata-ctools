*! version 1.7.2 20261230 github.com/mdroste/stata-ctools
*! original: Stata's qreg (qreg.ado 4.4.2, May 8, 2020)
*! original: see help cqreg for details

* byable(recall) and the sw and mi properties as qreg declares them: by:,
* stepwise, nestreg and mi estimate accept cqreg
program define cqreg, eclass byable(recall) prop(sw mi)
    version 14.1

    * Let qreg parse the legacy weight grammar before modern syntax runs.
    * The explicit reference route also owns its starting values and trace.
    if _caller() < 13 | _N > 2147483647 | strpos(`"`macval(0)'"', "compat") {
        _parse comma call opts : 0
        local original : copy local 0
        local 0 `"`macval(opts)'"'
        syntax [, COMPAT(string) Verbose THReads(integer 0) *]
        if !inlist("`compat'", "", "qreg") | !inrange(`threads',0,256) error 198
        if _caller() < 13 | _N > 2147483647 | "`compat'" == "qreg" {
            if _by() {
                local refopts : copy local options
                if `"`macval(call)'"' == "" error 190
                * qreg runs outside the byable(recall) context.
                local 0 `"`macval(call)'"'
                syntax anything [if/] [in] [fw aw iw pw]
                if "`in'" != "" error 190
                local group `_byindex' == `=_byindex()'
                if `"`macval(if)'"' != "" local group `"(`macval(if)') & (`group')"'
                if "`weight'" != "" local wspec [`weight'`exp']
                local call `"`macval(anything)' if `macval(group)' `macval(wspec)'"'
                local options : copy local refopts
            }
            version `=_caller()': qreg `macval(call)', `macval(options)'
            exit
        }
        local 0 : copy local original
    }
    if replay() {
        if _by() error 190
        if "`e(cmd)'" != "cqreg" error 301
        syntax [, Level(cilevel) *]
        _get_diopts diopts, `options'
        _cqreg_display, level(`level') `diopts'
        exit
    }

    * Start wall clock timer (must be before any work for accurate rmsg match)
    quietly _ctools_clock __ct_lap99



    * Capture full command line before parsing
    local cmdline "cqreg `0'"

    syntax varlist(min=1 numeric fv) [if] [in] [fw iw pw], [Quantile(real 0.5) Absorb(varlist) ///
        VCE(string) DENmethod(string) BWmethod(string) Verbose TOLerance(real 1e-12) MAXiter(numlist integer max=1 >=1 <=2147483647) NOPReprocess(integer 0) THReads(integer 0) ///
        Level(cilevel) NOLOg LOg WLSiter(integer 1) ITERate(string) TRACE *]
    * qreg's display options; log and nolog show or hide the iteration log
    _get_diopts diopts, `options'
    * r() as the caller left it, held while the options are parsed (their
    * helpers are rclass): the if, in and weight expressions read it
    tempname __rhold
    _return hold `__rhold'

    * wlsiter() only applies to qreg's simplex start. Both iteration
    * limits below set the per-solve budget of the interior-point solver.
    if `wlsiter' < 1 {
        di as err "{p}{bf:wlsiter(`wlsiter')} must be a positive integer{p_end}"
        exit 198
    }
    if `"`iterate'"' != "" {
        capture confirm integer number `iterate'
        if _rc | !inrange(real(`"`iterate'"'), 1, 2147483647) {
            di as err "{p}{bf:iterate()} must be a positive integer up to 2147483647{p_end}"
            exit 198
        }
        if "`maxiter'" != "" & real("`maxiter'") != `iterate' {
            di as err "cqreg: iterate() and maxiter() specify different limits"
            exit 198
        }
        local maxiter `iterate'
    }
    if "`maxiter'" == "" local maxiter 200
    * Least-squares partialling is not valid for the quantile-loss objective.
    if "`absorb'" != "" {
        di as error "cqreg: absorb() is not supported; use explicit factor-variable indicators"
        exit 198
    }
    * nopreprocess(#): # > 0 turns off the preprocessing of large samples
    * (the plugin then solves every fit on all observations); 0, the
    * default, leaves it on. nopreprocess(-1) once selected an experimental
    * solver.
    if `nopreprocess' == -1 {
        di as error "cqreg: the experimental preprocessing solver, nopreprocess(-1), has been removed"
        exit 198
    }

    if `nopreprocess' < 0 | missing(`nopreprocess') {
        di as error "cqreg: nopreprocess() must be nonnegative"
        exit 198
    }
    if !inrange(`threads', 0, 256) {
        di as error "cqreg: threads() must be between 0 and 256"
        exit 198
    }
    if `tolerance' <= 0 | `tolerance' > 1 | missing(`tolerance') {
        di as error "cqreg: tolerance() must be greater than zero and at most one"
        exit 198
    }

    * Validate quantile; as in qreg, a value of 1 or more is a percentage
    if `quantile' >= 1 local quantile = `quantile' / 100
    if `quantile' <= 0 | `quantile' >= 1 {
        di as error "cqreg: quantile must be between 0 and 1 (or a percentage)"
        exit 198
    }

    * Parse VCE option
    local vcetype = 0   // 0=iid, 1=robust, 2=cluster
    local clustervar ""
    local clustervar_orig ""
    * qreg's vce([type] [, density bandwidth]) syntax. The density method and
    * bandwidth may instead be given in denmethod() and bwmethod().
    local vce_method
    local vce_kernel
    local vce_bw
    if `"`vce'"' != "" {
        _cqreg_vceparse `vce'
        local vce_kind `r(vce)'
        local clustervar `r(clustvar)'
        local vce_method `r(method)'
        local vce_kernel `r(kernel)'
        local vce_bw `r(bwidth)'
        local vce_type_given `vce_kind'
        if "`vce_kind'" == "" local vce_kind iid
        if "`vce_kind'" == "cluster" {
            local vcetype = 2
            if "`clustervar'" == "" {
                di as error "cqreg: cluster variable required with vce(cluster)"
                exit 198
            }
            local clustervar_orig "`clustervar'"
            confirm variable `clustervar', exact
        }
        else if "`vce_kind'" == "robust" {
            local vcetype = 1
        }
        else if "`vce_kind'" == "iid" {
            local vcetype = 0
        }
    }
    * An empty vce() type is the default (iid, robust with pweights), as in
    * qreg: the suboptions alone may be given
    if "`vce_type_given'" == "" local vce

    * Bandwidth and density methods, with qreg's names and abbreviations
    * (bofinger, hsheather, chamberlain; fitted, residual or residuals,
    * kernel[(kernel)]), from bwmethod() and denmethod() or from the vce()
    * suboptions. Given in both places, they must agree.
    local bw_name
    if `"`bwmethod'"' != "" {
        _cqreg_bwparse `bwmethod'
        local bw_name `r(bwidth)'
    }
    if "`vce_bw'" != "" {
        if "`bw_name'" != "" & "`bw_name'" != "`vce_bw'" {
            di as error "cqreg: bwmethod(`bwmethod') conflicts with the vce() bandwidth `vce_bw'"
            exit 198
        }
        local bw_name `vce_bw'
    }
    if "`bw_name'" == "" local bw_name hsheather
    local bwmethod_num = cond("`bw_name'" == "hsheather", 0, cond("`bw_name'" == "bofinger", 1, 2))

    local den_name
    local den_kernel
    if `"`denmethod'"' != "" {
        _cqreg_denparse `denmethod'
        local den_name `r(method)'
        local den_kernel `r(kernel)'
    }
    if "`vce_method'" != "" {
        if "`den_name'" != "" & ("`den_name'" != "`vce_method'" | "`den_kernel'" != "`vce_kernel'") {
            di as error "cqreg: denmethod(`denmethod') conflicts with the vce() density method `vce_method'"
            exit 198
        }
        local den_name `vce_method'
        local den_kernel `vce_kernel'
    }
    if "`den_name'" == "" local den_name fitted
    local denmethod_name `den_name'
    local kernel_name `den_kernel'
    local denmethod_num = cond("`den_name'" == "residual", 0, cond("`den_name'" == "fitted", 1, 2))

    * qreg defines the residual method only for the iid VCE
    if `denmethod_num' == 0 & `vcetype' != 0 {
        local __vce_name = cond(`vcetype' == 1, "robust", "cluster")
        di as error "cqreg: denmethod(residual) is invalid with vce(`__vce_name');"
        di as error "       the residual method may only be combined with vce(iid)"
        exit 184
    }

    * Weights as qreg: pweights imply vce(robust) and exclude vce(iid) and
    * the residual method (r(404)); the plugin fits pweights as iweights
    local wtype_num = 0
    if "`weight'" == "pweight" {
        if `"`vce'"' != "" & `vcetype' == 0 {
            di as error "cqreg: option vce(iid) is not possible with pweighted data;"
            di as error "       pweights imply robust"
            exit 404
        }
        if `denmethod_num' == 0 {
            di as error "cqreg: denmethod(residual) is not possible with pweighted data"
            exit 404
        }
        if `"`vce'"' == "" local vcetype = 1
    }
    if "`weight'" == "fweight" local wtype_num = 1
    else if "`weight'" != "" local wtype_num = 2

    * Note: q_v and sum_rdev are now computed in the C plugin for better performance

    * Load the platform-appropriate ctools plugin if not already loaded
    _ctools_load
    * Stata scopes plugin registrations to the calling ado program.
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    capture confirm number 0

    * Parse variable list
    gettoken depvar indepvars : varlist
    * As qreg, r(198) for a factor-variable outcome, with e() kept
    _fv_check_depvar `depvar'

    * The previous results are released before the sample is marked: posting
    * a new e(sample) while the old one is held costs a pass over the data
    * (about 150 ms at 10M rows). They stay when the command line may read
    * them (e( or _b[, _se[, _coef[ as a token), under by:, and whenever qreg
    * could still refuse the model, which keeps them: everything up to
    * qreg's estimation (the options above; marksample's r(111), r(198),
    * r(401), r(402); fvrevar's r(452); r(2000) and r(2001)). Without if,
    * three observations among the first 1,000 (or the in-range, up to 100,000)
    * must be in the sample by every rule marksample applies, and with a
    * weight variable or factor variables a plugin pass over the in-range
    * must find no negative weight, no noninteger fweight and no negative or
    * noninteger factor level. The weight must be one numeric variable and
    * the factor terms of forms _ctools_fvh_fvars reads. Refusals after the
    * release come from the fit (qreg clears e() on those too), and cqreg's
    * own r(402) on a negative iweight (qreg fits those), which the plugin
    * pass prevents.
    local __clear = !_by() & _N > 0 & ///
        !ustrregexm(`"`cmdline'"', "(^|[^A-Za-z0-9_])(e[(]|_b\[|_se\[|_coef\[)")
    local __wexp
    local __exp_typed : copy local exp
    if "`weight'" != "" {
        local __wexp = strtrim(substr(strtrim(`"`exp'"'), 2, .))
        capture confirm numeric variable `__wexp', exact
        if _rc | `: word count `__wexp'' != 1 {
            _return restore `__rhold', hold
            tempvar __wexp
            quietly generate double `__wexp' `macval(exp)'
            local exp "= `__wexp'"
        }
    }
    * Never evaluate an if in a preliminary count. marksample must see
    * the caller's results and draw a random qualifier exactly once.
    if `"`macval(if)'"' != "" local __clear 0
    local __mvars
    if `__clear' {
        quietly fvrevar `varlist', list
        local __mvars `r(varlist)' `clustervar_orig'
    }
    if `__clear' & `"`in'"' != "" {
        _return restore `__rhold', hold
        capture quietly count `in'
        if _rc | r(N) > 100000 local __clear 0
    }
    if `__clear' {
        * three observations of the sample (qreg refuses fewer)
        local __cond 1
        foreach __v of local __mvars {
            local __cond `__cond' & !missing(`__v')
        }
        if "`__wexp'" != "" local __cond `__cond' & !missing(`__wexp') & `__wexp' > 0
        local __range = cond(`"`in'"' != "", `"`in'"', "in 1/`=min(_N, 1000)'")
        _return restore `__rhold', hold
        capture quietly count if `__cond' `__range'
        if _rc | r(N) < 3 local __clear 0
    }
    if `__clear' & ("`weight'" != "" | strpos("`indepvars'", ".")) {
        local __chk
        local __chkopt
        if "`weight'" != "" {
            local __chk `__wexp'
            local __chkopt = cond("`weight'" == "fweight", "fw", "w")
        }
        if strpos("`indepvars'", ".") {
            mata: st_local("__fvars", _ctools_fvh_fvars(st_local("indepvars")))
            if "`__fvars'" == "?" local __clear 0
            else local __chk `__chk' `__fvars'
        }
        if `__clear' & "`__chk'" != "" {
            capture plugin call ctools_plugin `__chk' `in', "cqreg check `__chkopt'"
            if _rc local __clear 0
            else if scalar(__cqreg_check) != 1 local __clear 0
            capture scalar drop __cqreg_check
        }
    }
    if `__clear' ereturn clear

    * Mark sample (with the caller's r())
    _return restore `__rhold'
    marksample touse
    if `vcetype' == 2 {
        markout `touse' `clustervar_orig', strok
        * Preserve equality of fractional, large, and string identifiers:
        * those are numbered by _ctools_group. A byte/int/long variable is
        * passed as it is; the plugin numbers its values itself, in the
        * same order.
        local __cl_type : type `clustervar'
        if !inlist("`__cl_type'", "byte", "int", "long") {
            tempvar clustervar_numeric
            quietly _ctools_group `clustervar' if `touse', generate(`clustervar_numeric')
            local clustervar "`clustervar_numeric'"
        }
    }


    * Expand factor variables to temporary numeric variables
    * This handles i.varname, c.varname, etc.
    if "`weight'" != "" & strpos("`indepvars'", ".") {
        _ctools_fvfreq `varlist' [`weight'`exp'], touse(`touse')
        gettoken depvar indepvars : varlist
    }
    if "`indepvars'" != "" {
        * Expand factor variables to temp numeric vars
        * Name interactions on representative rows and make the columns in C.
        * The tempvars belong to this program so they survive the helper call.
        local __fvx_ok 0
        if strpos("`indepvars'", "#") & "`__ctools_plugin_hdfe_fvlevels'" == "1" {
            _ctools_fvcross `indepvars', touse(`touse') plugin(`__ctools_plugin') threads(`threads') all
            if `__fvx_ok' {
                local __fvx_new
                forvalues __k = 1/`__fvx_n' {
                    tempvar __fvx_v
                    local __fvx_new `__fvx_new' `__fvx_v'
                }
                _ctools_fvcross_make `__fvx_new', vars(`__fvx_vars') src(`__fvx_src') touse(`touse') ///
                    plugin(`__ctools_plugin') threads(`threads')
            }
        }
        if `__fvx_ok' {
            local __indepvars_all `__fvx_vars'
            local coef_names_all `__fvx_names'
        }
        else {
            fvrevar `indepvars' if `touse'
            local __indepvars_all "`r(varlist)'"
            fvexpand `indepvars' if `touse'
            local coef_names_all "`r(varlist)'"
        }

        * Base/omitted placeholders are not sent to the plugin, which also
        * detects collinearity (detect_collinearity)
        if strpos(`"`coef_names_all'"', ".") {
            _ctools_fvsplit, names(`coef_names_all') vars(`__indepvars_all')
            local indepvars_expanded "`r(vars)'"
            local coef_names "`r(names)'"
            local coef_is_base "`r(base)'"
        }
        else {
            * no factor-variable terms: every term is estimated, as
            * _ctools_fvsplit would return (without its 0.3 ms)
            local indepvars_expanded : list retokenize __indepvars_all
            local coef_names : list retokenize coef_names_all
            local coef_is_base
            foreach __n of local coef_names {
                local coef_is_base `coef_is_base' 0
            }
        }

        * Build expanded varlist for plugin (only non-base vars)
        local varlist_expanded "`depvar' `indepvars_expanded'"
    }
    else {
        local indepvars_expanded ""
        local varlist_expanded "`depvar'"
        local coef_names ""
        local coef_names_all ""
        local coef_is_base ""
    }

    local nvars : word count `varlist_expanded'
    local K_x = `nvars' - 1  // number of independent variables (after expansion)

    * marksample has excluded zero and missing weights. One pass over
    * a named variable supplies the count, weight sum and sign check.
    if `wtype_num' {
        local wvar `__wexp'
        quietly summarize `wvar' if `touse', meanonly
        if r(N) & r(min) <= 0 {
            di as error "cqreg: negative weights are not allowed"
            exit 402
        }
        local nobs = r(N)
        local sum_w = r(sum)
        local nobs_w = cond(`wtype_num' == 1, r(sum), r(N))
    }
    else {
        * Count observations
        qui count if `touse'
        local nobs = r(N)

        local nobs_w = `nobs'
        local sum_w = `nobs'
    }

    if `nobs' == 0 {
        di as error "cqreg: no observations"
        exit 2000
    }

    * qreg refuses two or fewer observations (unweighted count)
    if `nobs' <= 2 {
        di as error "cqreg: insufficient observations"
        exit 2001
    }

    * Pre-compute bandwidth in Stata for exact precision match with qreg.
    * Using Stata's invnormal()/normalden() avoids C approximation errors.
    * As qreg, the Hall-Sheather and Chamberlain bandwidths use the
    * confidence level: alpha = 1 - level/100, and N is the sum of the
    * fweights
    local __bw_alpha = 1 - `level'/100
    local __invtau = invnormal(`quantile')
    local __phi_invtau = normalden(`__invtau')
    local __invtau2 = (`__invtau')^2
    if `bwmethod_num' == 0 {
        * Hall-Sheather
        local __z_alpha = invnormal(1 - `__bw_alpha'/2)
        local __bw = (`nobs_w'^(-1/3)) * (`__z_alpha'^(2/3)) * ///
            (1.5*`__phi_invtau'^2 / (2*`__invtau2'+1))^(1/3)
    }
    else if `bwmethod_num' == 1 {
        * Bofinger
        local __bw = `nobs_w'^(-1/5) * ((4.5*`__phi_invtau'^4) / ///
            (2*`__invtau2'+1)^2)^(1/5)
    }
    else {
        * Chamberlain
        local __z_alpha = invnormal(1 - `__bw_alpha'/2)
        local __bw = `__z_alpha' * sqrt(`nobs_w'^(-1)*`quantile'*(1-`quantile'))
    }

    _ctools_protect cqreg
    _ctools_cleanup cqreg
    * From here on the internal scalars and matrices exist: they are dropped
    * also after an error or a Break
    capture noisily {
        * Set up parameters via Stata scalars (expected by C plugin)
        scalar __cqreg_quantile = `quantile'
        scalar __cqreg_K = `nvars'              // depvar + indepvars
        scalar __cqreg_vce_type = `vcetype'
        scalar __cqreg_bw_method = `bwmethod_num'
        scalar __cqreg_density_method = `denmethod_num'
        scalar __cqreg_verbose = ("`verbose'" != "")
        scalar __cqreg_tolerance = `tolerance'
        scalar __cqreg_maxiter = `maxiter'
        scalar __cqreg_nopreprocess = (`nopreprocess' > 0)
        scalar __cqreg_bandwidth = `__bw'
        scalar __cqreg_wtype = `wtype_num'

        * Kernel method: qreg's KernelBWidth factor invnormal(q+h) - invnormal(q-h),
        * missing when q-h <= 0 or q+h >= 1 (the plugin then exits with r(498))
        if `denmethod_num' == 2 {
            local __kernels "epanechnikov epan2 biweight cosine gaussian parzen rectangle triangle"
            local __kpos : list posof "`kernel_name'" in __kernels
            scalar __cqreg_kernel = `__kpos' - 1
            scalar __cqreg_kfactor = cond(`quantile' - `__bw' > 0 & ///
                `quantile' + `__bw' < 1, ///
                invnormal(`quantile' + `__bw') - invnormal(`quantile' - `__bw'), .)
        }

        * Build threads option string
        local threads_code ""
        if `threads' > 0 {
            local threads_code "threads(`threads')"
        }

        * Build varlist for plugin: depvar indepvars [cluster_var] [weight]
        * Use expanded varlist (factor variables converted to temp numeric vars)
        local plugin_varlist `varlist_expanded'
        if `vcetype' == 2 {
            local plugin_varlist `plugin_varlist' `clustervar'
        }
        if `wtype_num' {
            local plugin_varlist `plugin_varlist' `wvar'
        }
        * With factor variables, the plugin picks the rows on which e(b) is
        * posted with buildfvinfo (_ctools_fvpost); their factor variables come
        * before the marker
        if strpos("`indepvars'", ".") {
            _ctools_fvpost_setup `indepvars', stub(__cqreg) names(`: word count `coef_names_all'') ///
                varlist(`plugin_varlist')
            if `__fvh_ok' local plugin_varlist `plugin_varlist' `__fvh_append'
        }
        * The sample marker goes last, in place of if `touse': the plugin reads
        * it in parallel, where Stata answers an if one observation at a time
        local plugin_varlist `plugin_varlist' `touse'
        scalar __cqreg_touse = 1

        * Create matrix to store VCE (plugin will fill __cqreg_V)
        matrix __cqreg_V = J(`K_x' + 1, `K_x' + 1, 0)
        * and the same covariance in the plugin's scaled response units (rank)
        matrix __cqreg_Vn = J(`K_x' + 1, `K_x' + 1, 0)
        * the observation numbers of the basis (the plugin fills the first
        * __cqreg_basis_n)
        matrix __cqreg_basis = J(1, `K_x' + 1, .)
        scalar __cqreg_basis_n = 0

        * Call the C plugin with full_regression subcommand
        if "`verbose'" != "" quietly _ctools_clock __ct_call
        capture noisily plugin call ctools_plugin `plugin_varlist', ///
            "cqreg `threads_code' full_regression"

        local reg_rc = _rc
        if "`verbose'" != "" quietly _ctools_clock __ct_called
        if `reg_rc' {
            * as qreg, no results are left behind, also where the release above
            * was skipped
            ereturn clear
            if `reg_rc' == 1 exit 1
            if `reg_rc' == 430 & "`iterate'" != "" exit 498
            di as error "cqreg: regression failed (rc=`reg_rc')"
            exit `reg_rc'
        }

        * Retrieve results from scalars set by C plugin
        * e(N) is the sum of the fweights, as in qreg
        local N_final = cond(`wtype_num' == 1, `nobs_w', scalar(__cqreg_N))
        local K_keep = scalar(__cqreg_K_keep)
        local sum_adev = scalar(__cqreg_sum_adev)
        local sum_rdev = scalar(__cqreg_sum_rdev)
        local q_v = scalar(__cqreg_q_v)
        local sparsity = scalar(__cqreg_sparsity)
        local bandwidth = scalar(__cqreg_bandwidth)
        local iterations = scalar(__cqreg_iterations)
        local converged = scalar(__cqreg_converged)
        local nonunique = scalar(__cqreg_nonunique)
        local singular = scalar(__cqreg_singular)

        * Get number of clusters if cluster VCE
        local num_clusters = 0
        if `vcetype' == 2 {
            capture local num_clusters = scalar(__cqreg_N_clust)
            if _rc != 0 local num_clusters = .
        }

        * e(b) and e(V) in qreg's layout: every term in order, with zeros for
        * omitted regressors (o. prefix) and for factor-variable base levels
        tempname b V
        if `"`coef_names_all'"' == "" {
            * constant-only model
            matrix `b' = (scalar(__cqreg_cons))
            matrix `V' = __cqreg_V
            matrix colnames `b' = _cons
            matrix colnames `V' = _cons
            matrix rownames `V' = _cons
        }
        else {
            _ctools_ebv `b' `V', names(`coef_names_all') base(`coef_is_base') ///
                stub(__cqreg) kkeep(`K_keep') vmatrix(__cqreg_V) cons(__cqreg_cons)
        }
        local K_full = colsof(`b')

        * Assess covariance rank in the plugin's scaled response units (the
        * spread of y near one), so it does not depend on the units of y. At
        * extreme scales Stata's ereturn post can discard even a valid
        * covariance; do not report a successful fit with a zero matrix
        * substituted by that host check.
        tempname rank_V rank_scale rank_inverse posted_scale
        matrix `rank_V' = __cqreg_Vn
        mata: st_numscalar("`rank_scale'", max(abs(st_matrix("`V'"))))
        _ctools_fvpost `b' `V', touse(`touse') stub(__cqreg) terms(`indepvars') ///
            depname(`depvar') obs(`N_final')
        mata: st_numscalar("`posted_scale'", max(abs(st_matrix("e(V)"))))
        if !missing(`rank_scale') & `rank_scale' > 0 & `posted_scale' == 0 {
            ereturn clear
            di as error "cqreg: Stata cannot post the covariance at this response scale; rescale the dependent variable"
            exit 498
        }

        * Compute pseudo R-squared
        local r2_p = 1 - `sum_adev' / `sum_rdev'

        * Compute density at quantile (f_r = 1/sparsity)
        local f_r = 1 / `sparsity'

        * Store scalar results (matching qreg)
        matrix `rank_inverse' = invsym(`rank_V')
        ereturn scalar rank = rowsof(`rank_V') - diag0cnt(`rank_inverse')

        * df_r as qreg: N - e(rank), so directions the VCE zeroes (no density)
        * do not count
        local df_r = `N_final' - e(rank)
        ereturn scalar sparsity = `sparsity'
        ereturn scalar bwidth = `bandwidth'
        if `denmethod_num' == 2 {
            ereturn scalar kbwidth = scalar(__cqreg_kbwidth)
        }
        ereturn scalar df_m = `K_keep'
        ereturn scalar df_r = `df_r'
        ereturn scalar f_r = `f_r'
        ereturn scalar N = `N_final'
        ereturn scalar sum_w = `sum_w'
        ereturn scalar q_v = `q_v'
        ereturn scalar q = `quantile'
        ereturn scalar sum_rdev = `sum_rdev'
        ereturn scalar sum_adev = `sum_adev'
        ereturn scalar convcode = cond(`converged', 0, 1)
        ereturn scalar iterations = `iterations'
        ereturn scalar r2_p = `r2_p'
        * 1 when an edge of optimal solutions leaves the reported vertex (other
        * coefficients attain the same minimum), 0 when none does, missing when
        * the solver found no basis
        ereturn scalar nonunique = cond(`nonunique' < 0, ., `nonunique')

        if `vcetype' == 2 {
            ereturn scalar N_clust = `num_clusters'
        }

        * Store macro results (matching qreg)
        ereturn local cmd "cqreg"
        ereturn local cmdline "`cmdline'"
        ereturn local predict "qreg_p"
        ereturn local properties "b V"
        ereturn local marginsnotok "stdp stddp residuals"
        ereturn local vce = cond(`vcetype'==0, "iid", cond(`vcetype'==1, "robust", "cluster"))
        if `vcetype' != 0 ereturn local vcetype "Robust"
        ereturn local denmethod "`denmethod_name'"
        if `denmethod_num' == 2 {
            ereturn local kernel "`kernel_name'"
        }
        ereturn local bwmethod = cond(`bwmethod_num'==0, "hsheather", cond(`bwmethod_num'==1, "bofinger", "chamberlain"))
        ereturn local depvar "`depvar'"
        if `vcetype' == 2 {
            ereturn local clustvar "`clustervar_orig'"
        }
        if "`weight'" != "" {
            ereturn local wexp `"`macval(__exp_typed)'"'
            ereturn local wtype "`weight'"
        }
        * qreg's hidden results: the observation numbers of the basis of the
        * linear program (the observations the fitted hyperplane passes
        * through), empty when the solver identified none, and the solver's
        * convergence tolerance (qreg's simplex reports its own, 1e-10)
        local basis
        if scalar(__cqreg_basis_n) > 0 & scalar(__cqreg_basis_n) < . {
            forvalues j = 1/`=scalar(__cqreg_basis_n)' {
                local basis `basis' `=__cqreg_basis[1, `j']'
            }
        }
        ereturn hidden local basis `"`basis'"'
        ereturn hidden scalar tolerance = `tolerance'
        * and the legacy globals qreg sets; $S_E_vl is the dependent variable
        * and the coefficients' names (qreg's _rmcoll list)
        local __vl : colnames e(b)
        local __cons _cons
        local __vl : list __vl - __cons
        global S_E_mdf = e(df_m)
        global S_E_tdf = e(df_r)
        global S_E_rd = e(f_r)
        global S_E_nobs = e(N)
        global S_E_q = e(q)
        global S_E_rq = e(q_v)
        global S_E_rsd = e(sum_rdev)
        global S_E_msd = e(sum_adev)
        global S_E_vl "`depvar' `__vl'"
        global S_E_frc = e(convcode)
        global S_E_cmd "cqreg"
        if "`verbose'" != "" quietly _ctools_clock __ct_posted

        * Iteration log. The interior-point steps have no counterpart in qreg's
        * iterations, so the log is qreg's final line: the iteration count and
        * the minimized sum. nolog (or set iterlog off) hides it, as in qreg.
        if "`trace'" != "" | ("`nolog'" == "" & ("`log'" != "" | "`c(iterlog)'" != "off")) {
            di as text "Iteration `iterations':  Sum of abs. weighted deviations = " ///
                as result %10.0g `sum_adev'
        }
        * trace: qreg prints the coefficients under each iteration's line; here,
        * those of the solution
        if "`trace'" != "" {
            tempname __tb
            matrix `__tb' = e(b)
            di as result _skip(12) %9.0g `__tb'[1, 1] _c
            forvalues j = 2/`=colsof(`__tb')' {
                di as result "  " %9.0g `__tb'[1, `j'] _c
            }
            di
        }

        * Display results (matching qreg format exactly)
        _cqreg_display, level(`level') `diopts'
        if `singular' {
            di as text "Note: the estimated density is zero in some direction (such as a factor level);"
            di as text "      the standard errors depend on which coefficient gets zero variance."
        }

        * verbose: the timing breakdown, before the plugin's scalars are dropped
        if "`verbose'" != "" _cqreg_timing `__ct_lap99' `__ct_call' `__ct_called' `__ct_posted'
    }
    local __rc = _rc
    _ctools_cleanup cqreg
    if "`__ct_saved'" != "" _ctools_protect restore `__ct_saved'
    if `__rc' exit `__rc'
end

* verbose: the timing breakdown (_ctools_timing). The C rows are the plugin's
* phases (the solver's and the VCE's steps indented under them); the Stata
* rows are the rest of the wall clock, which starts before syntax: setup up to
* the plugin call, the call beyond the plugin's own time, the results and
* ereturn, and the iteration log and table. Not eclass: e() stays as cqreg
* posts it.
program define _cqreg_timing
    version 14.1
    args start call called posted
    quietly _ctools_clock now
    * the sub-timers of the solver and the VCE (missing from an older plugin)
    foreach t in ipm_init ipm_iterate ipm_crossover sparsity sparsity_aux vce_matrix {
        local t_`t' .
        capture confirm scalar _cqreg_time_`t'
        if !_rc local t_`t' = scalar(_cqreg_time_`t')
    }
    local iters .
    capture confirm scalar _cqreg_ipm_iterations
    if !_rc local iters = scalar(_cqreg_ipm_iterations)
    if `iters' >= . local iters = e(iterations)
    local ctotal = scalar(_cqreg_time_total)
    local c `""Data load" `=scalar(_cqreg_time_load)' "IPM solver" `=scalar(_cqreg_time_ipm)'"'
    if `t_ipm_init' < . {
        local note
        if `iters' > 0 local note `""(`iters' iters, `=strtrim(string(`t_ipm_iterate' / `iters', "%6.4f"))' sec/iter)""'
        local c `"`c' "  Init (OLS warm start)" `t_ipm_init' "  Iterate" `t_ipm_iterate' `note' "  Crossover" `t_ipm_crossover'"'
    }
    else local c `"`c' "(`iters' iterations)""'
    local c `"`c' "VCE total" `=scalar(_cqreg_time_vce)'"'
    if `t_sparsity' < . {
        local c `"`c' "  Sparsity estimation" `t_sparsity'"'
        if `t_sparsity_aux' < . local c `"`c' "    Auxiliary QR solves" `t_sparsity_aux'"'
        local c `"`c' "  VCE matrix" `t_vce_matrix'"'
    }
    local threads
    local openmp
    capture confirm scalar _cqreg_threads_max
    if !_rc {
        local threads = scalar(_cqreg_threads_max)
        local openmp = scalar(_cqreg_openmp_enabled)
    }
    _ctools_timing cqreg, c(`c') ctotal(`ctotal') ///
        stata("Pre-plugin setup" `=`call' - `start'' ///
        "Plugin call overhead" `=`called' - `call' - `ctotal'' ///
        "Results and ereturn" `=`posted' - `called'' "Display output" `=`now' - `posted'') ///
        wall(`=`now' - `start'') threads(`threads') openmp(`openmp')
end

* Header and coefficient table of the posted results (also on replay), as
* qreg's Replay prints them
program define _cqreg_display
    syntax [, Level(cilevel) *]
    di
    if e(q) == 0.5 {
        di in gr "Median regression" _col(53) "Number of obs = " in ye %10.0gc e(N)
    }
    else {
        di in gr e(q) " Quantile regression" _col(53) "Number of obs = " in ye %10.0gc e(N)
    }
    di in gr "  Raw sum of deviations" in ye %9.0g e(sum_rdev) ///
        in gr " (about " in ye e(q_v) in gr ")"
    di in gr "  Min sum of deviations" in ye %9.0g e(sum_adev) _col(53) ///
        in gr "Pseudo R2     = " in ye %10.4f 1 - (e(sum_adev)/e(sum_rdev)) _n

    * Display coefficient table
    _coef_table, level(`level') `options'
    if e(nonunique) == 1 {
        di as text "Note: the solution is not unique; other coefficient vectors attain the"
        di as text "      same minimum sum of deviations."
    }
end

* Kernel of denmethod(kernel(name)), with the names and abbreviations of
* qreg's vce(, kernel(name)); epanechnikov is the default.
program define _cqreg_kernel, rclass
    capture syntax [, EPanechnikov epan2 BIweight COSine GAUssian PARzen RECtangle TRIangle]
    if _rc {
        local 0 : subinstr local 0 "," ""
        local 0 : list retokenize 0
        di as error "cqreg: invalid kernel in denmethod(kernel(`0'))"
        di as error "       Valid kernels: epanechnikov, epan2, biweight, cosine, gaussian,"
        di as error "       parzen, rectangle, triangle"
        exit 198
    }
    local kernel `epanechnikov' `epan2' `biweight' `cosine' `gaussian' `parzen' `rectangle' `triangle'
    local kernel : list retokenize kernel
    if `: word count `kernel'' > 1 {
        di as error "cqreg: denmethod(kernel()) allows only one kernel"
        exit 198
    }
    if "`kernel'" == "" local kernel epanechnikov
    return local kernel `kernel'
end

* qreg's vce() syntax: vce([iid | robust | cluster clustvar | excluster
* clustvar] [, fitted | residual | residuals | kernel[(kernel)]
* bofinger | hsheather | chamberlain]), with qreg's abbreviations (vce(r),
* res, fit, ker(), bo, hs, ch). cluster is cqreg's name for qreg's
* excluster. Returns r(vce) (iid, robust, cluster or empty), r(clustvar),
* and r(method), r(kernel) and r(bwidth), each empty unless specified.
program define _cqreg_vceparse, rclass
    syntax [anything(name=vcetype id="vce type")] [, FITted RESidual residuals KERnel(string) *]
    local s_fitted `fitted'
    local s_residual `residual'`residuals'
    local s_kernel `"`kernel'"'
    local s_options `"`options'"'
    local vcetype = strtrim(`"`vcetype'"')
    gettoken word rest : vcetype
    local rest = strtrim(`"`rest'"')
    local lword = lower(`"`word'"')
    local len = strlen(`"`lword'"')
    local vce
    if `"`lword'"' == "" local vce
    else if `"`lword'"' == "iid" local vce iid
    else if `"`lword'"' == substr("robust", 1, `len') local vce robust
    else if `len' >= 2 & `"`lword'"' == substr("cluster", 1, `len') local vce cluster
    else if `len' >= 4 & `"`lword'"' == substr("excluster", 1, `len') local vce cluster
    else if substr(`"`lword'"', 1, 4) == "boot" {
        di as error "cqreg: vce(bootstrap) is not supported; use the bootstrap prefix,"
        di as error "       bootstrap: cqreg ..., or Stata's bsqreg"
        exit 198
    }
    else {
        di as err `"{p}option {bf:vce(`vcetype')} is not allowed{p_end}"'
        exit 198
    }
    if "`vce'" == "cluster" {
        if `"`rest'"' == "" {
            di as error "cqreg: cluster variable required with vce(cluster)"
            exit 198
        }
        local 0 `"`rest'"'
        syntax varname
        return local clustvar `varlist'
    }
    else if `"`rest'"' != "" {
        di as err `"{p}option {bf:vce(`vcetype')} is not allowed{p_end}"'
        exit 198
    }
    return local vce `vce'

    local fitted `s_fitted'
    local residual = cond("`s_residual'" != "", "residual", "")
    local kernel `"`s_kernel'"'
    local options `"`s_options'"'
    local k = ("`fitted'" != "") + ("`residual'" != "") + (`"`kernel'"' != "")
    if `k' > 1 {
        di as err "{p}invalid {bf:vce()} specification; only one of {bf:fitted}, " ///
            "{bf:residual}, or {bf:kernel()} is allowed{p_end}"
        exit 198
    }
    local method `fitted'`residual'
    if !`k' {
        * kernel without its argument
        local 0 `", `options'"'
        syntax [, Kernel *]
        if "`kernel'" != "" local method kernel
        local kernel
    }
    else if `"`kernel'"' != "" local method kernel
    if "`method'" == "kernel" {
        capture _cqreg_kernel, `kernel'
        if _rc {
            local kname = strtrim(`"`kernel'"')
            di as err `"{p}invalid {bf:vce()} specification; suboption {bf:kernel(`kname')} is not allowed{p_end}"'
            exit 198
        }
        return local kernel `r(kernel)'
    }
    return local method `method'

    local 0 `", `options'"'
    capture syntax [, BOfinger HSheather CHamberlain]
    if _rc {
        local opts = strtrim(`"`options'"')
        di as err `"{p}invalid {bf:vce()} specification; suboption {bf:`opts'} is not allowed{p_end}"'
        exit 198
    }
    local bw `bofinger' `hsheather' `chamberlain'
    if `: word count `bw'' > 1 {
        di as err "{p}invalid {bf:vce()} specification; only one of {bf:bofinger}, " ///
            "{bf:hsheather}, or {bf:chamberlain} is allowed{p_end}"
        exit 198
    }
    return local bwidth `bw'
end

* bwmethod(): bofinger, hsheather or chamberlain, with qreg's abbreviations
* (bo, hs, ch), and hall-sheather. Returns r(bwidth).
program define _cqreg_bwparse, rclass
    local spec = lower(strtrim(`"`0'"'))
    if `"`spec'"' == "hall-sheather" local spec hsheather
    local 0 `", `spec'"'
    capture syntax [, BOfinger HSheather CHamberlain]
    local bw `bofinger' `hsheather' `chamberlain'
    if _rc | `: word count `bw'' != 1 {
        di as error `"cqreg: unrecognized bandwidth method: `spec'"'
        di as error "       Valid options: hsheather, bofinger, chamberlain"
        exit 198
    }
    return local bwidth `bw'
end

* denmethod(): fitted, residual (or residuals) or kernel[(kernel)], with
* qreg's abbreviations (fit, res, ker). Returns r(method) and r(kernel).
program define _cqreg_denparse, rclass
    local spec = lower(strtrim(`"`0'"'))
    local 0 `", `spec'"'
    capture syntax [, FITted RESidual residuals KERnel(string) *]
    local bad = _rc
    if !`bad' {
        if "`residuals'" != "" local residual residual
        local method `fitted' `residual'
        if `"`kernel'"' != "" local method `method' kernel
        else if `"`options'"' != "" {
            local 0 `", `options'"'
            capture syntax [, Kernel]
            if _rc local bad = 1
            else if "`kernel'" != "" local method `method' kernel
            local kernel
        }
        if `: word count `method'' != 1 local bad = 1
    }
    if !`bad' & "`method'" == "kernel" {
        capture _cqreg_kernel, `kernel'
        if _rc local bad = 1
        else return local kernel `r(kernel)'
    }
    if `bad' {
        di as error `"cqreg: unrecognized density method: `spec'"'
        di as error "       Valid options: fitted (default), residual, kernel[(kernel)]"
        exit 198
    }
    return local method `method'
end

* ctools-helpers:begin (generated by scripts/sync_release.py from src/ado; edit those files)
* ctools: drop the scalars and matrices a command and its plugin leave behind
* _ctools_cleanup <command> [<command> ...] drops every scalar and matrix
* named __<command>_* or _<command>_*.
program define _ctools_cleanup
    version 14.1
    foreach command of local 0 {
        foreach pattern in __`command'_* _`command'_* {
            local found : all scalars "`pattern'"
            if "`found'" != "" capture scalar drop `found'
            local found : all matrices "`pattern'"
            if "`found'" != "" capture matrix drop `found'
        }
    }
end

* Private monotonic timestamp in seconds; no public Stata timer IDs.
program define _ctools_clock
    version 14.1
    args target
    tempname held
    _return hold `held'
    capture noisily {
        * Once registered, this plugin stays loaded for the Stata session.
        * Resolve its path and check its protocol only on first use (or
        * after discard), rather than searching the ado-path at every lap.
        capture plugin call ctools_clock_plugin, "clock"
        if _rc {
            _ctools_load
            capture program ctools_clock_plugin, plugin using("`__ctools_plugin'")
            if _rc != 0 & _rc != 110 exit _rc
            plugin call ctools_clock_plugin, "clock"
        }
    }
    local rc = _rc
    _return restore `held'
    if `rc' exit `rc'
    c_local `target' `ctools_clock_value'
end

* ctools: e(b) and e(V) from a plugin's compact results
* _ctools_ebv <b> <V>, names() vmatrix() [base() stub() kkeep() bmatrix()
*     collinear() cons() kept() colnames()]
*
* names() lists every term of the model in e(b) order (none for a model with
* only the constant) and base() flags the
* base/omitted placeholders among them (_ctools_fvsplit's r(base); default:
* none). The other terms are the plugin's columns, in order. Two layouts of
* the plugin's results are understood:
*
*   stub(<s>) kkeep(#)   the plugin dropped its collinear columns: scalars
*                        <s>_collinear_<k> flag each column, <s>_beta_<i> hold
*                        the kept coefficients and vmatrix() their covariance
*                        in its top-left block. With kkeep(0) every column
*                        counts as dropped.
*   bmatrix(<m>)         the plugin kept a (zero) row and column for every
*                        column: bmatrix() and vmatrix() cover them all and
*                        collinear() lists a 0/1 flag per column.
*
* cons(<scalar>) appends _cons with that coefficient; vmatrix() then carries
* the constant in the row and column after the coefficients.
*
* <b> and <V> are created with zeros for placeholders and dropped columns and
* named: a placeholder keeps its name, a dropped column gets the o. prefix.
* kept() names a matrix for the kept coefficients alone (stub layout, not
* created when there are none) and colnames() a caller local for the names.
program define _ctools_ebv
    version 14.1
    syntax namelist(min=2 max=2), Vmatrix(name) ///
        [NAMES(string) BASE(string) STUB(string) KKeep(integer -1) Bmatrix(name) ///
         COLLinear(string) CONS(name) KEPT(name) COLNames(name)]
    gettoken b V : namelist
    if ("`stub'" == "") == ("`bmatrix'" == "") | ("`stub'" != "" & `kkeep' < 0) {
        di as error "_ctools_ebv: specify stub() with kkeep(), or bmatrix()"
        exit 198
    }
    mata: _ctools_ebv_build("`b'", "`V'")
    matrix colnames `b' = `outnames'
    matrix colnames `V' = `outnames'
    matrix rownames `V' = `outnames'
    if "`colnames'" != "" c_local `colnames' `outnames'
end

capture mata: mata drop _ctools_ebv_build()
capture mata: mata drop _ctools_ebv_scalar()
capture mata: mata drop _ctools_ebv_omit()
mata:
/* The omitted form of a term: o.x, and for an interaction the o operator on
 * every part (co.x#co.x, 1o.g#co.x), which is how Stata names it; an o.
 * prefix on an interaction is not recognized as omitted. A base part keeps
 * its name (3o.race#0b.union, as regress names it): Stata has no "bo"
 * operator, and matrix colnames rejects 0bo.union. */
string scalar _ctools_ebv_omit(string scalar name)
{
    string rowvector parts
    real scalar i, dot

    if (!strpos(name, "#")) return("o." + name)
    parts = tokens(subinstr(name, "#", " "))
    for (i = 1; i <= cols(parts); i++) {
        dot = strpos(parts[i], ".")
        if (dot & (strpos(substr(parts[i], 1, dot - 1), "b") | strpos(substr(parts[i], 1, dot - 1), "o"))) continue
        if (dot) parts[i] = substr(parts[i], 1, dot - 1) + "o" + substr(parts[i], dot, .)
        else parts[i] = "o." + parts[i]
    }
    return(invtokens(parts, "#"))
}

real scalar _ctools_ebv_scalar(string scalar name)
{
    real matrix value
    value = st_numscalar(name)
    if (rows(value) != 1 | cols(value) != 1) {
        errprintf("ctools: plugin result %s not found\n", name)
        exit(498)
    }
    return(value)
}

void _ctools_ebv_build(string scalar bname, string scalar Vname)
{
    string rowvector names
    string scalar stub
    real rowvector base, sent, coll, kept, pos, bsrc, b
    real matrix Vsrc, V
    real scalar T, Ks, Kk, m, n, i, hascons

    names = tokens(st_local("names"))
    T = cols(names)
    base = (st_local("base") == "" ? J(1, T, 0) : strtoreal(tokens(st_local("base"))))
    if (cols(base) != T | missing(base)) {
        errprintf("ctools: %g terms but %g base flags\n", T, cols(base))
        exit(498)
    }
    Ks = T - sum(base :!= 0)
    sent = (Ks ? selectindex(base :== 0) : J(1, 0, .))

    stub = st_local("stub")
    if (stub == "") {
        /* a row and column for every plugin column */
        coll = (st_local("collinear") == "" ? J(1, Ks, 0) : strtoreal(tokens(st_local("collinear"))))
        if (cols(coll) != Ks | missing(coll)) {
            errprintf("ctools: %g plugin columns but %g collinearity flags\n", Ks, cols(coll))
            exit(498)
        }
        kept = (Ks ? 1..Ks : J(1, 0, .))
        bsrc = st_matrix(st_local("bmatrix"))
    }
    else {
        /* collinear columns dropped by the plugin */
        coll = J(1, Ks, 1)
        if (strtoreal(st_local("kkeep")) > 0) {
            for (i = 1; i <= Ks; i++) {
                coll[i] = (_ctools_ebv_scalar(stub + "_collinear_" + strofreal(i)) != 0)
            }
        }
        Kk = Ks - sum(coll)
        kept = (Kk ? selectindex(coll :== 0) : J(1, 0, .))
        bsrc = J(1, Kk, 0)
        for (i = 1; i <= Kk; i++) {
            bsrc[i] = _ctools_ebv_scalar(stub + "_beta_" + strofreal(i))
        }
        if (st_local("kept") != "" & Kk) st_matrix(st_local("kept"), bsrc)
    }

    hascons = (st_local("cons") != "")
    n = T + hascons
    pos = (cols(kept) ? sent[kept] : J(1, 0, .))
    if (hascons) {
        pos = pos, n
        bsrc = bsrc, _ctools_ebv_scalar(st_local("cons"))
    }
    m = cols(pos)
    b = J(1, n, 0)
    V = J(n, n, 0)
    if (m) {
        Vsrc = st_matrix(st_local("vmatrix"))
        if (cols(bsrc) != m | rows(Vsrc) < m | cols(Vsrc) < m) {
            errprintf("ctools: plugin results do not match the %g estimated coefficients\n", m)
            exit(498)
        }
        b[pos] = bsrc
        V[pos, pos] = Vsrc[|1, 1 \ m, m|]
    }
    st_matrix(bname, b)
    st_matrix(Vname, V)

    for (i = 1; i <= Ks; i++) {
        if (coll[i]) names[sent[i]] = _ctools_ebv_omit(names[sent[i]])
    }
    if (hascons) names = names, "_cons"
    st_local("outnames", invtokens(names))
}
end

* ctools: the names and columns of factor-variable terms with interactions, without fvexpand and fvrevar on the data
* _ctools_fvcross <terms>, touse(varname) plugin(string) [threads(#) sizes(numlist) all namesonly]
* _ctools_fvcross_make <newvars>, vars(string) src(string) touse(varname) plugin(string) [threads(#)]
*
* fvexpand and fvrevar read every row for every term: with i.g##c.x (6
* levels) about 2 s at 5M rows. The names depend only on which combinations
* of the factor variables' values the sample has, so the plugin finds rows
* that hold all of them (ctools_fv_hrows, as for _ctools_fvpost) and Stata's
* own fvexpand names the terms in a frame of those rows. The plugin then
* makes the columns of the interactions (hdfe_fvlevels.c).
*
* terms is an independent-variable list as syntax varlist(fv) leaves it, with
* at least one #. sizes() splits it into consecutive lists of that many
* terms, each expanded on its own. Sets the caller's locals
*     __fvx_ok      1 (otherwise 0, and nothing else is set)
*     __fvx_names   the names fvexpand gives, list after list
*     __fvx_sizes   how many names each list has
*     __fvx_vars    one variable per name; @k for the k-th column to make
*     __fvx_levels  one value per name: the level of an i.f term's name, for
*                   the plugin to build its indicator, or -1
*     __fvx_n       how many columns to make
*     __fvx_src     the variables they are made from
* and matrix __ctools_fvx_spec for _ctools_fvcross_make, which adds the
* columns under newvars (temporary names of the caller's), fills them on the
* touse rows and puts them in the caller's __fvx_vars in place of @k; it sets
* __fvx_ok to 0, with no variable left, when that fails. all: indicators of
* single levels are columns too. namesonly: just the names and sizes.
*
* The caller keeps Stata's own path, and its messages, for everything else:
* before Stata 16 (frames), time-series operators, ib(freq)., i(numlist).,
* a variable with an fvset base, more than about 5,000 combinations, or any
* error here.
program define _ctools_fvcross
    version 14.1
    syntax anything(name=terms), TOUSE(varname numeric) PLUGIN(string) ///
        [THREADS(integer 0) SIZES(numlist integer >=0) ALL NAMESonly]
    c_local __fvx_ok 0
    if c(stata_version) < 16 | "`c(fvbase)'" == "off" exit
    if !strpos("`terms'", "#") | strpos(strlower("`terms'"), "freq") exit
    mata: st_local("facs", _ctools_fvh_fvars(`"`terms'"'))
    if "`facs'" == "?" exit
    foreach v of local facs {
        capture confirm numeric variable `v', exact
        if _rc exit
        if `"`: char `v'[_fv_base]'"' != "" exit
    }
    if "`sizes'" == "" local sizes : word count `terms'
    local nlists : word count `sizes'
    local rest `terms'
    forvalues g = 1/`nlists' {
        local list`g'
        local size : word `g' of `sizes'
        forvalues t = 1/`size' {
            gettoken term rest : rest, bind
            local list`g' `list`g'' `term'
        }
    }
    tempname fr rhold
    _return hold `rhold'
    local rc 0
    if "`facs'" == "" {
        * products of continuous variables only: no data in the names
        forvalues g = 1/`nlists' {
            local names`g'
            if "`list`g''" != "" & !`rc' {
                capture fvexpand `list`g'' in 1
                local rc = _rc
                if !`rc' local names`g' `r(varlist)'
            }
        }
    }
    else {
        capture program ctools_plugin, plugin using("`plugin'")
        if _rc != 0 & _rc != 110 local rc 601
        local n 0
        if !`rc' {
            local threadopt
            if `threads' > 0 local threadopt threads(`threads')
            _ctools_fvpost_setup `terms', stub(__ctools_fvx) names(5000)
            if `__fvh_ok' {
                capture plugin call ctools_plugin `__fvh_append' `touse', "fvlevels rows `threadopt'"
                if !_rc local n = scalar(__ctools_fvx_nhrows)
            }
        }
        if !(`n' > 0 & `n' < .) local rc 498
        if !`rc' {
            quietly fvrevar `terms', list
            local hvars `r(varlist)'
            local hvars : list uniq hvars
            capture {
                mata: _ctools_fvh_get(`n', "__ctools_fvx_hrows", "`hvars'")
                frame create `fr'
                frame `fr' {
                    mata: _ctools_fvh_put("`hvars'")
                    forvalues g = 1/`nlists' {
                        local names`g'
                        if "`list`g''" != "" {
                            fvexpand `list`g''
                            local names`g' `r(varlist)'
                        }
                    }
                }
            }
            local rc = _rc
            capture frame drop `fr'
            foreach x in X lab vl val txt chr {
                capture mata: rmexternal("_ctools_fvh_`x'")
            }
        }
        _ctools_fvcross_drop
    }
    _return restore `rhold'
    if `rc' exit
    local names
    local counts
    forvalues g = 1/`nlists' {
        local names `names' `names`g''
        local counts `counts' `: word count `names`g'''
    }
    if "`namesonly'" == "" {
        local ok 0
        mata: _ctools_fvcross_spec("`names'", "`all'" != "")
        if !`ok' exit
        c_local __fvx_vars `vars'
        c_local __fvx_levels `levels'
        c_local __fvx_n `made'
        c_local __fvx_src `src'
    }
    c_local __fvx_names `names'
    c_local __fvx_sizes `counts'
    c_local __fvx_ok 1
end

program define _ctools_fvcross_make
    version 14.1
    syntax [anything(name=new)], VARS(string) TOUSE(varname numeric) PLUGIN(string) ///
        [SRC(string) THREADS(integer 0)]
    if "`new'" != "" {
        c_local __fvx_ok 0
        capture program ctools_plugin, plugin using("`plugin'")
        if _rc != 0 & _rc != 110 exit
        local threadopt
        if `threads' > 0 local threadopt threads(`threads')
        * the plugin says how many columns it made: an older one takes the
        * call and makes none
        scalar __ctools_fvx_made = 0
        capture mata: (void) st_addvar("double", tokens("`new'"), 1)
        if !_rc capture noisily plugin call ctools_plugin `src' `new' `touse', "fvlevels make `threadopt'"
        local rc = _rc
        if !`rc' & scalar(__ctools_fvx_made) != `: word count `new'' local rc 498
        _ctools_fvcross_drop
        if `rc' {
            capture drop `new'
            if `rc' == 1 exit 1
            exit
        }
        local k 0
        foreach v of local new {
            local ++k
            local made_`k' `v'
        }
        local out
        foreach v of local vars {
            if substr("`v'", 1, 1) == "@" {
                local k = substr("`v'", 2, .)
                local v `made_`k''
            }
            local out `out' `v'
        }
        c_local __fvx_vars `out'
        c_local __fvx_ok 1
    }
end

program define _ctools_fvcross_drop
    version 14.1
    foreach m in hvar hterm hrows spec {
        capture matrix drop __ctools_fvx_`m'
    }
    foreach s in hcap nhrows made {
        capture scalar drop __ctools_fvx_`s'
    }
end

capture mata: mata drop _ctools_fvcross_spec()
mata:
/* The caller's locals vars, levels, made, src and ok, and __ctools_fvx_spec,
 * for the expanded names (see _ctools_fvcross) */
void _ctools_fvcross_spec(string scalar list, real scalar all)
{
    string rowvector names, parts, src, vars, keys
    string scalar op, v, key
    real rowvector levels, row
    real matrix spec
    real scalar i, j, dot, level, base, at, most
    pointer(real rowvector) rowvector rows

    names = tokens(list)
    src = keys = J(1, 0, "")
    vars = J(1, cols(names), "")
    levels = J(1, cols(names), -1)
    rows = J(1, 0, NULL)
    most = 0
    for (i = 1; i <= cols(names); i++) {
        parts = tokens(subinstr(names[i], "#", " "))
        row = J(1, 0, .)
        base = 1
        key = ""
        for (j = 1; j <= cols(parts); j++) {
            dot = strrpos(parts[j], ".")
            op = dot ? substr(parts[j], 1, dot - 1) : ""
            v = substr(parts[j], dot + 1, .)
            if (_st_varindex(v) >= .) return
            if (op == "" | op == "c" | op == "co") level = -1
            else if (ustrregexm(op, "^([0-9]+)(b|bn|o)*$")) level = strtoreal(ustrregexs(1))
            else return
            /* as _ctools_fvsplit: a term is a placeholder when every part is
             * marked base or omitted */
            if (!regexm(parts[j], "[bo][LFDSc0-9]*\.")) base = 0
            at = cols(src) ? sum(runningsum(src :== v) :== 0) + 1 : 1
            if (at > cols(src)) src = src, v
            row = row, at, level
            key = key + " " + strofreal(at) + ":" + strofreal(level)
        }
        if (cols(parts) == 1 & (row[2] < 0 | !all) | base) {
            vars[i] = v
            if (cols(parts) == 1) levels[i] = row[2]
            continue
        }
        at = cols(keys) ? sum(runningsum(keys :== key) :== 0) + 1 : 1
        if (at > cols(keys)) {
            keys = keys, key
            rows = rows, &(row[.])
            most = max((most, cols(row)))
        }
        vars[i] = "@" + strofreal(at)
    }
    if (cols(rows)) {
        spec = J(cols(rows), most, 0)
        for (i = 1; i <= cols(rows); i++) spec[|i, 1 \ i, cols(*rows[i])|] = *rows[i]
        st_matrix("__ctools_fvx_spec", spec)
    }
    st_local("vars", invtokens(vars))
    st_local("levels", invtokens(strofreal(levels)))
    st_local("made", strofreal(cols(rows)))
    st_local("src", invtokens(src))
    st_local("ok", "1")
}
end

* ctools: the weighted base levels of ib(freq). terms
* _ctools_fvfreq <varlist> [weight], touse(): regress, areg and qreg take the
* most frequent level by the sum of the weights as the base of ib(freq).f;
* fvexpand and fvrevar take no weights. Each ib(freq).f of the varlist is
* replaced by ib#.f with the level _rmcoll finds, in the caller's local
* varlist, which is unchanged when there is none.
program define _ctools_fvfreq
    version 14.1
    syntax anything [aw fw pw iw], touse(name)
    local re "(?<![A-Za-z0-9_.])i?b\(freq\)\.([^ #().|]+)(?=[ #)|]|$)"
    if !ustrregexm(`"`anything'"', "`re'") exit
    local wgt [`weight'`exp']
    while ustrregexm(`"`anything'"', "`re'") {
        local var = ustrregexs(1)
        local one "(?<![A-Za-z0-9_.])i?b\(freq\)\.`var'(?=[ #)|]|$)"
        local base
        capture _rmcoll ib(freq).`var' `wgt' if `touse', expand
        if !_rc {
            if ustrregexm("`r(varlist)'", "(^| )([0-9]+)b[a-z]*\.") local base = ustrregexs(2)
        }
        * no base found: the caller's expansion decides, or reports the error
        if "`base'" == "" exit
        local anything = ustrregexra(`"`anything'"', "`one'", "ib`base'.`var'")
    }
    c_local varlist `anything'
end

* ctools: ereturn post with buildfvinfo, on a few rows when that gives the same results
* _ctools_fvpost_setup <terms>, stub(name) names(#) varlist(string)
* _ctools_fvpost <b> <V>, touse(varname) stub(name) [terms(string) depname() obs() cns(name)]
*
* ereturn post's buildfvinfo computes the estimability matrix H (get(H),
* which margins checks) and the factor-variable information (empty cells,
* value labels) from the data: about 2 s at 10M rows with 50 levels. It
* forces a zero row of H for every column the stripe marks base or omitted,
* and fills the other rows from the data's values: row k of a kept column
* holds the coefficients of each column on the kept columns. So rows that
* hold every cell of every factor-variable term and keep the kept columns
* independent give the whole sample's H and information, provided each
* omitted column is an exact combination of the kept columns (a column that
* is not, such as a regressor dropped as nearly collinear, gets coefficients
* that depend on the rows).
*
* _ctools_fvpost_setup asks the plugin for such rows (ctools_fv_hrows in
* src/ctools_fvinfo.c): terms is the independent-variable list as syntax
* varlist(fv) leaves it, names() the number of its terms (fvexpand's names),
* varlist() the plugin's variables before the sample marker. For each term
* with factor variables the plugin finds the first two rows of every
* combination of their values. It sets the caller's locals
*     __fvh_ok      1 when the rows are asked for (otherwise 0, and nothing
*                   else is set or made)
*     __fvh_append  factor variables to add to the plugin's variables, after
*                   varlist() and before the marker
* and makes <stub>_hvar, <stub>_hterm, <stub>_hrows, <stub>_hcap and
* <stub>_nhrows (0) for the plugin. Not before Stata 16 (frames), and not
* with time-series operators (copied rows would lose the lags) or forms
* other than i., ib#., ibn., ib(first|last|freq)., i#. and c. parts.
*
* _ctools_fvpost posts as ereturn post `b' `V', buildfvinfo esample(touse)
* depname() obs() does. With <stub>_nhrows rows from the plugin, it posts
* in a frame holding those rows (the variables of terms with their labels
* and characteristics), reposts e(sample) from touse and keeps the post when
* H has a zero row exactly for each base or omitted column, the identity on
* the kept columns and integers elsewhere (exact combinations; with all
* cells there, those are the whole sample's). Otherwise, or when the frame
* post fails, it posts on the whole sample. b and V are consumed, as by
* ereturn post; cns() names a constraint matrix posted with them (ereturn
* post b V Cns), also consumed.
program define _ctools_fvpost_setup
    version 14.1
    syntax anything(name=terms), STUB(name) NAMES(integer) [VARLIST(string)]
    c_local __fvh_ok 0
    if c(stata_version) < 16 exit
    local __fvh_ok 0
    mata: _ctools_fvh_groups(`"`terms'"', "`varlist'", "`stub'")
    if !`__fvh_ok' exit
    * the rows: 2,000 spaced (CTOOLS_FVH_SPACED) and two of each cell, at
    * most one cell for each of the terms' names (a square matrix: Stata
    * names every row and column, and a 1 x 2000 matrix costs 7 ms to make,
    * a 45 x 45 one 0.03 ms)
    local hcap = 2000 + 2 * `names' + 16
    local hc = ceil(sqrt(`hcap'))
    local hr = ceil(`hcap' / `hc')
    scalar `stub'_hcap = `hr' * `hc'
    scalar `stub'_nhrows = 0
    matrix `stub'_hrows = J(`hr', `hc', 0)
    c_local __fvh_append `__fvh_append'
    c_local __fvh_ok 1
end

program define _ctools_fvpost, eclass
    version 14.1
    syntax namelist(min=2 max=2), TOUSE(name) STUB(name) ///
        [TERMS(string) DEPname(string) OBS(string) CNS(name)]
    gettoken b V : namelist
    local V : list retokenize V
    local opts
    if `"`depname'"' != "" local opts depname(`depname')
    if `"`obs'"' != "" local opts `opts' obs(`obs')
    local n 0
    capture local n = scalar(`stub'_nhrows)
    if !(`n' > 0 & `n' < .) {
        ereturn post `b' `V' `cns', buildfvinfo esample(`touse') `opts'
        exit
    }
    tempname b0 V0 C0 fr H rhold
    tempvar s
    matrix `b0' = `b'
    matrix `V0' = `V'
    local cns0
    if "`cns'" != "" {
        matrix `C0' = `cns'
        local cns0 `C0'
    }
    * (r() as the caller left it)
    _return hold `rhold'
    * the variables e(b) names
    quietly fvrevar `terms', list
    local hvars `r(varlist)'
    local hvars : list uniq hvars
    capture {
        mata: _ctools_fvh_get(`n', "`stub'_hrows", "`hvars'")
        frame create `fr'
        frame `fr' {
            mata: _ctools_fvh_put("`hvars'")
            generate byte `s' = 1
            ereturn post `b' `V' `cns', buildfvinfo esample(`s') `opts'
        }
    }
    local rc = _rc
    capture frame drop `fr'
    foreach x in X lab vl val txt chr {
        capture mata: rmexternal("_ctools_fvh_`x'")
    }
    if !`rc' {
        capture ereturn repost, esample(`touse')
        local rc = _rc
    }
    local ok 0
    if !`rc' {
        capture matrix `H' = get(H)
        if !_rc {
            quietly _ms_omit_info e(b)
            mata: st_local("ok", strofreal(_ctools_fvh_check("`H'", st_matrix("r(omit)"))))
        }
        _return restore `rhold'
        if `ok' exit
        * on the whole sample, from e(sample)
        tempvar again
        quietly generate byte `again' = e(sample)
        local touse `again'
    }
    else _return restore `rhold'
    ereturn post `b0' `V0' `cns0', buildfvinfo esample(`touse') `opts'
end

capture mata: mata drop _ctools_fvh_parse()
capture mata: mata drop _ctools_fvh_fvars()
capture mata: mata drop _ctools_fvh_groups()
capture mata: mata drop _ctools_fvh_get()
capture mata: mata drop _ctools_fvh_put()
capture mata: mata drop _ctools_fvh_check()
mata:
/* The factor variables of each term of terms (as syntax varlist(fv) leaves
 * them): one pointer per term with factor parts, to its variables. The
 * parts of an interaction without an operator are factors, c. parts are
 * not. fail is set to 1 on a form not read here (time-series operators,
 * i(numlist)., a variable that is not there). */
pointer(string rowvector) rowvector _ctools_fvh_parse(string scalar terms, real scalar fail)
{
    string rowvector tok, parts, grp
    string scalar p, op, v
    real scalar i, j, dot, isfac
    pointer(string rowvector) rowvector groups

    fail = 0
    tok = tokens(terms)
    groups = J(1, 0, NULL)
    for (i = 1; i <= cols(tok); i++) {
        if (ustrregexm(tok[i], "[()]") &
            !ustrregexm(tok[i], "^ib\((first|last|freq)\)\.[A-Za-z_][A-Za-z0-9_]*$")) {
            fail = 1
            return(groups)
        }
        parts = tokens(subinstr(tok[i], "#", " "))
        grp = J(1, 0, "")
        for (j = 1; j <= cols(parts); j++) {
            p = parts[j]
            dot = strrpos(p, ".")
            if (!dot) {
                v = p
                isfac = (cols(parts) > 1)
            }
            else {
                op = strlower(substr(p, 1, dot - 1))
                v = substr(p, dot + 1, .)
                if (op == "c" | op == "co") isfac = 0
                else if (ustrregexm(op, "^(i|i[0-9]+|ib[0-9]+|ibn|ib\((first|last|freq)\)|[0-9]+|[0-9]+b|b[0-9]+)$")) isfac = 1
                else {
                    fail = 1
                    return(groups)
                }
            }
            if (!ustrregexm(v, "^[A-Za-z_][A-Za-z0-9_]*$") | _st_varindex(v) >= .) {
                fail = 1
                return(groups)
            }
            if (isfac & !anyof(grp, v)) grp = grp, v
        }
        if (cols(grp)) groups = groups, &(grp[.])
    }
    return(groups)
}

/* The factor variables of terms, each once ("?" for a form not read) */
string scalar _ctools_fvh_fvars(string scalar terms)
{
    pointer(string rowvector) rowvector groups
    string rowvector vars
    real scalar fail, i, k

    groups = _ctools_fvh_parse(terms, fail)
    if (fail) return("?")
    vars = J(1, 0, "")
    for (i = 1; i <= cols(groups); i++) {
        for (k = 1; k <= cols(*groups[i]); k++) {
            if (!anyof(vars, (*groups[i])[k])) vars = vars, (*groups[i])[k]
        }
    }
    return(invtokens(vars))
}

/* The groups of factor variables of terms (one per term with factor parts;
 * a group another holds is dropped) for ctools_fv_hrows: sets the caller's
 * locals __fvh_ok and __fvh_append and makes <stub>_hvar (each variable's
 * position among the plugin's variables: varlist, then __fvh_append) and
 * <stub>_hterm (a row of 1-based positions in <stub>_hvar per group) */
void _ctools_fvh_groups(string scalar terms, string scalar varlist, string scalar stub)
{
    string rowvector plug, vars, app
    string scalar v
    real rowvector keep, pos, at
    real matrix term
    real scalar i, j, k, g, P, G, sub, fail
    pointer(string rowvector) rowvector groups

    groups = _ctools_fvh_parse(terms, fail)
    G = cols(groups)
    if (fail | !G) return
    /* the cells of the larger group show every cell of the smaller */
    keep = J(1, G, 1)
    for (i = 1; i <= G; i++) {
        for (j = 1; j <= G; j++) {
            if (i == j | !keep[j]) continue
            sub = 1
            for (k = 1; k <= cols(*groups[i]); k++) sub = sub & anyof(*groups[j], (*groups[i])[k])
            if (sub & (cols(*groups[i]) < cols(*groups[j]) | i > j)) {
                keep[i] = 0
                break
            }
        }
    }
    plug = tokens(varlist)
    vars = J(1, 0, "")
    app = J(1, 0, "")
    P = 0
    for (i = 1; i <= G; i++) {
        if (!keep[i]) continue
        P = max((P, cols(*groups[i])))
        for (k = 1; k <= cols(*groups[i]); k++) {
            v = (*groups[i])[k]
            if (!anyof(vars, v)) vars = vars, v
        }
    }
    /* (FVH_MAXP in src/ctools_fvinfo.c) */
    if (P > 32) return
    pos = J(1, cols(vars), .)
    for (k = 1; k <= cols(vars); k++) {
        at = (cols(plug) ? selectindex(plug :== vars[k]) : J(1, 0, .))
        if (cols(at)) pos[k] = at[1]
        else {
            app = app, vars[k]
            pos[k] = cols(plug) + cols(app)
        }
    }
    term = J(sum(keep), P, 0)
    g = 0
    for (i = 1; i <= G; i++) {
        if (!keep[i]) continue
        g++
        for (k = 1; k <= cols(*groups[i]); k++) {
            term[g, k] = selectindex(vars :== (*groups[i])[k])
        }
    }
    st_matrix(stub + "_hvar", pos)
    st_matrix(stub + "_hterm", term)
    st_local("__fvh_append", invtokens(app))
    st_local("__fvh_ok", "1")
}

/* The first n observations of matrix rows (read row by row) of vars, with
 * their variable and value labels and characteristics, into externals
 * (_ctools_fvh_*); _ctools_fvh_put stores them in the current frame */
void _ctools_fvh_get(real scalar n, string scalar rows, string scalar vars)
{
    external real matrix _ctools_fvh_X
    external string rowvector _ctools_fvh_lab, _ctools_fvh_vl
    external pointer(real colvector) rowvector _ctools_fvh_val
    external pointer(string colvector) rowvector _ctools_fvh_txt
    external pointer(string matrix) rowvector _ctools_fvh_chr
    string rowvector v
    real rowvector r
    real colvector values
    string colvector text, ch
    string matrix cm
    real scalar j, k

    v = tokens(vars)
    r = vec(st_matrix(rows)')'
    _ctools_fvh_X = st_data(r[|1 \ n|]', v)
    _ctools_fvh_lab = _ctools_fvh_vl = J(1, cols(v), "")
    _ctools_fvh_val = J(1, cols(v), NULL)
    _ctools_fvh_txt = J(1, cols(v), NULL)
    _ctools_fvh_chr = J(1, cols(v), NULL)
    for (j = 1; j <= cols(v); j++) {
        _ctools_fvh_lab[j] = st_varlabel(v[j])
        ch = st_dir("char", v[j], "*")
        cm = J(rows(ch), 2, "")
        for (k = 1; k <= rows(ch); k++) {
            cm[k, 1] = ch[k]
            cm[k, 2] = st_global(v[j] + "[" + ch[k] + "]")
        }
        _ctools_fvh_chr[j] = &(cm[., .])
        _ctools_fvh_vl[j] = st_varvaluelabel(v[j])
        if (_ctools_fvh_vl[j] == "") continue
        if (!st_vlexists(_ctools_fvh_vl[j])) {
            _ctools_fvh_vl[j] = ""
            continue
        }
        st_vlload(_ctools_fvh_vl[j], values, text)
        _ctools_fvh_val[j] = &(values[.])
        _ctools_fvh_txt[j] = &(text[.])
    }
}

void _ctools_fvh_put(string scalar vars)
{
    external real matrix _ctools_fvh_X
    external string rowvector _ctools_fvh_lab, _ctools_fvh_vl
    external pointer(real colvector) rowvector _ctools_fvh_val
    external pointer(string colvector) rowvector _ctools_fvh_txt
    external pointer(string matrix) rowvector _ctools_fvh_chr
    string rowvector v
    string matrix cm
    real scalar j, k

    v = tokens(vars)
    st_addobs(rows(_ctools_fvh_X))
    for (j = 1; j <= cols(v); j++) {
        (void) st_addvar("double", v[j])
        st_varlabel(v[j], _ctools_fvh_lab[j])
        cm = *_ctools_fvh_chr[j]
        for (k = 1; k <= rows(cm); k++) st_global(v[j] + "[" + cm[k, 1] + "]", cm[k, 2])
        if (_ctools_fvh_vl[j] == "") continue
        if (!st_vlexists(_ctools_fvh_vl[j])) {
            st_vlmodify(_ctools_fvh_vl[j], *_ctools_fvh_val[j], *_ctools_fvh_txt[j])
        }
        st_varvaluelabel(v[j], _ctools_fvh_vl[j])
    }
    st_store(., v, _ctools_fvh_X)
}

/* 1 when H (from buildfvinfo) is the whole sample's: a zero row exactly
 * for each omitted or base column (omit, from _ms_omit_info), the identity
 * on the kept columns, and integers (exact combinations) elsewhere */
real scalar _ctools_fvh_check(string scalar Hname, real rowvector omit)
{
    real matrix H
    real rowvector kix, dix
    real scalar n

    H = st_matrix(Hname)
    n = cols(omit)
    if (rows(H) != n | cols(H) != n | !n) return(0)
    if (hasmissing(H)) return(0)
    if (any(H :!= round(H))) return(0)
    kix = selectindex(omit :== 0)
    dix = selectindex(omit :!= 0)
    if (!cols(kix)) return(0)
    if (cols(dix)) {
        if (any(H[dix, .] :!= 0)) return(0)
    }
    if (any(H[kix, kix] :!= I(cols(kix)))) return(0)
    return(1)
}
end

* ctools: estimated terms and base/omitted placeholders of an fvexpand-ed list
* names() is an fvexpand result. A term is a placeholder, not estimated, only
* when every #-component carries a base (b.) or omitted (o.) marker:
* 1b.a#2.b and 0b.foreign#c.weight are estimable, 1b.a#1b.b and 1b.a#co.x
* are not. vars(), when given, is the fvrevar list for the same terms.
* Returns r(base) (one 0/1 flag per term, 1 = placeholder), r(names) and
* r(vars) (the estimated terms and their variables).
program define _ctools_fvsplit, rclass
    version 14.1
    syntax [, NAMES(string) VARS(string)]
    local has_vars = (`"`vars'"' != "")
    local flags
    local kept_names
    local kept_vars
    foreach name of local names {
        if `has_vars' gettoken var vars : vars
        local base = 1
        local parts : subinstr local name "#" " ", all
        foreach part of local parts {
            if !regexm("`part'", "[bo][LFDSc0-9]*\.") local base = 0
        }
        local flags `flags' `base'
        if !`base' {
            local kept_names `kept_names' `name'
            if `has_vars' local kept_vars `kept_vars' `var'
        }
    }
    return local base `flags'
    return local names `kept_names'
    return local vars `kept_vars'
end

* _ctools_group — group identifiers from the ctools plugin, in place of egen group()
* 
* Usage:  _ctools_group varlist [if] [in], generate(newvar) [label]
* _ctools_group varlist [if] [in], count [strict]
* strict returns plugin errors instead of sorting in Stata.
* 
* Numbers the distinct values of varlist 1, 2, ... in sort order, as
* egen group() does: observations excluded by if/in, or with a missing value
* in any variable of varlist (string "" counts as missing), get missing. The
* new variable is a long labeled "group(varlist)". label also defines a value
* label named after the new variable, with egen group(, label)'s text for
* each group. count only counts the groups. Returns r(N_groups), and with
* label r(reps), one observation number of each group in group order.
* 
* The plugin reads, sorts and numbers the keys. Stata numbers them by sorting
* only when the plugin is unavailable or cannot read a key (strL text over
* 2,045 bytes).

program define _ctools_group, rclass
    version 14.1
    syntax varlist [if] [in], [GENerate(name) LABel COUNT STRICT]
    if ("`generate'" == "") == ("`count'" == "") | ("`label'" != "" & "`generate'" == "") {
        di as error "_ctools_group: specify generate() [label] or count"
        exit 198
    }
    if "`generate'" != "" {
        confirm new variable `generate'
        if "`label'" != "" {
            capture label list `generate'
            if !_rc {
                di as error "default label `generate' already defined"
                exit 110
            }
        }
    }
    local nkeys : word count `varlist'

    local rc = 199
    capture _ctools_load
    if !_rc {
        capture program ctools_plugin, plugin using("`__ctools_plugin'")
        if _rc == 0 | _rc == 110 local rc = 0
    }
    capture confirm number 0
    if !`rc' {
        _ctools_strw `varlist'
        local out ""
        if "`generate'" != "" {
            * The plugin writes every observation of the range, so without in
            * the variable is created without initial values.
            if `"`in'"' == "" mata: (void) st_addvar("long", st_local("generate"), 1)
            else quietly generate long `generate' = .
            local out "out"
        }
        local reps = cond("`label'" != "", "reps", "")
        * Stata answers an if one observation at a time. Without one the
        * plugin skips the check; an if that names a numeric variable (the
        * callers' touse) passes that variable last, as a sample marker the
        * plugin reads in parallel. Any other if is marked first, unless in
        * limits the range (marking covers every observation); that marker is
        * the last variable until it is dropped, which is then free.
        local select "skipif"
        local marker ""
        local marked ""
        local ifcond ""
        if `"`if'"' != "" {
            local select "touse"
            local marker = strtrim(substr(`"`if'"', 3, .))
            capture confirm numeric variable `marker', exact
            if _rc | wordcount(`"`marker'"') != 1 {
                local marker ""
                if `"`in'"' == "" {
                    tempvar marker
                    capture mark `marker' `if'
                    local rc = _rc
                    local marked `marker'
                }
                else {
                    local select ""
                    local ifcond `"`if'"'
                }
            }
        }
        local ctools_group_reps ""
        if !`rc' {
            capture plugin call ctools_plugin `varlist' `generate' `marker' `ifcond' `in', ///
                "group nkeys=`nkeys' `out' `reps' `select'"
            local rc = _rc
        }
        if "`marked'" != "" capture drop `marked'
        * Every failure, Break included, drops the unfilled output variable.
        if `rc' & "`generate'" != "" capture drop `generate'
        if `rc' == 1 exit 1
        if `rc' == 134 {
            di as error "too many values for {bf:label define}"
            exit 134
        }
        if !`rc' {
            local n_groups = scalar(_ctools_group_n)
            local group_reps `"`ctools_group_reps'"'
        }
        capture scalar drop _ctools_group_n
    }
    if `rc' & "`strict'" != "" exit `rc'
    if `rc' {
        _ctools_group_sort `varlist' `if' `in', generate(`generate') `count' `label'
        local n_groups = r(N_groups)
        local group_reps `"`r(reps)'"'
    }

    if "`generate'" != "" {
        if udstrlen("group(`varlist')") > 80 {
            note `generate' : group(`varlist')
            label variable `generate' "see notes"
        }
        else {
            label variable `generate' "group(`varlist')"
        }
        if "`label'" != "" {
            if `n_groups' > 0 {
                mata: _ctools_group_label(st_local("varlist"), st_local("group_reps"), ///
                    st_local("generate"))
            }
            capture label list `generate'
            if !_rc label values `generate' `generate'
        }
    }
    return scalar N_groups = `n_groups'
    * label: the observation number of one observation of each group
    if "`label'" != "" return local reps `"`group_reps'"'
end

* Number groups by sorting in Stata (the data and their sort order are restored).
program define _ctools_group_sort, rclass sortpreserve
    syntax varlist [if] [in], [GENerate(name) COUNT LABel]
    marksample touse, strok
    tempvar order g
    quietly generate long `order' = _n
    sort `touse' `varlist' `order'
    quietly by `touse' `varlist': generate long `g' = (_n == 1) if `touse'
    quietly replace `g' = sum(`g') if `touse'
    quietly summarize `g', meanonly
    return scalar N_groups = cond(r(N), r(max), 0)
    if "`label'" != "" {
        mata: _ctools_group_firsts(st_local("g"), st_local("order"))
        return local reps `"`__reps'"'
    }
    if "`generate'" != "" rename `g' `generate'
end

mata:
/* Original observation number of the first observation of each group. */
void _ctools_group_firsts(string scalar g, string scalar order)
{
    real colvector id, obs, previous, first

    id = st_data(., g)
    obs = st_data(., order)
    st_local("__reps", "")
    if (rows(id) == 0) return
    previous = (rows(id) > 1 ? (. \ id[|1 \ rows(id) - 1|]) : .)
    first = selectindex(id :< . :& (id :!= previous))
    if (rows(first)) st_local("__reps", invtokens(strofreal(obs[first], "%12.0g")'))
}

/*
    Value label of egen group(varlist), label for groups 1..G, from one
    observation of each group (reps, in group order). Each variable
    contributes, separated by spaces: a string's value; a numeric value's
    label text when its value label defines one, otherwise the value
    ("%18.0g" for integers, "%9.0g" or "%9,0g" otherwise). Text is cut to 32
    characters and trimmed, and a string's NUL bytes become \0, which is what
    egen group() does when called under version 16 or earlier, as the ctools
    ado files are.
*/
void _ctools_group_label(string scalar varlist, string scalar reps, string scalar lname)
{
    real rowvector v
    real colvector obs, s
    real scalar i, j
    string scalar fmt, vl
    string colvector x, y

    v = st_varindex(tokens(varlist))
    obs = strtoreal(tokens(reps))'
    if (rows(obs) > 65536) {
        errprintf("too many values for {bf:label define}\n")
        exit(134)
    }
    fmt = (st_global("c(dp)") == "comma" ? "%9,0g" : "%9.0g")
    for (j = 1; j <= cols(v); j++) {
        if (st_isnumvar(v[j])) {
            s = st_data(obs, v[j])
            x = J(rows(s), 1, "")
            vl = st_varvaluelabel(v[j])
            if (vl != "") {
                if (st_vlexists(vl)) x = ustrtrim(usubstr(st_vlmap(vl, s), 1, 32))
            }
            for (i = 1; i <= rows(s); i++) {
                if (x[i] == "") x[i] = strofreal(s[i], (s[i] != trunc(s[i]) ? fmt : "%18.0g"))
            }
        }
        else {
            x = st_sdata(obs, v[j])
            x = usubinstr(x, char(0), "\0", .)
            x = ustrtrim(usubstr(x, 1, 32))
        }
        y = (j == 1 ? x : y :+ " " :+ x)
    }
    st_vlmodify(lname, 1::rows(y), y)
}
end

* Shared plugin loader and identity contract
program define _ctools_load
    version 14.1
    * Not rclass, and findfile's r() is undone, so the caller's r() survives;
    * identity comes back through c_local.
    local __os = c(os)
    local __machine = c(machine_type)
    local __is_mac = 0
    if "`__os'" == "MacOSX" {
        local __is_mac = 1
    }
    else if strpos(lower("`__machine'"), "mac") > 0 {
        local __is_mac = 1
    }

    local __plugin = ""
    if "`__os'" == "Windows" {
        local __plugin "ctools_windows.plugin"
    }
    else if `__is_mac' {
        local __is_arm = 0
        if strpos(lower("`__machine'"), "apple") > 0 | strpos(lower("`__machine'"), "arm") > 0 | strpos(lower("`__machine'"), "silicon") > 0 {
            local __is_arm = 1
        }
        if `__is_arm' == 0 & !strpos(lower("`__machine'"), "intel") & !strpos(lower("`__machine'"), "x86") {
            tempfile __archfile
            quietly shell uname -m > "`__archfile'" 2>&1
            tempname __fh
            file open `__fh' using "`__archfile'", read text
            file read `__fh' __archline
            file close `__fh'
            capture erase "`__archfile'"
            if strpos("`__archline'", "arm64") > 0 {
                local __is_arm = 1
            }
        }
        if `__is_arm' {
            local __plugin "ctools_mac_arm.plugin"
        }
        else {
            local __plugin "ctools_mac_x86.plugin"
        }
    }
    else if "`__os'" == "Unix" {
        local __plugin "ctools_linux.plugin"
    }
    else {
        local __plugin "ctools.plugin"
    }

    * The ado/plugin argument protocol, stamped from config/release.json.
    local __ado_protocol "12"
    local __reinstall `"net install ctools, from("https://raw.githubusercontent.com/mdroste/stata-ctools/main/build") replace"'

    tempname __rhold
    _return hold `__rhold'
    capture findfile `__plugin'
    local __found = (_rc == 0)
    local __path `"`r(fn)'"'
    _return restore `__rhold'
    local __wanted "`__plugin'"
    if !`__found' & "`__plugin'" != "ctools.plugin" local __plugin "ctools.plugin"
    capture program ctools_plugin, plugin using("`__plugin'")
    local __load_rc = _rc
    if `__load_rc' != 0 & `__load_rc' != 110 {
        di as error "ctools: could not load the plugin `__plugin'"
        di as error `"  Stata reports c(os) "`__os'" and c(machine_type) "`__machine'"; ctools selected `__wanted'."'
        if `__found' di as error `"  The plugin file is `__path'."'
        else di as error "  `__wanted' was not found on the ado-path; reinstall ctools."
        di as error "  Stata's plugin loader reported:"
        capture noisily program ctools_plugin, plugin using("`__plugin'")
        if "`__os'" == "Unix" & !`__is_mac' {
            di as error "  The distribution Linux plugin needs x86-64 and glibc 2.17 or later; OpenMP is linked statically."
            di as error "  Run ldd -r on the plugin to inspect missing libraries or symbols."
        }
        else if `__is_mac' {
            di as error "  On macOS, check that the plugin is the notarized ctools release and is not quarantined."
        }
        di as error "  See https://github.com/mdroste/stata-ctools/blob/main/docs/INSTALLATION.md#troubleshooting"
        exit `__load_rc'
    }
    local ctools_plugin_hdfe_screen
    local ctools_plugin_hdfe_markout
    local ctools_plugin_hdfe_fvlevels
    capture plugin call ctools_plugin, "version"
    local __id_rc = _rc
    if `__id_rc' | "`ctools_plugin_protocol'" != "`__ado_protocol'" {
        local __has = cond("`ctools_plugin_protocol'" == "", "none", "`ctools_plugin_protocol'")
        di as error "ctools: the plugin `__plugin' does not match the installed ado files."
        local __ident = cond("`ctools_plugin_version'" == "", "", " (plugin version `ctools_plugin_version', revision `ctools_plugin_revision')")
        di as error "  The ado files need plugin protocol `__ado_protocol'; the loaded plugin reports `__has'`__ident'."
        di as error "  Reinstall ctools so its ado files and plugins come from the same release:"
        di as error `"    `__reinstall'"'
        di as error "  Then restart Stata, because a plugin stays loaded until Stata exits."
        exit 9
    }
    * Stata keeps a loaded plugin until it exits: ctools, update checks this
    * (Windows cannot replace a loaded plugin file)
    global CTOOLS_PLUGIN_LOADED 1
    c_local __ctools_plugin "`__plugin'"
    c_local __ctools_plugin_version "`ctools_plugin_version'"
    c_local __ctools_plugin_revision "`ctools_plugin_revision'"
    c_local __ctools_plugin_protocol "`ctools_plugin_protocol'"
    c_local __ctools_plugin_hdfe_screen = ("`ctools_plugin_hdfe_screen'" == "1")
    c_local __ctools_plugin_hdfe_markout = ("`ctools_plugin_hdfe_markout'" == "1")
    c_local __ctools_plugin_hdfe_fvlevels = ("`ctools_plugin_hdfe_fvlevels'" == "1")
    capture confirm number 0
end

* Protect caller scalars and matrices while the fixed-name plugin interface runs.
* The saved objects live only until the
* matching restore, including across nested invocations of the same command.
program define _ctools_protect
    version 14.1
    args command holder
    if "`command'" == "restore" {
        if "`holder'" == "" exit
        mata: _ctools_putback(`holder')
        mata: mata drop `holder'
        exit
    }
    local scalars
    local matrices
    foreach prefix in _`command'_ __`command'_ {
        local ss : all scalars "`prefix'*"
        local mm : all matrices "`prefix'*"
        local scalars `scalars' `ss'
        local matrices `matrices' `mm'
    }
    if "`scalars'`matrices'" == "" {
        c_local __ct_saved
        exit
    }
    * Only allocate storage on collisions. Reserve a distinct Mata name even
    * when a nested command has the same Stata temporary name.
    local i 0
    local busy 1
    while `busy' {
        local ++i
        local holder _ctools_backup_`i'
        mata: st_local("busy", strofreal(findexternal(st_local("holder")) != NULL))
    }
    mata: `holder' = _ctools_getbackup(tokens(st_local("scalars")), tokens(st_local("matrices")))
    c_local __ct_saved `holder'
end

capture mata: mata drop _ctools_getbackup()
capture mata: mata drop _ctools_putback()
mata:
transmorphic scalar _ctools_getbackup(string rowvector ss, string rowvector mm)
{
    transmorphic scalar saved
    real scalar i
    saved = asarray_create()
    asarray(saved, "scalars", ss)
    asarray(saved, "matrices", mm)
    for (i=1; i<=cols(ss); i++) {
        if (length(st_numscalar(ss[i]))) asarray(saved, "s"+ss[i], st_numscalar(ss[i]))
        else asarray(saved, "s"+ss[i], st_strscalar(ss[i]))
    }
    for (i=1; i<=cols(mm); i++) {
        asarray(saved, "m"+mm[i], st_matrix(mm[i]))
        asarray(saved, "r"+mm[i], st_matrixrowstripe(mm[i]))
        asarray(saved, "c"+mm[i], st_matrixcolstripe(mm[i]))
    }
    return(saved)
}
void _ctools_putback(transmorphic scalar saved)
{
    string rowvector ss, mm
    real scalar i
    transmorphic matrix value
    ss = asarray(saved, "scalars")
    mm = asarray(saved, "matrices")
    for (i=1; i<=cols(ss); i++) {
        value = asarray(saved, "s"+ss[i])
        if (eltype(value) == "real") st_numscalar(ss[i], value)
        else st_strscalar(ss[i], value)
    }
    for (i=1; i<=cols(mm); i++) {
        st_matrix(mm[i], asarray(saved, "m"+mm[i]))
        st_matrixrowstripe(mm[i], asarray(saved, "r"+mm[i]))
        st_matrixcolstripe(mm[i], asarray(saved, "c"+mm[i]))
    }
}
end

* _ctools_strw — set string width metadata for ctools flat buffer optimization
* 
* Usage:  _ctools_strw varlist
* 
* Sets local __ctools_strw in CALLER's scope containing comma-separated
* string variable widths (0 = numeric or strL, >0 = str width e.g. 17 for str17).
* The ctools C plugin reads this local automatically via SF_macro_use
* to enable flat buffer string I/O (eliminates per-string strlen, memcpy,
* and arena atomic CAS overhead).
* 
* Example:
* _ctools_strw `allvars'
* plugin call ctools_plugin `allvars', "mycommand args"
* * C plugin automatically detects __ctools_strw local

capture mata: mata drop _ctools_strw_list()
mata:
void _ctools_strw_list()
{
    string rowvector names, widths
    string scalar type
    real scalar j

    names = tokens(st_local("varlist"))
    widths = J(1, cols(names), "0")
    for (j = 1; j <= cols(names); j++) {
        type = st_vartype(names[j])
        if (substr(type, 1, 3) == "str" & type != "strL")
            widths[j] = substr(type, 4, .)
    }
    st_local("__strw", invtokens(widths, ","))
}
end

program define _ctools_strw
    syntax varlist
    mata: _ctools_strw_list()
    c_local __ctools_strw `__strw'
end

* ctools: the timing breakdown that verbose displays
* _ctools_timing <title> [, C(rows) CTOTal(#) STata(rows) WALL(#) INFO(rows)
*     THReads(#) OPENmp(#)]
* draws the layout every ctools command uses for verbose:
*
*     -------------------------------------------------------
*     <title> timing breakdown:
*     -------------------------------------------------------
*       C plugin internals:
*         Data load:                0.0012 sec
*       -----------------------------------------------------
*         C plugin total:           0.0012 sec
*
*       Stata overhead:
*         Pre-plugin setup:         0.0010 sec
*       -----------------------------------------------------
*         Stata overhead total:     0.0010 sec
*     -------------------------------------------------------
*         Wall clock total:         0.0022 sec
*     -------------------------------------------------------
*
*       Observations:             2000
*
*       Thread diagnostics:
*         OpenMP enabled:                1
*         Max threads available:        16
*     -------------------------------------------------------
*
* c() and stata() hold "label" seconds pairs; each seconds is one number
* (empty or missing shows as 0), optionally followed by a note in
* parentheses shown after it, as in "IRLS loop" 0.31 "(5 iterations)". A
* label that starts with spaces is part of the row above it: it is indented
* by those spaces and left out of the section total. ctotal() defaults to the sum of the C rows and wall() to the
* two totals; give them when the rows do not add up to the measured total.
* The C section is shown when c() or ctotal() is given, the Stata section
* when stata() is. info() holds "label" "value" pairs shown below the totals,
* and threads() (with openmp()) adds the thread diagnostics. Display only:
* r(), s() and e() are left alone.
program define _ctools_timing
    version 14.1
    syntax anything(name=title) [, C(string asis) CTOTal(string) STata(string asis) ///
        WALL(string) INFO(string asis) THReads(string) OPENmp(string)]
    local csum 0
    local ssum 0
    di as text ""
    di as text "{hline 55}"
    di as text `"`title' timing breakdown:"'
    di as text "{hline 55}"
    local hasc = `"`c'"' != "" | "`ctotal'" != ""
    if `hasc' {
        di as text "  C plugin internals:"
        _ctools_timing_rows csum `c'
        if "`ctotal'" == "" local ctotal `csum'
        di as text "  {hline 53}"
        _ctools_timing_rows csum "C plugin total" `ctotal'
    }
    if `"`stata'"' != "" {
        if `hasc' di as text ""
        di as text "  Stata overhead:"
        _ctools_timing_rows ssum `stata'
        di as text "  {hline 53}"
        _ctools_timing_rows ssum "Stata overhead total" `ssum'
    }
    if "`wall'" == "" local wall = `csum' + `ssum'
    di as text "{hline 55}"
    _ctools_timing_rows wall "Wall clock total" `wall'
    di as text "{hline 55}"
    if `"`info'"' != "" {
        di as text ""
        while `"`info'"' != "" {
            gettoken label info : info
            gettoken value info : info
            di as text `"  `label':"' _col(29) as result `"`value'"'
        }
    }
    if "`threads'" != "" {
        di as text ""
        di as text "  Thread diagnostics:"
        if "`openmp'" != "" di as text "    OpenMP enabled:" _col(29) as result %8.0f `openmp'
        di as text "    Max threads available:" _col(29) as result %8.0f `threads'
        di as text "{hline 55}"
    }
end

* _ctools_timing_rows <total> ["label" seconds ["(note)"] ...] shows the rows
* of one section and puts the sum of its top-level seconds in the caller's
* <total>.
program define _ctools_timing_rows
    version 14.1
    gettoken total 0 : 0
    local sum 0
    while `"`0'"' != "" {
        gettoken label 0 : 0
        gettoken value 0 : 0
        if "`value'" == "" | "`value'" == "." local value 0
        local note
        gettoken next rest : 0
        if substr(`"`next'"', 1, 1) == "(" {
            local note `"  `next'"'
            local 0 `"`rest'"'
        }
        local name = strltrim(`"`label'"')
        local indent = strlen(`"`label'"') - strlen(`"`name'"')
        if !`indent' local sum = `sum' + `value'
        di as text _col(`=5 + `indent'') `"`name':"' _col(29) as result %8.4f `value' ///
            " sec" as text `"`note'"'
    }
    c_local `total' `sum'
end
* ctools-helpers:end
