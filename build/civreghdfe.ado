*! version 1.7.2 20261230 github.com/mdroste/stata-ctools
*! original: ivreghdfe 1.1.4 (November 29, 2025) by Sergio Correia
*! original: ivreg2 4.1.12 (August 14, 2024) by Christopher F Baum, Mark E Schaffer, and Steven Stillman
*! original: see help civreghdfe for details

* An error or a Break leaves no internal scalars, matrices or retained
* bootstrap data behind
program define civreghdfe, eclass byable(onecall)
    version 14.1
    _ctools_protect civreghdfe
    local __ct_by
    if _by() local __ct_by by `_byvars' `_byrc0':
    nobreak {
        capture noisily break version `=_caller()': `__ct_by' _civreghdfe_run `macval(0)'
        local __ct_rc = _rc
        if "`__ct_saved'" != "" _ctools_protect restore `__ct_saved'
    }
    exit `__ct_rc'
end

program define _civreghdfe_run, eclass byable(onecall)
    version 14.1
    local __by
    if _by() local __by by `_byvars' `_byrc0':
    capture noisily `__by' _civreghdfe_impl `macval(0)'
    local rc = _rc
    if `rc' {
        if "`__publishing'" != "" ereturn clear
        if "`__pending'" != "" {
            nobreak {
                * Only these exact names were reserved by this invocation.
                * Restore any equation replaced before the failure.
                quietly estimates dir
                local __current `r(names)'
                while "`__pending'" != "" {
                    gettoken __eq __pending : __pending
                    gettoken __old __pending : __pending
                    if `: list __eq in __current' capture estimates drop `__eq'
                    if "`__old'" != "." {
                        quietly estimates restore `__old', drop
                        quietly estimates store `__eq'
                        ereturn clear
                    }
                }
            }
        }
        capture _civreghdfe_bs_release
        capture _ctools_cleanup civreghdfe
        exit `rc'
    }
end

program define _civreghdfe_impl, eclass byable(recall)
    version 14.1

    * Replay: civreghdfe without a variable list redisplays the results,
    * with ivreg2's replay options; by: is refused, as in ivreg2
    if replay() {
        if _by() {
            di as error "invalid syntax - cannot use by with replay"
            exit 601
        }
        syntax [, VERsion *]
        if "`version'" != "" {
            if `"`options'"' != "" error 198
            _ctools_load
            di as text "civreghdfe `__ctools_plugin_version'"
            ereturn clear
            _civreghdfe_identity `__ctools_plugin_version'
            exit
        }
        if "`e(ctools_cmd)'" == "civreghdfe" & inlist("`e(cmd)'","ivreghdfe","ivreg2") {
            `e(cmd)' `0'
            exit
        }
        if `"`e(cmd)'"' != "civreghdfe" error 301
        syntax [, FIRST FFIRst RF SFIRST dropfirst droprf dropsfirst Level(cilevel) ///
            noHEader noFOoter EForm(string) PLUS NOOMITted vsquish NOEMPtycells ///
            BASElevels ALLBASElevels NOWILDtable]

        * a stored first-stage, reduced-form or system equation (restored
        * with estimates restore) is shown as ivreg2 shows it
        if inlist("`e(model)'", "first", "rf", "sfirst") {
            local dispopt `noomitted' `vsquish' `noemptycells' `baselevels' `allbaselevels' `plus'
            if `"`eform'"' != "" local dispopt `dispopt' eform(`eform')
            _civreghdfe_dispsf, level(`level') dispopt(`dispopt')
            exit
        }
        * the collinearity and duplicates warnings, as ivreg2 repeats them
        if "`e(dups)'" != "" {
            di as text "Warning - duplicate variables detected"
            di as text "Duplicates:" _col(16) "`e(dups)'"
        }
        if "`e(collin)'" != "" {
            di as text "Warning - collinearities detected"
            di as text "Vars dropped:" _col(16) "`e(collin)'"
        }
        local dispopt `noomitted' `vsquish' `noemptycells' `baselevels' `allbaselevels' `plus'
        if `"`eform'"' != "" local dispopt `dispopt' eform(`eform')
        local __stored
        if "`dropsfirst'" == "" local __stored `e(sfirsteq)'
        if "`droprf'" == "" local __stored `__stored' `e(rfeq)'
        if "`dropfirst'" == "" local __stored `__stored' `e(firsteqs)'
        _civreghdfe_disp, `first' `ffirst' `rf' `sfirst' level(`level') `header' `footer' ///
            dispopt(`dispopt') stored(`__stored') `nowildtable'
        * drop*: the stored first-stage, reduced-form and system equations
        * are dropped and their names cleared, as ivreg2 does
        foreach __d in "dropfirst firsteqs" "droprf rfeq" "dropsfirst sfirsteq" {
            gettoken __o __m : __d
            local __m = strtrim("`__m'")
            if "``__o''" != "" & "`e(`__m')'" != "" {
                foreach __eq in `e(`__m')' {
                    capture estimates drop `__eq'
                }
                ereturn local `__m'
            }
        }
        exit
    }

    * Start wall clock timer immediately
    quietly _ctools_clock __ct_lap97

    * e(cmdline) is the command as typed: syntax below reuses `0' for the
    * variable specification alone
    local cmdline `"civreghdfe `0'"'
    local reference_args `"`0'"'
    * The options as typed, for the second pass after ivreg2's collinearity
    * rules (below)
    _parse comma __civ_lhs __civ_opts : 0
    * wildbootstrap or wildbootstrap(wildopts) is taken out of the options
    * before syntax (it is given with or without options)
    _civreghdfe_wild_opt `__civ_opts'
    if `__wild' local 0 `"`__civ_lhs' , `__wild_rest'"'
    * reghdfe's verbose(#), which ivreghdfe passes on: a positive level is
    * civreghdfe's verbose
    _civreghdfe_verbose_opt , `__wild_rest'
    if `__verb_given' local 0 `"`__civ_lhs' , `__verb_rest'"'

    * Parse syntax
    * Basic syntax: civreghdfe depvar (endogvars = instruments) [exogvars], absorb() [options]
    * absorb() is optional - without it, runs as regular IV (no FE absorption)
    syntax anything(name=0 equalok) [if] [in] [aw fw pw iw/], ///
        [Absorb(string) ///
        vce(string) ///
        FEVCE(string) ///
        Robust ///
        CLuster(varlist) ///
        TOLerance(real 1e-8) ///
        MAXiter(real 16000) ///
        ITERATE(string) ///
        Verbose ///
        FIRST ///
        FFIRst ///
        RF ///
        SMall ///
        LIML ///
        FULLER(real 0) ///
        Kclass(real 0) ///
        GMM2s ///
        CUE ///
        COVIV ///
        BW(string) ///
        KERNEL(string) ///
        DKRAAY(integer 0) ///
        KIEFER ///
        CENTer ///
        B0(string) ///
        RESiduals(name) ///
        RESiduals2 ///
        NOConstant ///
        Level(string) ///
        noHEader ///
        noFOoter ///
        noOUTput ///
        TItle(string) ///
        SUBtitle(string) ///
        DEPname(string) ///
        noid ///
        ORThog(varlist fv ts) ///
        ENDOGtest(varlist fv ts) ///
        REDundant(varlist fv ts) ///
        PARTial(string) ///
        FWL(string) ///
        DOFminus(integer 0) ///
        SDOFminus(integer 0) ///
        NOPARTIALsmall ///
        EForm(string) ///
        PLUS ///
        NOOMITted ///
        OMITted ///
        VSQuish ///
        NOEMPtycells ///
        BASElevels ///
        ALLBASElevels ///
        SAVEFirst ///
        SAVEFPrefix(string) ///
        SAVERF ///
        SAVERFPrefix(string) ///
        SAVESFirst ///
        SAVESFPrefix(name) ///
        SMATRIX(string) ///
        WMATRIX(string) ///
        THReads(integer 0) ///
        COEFLegend ///
        CFORMAT(string) ///
        NOCOLLIN ///
        DOFadjustments(string) KEEPSINgletons SFIRST ///
        CIVRERUN CIVCOLLIN(string) CIVECOLLIN(string) CIVDUPS(string) CIVNOFV ///
        CIVINSTD(string) CIVINEXOG(string) CIVEXEXOG(string) ///
        NORETURN NOWILDtable CIVAUX ///
        PSD0 PSDA SW Tvar(varname) Ivar(varname) BVCLEAN FVALL FVSEP USEQR ///
        TEChnique(string) TRAnsform(string) ACCELeration(string) PREConditioner(string) ///
        PRUNE NOSAMPle POOLsize(numlist integer max=1) FASTREGress GROUPVar(name) TIMEit noWARN COMPAT(string)]

    * Stock-Watson changes the moment covariance used throughout IV
    * diagnostics. Let ivreghdfe compute the complete reference contract.
    if "`sw'`compat'" != "" | ("`absorb'" != "" & inlist("`technique'", "lsmr", "lsqr")) {
        if !inlist("`compat'", "", "ivreghdfe", "ivreg2") {
            di as error "compat() must be ivreghdfe or ivreg2"
            exit 198
        }
        if "`compat'" == "ivreg2" & "`absorb'" != "" {
            di as error "absorb() requires compat(ivreghdfe)"
            exit 198
        }
        if "`compat'" == "" local compat ivreghdfe
        if _by() {
            * Preserve the by-group restriction when handing off to another ado.
            if "`in'" != "" error 190
            local group `_byindex' == `=_byindex()'
            if `"`macval(if)'"' != "" {
                gettoken iftoken condition : if
                local group `"(`macval(condition)') & (`group')"'
            }
            if "`weight'" != "" local wspec [`weight'=`exp']
            local reference_args `"`macval(0)' if `macval(group)' `macval(wspec)' `macval(__civ_opts)'"'
        }
        _ctools_reference `compat' `macval(reference_args)'
        ereturn local ctools_cmd civreghdfe
        exit
    }

    * Check observation limit (Stata plugin API limitation)
    if _N > 2147483647 {
        di as error "ctools does not support datasets exceeding 2^31 (2.147 billion) observations"
        di as error "This is a limitation of Stata's plugin API"
        exit 920
    }
    if !inrange(`threads', 0, 256) {
        di as error "civreghdfe: threads() must be between 0 and 256"
        exit 198
    }

    * Do not silently change the implementation of an existing call.
    if "`fastregress'" != "" {
        di as error "fastregress requires compat(ivreghdfe) and absorb()"
        exit 198
    }
    if "`fvall'`fvsep'`useqr'" != "" {
        local __fvref = cond("`absorb'" == "", "ivreg2", "ivreghdfe")
        local __controls = strtrim(itrim("`fvall' `fvsep' `useqr'"))
        di as text "(civreghdfe uses its own expansion and solver. Specify compat(`__fvref') for `__controls'.)"
    }
    if "`poolsize'" != "" di as text "(poolsize() requires absorb() and compat(ivreghdfe) to change memory use)"

    * Freeze incoming-r() qualifiers before parsing helpers replace r().
    * An if that names no r() or s() result goes to marksample as it is,
    * which saves a marker variable (a pass over the data).
    if `"`if'"' != "" & ustrregexm(`"`if'"', "(^|[^A-Za-z0-9_])[rs][(]") {
        tempvar __incoming_sample
        mark `__incoming_sample' `if' `in'
        local if "if `__incoming_sample'"
    }

    * Evaluate a nontrivial weight once, before marksample and helper calls.
    * Reuse the same data on collinearity and fixed-effect refits.
    if "`weight'" != "" {
        local __we = strtrim(`"`exp'"')
        if substr(`"`__we'"', 1, 1) == "=" local __we = strtrim(substr(`"`__we'"', 2, .))
        local __weight_typed `"=`__we'"'
        capture confirm numeric variable `__we', exact
        if _rc {
            tempvar __weight_sample __weight_value
            mark `__weight_sample' `if' `in'
            quietly generate double `__weight_value' = `__we' if `__weight_sample'
            local if "if `__weight_sample'"
            local in
            local exp "= `__weight_value'"
        }
    }

    * level(): checked as cilevel checks it, and remembered as given (with
    * vce(bootstrap) it also sets the bootstrap's level)
    local __cmdlevel `"`level'"'
    _ctools_hdfe_boot level, cmd(civreghdfe) bslevel(`c(level)') bsgiven(0) cmdlevel(`"`level'"')
    local level = r(level)

    * Drop whatever an earlier run left behind, so no stale state is read
    _ctools_cleanup civreghdfe

    * ivreg2's psd0 and psda: the moment covariance S is made positive
    * semidefinite (negative eigenvalues set to zero, or to their absolute
    * values)
    if "`psd0'" != "" & "`psda'" != "" {
        di as error "cannot use psd0 and psda options together"
        exit 198
    }
    local psd_code = cond("`psd0'" != "", 1, cond("`psda'" != "", 2, 0))
    * tvar() and ivar() must name the tsset time and panel variables, which
    * is all ivreg2 accepts
    if "`tvar'" != "" & "`tvar'" != "`_dta[_TStvar]'" {
        di as error "invalid tvar() option - data already -tsset-"
        exit 5
    }
    if "`ivar'" != "" & "`ivar'" != "`_dta[_TSpanel]'" {
        di as error "invalid ivar() option - data already -xtset-"
        exit 5
    }
    * Send explicit MAP sweeps to the same projection engine as creghdfe.
    local __map = (`"`technique'`transform'`acceleration'`preconditioner'"' != "")
    if `__map' {
        _civreghdfe_solver_opts, technique(`technique') transform(`transform') ///
            acceleration(`acceleration') preconditioner(`preconditioner')
        if "`absorb'" == "" local __map 0
    }
    * timeit: the timing breakdown (verbose's)
    local __timeit = ("`timeit'" != "")
    * the Stata phases are timed only for verbose and timeit
    local __lap = ("`verbose'" != "" | `__timeit')
    * iweights, as ivreg2 takes them: without absorb() (reghdfe takes none)
    * and with the homoskedastic VCE only
    if "`weight'" == "iweight" {
        if `"`absorb'"' != "" {
            di as error "iweights not allowed"
            exit 101
        }
        if "`robust'`cluster'`gmm2s'`kernel'`bw'`kiefer'" != "" | `dkraay' != 0 | ///
            (`"`vce'"' != "" & !inlist(lower(strtrim(`"`vce'"')), "unadjusted", "ols")) {
            di as error "iweights not allowed with robust or gmm"
            exit 101
        }
    }

    * Plugin statistics are copied into temporary scalars before they are read
    tempname temp_F temp_r2 temp_underid temp_underid_df temp_cd_f temp_kp_f temp_kp_f2
    tempname temp_sargan temp_sargan_df temp_endog_chi2 temp_endog_f temp_endog_df
    tempname temp_cstat temp_cstat_df temp_endogtest_stat temp_endogtest_df
    tempname temp_redund_stat temp_redund_df

    if "`cluster'" != "" & regexm(`"`vce'"', "^cluster") {
        local __vcl = strtrim(substr(`"`vce'"', 8, .))
        local __vcl : subinstr local __vcl "(" "", all
        local __vcl : subinstr local __vcl ")" "", all
        if strtrim("`__vcl'") != strtrim("`cluster'") {
            di as error "cluster() and vce(cluster ...) must name the same variables"
            exit 198
        }
    }
    * Handle standalone robust/cluster as aliases for vce()
    if "`cluster'" != "" & `"`vce'"' == "" {
        local vce "cluster `cluster'"
    }
    if "`robust'" != "" & `"`vce'"' == "" {
        local vce "robust"
    }
    * cluster() implies robust, as in ivreg2, so the two may be combined
    if "`robust'" != "" & `"`vce'"' != "" & `"`vce'"' != "robust" & "`cluster'" == "" {
        di as error "cannot specify both robust and vce()"
        exit 198
    }
    if "`cluster'" != "" & `"`vce'"' != "" & !regexm(`"`vce'"', "^cluster") {
        di as error "cannot specify both cluster() and vce()"
        exit 198
    }

    * iterate() is reghdfe's (and so ivreghdfe's) name for maxiter()
    if "`iterate'" != "" {
        if "`iterate'" != "." {
            capture confirm number `iterate'
            if _rc error 198
        }
        local maxiter `iterate'
    }
    if `maxiter' == . local maxiter 2147483646
    if !inrange(`maxiter', 1, 2147483646) | `maxiter' != floor(`maxiter') error 198

    * b0(): ivreg2 evaluates the CUE objective at the given coefficients;
    * it takes no other estimator, and implies noid
    if `"`b0'"' != "" {
        if "`gmm2s'`cue'`liml'" != "" | `fuller' != 0 {
            di as error "incompatible options: -b0- and `gmm2s' `cue' `liml'" ///
                cond(`fuller' != 0, " fuller(`fuller')", "")
            exit 198
        }
        if `kclass' != 0 {
            di as error "incompatible options: -b0- and kclass(`kclass')"
            exit 198
        }
        capture confirm matrix `b0'
        if _rc {
            di as error "-b0- option error: supplied b0 columns do not match regressor list"
            exit 198
        }
        local id noid
    }

    * Estimators that cannot be combined, as ivreg2 parses them: liml is not
    * a GMM estimator, and gmm2s and cue are different GMM estimators; the
    * k-class parameter cannot be negative, nor the Fuller parameter with
    * liml. As in ivreg2, fuller() and kclass() take precedence over gmm2s,
    * fuller() and kclass() over liml (k is the kclass() value) and a
    * negative fuller() is LIML. fuller() with kclass() (ivreg2 fails with r(3200)), and fuller()
    * or kclass() with cue (ivreg2 then runs CUE and labels it LIML or
    * k-class), are refused.
    if "`liml'" != "" & "`gmm2s'`cue'" != "" {
        di as error "GMM estimation not available with LIML or k-class estimators"
        exit 198
    }
    if (`fuller' != 0 | `kclass' != 0) & "`cue'" != "" {
        di as error "GMM estimation not available with LIML or k-class estimators"
        exit 198
    }
    if `fuller' < 0 & "`liml'" != "" {
        di as error "invalid Fuller option"
        exit 198
    }
    if `kclass' < 0 {
        di as error "invalid k-class option"
        exit 198
    }
    if `fuller' != 0 & `kclass' != 0 {
        di as error "cannot use fuller and kclass options together"
        exit 198
    }
    if "`gmm2s'" != "" & "`cue'" != "" {
        di as error "incompatible options: 2-step efficient gmm and cue gmm"
        exit 198
    }

    * partial() and its legacy name fwl(), as ivreg2 parses them: _cons
    * partials out the constant (also alone), _all every included exogenous
    * regressor; the rest is a varlist
    local partial `partial' `fwl'
    local partial : subinstr local partial "_cons" "", all count(local __pcons_given) word
    local partial : list retokenize partial
    if `__pcons_given' > 1 {
        di as error "Error: _cons listed more than once in partial()."
        exit 198
    }
    if `__pcons_given' & "`noconstant'" != "" {
        di as error "Error: _cons listed in partial() but equation specifies -noconstant-."
        exit 198
    }
    if `__pcons_given' & `"`absorb'"' != "" {
        di as error "partial(): _cons cannot be partialled out with absorb(), which absorbs the constant"
        exit 198
    }
    local __partial_all = ("`partial'" == "_all")
    if "`partial'" != "" & !`__partial_all' {
        _civreghdfe_vlcheck `partial'
        local partial `r(varlist)'
    }

    * dofminus() and sdofminus() as given, for the auxiliary regressions
    * (sdofminus is later augmented with the absorbed effects)
    local __user_dofminus = `dofminus'
    local __user_sdofminus = `sdofminus'

    * As in ivreg2, a prefix for the stored equations implies storing them
    if "`savefprefix'" != "" local savefirst savefirst
    if "`saverfprefix'" != "" local saverf saverf
    if "`savesfprefix'" != "" local savesfirst savesfirst
    * nooutput suppresses all output, as in ivreg2; results are still stored
    if "`output'" != "" {
        local header noheader
        local footer nofooter
    }

    * wmatrix() is ivreg2's weighting matrix for IV and GMM; b0() takes none
    if "`b0'" != "" & `"`wmatrix'"' != "" {
        di as error "incompatible options: -b0- and wmatrix"
        exit 198
    }
    * dofadjustments() and keepsingletons, which ivreghdfe passes to reghdfe
    _ctools_hdfe_dof, `=lower(`"`dofadjustments'"')'
    local dof_type = `s(type)'
    local dof_clusters = `s(clusters)'
    local dofmethods `s(methods)'
    local dofmethods : list retokenize dofmethods

    * residuals2: the residuals as _reghdfe_resid, replaced if it exists,
    * as ivreghdfe saves them
    if "`residuals2'" != "" {
        local residuals "_reghdfe_resid"
    }

    if "`residuals'" != "" & "`residuals2'" == "" _ctools_newvars `residuals'
    if "`groupvar'" != "" & `"`absorb'"' != "" confirm new variable `groupvar'

    * Parse the varlist with parentheses for endogenous vars and instruments
    * Format: depvar [exog_before] (endog1 endog2 = inst1 inst2 inst3) [exog_after]
    local 0 `"`0'"'

    * FV groups and lag ranges also contain parentheses. Only a balanced
    * outer group with an equals sign at its own depth is an IV equation.
    gettoken depvar model : 0
    local depvar = strtrim("`depvar'")
    local depth = 0
    local group_eq = 0
    local eq_count = 0
    local iv_start = 0
    local iv_end = 0
    local iv_eq = 0
    local model_length = strlen("`model'")
    if `model_length' > 0 {
        forvalues pos = 1/`model_length' {
            local char = substr("`model'", `pos', 1)
            if "`char'" == "(" {
                if `depth' == 0 {
                    local group_start = `pos'
                    local group_eq = 0
                }
                local ++depth
            }
            else if "`char'" == "=" {
                if `depth' != 1 | `group_eq' != 0 error 198
                local group_eq = `pos'
            }
            else if "`char'" == ")" {
                local --depth
                if `depth' < 0 error 198
                if `depth' == 0 & `group_eq' == 0 {
                    * Without "=", the group must belong to an operator, as in
                    * c.(x1 x2), i.a#(b c) or L(1/2).x; otherwise an IV
                    * equation is missing its equals sign.
                    local before = cond(`group_start' > 1, substr("`model'", `group_start'-1, 1), "")
                    local after = substr("`model'", `pos'+1, 1)
                    if !inlist("`before'", ".", "#") & "`after'" != "." {
                        di as error "Must specify instruments after '=' in parentheses"
                        exit 198
                    }
                }
                if `depth' == 0 & `group_eq' != 0 {
                    local ++eq_count
                    if `eq_count' > 1 error 198
                    local iv_start = `group_start'
                    local iv_end = `pos'
                    local iv_eq = `group_eq'
                }
            }
        }
    }
    if `depth' != 0 {
        di as error "Unmatched parenthesis in variable specification"
        exit 198
    }
    local is_iv_model = (`eq_count' == 1)
    local endogvars
    local instruments
    local exogvars `model'
    if `is_iv_model' {
        local endogvars = strtrim(substr("`model'", `iv_start'+1, `iv_eq'-`iv_start'-1))
        local instruments = strtrim(substr("`model'", `iv_eq'+1, `iv_end'-`iv_eq'-1))
        * (=z) adds excluded instruments without endogenous regressors, as
        * ivreghdfe allows; an equation without instruments is an error.
        if "`instruments'" == "" error 198
        local exog_before = substr("`model'", 1, `iv_start'-1)
        local exog_after = substr("`model'", `iv_end'+1, .)
        local exogvars `exog_before' `exog_after'
    }
    local exogvars = strtrim("`exogvars'")
    * partial(_all): every included exogenous regressor
    if `__partial_all' local partial `exogvars'

    * Validate dependent variable exists and is numeric (error 109 for string
    * vars). A time-series operator (L.y, D.y) is applied by tsrevar: the
    * plugin gets the generated variable, depvar keeps the name as typed.
    capture confirm string variable `depvar'
    if _rc == 0 {
        di as error "type mismatch"
        exit 109
    }
    * (an exact variable name is its own expansion)
    capture confirm numeric variable `depvar', exact
    if !_rc local depvar_var `depvar'
    else {
        capture noisily tsrevar `depvar'
        * a factor-variable outcome: r(198), as ivreg2
        if _rc exit `=cond(_rc == 101, 198, _rc)'
        local depvar_var `r(varlist)'
    }
    confirm numeric variable `depvar_var'
    * For a plain numeric model, mark its variables and effects together.
    * Operators, strings and absorb suboptions keep the general path.
    local __plain_mark = 0
    capture confirm numeric variable `depvar_var' `endogvars' `exogvars' `instruments' `absorb'
    if !_rc local __plain_mark = 1
    if `__plain_mark' local varlist `depvar_var' `endogvars' `exogvars' `instruments' `absorb'
    * Plain inputs use the estimator's native scan, also with an aweight,
    * fweight or pweight that is one numeric variable (marksample checks its
    * rows; the plugin reads it as it is). Weight expressions, iweights and
    * factors use streaming native marking at the original preparation
    * boundaries so factor levels and weight-expression evaluation agree.
    local __wbare = 0
    if inlist("`weight'", "aweight", "fweight", "pweight") {
        local __wexp = strtrim(`"`exp'"')
        if substr(`"`__wexp'"', 1, 1) == "=" local __wexp = strtrim(substr(`"`__wexp'"', 2, .))
        if `: word count `__wexp'' == 1 {
            capture confirm numeric variable `__wexp', exact
            if !_rc local __wbare = 1
        }
    }
    local __ctools_plugin_hdfe_screen = 0
    local __ctools_plugin_hdfe_markout = 0
    _ctools_load
    local __native_screen = 0
    capture confirm numeric variable `absorb'
    local __plain_fe = (_rc == 0)
    if "`fevce'`partial'`fwl'`orthog'`endogtest'`redundant'`bw'`kernel'`kiefer'" == "" & ///
        !`__wild' & !`dkraay' & substr(lower(strtrim(`"`vce'"')), 1, 4) != "boot" {
        capture confirm numeric variable `depvar'
        if !_rc & `__plain_fe' & `__plain_mark' & ("`weight'" == "" | `__wbare') ///
            local __native_screen = `__ctools_plugin_hdfe_screen'
        else if `__ctools_plugin_hdfe_markout' {
            _ctools_hdfe_screen plan `depvar' `endogvars' `exogvars' `instruments'
            if `__screen_ok' local __native_screen = 2
        }
    }
    * Stata can reuse the old e(sample) storage when it is released before
    * marksample allocates a new marker (posting is about 45 ms faster at
    * 10M rows). Keep previous results when the qualifiers, weights or
    * options can refer to them: e() or _b[], _se[], _coef[] as a token
    * (vce( or tolerance( is not one), and with noreturn, which posts
    * nothing. A fit that fails after this point leaves e() empty, as a
    * failed creghdfe does.
    * a misspelled absorbed variable is an error of the command line: it
    * leaves the previous results
    if `"`absorb'"' != "" _ctools_absorb_check `absorb'
    if "`noreturn'" == "" & ///
        !ustrregexm(`"`cmdline'"', "(^|[^A-Za-z0-9_])(e[(]|_b\[|_se\[|_coef\[)") {
        ereturn clear
    }
    * __all_rows: the sample is every observation of the data (no if, in,
    * weight or option below that marks out rows; the plugin screens the
    * missing values; under by: marksample selects the group), so the marker
    * is 1 throughout and need not be read
    local __all_rows = 0
    if `__native_screen' == 1 & `"`if'`in'`weight'"' == "" & !_by() {
        local __vrest : subinstr local vce "(" " ", all
        local __vrest : subinstr local __vrest ")" " ", all
        gettoken __vw __vrest : __vrest
        _ctools_vce __vkind __vunused : `__vw'
        if (`"`__vw'"' == "" | inlist("`__vkind'", "robust", "unadjusted", "ols")) & strtrim(`"`__vrest'"') == "" local __all_rows = 1
        else if "`__vkind'" == "cluster" {
            * cluster variables that are numeric are passed as they are
            capture confirm numeric variable `__vrest'
            local __all_rows = (_rc == 0 & !strpos(`"`__vrest'"', "#") & !strpos(`"`__vrest'"', "."))
        }
    }
    * A plain sample with exact variable names takes a marker made without a
    * pass over the data (st_addvar's nofill), which only the plugin reads:
    * its load writes the 1s, then it clears the rows it drops
    local __fill_marker = `__all_rows'
    if `__fill_marker' {
        foreach __v in `depvar' `endogvars' `exogvars' `instruments' {
            capture confirm numeric variable `__v', exact
            if _rc local __fill_marker = 0
        }
    }
    if `__fill_marker' {
        tempvar touse
        quietly mata: (void) st_addvar("byte", st_local("touse"), 1)
    }
    else if `__native_screen' == 1 & !_by() & "`weight'" == "" & `"`macval(if)'"' != "" {
        tempvar touse
        _ctools_mark `touse' `macval(if)' `in'
    }
    else if `__native_screen' marksample touse, novarlist
    else marksample touse
    local varlist
    if `__native_screen' == 2 {
        local __early_inputs `depvar_var'
        if `__plain_fe' local __early_inputs `__early_inputs' `absorb'
        if `__plain_mark' local __early_inputs `__screen_inputs' `absorb'
        _ctools_hdfe_screen mark `__early_inputs', touse(`touse') plugin(`__ctools_plugin') threads(`threads')
    }
    else if !`__plain_mark' markout `touse' `depvar_var'

    * One numeric variable per absorbed effect for the plugin: string
    * variables and interactions are numbered first (the plugin renumbers
    * every effect on the estimation sample). absorb_names holds the effects
    * as reghdfe names them, for e(absorb), the output and the auxiliary
    * first-stage and reduced-form regressions.
    local absorb_names
    * Saved fixed effects (as reghdfe): absorb(..., savefe) names them
    * __hdfe#__, absorb(newvar=absvar) names one; fe_target_# holds the name
    * of effect #, fe_terms the effects without the names
    local fe_any = 0
    local fe_terms
    local any_slopes = 0
    local any_intercept = 0
    local ext_names
    local n_absorb = 0
    if `"`absorb'"' != "" {
        local savefe = 0
        if strpos(`"`absorb'"', ",") {
            gettoken absorb absorb_opts : absorb, parse(",")
            gettoken __comma absorb_opts : absorb_opts, parse(",")
            _civreghdfe_absorb_opts, `absorb_opts'
        }
        * Terms are bound by parentheses (id##c.(x z)); a target may be
        * written with spaces around the equal sign, as reghdfe allows
        local absorb = ustrregexra(`"`absorb'"', "\s*=\s*", "=")
        local __t 0
        local __terms
        while `"`absorb'"' != "" {
            gettoken __term absorb : absorb, bind
            local ++__t
            local fe_target_`__t'
            local __eq = strpos("`__term'", "=")
            if `__eq' {
                local fe_target_`__t' = substr("`__term'", 1, `__eq' - 1)
                local __term = substr("`__term'", `__eq' + 1, .)
                confirm name `fe_target_`__t''
            }
            else if `savefe' local fe_target_`__t' __hdfe`__t'__
            if "`fe_target_`__t''" != "" local fe_any = 1
            local __terms `__terms' `__term'
        }
        local absorb `__terms'
        local fe_terms `__terms'
        * Heterogeneous slopes (id#c.x, id##c.x, id##c.(x z)) are absorbed as
        * reghdfe absorbs them, which ivreghdfe calls: one factor per
        * intercept and per slope (e(extended_absvars))
        _ctools_hdfe_absorb `absorb', touse(`touse') cmd(civreghdfe) slopes `=cond(`__plain_mark' | (`__native_screen' == 2 & `__plain_fe'), "nomark", "")'
        local n_absorb = r(n)
        if `fe_any' & `n_absorb' != `__t' {
            di as error "civreghdfe: each absorb() term saved with savefe or newvar= must be one effect"
            exit 198
        }
        forvalues g = 1/`n_absorb' {
            local absorb_name_`g' `"`r(name_`g')'"'
            local absorb_vars_`g' `r(vars_`g')'
            local absorb_group_`g' = r(group_`g')
            local absorb_int_`g' = r(intercept_`g')
            local absorb_cvars_`g' `r(cvars_`g')'
        }
        if `fe_any' {
            * A saved effect is its target and, for each slope, the target
            * with Slope# appended (__hdfe#__Slope# with savefe), as reghdfe
            local __fe_names
            forvalues __g = 1/`__t' {
                if "`fe_target_`__g''" == "" continue
                if `absorb_int_`__g'' local __fe_names `__fe_names' `fe_target_`__g''
                local __h = 0
                foreach __cv of local absorb_cvars_`__g' {
                    local ++__h
                    local __fe_names `__fe_names' `fe_target_`__g''Slope`__h'
                }
            }
            _ctools_newvars `__fe_names'
        }
        * One plugin factor per intercept and per slope, in order: absorb
        * holds the factors' level variables, ext_slope_# the slope
        * variable of factor # (empty for an intercept), ext_label_# its
        * name in e(extended_absvars)
        local absorb
        local ext_names
        local G = 0
        local any_slopes = 0
        local any_intercept = 0
        forvalues g = 1/`n_absorb' {
            local absorb_names `"`absorb_names' `absorb_name_`g''"'
            if `absorb_group_`g'' {
                tempvar absorb_id_`g'
                quietly _ctools_group `absorb_vars_`g'' if `touse', generate(`absorb_id_`g'')
                local fe_var `absorb_id_`g''
            }
            else local fe_var `absorb_vars_`g''
            local ivlabel : subinstr local absorb_vars_`g' " " "#", all
            if `absorb_int_`g'' {
                local ++G
                local any_intercept = 1
                local absorb `absorb' `fe_var'
                local ext_slope_`G'
                local ext_absvar_`G' `g'
                local ext_names `ext_names' `ivlabel'
            }
            foreach cv of local absorb_cvars_`g' {
                local ++G
                local any_slopes = 1
                local absorb `absorb' `fe_var'
                local ext_slope_`G' `cv'
                local ext_absvar_`G' `g'
                local ext_names `ext_names' `ivlabel'#c.`cv'
            }
        }
        local absorb_names : list retokenize absorb_names
        if `G' > 10 {
            di as error "civreghdfe: use compat(ivreghdfe) for more than ten absorbed intercepts and slopes"
            exit 198
        }
    }

    * vce(bootstrap) and fevce(bootstrap): pairs bootstraps that the plugin
    * runs on the retained fit.
    * With vce(bootstrap) the fit itself (its diagnostics, the GMM moment
    * covariance, the first-stage and reduced-form regressions) uses a base
    * VCE: cluster on the bootstrap's cluster(), otherwise robust. With
    * fevce() alone it is the user's vce().
    local __bs = 0
    local __fe = 0
    local bs_cluster
    local bs_strata
    if `"`vce'"' != "" {
        _ctools_hdfe_boot parse, spec(`"`vce'"')
        if "`r(kind)'" == "bootstrap" {
            local __bs = 1
            local bs_reps = r(reps)
            local bs_seed `"`r(seed)'"'
            local bs_cluster `"`r(cluster)'"'
            local bs_strata `"`r(strata)'"'
            local bs_mse = r(mse)
            local bs_level = r(level)
            local __g `r(given)'
            local bs_lgiven : list posof "level" in __g
            local bs_dots = r(dots)
            local bs_draws `r(draws)'
            local bs_bsdraws `r(bsdraws)'
            local bs_save_file `"`r(save_file)'"'
            local bs_save_double `r(save_double)'
            local bs_save_every `r(save_every)'
            local bs_save_replace `r(save_replace)'
            local vce = cond(`"`bs_cluster'"' != "", `"cluster `bs_cluster'"', "robust")
        }
    }
    * The command's level() sets vce(bootstrap)'s, as for bootstrap; the
    * tables at estimation show the bootstrap's level
    if `__bs' {
        _ctools_hdfe_boot level, cmd(civreghdfe) bslevel(`bs_level') bsgiven(`bs_lgiven') ///
            cmdlevel(`"`__cmdlevel'"')
        local bs_level = r(level)
        local level = r(level)
    }
    local fe_nreps = 0
    local fe_ci = 0
    local fe_dse
    local fe_sestub
    if `"`fevce'"' != "" {
        _ctools_hdfe_boot parse, spec(`"`fevce'"') fe
        if "`r(kind)'" != "bootstrap" {
            di as error "civreghdfe: fevce() takes bootstrap[, options]: the fixed effects use the pairs bootstrap"
            exit 198
        }
        if !`fe_any' {
            di as error "civreghdfe: fevce(bootstrap) needs saved fixed effects (absorb(..., savefe) or newvar=)"
            exit 198
        }
        if `__bs' & (`"`r(saving)'"' != "" | "`r(bsdraws)'" != "") {
            di as error "civreghdfe: with vce(bootstrap), specify saving() and _bsdraws() there"
            exit 198
        }
        local __fe = 1
        local fe_sestub `r(sestub)'
        local fe_nreps = r(nreps)
        local fe_ci = r(ci)
        local fe_dse `r(dse)'
        if `__bs' {
            * level(), mse and dots() of vce(bootstrap) govern the shared
            * replicates: fevce() may repeat them, not change them
            local __given `r(given)'
            if (`: list posof "level" in __given' & r(level) != `bs_level') | ///
                (`: list posof "mse" in __given' & r(mse) != `bs_mse') | ///
                (`: list posof "dots" in __given' & r(dots) != `bs_dots') {
                di as error "civreghdfe: with vce(bootstrap), fevce(bootstrap) uses the level(), mse and dots() of vce(); specify them once, in vce()"
                exit 198
            }
        }
        if `__bs' & r(designopts) {
            if r(reps) != `bs_reps' | `"`r(seed)'"' != `"`bs_seed'"' | `"`r(cluster)'"' != `"`bs_cluster'"' | ///
                `"`r(strata)'"' != `"`bs_strata'"' | "`r(draws)'" != "`bs_draws'" {
                di as error "civreghdfe: vce(bootstrap) and fevce(bootstrap) share one set of replicates; specify the resampling options once"
                exit 198
            }
        }
        else if !`__bs' {
            local bs_reps = r(reps)
            local bs_seed `"`r(seed)'"'
            local bs_cluster `"`r(cluster)'"'
            local bs_strata `"`r(strata)'"'
            local bs_mse = r(mse)
            local bs_level = r(level)
            local bs_dots = r(dots)
            local bs_draws `r(draws)'
            local bs_bsdraws `r(bsdraws)'
            local bs_save_file `"`r(save_file)'"'
            local bs_save_double `r(save_double)'
            local bs_save_every `r(save_every)'
            local bs_save_replace `r(save_replace)'
        }
    }
    local __bsrun = (`__bs' | `__fe')
    * wildbootstrap(): the wild restricted efficient (WRE) bootstrap of
    * Davidson and MacKinnon, with boottest's conventions
    if `__wild' {
        if `__bs' {
            di as error "civreghdfe: wildbootstrap() and vce(bootstrap) are two bootstraps of the coefficients; choose one"
            exit 198
        }
        _ctools_hdfe_boot wildparse, spec(`"`__wildspec'"')
        local wb_reps = r(reps)
        local wb_seed `"`r(seed)'"'
        local wb_type `r(weighttype)'
        local wb_null = r(null)
        local wb_coefs `"`r(coefs)'"'
        local wb_ptype `r(ptype)'
        local wb_ptype_code = r(ptype_code)
        local wb_enumerate = r(enumerate)
        local wb_fedgp `r(fedgp)'
        local wb_ci = !r(noci)
        local wb_level = r(level)
        local wb_bootcluster `"`r(bootcluster)'"'
        local wb_dots = r(dots)
        local wb_projected = r(projected)
    }
    * fevce(): the names of the standard-error variables (__fese#__ for
    * __hdfe#__, v_se for a named v, or sestub#), all new
    local fe_se_names
    local fe_nrep_names
    local fe_lb_names
    local fe_ub_names
    local fe_targets_flags
    if `__fe' {
        forvalues __g = 1/`__t' {
            local fe_targets_flags `fe_targets_flags' `=("`fe_target_`__g''" != "")'
            if "`fe_target_`__g''" == "" continue
            if "`fe_sestub'" != "" {
                local __se `fe_sestub'`__g'
                local __nr `fe_sestub'`__g'_nrep
                local __lb `fe_sestub'`__g'_lb
                local __ub `fe_sestub'`__g'_ub
            }
            else if "`fe_target_`__g''" == "__hdfe`__g'__" {
                local __se __fese`__g'__
                local __nr __fenrep`__g'__
                local __lb __felb`__g'__
                local __ub __feub`__g'__
            }
            else {
                local __se `fe_target_`__g''_se
                local __nr `fe_target_`__g''_nrep
                local __lb `fe_target_`__g''_lb
                local __ub `fe_target_`__g''_ub
            }
            local fe_se_names `fe_se_names' `__se'
            if `fe_nreps' local fe_nrep_names `fe_nrep_names' `__nr'
            if `fe_ci' local fe_lb_names `fe_lb_names' `__lb'
            if `fe_ci' local fe_ub_names `fe_ub_names' `__ub'
        }
        _ctools_newvars `fe_se_names' `fe_nrep_names' `fe_lb_names' `fe_ub_names' `fe_dse'
    }

    * Validate the union as well as each option separately. The unnamed
    * residual may replace an old value but not another output.
    local __group_name
    if `n_absorb' >= 2 local __group_name `groupvar'
    local __outputs `__fe_names' `__group_name' `fe_se_names' `fe_nrep_names' `fe_lb_names' `fe_ub_names' `fe_dse' `residuals'
    local __dups : list dups __outputs
    if "`__dups'" != "" {
        di as error "civreghdfe: duplicate output variable `: word 1 of `__dups''"
        exit 198
    }
    * The auxiliary fit for a slope-only model has no regressor or
    * intercept. Refuse before estimating or touching any output.
    if "`noreturn'" == "" & !`any_intercept' & (`fe_any' | "`__group_name'" != "") {
        di as error "civreghdfe: saving effects or mobility groups requires an absorbed intercept"
        exit 198
    }

    * Parse VCE. Its cluster variables are marked out before the factor
    * variables are expanded, so that their levels come from the estimation
    * sample. cluster_var and cluster_var2 hold the dimensions as reghdfe
    * names them (an interaction as var1#var2).
    local vce_type = 0
    local cluster_var ""
    local cluster_var2 ""
    * vce(conley #, latitude() longitude() ...): Conley spatial HAC. The fit
    * runs as with vce(robust) (vce_type 1: the diagnostics, the moment
    * covariance S, df_r and the first-stage statistics are the
    * heteroskedasticity-robust ones); the plugin replaces only e(V), with
    * the robust sandwich's projected regressors, bread and residuals and no
    * small-sample factor. The coordinates (and time, panel) follow the
    * slope variables in the plugin varlist.
    local conley 0
    local conley_vars
    if `"`vce'"' != "" {
        gettoken __cw : vce, parse(" ,")
        if substr(lower(`"`__cw'"'), 1, 4) == "conl" local conley 1
    }
    if `conley' {
        * Not with what needs the moment covariance S to be Conley's (GMM2S,
        * CUE, b0(), smatrix(), wmatrix(), center, the sfirst system, the
        * wild bootstrap's studentization), another kernel VCE, dofminus()
        * (a rescaling of nonclustered moment covariances) or fevce()
        local __cx
        foreach __o in bw kernel b0 smatrix wmatrix savesfprefix {
            if `"``__o''"' != "" local __cx `__cx' `__o'()
        }
        foreach __o in kiefer center gmm2s cue sfirst savesfirst {
            if "``__o''" != "" local __cx `__cx' `__o'
        }
        if `dkraay' != 0 local __cx `__cx' dkraay()
        if `__user_dofminus' != 0 local __cx `__cx' dofminus()
        if `__wild' local __cx `__cx' wildbootstrap()
        if `__fe' local __cx `__cx' fevce()
        if "`__cx'" != "" {
            gettoken __cx : __cx
            di as error "civreghdfe: vce(conley) cannot be combined with `__cx'"
            exit 198
        }
        _ctools_conley_vce, spec(`"`vce'"') touse(`touse') cmd(civreghdfe) prefix(__civreghdfe_)
        local vce_type = 1
        local conley_vars `r(vars)'
        local conley_nvars = r(nvars)
        local conley_lat `r(lat)'
        local conley_lon `r(lon)'
        local conley_time `r(time)'
        local conley_panel `r(panel)'
        local conley_kernel `r(kernel)'
        local conley_method `r(method)'
        local conley_cutoff = r(cutoff)
        local conley_lag = r(lag)
        local conley_lagdist = r(lagdist)
        local conley_hac = r(hac)
    }
    else if `"`vce'"' != "" {
        * with the native screen the plugin drops missing cluster values
        _ctools_hdfe_vce, spec(`"`vce'"') touse(`touse') cmd(civreghdfe) `=cond(`__native_screen' == 1, "nomark", "")'
        local vce_kind `r(kind)'
        if "`vce_kind'" == "robust" {
            local vce_type = 1
        }
        else if "`vce_kind'" == "cluster" {
            * One-way (2) or two-way (3) clustering
            if !inlist(r(ndims), 1, 2) {
                di as error "vce(cluster) supports 1 or 2 cluster variables"
                exit 198
            }
            local vce_type = 1 + r(ndims)
            local cluster_var `r(name_1)'
            local cluster_vars_1 `r(vars_1)'
            if r(ndims) == 2 local cluster_var2 `r(name_2)'
        }
        else if inlist("`vce_kind'", "unadjusted", "ols") {
            local vce_type = 0
        }
        else {
            di as error "vce(`vce') not supported. Use vce(robust), vce(cluster varname), or vce(cluster var1 var2)"
            exit 198
        }
    }
    * The bootstrap's resampling units and strata (numbered in sorted order,
    * as bsample orders them). The GMM moment covariance of a replicate
    * clusters on the drawn copies when its clusters are the resampled ones.
    local bs_unitvar
    local bs_stratavar
    local bs_cluster_name
    local bs_s_units = 0
    * The resampling variables may not narrow the sample of the fit: they are
    * marked out in a copy of the marker, compared once touse is final
    local rs_vars
    if `__bsrun' | `__wild' {
        tempvar rs_ok
        quietly generate byte `rs_ok' = `touse'
    }
    if `__bsrun' {
        if "`bs_strata'" != "" & `__bs' & `"`endogvars'`exogvars'`instruments'"' != "" {
            fvrevar `endogvars' `exogvars' `instruments', list
            local rs_model `r(varlist)'
        }
        if `"`bs_cluster'"' != "" {
            _ctools_hdfe_vce, spec(`"cluster `bs_cluster'"') touse(`rs_ok') cmd(civreghdfe)
            local bs_cluster_name `r(name_1)'
            local rs_vars `r(name_1)'
            tempvar bs_unit
            if r(group_1) quietly _ctools_group `r(vars_1)' if `rs_ok', generate(`bs_unit')
            else quietly generate double `bs_unit' = `r(vars_1)' if `touse'
            local bs_unitvar `bs_unit'
            local bs_s_units = (`vce_type' == 2 & "`cluster_var'" == "`bs_cluster_name'")
        }
        if "`bs_strata'" != "" {
            * vce(bootstrap) leaves rows without a stratum out of the fit too
            if `__bs' _ctools_hdfe_boot strata, touse(`touse') strata(`bs_strata') cmd(civreghdfe) model(`rs_model')
            else {
                markout `rs_ok' `bs_strata', strok
                local rs_vars `rs_vars' `bs_strata'
            }
            tempvar bs_str
            quietly _ctools_group `bs_strata' if `touse'`=cond(`__bs', "", " & `rs_ok'")', generate(`bs_str')
            local bs_stratavar `bs_str'
        }
        if `__fe' & !`__bs' & inlist(`vce_type', 2, 3) & `"`bs_cluster'"' == "" {
            di as text "note: fevce(bootstrap) resamples observations, while vce() clusters the coefficients' standard errors"
        }
    }
    * wildbootstrap(): one clustering dimension; the bootstrap clusters are
    * the vce() cluster or bootcluster(), numbered in sorted order as
    * boottest numbers them
    local wb_vcevar
    local wb_bootvar
    local wb_bootname
    if `__wild' {
        if `vce_type' == 3 {
            di as error "civreghdfe: wildbootstrap() supports one clustering dimension"
            exit 198
        }
        if `vce_type' == 2 {
            tempvar wb_vce
            quietly _ctools_group `cluster_vars_1' if `touse', generate(`wb_vce')
            local wb_vcevar `wb_vce'
            local wb_bootname `cluster_var'
        }
        if `"`wb_bootcluster'"' != "" {
            _ctools_hdfe_vce, spec(`"cluster `wb_bootcluster'"') touse(`rs_ok') cmd(civreghdfe)
            if r(ndims) != 1 {
                di as error "civreghdfe: wildbootstrap(bootcluster()) takes one variable"
                exit 198
            }
            local wb_bootname `r(name_1)'
            local rs_vars `rs_vars' `r(name_1)'
            tempvar wb_boot
            quietly _ctools_group `r(vars_1)' if `rs_ok', generate(`wb_boot')
            local wb_bootvar `wb_boot'
        }
        if `vce_type' != 2 & "`wb_bootvar'" == "" & "`weight'" == "fweight" {
            di as error "civreghdfe: wildbootstrap() draws one weight per observation without clusters; with fweights a row stands for several observations. Use bootcluster()"
            exit 198
        }
    }

    * Expand factor variables â€” single fvrevar, base pre-filter, then _rmcoll
    * fvexpand (cheap) gets names; fvrevar (expensive) creates temp vars
    * Pre-filtering base/omitted levels reduces _rmcoll input size
    * Plain i.f terms: the plugin builds the indicators from f and the
    * levels come from one plugin pass (_ctools_fvnative, as in creghdfe),
    * not from fvexpand and fvrevar (about 0.2 s each per term at 10M rows).
    * partial(), the orthog()/endogtest()/redundant() tests, the bootstraps
    * and fevce() keep fvrevar's variables; the collinearity check makes
    * the indicators it reads (below). civnofv: fvrevar's path always.
    local __fvn_ok 0
    local __all_fv `endogvars' `exogvars' `instruments'
    local __fvn_can = `"`fevce'`partial'`fwl'`orthog'`endogtest'`redundant'"' == "" & ///
        !`__wild' & substr(lower(strtrim(`"`vce'"')), 1, 4) != "boot"
    if `__ctools_plugin_hdfe_fvlevels' & "`civnofv'" == "" & strpos(`"`__all_fv'"', ".") & `__fvn_can' {
        _ctools_fvnative `__all_fv', touse(`touse') plugin(`__ctools_plugin') threads(`threads')
    }
    * Interactions: Stata names the terms of each group from a few rows and
    * the plugin makes the products (_ctools_fvcross); on the paths above
    * every indicator becomes a variable too, as fvrevar's
    local __fvx_ok 0
    if !`__fvn_ok' & `__ctools_plugin_hdfe_fvlevels' & "`civnofv'" == "" & strpos(`"`__all_fv'"', "#") {
        local __fvx_all = cond(`__fvn_can', "", "all")
        _ctools_fvcross `__all_fv', touse(`touse') plugin(`__ctools_plugin') threads(`threads') `__fvx_all' ///
            sizes(`: word count `endogvars'' `: word count `exogvars'' `: word count `instruments'')
        if `__fvx_ok' {
            local __fvx_new
            forvalues __k = 1/`__fvx_n' {
                tempvar __fvx_v
                local __fvx_new `__fvx_new' `__fvx_v'
            }
            _ctools_fvcross_make `__fvx_new', vars(`__fvx_vars') src(`__fvx_src') touse(`touse') ///
                plugin(`__ctools_plugin') threads(`threads')
        }
        if `__fvx_ok' {
            local __rest_n `__fvx_names'
            local __rest_c `__fvx_sizes'
            foreach __grp in endogvars exogvars instruments {
                local `__grp'_names_all
                gettoken __c __rest_c : __rest_c
                forvalues __u = 1/`__c' {
                    gettoken __nm __rest_n : __rest_n
                    local `__grp'_names_all ``__grp'_names_all' `__nm'
                }
            }
            local __n_endog_total : word count `endogvars_names_all'
            local __n_exog_total : word count `exogvars_names_all'
            local __n_inst_total : word count `instruments_names_all'
        }
    }
    if `__fvn_ok' {
        * the names of each group's terms, in order
        local __rest_n `__fvn_names'
        local __rest_c `__fvn_counts'
        foreach __grp in endogvars exogvars instruments {
            local `__grp'_names_all
            local __nt : word count ``__grp''
            forvalues __t = 1/`__nt' {
                gettoken __c __rest_c : __rest_c
                forvalues __u = 1/`__c' {
                    gettoken __nm __rest_n : __rest_n
                    local `__grp'_names_all ``__grp'_names_all' `__nm'
                }
            }
        }
        local __n_endog_total : word count `endogvars_names_all'
        local __n_exog_total : word count `exogvars_names_all'
        local __n_inst_total : word count `instruments_names_all'
    }
    * plain_names: every term is a variable's exact name, which is its own
    * fvexpand and fvrevar (no abbreviations, ranges, wildcards or operators)
    local __plain_names = !`__fvn_ok' & !`__fvx_ok'
    if `__plain_names' {
        foreach __v of local __all_fv {
            capture confirm numeric variable `__v', exact
            if _rc local __plain_names = 0
        }
    }
    if `__plain_names' {
        local endogvars_names_all : list retokenize endogvars
        local exogvars_names_all : list retokenize exogvars
        local instruments_names_all : list retokenize instruments
        local __n_endog_total : word count `endogvars_names_all'
        local __n_exog_total : word count `exogvars_names_all'
        local __n_inst_total : word count `instruments_names_all'
    }
    else if !`__fvn_ok' & !`__fvx_ok' {
        local endogvars_names_all ""
        local __n_endog_total = 0
        if "`endogvars'" != "" {
            fvexpand `endogvars' if `touse'
            local endogvars_names_all "`r(varlist)'"
            local __n_endog_total : word count `endogvars_names_all'
        }

        local exogvars_names_all ""
        local __n_exog_total = 0
        if "`exogvars'" != "" {
            fvexpand `exogvars' if `touse'
            local exogvars_names_all "`r(varlist)'"
            local __n_exog_total : word count `exogvars_names_all'
        }

        local instruments_names_all ""
        local __n_inst_total = 0
        if "`instruments'" != "" {
            fvexpand `instruments' if `touse'
            local instruments_names_all "`r(varlist)'"
            local __n_inst_total : word count `instruments_names_all'
        }
    }

    * ivreg2 posts e(instd), e(inexog) and e(exexog) as typed (expanded):
    * duplicates, collinear and reclassified terms included. The second
    * pass after a collinearity gets the first pass's lists.
    if "`civrerun'" != "" {
        local __post_instd `civinstd'
        local __post_inexog `civinexog'
        local __post_exexog `civexexog'
    }
    else {
        local __post_instd `endogvars_names_all'
        local __post_inexog `exogvars_names_all'
        local __post_exexog `instruments_names_all'
    }

    * Single fvrevar call for all variable groups
    local endogvars_expanded ""
    local endogvars_coef ""
    local exogvars_expanded ""
    local exogvars_coef ""
    local instruments_expanded ""
    local instruments_coef ""
    local endogvars_fvlev ""
    local exogvars_fvlev ""
    local instruments_fvlev ""
    if `"`__all_fv'"' != "" {
        if `__fvn_ok' {
            * one variable and one level (-1: an ordinary variable) per name
            local __all_exp `__fvn_vars'
            local __all_lev `__fvn_levels'
        }
        else if `__fvx_ok' {
            local __all_exp `__fvx_vars'
            if `__fvn_can' {
                local __fvn_ok 1
                local __all_lev `__fvx_levels'
            }
        }
        else if `__plain_names' {
            local __all_exp : list retokenize __all_fv
        }
        else {
            fvrevar `__all_fv' if `touse'
            local __all_exp "`r(varlist)'"
        }

        * Base/omitted placeholders are not sent to the plugin, which also
        * detects collinearity. The fvrevar variables follow the three name
        * lists in order.
        * A term listed twice is used once; an endogenous term that is also
        * an included exogenous regressor is exogenous, and an excluded
        * instrument that is also a regressor is not an excluded instrument,
        * as in ivreg2 (whose duplicates warning lists them, in its order:
        * repeats within the endogenous, excluded and included lists, then
        * endogenous terms that are included, excluded instruments that are
        * included, and excluded instruments that are endogenous)
        foreach __k in en1 ex1 in1 en2 ex2 ex3 {
            local __d_`__k'
        }
        foreach __grp in endogvars exogvars instruments {
            local __grp_vars ""
            local __grp_names ""
            local __grp_levs ""
            local __gk = cond("`__grp'" == "endogvars", "en", cond("`__grp'" == "exogvars", "in", "ex"))
            foreach __name of local `__grp'_names_all {
                gettoken __v __all_exp : __all_exp
                if `__fvn_ok' gettoken __l __all_lev : __all_lev
                local __dup = `: list __name in __grp_names'
                if `__dup' local __d_`__gk'1 `__d_`__gk'1' `__name'
                if "`__grp'" == "endogvars" & `: list __name in exogvars_names_all' {
                    local __dup = 1
                    local __d_en2 `__d_en2' `__name'
                }
                if "`__grp'" == "instruments" & `: list __name in exogvars_names_all' {
                    local __dup = 1
                    local __d_ex2 `__d_ex2' `__name'
                }
                else if "`__grp'" == "instruments" & `: list __name in endogvars_names_all' {
                    local __dup = 1
                    local __d_ex3 `__d_ex3' `__name'
                }
                if `__dup' continue
                local __grp_vars `__grp_vars' `__v'
                local __grp_names `__grp_names' `__name'
                if `__fvn_ok' local __grp_levs `__grp_levs' `__l'
            }
            local `__grp'_names_all `__grp_names'
            if strpos(`"``__grp'_names_all'"', ".") {
                _ctools_fvsplit, names(``__grp'_names_all') vars(`__grp_vars')
                local `__grp'_expanded "`r(vars)'"
                local `__grp'_coef "`r(names)'"
                if `__fvn_ok' {
                    _ctools_fvsplit, names(``__grp'_names_all') vars(`__grp_levs')
                    local `__grp'_fvlev "`r(vars)'"
                }
            }
            else {
                * no factor-variable terms: every term is estimated, as
                * _ctools_fvsplit would return (without its 0.3 ms)
                local `__grp'_expanded : list retokenize __grp_vars
                local `__grp'_coef : list retokenize `__grp'_names_all
                if `__fvn_ok' local `__grp'_fvlev : list retokenize __grp_levs
            }
        }
    }

    * ivreg2's duplicates warning (the duplicates found by the first pass
    * when this is the second)
    local __dups `__d_en1' `__d_ex1' `__d_in1' `__d_en2' `__d_ex2' `__d_ex3'
    local __dups : list uniq __dups
    if "`civrerun'" != "" local __dups `civdups'
    else if "`__dups'" != "" & "`nocollin'" == "" {
        di as text "Warning - duplicate variables detected"
        di as text "Duplicates:" _col(21) "`__dups'"
    }

    * Identity and capabilities were checked before sample preparation.
    * Stata scopes plugin registrations to the calling ado program.
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    capture confirm number 0

    * When no absorb specified and noconstant not requested, add explicit constant
    * (With absorb, the constant is implicitly absorbed by the FE)
    local has_cons = 0
    local G : word count `absorb'
    if `G' == 0 & "`noconstant'" == "" {
        tempvar _cons_var
        quietly mark `_cons_var', noby
        local exogvars_expanded `exogvars_expanded' `_cons_var'
        local exogvars_coef `exogvars_coef' _cons
        local exogvars_names_all `exogvars_names_all' _cons
        local has_cons = 1
    }

    * Count variables (using expanded counts)
    local K_endog : word count `endogvars_expanded'
    local K_exog : word count `exogvars_expanded'
    local K_inst_excl : word count `instruments_expanded'

    * Build full instrument list (exogenous + excluded instruments) - use expanded
    local all_instruments `exogvars_expanded' `instruments_expanded'
    local K_iv : word count `all_instruments'

    * Check identification
    if `K_iv' < `K_endog' + `K_exog' {
        di as error "Model is underidentified"
        di as error "  Endogenous variables: `K_endog'"
        di as error "  Exogenous variables: `K_exog'"
        di as error "  Total instruments: `K_iv'"
        exit 481
    }

    * Handle weights
    local has_weights = 0
    local weight_type = 0
    local weight_var ""
    if "`weight'" != "" {
        local has_weights = 1
        if "`weight'" == "aweight" local weight_type = 1
        else if "`weight'" == "fweight" local weight_type = 2
        else if "`weight'" == "pweight" local weight_type = 3
        * iweights enter as frequencies: N is their sum, as in ivreg2
        else if "`weight'" == "iweight" local weight_type = 2
        else {
            di as error "Weight type `weight' not supported"
            exit 198
        }
        * Evaluate the weight expression; marks out and validates the weights
        tempvar evaluated_weight
        local weight_expr = trim(`"`exp'"')
        if substr(`"`weight_expr'"', 1, 1) == "=" local weight_expr = substr(`"`weight_expr'"', 2, .)
        local __ctools_wvar `evaluated_weight'
        if "`weight'" == "iweight" {
            quietly gen double `evaluated_weight' = (`weight_expr') if `touse'
            markout `touse' `evaluated_weight'
            quietly count if `touse' & `evaluated_weight' < 0
            if r(N) {
                di as error "civreghdfe: negative iweights are not supported"
                exit 402
            }
        }
        else _ctools_weight, generate(`evaluated_weight') touse(`touse') type(`weight') expression(`"= `weight_expr'"') marked
        local weight_var "`__ctools_wvar'"
    }

    * Kernel-based VCEs, as in ivreg2: bw() alone gives the AC estimator
    * (autocorrelation-consistent, conditionally homoskedastic errors), bw()
    * with robust HAC, bw() with cluster(<time variable>) or dkraay() the
    * Driscoll-Kraay estimator (clusters = time periods, kernel over periods),
    * bw() with cluster(<panel variable> <time variable>) two-way clustering
    * with Driscoll-Kraay over time, and kiefer the AC estimator with the
    * truncated kernel over the whole panel (HAC with pweights). The data must
    * be tsset: kernel lags are differences of the tsset time variable within
    * panels, so gaps and unbalanced panels pair observations as L. does.
    local kiefer_val = ("`kiefer'" != "")
    local __dk_norob = 0
    * bw(): a real bandwidth, or auto (Newey and West's 1994 selection,
    * which ivreg2 offers for time series); ivreg2's errors for others
    local bw_auto = 0
    local bwchoice ""
    local bw = strtrim(`"`bw'"')
    if `"`bw'"' == "auto" {
        local bw_auto = 1
        local bw_val = 0
        if "`_dta[_TSpanel]'" != "" {
            di as error "Automatic bandwidth selection not available for panel data"
            exit 198
        }
        if `dkraay' > 0 {
            di as error "cannot use dkraay(.) and bw(.) options together"
            exit 198
        }
        if "`kiefer'" != "" {
            di as error "incompatible options: kiefer and bw"
            exit 198
        }
        * ivreg2 selects the bandwidth from the first-step IV/GMM residuals;
        * its LIML, k-class and b0() estimators never run the selection
        if "`liml'`b0'" != "" | `fuller' != 0 | `kclass' != 0 {
            di as error "bw(auto) is not available with LIML, k-class or b0() estimation"
            exit 198
        }
    }
    else if `"`bw'"' != "" {
        capture confirm number `bw'
        if _rc {
            di as error "bandwidth option bw() required for HAC-robust estimation"
            exit 102
        }
        if `bw' <= 0 {
            di as error "invalid bandwidth in option bw() - must be real > 0"
            exit 198
        }
        local bw_val = `bw'
    }
    else local bw_val = 0
    local kernel_type = 0
    local kernel_name ""
    local ts_ivar "`_dta[_TSpanel]'"
    local ts_tvar "`_dta[_TStvar]'"
    local ts_delta = 1
    if "`_dta[_TSdelta]'" != "" local ts_delta = `_dta[_TSdelta]'
    if `bw_val' < 0 | `dkraay' < 0 {
        di as error "invalid bandwidth in option bw() - must be real > 0"
        exit 198
    }
    * dkraay(#): bandwidth #, clusters on the time variable (checked below)
    if `dkraay' > 0 & `bw_val' == 0 local bw_val = `dkraay'
    if `"`kernel'"' != "" | `bw_val' > 0 | `bw_auto' {
        if `bw_val' == 0 & !`bw_auto' {
            di as error "bandwidth option bw() required for HAC-robust estimation"
            exit 102
        }
        local kernel_lower = lower(strtrim(`"`kernel'"'))
        if inlist("`kernel_lower'", "", "bar", "bartlett", "nwest") {
            local kernel_type = 1
            local kernel_name "Bartlett"
        }
        else if inlist("`kernel_lower'", "par", "parzen") {
            local kernel_type = 2
            local kernel_name "Parzen"
        }
        else if inlist("`kernel_lower'", "qua", "qs", "quadratic spectral", "quadratic-spectral", "quadraticspectral") {
            local kernel_type = 3
            local kernel_name "Quadratic Spectral"
        }
        else if inlist("`kernel_lower'", "tru", "trunc", "truncated") {
            local kernel_type = 4
            local kernel_name "Truncated"
        }
        else if inlist("`kernel_lower'", "thann", "tukey", "tukey-hanning") {
            local kernel_type = 5
            local kernel_name "Tukey-Hanning"
        }
        else if inlist("`kernel_lower'", "thamm", "tukey-hamming") {
            local kernel_type = 6
            local kernel_name "Tukey-Hamming"
        }
        * ivreg2 spells the Daniell kernel "Danielle" (its e(kernel))
        else if inlist("`kernel_lower'", "dan", "danielle") {
            local kernel_type = 7
            local kernel_name "Danielle"
        }
        else if inlist("`kernel_lower'", "ten", "tent") {
            local kernel_type = 8
            local kernel_name "Tent"
        }
        else {
            di as error "invalid kernel"
            exit 198
        }
        * bw(auto) is defined for the Bartlett, Parzen and Quadratic
        * Spectral kernels; with another, ivreg2 warns and uses bw=1
        if `bw_auto' & !inlist(`kernel_type', 1, 2, 3) {
            di as error "Error: kernel `kernel_name' not compatible with bw(auto)"
            local bw_auto = 0
            local bw_val = 1
            local bwchoice "Kernel `kernel_name' not compatible with bw(auto); bw=1 (default)"
        }
        else if `bw_auto' local bwchoice "Automatic bw selection according to Newey-West (1994)"
    }
    if `dkraay' > 0 {
        if "`ts_ivar'" == "" | "`ts_tvar'" == "" {
            di as error "invalid use of dkraay option - must use tsset panel data"
            exit 5
        }
        if `bw_val' != `dkraay' {
            di as error "cannot use dkraay(.) and bw(.) options together"
            exit 198
        }
        if `vce_type' == 3 | (`vce_type' == 2 & "`cluster_var'" != "`ts_tvar'") {
            di as error "invalid use of dkraay option - must cluster on `ts_tvar' (or omit cluster option)"
            exit 198
        }
        * (ivreg2's e(vce) says robust only if robust, cluster() or
        * pweights were given too)
        local __dk_norob = (`vce_type' == 0 & "`weight'" != "pweight")
        local vce_type = 2
        local cluster_var "`ts_tvar'"
    }
    if `kiefer_val' {
        if "`ts_ivar'" == "" | "`ts_tvar'" == "" {
            di as error "invalid use of kiefer option - must use tsset panel data"
            exit 5
        }
        if `vce_type' != 0 {
            di as error "incompatible options: kiefer and robust"
            exit 198
        }
        if `kernel_type' != 0 & `kernel_type' != 4 {
            di as error "incompatible options: kiefer and kernel(`kernel_name')"
            exit 198
        }
        if `bw_val' != 0 {
            di as error "incompatible options: kiefer and bw"
            exit 198
        }
        * bandwidth = the time span of the sample (set by the plugin)
        local kernel_type = 4
        local kernel_name "Truncated"
    }
    if `kernel_type' > 0 {
        if "`ts_tvar'" == "" {
            di as error "time variable not set, use tsset varname ..."
            exit 111
        }
        if "`weight'" == "fweight" {
            di as error "fweights not allowed (data are -tsset-)"
            exit 101
        }
        if `bw_val' == 1 & "`bwchoice'" == "" & inlist(`kernel_type', 1, 2, 5, 6) {
            di as text "Note: kernel=`kernel_name' and bw=1 implies zero lags used.  Standard errors and"
            di as text "      test statistics are not autocorrelation-consistent."
        }
    }

    * pweight implies robust VCE (standard Stata behavior)
    if "`weight'" == "pweight" & `vce_type' == 0 {
        local vce_type = 1
    }

    * A kernel with clustering: one-way clustering must be on the time
    * variable (Driscoll-Kraay), two-way clustering on the panel and time
    * variables (panel clusters plus Driscoll-Kraay over time)
    if `kernel_type' > 0 & `vce_type' == 2 {
        if "`cluster_var'" != "`ts_tvar'" {
            di as error "Error: cluster kernel-robust requires clustering on tsset time variable."
            di as error "       tsset time var=`ts_tvar'; cluster var=`cluster_var'"
            exit 198
        }
        local vce_type = 4
    }
    else if `kernel_type' > 0 & `vce_type' == 3 {
        if "`cluster_var'" == "`ts_tvar'" & "`cluster_var2'" == "`ts_ivar'" {
            local cluster_var "`ts_ivar'"
            local cluster_var2 "`ts_tvar'"
        }
        if "`ts_ivar'" == "" | "`cluster_var'" != "`ts_ivar'" | "`cluster_var2'" != "`ts_tvar'" {
            di as error "Error: cluster kernel-robust requires clustering on tsset panel & time vars."
            di as error "       tsset panel var=`ts_ivar'; tsset time var=`ts_tvar'; cluster vars=`cluster_var',`cluster_var2'"
            exit 198
        }
    }

    * tsset variables passed to the plugin: 2 = panel and time, 1 = time only
    local ts_mode = 0
    if `kernel_type' > 0 local ts_mode = cond("`ts_ivar'" != "", 2, 1)

    * Mark out additional variables from sample (touse already created earlier for fvrevar)
    if !`__plain_mark' {
        if `__native_screen' == 2 {
            _ctools_hdfe_screen mark `depvar_var' `endogvars_expanded' `exogvars_expanded' `instruments_expanded', ///
                touse(`touse') plugin(`__ctools_plugin') threads(`threads')
        }
        else markout `touse' `endogvars_expanded' `exogvars_expanded' `instruments_expanded'
    }
    if `ts_mode' == 2 markout `touse' `ts_ivar' `ts_tvar'
    else if `ts_mode' == 1 markout `touse' `ts_tvar'
    if "`rs_vars'" != "" {
        local rs_vars : list uniq rs_vars
        _ctools_hdfe_boot complete, touse(`touse') complete(`rs_ok') vars(`rs_vars') cmd(civreghdfe)
    }
    * The plugin reports the final row count and removed singletons, which
    * recover N_full without another full-data pass (with fweights from
    * its count of rows; its N is then their total). A weight expression or
    * iweights keep the explicit count.
    local N = .
    if "`weight'" == "" | `__wbare' {
        if `__fill_marker' local __empty = (_N == 0)
        else {
            capture assert !`touse', fast
            local __empty = (_rc == 0)
        }
        if `__empty' {
            di as error "no observations"
            exit 2001
        }
    }
    else {
        qui count if `touse'
        local N = r(N)
        if `N' == 0 {
            di as error "no observations"
            exit 2001
        }
    }

    * Detect if cluster variable is nested within (same as) an absorb variable
    * When cluster var = FE var, that FE shouldn't reduce DOF for VCE
    * Also check for two-way clustering (vce_type == 3)
    local nested_fe_index = 0
    if (`vce_type' == 2 | `vce_type' == 3) & "`cluster_var'" != "" {
        local fe_idx = 1
        foreach fe_var of local absorb {
            * a slope factor is never nested in the clusters
            if ("`fe_var'" == "`cluster_var'" | "`fe_var'" == "`cluster_var2'") & "`ext_slope_`fe_idx''" == "" {
                local nested_fe_index = `fe_idx'
            }
            local fe_idx = `fe_idx' + 1
        }
    }

    * Determine estimation method
    * 0 = 2SLS (default)
    * 1 = LIML
    * 2 = Fuller's modified LIML
    * 3 = k-class
    * 4 = GMM2S
    * 5 = CUE
    local est_method = 0
    local kclass_val = 0
    local fuller_val = 0

    * liml with kclass(): the k-class estimator, labelled LIML (ivreg2)
    local liml_kclass = ("`liml'" != "" & `kclass' != 0)
    if `liml_kclass' {
        local est_method = 3
        local kclass_val = `kclass'
    }
    * liml with fuller(): Fuller's modified LIML (ivreg2)
    else if `fuller' > 0 {
        local est_method = 2
        local fuller_val = `fuller'
    }
    else if "`liml'" != "" | `fuller' < 0 {
        local est_method = 1
    }
    else if `kclass' != 0 {
        local est_method = 3
        local kclass_val = `kclass'
    }
    else if "`gmm2s'" != "" {
        local est_method = 4
    }
    else if "`cue'" != "" {
        local est_method = 5
    }

    * The bootstrap's restrictions
    if `__bsrun' {
        local __what = cond(`__bs', "vce(bootstrap)", "fevce(bootstrap)")
        if "`b0'" != "" {
            di as error "civreghdfe: `__what' is not available with b0()"
            exit 198
        }
        if `"`smatrix'`wmatrix'"' != "" {
            di as error "civreghdfe: `__what' is not available with smatrix() or wmatrix() yet"
            exit 198
        }
        if `__bs' & `kernel_type' > 0 {
            di as error "civreghdfe: vce(bootstrap) is not available with kernel(), bw(), dkraay() or kiefer; resample panels with cluster(panelvar) instead"
            exit 198
        }
        if inlist(`est_method', 4, 5) & (`kernel_type' > 0 | `vce_type' > 2) {
            di as error "civreghdfe: `__what' with gmm2s or cue needs a robust or one-way cluster vce(), whose moment covariance each replicate re-estimates"
            exit 198
        }
        if `__bs' & `est_method' == 5 {
            di as text "note: CUE is re-optimized in every bootstrap replicate"
        }
        if `psd_code' {
            di as error "civreghdfe: `__what' is not available with psd0 or psda"
            exit 198
        }
    }
    if `__wild' {
        if inlist(`est_method', 4, 5) {
            di as error "civreghdfe: wildbootstrap() is the WRE bootstrap of 2SLS, LIML, Fuller and k-class estimates; gmm2s and cue are not supported"
            exit 198
        }
        if `kernel_type' > 0 | `vce_type' > 2 {
            di as error "civreghdfe: wildbootstrap() supports the robust and one-way cluster vce(), not kernel(), bw(), dkraay() or kiefer"
            exit 198
        }
        if `vce_type' == 0 {
            di as error "civreghdfe: wildbootstrap() studentizes with vce(robust) or vce(cluster); specify one"
            exit 198
        }
        if "`b0'" != "" | `"`smatrix'`wmatrix'"' != "" | `psd_code' {
            di as error "civreghdfe: wildbootstrap() is not available with b0(), smatrix(), wmatrix(), psd0 or psda"
            exit 198
        }
        if `K_endog' < 1 {
            di as error "civreghdfe: wildbootstrap() needs an endogenous regressor"
            exit 198
        }
    }

    * bvclean, implied by partial() as in ivreg2 (not with the bootstraps,
    * whose replicate matrices keep the base levels)
    if "`bvclean'" != "" & (`__bsrun' | `__wild') {
        di as error "civreghdfe: bvclean is not available with vce(bootstrap), fevce() or wildbootstrap()"
        exit 198
    }
    local __bvclean = ("`bvclean'" != "" | (("`partial'" != "" | `__pcons_given') & !`__bsrun' & !`__wild'))
    if `any_slopes' & (`__bs' | `__fe' | `__wild') {
        di as error "civreghdfe: vce(bootstrap), fevce() and wildbootstrap() are not available with heterogeneous slopes in absorb()"
        exit 198
    }

    if `maxiter' < 1 | missing(`tolerance') | `tolerance' <= 0 {
        di as error "civreghdfe: maxiter() and tolerance() must be positive"
        exit 198
    }

    * Set up scalars for plugin
    scalar __civreghdfe_K_endog = `K_endog'
    scalar __civreghdfe_K_exog = `K_exog'
    scalar __civreghdfe_K_iv = `K_iv'
    * i.f indicators the plugin builds: the level of each regressor and
    * excluded instrument, in the plugin's order (-1: an ordinary variable,
    * as is the constant column)
    if `__fvn_ok' {
        local __fvl `endogvars_fvlev' `exogvars_fvlev'
        if `has_cons' local __fvl `__fvl' -1
        local __fvl `__fvl' `instruments_fvlev'
        local __fvk : word count `__fvl'
        if `__fvk' > 0 {
            matrix __civreghdfe_fvlev = J(1, `__fvk', -1)
            forvalues __c = 1/`__fvk' {
                matrix __civreghdfe_fvlev[1, `__c'] = `: word `__c' of `__fvl''
            }
            scalar __civreghdfe_fvspec = 1
            * the first one on the same variable, read once from Stata
            local __fvs `endogvars_expanded' `exogvars_expanded' `instruments_expanded'
            if `: word count `__fvs'' == `__fvk' {
                matrix __civreghdfe_fvsrc = J(1, `__fvk', 0)
                forvalues __c = 2/`__fvk' {
                    local __p : list posof "`: word `__c' of `__fvs''" in __fvs
                    if `__p' < `__c' & `: word `__c' of `__fvl'' >= 0 matrix __civreghdfe_fvsrc[1, `__c'] = `__p'
                }
            }
        }
        else local __fvn_ok 0
    }
    scalar __civreghdfe_G = `G'
    scalar __civreghdfe_has_cluster = (`vce_type' == 2 | `vce_type' == 3)
    scalar __civreghdfe_has_cluster2 = (`vce_type' == 3)
    scalar __civreghdfe_has_weights = `has_weights'
    scalar __civreghdfe_weight_type = `weight_type'
    scalar __civreghdfe_iweight = ("`weight'" == "iweight")
    scalar __civreghdfe_vce_type = `vce_type'
    scalar __civreghdfe_maxiter = `maxiter'
    scalar __civreghdfe_map = `__map'
    if `__map' == 2 {
        scalar __civreghdfe_transform = `__transform'
        scalar __civreghdfe_accel = `__acceleration'
    }
    scalar __civreghdfe_tolerance = `tolerance'
    scalar __civreghdfe_verbose = ("`verbose'" != "")
    scalar __civreghdfe_nested_fe_index = `nested_fe_index'
    scalar __civreghdfe_est_method = `est_method'
    scalar __civreghdfe_kclass = `kclass_val'
    scalar __civreghdfe_fuller = `fuller_val'
    scalar __civreghdfe_coviv = ("`coviv'" != "")

    * Kernel VCE parameters (parsed with the other VCE options above)
    * Kernel types: 0=none, 1=Bartlett, 2=Parzen, 3=Quadratic Spectral,
    * 4=Truncated, 5=Tukey-Hanning. Kiefer: truncated kernel, the plugin sets
    * the bandwidth to the time span of the estimation sample.
    scalar __civreghdfe_kernel = `kernel_type'
    * -1: bw(auto), the plugin selects the bandwidth
    scalar __civreghdfe_bw = cond(`bw_auto', -1, `bw_val')
    scalar __civreghdfe_kiefer = `kiefer_val'
    * tsset structure: the plugin gets the panel and time variables (ts_mode
    * 2) or the time variable (1) after the weight, and the tsset delta
    scalar __civreghdfe_ts_mode = `ts_mode'
    scalar __civreghdfe_tdelta = `ts_delta'

    * DOF adjustment options
    scalar __civreghdfe_small = ("`small'" != "" | "`absorb'" != "")
    scalar __civreghdfe_has_cons = ("`noconstant'" == "")
    scalar __civreghdfe_dofminus = `dofminus'
    scalar __civreghdfe_sdofminus = `sdofminus'
    scalar __civreghdfe_nopartialsmall = ("`nopartialsmall'" != "")
    scalar __civreghdfe_dof_type = `dof_type'
    scalar __civreghdfe_dof_clusters = `dof_clusters'
    scalar __civreghdfe_dof_continuous = strpos(" `dofmethods' ", " continuous ") > 0
    scalar __civreghdfe_keepsingletons = ("`keepsingletons'" != "")
    scalar __civreghdfe_center = ("`center'" != "")
    * psd0 / psda; ivreg2's e(S), e(W), e(condzz), e(condxx) and e(ccev)
    * from the plugin (matrices created below, over the instruments)
    scalar __civreghdfe_psd = `psd_code'
    scalar __civreghdfe_store_sw = 1

    * vce_type 4 = Driscoll-Kraay, whose clusters are the time periods
    scalar __civreghdfe_has_cluster = (`vce_type' == 2 | `vce_type' == 3 | `vce_type' == 4)
    scalar __civreghdfe_vce_type = `vce_type'

    scalar __civreghdfe_has_b0 = 0

    * Parse and validate diagnostic test options and partial().
    * Each option names model terms: its varlist is expanded (factor variables,
    * time-series operators) and matched term by term against the expanded
    * model lists; base levels are skipped and duplicates ignored, as in ivreg2.
    * The plugin gets one 0/1 flag per plugin column (matrix
    * __civreghdfe_<option>_flags), maps the flags through its collinearity
    * checks, and errors if a tested column was dropped.
    * orthog() - test exogeneity of specified instruments, excluded or
    * included (an included one is treated as endogenous in the restricted
    * model, as ivreg2 does). The flags of the included ones are split off
    * once the partialled-out columns are known (below).
    local __orthog_terms
    local __endogtest_terms
    local __redundant_terms
    local n_orthog = 0
    local n_orthogx = 0
    local __on = 0
    local __kxo = 0
    tempname __oflags
    if "`orthog'" != "" {
        local __pcx _cons
        local __onames : list exogvars_names_all - __pcx
        _civreghdfe_optflags "`orthog'" "`__onames' `instruments_names_all'" `touse'
        if "`r(bad)'" != "" {
            di as error "Error: `r(bad)' listed in orthog() but does not appear as exogenous."
            exit 198
        }
        local __orthog_terms `r(terms)'
        if r(n) > 0 matrix `__oflags' = r(flags)
        local __on = r(n)
        local __kxo : word count `: list exogvars_coef - __pcx'
        local __kio : word count `instruments_coef'
        if `__on' > 0 & `__kio' > 0 {
            matrix __civreghdfe_orthog_flags = `__oflags'[1, `__kxo'+1...]
            forvalues __j = 1/`__kio' {
                if __civreghdfe_orthog_flags[1, `__j'] local ++n_orthog
            }
        }
    }
    scalar __civreghdfe_n_orthog = `n_orthog'

    * endogtest() - test endogeneity of specified regressors
    local n_endogtest = 0
    if "`endogtest'" != "" {
        _civreghdfe_optflags "`endogtest'" "`endogvars_names_all'" `touse'
        if "`r(bad)'" != "" {
            di as error "endogtest(): `r(bad)' is not an endogenous variable"
            exit 198
        }
        local __endogtest_terms `r(terms)'
        local n_endogtest = r(n)
        if `n_endogtest' > 0 matrix __civreghdfe_endogtest_flags = r(flags)
    }
    scalar __civreghdfe_n_endogtest = `n_endogtest'

    * redundant() - test redundancy of specified instruments
    local n_redundant = 0
    if "`redundant'" != "" {
        _civreghdfe_optflags "`redundant'" "`instruments_names_all'" `touse'
        if "`r(bad)'" != "" {
            di as error "redundant(): `r(bad)' is not an excluded instrument"
            exit 198
        }
        local __redundant_terms `r(terms)'
        local n_redundant = r(n)
        if `n_redundant' > 0 matrix __civreghdfe_redundant_flags = r(flags)
    }
    scalar __civreghdfe_n_redundant = `n_redundant'

    * partial() - variables to partial out via FWL
    * These must be exogenous variables; partial_terms keeps the matched model
    * terms (base levels included) so they are left out of e(b)
    local n_partial = 0
    local partial_terms ""
    * Without absorb(), partial() also partials out the constant, as ivreg2
    * does (with absorb() the constant is absorbed)
    local partial_cons = 0
    local __pc _cons
    if `has_cons' & ("`partial'" != "" | `__pcons_given') local partial_cons = 1
    if "`partial'" != "" {
        _civreghdfe_optflags "`partial'" "`exogvars_names_all'" `touse'
        if "`r(bad)'" != "" {
            di as error "partial(): `r(bad)' is not an exogenous variable"
            exit 198
        }
        local n_partial = r(n)
        local partial_terms `r(terms)'
        if `n_partial' > 0 matrix __civreghdfe_partial_flags = r(flags)
    }
    if `partial_cons' {
        * the constant is the last exogenous column
        if `n_partial' == 0 matrix __civreghdfe_partial_flags = J(1, `K_exog', 0)
        matrix __civreghdfe_partial_flags[1, `K_exog'] = 1
        local ++n_partial
        local partial_terms `partial_terms' _cons
    }
    scalar __civreghdfe_n_partial = `n_partial'

    * orthog() on included instruments: one flag per exogenous plugin column
    * that is not partialled out (the constant is not a variable)
    if "`orthog'" != "" & `__on' > 0 & `__kxo' > 0 {
        local __xf
        local __k = 0
        foreach __v of local exogvars_coef {
            local ++__k
            local __pf = 0
            if `n_partial' > 0 local __pf = (el(__civreghdfe_partial_flags, 1, `__k') != 0)
            if "`__v'" == "_cons" continue
            local __of = el(`__oflags', 1, `__k')
            if `__pf' & `__of' {
                di as error "Error: `__v' listed in orthog() but does not appear as exogenous."
                exit 198
            }
            if !`__pf' local __xf `__xf' `__of'
        }
        if `has_cons' & !`partial_cons' local __xf `__xf' 0
        local __xf : list retokenize __xf
        local __xf : subinstr local __xf " " ",", all
        if "`__xf'" != "" matrix __civreghdfe_orthogx_flags = (`__xf')
        foreach __f in `: subinstr local __xf "," " ", all' {
            if `__f' local ++n_orthogx
        }
    }
    scalar __civreghdfe_n_orthogx = `n_orthogx'

    * The instruments left after partial(), in the plugin's order (included,
    * then excluded), for smatrix(), wmatrix() and the system of first-stage
    * equations
    local __znames
    local __k = 0
    foreach __v of local exogvars_coef {
        local ++__k
        if `n_partial' > 0 {
            if el(__civreghdfe_partial_flags, 1, `__k') != 0 continue
        }
        local __znames `__znames' `__v'
    }
    local __zx_ct : word count `__znames'
    local __znames `__znames' `instruments_coef'
    local __zn : word count `__znames'
    matrix __civreghdfe_S = J(max(`__zn', 1), max(`__zn', 1), .)
    matrix __civreghdfe_W = J(max(`__zn', 1), max(`__zn', 1), .)
    matrix __civreghdfe_ccev = J(1, max(`K_endog', 1), .)

    * smatrix()/wmatrix(): the user's matrix, its rows and columns picked by
    * the instruments' names (ivreg2's matsort), in the plugin's order
    foreach __mo in smatrix wmatrix {
        if `"``__mo''"' == "" continue
        local __mn = cond("`__mo'" == "smatrix", "S0", "W0")
        tempname __um __uin
        capture matrix `__uin' = ``__mo''
        if _rc {
            local __rc = _rc
            di as error "invalid matrix ``__mo'' in `__mo' option"
            exit `__rc'
        }
        matrix `__um' = J(`__zn', `__zn', 0)
        local __bad = 0
        forvalues __i = 1/`__zn' {
            local __ri = rownumb(`__uin', "`: word `__i' of `__znames''")
            local __ci = colnumb(`__uin', "`: word `__i' of `__znames''")
            if missing(`__ri') | missing(`__ci') local __bad = 1
        }
        if `__bad' {
            di as error "-`__mo'- option error: supplied matrix columns/rows do not match IV list"
            exit 198
        }
        forvalues __j = 1/`__zn' {
            local __cj = colnumb(`__uin', "`: word `__j' of `__znames''")
            forvalues __i = 1/`__zn' {
                local __ri = rownumb(`__uin', "`: word `__i' of `__znames''")
                matrix `__um'[`__i', `__j'] = `__uin'[`__ri', `__cj']
            }
        }
        if !issymmetric(`__um') {
            * (ivreg2's message for both matrices)
            di as error "-smatrix- option error: supplied matrix is not symmetric"
            exit 198
        }
        matrix __civreghdfe_`__mn' = `__um'
    }

    * first, ffirst, sfirst, savefirst, savesfirst: ivreg2's first-stage
    * statistics and the system of first-stage and reduced-form equations
    * (dimensions before collinearity; the plugin fills what it keeps)
    local __want_ff = ("`first'`ffirst'`savefirst'`sfirst'`savesfirst'" != "" & `K_endog' > 0 & `K_inst_excl' > 0)
    * (also for the reduced form alone: its stored equation's e(S) is a
    * block of the system's)
    local __want_sys = (`__want_ff' | ("`rf'`saverf'" != "" & `K_endog' > 0 & `K_inst_excl' > 0))
    scalar __civreghdfe_ffirst = `__want_sys'
    if `__want_sys' {
        matrix __civreghdfe_firstmat = J(21, `K_endog', .)
        local __sfd = (`K_endog' + 1) * `__zn'
        matrix __civreghdfe_sfb = J(1, `__sfd', .)
        matrix __civreghdfe_sfV = J(`__sfd', `__sfd', .)
        matrix __civreghdfe_sfS = J(`__sfd', `__sfd', .)
    }

    * b0(): one coefficient per regressor, matched by name to e(b)'s
    * [endogenous, exogenous] columns (ivreg2's matsort), the partialled-out
    * regressors excluded
    if "`b0'" != "" {
        local __b0_names `endogvars_coef'
        foreach __v of local exogvars_coef {
            if !`: list __v in partial_terms' local __b0_names `__b0_names' `__v'
        }
        local __b0_k : word count `__b0_names'
        local __b0_bad = (colsof(`b0') != `__b0_k')
        matrix __civreghdfe_b0 = J(1, max(`__b0_k', 1), 0)
        local __j = 0
        foreach __v of local __b0_names {
            local ++__j
            local __c = colnumb(`b0', "`__v'")
            if missing(`__c') local __b0_bad = 1
            else matrix __civreghdfe_b0[1, `__j'] = `b0'[1, `__c']
        }
        if `__b0_bad' {
            di as error "-b0- option error: supplied b0 columns do not match regressor list"
            _ctools_cleanup civreghdfe
            exit 198
        }
        scalar __civreghdfe_has_b0 = 1
    }

    * Create output matrices (partialled-out regressors are not in e(b))
    local K_total = `K_endog' + `K_exog' - `n_partial'
    if `K_total' < 1 {
        di as error cond(`n_partial' > 0, "partial(): ", "") + "no regressors left to estimate"
        exit 198
    }
    tempname b_temp V_temp

    matrix `b_temp' = J(1, `K_total', 0)
    matrix `V_temp' = J(`K_total', `K_total', 0)
    matrix __civreghdfe_b = `b_temp'
    matrix __civreghdfe_V = `V_temp'

    * Build variable list for plugin
    * Order: depvar, endogvars, exogvars, excluded instruments, absorb, [cluster], [cluster2],
    *        [weight], [tsset panel], [tsset time], residual
    * The exogenous regressors are also instruments (K_iv counts them) but are
    * sent once; the plugin copies them into the instrument matrix.
    * Use expanded variables (factor variables converted to temp numeric vars)
    * The plugin numbers a single cluster variable itself (strings
    * included); an interaction is numbered here first
    forvalues dim = 1/2 {
        local cluster_name = cond(`dim' == 1, "`cluster_var'", "`cluster_var2'")
        local cluster_plugin_`dim' `cluster_name'
        if strpos("`cluster_name'", "#") {
            local cluster_parts : subinstr local cluster_name "#" " ", all
            tempvar cluster_id_`dim'
            quietly _ctools_group `cluster_parts' if `touse', generate(`cluster_id_`dim'')
            local cluster_plugin_`dim' `cluster_id_`dim''
        }
    }
    * A cluster variable that is also an absorbed effect's variable is read
    * once: the plugin takes its values from that factor (1-based position)
    forvalues dim = 1/2 {
        local __clg = 0
        local __clk = 0
        foreach __clfv of local absorb {
            local ++__clk
            if `__clg' == 0 & "`__clfv'" == "`cluster_plugin_`dim''" local __clg = `__clk'
        }
        scalar __civreghdfe_cl_fe_`dim' = `__clg'
    }
    local plugin_vars `depvar_var' `endogvars_expanded' `exogvars_expanded' `instruments_expanded' `absorb'
    if `vce_type' == 2 | `vce_type' == 3 | `vce_type' == 4 {
        local plugin_vars `plugin_vars' `cluster_plugin_1'
    }
    if `vce_type' == 3 {
        local plugin_vars `plugin_vars' `cluster_plugin_2'
    }
    if `has_weights' {
        local plugin_vars `plugin_vars' `weight_var'
    }
    if `ts_mode' == 2 {
        local plugin_vars `plugin_vars' `ts_ivar' `ts_tvar'
    }
    else if `ts_mode' == 1 {
        local plugin_vars `plugin_vars' `ts_tvar'
    }
    * Heterogeneous slopes: the slope variable of each slope factor follows
    * the tsset columns; __civreghdfe_slope_# flags the slope factors and
    * __civreghdfe_absvar_# names the absorbed effect each factor belongs to
    scalar __civreghdfe_num_slopes = 0
    forvalues g = 1/`G' {
        scalar __civreghdfe_slope_`g' = ("`ext_slope_`g''" != "")
        scalar __civreghdfe_absvar_`g' = `ext_absvar_`g''
        if "`ext_slope_`g''" != "" {
            local plugin_vars `plugin_vars' `ext_slope_`g''
            scalar __civreghdfe_num_slopes = __civreghdfe_num_slopes + 1
        }
    }
    * vce(conley): latitude, longitude, [time], [panel] follow the slopes;
    * __civreghdfe_conley_* hold the specification
    scalar __civreghdfe_conley_nvars = 0
    if `conley' {
        local plugin_vars `plugin_vars' `conley_vars'
        scalar __civreghdfe_conley_nvars = `conley_nvars'
    }

    * Residuals are created and stored only when asked for. The estimation
    * sample comes back in the sample marker, in which the plugin clears the
    * rows it drops.
    tempvar stored_resid
    scalar __civreghdfe_resid_idx = 0
    if "`residuals'" != "" {
        quietly mata: st_addvar("double", "`stored_resid'")
        local plugin_vars `plugin_vars' `stored_resid'
        local resid_idx : word count `plugin_vars'
        scalar __civreghdfe_resid_idx = `resid_idx'
    }
    scalar __civreghdfe_sample_clear = 1

    * vce(bootstrap), fevce(bootstrap): the resampling units and strata
    scalar __civreghdfe_bs_unit_idx = 0
    scalar __civreghdfe_bs_strata_idx = 0
    scalar __civreghdfe_bs_s_units = `bs_s_units'
    if "`bs_unitvar'" != "" {
        local plugin_vars `plugin_vars' `bs_unitvar'
        scalar __civreghdfe_bs_unit_idx = `: word count `plugin_vars''
    }
    if "`bs_stratavar'" != "" {
        local plugin_vars `plugin_vars' `bs_stratavar'
        scalar __civreghdfe_bs_strata_idx = `: word count `plugin_vars''
    }

    * The sample marker goes last, in place of if `touse': the plugin reads
    * it in parallel, where Stata answers an if one observation at a time
    local plugin_vars `plugin_vars' `touse'
    scalar __civreghdfe_touse = 1
    scalar __civreghdfe_marker_all = cond(`__fill_marker', 2, `__all_rows')

    * Build threads option string
    local threads_code ""
    if `threads' > 0 {
        local threads_code "threads(`threads')"
    }

    * Record Stata pre-processing time
    if `__lap' _ctools_lap t_stata_pre __ct_lap97 `__ct_lap97'

    * Call the C plugin
    if `__lap' quietly _ctools_clock __ct_lap99
    capture noisily plugin call ctools_plugin `plugin_vars', ///
        "civreghdfe `threads_code' iv_regression`=cond(`__bsrun' | `__wild', " retain", "")'"
    if _rc {
        local __rc = _rc
        * a tested variable the plugin dropped, in a model it could not fit
        * without that variable
        capture confirm scalar __civreghdfe_dropped_opt
        if _rc == 0 & `__rc' == 481 {
            _civreghdfe_dropped_test, orthog(`instruments_coef') endogtest(`endogvars_coef') ///
                redundant(`instruments_coef') orthogx(`: list __znames - instruments_coef')
            local __rc 198
        }
        _ctools_cleanup civreghdfe
        exit `__rc'
    }
    * a plugin that did not update the marker would leave the dropped rows
    * in e(sample), and one that did not build the i.f indicators would have
    * used the factor variables themselves
    capture confirm scalar __civreghdfe_marked
    if !_rc & `__fvn_ok' capture confirm scalar __civreghdfe_fvdone
    if !_rc & `__map' == 2 capture confirm scalar __civreghdfe_map_applied
    * (and one that did not fill the marker would have read it unfilled)
    if !_rc & `__fill_marker' capture confirm scalar __civreghdfe_marker_filled
    if _rc {
        di as error "civreghdfe: rebuild the ctools plugin alongside the ado files"
        if `__bsrun' | `__wild' capture _civreghdfe_bs_release
        _ctools_cleanup civreghdfe
        exit 601
    }
    if missing(`N') & "`weight'" == "fweight" {
        capture confirm scalar __civreghdfe_N_rows
        if !_rc local N = scalar(__civreghdfe_N_rows) + scalar(__civreghdfe_num_singletons)
        else {
            * an older plugin: the marker holds just the estimation rows now
            quietly count if `touse'
            local N = r(N) + scalar(__civreghdfe_num_singletons)
        }
    }
    if missing(`N') local N = scalar(__civreghdfe_N) + scalar(__civreghdfe_num_singletons)

    * ivreg2 removes collinear variables before it partials out the fixed
    * effects, in its own order (ivreg2's CheckDupsCollin), and an endogenous
    * regressor collinear with the instruments becomes exogenous. The plugin
    * finds collinearity after partialling, which includes the collinearity
    * that the fixed effects create. When it dropped anything, ivreg2's rules
    * are applied to the variables over the estimation sample; if they drop
    * or reclassify a term, the model is estimated again with ivreg2's lists
    * (dropped terms omitted), as ivreg2 then estimates it. nocollin skips
    * the rules, as in ivreg2.
    local __plugin_dropped = 0
    capture local __plugin_dropped = scalar(__civreghdfe_num_collinear) + scalar(__civreghdfe_z_dropped)
    capture local __plugin_dropped = `__plugin_dropped' + scalar(__civreghdfe_endo_in_z)
    if "`civrerun'`nocollin'" == "" & `__plugin_dropped' > 0 & `__plugin_dropped' < . {
        tempvar __civ_sample
        quietly gen byte `__civ_sample' = `touse'
        * The collinearity rules below read the regressors as Stata
        * variables: the i.f indicators the plugin built are made here, as
        * fvrevar would have made them (only when the plugin dropped a column)
        if `__fvn_ok' {
            foreach __grp in endogvars exogvars instruments {
                local __new
                local __j = 0
                foreach __v of local `__grp'_expanded {
                    local ++__j
                    local __l : word `__j' of ``__grp'_fvlev'
                    if "`__l'" == "" local __l = -1
                    if `__l' >= 0 {
                        tempvar __ind
                        quietly generate byte `__ind' = (`__v' == `__l') if `__civ_sample'
                        local __new `__new' `__ind'
                    }
                    else local __new `__new' `__v'
                }
                local `__grp'_expanded `__new'
            }
        }
        local __cx_exog : list exogvars_expanded - _cons_var
        local __cx_exogn : list exogvars_coef - __pc
        _civreghdfe_collin, touse(`__civ_sample') endo(`endogvars_coef') endovars(`endogvars_expanded') ///
            inexog(`__cx_exogn') inexogvars(`__cx_exog') exexog(`instruments_coef') ///
            exexogvars(`instruments_expanded') wvar(`weight_var') wtype(`weight') `noconstant'
        * a term that ivreg2 drops cannot be tested
        local __civ_collin `r(collin)'
        foreach __opt in orthog endogtest redundant {
            local __v : list __`__opt'_terms & __civ_collin
            if "`__v'" != "" {
                gettoken __v : __v
                _civreghdfe_dropped_test, option(`__opt') term(`__v')
                if `__bsrun' | `__wild' capture _civreghdfe_bs_release
                _ctools_cleanup civreghdfe
                exit 198
            }
        }
        local __civ_changed = r(changed)
        * every regressor is constant or collinear and dropped: the second
        * pass would have nothing to estimate, and the first one, whose
        * coefficients are all omitted, stands (as ivreghdfe)
        if `__civ_changed' & `G' > 0 & `n_partial' == 0 {
            local __left `endogvars_coef' `__cx_exogn'
            local __left : list __left - __civ_collin
            if "`__left'" == "" local __civ_changed 0
        }
        if `__civ_changed' {
            local __civ_ecollin `r(ecollin)'
            foreach __g in endo inexog exexog {
                local __mata_`__g' `r(`__g')'
            }
            * The new lists, with the base levels where the first pass had
            * them; reclassified endogenous regressors leave the endogenous
            * list and come first among the included exogenous regressors,
            * as ivreg2 orders them
            local __n_ec : word count `__civ_ecollin'
            foreach __pair in "endo endogvars" "inexog exogvars" "exexog instruments" {
                gettoken __g __o : __pair
                local __o = strtrim("`__o'")
                local __new `__mata_`__g''
                local __lead
                if "`__g'" == "inexog" {
                    forvalues __j = 1/`__n_ec' {
                        gettoken __nn __new : __new
                        local __lead `__lead' `__nn'
                    }
                }
                local __full
                _ctools_fvsplit, names(``__o'_names_all')
                local __bflags `r(base)'
                foreach __name of local `__o'_names_all {
                    gettoken __bf __bflags : __bflags
                    if "`__name'" == "_cons" continue
                    if "`__g'" == "endo" & `: list __name in __civ_ecollin' continue
                    if `__bf' local __full `__full' `__name'
                    else {
                        gettoken __nn __new : __new
                        local __full `__full' `__nn'
                    }
                }
                local __rerun_`__g' `__lead' `__full'
            }
            if "`__civ_ecollin'" != "" {
                di as text "Warning - endogenous variable(s) collinear with instruments"
                di as text "Vars now exogenous:" _col(21) "`__civ_ecollin'"
            }
            if "`__civ_collin'" != "" {
                di as text "Warning - collinearities detected"
                di as text "Vars dropped:" _col(21) "`__civ_collin'"
            }
            local __wgt
            if "`weight'" != "" local __wgt [`weight'=`weight_var']
            local __rerun_spec `depvar' `__rerun_inexog'
            if `is_iv_model' local __rerun_spec `__rerun_spec' (`__rerun_endo' = `__rerun_exexog')
            local __first_singletons = scalar(__civreghdfe_num_singletons)
            local __first_rows = scalar(__civreghdfe_N_rows)
            * (fweights: e(N_full) counts observations, not rows)
            if "`weight'" == "fweight" local __first_rows = scalar(__civreghdfe_N)
            _ctools_cleanup civreghdfe
            if `"`__civ_opts'"' == "" local __civ_opts ","
            civreghdfe `__rerun_spec' if `__civ_sample' `__wgt' `__civ_opts' civrerun ///
                civcollin(`__civ_collin') civecollin(`__civ_ecollin') civdups(`__dups') ///
                civinstd(`__post_instd') civinexog(`__post_inexog') civexexog(`__post_exexog')
            * with noreturn the rerun posts nothing: e() is the previous
            * command's and must not be touched
            if "`noreturn'" == "" {
                ereturn local cmdline `"`cmdline'"'
                ereturn scalar num_singletons = e(num_singletons) + `__first_singletons'
                ereturn scalar N_full = `__first_rows' + `__first_singletons'
                if "`weight'" != "" ereturn local wexp `"`__weight_typed'"'
            }
            exit
        }
    }
    * The final fit dropped a variable that was to be tested (absorbed by the
    * fixed effects, or collinear with nocollin)
    capture confirm scalar __civreghdfe_dropped_opt
    if !_rc {
        _civreghdfe_dropped_test, orthog(`instruments_coef') endogtest(`endogvars_coef') ///
            redundant(`instruments_coef') orthogx(`: list __znames - instruments_coef')
        if `__bsrun' | `__wild' capture _civreghdfe_bs_release
        _ctools_cleanup civreghdfe
        exit 198
    }
    local __collin `civcollin'
    local __ecollin `civecollin'

    * partial() variables the plugin dropped as collinear or absorbed by the FEs.
    * Without absorb() ivreg2 drops them from partial() before counting, so
    * they leave e(partial), e(partial_ct) and the small-sample degrees of
    * freedom (n_partial_dof); with absorb() ivreghdfe still counts them.
    local n_partial_dof = `n_partial'
    local __pdropped ""
    if `n_partial' > 0 {
        local __k = 0
        foreach __v of local exogvars_coef {
            local ++__k
            if el(__civreghdfe_partial_flags, 1, `__k') == 2 {
                di as text "note: `__v' omitted from partial() because of collinearity"
                if `G' == 0 {
                    local --n_partial_dof
                    local __pdropped `__pdropped' `__v'
                }
            }
        }
    }
    if `__lap' {
        _ctools_lap t_plugin __ct_lap99 `__ct_lap99'
        quietly _ctools_clock __ct_lap98
    }

    * If noreturn specified, skip all result retrieval and e() posting
    if "`noreturn'" != "" {
        di as text "(noreturn specified - skipping result storage)"
        if `__bsrun' | `__wild' capture _civreghdfe_bs_release
        if "`residuals'" != "" _civreghdfe_publish `stored_resid', names(`residuals') `residuals2'
        _ctools_cleanup civreghdfe
        exit 0
    }

    * wildbootstrap(): on the final fit, before fevce()'s pairs replicates.
    * The tested coefficients are named by the plugin's columns: the
    * endogenous, then the exogenous regressors that were not partialled out.
    local wb_names `endogvars_coef'
    foreach __v of local exogvars_coef {
        if !`: list __v in partial_terms' local wb_names `wb_names' `__v'
    }
    if `__wild' {
        capture noisily _civreghdfe_wild, reps(`wb_reps') type(`wb_type') null(`wb_null') ///
            ptype(`wb_ptype_code') enumerate(`wb_enumerate') ///
            partialled(`=("`wb_fedgp'" == "partialled")') ci(`wb_ci') level(`wb_level') ///
            dots(`wb_dots') vcetype(`vce_type') names(`wb_names') coefs(`wb_coefs') ///
            seed(`"`wb_seed'"') threads(`"`threads_code'"') vcevar(`wb_vcevar') ///
            bootvar(`wb_bootvar') keep(`__fe') projected(`wb_projected')
        local wb_rc = _rc
        if `wb_rc' {
            capture _civreghdfe_bs_release
            _ctools_cleanup civreghdfe
            exit `wb_rc'
        }
        local wb_rngstate `"`r(rngstate)'"'
        local wb_test `r(test)'
        local wb_B = r(reps)
        local wb_enum = r(enumerated)
        local wb_C = r(C)
        local wb_path = r(path)
    }

    * vce(bootstrap), fevce(bootstrap): the replicates on the final fit (after
    * ivreg2's collinearity rerun, which bootstraps in its own pass)
    local fe_se_tmp
    local fe_nrep_tmp
    local fe_lb_tmp
    local fe_ub_tmp
    local fe_dse_tmp
    if `__bsrun' {
        if `__fe' {
            foreach __n of local fe_se_names {
                tempvar __t1
                quietly generate double `__t1' = .
                local fe_se_tmp `fe_se_tmp' `__t1'
            }
            foreach __n of local fe_nrep_names {
                tempvar __t1
                quietly generate long `__t1' = .
                local fe_nrep_tmp `fe_nrep_tmp' `__t1'
            }
            foreach __n of local fe_lb_names {
                tempvar __t1
                quietly generate double `__t1' = .
                local fe_lb_tmp `fe_lb_tmp' `__t1'
            }
            foreach __n of local fe_ub_names {
                tempvar __t1
                quietly generate double `__t1' = .
                local fe_ub_tmp `fe_ub_tmp' `__t1'
            }
            if "`fe_dse'" != "" {
                tempvar fe_dse_tmp
                quietly generate double `fe_dse_tmp' = .
            }
            matrix __civreghdfe_bs_fe_targets = J(1, `G', 0)
            forvalues __g = 1/`G' {
                matrix __civreghdfe_bs_fe_targets[1, `__g'] = `: word `__g' of `fe_targets_flags''
            }
        }
        local bs_savetmp
        if `"`bs_save_file'"' != "" tempfile bs_savetmp
        capture noisily _civreghdfe_bootstrap, reps(`bs_reps') seed(`"`bs_seed'"') ///
            draws(`bs_draws') dots(`bs_dots') level(`bs_level') mse(`bs_mse') ///
            threads(`"`threads_code'"') coef(`__bs') fe(`__fe') kb(`=colsof(__civreghdfe_b)') ///
            fevars(`fe_se_tmp' `fe_nrep_tmp' `fe_lb_tmp' `fe_ub_tmp' `fe_dse_tmp') ///
            nfe(`: word count `fe_se_names'') nreps(`=`__fe' & `fe_nreps'') ci(`=`__fe' & `fe_ci'') ///
            dse(`=("`fe_dse'" != "")') bsdraws(`bs_bsdraws') savefile(`"`bs_savetmp'"') ///
            every(`bs_save_every') `=cond("`bs_strata'" != "" & "`bs_unitvar'" == "", "strataobs", "")'
        local bs_rc = _rc
        local bs_rngstate `"`r(rngstate)'"'
        if !`bs_rc' {
            local bs_nunits = scalar(__civreghdfe_bs_U)
            local bs_nstrata = scalar(__civreghdfe_bs_S)
        }
        if `bs_rc' {
            capture _civreghdfe_bs_release
            _ctools_cleanup civreghdfe
            exit `bs_rc'
        }
    }

    * Retrieve results
    local N_used = scalar(__civreghdfe_N)
    local df_r = scalar(__civreghdfe_df_r)
    * iweights: N is the integer part of their sum, as ivreg2 posts it, and
    * so are the residual dof
    if "`weight'" == "iweight" {
        local df_r = `df_r' - (`N_used' - floor(`N_used'))
        local N_used = floor(`N_used')
    }
    local df_a = scalar(__civreghdfe_df_a)
    local df_a_for_vce = scalar(__civreghdfe_df_a_for_vce)
    local K = scalar(__civreghdfe_K)
    local rss = scalar(__civreghdfe_rss)
    local tss = scalar(__civreghdfe_tss)
    local r2 = scalar(__civreghdfe_r2)
    local rmse = scalar(__civreghdfe_rmse)

    * Kiefer's bandwidth is the time span T = tmax - tmin + 1 of the
    * estimation sample (ivreg2's bw for kiefer)
    if `kiefer_val' {
        capture local bw_val = scalar(__civreghdfe_tspan) + 1
    }
    * bw(auto): the bandwidth the plugin selected
    if `bw_auto' {
        capture local bw_val = scalar(__civreghdfe_bw_auto)
    }

    * Get number of levels for each FE (for absorbed DOF table)
    forval g = 1/`G' {
        capture confirm scalar __civreghdfe_num_levels_`g'
        if _rc == 0 {
            local fe_levels_`g' = scalar(__civreghdfe_num_levels_`g')
        }
        else {
            local fe_levels_`g' = .
        }
        local fe_nested_`g' = 0
    }

    * Read nested FE detection from C plugin (computed during plugin call):
    * an effect nested in either cluster dimension (or in the Driscoll-Kraay
    * time clusters)
    if inlist(`vce_type', 2, 3, 4) {
        forval g = 1/`G' {
            capture local fe_nested_`g' = scalar(__civreghdfe_fe_nested_`g')
            if _rc != 0 local fe_nested_`g' = 0
        }
    }

    * Read mobility groups (connected components) for multi-way FE redundancy
    capture local mobility_groups = scalar(__civreghdfe_mobility_groups)
    if _rc != 0 | "`mobility_groups'" == "" | "`mobility_groups'" == "." {
        local mobility_groups = 0
    }

    if `vce_type' == 2 | `vce_type' == 3 | `vce_type' == 4 {
        local N_clust = scalar(__civreghdfe_N_clust)
    }
    if `vce_type' == 3 {
        capture local N_clust1 = scalar(__civreghdfe_N_clust1)
        if _rc != 0 local N_clust1 = `N_clust'
        capture local N_clust2 = scalar(__civreghdfe_N_clust2)
        if _rc != 0 local N_clust2 = 0
    }

    * Get coefficient vector and VCE (already in [endog, exog] order from C)
    matrix `b_temp' = __civreghdfe_b
    matrix `V_temp' = __civreghdfe_V

    * Build variable names in [endog, exog] order (matching C output)
    * Use coefficient names which have proper factor variable notation
    * Exclude partialled variables from varnames
    * Also build full names list (including base/omitted levels) for ivreghdfe compatibility
    local varnames ""
    local varnames_full ""
    foreach v of local endogvars_coef {
        local varnames `varnames' `v'
    }
    if "`endogvars'" != "" {
        foreach v of local endogvars_names_all {
            local varnames_full `varnames_full' `v'
        }
    }
    foreach v of local exogvars_coef {
        * Skip partialled-out terms (partial_terms holds the expanded model names)
        if !`: list v in partial_terms' {
            local varnames `varnames' `v'
        }
    }
    if "`exogvars'" != "" | `has_cons' {
        foreach v of local exogvars_names_all {
            if !`: list v in partial_terms' {
                local varnames_full `varnames_full' `v'
            }
        }
    }

    * Update K_exog to reflect partialled variables removed
    local K_exog = `K_exog' - `n_partial'
    local K_total = `K_exog' + `K_endog'

    * Force VCE symmetry (numerical precision fix)
    tempname V_sym
    matrix `V_sym' = (`V_temp' + `V_temp'') / 2
    matrix `V_temp' = `V_sym'

    * e(b) and e(V) in ivreghdfe's layout: zeros for the base/omitted
    * factor-variable levels, which were not sent to the plugin, and the o.
    * prefix for the columns it found collinear.
    * (without factor-variable terms none is a placeholder: no 0.3 ms call)
    if strpos(`"`varnames_full'"', ".") {
        _ctools_fvsplit, names(`varnames_full')
        local base_flags `r(base)'
    }
    else {
        local base_flags
        foreach __n of local varnames_full {
            local base_flags `base_flags' 0
        }
    }
    local K_active : word count `varnames'
    local K_full : word count `varnames_full'
    if `K_full' > `K_active' {
        local K_mapped = 0
        foreach __f of local base_flags {
            if !`__f' local K_mapped = `K_mapped' + 1
        }
        if `K_mapped' != `K_active' | colsof(`b_temp') != `K_active' {
            di as error "civreghdfe: cannot map the estimated coefficients onto the factor-variable terms"
            exit 498
        }
    }

    * Collinearity flags are in the plugin's [exog, endog] order; the columns
    * are in [endog, exog] order (ivreghdfe's convention)
    capture confirm scalar __civreghdfe_num_collinear
    local __any_collinear = (_rc == 0)
    if `__any_collinear' local __any_collinear = (scalar(__civreghdfe_num_collinear) > 0)
    local collinear_flags ""
    forvalues __k = 1/`K_active' {
        local __is_collin = 0
        if `__any_collinear' {
            local __c = cond(`__k' <= `K_endog', `K_exog' + `__k', `__k' - `K_endog')
            capture local __is_collin = (scalar(__civreghdfe_collinear_`__c') == 1)
            if _rc != 0 local __is_collin = 0
            if `__is_collin' local __rank_x `__rank_x' `: word `__k' of `varnames''
        }
        local collinear_flags `collinear_flags' `__is_collin'
    }

    tempname b_full V_full
    _ctools_ebv `b_full' `V_full', names(`varnames_full') base(`base_flags') ///
        bmatrix(`b_temp') vmatrix(`V_temp') collinear(`collinear_flags') colnames(varnames)
    matrix `b_temp' = `b_full'
    matrix `V_temp' = `V_full'
    matrix rownames `b_temp' = `depvar'
    * ivreg2's "0" varlists come from these names (base levels and omitted
    * terms included)
    local __b0names : colnames `b_temp'
    * bvclean (implied by partial(), as in ivreg2): e(b) and e(V) without
    * the base levels and omitted terms; Stata names the factor levels as
    * ivreg2's matrix colnames does
    if `__bvclean' {
        tempname __om
        _ms_omit_info `b_temp'
        matrix `__om' = r(omit)
        local __keep
        local __keepn
        forvalues __j = 1/`=colsof(`b_temp')' {
            if !`__om'[1, `__j'] {
                local __keep `__keep' `__j'
                local __keepn `__keepn' `: word `__j' of `__b0names''
            }
        }
        if "`__keep'" != "" {
            mata: st_matrix(st_local("b_temp"), st_matrix(st_local("b_temp"))[1, strtoreal(tokens(st_local("__keep")))])
            mata: st_matrix(st_local("V_temp"), st_matrix(st_local("V_temp"))[strtoreal(tokens(st_local("__keep"))), strtoreal(tokens(st_local("__keep")))])
            matrix colnames `b_temp' = `__keepn'
            matrix colnames `V_temp' = `__keepn'
            matrix rownames `V_temp' = `__keepn'
            matrix rownames `b_temp' = `depvar'
        }
    }
    * saving(): the replicate file's column of each e(b) term (0 for terms
    * fixed at zero), by the layout of e(b)
    if `"`bs_save_file'"' != "" {
        tempname bs_map __smv __smx __smV
        local __Kb = colsof(__civreghdfe_b)
        matrix `__smv' = J(1, `__Kb', 0)
        forvalues __k = 1/`__Kb' {
            matrix `__smv'[1, `__k'] = `__k'
        }
        matrix `__smv' = diag(`__smv')
        _ctools_ebv `__smx' `__smV', names(`varnames_full') base(`base_flags') ///
            bmatrix(__civreghdfe_b) collinear(`collinear_flags') vmatrix(`__smv')
        matrix `bs_map' = vecdiag(`__smV')
    }

    * Compute Wald F-statistic BEFORE posting (b' * V^{-1} * b / K)
    tempname Vinv b_col wald_temp wald_stat
    * Not `omitted': that local holds the omitted display option
    tempname slope_b slope_V omit_flags
    _ms_omit_info `b_temp'
    matrix `omit_flags' = r(omit)
    local slope_indices
    local names : colnames `b_temp'
    local j = 0
    foreach name of local names {
        local ++j
        if "`name'" != "_cons" & !`omit_flags'[1,`j'] local slope_indices `slope_indices' `j'
    }
    local model_df = 0
    local F_wald = .
    matrix `wald_stat' = J(1,1,.)
    if "`slope_indices'" != "" {
        * every column is a slope in the common case (no _cons, none omitted)
        if `: word count `slope_indices'' == colsof(`b_temp') {
            matrix `slope_b' = `b_temp'
            matrix `slope_V' = `V_temp'
        }
        else {
            mata: st_matrix(st_local("slope_b"), st_matrix(st_local("b_temp"))[., strtoreal(tokens(st_local("slope_indices")))])
            mata: st_matrix(st_local("slope_V"), st_matrix(st_local("V_temp"))[strtoreal(tokens(st_local("slope_indices"))), strtoreal(tokens(st_local("slope_indices")))])
        }
        * ivreg2 divides the omnibus Wald by the active slope count,
        * including when clustering makes the covariance rank deficient.
        local model_df : word count `slope_indices'
        matrix `Vinv' = syminv(`slope_V')
        matrix `b_col' = `slope_b''
        matrix `wald_temp' = `Vinv' * `b_col'
        matrix `wald_stat' = `slope_b' * `wald_temp'
        local F_wald = `wald_stat'[1,1] / `model_df'
        * No testable restriction (a perfect fit leaves V at rounding
        * noise): missing, as ivreg2's test gives
        if diag0cnt(`Vinv') == `model_df' local F_wald = .
    }

    * vce(bootstrap): e(V) is the bootstrap covariance in e(b)'s layout, the
    * base VCE's goes to e(V_modelbased), and the Wald test of the slopes
    * is chi2
    local bs_chi2 = .
    if `__bs' {
        tempname V_mb V_bs __bx __bd __D __Vb
        matrix `V_mb' = `V_temp'
        matrix `__Vb' = (__civreghdfe_bs_V + __civreghdfe_bs_V') / 2
        local __ebv names(`varnames_full') base(`base_flags') bmatrix(__civreghdfe_b) ///
            collinear(`collinear_flags')
        _ctools_ebv `__bx' `V_bs', `__ebv' vmatrix(`__Vb')
        foreach __v in b se bias z0 {
            tempname bs_`__v'
            matrix `__D' = diag(__civreghdfe_bs_`__v')
            _ctools_ebv `__bx' `__bd', `__ebv' vmatrix(`__D')
            matrix `bs_`__v'' = vecdiag(`__bd')
        }
        foreach __v in ci_normal ci_percentile ci_bc {
            tempname bs_`__v'
            forvalues __r = 1/2 {
                matrix `__D' = diag(__civreghdfe_bs_`__v'[`__r', 1...])
                _ctools_ebv `__bx' `__bd', `__ebv' vmatrix(`__D')
                matrix `bs_`__v'' = nullmat(`bs_`__v'') \ vecdiag(`__bd')
            }
        }
        * As _bs_sum: a term that is zero in every replicate has no
        * bias-corrected interval or z0
        forvalues __j = 1/`=colsof(`b_temp')' {
            if `V_bs'[`__j', `__j'] == 0 & `b_temp'[1, `__j'] == 0 {
                matrix `bs_z0'[1, `__j'] = .
                matrix `bs_ci_bc'[1, `__j'] = .
                matrix `bs_ci_bc'[2, `__j'] = .
            }
        }
        if "`slope_indices'" != "" {
            tempname __Vs __Vsi __W
            mata: st_matrix(st_local("__Vs"), st_matrix(st_local("V_bs"))[strtoreal(tokens(st_local("slope_indices"))), strtoreal(tokens(st_local("slope_indices")))])
            matrix `__Vsi' = syminv(`__Vs')
            matrix `__W' = `slope_b' * `__Vsi' * `slope_b''
            local bs_chi2 = `__W'[1,1]
            if diag0cnt(`__Vsi') == `model_df' local bs_chi2 = .
        }
        matrix `V_temp' = `V_bs'
    }

    * When publishing data or stored equations, an interrupted fit must
    * leave no e() referring to outputs that do not exist.
    if "`__outputs'`savefirst'`saverf'`savesfirst'" != "" c_local __publishing 1
    * Post results
    ereturn clear
    local depname_use = cond("`depname'" != "", "`depname'", "`depvar'")
    * No buildfvinfo, as in ivreghdfe: the constant is partialled out, and
    * without _cons in e(b) Stata's estimability check rejects estimable
    * margins such as dydx() over factor interactions.
    * With no surviving slopes ivreghdfe posts the original names for
    * the all-zero system. Change only its stripes, after the rank and
    * Wald calculations. The omission lists still identify those terms.
    if !`K' & `G' & `K_full' == `K_active' & !`__bvclean' {
        matrix colnames `b_temp' = `varnames_full'
        matrix colnames `V_temp' = `varnames_full'
        matrix rownames `V_temp' = `varnames_full'
        local __b0names `varnames_full'
    }
    ereturn post `b_temp' `V_temp', esample(`touse') depname(`depname_use')
    * The weights and margins permissions, which postestimation commands reuse
    if `has_weights' {
        ereturn local wtype "`weight'"
        * Weight expressions are evaluated in a temporary column. Prediction
        * and estimates restore need the expression once that column is gone.
        ereturn local wexp `"`__weight_typed'"'
    }
    ereturn local marginsok "XB default"
    if `K_endog' > 0 ereturn local marginsnotok "Residuals SCores"

    * Store scalars
    ereturn scalar N = `N_used'
    if "`small'`absorb'" != "" {
        * (z statistics with the bootstrap covariance)
        if !`__bs' ereturn scalar df_r = `df_r'
        ereturn local small "small"
    }
    * Report df_a_for_vce when clustering (matches ivreghdfe behavior)
    * When FE is nested in cluster, df_a_for_vce = 0
    if `vce_type' == 2 | `vce_type' == 3 | `vce_type' == 4 {
        ereturn scalar df_a = `df_a_for_vce'
    }
    else {
        ereturn scalar df_a = `df_a'
    }
    ereturn scalar K = `K'
    ereturn scalar level = `level'
    ereturn scalar K_endog = `K_endog'
    ereturn scalar K_exog = `K_exog'
    ereturn scalar K_iv = `K_iv'
    ereturn scalar G = `G'

    if `vce_type' == 2 | `vce_type' == 3 | `vce_type' == 4 {
        ereturn scalar N_clust = `N_clust'
        if `vce_type' == 3 {
            ereturn scalar N_clust1 = `N_clust1'
            ereturn scalar N_clust2 = `N_clust2'
        }
        else {
            ereturn scalar N_clust1 = `N_clust'
        }
    }

    * Store first-stage F statistics. The plugin numbers them over the
    * endogenous regressors it kept; e(F_first#) follows the model's
    * endogenous regressors, missing for one dropped as collinear.
    * Positions are those of the endogenous terms, omitted ones included
    * (base levels are not terms)
    local __fs_terms
    local __fs_omit
    if strpos(`"`endogvars_names_all'"', ".") {
        _ctools_fvsplit, names(`endogvars_names_all')
        local __bfl `r(base)'
    }
    else {
        local __bfl
        foreach __n of local endogvars_names_all {
            local __bfl `__bfl' 0
        }
    }
    foreach __n of local endogvars_names_all {
        gettoken __b __bfl : __bfl
        if !`__b' {
            local __fs_terms `__fs_terms' `__n'
            local __fs_omit `__fs_omit' 0
        }
        else if regexm("`__n'", "o[LFDSc0-9]*\.") & !regexm("`__n'", "b[LFDSc0-9]*\.") {
            local __fs_terms `__fs_terms' `__n'
            local __fs_omit `__fs_omit' 1
        }
    }
    local __n_fs : word count `__fs_terms'
    local __fs_kept = 0
    local __fs_col = 0
    forvalues e = 1/`__n_fs' {
        local __fs_index_`e' = 0
        if `: word `e' of `__fs_omit'' {
            ereturn scalar F_first`e' = .
            continue
        }
        local ++__fs_col
        if `: word `__fs_col' of `collinear_flags'' {
            ereturn scalar F_first`e' = .
            continue
        }
        local ++__fs_kept
        local __fs_index_`e' = `__fs_kept'
        capture scalar `temp_F' = scalar(__civreghdfe_F1_`__fs_kept')
        if _rc == 0 {
            ereturn scalar F_first`e' = `temp_F'
        }
    }

    * Store macros
    ereturn local predict "civreghdfe_p"
    ereturn local resid "`residuals'"
    ereturn local cmd "civreghdfe"
    _civreghdfe_identity `__ctools_plugin_version'
    ereturn local cmdline `"`cmdline'"'
    ereturn local depvar "`depname_use'"
    ereturn local endogvars "`endogvars'"
    ereturn local exogvars "`exogvars'"
    ereturn local instruments "`instruments'"
    ereturn local absorb "`absorb_names'"
    * ivreg2's duplicates, dropped collinear terms and reclassified
    * endogenous regressors
    ereturn local dups "`__dups'"
    ereturn local collin "`__collin'"
    ereturn local ecollin "`__ecollin'"
    ereturn scalar nocollin = ("`nocollin'" != "")
    * partial(): the partialled-out terms, which e(b) leaves out (predict needs them)
    ereturn scalar partial_ct = `n_partial_dof'
    * (without _cons, as ivreg2 lists them)
    if `n_partial_dof' > 0 ereturn local partial "`: list partial_terms - __pc'"
    if "`__pdropped'" != "" {
        local __pkept `e(partial)'
        local __pkept : list __pkept - __pdropped
        ereturn local partial "`__pkept'"
    }

    * ivreg2's e(model): liml (LIML, Fuller's LIML, liml with kclass()),
    * kclass, cue (CUE, b0()), gmm2s, gmmw (wmatrix(), set below), iv, or
    * ols without endogenous regressors. e(title) is set with the display
    * information below.
    if "`b0'" != "" ereturn local model "cue"
    else if `liml_kclass' | inlist(`est_method', 1, 2) ereturn local model "liml"
    else if `est_method' == 3 ereturn local model "kclass"
    else if `est_method' == 4 ereturn local model "gmm2s"
    else if `est_method' == 5 ereturn local model "cue"
    else ereturn local model = cond(`K_endog' == 0, "ols", "iv")
    if `liml_kclass' {
        ereturn scalar kclass = `kclass_val'
        * (ivreg2 computes no LIML lambda when k is given)
        ereturn scalar lambda = .
    }
    else if inlist(`est_method', 1, 2) {
        capture ereturn scalar lambda = scalar(__civreghdfe_lambda)
        capture ereturn scalar kclass = scalar(__civreghdfe_k)
        if `est_method' == 2 ereturn scalar fuller = `fuller_val'
    }
    else if `est_method' == 3 ereturn scalar kclass = `kclass_val'

    * Note: Don't set vcetype for unadjusted case to match ivreghdfe display format
    if `vce_type' == 1 {
        ereturn local vcetype "Robust"
    }
    else if `vce_type' == 2 {
        ereturn local vcetype "Robust"
        ereturn local clustvar "`cluster_var'"
    }
    else if `vce_type' == 3 {
        ereturn local vcetype "Robust"
        * Both variables, as ivreghdfe posts them
        ereturn local clustvar "`cluster_var' `cluster_var2'"
        ereturn local clustvar1 "`cluster_var'"
        ereturn local clustvar2 "`cluster_var2'"
    }
    else if `vce_type' == 4 {
        ereturn local vcetype "Robust"
        ereturn local clustvar "`cluster_var'"
    }
    if `kernel_type' > 0 {
        ereturn local kernel "`kernel_name'"
        ereturn scalar bw = `bw_val'
        ereturn local tvar "`ts_tvar'"
        if "`ts_ivar'" != "" ereturn local ivar "`ts_ivar'"
    }
    * ivreg2's e(vce): robust, cluster or two-way cluster, hac or ac with
    * the kernel and bandwidth, psd0 or psda (vce(bootstrap) replaces it)
    local __vrob = (`vce_type' != 0 & !`__dk_norob')
    local __vce = cond(`__vrob', "robust", "")
    if inlist(`vce_type', 2, 4) local __vce "`__vce' cluster"
    if `vce_type' == 3 local __vce "`__vce' two-way cluster"
    if `kernel_type' > 0 {
        local __vce = "`__vce' " + cond(`__vrob', "hac", "ac") + " `kernel_name' bw=`bw_val'"
    }
    if `psd_code' local __vce "`__vce' `=cond(`psd_code' == 1, "psd0", "psda")'"
    local __vce : list clean __vce
    local __vce = lower("`__vce'")
    * the stored first-stage, reduced-form and system equations have the same
    * text without psd0 or psda (ivreg2)
    local __eqvce : subinstr local __vce "psd0" "", word
    local __eqvce : subinstr local __eqvce "psda" "", word
    local __eqvce : list clean __eqvce
    if `conley' local __eqvce conley
    if `conley' local __vce conley
    if "`__vce'" != "" ereturn local vce "`__vce'"
    * vce(conley): e(vcetype) Conley and the e(conley_*) results (the counts
    * from the plugin's __civreghdfe_conley_* scalars)
    if `conley' {
        _ctools_conley_post, prefix(__civreghdfe_) lat(`conley_lat') lon(`conley_lon') ///
            time(`conley_time') panel(`conley_panel') kernel(`conley_kernel') ///
            method(`conley_method') cutoff(`conley_cutoff') lag(`conley_lag') ///
            lagdist(`conley_lagdist') hac(`conley_hac')
    }

    * Store additional statistics
    ereturn scalar rss = `rss'
    ereturn scalar tss = `tss'
    ereturn scalar mss = `tss' - `rss'
    ereturn scalar r2 = `r2'
    ereturn scalar rmse = `rmse'
    if "`small'`absorb'" == "" {
        if `vce_type' < 2 local F_wald = `F_wald' * `df_r' / (`N_used' - `dofminus')
        else local F_wald = `F_wald' * `df_r'/(`df_r'+1) * ///
            (`N_used'-`K'-`sdofminus'-cond("`nopartialsmall'"=="",`n_partial_dof',0))/(`N_used'-1)
    }
    if `__bs' {
        ereturn scalar chi2 = `bs_chi2'
        ereturn scalar p = chi2tail(`model_df', `bs_chi2')
        ereturn local chi2type Wald
        ereturn hidden scalar _civ_wdf = `model_df'
    }
    else {
        ereturn scalar F = `F_wald'
        ereturn scalar Fdf1 = `model_df'
        ereturn scalar Fdf2 = `df_r'
        * ivreg2's p-value of F
        ereturn scalar Fp = Ftail(`model_df', `df_r', `F_wald')
    }
    * ivreg2's centered R2 and variable counts and lists
    * ivreg2's total sums of squares. After absorb() or partial() the
    * constant is partialled out and both are the plugin's. Otherwise the
    * plugin's is the centered one, or with noconstant the uncentered one;
    * the other differs by sum(w) * mean^2 (aweights and pweights are
    * normalized to sum to N, as in ivreg2).
    local __yy = `tss'
    local __yyc = `tss'
    if `G' == 0 & `n_partial' == 0 {
        tempvar __yv
        quietly gen double `__yv' = `depvar' if e(sample)
        local __sw ""
        if inlist("`weight'", "aweight", "pweight") local __sw "[aw=`weight_var']"
        if "`weight'" == "fweight" local __sw "[fw=`weight_var']"
        if "`weight'" == "iweight" local __sw "[iw=`weight_var']"
        quietly summarize `__yv' `__sw' if e(sample)
        local __shift = cond(inlist("`weight'", "fweight", "iweight"), r(sum_w), r(N)) * r(mean)^2
        if `has_cons' local __yy = `tss' + `__shift'
        else local __yyc = `tss' - `__shift'
    }
    if `G' > 0 {
        local __has_abs_intercept = 0
        forvalues __g = 1/`n_absorb' {
            if `absorb_int_`__g'' local __has_abs_intercept = 1
        }
        if !`__has_abs_intercept' local __yyc = scalar(__civreghdfe_tss_centered)
    }
    else if `n_partial' > 0 & "`noconstant'" != "" local __yyc = scalar(__civreghdfe_tss_centered)
    ereturn scalar yy = `__yy'
    ereturn scalar yyc = `__yyc'
    ereturn scalar r2u = 1 - `rss' / `__yy'
    ereturn scalar r2c = 1 - `rss' / `__yyc'
    ereturn scalar endog_ct = `K_endog'
    ereturn scalar exexog_ct = `K_inst_excl'
    * (ivreg2's count of the included exogenous regressors not partialled
    * out; its lists with the base levels of factor variables)
    ereturn scalar inexog_ct = `K_exog' - (`has_cons' & !`partial_cons')
    ereturn local instd `__post_instd'
    ereturn local inexog `: list __post_inexog - __pc'
    ereturn local exexog `__post_exexog'
    * (excluded, then included, as ivreg2 lists them)
    ereturn local insts `__post_exexog' `: list __post_inexog - __pc'
    * ivreg2's "0" varlists (base levels and omitted terms included,
    * partialled-out terms not) and "1" varlists (without them)
    local __ne0 : word count `endogvars_names_all'
    local __instd0
    local __inexog0
    local __j = 0
    foreach __v of local __b0names {
        local ++__j
        if `__j' <= `__ne0' local __instd0 `__instd0' `__v'
        else if "`__v'" != "_cons" local __inexog0 `__inexog0' `__v'
    }
    _civreghdfe_list1 `__instd0'
    local __instd1 `r(list)'
    _civreghdfe_list1 `__inexog0'
    local __inexog1 `r(list)'
    local __exexog1
    local __j = 0
    foreach __v of local instruments_coef {
        local ++__j
        local __zd = 0
        capture local __zd = (scalar(__civreghdfe_zcollin_`__j') == 1)
        if !`__zd' local __exexog1 `__exexog1' `__v'
        else local __rank_z `__rank_z' `__v'
    }
    * A regressor or excluded instrument surviving the pre-fit collinearity
    * checks can lose rank after projection. Keep its original name for
    * diagnostics, even if bvclean removes its coefficient.
    if "`__rank_x'`__rank_z'" != "" {
        ereturn local rank_omitted_x "`__rank_x'"
        ereturn local rank_omitted_z "`__rank_z'"
    }
    _civreghdfe_list1 `__exexog1'
    local __exexog1 `r(list)'
    _civreghdfe_list1 `: list partial_terms - __pc'
    local __partial1 `r(list)'
    ereturn local depvar0 `depvar'
    ereturn local depvar1 `depvar'
    ereturn local instd0 `__instd0'
    ereturn local instd1 `__instd1'
    ereturn local inexog0 `__inexog0'
    ereturn local inexog1 `__inexog1'
    ereturn local exexog0 `instruments_names_all'
    ereturn local exexog1 `__exexog1'
    ereturn local insts0 `instruments_names_all' `__inexog0'
    ereturn local insts1 `__exexog1' `__inexog1'
    ereturn local partial1 `__partial1'

    * ivreg2's model degrees of freedom, rankxx - cons + sdofminus -
    * partialcons: the slopes plus sdofminus() and the partialled-out
    * regressors in the small-sample count (always with absorb()), less a
    * partialled-out constant (the absorbed effects with absorb()). Also
    * ivreg2's sdofminus, partialcons and cons.
    local __partialcons = cond(`G' > 0, max(1, `df_a_for_vce'), `partial_cons')
    local __iv_sdof = `sdofminus' + cond(`G' > 0 | "`nopartialsmall'" == "", `n_partial_dof', 0) + ///
        cond(`G' > 0, `__partialcons', 0)
    ereturn scalar df_m = `model_df' + `__iv_sdof' - `__partialcons'
    ereturn scalar sdofminus = `__iv_sdof'
    ereturn scalar partialcons = `__partialcons'
    ereturn scalar cons = (`G' == 0 & "`noconstant'" == "" & !`partial_cons')

    * ivreg2's ranks: regressors and instruments kept, rank of S, nonzero
    * variances; its log likelihood; reghdfe's singleton counts
    ereturn scalar rankxx = `K'
    capture ereturn scalar rankzz = scalar(__civreghdfe_rankzz)
    capture ereturn scalar rankS = scalar(__civreghdfe_rankS)
    tempname __Vd
    * (matrix functions in expressions here take copies: under a caller's
    * version below 16 Stata refuses them for e() matrices, r(509))
    matrix `__Vd' = syminv(e(V))
    local __rankV = colsof(`__Vd') - diag0cnt(`__Vd')
    * An intercept with a large translation can overwhelm the unscaled
    * sweep. Check the covariance rank at unit marginal variance.
    if e(cons) & `__rankV' < `K' {
        mata: st_local("__rankV", strofreal(_civreghdfe_rank(st_matrix("e(V)"))))
    }
    ereturn scalar rankV = `__rankV'
    ereturn scalar ll = -0.5 * (`N_used' * ln(2 * _pi) + `N_used' * ln(`rss' / `N_used') + `N_used')
    capture ereturn scalar num_singletons = scalar(__civreghdfe_num_singletons)
    if e(num_singletons) > 0 & e(num_singletons) < . di as text "(dropped `=e(num_singletons)' singleton observations)"
    * (fweights: observations, not rows; a dropped singleton has weight 1)
    if "`weight'" == "fweight" ereturn scalar N_full = e(N) + e(num_singletons)
    else ereturn scalar N_full = `N'

    * Number of absorbed fixed effect dimensions (matches reghdfe/ivreghdfe):
    * the effects, and their intercepts and slopes (e(extended_absvars))
    ereturn scalar N_hdfe = cond(`G' > 0, `n_absorb', 0)
    if `G' > 0 {
        ereturn scalar N_hdfe_extended = `G'
        ereturn local extended_absvars "`ext_names'"
    }

    * DOF adjustment options
    * (ivreg2 always posts e(dofminus))
    ereturn scalar dofminus = `dofminus'
    if `sdofminus' != 0 {
        ereturn scalar sdofminus_opt = `sdofminus'
    }

    * Adjusted R-squared (matching ivreghdfe formula)
    * With absorb: noconstant is set, so constant not added to sdofminus
    * sdofminus = absorb_ct = max(1, HDFE.df_a)
    *   - HDFE.df_a = df_a_for_vce (0 if nested, df_a otherwise)
    *   - ivreghdfe line 670: if HDFE.df_a=0 (nested), force absorb_ct to 1
    * Without absorb: constant is already in K_total, so sdofminus = 0
    * Formula: r2_a = 1 - (1 - r2) * N / (N - K - sdofminus)  (ivreghdfe line 1304)
    *   - absorb also implies partialsmall: sdofminus() and the partial()
    *     regressors add to sdofminus, and dofminus() is subtracted too
    if `G' > 0 {
        local sdofminus = max(1, `df_a_for_vce') + `sdofminus' + `n_partial' + `dofminus'
    }
    else {
        local sdofminus = `sdofminus' + `dofminus' + cond("`nopartialsmall'" == "", `n_partial_dof', 0)
    }
    * Use K (plugin's non-collinear count) not K_total, so vars absorbed by FE
    * don't inflate the denominator (matches df_r = N - K - df_a from plugin)
    * (with iweights the sum of the weights, as ivreg2 uses it here)
    local __Nr2 = cond("`weight'" == "iweight", scalar(__civreghdfe_N), `N_used')
    local adj_denom = `__Nr2' - `K' - `sdofminus'
    if `adj_denom' > 0 {
        * With absorb, constant is partialled out, so use N not N-1
        * (N when the constant is partialled out with partial(), as ivreg2)
        local r2_a = 1 - (1 - `r2') * (`__Nr2' - (`G' == 0 & "`noconstant'" == "" & !`partial_cons')) / `adj_denom'
    }
    else {
        local r2_a = .
    }
    ereturn scalar r2_a = `r2_a'

    * Auxiliary regressions (first stage, reduced form): civreghdfe fits
    * without endogenous regressors over the IV estimation sample, as ivreg2
    * runs them. They share the main fit's weights, fixed effects, VCE
    * (kernels, Driscoll-Kraay and Kiefer included), partial() and
    * noconstant, and report ivreg2's small-sample statistics. The IV
    * results are held so they are restored afterwards.
    local aux_wt ""
    if "`weight'" != "" local aux_wt "[`weight'=`weight_var']"
    local aux_opts small tolerance(`tolerance') maxiter(`maxiter') civaux
    if `__map' {
        local __solver_opts technique(map) transform(`__tr_name') acceleration(`__ac_name')
        local aux_opts `aux_opts' `__solver_opts'
        ereturn local transform `__tr_name'
        ereturn local acceleration `__ac_name'
    }
    if "`absorb'" != "" local aux_opts `aux_opts' absorb(`absorb_names')
    if `"`vce'"' != "" local aux_opts `aux_opts' vce(`vce')
    if `"`bw'"' != "" local aux_opts `aux_opts' bw(`bw_val')
    if "`kernel'" != "" local aux_opts `aux_opts' kernel(`kernel')
    if `dkraay' != 0 local aux_opts `aux_opts' dkraay(`dkraay')
    if "`kiefer'" != "" local aux_opts `aux_opts' kiefer
    if "`noconstant'" != "" local aux_opts `aux_opts' noconstant
    if "`partial'" != "" | `__pcons_given' local aux_opts `aux_opts' partial(`partial' `=cond(`__pcons_given', "_cons", "")')
    if "`nopartialsmall'" != "" local aux_opts `aux_opts' nopartialsmall
    if `__user_dofminus' != 0 local aux_opts `aux_opts' dofminus(`__user_dofminus')
    if `__user_sdofminus' != 0 local aux_opts `aux_opts' sdofminus(`__user_sdofminus')
    if "`keepsingletons'" != "" local aux_opts `aux_opts' keepsingletons
    if "`dofadjustments'" != "" local aux_opts `aux_opts' dofadjustments(`dofadjustments')
    if `threads' > 0 local aux_opts `aux_opts' threads(`threads')
    if `psd_code' local aux_opts `aux_opts' `=cond(`psd_code' == 1, "psd0", "psda")'

    * Saved fixed effects: d = y - Xb (the actual regressors, the constant
    * kept) absorbed by creghdfe with savefe on e(sample). Its residual is
    * the IV residual on the partialled data, so its effects are those of
    * d = y - _cons - Xb - e, normalized as creghdfe and reghdfe normalize
    * them, with the constant in the first.
    * With partial(), the partialled regressors W, whose coefficients
    * e(b) leaves out, are regressors there: by FWL their coefficients are
    * those of y - Xb on W with the effects absorbed, and the residual is
    * still the IV residual.
    if `fe_any' {
        local __fe_w : list partial_terms - __pc
        tempvar __fe_y __fe_xb __fe_smp
        tempname __fe_hold __fe_b
        quietly gen byte `__fe_smp' = e(sample)
        matrix `__fe_b' = e(b)
        quietly matrix score double `__fe_xb' = `__fe_b' if `__fe_smp'
        quietly gen double `__fe_y' = `depvar_var' - `__fe_xb' if `__fe_smp'
        if colnumb(`__fe_b', "_cons") < . quietly replace `__fe_y' = `__fe_y' + _b[_cons] if `__fe_smp'
        local __fe_wgt
        if "`weight'" != "" local __fe_wgt [`weight'=`weight_var']
        * Give the nested fit private destinations for all intercepts and
        * slopes, including those used only to normalize the saved effects.
        local __factors
        forvalues __k = 1/`G' {
            tempvar __factor
            local __factors `__factors' `__factor'
        }
        _estimates hold `__fe_hold', restore
        nobreak {
            local __previous : copy global CTOOLS_creghdfe_keephdfe
            global CTOOLS_creghdfe_keephdfe ivtemps `__factors'
            capture noisily break quietly creghdfe `__fe_y' `__fe_w' `__fe_wgt' if `__fe_smp', ///
                absorb(`fe_terms', savefe) keepsingletons nowarn tolerance(`tolerance') iterate(`maxiter') threads(`threads') `__solver_opts'
            local __fe_rc = _rc
            global CTOOLS_creghdfe_keephdfe `macval(__previous)'
        }
        local __fe_cons 0
        if !`__fe_rc' local __fe_cons = _b[_cons]
        _estimates unhold `__fe_hold'
        if `__fe_rc' {
            di as error "civreghdfe: recovering the fixed effects failed"
            * no partial results: e() is already posted, with e(V) possibly the
            * bootstrap's but e(vce) not yet
            ereturn clear
            _ctools_cleanup civreghdfe
            exit `__fe_rc'
        }
        * As ivreghdfe: without _cons in e(b) (it is partialled out with the
        * effects), the constant goes into the first effect, so that the
        * effects sum to y - Xb - e
        * (the first effect with an intercept: a slope has no constant)
        local __add_cons = (colnumb(`__fe_b', "_cons") == .)
        local __k = 0
        forvalues __g = 1/`n_absorb' {
            local __lab : word `__g' of `absorb_names'
            local __nf = `absorb_int_`__g'' + `: word count `absorb_cvars_`__g'''
            forvalues __j = 1/`__nf' {
                local ++__k
                local __v : word `__k' of `__factors'
                if `__add_cons' & `absorb_int_`__g'' {
                    quietly replace `__v' = `__v' + `__fe_cons'
                    local __add_cons = 0
                }
                if "`fe_target_`__g''" != "" {
                    label variable `__v' "FE for `__lab'"
                    local __fe_temps `__fe_temps' `__v'
                }
            }
        }
        ereturn local savefe "`__fe_names'"
    }
    * groupvar(): reghdfe's mobility group of the first two absorbed
    * effects on e(sample) (none with one effect), from creghdfe
    if "`groupvar'" != "" & `n_absorb' >= 2 {
        tempname __gv_hold
        tempvar __gv_smp __gv_temp
        quietly gen byte `__gv_smp' = e(sample)
        _estimates hold `__gv_hold', restore
        nobreak {
            local __previous : copy global CTOOLS_creghdfe_keephdfe
            global CTOOLS_creghdfe_keephdfe 1
            capture noisily break quietly creghdfe `depvar_var' if `__gv_smp', absorb(`fe_terms') ///
                groupvar(`__gv_temp') keepsingletons nowarn tolerance(`tolerance') iterate(`maxiter') threads(`threads') `__solver_opts'
            local __gv_rc = _rc
            global CTOOLS_creghdfe_keephdfe `macval(__previous)'
        }
        _estimates unhold `__gv_hold'
        if `__gv_rc' {
            di as error "civreghdfe: groupvar() failed"
            ereturn clear
            _ctools_cleanup civreghdfe
            exit `__gv_rc'
        }
    }
    if `__fe' {
        local __j = 0
        forvalues __g = 1/`: word count `fe_terms'' {
            if "`fe_target_`__g''" == "" continue
            local ++__j
            local __n : word `__j' of `fe_se_tmp'
            label variable `__n' "Bootstrap SE of FE for `: word `__g' of `absorb_names''"
            if `fe_nreps' {
                local __n : word `__j' of `fe_nrep_tmp'
                label variable `__n' "Bootstrap replicates estimating FE for `: word `__g' of `absorb_names''"
            }
            if `fe_ci' {
                local __n : word `__j' of `fe_lb_tmp'
                label variable `__n' "Bootstrap lower bound of FE for `: word `__g' of `absorb_names''"
                local __n : word `__j' of `fe_ub_tmp'
                label variable `__n' "Bootstrap upper bound of FE for `: word `__g' of `absorb_names''"
            }
        }
        if "`fe_dse'" != "" {
            label variable `fe_dse_tmp' "Bootstrap SE of the sum of fixed effects"
        }
        local __fe_abs
        forvalues __g = 1/`: word count `fe_terms'' {
            if "`fe_target_`__g''" != "" local __fe_abs `__fe_abs' `: word `__g' of `absorb_names''
        }
        _civreghdfe_fe_post, sevars(`fe_se_names') nrepvars(`fe_nrep_names') dse(`fe_dse') ///
            lbvars(`fe_lb_names') ubvars(`fe_ub_names') level(`bs_level') ///
            absvars(`__fe_abs') nabsorb(`G') rngstate(`"`bs_rngstate'"') draws(`bs_draws') ///
            cluster(`bs_cluster_name') strata(`bs_strata')
    }
    if `__bs' {
        _civreghdfe_bootstrap_post, vmb(`V_mb') bsb(`bs_b') bsse(`bs_se') bsbias(`bs_bias') ///
            bsz0(`bs_z0') cinormal(`bs_ci_normal') cipercentile(`bs_ci_percentile') ///
            cibc(`bs_ci_bc') level(`bs_level') rngstate(`"`bs_rngstate'"') ///
            cluster(`bs_cluster_name') strata(`bs_strata') draws(`bs_draws') ///
            command(`"`cmdline'"') mse(`bs_mse')
    }
    if `__wild' {
        _civreghdfe_wild_post, test(`wb_test') names(`wb_names') ///
            method(`=cond(`wb_null', "wre", "wue")') type(`wb_type') ptype(`wb_ptype') ///
            reps(`wb_B') enum(`wb_enum') nclust(`wb_C') level(`wb_level') path(`wb_path') ///
            ci(`wb_ci') bootclust(`wb_bootname') rngstate(`"`wb_rngstate'"')
    }
    if `"`bs_save_file'"' != "" {
        local __nclust
        local __nstrata
        if "`bs_unitvar'" != "" local __nclust `bs_nunits'
        if "`bs_strata'" != "" local __nstrata `bs_nstrata'
        capture noisily _ctools_hdfe_boot savefinish, tmp(`"`bs_savetmp'"') file(`"`bs_save_file'"') ///
            map(`bs_map') `bs_save_double' `bs_save_replace' command(`"`cmdline'"') ///
            seed(`"`bs_rngstate'"') n(`N_used') cluster(`bs_cluster_name') nclust(`__nclust') ///
            strata(`bs_strata') nstrata(`__nstrata') cmdname(civreghdfe)
        if _rc {
            local __src = _rc
            ereturn clear
            _ctools_cleanup civreghdfe
            exit `__src'
        }
    }

    * Display options of the coefficient tables
    local dispopt ""
    if "`noomitted'" != "" local dispopt "`dispopt' noomitted"
    if "`omitted'" != "" local dispopt "`dispopt' omitted"
    if "`vsquish'" != "" local dispopt "`dispopt' vsquish"
    if "`noemptycells'" != "" local dispopt "`dispopt' noemptycells"
    if "`baselevels'" != "" local dispopt "`dispopt' baselevels"
    if "`allbaselevels'" != "" local dispopt "`dispopt' allbaselevels"
    if "`plus'" != "" local dispopt "`dispopt' plus"
    if "`eform'" != "" local dispopt "`dispopt' eform(`eform')"
    if "`coeflegend'" != "" local dispopt "`dispopt' coeflegend"
    if `"`cformat'"' != "" local dispopt `"`dispopt' cformat(`cformat')"'

    * What the statistics are robust to (ivreg2's wording), for the
    * auxiliary and main tables
    local __hac1 = cond(`vce_type' != 0, "heteroskedasticity", "")
    local __hac3 ""
    if `kernel_type' > 0 & inlist(`vce_type', 0, 1) local __hac3 "autocorrelation"
    if `kiefer_val' local __hac3 "within-cluster autocorrelation (Kiefer)"
    if inlist(`vce_type', 2, 4) local __hac3 "clustering on `cluster_var'"
    if `vce_type' == 3 local __hac3 "clustering on `cluster_var' and `cluster_var2'"
    local __hacsep = cond("`__hac1'" != "" & "`__hac3'" != "", " and ", "")
    local __hac "`__hac1'`__hacsep'`__hac3'"
    * ivreg2's stored first-stage equations do not mention Kiefer
    local __hacaux "`__hac'"
    if `kiefer_val' local __hacaux "autocorrelation"
    local __hacV2 ""
    if `kernel_type' > 0 & inlist(`vce_type', 3, 4) {
        local __hacV2 "and kernel-robust to common correlated disturbances (Driscoll-Kraay)"
    }
    * vce(conley): the diagnostics stay heteroskedasticity-robust; the
    * standard errors are Conley's
    if `conley' {
        local __hacV2 = "Std. errors also robust to spatial " + ///
            cond(`conley_lag' > 0, "and serial ", "") + "correlation (Conley)"
    }

    * wmatrix(): ivreg2's GMM with a user-supplied weighting matrix (IV and
    * two-step GMM only; LIML, k-class and CUE do not use it)
    local __gmmw = (`"`wmatrix'"' != "" & `est_method' == 0 & "`b0'" == "" & `K_endog' > 0)
    local __gmm2sw = (`"`wmatrix'"' != "" & `est_method' == 4)
    if `__gmmw' ereturn local model "gmmw"

    * ivreg2's title for the estimator
    local __title `"`title'"'
    if `"`__title'"' == "" {
        if "`b0'" != "" local __title "CUE evaluated at user-supplied parameter vector"
        else if `__gmm2sw' local __title "2-Step GMM estimation with user-supplied first-step weighting matrix"
        else if `__gmmw' local __title "GMM estimation with user-supplied weighting matrix"
        else if `K_endog' == 0 local __title "OLS estimation"
        else if `liml_kclass' | inlist(`est_method', 1, 2) local __title "LIML estimation"
        else if `est_method' == 3 local __title "k-class estimation"
        else if `est_method' == 4 local __title "2-Step GMM estimation"
        else if `est_method' == 5 local __title "CUE estimation"
        else local __title "IV (2SLS) estimation"
    }
    if `"`subtitle'"' != "" ereturn local subtitle `"`subtitle'"'
    * what the estimates are efficient for (ivreg2's hacsubtitleB)
    if "`b0'" != "" local __hacB "Estimates based on supplied parameter vector"
    else if "`__hac'" != "" & inlist(`est_method', 4, 5) local __hacB "Estimates efficient for arbitrary `__hac'"
    else if `"`wmatrix'"' != "" local __hacB "Efficiency of estimates dependent on weighting matrix"
    else local __hacB "Estimates efficient for homoskedasticity only"
    * ivreg2's e(title) and the subtitles of its display
    ereturn local title `"`__title'"'
    ereturn local hacsubtitleB "`__hacB'"
    if "`__hac'" != "" ereturn local hacsubtitleV "Statistics robust to `__hac'"
    else ereturn local hacsubtitleV "Statistics consistent for homoskedasticity only"
    if "`__hacV2'" != "" ereturn local hacsubtitleV2 "`__hacV2'"

    * Stock-Yogo critical values, by ivreg2's rules: IV relative bias and
    * size for 2SLS and GMM, LIML size for LIML and CUE, Fuller bias for
    * Fuller's LIML, none for other k-class estimators
    local __sy_model "iv"
    if "`b0'" != "" | `liml_kclass' | inlist(`est_method', 1, 5) local __sy_model "liml"
    else if `est_method' == 2 local __sy_model "fuller"
    else if `est_method' == 3 local __sy_model "kclass"

    * Diagnostic statistics, stored in e() (displayed by _civreghdfe_disp)
    * Underidentification test: without endogenous regressors there are no
    * identification statistics, as in ivreg2, nor with noid
    capture scalar `temp_underid' = scalar(__civreghdfe_underid)
    capture scalar `temp_underid_df' = scalar(__civreghdfe_underid_df)
    if _rc == 0 & `K_endog' > 0 & "`id'" == "" {
        ereturn scalar idstat = `temp_underid'
        ereturn scalar iddf = `temp_underid_df'
        ereturn scalar idp = chi2tail(`temp_underid_df', `temp_underid')
    }

    capture scalar `temp_sargan' = scalar(__civreghdfe_sargan)
    capture scalar `temp_sargan_df' = scalar(__civreghdfe_sargan_df)
    capture scalar `temp_cd_f' = scalar(__civreghdfe_cd_f)
    capture scalar `temp_endog_chi2' = scalar(__civreghdfe_endog_chi2)
    capture scalar `temp_endog_f' = scalar(__civreghdfe_endog_f)
    capture scalar `temp_endog_df' = scalar(__civreghdfe_endog_df)
    if _rc == 0 {
        local sargan_val = `temp_sargan'
        local sargan_df = `temp_sargan_df'
        local cd_f_val = `temp_cd_f'
        local endog_chi2 = `temp_endog_chi2'
        local endog_f = `temp_endog_f'
        local endog_df = `temp_endog_df'

        ereturn scalar sargan = `sargan_val'
        ereturn scalar sargan_df = `sargan_df'
        if `sargan_df' > 0 {
            local sargan_pval = chi2tail(`sargan_df', `sargan_val')
            ereturn scalar sargan_p = `sargan_pval'
            ereturn scalar sarganp = `sargan_pval'
        }
        if `K_endog' > 0 ereturn scalar cd_f = `cd_f_val'
        * ivreg2's names for the overidentification and Cragg-Donald
        * statistics
        ereturn scalar j = `sargan_val'
        ereturn scalar jdf = `sargan_df'
        if `sargan_df' > 0 ereturn scalar jp = chi2tail(`sargan_df', `sargan_val')
        if `K_endog' > 0 & "`id'" == "" ereturn scalar cdf = `cd_f_val'

        * widstat = Kleibergen-Paap F if robust, else Cragg-Donald F
        capture scalar `temp_kp_f2' = scalar(__civreghdfe_kp_f)
        if `K_endog' == 0 | "`id'" != "" {
        }
        else if _rc == 0 & (`vce_type' != 0 | `kernel_type' > 0) {
            local kp_f_val2 = `temp_kp_f2'
            if `kp_f_val2' > 0 {
                ereturn scalar widstat = `kp_f_val2'
                ereturn scalar kp_f = `kp_f_val2'
            }
            else {
                ereturn scalar widstat = `cd_f_val'
            }
        }
        else {
            ereturn scalar widstat = `cd_f_val'
        }

        ereturn scalar endog_chi2 = `endog_chi2'
        ereturn scalar endog_f = `endog_f'
        ereturn scalar endog_df = `endog_df'
        if `endog_df' > 0 {
            ereturn scalar endog_p = chi2tail(`endog_df', `endog_chi2')
        }
    }

    * C statistic of orthog() (excluded and included instruments)
    if `n_orthog' + `n_orthogx' > 0 {
        capture scalar `temp_cstat' = scalar(__civreghdfe_cstat)
        capture scalar `temp_cstat_df' = scalar(__civreghdfe_cstat_df)
        if _rc == 0 {
            ereturn scalar cstat = `temp_cstat'
            ereturn scalar cstat_df = `temp_cstat_df'
            ereturn scalar cstat_p = chi2tail(`temp_cstat_df', `temp_cstat')
        }
    }
    if `n_endogtest' > 0 {
        capture scalar `temp_endogtest_stat' = scalar(__civreghdfe_endogtest_stat)
        capture scalar `temp_endogtest_df' = scalar(__civreghdfe_endogtest_df)
        if _rc == 0 {
            ereturn scalar endogtest = `temp_endogtest_stat'
            ereturn scalar endogtest_df = `temp_endogtest_df'
            ereturn scalar endogtest_p = chi2tail(`temp_endogtest_df', `temp_endogtest_stat')
        }
    }
    if `n_redundant' > 0 {
        capture scalar `temp_redund_stat' = scalar(__civreghdfe_redund_stat)
        capture scalar `temp_redund_df' = scalar(__civreghdfe_redund_df)
        if _rc == 0 {
            ereturn scalar redund = `temp_redund_stat'
            ereturn scalar redund_df = `temp_redund_df'
            ereturn scalar redund_p = chi2tail(`temp_redund_df', `temp_redund_stat')
        }
    }

    * ivreg2's names and results for the diagnostic tests: the Sargan dof
    * without robust or cluster VCEs; the C statistic (cstatp, cstatdf and
    * clist when it is positive), the endogeneity test (estat...), the
    * redundancy test (redstat...); the Cragg-Donald eigenvalue e(cd), the
    * squared canonical correlations e(ccev) and Cragg-Donald eigenvalues
    * e(cdev), the KP rk Wald F e(rkf); LIML's Anderson-Rubin
    * overidentification statistic (arubin...)
    local __robust = (`vce_type' != 0)
    if !`__robust' & !missing(e(jdf)) ereturn scalar sargandf = e(jdf)
    if "`orthog'" != "" & !missing(e(cstat)) {
        if e(cstat) != 0 {
            ereturn scalar cstatp = e(cstat_p)
            ereturn scalar cstatdf = e(cstat_df)
            _civreghdfe_list1 `__orthog_terms'
            ereturn local clist `r(list)'
        }
    }
    if "`endogtest'" != "" & !missing(e(endogtest_df)) {
        ereturn scalar estat = e(endogtest)
        if e(endogtest) != 0 & !missing(e(endogtest)) {
            ereturn scalar estatp = e(endogtest_p)
            ereturn scalar estatdf = e(endogtest_df)
            _civreghdfe_list1 `__endogtest_terms'
            ereturn local elist `r(list)'
        }
    }
    if "`redundant'" != "" & "`id'" == "" & !missing(e(redund_df)) {
        ereturn scalar redstat = e(redund)
        ereturn scalar redp = e(redund_p)
        ereturn scalar reddf = e(redund_df)
        _civreghdfe_list1 `__redundant_terms'
        ereturn local redlist `r(list)'
    }
    if `K_endog' > 0 & "`id'" == "" {
        tempname __ccev __cdev
        local __kc = 0
        forvalues __j = 1/`=colsof(__civreghdfe_ccev)' {
            if !missing(__civreghdfe_ccev[1, `__j']) local __kc = `__j'
        }
        if `__kc' > 0 {
            matrix `__ccev' = __civreghdfe_ccev[1, 1..`__kc']
            matrix `__cdev' = `__ccev'
            forvalues __j = 1/`__kc' {
                matrix `__cdev'[1, `__j'] = `__ccev'[1, `__j'] / (1 - `__ccev'[1, `__j'])
            }
            ereturn scalar cd = `__cdev'[1, `__kc']
            ereturn matrix ccev = `__ccev'
            ereturn matrix cdev = `__cdev'
        }
        if (`__robust' | `kernel_type' > 0) & !missing(e(kp_f)) ereturn scalar rkf = e(kp_f)
    }
    if `liml_kclass' | inlist(`est_method', 1, 2) {
        * (iweights: with their unrounded sum, as ivreg2)
        local __arn = cond("`weight'" == "iweight", scalar(__civreghdfe_N), e(N)) - `__user_dofminus'
        ereturn scalar arubin = `__arn' * ln(e(lambda))
        ereturn scalar arubin_lin = `__arn' * (e(lambda) - 1)
        if e(j) != 0 & !missing(e(j)) {
            ereturn scalar arubinp = chi2tail(e(jdf), e(arubin))
            ereturn scalar arubin_linp = chi2tail(e(jdf), e(arubin_lin))
        }
        ereturn scalar arubindf = e(jdf)
    }
    * ivreg2's partialsmall, condition numbers, S and W (the instruments
    * kept, in ivreg2's order: excluded, then included, then _cons)
    if "`nopartialsmall'" == "" ereturn local partialsmall "small"
    capture ereturn scalar condzz = scalar(__civreghdfe_condzz)
    capture ereturn scalar condxx = scalar(__civreghdfe_condxx)
    _civreghdfe_zorder, znames(`__znames') zxct(`__zx_ct')
    local __zp `r(perm)'
    local __zl `r(names)'
    local __zk : word count `__zp'
    if `__zk' > 0 & `__zk' <= rowsof(__civreghdfe_S) & "`civaux'" == "" {
        tempname __Sm __Wm
        * S and W in that order, symmetric as ivreg2 posts them (one call)
        mata: _civreghdfe_sw(st_local("__zp"), st_local("__Sm"), st_local("__Wm"))
        if !missing(`__Sm'[1, 1]) {
            matrix colnames `__Sm' = `__zl'
            matrix rownames `__Sm' = `__zl'
            ereturn matrix S = `__Sm'
        }
        if !missing(`__Wm'[1, 1]) {
            matrix colnames `__Wm' = `__zl'
            matrix rownames `__Wm' = `__zl'
            ereturn matrix W = `__Wm'
        }
    }

    * Partial R2 of each first stage (ivreg2's pr2), e(partial_r2_#) with
    * ffirst and first
    if ("`ffirst'`first'" != "") & `K_endog' > 0 {
        forvalues e = 1/`__n_fs' {
            if `__fs_index_`e'' == 0 {
                ereturn scalar partial_r2_`e' = .
                continue
            }
            capture scalar `temp_r2' = scalar(__civreghdfe_partial_r2_`__fs_index_`e'')
            if _rc == 0 ereturn scalar partial_r2_`e' = `temp_r2'
        }
    }

    * ivreg2's first-stage statistics: e(first) (one column per endogenous
    * regressor kept), Anderson-Rubin and Stock-Wright tests. The plugin
    * leaves the p-values to Stata's Ftail() and chi2tail().
    local __ff_ok = 0
    local __sys_ok = 0
    if `__want_sys' {
        capture confirm scalar __civreghdfe_ff_K1
        if _rc == 0 local __sys_ok = 1
        local __ff_ok = `__sys_ok' & `__want_ff'
    }
    * the endogenous regressors kept (in e(b)'s order)
    if `__sys_ok' {
        local __k1 = scalar(__civreghdfe_ff_K1)
        local __ffL = scalar(__civreghdfe_ff_L)
        local __endo1
        local __j = 0
        foreach __v of local endogvars_coef {
            local ++__j
            if !`: word `__j' of `collinear_flags'' local __endo1 `__endo1' `__v'
        }
    }
    if `__ff_ok' {
        tempname __fm
        matrix `__fm' = __civreghdfe_firstmat[1..21, 1..`__k1']
        forvalues __c = 1/`__k1' {
            matrix `__fm'[7, `__c'] = Ftail(`__fm'[5, `__c'], `__fm'[6, `__c'], `__fm'[4, `__c'])
            matrix `__fm'[11, `__c'] = Ftail(`__fm'[9, `__c'], `__fm'[10, `__c'], `__fm'[8, `__c'])
            matrix `__fm'[13, `__c'] = chi2tail(`__fm'[9, `__c'], `__fm'[12, `__c'])
            matrix `__fm'[18, `__c'] = Ftail(`__fm'[16, `__c'], `__fm'[17, `__c'], `__fm'[15, `__c'])
            matrix `__fm'[20, `__c'] = chi2tail(`__fm'[16, `__c'], `__fm'[19, `__c'])
        }
        matrix rownames `__fm' = rmse sheapr2 pr2 F df df_r pvalue SWF SWFdf1 SWFdf2 SWFp ///
            SWchi2 SWchi2p SWr2 APF APFdf1 APFdf2 APFp APchi2 APchi2p APr2
        matrix colnames `__fm' = `__endo1'
        forvalues __e = 1/`__n_fs' {
            local __idx = `__fs_index_`__e''
            if `__idx' > 0 {
                ereturn scalar F_first`__e' = `__fm'[4, `__idx']
                ereturn scalar partial_r2_`__e' = `__fm'[3, `__idx']
            }
        }
        ereturn matrix first = `__fm'
        ereturn scalar arf = scalar(__civreghdfe_arf)
        ereturn scalar ardf = scalar(__civreghdfe_ardf)
        ereturn scalar ardf_r = scalar(__civreghdfe_ardf_r)
        ereturn scalar arfp = Ftail(e(ardf), e(ardf_r), e(arf))
        ereturn scalar archi2 = scalar(__civreghdfe_archi2)
        ereturn scalar archi2p = chi2tail(e(ardf), e(archi2))
        ereturn scalar sstat = scalar(__civreghdfe_sstat)
        ereturn scalar sstatdf = scalar(__civreghdfe_sstatdf)
        ereturn scalar sstatp = chi2tail(e(sstatdf), e(sstat))
    }

    * ivreg2's center flag and automatic bandwidth choice
    ereturn scalar center = ("`center'" != "")
    if "`bwchoice'" != "" & `kernel_type' > 0 ereturn local bwchoice "`bwchoice'"

    * Excluded instruments dropped after the fixed effects were partialled
    * out (an included exogenous regressor is an instrument too)
    local __inst_dropped = 0
    capture local __inst_dropped = scalar(__civreghdfe_z_dropped)
    if _rc local __inst_dropped = 0
    forvalues __k = 1/`K_exog' {
        local __kk = `K_endog' + `__k'
        local __inst_dropped = `__inst_dropped' + (`: word `__kk' of `collinear_flags'' == 1)
    }

    * The footer's variable lists, without the terms ivreg2's collinearity
    * rules dropped (listed apart): partialled-out regressors are listed
    * apart from the included instruments, followed by _cons when the
    * constant is partialled out (always with absorb(), as ivreghdfe shows it)
    foreach __l in endogvars exogvars instruments {
        local __disp_`__l'
        foreach __t of local `__l' {
            if !regexm("`__t'", "o[LFDSc0-9]*\.") local __disp_`__l' `__disp_`__l'' `__t'
        }
    }
    local __disp_partial
    foreach __t of local partial {
        if "`__t'" != "_cons" local __disp_partial `__disp_partial' `__t'
    }
    local __disp_exogvars : list __disp_exogvars - __disp_partial
    local __disp_exogvars : list __disp_exogvars - partial_terms
    if `G' > 0 | `partial_cons' local __disp_partial `__disp_partial' _cons

    * Absorbed degrees of freedom table: categories, redundant, nested
    if `G' > 0 {
        tempname __doft
        matrix `__doft' = J(`G', 4, 0)
        forval g = 1/`G' {
            capture local __red = scalar(__civreghdfe_fe_redundant_`g')
            if _rc local __red = 0
            matrix `__doft'[`g', 1] = `fe_levels_`g''
            matrix `__doft'[`g', 2] = cond(`fe_nested_`g'' == 1, `fe_levels_`g'', `__red')
            matrix `__doft'[`g', 3] = (`fe_nested_`g'' == 1)
            * reghdfe's "?": the redundant count may be higher (a slope, or an
            * intercept past the ones whose count is exact)
            capture local __exact = scalar(__civreghdfe_fe_exact_`g')
            if _rc local __exact = 1
            matrix `__doft'[`g', 4] = !`__exact' & `fe_nested_`g'' != 1
        }
        * reghdfe's footnote results, which ivreghdfe posts: e(dof_table)
        * (rows 1.id, 1.id#1.t, 1.id#c.x), the absorbed dof sums, the dof
        * adjustments, the singleton rule and the title
        tempname __dt
        matrix `__dt' = J(`G', 5, 0)
        local __rows
        local __nest = 0
        forvalues g = 1/`G' {
            matrix `__dt'[`g', 1] = `__doft'[`g', 1]
            matrix `__dt'[`g', 2] = `__doft'[`g', 2]
            matrix `__dt'[`g', 3] = `__doft'[`g', 1] - `__doft'[`g', 2]
            matrix `__dt'[`g', 4] = `__doft'[`g', 4]
            matrix `__dt'[`g', 5] = `__doft'[`g', 3]
            if `__doft'[`g', 3] == 1 local __nest = `__nest' + `__doft'[`g', 2]
            local __r
            local __en : word `g' of `ext_names'
            foreach __p in `: subinstr local __en "#" " ", all' {
                local __r = "`__r'" + cond("`__r'" != "", "#", "") + cond(substr("`__p'", 1, 2) == "c.", "`__p'", "1.`__p'")
            }
            local __rows `__rows' `__r'
        }
        mata: st_matrixrowstripe(st_local("__dt"), (J(`G', 1, ""), tokens(st_local("__rows"))'))
        mata: st_matrixcolstripe(st_local("__dt"), (J(5, 1, ""), ("Categories" \ "Redundant" \ "Num Coefs" \ "Inexact?" \ "Nested?")))
        local __init = 0
        local __red = 0
        forvalues g = 1/`G' {
            local __init = `__init' + `__dt'[`g', 1]
            local __red = `__red' + `__dt'[`g', 2]
        }
        ereturn matrix dof_table = `__dt'
        ereturn scalar df_a_initial = `__init'
        ereturn scalar df_a_redundant = `__red'
        ereturn scalar df_a_nested = `__nest'
        ereturn local dofmethod "`dofmethods'"
        ereturn scalar drop_singletons = ("`keepsingletons'" == "")
        ereturn local absvars `"`fe_terms'"'
        ereturn local title2 "Absorbing `n_absorb' HDFE `=plural(`n_absorb', "group")'"
        ereturn hidden matrix _civ_doft = `__doft'
    }

    * Display information for _civreghdfe_disp (and replay)
    ereturn hidden local _civ_title `"`__title'"'
    ereturn hidden local _civ_hac "`__hac'"
    ereturn hidden local _civ_hacaux "`__hacaux'"
    ereturn hidden local _civ_hacV2 "`__hacV2'"
    ereturn hidden local _civ_hacB "`__hacB'"
    ereturn hidden local _civ_symodel "`__sy_model'"
    ereturn hidden local _civ_depvar "`depvar'"
    ereturn hidden local _civ_cl1 "`cluster_var'"
    ereturn hidden local _civ_cl2 "`cluster_var2'"
    ereturn hidden scalar _civ_vce = `vce_type'
    ereturn hidden scalar _civ_est = `est_method'
    ereturn hidden scalar _civ_lk = `liml_kclass'
    ereturn hidden scalar _civ_b0 = ("`b0'" != "")
    ereturn hidden scalar _civ_noid = ("`id'" != "")
    ereturn hidden scalar _civ_instdrop = `__inst_dropped'
    ereturn hidden scalar _civ_nopsmall = ("`nopartialsmall'" != "")
    ereturn hidden local _civ_endogtest "`endogtest'"
    ereturn hidden local _civ_redundant "`redundant'"
    ereturn hidden local _civ_f_instd "`__disp_endogvars'"
    ereturn hidden local _civ_f_incl "`__disp_exogvars'"
    ereturn hidden local _civ_f_excl "`__disp_instruments'"
    ereturn hidden local _civ_f_part "`__disp_partial'"

    * Stored equations, as ivreg2 stores them: each first-stage regression
    * as <savefprefix><endogenous variable>, the reduced form as
    * <saverfprefix><depvar> (the auxiliary civreghdfe fits of aux_opts,
    * which match ivreg2's stored equations, e(sample) included), and the
    * system of first-stage and reduced-form equations as
    * <savesfprefix>sfirst_<depvar>. first, rf and sfirst store them for the
    * display too; those not requested are dropped afterwards.
    * ivreg2's default prefix for all three is _ivreg2_
    local save_prefix = cond("`savefprefix'" != "", "`savefprefix'", "_ivreg2_")
    local save_rfprefix = cond("`saverfprefix'" != "", "`saverfprefix'", "_ivreg2_")
    local save_sfprefix = cond("`savesfprefix'" != "", "`savesfprefix'", "_ivreg2_")
    * their e(S): the equation's block of the system's S (ivreg2's), over
    * the instruments kept in ivreg2's order; their statistics subtitle
    local __eqhacV = cond("`__hacaux'" != "", "Statistics robust to `__hacaux'", ///
        "Statistics consistent for homoskedasticity only")
    local __eqS_L = 0
    if `__sys_ok' {
        _civreghdfe_zorder, znames(`__znames') zxct(`__zx_ct')
        local __eqS_names `r(names)'
        local __eqS_L : word count `__eqS_names'
        if `__eqS_L' != `__ffL' local __eqS_L = 0
    }
    * An equation that is only displayed (first without savefirst, rf
    * without saverf) is taken from the plugin's system of first-stage and
    * reduced-form equations, which holds its coefficients and covariance,
    * instead of a refit (one more civreghdfe, about 0.7 s at 10M rows).
    * That system is the refit's model with absorbed effects and an iid,
    * robust or one-way cluster VCE, every instrument and endogenous
    * regressor kept, and no partial(), dofminus() or sdofminus(); anything
    * else is refitted as before.
    local __sysdisp = 0
    if `__sys_ok' {
        if `__eqS_L' > 0 & `__eqS_L' == `__ffL' {
            local __sysdisp = inlist(`vce_type', 0, 1, 2) & `dkraay' == 0 & ///
                `"`kernel'`bw'`kiefer'"' == "" & `G' > 0 & `n_partial' == 0 & ///
                `__user_dofminus' == 0 & `__user_sdofminus' == 0 & `__inst_dropped' == 0 & !`conley'
        }
    }
    local __sys_eqs
    local save_eqs ""
    if "`savefirst'" != "" | ("`first'" != "" & "`output'" == "") {
        foreach save_dep of local endogvars_coef {
            capture confirm name `save_dep'
            if !_rc & `__sysdisp' & "`savefirst'" == "" & `: list posof "`save_dep'" in __endo1' {
                local __sys_eqs `__sys_eqs' first `save_dep'
            }
            else local save_eqs `save_eqs' first `save_dep'
        }
    }
    if "`saverf'" != "" | ("`rf'" != "" & "`output'" == "") {
        if `__sysdisp' & "`saverf'" == "" local __sys_eqs `__sys_eqs' rf `depvar'
        else local save_eqs `save_eqs' rf `depvar'
    }
    local __firsteqs
    local __rfeq
    local __sfirsteq
    if "`save_eqs'" != "" | (`__ff_ok' & "`savesfirst'`sfirst'" != "") {
        * estimates store replaces an existing equation and its _est_*
        * column. Keep a private copy until the last publication succeeds.
        local __plan
        local __pairs `save_eqs'
        while "`__pairs'" != "" {
            gettoken __stage __pairs : __pairs
            gettoken __dep __pairs : __pairs
            local __prefix = cond("`__stage'" == "first", "`save_prefix'", "`save_rfprefix'")
            local __eq = strtoname("`__prefix'`__dep'")
            * A display-only equation never needs the public name. Preserve
            * ivreg2's refusal when that name is too long to store.
            capture confirm name _est_`__eq'
            if !_rc & "`save`__stage''" == "" tempname __eq
            local __plan `__plan' `__eq'
            local __fit_names `__fit_names' `__eq'
        }
        if `__ff_ok' & "`savesfirst'`sfirst'" != "" {
            local __sfname = strtoname("`save_sfprefix'sfirst_`depvar'")
            capture confirm name _est_`__sfname'
            if !_rc & "`savesfirst'" == "" tempname __sfname
            local __plan `__plan' `__sfname'
        }
        local __plan : list uniq __plan
        quietly estimates dir
        local __prior `r(names)'
        local __undo
        foreach __eq of local __plan {
            capture confirm name _est_`__eq'
            if _rc continue
            local __marker _est_`__eq'
            if `: list __marker in __outputs' error 198
            if `: list __eq in __prior' {
                tempname __hold __unique
                local __old __civ`__unique'
                confirm new variable _est_`__old'
                if `: list __old in __prior' error 110
                nobreak {
                    _estimates hold `__hold', restore
                    quietly estimates restore `__eq'
                    quietly estimates store `__old'
                    _estimates unhold `__hold'
                    local __backups `__backups' `__old'
                    local __undo `__undo' `__eq' `__old'
                    c_local __pending `__undo'
                }
            }
            else {
                confirm new variable _est_`__eq'
                local __undo `__undo' `__eq' .
                c_local __pending `__undo'
            }
        }
        tempvar save_sample
        quietly gen byte `save_sample' = e(sample)
        * the system of first-stage and reduced-form equations, from the
        * plugin's estimates
        if `__ff_ok' & "`savesfirst'`sfirst'" != "" {
            local __sfcl = inlist(`vce_type', 2, 3, 4)
            local __sfnc = 0
            if inlist(`vce_type', 2, 4) local __sfnc = e(N_clust)
            if `vce_type' == 3 local __sfnc = min(e(N_clust1), e(N_clust2))
            local __sfsdof = e(sdofminus)
            _civreghdfe_sfirst, k1(`__k1') l(`__ffL') endo1(`__endo1') ///
                znames(`__znames') zxct(`__zx_ct') depvar(`depvar') sample(`save_sample') ///
                cluster(`__sfcl') nclust(`__sfnc') dofminus(`__user_dofminus') ///
                sdofminus(`__sfsdof') name(`__sfname') hacv(`"`__eqhacV'"') hacv2(`"`__hacV2'"') ///
                clean(`__bvclean') vce(`__eqvce')

        }
        tempname save_hold
        _estimates hold `save_hold', restore
        while "`save_eqs'" != "" {
            gettoken save_stage save_eqs : save_eqs
            gettoken save_dep save_eqs : save_eqs
            gettoken save_name __fit_names : __fit_names
            quietly fvrevar `save_dep'
            local save_y `r(varlist)'
            * an equation stored only for the display is refitted without
            * output of its own (its e(), dropped after the display, is
            * otherwise the same)
            local __aux_out
            if ("`save_stage'" == "first" & "`savefirst'" == "") | ///
                ("`save_stage'" == "rf" & "`saverf'" == "") local __aux_out nooutput
            capture quietly _civreghdfe_aux `save_y' `instruments' `exogvars' `aux_wt' ///
                if `save_sample', `aux_opts' `__aux_out'
            local __auxrc = _rc
            * Break stops the command: the equations stored so far go, and
            * the main results held above come back as the program ends
            if `__auxrc' == 1 {
                foreach __eq in `__firsteqs' `__rfeq' {
                    capture estimates drop `__eq'
                }
                _ctools_cleanup civreghdfe
                exit 1
            }
            if `__auxrc' {
                di as error "`save_stage' regression of `save_dep' failed (rc=`__auxrc'); not stored"
                continue
            }
            * ivreg2 stores the residual dof N - rankxx - dofminus -
            * sdofminus, also with clustering or Driscoll-Kraay (where the
            * fit's own dof are the number of clusters or periods less one).
            * The fit's e(sdofminus) already counts the partialled-out and
            * absorbed regressors; e(rankxx) leaves out base levels
            if !missing(e(N_clust)) | `dkraay' > 0 {
                ereturn scalar df_r = e(N) - e(rankxx) - e(dofminus) - e(sdofminus)
            }
            ereturn local vce "`__eqvce'"
            ereturn local depvar "`save_dep'"
            ereturn local model "`save_stage'"
            if "`weight'" != "" ereturn local wexp `"`__weight_typed'"'
            * ivreg2's equations count the endogenous regressors
            ereturn scalar k_eq = `K_endog'
            * as ivreg2's: the subtitles, the system's S block, no predict
            * program of the IV model (predict gives the linear prediction)
            ereturn local hacsubtitleV "`__eqhacV'"
            if "`__hacV2'" != "" ereturn local hacsubtitleV2 "`__hacV2'"
            else ereturn local hacsubtitleV2
            ereturn local predict
            if `__eqS_L' > 0 {
                local __vn = 0
                if "`save_stage'" == "first" local __vn : list posof "`save_dep'" in __endo1
                if "`save_stage'" == "rf" | `__vn' > 0 {
                    tempname __eqS
                    local __c0 = 1 + `__vn' * `__eqS_L'
                    local __c1 = (`__vn' + 1) * `__eqS_L'
                    matrix `__eqS' = __civreghdfe_sfS[`__c0'..`__c1', `__c0'..`__c1']
                    mata: st_replacematrix(st_local("__eqS"), makesymmetric(st_matrix(st_local("__eqS"))))
                    matrix colnames `__eqS' = `__eqS_names'
                    matrix rownames `__eqS' = `__eqS_names'
                    ereturn matrix S = `__eqS'
                }
            }
            if "`save_stage'" == "first" {
                ereturn local estimates_title "First-stage regression: `save_dep'"
            }
            else {
                ereturn local estimates_title "Reduced-form regression: `save_dep'"
            }
            * a name too long for estimates store, or no room for more
            * results: the equation is left out, as in ivreg2
            capture estimates store `save_name', title(`e(estimates_title)')
            if _rc {
                local __what = cond("`save_stage'" == "first", "first-stage", "reduced form")
                di
                di as result "Unable to store `__what' regression of `save_dep'."
                di
            }
            else if "`save_stage'" == "first" local __firsteqs `__firsteqs' `save_name'
            else local __rfeq `save_name'
        }
        _estimates unhold `save_hold'
    }
    * The displayed-only equations from the system (__sysdisp above): each
    * one's block of the system's coefficients and covariance, with the
    * small-sample factor and residual dof of the stored system (those of
    * the refit, df_r = N - L - sdofminus), for the display only
    if "`__sys_eqs'" != "" {
        local __sysN = e(N)
        local __syssd = e(sdofminus)
        local __sysnc = cond(`vce_type' == 2, e(N_clust), 0)
        local __sysL = `__eqS_L'
        local __sysdof = `__sysN' - `__sysL' - `__syssd'
        local __sysfirst
        while "`__sys_eqs'" != "" {
            gettoken __st __sys_eqs : __sys_eqs
            gettoken __sd __sys_eqs : __sys_eqs
            local __vn = 0
            if "`__st'" == "first" local __vn : list posof "`__sd'" in __endo1
            local __c0 = 1 + `__vn' * `__sysL'
            local __c1 = (`__vn' + 1) * `__sysL'
            tempname __sb`__vn' __sV`__vn'
            matrix `__sb`__vn'' = __civreghdfe_sfb[1, `__c0'..`__c1']
            matrix `__sV`__vn'' = __civreghdfe_sfV[`__c0'..`__c1', `__c0'..`__c1']
            matrix colnames `__sb`__vn'' = `__eqS_names'
            matrix colnames `__sV`__vn'' = `__eqS_names'
            matrix rownames `__sV`__vn'' = `__eqS_names'
            if `vce_type' == 2 {
                matrix `__sV`__vn'' = `__sV`__vn'' * (`__sysN' - 1) / (`__sysN' - `__sysL' - `__syssd') * ///
                    `__sysnc' / (`__sysnc' - 1)
            }
            else matrix `__sV`__vn'' = `__sV`__vn'' * `__sysN' / (`__sysN' - `__sysL' - `__syssd')
            mata: st_replacematrix(st_local("__sV`__vn'"), makesymmetric(st_matrix(st_local("__sV`__vn'"))))
            ereturn hidden local _civ_sys___civsys`__vn' "`__sb`__vn'' `__sV`__vn'' `__sysdof' `__sd' `__sysN' `K_endog'"
            if "`__st'" == "first" local __sysfirst `__sysfirst' `__sd'
            else local __rfeq __civsys0
        }
        * the first stages in the order of the endogenous regressors
        if "`__sysfirst'" != "" {
            local __refit `__firsteqs'
            local __nrefit : word count `__refit'
            local __nsys : word count `__sysfirst'
            local __ordered
            foreach __d of local endogvars_coef {
                local __p : list posof "`__d'" in __sysfirst
                if `__p' local __ordered `__ordered' __civsys`: list posof "`__d'" in __endo1'
                else {
                    gettoken __nx __refit : __refit
                    local __ordered `__ordered' `__nx'
                }
            }
            * a refit that failed is not stored: keep the plain order then
            if `__nrefit' + `__nsys' == `: word count `endogvars_coef'' local __firsteqs `__ordered'
            else local __firsteqs `__firsteqs' `: list __ordered - __firsteqs'
        }
    }
    ereturn local firsteqs "`__firsteqs'"
    ereturn local rfeq "`__rfeq'"
    ereturn local sfirsteq "`__sfirsteq'"

    * Display (nooutput shows nothing; results are still stored)
    if "`output'" == "" {
        local __stored
        if "`savesfirst'" != "" local __stored `__sfirsteq'
        if "`saverf'" != "" local __stored `__stored' `__rfeq'
        if "`savefirst'" != "" local __stored `__stored' `__firsteqs'
        * the equations dropped after the display are restored with drop
        local __consume
        if "`savefirst'" == "" local __consume `__firsteqs'
        if "`saverf'" == "" local __consume `__consume' `__rfeq'
        if "`savesfirst'" == "" local __consume `__consume' `__sfirsteq'
        _civreghdfe_disp, `first' `ffirst' `rf' `sfirst' level(`level') `header' `footer' ///
            dispopt(`dispopt') stored(`__stored') `nowildtable' consume(`__consume')
    }

    * A synthetic system equation has no estimates store entry. Never
    * drop a user's stored fit whose name matches this display token.
    if "`savefirst'" == "" {
        foreach __eq of local __firsteqs {
            if `"`e(_civ_sys_`__eq')'"' == "" capture estimates drop `__eq'
        }
        ereturn local firsteqs
    }
    if "`saverf'" == "" {
        if "`__rfeq'" != "" & `"`e(_civ_sys_`__rfeq')'"' == "" capture estimates drop `__rfeq'
        ereturn local rfeq
    }
    if "`savesfirst'" == "" {
        if "`__sfirsteq'" != "" capture estimates drop `__sfirsteq'
        ereturn local sfirsteq
    }
    * the system equations' display information is not kept
    foreach __eq in `__firsteqs' `__rfeq' {
        if substr("`__eq'", 1, 8) == "__civsys" ereturn hidden local _civ_sys_`__eq'
    }

    * Capture post-processing time (before cleanup)
    if `__lap' _ctools_lap t_stata_post __ct_lap98 `__ct_lap98'

    * The timing breakdown (_ctools_timing) if verbose or timeit specified
    if "`verbose'" != "" | `__timeit' {
        local __c
        foreach __t in load extract missing singleton remap fwl partial dof estimate stats store total {
            local __ct_`__t' = scalar(_civreghdfe_time_`__t')
        }
        local __c `""Data load (SPI)" `__ct_load' "Data extraction" `__ct_extract'"'
        local __c `"`__c' "Missing check+compact" `__ct_missing' "Singleton removal" `__ct_singleton'"'
        local __c `"`__c' "FE remap + counts" `__ct_remap' "FWL partialling" `__ct_fwl'"'
        local __c `"`__c' "HDFE partial out" `__ct_partial' "DOF + post-processing" `__ct_dof'"'
        local __c `"`__c' "IV estimation + VCE" `__ct_estimate' "Stats computation" `__ct_stats'"'
        local __c `"`__c' "Store results" `__ct_store'"'
        local __threads
        local __openmp
        capture confirm scalar _civreghdfe_threads_max
        if !_rc {
            local __threads = scalar(_civreghdfe_threads_max)
            local __openmp = scalar(_civreghdfe_openmp_enabled)
        }
        _ctools_timing civreghdfe, c(`__c') ctotal(`__ct_total') ///
            stata("Setup (parsing, etc)" `t_stata_pre' ///
            "Plugin call overhead" `=`t_plugin' - `__ct_total'' "Post-processing" `t_stata_post') ///
            wall(`=`t_stata_pre' + `t_plugin' + `t_stata_post'') ///
            threads(`__threads') openmp(`__openmp')
    }

    _ctools_cleanup civreghdfe
    if "$CTOOLS_civreghdfe_fault" == "publish" error 459
    nobreak {
        if "`__outputs'" != "" {
            local __temps `__fe_temps' `__gv_temp' `fe_se_tmp' `fe_nrep_tmp' `fe_lb_tmp' `fe_ub_tmp' `fe_dse_tmp'
            if "`residuals'" != "" local __temps `__temps' `stored_resid'
            _civreghdfe_publish `__temps', names(`__outputs') `residuals2'
        }
        foreach __old of local __backups {
            capture estimates drop `__old'
        }
        c_local __publishing
        c_local __pending
    }
end

* Stata checks all source and destination names before applying the group
* rename. The old default residual leaves scope only after the rename.
program define _civreghdfe_publish
    version 14.1
    syntax namelist, NAMES(namelist) [RESIDuals2]
    local varlist `namelist'
    confirm variable `varlist', exact
    nobreak {
        if "`residuals2'" != "" {
            capture confirm variable _reghdfe_resid, exact
            if !_rc {
                tempvar old
                local varlist `varlist' _reghdfe_resid
                local names `names' `old'
            }
        }
        rename (`varlist') (`names')
    }
end

capture mata: mata drop _civreghdfe_rank()
mata:
real scalar _civreghdfe_rank(real matrix V)
{
    real colvector sd
    sd = editvalue(sqrt(abs(diagonal(V))), 0, 1)
    return(rank(V :/ (sd * sd')))
}
end

* Version of the loaded implementation, and the two distinct IV targets.
program define _civreghdfe_identity, eclass
    version 14.1
    ereturn local ivreg2cmd "civreghdfe"
    ereturn local version "`1'"
    ereturn local ivreg2_version "04.1.12"
    ereturn local ivreghdfe_ivreg2_version "04.1.11"
end

* vce(bootstrap), fevce(bootstrap): run the replicates on the fit the plugin
* retained, in chunks of about 50 (dots and Break between chunks; a multiple
* of the replicates the plugin runs at once, __civreghdfe_bs_par), then
* summarize them into the __civreghdfe_bs_* matrices. Returns r(rngstate),
* the random-number state before the first draw.
program define _civreghdfe_bootstrap, rclass
    version 14.1
    syntax, REPS(integer) DRAWS(name) DOTS(integer) LEVEL(real) MSE(integer) KB(integer) ///
        [SEED(string) THREADS(string) COEF(integer 1) FE(integer 0) FEVARS(string) ///
        NFE(integer 1) NREPS(integer 0) CI(integer 0) DSE(integer 0) BSDRAWS(string) ///
        SAVEFILE(string) EVERY(string) STRATAOBS]
    local targets = cond(`fe', " fe", "") + cond(`dse', " dse", "") + cond(`ci', " ci", "")
    _ctools_hdfe_boot run, cmd(civreghdfe) reps(`reps') draws(`draws') dots(`dots') kb(`kb') ///
        seed(`"`seed'"') threads(`"`threads'"') targets(`"`targets'"') bsdraws(`bsdraws') ///
        savefile(`"`savefile'"') every(`every') `strataobs'
    return local rngstate `"`r(rngstate)'"'
    matrix __civreghdfe_bs_V = J(`kb', `kb', .)
    foreach m in b se bias z0 {
        matrix __civreghdfe_bs_`m' = J(1, `kb', .)
    }
    foreach m in ci_normal ci_percentile ci_bc {
        matrix __civreghdfe_bs_`m' = J(2, `kb', .)
    }
    matrix __civreghdfe_bs_counts = J(1, 5, .)
    if `fe' matrix __civreghdfe_bs_fe_table = J(`nfe', 5, .)
    local finish = cond(`coef', " coef", "") + cond(`nreps', " nreps", "") + cond(`ci', " ci", "") + ///
        cond(`mse', " mse", "")
    plugin call ctools_plugin `fevars', ///
        "civreghdfe `threads' boot_finish level=`level'`finish'"
end

* vce(bootstrap): the e() results Stata's vce(bootstrap) posts, so that
* estat bootstrap works
program define _civreghdfe_bootstrap_post, eclass
    version 14.1
    syntax, VMB(name) BSB(name) BSSE(name) BSBIAS(name) BSZ0(name) CINORMAL(name) ///
        CIPERCENTILE(name) CIBC(name) LEVEL(real) COMMAND(string asis) ///
        [RNGSTATE(string) CLUSTER(string) STRATA(string) DRAWS(name) MSE(integer 0)]
    local names : colnames e(b)
    foreach m in `bsb' `bsse' `bsbias' `bsz0' {
        matrix colnames `m' = `names'
        matrix rownames `m' = y1
    }
    foreach m in `cinormal' `cipercentile' `cibc' {
        matrix colnames `m' = `names'
        matrix rownames `m' = ll ul
    }
    matrix colnames `vmb' = `names'
    matrix rownames `vmb' = `names'
    tempname reps counts
    local ncoef : colsof e(b)
    matrix `reps' = J(1, `ncoef', scalar(__civreghdfe_bs_N_reps))
    matrix colnames `reps' = `names'
    matrix rownames `reps' = y1
    matrix `counts' = __civreghdfe_bs_counts
    matrix colnames `counts' = ok collinear empty noconv other
    ereturn matrix V_modelbased = `vmb'
    ereturn matrix b_bs = `bsb'
    ereturn matrix reps = `reps'
    ereturn matrix bias = `bsbias'
    ereturn matrix se = `bsse'
    ereturn matrix z0 = `bsz0'
    ereturn matrix ci_normal = `cinormal'
    ereturn matrix ci_percentile = `cipercentile'
    ereturn matrix ci_bc = `cibc'
    ereturn matrix boot_status = `counts'
    ereturn scalar N_reps = scalar(__civreghdfe_bs_N_reps)
    ereturn scalar N_misreps = scalar(__civreghdfe_bs_N_misreps)
    ereturn scalar level = `level'
    ereturn scalar bs_version = 3
    ereturn scalar k_exp = 0
    ereturn scalar k_eexp = `ncoef'
    ereturn scalar k_extra = 0
    ereturn scalar k_eq = 1
    local i 0
    foreach name of local names {
        local ++i
        ereturn local exp`i' "_b[`name']"
    }
    ereturn local command `"`command'"'
    ereturn local cmdname civreghdfe
    ereturn local rngstate `"`rngstate'"'
    ereturn local draws `draws'
    if "`cluster'" != "" ereturn local cluster_bs `cluster'
    if "`strata'" != "" ereturn local strata_bs `strata'
    ereturn local prefix bootstrap
    ereturn local vce bootstrap
    * as _bs_sum: with mse, e(V) is about e(b) and labelled so
    ereturn local vcetype = cond(`mse', "Bstrap *", "Bootstrap")
    if `mse' ereturn local mse mse
end

* fevce(bootstrap): e() for the fixed effects' bootstrap
program define _civreghdfe_fe_post, eclass
    version 14.1
    syntax, ABSVARS(string) NABSORB(integer) [SEVARS(string) NREPVARS(string) DSE(string) ///
        LBVARS(string) UBVARS(string) LEVEL(real 95) ///
        RNGSTATE(string) DRAWS(name) CLUSTER(string) STRATA(string)]
    tempname t
    matrix `t' = __civreghdfe_bs_fe_table
    matrix colnames `t' = levels never always min_reps median_reps
    matrix rownames `t' = `absvars'
    ereturn matrix fe_bs_table = `t'
    ereturn scalar fe_N_reps = scalar(__civreghdfe_bs_fe_N_reps)
    ereturn scalar fe_split_reps = scalar(__civreghdfe_bs_fe_split_reps)
    ereturn scalar fe_norm_warning = (`nabsorb' >= 2)
    ereturn local fevce bootstrap
    ereturn local fe_se `sevars'
    if "`nrepvars'" != "" ereturn local fe_nrep `nrepvars'
    if "`lbvars'" != "" {
        ereturn local fe_lb `lbvars'
        ereturn local fe_ub `ubvars'
        ereturn scalar fe_level = `level'
    }
    if "`dse'" != "" ereturn local fe_dse `dse'
    ereturn local fe_rngstate `"`rngstate'"'
    ereturn local fe_draws `draws'
    if "`cluster'" != "" ereturn local fe_cluster_bs `cluster'
    if "`strata'" != "" ereturn local fe_strata_bs `strata'
end

* With two or more absorbed effects, the caveat on per-level fixed-effect
* standard errors
program define _civreghdfe_fe_warning
    version 14.1
    local G : word count `e(absorb)'
    di as text ""
    di as text "{p 0 9 2}warning: with `G' absorbed effects (`e(absorb)'), individual fixed effects are " ///
        "identified only up to a normalization within each connected set of levels. The bootstrap " ///
        "standard errors in `e(fe_se)' depend on that normalization and can be large where the sets " ///
        "are thinly connected. " _c
    if "`e(fe_dse)'" != "" di as text "The sum of the fixed effects does not depend on it; its " ///
        "standard errors are in `e(fe_dse)'.{p_end}"
    else di as text "The sum of the fixed effects does not depend on it: specify " ///
        "fevce(bootstrap, dse({it:newvar})) for its standard errors.{p_end}"
    if e(fe_split_reps) > 0 & e(fe_split_reps) < . {
        di as text "{p 9 9 2}In " e(fe_split_reps) " of " e(fe_N_reps) " replicates a connected set " ///
            "split; levels in a split set were treated as not estimable in those replicates (see " ///
            "e(fe_bs_table)).{p_end}"
    }
end

* Release the fit the plugin retained for the bootstrap, after a failure
program define _civreghdfe_bs_release
    version 14.1
    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    plugin call ctools_plugin, "civreghdfe boot_release"
end

* A list after a label, as ivreg2's Disp shows it: from column col(),
* wrapped at 80 columns, base levels and omitted terms left out
program define _civreghdfe_displist
    version 14.1
    syntax [anything] [, col(integer 15)]
    local maxlen = 80 - `col'
    local len = 0
    local first = 1
    foreach vn in `anything' {
        _ms_parse_parts `vn'
        if !r(omit) {
            local vnlen : length local vn
            if `len' + `vnlen' > `maxlen' {
                di
                local first = 1
                local len = `vnlen'
            }
            else local len = `len' + `vnlen' + 1
            if `first' {
                local first = 0
                di as text _col(`col') "`vn'" _c
            }
            else di as text " `vn'" _c
        }
    }
    di
end

* ivreg2's "1" varlist of a list of model terms: without base levels and
* omitted terms (r(list))
program define _civreghdfe_list1, rclass
    version 14.1
    local out
    foreach v of local 0 {
        if "`v'" == "_cons" {
            local out `out' `v'
            continue
        }
        _ms_parse_parts `v'
        if !r(omit) local out `out' `v'
    }
    return local list `out'
end

* The instruments kept by the plugin (__znames in the plugin's order:
* the zxct included ones, then the excluded ones; the collinear ones
* dropped), in ivreg2's order (excluded, then included): r(names) and
* r(perm), their positions among the plugin's kept columns
program define _civreghdfe_zorder, rclass
    version 14.1
    syntax, zxct(integer) [znames(string)]
    local kx
    local ke
    local nx = 0
    local j = 0
    foreach v of local znames {
        local ++j
        local drop = 0
        if `j' <= `zxct' {
            capture local drop = (scalar(__civreghdfe_collinear_`j') == 1)
            if !`drop' {
                local ++nx
                local kx `kx' `v'
            }
        }
        else {
            local jj = `j' - `zxct'
            capture local drop = (scalar(__civreghdfe_zcollin_`jj') == 1)
            if !`drop' local ke `ke' `v'
        }
    }
    local perm
    local ne : word count `ke'
    forvalues i = 1/`ne' {
        local perm `perm' `=`nx' + `i''
    }
    forvalues i = 1/`nx' {
        local perm `perm' `i'
    }
    return local names `ke' `kx'
    return local perm `perm'
end

* A varlist option (partial()) checked and unabbreviated as syntax does
program define _civreghdfe_vlcheck, rclass
    version 14.1
    syntax varlist(fv ts)
    return local varlist `varlist'
end

* reghdfe's technique(), transform(), acceleration() and preconditioner(),
* validated as reghdfe validates them (abbreviations included)
program define _civreghdfe_solver_opts
    version 14.1
    syntax [, TECHnique(string) TRAnsform(string) ACCELeration(string) PREConditioner(string)]
    if "`technique'" != "" & !inlist("`technique'", "map", "cg", "lsmr", "lsqr") {
        di as error "invalid technique: `technique'"
        exit 198
    }
    if "`technique'" == "cg" {
        di as error "invalid algorithm cg"
        exit 3498
    }
    if "`transform'" == "" local transform symmetric_kaczmarz
    if "`acceleration'" == "" local acceleration conjugate_gradient
    foreach o in transform acceleration preconditioner {
        if `"``o''"' == "" continue
        local v = lower(`"``o''"')
        if "`o'" == "transform" local valid cimmino kaczmarz symmetric_kaczmarz rand_kaczmarz
        if "`o'" == "acceleration" {
            if "`v'" == "cg" local v conjugate_gradient
            if "`v'" == "sd" local v steepest_descent
            if "`v'" == "off" local v none
            local valid conjugate_gradient steepest_descent aitken none
        }
        if "`o'" == "preconditioner" {
            if "`v'" == "off" local v none
            local valid none diagonal block_diagonal
        }
        foreach x of local valid {
            if strpos("`x'", "`v'") == 1 local v `x'
        }
        if !`: list v in valid' {
            di as error "invalid `o': ``o''"
            exit 198
        }
        local `o' `v'
    }
    if "`transform'" == "rand_kaczmarz" {
        di as error "NULL transform function"
        exit 3498
    }
    local tr = cond("`transform'" == "kaczmarz", 1, cond("`transform'" == "cimmino", 2, 0))
    local ac = cond("`acceleration'" == "none", 0, cond("`acceleration'" == "steepest_descent", 2, ///
        cond("`acceleration'" == "aitken", 3, 1)))
    if `tr' == 1 & `ac' == 1 di as text "(warning: convergence is unlikely with transform=kaczmarz and accel=CG)"
    if `tr' | `ac' != 1 c_local __map 2
    c_local __transform `tr'
    c_local __acceleration `ac'
    c_local __tr_name `transform'
    c_local __ac_name `acceleration'
end

* verbose(#) among the options (given with their comma): caller locals
* __verb_given (1 if verbose(#) was given) and __verb_rest (the options,
* with verbose for a positive level and without it otherwise)
program define _civreghdfe_verbose_opt
    version 14.1
    syntax [, Verbose(string) *]
    c_local __verb_given = (`"`verbose'"' != "")
    if `"`verbose'"' == "" exit
    capture confirm integer number `verbose'
    if _rc {
        di as error "option verbose() incorrectly specified"
        exit 198
    }
    c_local __verb_rest `"`options'`=cond(`verbose' > 0, " verbose", "")'"'
end

* wildbootstrap or wildbootstrap(wildopts) among the options (given with
* their comma): caller locals __wild (0/1), __wildspec and __wild_rest (the
* other options)
program define _civreghdfe_wild_opt
    version 14.1
    * syntax leaves a bare wildbootstrap among the other options (*), so
    * it is looked for there in a second pass
    syntax [, WILDbootstrap(string asis) *]
    local spec = strtrim(`"`wildbootstrap'"')
    local 0 `", `options'"'
    syntax [, WILDbootstrap *]
    c_local __wild = (`"`spec'"' != "" | "`wildbootstrap'" != "")
    c_local __wildspec `"`spec'"'
    c_local __wild_rest `"`options'"'
end

* wildbootstrap(): the WRE bootstrap on the fit the plugin retained. The
* weights come from Stata's generator as boottest draws them (enumerated in
* the plugin when all 2^C Rademacher vectors fit in reps). The tested
* coefficients are positions among the plugin's coefficients (names); the
* analytic standard errors scale the interval search. Results: matrices
* __civreghdfe_wb_p, _ci, _cistat; r(test), r(reps), r(enumerated), r(C),
* r(path), r(rngstate) (before the first draw).
program define _civreghdfe_wild, rclass
    version 14.1
    syntax, REPS(integer) TYPE(name) NULL(integer) PTYPE(integer) ENUMERATE(integer) ///
        PARTIALLED(integer) CI(integer) LEVEL(real) DOTS(integer) VCETYPE(integer) ///
        [NAMES(string) COEFS(string) SEED(string) THREADS(string) VCEVAR(string) ///
        BOOTVAR(string) KEEP(integer 0) PROJECTED(integer 0)]
    local K : word count `names'
    local test
    if `"`coefs'"' == "" {
        forvalues k = 1/`K' {
            if "`: word `k' of `names''" != "_cons" & __civreghdfe_V[`k', `k'] > 0 ///
                local test `test' `k'
        }
    }
    else {
        foreach c of local coefs {
            local p : list posof `"`c'"' in names
            if !`p' {
                di as error "civreghdfe: wildbootstrap(coefs()): `c' is not a regressor (or was partialled out)"
                exit 198
            }
            if !(__civreghdfe_V[`p', `p'] > 0) {
                di as error "civreghdfe: wildbootstrap(coefs()): `c' was omitted"
                exit 198
            }
            local test `test' `p'
        }
    }
    local T : word count `test'
    if `T' == 0 {
        di as error "civreghdfe: wildbootstrap() has no coefficient to test"
        exit 198
    }
    matrix __civreghdfe_wb_test = J(1, `T', .)
    matrix __civreghdfe_wb_scale = J(1, `T', .)
    forvalues j = 1/`T' {
        local p : word `j' of `test'
        matrix __civreghdfe_wb_test[1, `j'] = `p'
        matrix __civreghdfe_wb_scale[1, `j'] = sqrt(__civreghdfe_V[`p', `p'])
    }
    if `"`seed'"' != "" set seed `seed'
    return local rngstate `"`c(rngstate)'"'
    local flags = " vcetype=`vcetype'" + cond("`vcevar'" != "", " vce", "") + ///
        cond("`bootvar'" != "", " boot", "") + cond(!`null', " nonull", "") + ///
        cond(`partialled', " partialled", "") + cond(`projected', " projected", "")
    plugin call ctools_plugin `vcevar' `bootvar', "civreghdfe `threads' wild_setup`flags'"
    local C = scalar(__civreghdfe_wb_C)
    local path = scalar(__civreghdfe_wb_path)
    * Any failure or Break while the weights are drawn and passed leaves
    * neither their variables nor the Mata draws behind
    capture noisily {
        _ctools_hdfe_boot wilddraw, clusters(`C') reps(`reps') type(`type') ///
            `=cond(`enumerate', "", "noenumerate")'
        local B = r(reps)
        local enum = r(enumerate)
        * each chunk's weights, packed into variables reused across chunks
        local owned_weights
        if !`enum' {
            forvalues j = 1/`=ceil(min(50, `B') * `C' / _N)' {
                tempvar wild_weight
                quietly generate double `wild_weight' = .
                local owned_weights `owned_weights' `wild_weight'
            }
        }
        local first 0
        while `first' < `B' {
            local n = min(50, `B' - `first')
            if `enum' {
                plugin call ctools_plugin, ///
                    "civreghdfe `threads' wild_chunk first=`first' count=`n' total=`B' enum"
            }
            else {
                _ctools_hdfe_boot wildweights, first(`=`first' + 1') count(`n') variables(`owned_weights')
                local wvars `r(varlist)'
                capture noisily plugin call ctools_plugin `wvars', ///
                    "civreghdfe `threads' wild_chunk first=`first' count=`n' total=`B'"
                local rc = _rc
                if `rc' {
                    capture drop `owned_weights'
                    _ctools_hdfe_boot wildclear
                    exit `rc'
                }
            }
            local first = `first' + `n'
        }
    }
    local rc = _rc
    if `rc' {
        capture drop `owned_weights'
        capture _ctools_hdfe_boot wildclear
        exit `rc'
    }
    capture drop `owned_weights'
    _ctools_hdfe_boot wildclear
    if `dots' di as text "(wild bootstrap: `B' replications" ///
        cond(`ci', ", intervals by test inversion", "") ")"
    matrix __civreghdfe_wb_p = J(1, `T', .)
    matrix __civreghdfe_wb_ci = J(`T', 2, .)
    matrix __civreghdfe_wb_cistat = J(`T', 5, 0)
    plugin call ctools_plugin, "civreghdfe `threads' wild_finish level=`level' ptype=`ptype'`=cond(`ci', " ci", "")'`=cond(`keep', " keep", "")'"
    return local test `test'
    return scalar reps = `B'
    return scalar enumerated = `enum'
    return scalar C = `C'
    return scalar path = `path'
end

* wildbootstrap(): its e() results, with the prefix wb_
program define _civreghdfe_wild_post, eclass
    version 14.1
    syntax, TEST(numlist) NAMES(string) METHOD(name) TYPE(name) PTYPE(name) REPS(integer) ///
        ENUM(integer) NCLUST(integer) LEVEL(real) PATH(integer) CI(integer) ///
        [BOOTCLUST(string) RNGSTATE(string)]
    local coefs
    foreach p of local test {
        local coefs `coefs' `: word `p' of `names''
    }
    local T : word count `test'
    tempname t p cim stm
    matrix `t' = J(1, `T', .)
    forvalues j = 1/`T' {
        local c : word `j' of `coefs'
        matrix `t'[1, `j'] = _b[`c'] / _se[`c']
    }
    matrix `p' = __civreghdfe_wb_p
    matrix colnames `t' = `coefs'
    matrix colnames `p' = `coefs'
    ereturn matrix wb_t = `t'
    ereturn matrix wb_p = `p'
    if `ci' {
        matrix `cim' = __civreghdfe_wb_ci
        matrix `stm' = __civreghdfe_wb_cistat
        matrix rownames `cim' = `coefs'
        matrix colnames `cim' = ll ul
        matrix rownames `stm' = `coefs'
        matrix colnames `stm' = open_lower open_upper disjoint empty failed
        ereturn matrix wb_ci = `cim'
        ereturn matrix wb_cistatus = `stm'
    }
    ereturn scalar wb_reps = `reps'
    ereturn scalar wb_misreps = scalar(__civreghdfe_wb_misreps)
    ereturn scalar wb_enumerated = `enum'
    ereturn scalar wb_N_clust = `nclust'
    ereturn scalar wb_level = `level'
    ereturn local wb_method `method'
    ereturn local wb_weighttype `type'
    ereturn local wb_ptype `ptype'
    ereturn local wb_coefs `coefs'
    if "`bootclust'" != "" ereturn local wb_bootclust `bootclust'
    ereturn local wb_fe_path = word("nested projected partialled projected", `path' + 1)
    ereturn local wb_rngstate `"`rngstate'"'
end

* Flag the plugin columns named by an orthog()/endogtest()/redundant()/
* partial() varlist. The list is fvexpand-ed and matched term by term against
* the model's expanded terms `all' (base/omitted markers ignored, as ivreg2's
* dictionary match does). Plugin columns are the terms not made only of
* base/omitted components (the rule that built the plugin varlist); matched
* base levels are skipped and duplicates ignored. Returns r(n) flagged
* columns, r(flags) (1 x #plugin columns, if r(n) > 0), r(terms) the matched
* model terms, and r(bad) the first name that matches no term.

* Term name without base/omitted markers (1b.g -> 1.g, 2bn.g -> 2.g,
* o.x -> x, co.x -> c.x), so an option list matches the model's terms
* whatever base each fvexpand call picked

* First-stage and reduced-form regressions (first, rf, savefirst, saverf):
* civreghdfe itself, run on the caller's command line. Every run starts by
* dropping the __civreghdfe_* and _civreghdfe_* scalars and matrices, and
* the caller still reads its own afterwards, so they are set aside and
* restored around the nested run.
program define _civreghdfe_aux, eclass
    version 14.1
    local n = 0
    foreach pattern in __civreghdfe_* _civreghdfe_* {
        foreach kind in scalar matrix {
            if "`kind'" == "scalar" local names : all scalars "`pattern'"
            else local names : all matrices "`pattern'"
            foreach name of local names {
                local ++n
                tempname hold`n'
                `kind' `hold`n'' = `name'
                local kind`n' `kind'
                local name`n' `name'
            }
        }
    }
    capture noisily {
        if "$CTOOLS_civreghdfe_fault" == "aux_break" exit 1
        civreghdfe `0'
    }
    local rc = _rc
    _ctools_cleanup civreghdfe
    forvalues i = 1/`n' {
        `kind`i'' `name`i'' = `hold`i''
    }
    exit `rc'
end

* Stock-Yogo (2005) critical values for the Cragg-Donald F statistic, as
* ivreg2 reports them for each estimator. The tables are those of ivreg2's
* Mata library (s_cdsy() in livreg2.mlib, installed with ivreg2 and with
* ivreghdfe). Without it, the four IV size values for one endogenous
* regressor and one to three instruments, and for two endogenous regressors
* and three instruments, are shown; any other cell is reported as not
* available. Returns r(cdmissing) = 1 when no value was shown.
program define _civreghdfe_cdsy, rclass
    version 14.1
    syntax, model(string) k2(integer) nendog(integer) [col1(integer 42) col2(integer 73) noHEADing]
    if inlist("`model'", "iv") {
        local tables 1 2 3 4 5 6 7 8
        local labels `"" 5% maximal IV relative bias" "10% maximal IV relative bias" "20% maximal IV relative bias" "30% maximal IV relative bias" "10% maximal IV size" "15% maximal IV size" "20% maximal IV size" "25% maximal IV size""'
    }
    else if "`model'" == "liml" {
        local tables 17 18 19 20
        local labels `""10% maximal LIML size" "15% maximal LIML size" "20% maximal LIML size" "25% maximal LIML size""'
    }
    else if "`model'" == "fuller" {
        local tables 9 10 11 12 13 14 15 16
        local labels `"" 5% maximal Fuller rel. bias" "10% maximal Fuller rel. bias" "20% maximal Fuller rel. bias" "30% maximal Fuller rel. bias" " 5% Fuller maximum bias" "10% Fuller maximum bias" "20% Fuller maximum bias" "30% Fuller maximum bias""'
    }
    tempname table
    * ivreg2's s_cdsy() builds its tables at every call, about 1.2 ms (11 ms
    * a display); each table is read once a session (_civreghdfe_cdsy_get).
    * One Mata call returns have_tables and the cells, __cv<t> per table
    mata: _civreghdfe_cdsy_cells("`table'", "`tables'", `k2', `nendog')
    local shown = 0
    local i = 0
    foreach t of local tables {
        local ++i
        local label : word `i' of `labels'
        local cv `__cv`t''
        if !`have_tables' & inrange(`t', 5, 8) {
            local cell `t'_`k2'_`nendog'
            local cv = cond("`cell'" == "5_1_1", 16.38, cond("`cell'" == "6_1_1", 8.96, ///
                cond("`cell'" == "7_1_1", 6.66, cond("`cell'" == "8_1_1", 5.53, ///
                cond("`cell'" == "5_2_1", 19.93, cond("`cell'" == "6_2_1", 11.59, ///
                cond("`cell'" == "7_2_1", 8.75, cond("`cell'" == "8_2_1", 7.25, ///
                cond("`cell'" == "5_3_1", 22.30, cond("`cell'" == "6_3_1", 12.83, ///
                cond("`cell'" == "7_3_1", 9.54, cond("`cell'" == "8_3_1", 7.80, ///
                cond("`cell'" == "5_3_2", 13.43, cond("`cell'" == "6_3_2", 8.18, ///
                cond("`cell'" == "7_3_2", 6.40, cond("`cell'" == "8_3_2", 5.45, .))))))))))))))))
        }
        if missing(`cv') continue
        if !`shown' & "`heading'" == "" di as text "Stock-Yogo weak ID test critical values:" _continue
        di as text _col(`col1') "`label'" as result _col(`col2') %6.2f `cv'
        local shown = 1
    }
    if !`shown' & "`heading'" != "" {
        if "`model'" == "fuller" di as text "NB: Critical values based on Fuller parameter=1"
    }
    else if !`shown' {
        di as text "Stock-Yogo weak ID test critical values:" _col(64) "<not available>"
        if !`have_tables' & "`model'" != "kclass" {
            di as text "(the full table is read from ivreg2; ssc install ivreg2)"
        }
    }
    else if "`model'" == "fuller" {
        di as text "NB: Critical values based on Fuller parameter=1"
    }
    return scalar cdmissing = !`shown'
end

capture mata: mata drop _civreghdfe_sw()
mata:
// __civreghdfe_S and __civreghdfe_W, rows and columns in the order perm,
// into the Stata matrices s and w; made symmetric unless the first element
// is missing (then not posted)
void _civreghdfe_sw(string scalar perm, string scalar s, string scalar w)
{
    real rowvector p
    real matrix M
    real scalar k

    p = strtoreal(tokens(perm))
    for (k = 1; k <= 2; k++) {
        M = st_matrix(k == 1 ? "__civreghdfe_S" : "__civreghdfe_W")[p, p]
        if (M[1, 1] < .) M = makesymmetric(M)
        st_matrix(k == 1 ? s : w, M)
    }
}
end

capture mata: mata drop _civreghdfe_cdsy_get()
capture mata: mata drop _civreghdfe_cdsy_cells()
mata:
// The cell (k2, nendog) of each ivreg2 table in tables: the caller's local
// have_tables, and __cv<t> per table (. where there is none). ivreg2's
// limits: up to 100 instruments; 3 endogenous regressors for the IV bias
// tables 1-4, 2 for the others
void _civreghdfe_cdsy_cells(string scalar name, string scalar tables, real scalar k2,
    real scalar nendog)
{
    real rowvector t
    real matrix M
    real scalar i, have, cv

    have = _civreghdfe_cdsy_get(name, 1)
    st_local("have_tables", strofreal(have))
    t = strtoreal(tokens(tables))
    for (i = 1; i <= cols(t); i++) {
        cv = .
        if (have & k2 >= 1 & k2 <= 100 & nendog >= 1 & nendog <= (t[i] <= 4 ? 3 : 2)) {
            if (_civreghdfe_cdsy_get(name, t[i])) {
                M = st_matrix(name)
                if (k2 <= rows(M) & nendog <= cols(M)) cv = M[k2, nendog]
            }
        }
        st_local("__cv" + strofreal(t[i]), strofreal(cv, "%18.0g"))
    }
}
end

mata:
// ivreg2's Stock-Yogo table t (s_cdsy(name, t) of livreg2.mlib) into the
// Stata matrix name: 1 when it is there, 0 when s_cdsy() fails or is not
// installed. A table read is kept in an external for the rest of the
// session: the tables are constants, and s_cdsy() takes about 1.2 ms a call.
real scalar _civreghdfe_cdsy_get(string scalar name, real scalar t)
{
    pointer() scalar keep
    pointer() rowvector tables

    keep = findexternal("_civreghdfe_cdsy_tables")
    if (keep == NULL) {
        keep = crexternal("_civreghdfe_cdsy_tables")
        *keep = J(1, 20, NULL)
    }
    tables = *keep
    if (t < 1 | t > cols(tables)) return(0)
    if (tables[t] == NULL) {
        if (_stata(sprintf(`"mata: s_cdsy("%s", %g)"', name, t), 1)) return(0)
        tables[t] = &(st_matrix(name))
        *keep = tables
    }
    else st_matrix(name, *tables[t])
    return(1)
}
end

* absorb(absvars, savefe): reghdfe's only suboption; anything else is an error
program define _civreghdfe_absorb_opts
    version 14.1
    syntax [, SAVEfe]
    c_local savefe = ("`savefe'" != "")
end

* The system of first-stage and reduced-form equations (ivreg2's sfirst),
* posted from the plugin's estimates and stored as estimates `name'. Its
* VCE is the plugin's system VCE with ivreg2's small-sample factor
* (N-d)/(N-L-d-s), or (N-1)/(N-L-s) G/(G-1) with clusters, and the residual
* dof N-L-d-s. The equations are the dependent variable and the endogenous
* regressors kept; the instruments are listed as ivreg2 lists them
* (excluded, then included). The caller's estimation results are kept.
* Sets c_local __sfirsteq to the stored name ("" if it failed).
program define _civreghdfe_sfirst, eclass
    version 14.1
    syntax, k1(integer) l(integer) endo1(string) znames(string) zxct(integer) ///
        depvar(string) sample(varname) cluster(integer) nclust(real) ///
        dofminus(integer) sdofminus(real) name(string) clean(integer) [hacv(string) hacv2(string) vce(string)]
    c_local __sfirsteq ""
    * the instruments kept, in the plugin's order (included, then excluded)
    local zx
    local ze
    local k_exog : word count `e(inexog)'
    local j = 0
    foreach v of local znames {
        local ++j
        if `j' <= `zxct' {
            local kk = `j'
            local drop = 0
            * included: the collinearity flags of the exogenous columns
            capture local drop = (scalar(__civreghdfe_collinear_`kk') == 1)
            if !`drop' local zx `zx' `v'
        }
        else {
            local jj = `j' - `zxct'
            local drop = 0
            capture local drop = (scalar(__civreghdfe_zcollin_`jj') == 1)
            if !`drop' local ze `ze' `v'
        }
    }
    local zkept `ze' `zx'
    if `: word count `zkept'' != `l' exit
    local D = (`k1' + 1) * `l'
    tempname b V S
    matrix `b' = __civreghdfe_sfb[1, 1..`D']
    matrix `V' = __civreghdfe_sfV[1..`D', 1..`D']
    matrix `S' = __civreghdfe_sfS[1..`D', 1..`D']
    local names
    foreach eq in `depvar' `endo1' {
        foreach z of local zkept {
            local names `names' `eq':`z'
        }
    }
    matrix colnames `b' = `names'
    matrix colnames `V' = `names'
    matrix rownames `V' = `names'
    matrix colnames `S' = `names'
    matrix rownames `S' = `names'
    local N = e(N)
    if !`cluster' matrix `V' = `V' * (`N' - `dofminus') / (`N' - `l' - `dofminus' - `sdofminus')
    else matrix `V' = `V' * (`N' - 1) / (`N' - `l' - `sdofminus') * `nclust' / (`nclust' - 1)
    local dof = `N' - `l' - `dofminus' - `sdofminus'
    * exactly symmetric, as ivreg2's makesymmetric() leaves it (ereturn post
    * zeroes a V that is indefinite and not exactly symmetric)
    mata: st_replacematrix("`V'", makesymmetric(st_matrix("`V'")))
    * ivreg2 stores e(S) on the estimated coordinates. Unless bvclean
    * applies, expand only b and both axes of V, equation by equation.
    if !`clean' {
        local full `e(insts0)'
        if `: list posof "_cons" in zkept' local full `full' _cons
        if `: word count `full'' > `l' {
            foreach dropped in `e(rank_omitted_z)' {
                mata: st_local("omitted", _civreghdfe_collin_omit(st_local("dropped")))
                local full : subinstr local full "`dropped'" "`omitted'", word
            }
            _ctools_fvsplit, names(`full')
            local base `r(base)'
            local active `r(names)'
            if `: word count `active'' != `l' {
                di as error "civreghdfe: inconsistent instrument layout in the saved first-stage system"
                exit 498
            }
            local fullnames
            local flags
            foreach eq in `depvar' `endo1' {
                foreach z of local full {
                    local fullnames `fullnames' `eq':`z'
                }
                local flags `flags' `base'
            }
            tempname fullb fullV
            _ctools_ebv `fullb' `fullV', names(`fullnames') base(`flags') bmatrix(`b') vmatrix(`V')
            local b `fullb'
            local V `fullV'
        }
    }
    * VCE information of the main model
    foreach m in vcetype clustvar clustvar1 clustvar2 kernel tvar ivar {
        local m_`m' `"`e(`m')'"'
    }
    foreach m in N_clust N_clust1 N_clust2 bw {
        local s_`m' = e(`m')
    }
    tempname hold
    _estimates hold `hold', restore
    tempvar es
    quietly gen byte `es' = `sample'
    * (no dependent variable: ivreg2 posts the system without one)
    ereturn post `b' `V', obs(`N') esample(`es') dof(`dof')
    ereturn scalar k_eq = `k1'
    ereturn scalar df_r = `dof'
    ereturn local cmd "civreghdfe"
    ereturn local model "sfirst"
    ereturn matrix S = `S'
    if `"`hacv'"' != "" ereturn local hacsubtitleV `"`hacv'"'
    if `"`hacv2'"' != "" ereturn local hacsubtitleV2 `"`hacv2'"'
    if "`m_vcetype'" != "" ereturn local vcetype "Robust"
    if "`vce'" != "" ereturn local vce "`vce'"
    foreach m in clustvar clustvar1 clustvar2 kernel tvar ivar {
        if `"`m_`m''"' != "" ereturn local `m' `"`m_`m''"'
    }
    foreach m in N_clust N_clust1 N_clust2 bw {
        if !missing(`s_`m'') ereturn scalar `m' = `s_`m''
    }
    capture estimates store `name', title("System of first-stage/reduced form regressions")
    if _rc {
        di
        di as result "Unable to store system of first-stage reduced form regressions."
        di
    }
    else c_local __sfirsteq `name'
    _estimates unhold `hold'
end

* Replay of a stored first-stage, reduced-form or system equation (after
* estimates restore), as ivreg2's DispSFirst shows it from the equation's
* own results
program define _civreghdfe_dispsf, eclass
    version 14.1
    syntax [, Level(cilevel) dispopt(string asis)]
    local model `e(model)'
    di
    if "`model'" == "first" di as text "First-stage regression of `e(depvar)':"
    else if "`model'" == "rf" {
        di as text "Reduced-form regression: `e(depvar)'"
        di as text "{hline `=length("`e(depvar)'") + 25'}"
    }
    else {
        di as text "System of first-stage/reduced-form regressions:"
        di as text "{hline 47}"
    }
    if `"`e(hacsubtitleV)'"' != "" di as text _n `"`e(hacsubtitleV)'"'
    if `"`e(hacsubtitleV2)'"' != "" di as text `"`e(hacsubtitleV2)'"'
    di as text "Number of obs = " _col(31) as result %8.0f e(N)
    if "`e(kernel)'" != "" {
        di as text "  kernel=`e(kernel)'; bandwidth=" `e(bw)'
        if "`e(bwchoice)'" != "" di as text "  `e(bwchoice)'"
        di as text "  time variable (t):  " as result e(tvar)
        if "`e(ivar)'" != "" di as text "  group variable (i): " as result e(ivar)
    }
    if "`e(clustvar)'" != "" {
        if "`e(clustvar2)'" == "" {
            local nc = e(N_clust)
            local cv `e(clustvar)'
        }
        else {
            local nc = e(N_clust1)
            local cv `e(clustvar1)'
        }
        di as text "Number of clusters (`cv') = " _col(33) as result %6.0f `nc'
    }
    if "`e(clustvar2)'" != "" {
        di as text "Number of clusters (`e(clustvar2)') = " _col(33) as result %6.0f e(N_clust2)
    }
    local vt `"`e(vcetype)'"'
    local cv `"`e(clustvar)'"'
    if `"`vt'"' != "" ereturn local vcetype "Robust"
    ereturn local clustvar
    capture noisily ereturn display, level(`level') `dispopt'
    local rc = _rc
    ereturn local vcetype `"`vt'"'
    ereturn local clustvar `"`cv'"'
    exit `rc'
end

* One stored first-stage, reduced-form or system equation, displayed as
* ivreg2's DispSFirst does: title, what the statistics are robust to, the
* number of observations, kernel and cluster lines, and the table. The
* VCE information comes from the main results (in memory); the table from
* the stored equation `eq'.
program define _civreghdfe_dispeq, eclass
    version 14.1
    * consume: the equation was stored only to be shown and is dropped
    * after the display; restoring it with drop skips estimates restore's
    * copy of it and of its e(sample) (about 0.7 s at 10M rows)
    syntax, kind(string) eq(string) [Level(cilevel) dispopt(string asis) CONSUME]
    c_local __eqdep ""
    local hac `"`e(_civ_hacaux)'"'
    local hacV2 `"`e(_civ_hacV2)'"'
    local kernel `"`e(kernel)'"'
    local bw `"`e(bw)'"'
    local tvar `"`e(tvar)'"'
    local ivar `"`e(ivar)'"'
    local vce = e(_civ_vce)
    local cl1 `"`e(_civ_cl1)'"'
    local cl2 `"`e(_civ_cl2)'"'
    local nc = e(N_clust)
    local nc1 = e(N_clust1)
    local nc2 = e(N_clust2)
    * __civsys#: an equation taken from the plugin's system, not stored
    * (the main results hold its coefficient and covariance matrices, its
    * residual dof, dependent variable, N and k_eq)
    local sysinfo
    if substr("`eq'", 1, 8) == "__civsys" local sysinfo `"`e(_civ_sys_`eq')'"'
    * the main results are set aside, not copied: what the display needs
    * of them was read above, and unhold puts them back
    tempname hold
    _estimates hold `hold'
    if `"`sysinfo'"' != "" {
        tokenize `"`sysinfo'"'
        tempname sb sV
        capture {
            matrix `sb' = `1'
            matrix `sV' = `2'
            ereturn post `sb' `sV', depname(`4') obs(`5') dof(`3')
            ereturn scalar k_eq = `6'
        }
    }
    else if "`consume'" != "" capture estimates restore `eq', drop
    else capture estimates restore `eq'
    if _rc {
        _estimates unhold `hold'
        exit 111
    }
    di
    if "`kind'" == "first" di as text "First-stage regression of `e(depvar)':"
    else if "`kind'" == "rf" {
        di as text "Reduced-form regression: `e(depvar)'"
        di as text "{hline `=length("`e(depvar)'") + 25'}"
    }
    else {
        di as text "System of first-stage/reduced-form regressions:"
        di as text "{hline 47}"
    }
    di
    if "`hac'" != "" di as text "Statistics robust to `hac'"
    else di as text "Statistics consistent for homoskedasticity only"
    if "`hacV2'" != "" di as text "`hacV2'"
    di as text "Number of obs = " _col(31) as result %8.0f e(N)
    if "`kernel'" != "" {
        di as text "  kernel=`kernel'; bandwidth=" `bw'
        di as text "  time variable (t):  " as result "`tvar'"
        if "`ivar'" != "" di as text "  group variable (i): " as result "`ivar'"
    }
    if inlist(`vce', 2, 4) {
        di as text "Number of clusters (`cl1') = " _col(33) as result %6.0f `nc'
    }
    else if `vce' == 3 {
        di as text "Number of clusters (`cl1') = " _col(33) as result %6.0f `nc1'
        di as text "Number of clusters (`cl2') = " _col(33) as result %6.0f `nc2'
    }
    * The table, as ivreg2 shows its stored equations: robust standard
    * errors labelled Robust, no cluster-adjustment note; with absorb() the
    * constant is partialled out
    local vt `"`e(vcetype)'"'
    local cv `"`e(clustvar)'"'
    if `vce' != 0 & `"`vt'"' != "Conley" ereturn local vcetype "Robust"
    ereturn local clustvar
    c_local __eqdep `"`e(depvar)'"'
    if "`kind'" == "first" ereturn display
    else ereturn display, level(`level') `dispopt'
    ereturn local vcetype `"`vt'"'
    ereturn local clustvar `"`cv'"'
    _estimates unhold `hold'
end

* civreghdfe's display, at estimation and on replay, from the results in
* e(): the reduced form (rf), the first stages (first), the system of
* first-stage equations (sfirst) and ivreg2's first-stage summary (ffirst,
* also with first and sfirst), then the header, the coefficient table and
* the diagnostics footer, as ivreg2 orders them.
program define _civreghdfe_disp, eclass
    version 14.1
    syntax [, FIRST FFIRst RF SFIRST Level(cilevel) noHEADer noFOOTer dispopt(string asis) ///
        stored(string) NOWILDtable consume(string)]
    * consume(): stored equations kept only for this display (dropped after
    * it), restored with drop
    local K_endog = e(K_endog)
    local vce_type = e(_civ_vce)
    local est_method = e(_civ_est)
    local liml_kclass = e(_civ_lk)
    local is_b0 = e(_civ_b0)
    local hac `"`e(_civ_hac)'"'
    local cluster_var `"`e(_civ_cl1)'"'
    local cluster_var2 `"`e(_civ_cl2)'"'
    local kernel_on = ("`e(kernel)'" != "")
    local G = e(G)

    * the saved equations (savesfirst, saverf, savefirst), as ivreg2 lists them
    if "`stored'" != "" {
        di
        di as text "Stored estimation results"
        di as text "{hline 25}" _c
        capture estimates dir `stored'
        if !_rc estimates dir `stored'
        else {
            di
            di as result "Unable to list stored estimations."
            di
        }
    }

    * rf: the stored reduced form
    if "`rf'" != "" {
        if "`e(rfeq)'" == "" {
            di
            di as result "Unable to display stored reduced form estimation."
            di
        }
        else {
            local __c = cond(`: list posof "`e(rfeq)'" in consume', "consume", "")
            capture noisily _civreghdfe_dispeq, kind(rf) eq(`e(rfeq)') level(`level') dispopt(`dispopt') `__c'
            if _rc {
                di
                di as result "Unable to display stored reduced form estimation."
                di
            }
        }
    }

    * first: each stored first stage and its F tests (ivreg2's DispFirst)
    if "`first'" != "" & `K_endog' > 0 {
        * (matrix fm = e(first) sets a missing matrix when e(first) is absent)
        tempname fm
        local stored : e(matrices)
        if !`: list posof "first" in stored' {
            di
            di as result "Unable to display first-stage estimates; macro e(first) is missing"
        }
        else {
            di
            di as text "First-stage regressions"
            di as text "{hline 23}"
            di
            matrix `fm' = e(first)
            local endo1 : colnames `fm'
            local firsteqs `"`e(firsteqs)'"'
            if `: word count `firsteqs'' < `: word count `endo1'' {
                di as result "Unable to display all first-stage regressions."
                di as result "There may be insufficient room to store results using -estimates store-,"
                di as result "or names of endogenous regressors may be too long to store the results."
                di as result "Try dropping one or more estimation results using -estimates drop-,"
                di as result "using the -savefprefix- option, or using shorter variable names."
                di
            }
            foreach eqname of local firsteqs {
                local __c = cond(`: list posof "`eqname'" in consume', "consume", "")
                capture noisily _civreghdfe_dispeq, kind(first) eq(`eqname') `__c'
                if _rc {
                    di
                    di as result "Unable to list stored estimation `eqname'."
                    di
                    continue
                }
                * the equation's dependent variable is the column of e(first)
                local vn = colnumb(`fm', `"`__eqdep'"')
                if missing(`vn') continue
                di as text "F test of excluded instruments:"
                di as text "  F(" %3.0f el(`fm', 5, `vn') "," %6.0f el(`fm', 6, `vn') ") = " ///
                    as result %8.2f el(`fm', 4, `vn')
                di as text "  Prob > F      = " as result %8.4f el(`fm', 7, `vn')
                di as text "Sanderson-Windmeijer multivariate F test of excluded instruments:"
                di as text "  F(" %3.0f el(`fm', 9, `vn') "," %6.0f el(`fm', 10, `vn') ") = " ///
                    as result %8.2f el(`fm', 8, `vn')
                di as text "  Prob > F      = " as result %8.4f el(`fm', 11, `vn')
                di
            }
        }
    }

    * sfirst: the stored system of equations
    if "`sfirst'" != "" {
        local done = 0
        if "`e(sfirsteq)'" != "" {
            local __c = cond(`: list posof "`e(sfirsteq)'" in consume', "consume", "")
            capture noisily _civreghdfe_dispeq, kind(sfirst) eq(`e(sfirsteq)') level(`level') dispopt(`dispopt') `__c'
            local done = !_rc
        }
        if !`done' {
            di
            di as result "Unable to display stored first-stage/reduced form estimations."
            di
        }
    }

    * ivreg2's summary of the first-stage and identification statistics
    if "`first'`ffirst'`sfirst'" != "" & `K_endog' > 0 {
        _civreghdfe_dispff
    }

    * Header
    if "`header'" == "" {
        local __title `"`e(_civ_title)'"'
        di as text ""
        di as text `"`__title'"'
        di as text "{hline `=udstrlen(`"`__title'"')'}"
        if `"`e(subtitle)'"' != "" di as text `"`e(subtitle)'"'
        if `K_endog' > 0 & (`liml_kclass' | inlist(`est_method', 1, 2, 3)) & !missing(e(kclass)) {
            di as text "k               =" %7.5f e(kclass)
        }
        if `K_endog' > 0 & (`liml_kclass' | inlist(`est_method', 1, 2)) & !missing(e(lambda)) {
            di as text "lambda          =" %7.5f e(lambda)
        }
        if `K_endog' > 0 & `est_method' == 2 {
            di as text "Fuller parameter=" %-5.0f e(fuller)
        }
        di as text ""
        di as text `"`e(_civ_hacB)'"'
        if "`hac'" != "" di as text "Statistics robust to `hac'"
        else di as text "Statistics consistent for homoskedasticity only"
        if `"`e(_civ_hacV2)'"' != "" di as text `"`e(_civ_hacV2)'"'
        if `kernel_on' {
            di as text "  kernel=`e(kernel)'; bandwidth=" `e(bw)'
            if "`e(bwchoice)'" != "" di as text "  `e(bwchoice)'"
            di as text "  time variable (t):  `e(tvar)'"
            if "`e(ivar)'" != "" di as text "  group variable (i): `e(ivar)'"
        }
        if "`e(vce)'" == "conley" & e(conley_cutoff) < . {
            di as text "  Conley cutoff (km) = " as result e(conley_cutoff) as text ///
                "; kernel=`e(conley_kernel)'" cond("`e(conley_method)'" == "acreg", "; acreg", "")
            if e(conley_lag) > 0 di as text "  Conley lag cutoff = " as result e(conley_lag)
        }
        di as text ""

        * Clusters, observations, F, sums of squares and R2s in ivreg2's
        * formats (with clusters, the F test's denominator dof are the
        * clusters less one; two-way: the smaller dimension)
        if inlist(`vce_type', 2, 3, 4) {
            local __ncl = cond(`vce_type' == 3, e(N_clust1), e(N_clust))
            di as text "Number of clusters (`cluster_var') = " _col(33) as result %6.0f `__ncl' _continue
        }
        di as text _col(55) "Number of obs = " as result %8.0f e(N)
        if `vce_type' == 3 {
            di as text "Number of clusters (`cluster_var2') = " _col(33) as result %6.0f e(N_clust2) _continue
        }
        if "`e(vce)'" == "bootstrap" {
            di as text _c _col(55) "Wald chi2(" %3.0f e(_civ_wdf) ") = "
            if e(chi2) < 99999 di as result %8.2f e(chi2)
            else di as result %8.2e e(chi2)
            di as text _col(55) "Prob > chi2   = " as result %8.4f e(p)
            di as text _col(55) "Replications  = " as result %8.0f e(N_reps)
        }
        else {
            local model_df = e(Fdf1)
            local F_wald = e(F)
            local df_r = e(Fdf2)
            di as text _c _col(55) "F(" %3.0f `model_df' "," %6.0f `df_r' ") = "
            if `F_wald' < 99999 di as result %8.2f `F_wald'
            else di as result %8.2e `F_wald'
            di as text _col(55) "Prob > F      = " as result %8.4f e(Fp)
        }
        di as text "Total (centered) SS     = " as result %12.0g e(yyc) _continue
        di as text _col(55) "Centered R2   = " as result %8.4f e(r2c)
        di as text "Total (uncentered) SS   = " as result %12.0g e(yy) _continue
        di as text _col(55) "Uncentered R2 = " as result %8.4f e(r2u)
        di as text "Residual SS             = " as result %12.0g e(rss) _continue
        di as text _col(55) "Root MSE      = " as result %8.4g e(rmse)
        di as text ""
    }

    * Coefficient table: ivreg2 and ivreghdfe label it with the dependent
    * variable itself, whatever depname() says; as in ivreg2, without the
    * note on cluster-adjusted standard errors and with ivreg2's Robust label
    local depname_use `"`e(depvar)'"'
    local __cv `"`e(clustvar)'"'
    local __vt `"`e(vcetype)'"'
    ereturn local depvar `"`e(_civ_depvar)'"'
    ereturn local clustvar
    if `vce_type' != 0 & !inlist("`e(vce)'", "bootstrap", "conley") ereturn local vcetype "Robust"
    capture noisily ereturn display, level(`level') `dispopt'
    local __display_rc = _rc
    ereturn local depvar `"`depname_use'"'
    ereturn local clustvar `"`__cv'"'
    ereturn local vcetype `"`__vt'"'
    if `__display_rc' exit `__display_rc'
    tempname __table_hold
    _return hold `__table_hold'
    if "`e(vce)'" == "conley" & `K_endog' > 0 {
        di as text "Note: diagnostics are heteroskedasticity-robust; standard errors are Conley."
    }
    * vce(bootstrap): failed replicates, and what the diagnostics below use
    if "`e(vce)'" == "bootstrap" {
        if e(N_misreps) > 0 & e(N_misreps) < . {
            di as text "Note: One or more parameters could not be estimated in " ///
                as result e(N_misreps) as text " bootstrap replicates;"
            di as text "      standard-error estimates include only complete replications."
        }
        local __base = cond(inlist(`vce_type', 2, 3, 4), "cluster-robust", ///
            cond(`vce_type' == 1, "heteroskedasticity-robust", "conventional"))
        di as text "Note: diagnostics use the `__base' covariance; coefficient standard errors are bootstrap."
    }
    if "`e(fevce)'" == "bootstrap" & e(fe_norm_warning) == 1 _civreghdfe_fe_warning
    if "`e(wb_method)'" != "" & "`nowildtable'" == "" _ctools_wild_table

    if "`footer'" != "" {
        _return restore `__table_hold'
        exit
    }

    * ivreghdfe's first footer (not for OLS without a J statistic): the
    * identification tests, the redundancy test, the overidentification
    * tests with orthog()'s C statistic, the endogeneity test and LIML's
    * Anderson-Rubin statistic
    local __skip1 = ("`e(model)'" == "ols" & (e(sargan) == 0 | e(j) == 0))
    if !`__skip1' {

    * Underidentification test, and redundant()
    if !e(_civ_noid) & `K_endog' > 0 & !missing(e(idstat)) {
        if `vce_type' == 0 & !`kernel_on' {
            di as text "Underidentification test (Anderson canon. corr. LM statistic):" ///
                _col(65) as result %14.3f e(idstat)
        }
        else {
            di as text "Underidentification test (Kleibergen-Paap rk LM statistic):" ///
                _col(65) as result %14.3f e(idstat)
        }
        di as text _col(52) "Chi-sq(" as result e(iddf) as text ") P-val =" ///
            as result %10.4f e(idp)
        if "`e(redlist)'" != "" {
            di as text "-redundant- option:"
            di as text _c "IV redundancy test (LM test of redundancy of specified instruments):"
            di as result _col(71) %8.3f e(redstat)
            di as text _col(52) "Chi-sq(" as result e(reddf) as text ") P-val =  " ///
                as result _col(73) %6.4f e(redp)
            di as text "Instruments tested: " _c
            _civreghdfe_displist `e(redlist)', col(23)
        }
        di as text "{hline 78}"
    }

    * Weak identification test (with endogenous regressors; not with noid)
    if `K_endog' > 0 & !e(_civ_noid) {
        di as text "Weak identification test (Cragg-Donald Wald F statistic):" ///
            _col(65) as result %14.3f e(cdf)
        if (`vce_type' != 0 | `kernel_on') & e(kp_f) > 0 & !missing(e(kp_f)) {
            di as text "                         (Kleibergen-Paap rk Wald F statistic):" ///
                _col(65) as result %14.3f e(kp_f)
        }
        _civreghdfe_cdsy, model(`e(_civ_symodel)') k2(`=e(exexog_ct)') nendog(`K_endog')
        if !r(cdmissing) {
            di as text "Source: Stock-Yogo (2005).  Reproduced by permission."
            if `vce_type' != 0 | `kernel_on' {
                di as text "NB: Critical values are for Cragg-Donald F statistic and i.i.d. errors."
            }
        }
        di as text "{hline 78}"
    }

    * Sargan/Hansen J statistic with orthog()'s C statistic, or (when the
    * moment covariance matrix is rank deficient, which leaves the J
    * statistic missing) ivreg2's warning
    if !missing(e(sargan_df)) {
        local __hansen = (`vce_type' != 0 | "`e(model)'" == "gmmw")
        local __jname = cond(`__hansen', "Hansen J statistic", "Sargan statistic")
        if !missing(e(j)) {
            if `K_endog' > 0 di as text _c "`__jname' (overidentification test of all instruments):"
            else di as text _c "`__jname' (Lagrange multiplier test of excluded instruments):"
            di as result _col(71) %8.3f e(j)
            if e(jdf) {
                di as text _col(52) "Chi-sq(" as result e(jdf) as text ") P-val =  " ///
                    as result _col(73) %6.4f e(jp)
            }
            else di as text _col(50) "(equation exactly identified)"
            * orthog(): the J statistic of the equation without the tested
            * conditions, and their C statistic
            if !missing(e(cstat)) {
                if e(cstat) > 0 {
                    di as text "-orthog- option:"
                    if `vce_type' != 0 {
                        di as text _c "Hansen J statistic (eqn. excluding suspect orthog. conditions): "
                    }
                    else {
                        di as text _c "Sargan statistic (eqn. excluding suspect orthogonality conditions):"
                    }
                    di as result _col(71) %8.3f e(j) - e(cstat)
                    di as text _col(52) "Chi-sq(" as result e(jdf) - e(cstatdf) as text ") P-val =  " ///
                        as result _col(73) %6.4f chi2tail(e(jdf) - e(cstatdf), e(j) - e(cstat))
                    di as text _c "C statistic (exogeneity/orthogonality of suspect instruments): "
                    di as result _col(71) %8.3f e(cstat)
                    di as text _col(52) "Chi-sq(" as result e(cstatdf) as text ") P-val =  " ///
                        as result _col(73) %6.4f e(cstatp)
                    di as text "Instruments tested:  " _c
                    _civreghdfe_displist `e(clist)', col(23)
                }
                if e(cstat) == 0 {
                    di as text _n "Collinearity/identification problems in eqn. excl. suspect orthog. conditions:"
                    di as text "  C statistic not calculated for -orthog- option"
                }
            }
        }
        else {
            di as error "Warning: estimated covariance matrix of moment conditions not of full rank."
            di as error "         overidentification statistic not reported, and standard errors and"
            di as error "         model tests should be interpreted with caution."
            di as error "Possible causes:"
            if e(nocollin) == 1 {
                di as error "         collinearities in regressors or instruments (with -nocollin- option)"
            }
            if !missing(e(N_clust)) {
                di as error "         number of clusters insufficient to calculate robust covariance matrix"
            }
            if `kernel_on' {
                di as error "         covariance matrix of moment conditions not positive definite"
                di as error "         covariance matrix uses too many lags"
            }
            di as error "         singleton dummy variable (dummy with one 1 and N-1 0s or vice versa)"
            di as error "partial option may address problem."
        }
    }

    * endogtest(): the endogeneity test of the listed regressors
    if !missing(e(estat)) {
        if e(estat) > 0 {
            di as text "-endog- option:"
            di as text _c "Endogeneity test of endogenous regressors: "
            di as result _col(71) %8.3f e(estat)
            di as text _col(52) "Chi-sq(" as result e(estatdf) as text ") P-val =  " ///
                as result _col(73) %6.4f e(estatp)
            di as text "Regressors tested:  " _c
            _civreghdfe_displist `e(elist)', col(23)
        }
        if e(estat) == 0 {
            di as text _n "Collinearity/identification problems in restricted equation:"
            di as text "  Endogeneity test statistic not calculated for -endog- option"
        }
    }
    if !missing(e(sargan_df)) | !missing(e(estat)) di as text "{hline 78}"

    * LIML's Anderson-Rubin overidentification statistic (not robust)
    if "`e(model)'" == "liml" & `vce_type' == 0 & !`kernel_on' & !missing(e(arubin)) {
        if `K_endog' > 0 di as text _c "Anderson-Rubin statistic (overidentification test of all instruments):"
        else di as text _c "Anderson-Rubin statistic (LR test of excluded instruments):"
        di as result _col(72) %7.3f e(arubin)
        if e(arubindf) {
            di as text _col(52) "Chi-sq(" as result e(arubindf) as text ") P-val =  " ///
                as result _col(73) %6.4f e(arubinp)
        }
        else di as text _col(50) "(equation exactly identified)"
        di as text "{hline 78}"
    }

    }

    * Instruments dropped after the fixed effects were partialled out
    if e(_civ_instdrop) > 0 & !missing(e(_civ_instdrop)) {
        di as text "Collinearities detected among instruments: `=e(_civ_instdrop)' instrument(s) dropped"
    }

    * Instruments footer
    if `K_endog' > 0 di as text "Instrumented:         `e(_civ_f_instd)'"
    if "`e(_civ_f_incl)'" != "" di as text "Included instruments: `e(_civ_f_incl)'"
    if "`e(_civ_f_excl)'" != "" di as text "Excluded instruments: `e(_civ_f_excl)'"
    if "`e(_civ_f_part)'" != "" {
        di as text "Partialled-out:       `e(_civ_f_part)'"
        di as text "                      nb: total SS, model F and R2s are after partialling-out;"
        if !e(_civ_nopsmall) {
            di as text "                          any small-sample adjustments include partialled-out"
            di as text "                          variables in regressor count K"
        }
        else {
            di as text "                          any small-sample adjustments do not include"
            di as text "                          partialled-out variables in regressor count K"
        }
    }
    if "`e(dups)'" != "" di as text "Duplicates:" _col(23) "`e(dups)'"
    if "`e(collin)'" != "" di as text "Dropped collinear:" _col(23) "`e(collin)'"
    if "`e(ecollin)'" != "" di as text "Reclassified as exog:" _col(23) "`e(ecollin)'"
    if "`e(rank_omitted_x)'" != "" di as text "Rank omitted (X):" _col(23) "`e(rank_omitted_x)'"
    if "`e(rank_omitted_z)'" != "" di as text "Rank omitted (Z):" _col(23) "`e(rank_omitted_z)'"
    di as text "{hline 78}"

    * Absorbed degrees of freedom table
    if `G' > 0 & !missing(`G') {
        tempname doft
        capture matrix `doft' = e(_civ_doft)
        if !_rc {
            di as text ""
            di as text "Absorbed degrees of freedom:"
            di as text "{hline 13}{c TT}{hline 39}{c TRC}"
            di as text " Absorbed FE {c |} Categories  - Redundant  = Num. Coefs {c |}"
            di as text "{hline 13}{c +}{hline 39}{c RT}"
            local has_nested = 0
            local has_slope = 0
            local __rows `"`e(extended_absvars)'"'
            if `"`__rows'"' == "" local __rows `"`e(absorb)'"'
            forval g = 1/`G' {
                local fevar : word `g' of `__rows'
                local cats = `doft'[`g', 1]
                local redundant = `doft'[`g', 2]
                local nested_marker " "
                if `doft'[`g', 3] == 1 {
                    local has_nested = 1
                    local nested_marker "*"
                }
                else if colsof(`doft') >= 4 {
                    if `doft'[`g', 4] == 1 {
                        local has_slope = 1
                        local nested_marker "?"
                    }
                }
                local coefs = `cats' - `redundant'
                di as text %12s abbrev("`fevar'", 12) " {c |}" as result %10.0fc `cats' as text "  " ///
                    as result %10.0fc `redundant' as text "  " as result %10.0fc `coefs' ///
                    as text "    `nested_marker'{c |}"
            }
            di as text "{hline 13}{c BT}{hline 39}{c BRC}"
            if `has_slope' {
                di as text "? = number of redundant parameters may be higher"
            }
            if `has_nested' {
                di as text "* = FE nested within cluster; treated as redundant for DoF computation"
            }
            di as text ""
        }
    }
    _return restore `__table_hold'
end

* ivreg2's summary of the first-stage statistics (its DispFFirst), from
* e(first), the identification statistics and the weak-instrument-robust
* tests in e()
program define _civreghdfe_dispff
    version 14.1
    tempname fm
    local stored : e(matrices)
    if !`: list posof "first" in stored' {
        di
        di as result "Unable to display summary of first-stage estimates; macro e(first) is missing"
        exit
    }
    matrix `fm' = e(first)
    local endo : colnames `fm'
    local vce_type = e(_civ_vce)
    local kernel_on = ("`e(kernel)'" != "")
    di
    di
    di as text "Summary results for first-stage regressions"
    di as text "{hline 43}"
    di
    di _c _col(44) as text "(Underid)"
    di _col(65) as text "(Weak id)"
    di _c as text "Variable     |"
    di _c _col(16) as text "F("
    di _c as result _col(17) %3.0f el(`fm', 5, 1) as text "," as result %6.0f el(`fm', 6, 1) as text ")  P-val"
    di _c as text _col(37) "|"
    di _c _col(39) as text "SW Chi-sq("
    di _c as result %3.0f el(`fm', 9, 1) as text ") P-val"
    di _c as text _col(60) "|"
    di _c _col(62) as text "SW F("
    di as result _col(67) %3.0f el(`fm', 9, 1) as text "," as result %6.0f el(`fm', 10, 1) as text ")"
    local i = 0
    foreach vn of local endo {
        local ++i
        if udstrlen("`vn'") > 12 local vn = usubstr("`vn'", 1, 12)
        di _c as result %-12s "`vn'" _col(14) as text "|" _col(18) as result %8.2f el(`fm', 4, `i')
        di _c _col(28) as result %8.4f el(`fm', 7, `i')
        di _c _col(37) as text "|" _col(42) as result %8.2f el(`fm', 12, `i') _col(51) as result %8.4f el(`fm', 13, `i')
        di _col(60) as text "|" _col(65) as result %8.2f el(`fm', 8, `i')
    }
    di
    local rtype ""
    if `vce_type' != 0 {
        if inlist(`vce_type', 2, 3, 4) local rtype "cluster-robust"
        else if `kernel_on' local rtype "heteroskedasticity and autocorrelation-robust"
        else local rtype "heteroskedasticity-robust"
    }
    else if `kernel_on' local rtype "autocorrelation-robust"
    if "`rtype'" != "" {
        di as text "NB: first-stage test statistics `rtype'"
        di
    }
    local model `"`e(_civ_symodel)'"'
    di as text "Stock-Yogo weak ID F test critical values for single endogenous regressor:"
    _civreghdfe_cdsy, model(`model') k2(`=e(exexog_ct)') nendog(1) col1(36) col2(67) noheading
    if r(cdmissing) {
        di as text _col(64) "<not available>"
    }
    else {
        di as text "Source: Stock-Yogo (2005).  Reproduced by permission."
        if "`model'" == "iv" & e(_civ_est) == 0 & "`e(model)'" != "gmmw" & `vce_type' == 0 & !`kernel_on' {
            di as text "NB: Critical values are for Sanderson-Windmeijer F statistic."
        }
        else {
            di as text "NB: Critical values are for i.i.d. errors only."
        }
        di
    }
    if e(iddf) != el(`fm', 9, 1) {
        di as error "Warning: Error in calculating first-stage id statistics above;"
        di as error "         dof of SW statistics is " el(`fm', 9, 1) ", should be L-(K-1)=`=e(iddf)'."
    }
    di as text "Underidentification test"
    di as text "Ho: matrix of reduced form coefficients has rank=K1-1 (underidentified)"
    di as text "Ha: matrix has rank=K1 (identified)"
    if `vce_type' == 0 & !`kernel_on' di as result "Anderson canon. corr. LM statistic" _c
    else di as result "Kleibergen-Paap rk LM statistic" _c
    di as text _col(42) "Chi-sq(" as result e(iddf) as text ")=" %-7.2f as result e(idstat) ///
        _col(61) as text "P-val=" %6.4f as result e(idp)
    di
    di as text "Weak identification test"
    di as text "Ho: equation is weakly identified"
    di as result "Cragg-Donald Wald F statistic" _col(65) %8.2f e(cdf)
    if `vce_type' != 0 | `kernel_on' {
        di as result "Kleibergen-Paap Wald rk F statistic" _col(65) %8.2f e(kp_f)
    }
    di
    di as text "Stock-Yogo weak ID test critical values for K1=`=e(endog_ct)' and L1=`=e(exexog_ct)':"
    _civreghdfe_cdsy, model(`model') k2(`=e(exexog_ct)') nendog(`=e(endog_ct)') col1(36) col2(67) noheading
    if r(cdmissing) {
        di as text _col(64) "<not available>"
    }
    else {
        di as text "Source: Stock-Yogo (2005).  Reproduced by permission."
        if `vce_type' != 0 | `kernel_on' {
            di as text "NB: Critical values are for Cragg-Donald F statistic and i.i.d. errors."
        }
    }
    di
    di as text "Weak-instrument-robust inference"
    di as text "Tests of joint significance of endogenous regressors B1 in main equation"
    di as text "Ho: B1=0 and orthogonality conditions are valid"
    di as result _c "Anderson-Rubin Wald test"
    di as text _col(36) "F(" as result e(ardf) as text "," as result e(ardf_r) as text ")=" ///
        _col(49) as result %7.2f e(arf) _col(61) as text "P-val=" as result %6.4f e(arfp)
    di as result _c "Anderson-Rubin Wald test"
    di as text _col(36) "Chi-sq(" as result e(ardf) as text ")=" ///
        _col(49) as result %7.2f e(archi2) _col(61) as text "P-val=" as result %6.4f e(archi2p)
    di as result _c "Stock-Wright LM S statistic"
    di as text _col(36) "Chi-sq(" as result e(sstatdf) as text ")=" ///
        _col(49) as result %7.2f e(sstat) _col(61) as text "P-val=" as result %6.4f e(sstatp)
    di
    if "`rtype'" != "" {
        di as text "NB: Underidentification, weak identification and weak-identification-robust"
        di as text "    test statistics `rtype'"
        di
    }
    if inlist(`vce_type', 2, 4) {
        di as text "Number of clusters             N_clust  = " as result %10.0f e(N_clust)
    }
    else if `vce_type' == 3 {
        di as text "Number of clusters (1)         N_clust1 = " as result %10.0f e(N_clust1)
        di as text "Number of clusters (2)         N_clust2 = " as result %10.0f e(N_clust2)
    }
    di as text "Number of observations               N  = " as result %10.0f e(N)
    di as text "Number of regressors                 K  = " as result %10.0f e(rankxx)
    di as text "Number of endogenous regressors      K1 = " as result %10.0f e(endog_ct)
    di as text "Number of instruments                L  = " as result %10.0f e(rankzz)
    di as text "Number of excluded instruments       L1 = " as result %10.0f e(ardf)
    if "`e(partial)'" != "" {
        di as text "Number of partialled-out regressors/IVs = " as result %10.0f e(partial_ct)
        di as text "NB: K & L do not included partialled-out variables"
    }
end

* The programs below were separate ado files until ctools 1.3.2. Stata's
* net install takes at most 100 files per package, so helpers that only
* this file calls are kept here as its subprograms.

* Private helper for civreghdfe.
program define _civreghdfe_optflags, rclass
    args optvars all touse
    fvexpand `optvars' if `touse'
    local optnames `r(varlist)'

    * Plugin columns: the terms that are not base/omitted placeholders
    _ctools_fvsplit, names(`all')
    local is_base `r(base)'
    local sall ""
    local plugpos ""
    local np = 0
    foreach v of local all {
        gettoken base is_base : is_base
        _civreghdfe_fvstrip `"`v'"'
        local sall `sall' `r(name)'
        if !`base' {
            local ++np
            local plugpos `plugpos' `np'
        }
        else local plugpos `plugpos' 0
    }

    tempname F
    if `np' > 0 matrix `F' = J(1, `np', 0)
    local n = 0
    local terms ""
    local bad ""
    foreach v of local optnames {
        _civreghdfe_fvstrip `"`v'"'
        local sv `r(name)'
        local j : list posof "`sv'" in sall
        if `j' == 0 {
            local bad `v'
            continue, break
        }
        local terms `terms' `: word `j' of `all''
        local p : word `j' of `plugpos'
        if `p' > 0 {
            if `F'[1, `p'] == 0 local ++n
            matrix `F'[1, `p'] = 1
        }
    }
    local terms : list uniq terms
    return local bad `bad'
    return local terms `terms'
    return scalar n = `n'
    if `n' > 0 return matrix flags = `F'
end

* The message for a variable of orthog(), endogtest() or redundant() that
* was dropped: named by option() and term(), or by the plugin's
* __civreghdfe_dropped_opt (1 orthog, 2 endogtest, 3 redundant, 4 orthog on
* an included instrument) and __civreghdfe_dropped_col, its position in that
* option's list of columns.
program define _civreghdfe_dropped_test
    version 14.1
    syntax, [option(string) term(string) orthog(string) endogtest(string) ///
        redundant(string) orthogx(string)]
    if "`option'" == "" {
        local list : word `=scalar(__civreghdfe_dropped_opt)' of orthog endogtest redundant orthogx
        local term : word `=scalar(__civreghdfe_dropped_col)' of ``list''
        local option = cond("`list'" == "orthogx", "orthog", "`list'")
    }
    di as error "`option'(): `term' was dropped (collinear, or absorbed by the fixed effects) and cannot be tested"
end

* Private helper for civreghdfe.
program define _civreghdfe_fvstrip, rclass
    args s
    while regexm(`"`s'"', "([0-9]+)(bn|b|o)\.") {
        local mk = regexs(0)
        local lev = regexs(1)
        local s : subinstr local s "`mk'" "`lev'.", all
    }
    local s : subinstr local s "#co." "#c.", all
    local s : subinstr local s "#o." "#", all
    if substr(`"`s'"', 1, 3) == "co." local s = "c." + substr(`"`s'"', 4, .)
    else if substr(`"`s'"', 1, 2) == "o." local s = substr(`"`s'"', 3, .)
    return local name `"`s'"'
end

* civreghdfe: ivreg2's collinearity rules for the variable lists
* _civreghdfe_collin, endo() endovars() inexog() inexogvars() exexog()
*     exexogvars() touse() [wvar() wtype() noconstant]
*
* ivreg2's CheckDupsCollin, applied to the variables before the fixed effects
* are partialled out: endo(), inexog() and exexog() hold the estimated terms
* of each list (no base levels, no constant) and *vars() their variables.
* Each pass sweeps invsym() in order over the (weighted, centred unless
* noconstant) cross-products, so a term collinear with earlier ones is
* dropped: first among the endogenous regressors, then over
* [inexog exexog endo]. An endogenous regressor dropped there is collinear
* with the instruments: it becomes the first included exogenous regressor
* and the pass is repeated, which drops the exogenous term it duplicates.
* Returns r(endo), r(inexog), r(exexog): the lists in ivreg2's order with
* dropped terms omitted (o.), r(collin) the dropped terms, r(ecollin) the
* reclassified endogenous regressors and r(changed) (0/1).
program define _civreghdfe_collin, rclass
    version 14.1
    syntax, touse(varname) [endo(string) endovars(string) inexog(string) ///
        inexogvars(string) exexog(string) exexogvars(string) wvar(string) ///
        wtype(string) noCONStant]
    local cons = ("`constant'" == "")
    mata: _civreghdfe_collin_rules()
    return local endo `"`r_endo'"'
    return local inexog `"`r_inexog'"'
    return local exexog `"`r_exexog'"'
    return local collin `"`r_collin'"'
    return local ecollin `"`r_ecollin'"'
    return scalar changed = `r_changed'
end

capture mata: mata drop _civreghdfe_collin_rules()
capture mata: mata drop _civreghdfe_collin_omit()
capture mata: mata drop _civreghdfe_collin_pass()
mata:
/* The omitted form of a term (o.x, 2o.g, co.x#co.z), as _ctools_ebv names it */
string scalar _civreghdfe_collin_omit(string scalar name)
{
    string rowvector parts
    real scalar i, dot

    parts = tokens(subinstr(name, "#", " "))
    for (i = 1; i <= cols(parts); i++) {
        dot = strpos(parts[i], ".")
        if (dot) parts[i] = substr(parts[i], 1, dot - 1) + "o" + substr(parts[i], dot, .)
        else parts[i] = "o." + parts[i]
    }
    return(invtokens(parts, "#"))
}

/* ivreg2_rmcollright2: invsym() swept in order over the columns idx; 1 marks
   a dropped column */
real rowvector _civreghdfe_collin_pass(real matrix XX, real rowvector idx)
{
    if (cols(idx) == 0) return(J(1, 0, 0))
    return((diagonal(invsym(XX[idx, idx], 1..cols(idx))) :== 0)')
}

void _civreghdfe_collin_rules()
{
    string rowvector en, in, xn, vars, names, ecollin, collin
    real rowvector ei, ii, xi, keep, keep_e, om, idx
    real matrix X, XX
    real colvector w
    real scalar ne, ni, nx, i, changed

    en = tokens(st_local("endo"));   ne = cols(en)
    in = tokens(st_local("inexog")); ni = cols(in)
    xn = tokens(st_local("exexog")); nx = cols(xn)
    vars = (tokens(st_local("inexogvars")), tokens(st_local("exexogvars")), tokens(st_local("endovars")))
    names = (in, xn, en)
    /* column positions of the three lists in X */
    ii = (ni ? 1..ni : J(1, 0, 0))
    xi = (nx ? (ni + 1)..(ni + nx) : J(1, 0, 0))
    ei = (ne ? (ni + nx + 1)..(ni + nx + ne) : J(1, 0, 0))

    X = st_data(., vars, st_local("touse"))
    w = 1
    if (st_local("wvar") != "") {
        w = st_data(., st_local("wvar"), st_local("touse"))
        if (st_local("wtype") == "aweight" | st_local("wtype") == "pweight") w = w * rows(w) / quadsum(w)
    }
    if (strtoreal(st_local("cons"))) XX = quadcrossdev(X, mean(X, w), w, X, mean(X, w))
    else XX = quadcross(X, w, X)

    collin = J(1, 0, "")
    ecollin = J(1, 0, "")
    om = J(1, cols(names), 0)
    if (ne == 0) {
        idx = (ii, xi)
        om[idx] = _civreghdfe_collin_pass(XX, idx)
    }
    else {
        /* 1: collinear endogenous regressors */
        om[ei] = _civreghdfe_collin_pass(XX, ei)
        keep_e = select(ei, !om[ei])
        if (cols(keep_e) == 0) keep_e = J(1, 0, 0)
        /* 2: [inexog exexog endo]; an endogenous regressor dropped here is
           reclassified as the first exogenous regressor and the pass redone */
        idx = (ii, xi, keep_e)
        om[idx] = _civreghdfe_collin_pass(XX, idx)
        if (any(om[keep_e])) {
            idx = select(keep_e, om[keep_e])
            ecollin = names[idx]
            keep = J(1, cols(ei), 1)
            for (i = 1; i <= cols(ei); i++) keep[i] = !anyof(idx, ei[i])
            ei = select(ei, keep)
            if (cols(ei) == 0) ei = J(1, 0, 0)
            ii = (idx, ii)
            keep_e = select(keep_e, !om[keep_e])
            if (cols(keep_e) == 0) keep_e = J(1, 0, 0)
            om[ii] = J(1, cols(ii), 0)
            idx = (ii, xi, keep_e)
            om[idx] = _civreghdfe_collin_pass(XX, idx)
        }
    }
    changed = any(om) | cols(ecollin) > 0
    for (i = 1; i <= cols(names); i++) {
        if (om[i]) {
            collin = (collin, names[i])
            names[i] = _civreghdfe_collin_omit(names[i])
        }
    }
    st_local("r_endo", cols(ei) ? invtokens(names[ei]) : "")
    st_local("r_inexog", cols(ii) ? invtokens(names[ii]) : "")
    st_local("r_exexog", cols(xi) ? invtokens(names[xi]) : "")
    st_local("r_collin", invtokens(collin))
    st_local("r_ecollin", invtokens(ecollin))
    st_local("r_changed", strofreal(changed))
}
end

* ctools-helpers:begin (generated by scripts/sync_release.py from src/ado; edit those files)
* ctools: an absorb() list names variables that exist
* _ctools_absorb_check terms: the base variables of absorb() terms (i.x,
* x#y, id##c.(x z), newvar=term) must exist, so that a misspelled name is an
* error of the command line, raised (r(111), as unab gives it) before an
* estimator releases the previous estimation results. Only tokens that are
* plain names are checked; anything else is left to the full parser.
program define _ctools_absorb_check
    version 14.1
    * the terms, without suboptions (, savefe ...)
    local terms `"`0'"'
    if strpos(`"`terms'"', ",") local terms = substr(`"`terms'"', 1, strpos(`"`terms'"', ",") - 1)
    * savefe-style targets (newvar=term) are new names, not checked
    local terms = ustrregexra(`"`terms'"', "[A-Za-z_][A-Za-z0-9_]*[ ]*=", " ")
    local terms : subinstr local terms "#" " ", all
    local terms : subinstr local terms "(" " ", all
    local terms : subinstr local terms ")" " ", all
    foreach term of local terms {
        * the variable of a factor or continuous prefix (i., c., ib2.)
        local base = ustrregexra(`"`term'"', "^.*[.]", "")
        if !ustrregexm(`"`base'"', "^[A-Za-z_][A-Za-z0-9_]*$") continue
        capture unab __ctools_chk : `base', max(1)
        if _rc unab __ctools_chk : `base', max(1)
    }
end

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

* e() of vce(conley) for the HDFE estimators.
* _ctools_conley_post, prefix(name) lat() lon() [time() panel()] kernel()
*     method() cutoff(#) lag(#) lagdist(#) hac(#)
*
* After ereturn post: e(vcetype) Conley, e(title4), and the conley_*
* results (the counts from the plugin's <prefix>conley_* scalars, and
* e(conley_tdelta) when the tsset times were divided by a delta).
program define _ctools_conley_post, eclass
    version 14.1
    syntax, PREFIX(name) LAT(name) LON(name) KERNEL(name) METHOD(name) ///
        CUTOFF(real) LAG(real) LAGDIST(real) HAC(real) [TIME(string) PANEL(string)]
    ereturn local vcetype "Conley"
    if `lag' > 0 ereturn local title4 "and spatial and serial correlation (Conley)"
    else ereturn local title4 "and spatial correlation (Conley)"
    ereturn local conley_lat `lat'
    ereturn local conley_lon `lon'
    ereturn local conley_time `time'
    ereturn local conley_panel `panel'
    ereturn local conley_kernel `kernel'
    ereturn local conley_method `method'
    ereturn scalar conley_cutoff = `cutoff'
    ereturn scalar conley_lag = `lag'
    if "`method'" == "acreg" {
        ereturn scalar conley_lagdist = `lagdist'
        ereturn scalar conley_hac = `hac'
    }
    * the period length the tsset/xtset times were divided by, when not 1
    capture confirm scalar `prefix'conley_tscale
    if !_rc & "`time'" != "" {
        if scalar(`prefix'conley_tscale) != 1 ereturn scalar conley_tdelta = scalar(`prefix'conley_tscale)
    }
    capture ereturn scalar conley_pairs = scalar(`prefix'conley_pairs)
    capture ereturn scalar conley_periods = scalar(`prefix'conley_periods)
    capture ereturn scalar conley_units = scalar(`prefix'conley_units)
end

* vce(conley) of the HDFE estimators.
* _ctools_conley_vce, spec(string) touse(varname) cmd(name) prefix(name)
*
* spec is what follows vce(: conley # [, options] or conley, distcutoff(#)
* [options], with the options
*   latitude(varname) longitude(varname)   coordinates in degrees (required)
*   distcutoff(#)       cutoff in km (or the number after conley)
*   time(varname)       period variable, in its own units; default the
*                       tsset/xtset time divided by its delta (periods)
*   panel(varname)      panel unit (also id()); default the xtset panel
*   notime nopanel      do not take them from tsset/xtset
*   lagcutoff(#)        serial correlation within a unit up to # periods
*   bartlett            Bartlett (conical) spatial kernel; default uniform
*   acreg               acreg's conventions instead of ols_spatial_HAC's
*   lagdistcutoff(#)    acreg: spatial pairs up to # periods apart
*   hac                 acreg: Bartlett weights in time
* Marks out touse for missing coordinates, time and panel values, leaves
* the specification in the scalars <prefix>conley_* (_tscale: the delta the
* times are divided by) that
* ctools_conley_read_spec() reads, and returns r(vars) (latitude
* longitude [time] [panel], the plugin's order), r(nvars), r(lat), r(lon),
* r(time), r(panel), r(kernel), r(method), r(cutoff), r(lag), r(lagdist).
program define _ctools_conley_vce, rclass
    version 14.1
    syntax, TOUSE(varname) CMD(name) PREFIX(name) [SPEC(string)]
    gettoken word rest : spec, parse(" ,")
    if lower(substr(`"`word'"', 1, 4)) != "conl" {
        di as error "`cmd': vce(conley) expected"
        exit 198
    }
    local rest = strtrim(`"`rest'"')
    local dist
    if substr(`"`rest'"', 1, 1) != "," & `"`rest'"' != "" {
        gettoken dist rest : rest, parse(" ,")
    }
    local 0 `"`rest'"'
    capture noisily syntax [, LATitude(varname numeric) LONgitude(varname numeric) ///
        DISTcutoff(string) Time(varname numeric) Panel(varname numeric) ID(varname numeric) ///
        NOTIME NOPANEL LAGcutoff(string) BARTlett UNIform ACReg LAGDISTcutoff(string) HAC]
    if _rc {
        di as error "`cmd': vce(conley #, latitude(varname) longitude(varname) [options])"
        exit 198
    }
    if `"`distcutoff'"' != "" {
        if `"`dist'"' != "" {
            di as error "`cmd': vce(conley): give the cutoff once, after conley or in distcutoff()"
            exit 198
        }
        local dist `"`distcutoff'"'
    }
    capture confirm number `dist'
    if _rc | `"`dist'"' == "" {
        di as error "`cmd': vce(conley #, ...): # must be a distance cutoff in kilometers"
        exit 198
    }
    if !(`dist' > 0) {
        di as error "`cmd': vce(conley #): the distance cutoff must be positive"
        exit 198
    }
    if "`latitude'" == "" | "`longitude'" == "" {
        di as error "`cmd': vce(conley) requires latitude() and longitude()"
        exit 198
    }
    if "`bartlett'" != "" & "`uniform'" != "" {
        di as error "`cmd': vce(conley): choose one of bartlett and uniform"
        exit 198
    }
    if "`panel'" != "" & "`id'" != "" {
        di as error "`cmd': vce(conley): panel() and id() are the same option"
        exit 198
    }
    if "`id'" != "" local panel `id'
    if "`panel'" != "" & "`nopanel'" != "" {
        di as error "`cmd': vce(conley): panel() and nopanel cannot be combined"
        exit 198
    }
    foreach o in lagcutoff lagdistcutoff {
        if `"``o''"' == "" local `o' 0
        capture confirm integer number ``o''
        if _rc | !(``o'' >= 0) {
            di as error "`cmd': vce(conley): `o'() must be a nonnegative integer"
            exit 198
        }
    }
    if "`time'" != "" & "`notime'" != "" {
        di as error "`cmd': vce(conley): time() and notime cannot be combined"
        exit 198
    }
    * time and panel from tsset/xtset unless given or refused; the tsset
    * time counts periods: divided by its delta
    local tsdelta
    if "`time'" == "" & "`notime'" == "" {
        local time `_dta[_TStvar]'
        if "`time'" != "" local tsdelta `"`_dta[_TSdelta]'"'
    }
    if "`panel'" == "" & "`nopanel'" == "" local panel `_dta[_TSpanel]'
    if "`acreg'" == "" {
        foreach o in lagdistcutoff {
            if ``o'' > 0 {
                di as error "`cmd': vce(conley): `o'() needs the acreg option"
                exit 198
            }
        }
        if "`hac'" != "" {
            di as error "`cmd': vce(conley): hac needs the acreg option (the serial kernel is Bartlett already)"
            exit 198
        }
        if `lagcutoff' > 0 & ("`panel'" == "" | "`time'" == "") {
            di as error "`cmd': vce(conley): lagcutoff() needs a panel and a time variable (xtset, or panel() and time())"
            exit 198
        }
    }
    else {
        if (`lagcutoff' > 0 | `lagdistcutoff' > 0 | "`hac'" != "") & "`time'" == "" {
            di as error "`cmd': vce(conley, acreg): lagcutoff(), lagdistcutoff() and hac need a time variable"
            exit 198
        }
        if `lagcutoff' > 0 & "`panel'" == "" {
            di as error "`cmd': vce(conley, acreg): lagcutoff() needs a panel variable"
            exit 198
        }
        if "`hac'" != "" & `lagcutoff' == 0 {
            di as error "`cmd': vce(conley, acreg): hac requires lagcutoff()"
            exit 198
        }
    }
    markout `touse' `latitude' `longitude' `time' `panel'
    quietly count if `touse' & abs(`latitude') > 90
    if r(N) {
        di as error "`cmd': latitude() must be between -90 and 90 in the estimation sample"
        exit 198
    }
    scalar `prefix'conley_cutoff = `dist'
    scalar `prefix'conley_bartlett = ("`bartlett'" != "")
    scalar `prefix'conley_lag = `lagcutoff'
    scalar `prefix'conley_acreg = ("`acreg'" != "")
    scalar `prefix'conley_lagdist = `lagdistcutoff'
    scalar `prefix'conley_hac = ("`hac'" != "")
    scalar `prefix'conley_tscale = 1
    if `"`tsdelta'"' != "" {
        capture scalar `prefix'conley_tscale = `tsdelta'
        if _rc | !(scalar(`prefix'conley_tscale) > 0 & scalar(`prefix'conley_tscale) < .) {
            scalar `prefix'conley_tscale = 1
        }
    }
    scalar `prefix'conley_has_time = ("`time'" != "")
    scalar `prefix'conley_has_panel = ("`panel'" != "")
    local vars `latitude' `longitude' `time' `panel'
    return local vars `vars'
    return scalar nvars = `: word count `vars''
    return local lat `latitude'
    return local lon `longitude'
    return local time `time'
    return local panel `panel'
    return local kernel = cond("`bartlett'" != "", "bartlett", "uniform")
    return local method = cond("`acreg'" != "", "acreg", "hsiang")
    return scalar cutoff = `dist'
    return scalar lag = `lagcutoff'
    return scalar lagdist = `lagdistcutoff'
    return scalar hac = ("`hac'" != "")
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

* ctools: i.f indicators built by the plugin instead of fvrevar and fvexpand
* _ctools_fvnative <terms>, touse(varname) plugin(string) [threads(#)]
*
* terms is an independent-variable list as syntax varlist(fv ts) leaves it.
* When every term is a numeric variable or one of i.v, ib#.v, ibn.v,
* ib(first).v and ib(last).v on a numeric v without fvset base (and set
* fvbase is on), and at least one term is such a factor term, the levels of
* the factor variables on the touse rows come from one plugin pass and the
* caller's locals get
*     __fvn_ok      1 (otherwise 0, and nothing else is set)
*     __fvn_names   the names fvexpand <terms> if touse gives
*     __fvn_vars    one variable per name: the term, or its factor variable
*     __fvn_levels  one value per name: its level, or -1 for a plain term
*     __fvn_counts  one value per term: how many names it gave
* Anything else (interactions, c./time-series operators, i(numlist).v,
* ib(freq).v, noninteger or negative values, levels above 65535) leaves the
* caller on Stata's own fvrevar/fvexpand path, which also gives Stata's
* messages. At 10M rows fvrevar and fvexpand of one i.f cost about 0.2 s
* each; the plugin pass reads each factor variable once.
program define _ctools_fvnative
    version 14.1
    syntax anything(name=terms), TOUSE(varname numeric) PLUGIN(string) [THREADS(integer 0)]
    c_local __fvn_ok 0
    if "`c(fvbase)'" == "off" exit
    local kinds
    local tvars
    local fvars
    foreach t of local terms {
        if ustrregexm("`t'", "^i(b[0-9]+|bn|b\(first\)|b\(last\))?\.([A-Za-z_][A-Za-z0-9_]*)$") {
            local spec = ustrregexs(1)
            local v = ustrregexs(2)
            capture confirm numeric variable `v', exact
            if _rc exit
            if `"`: char `v'[_fv_base]'"' != "" exit
            if "`spec'" == "" | "`spec'" == "b(first)" local kind first
            else if "`spec'" == "b(last)" local kind last
            else if "`spec'" == "bn" local kind bn
            else local kind = substr("`spec'", 2, .)
            local kinds `kinds' `kind'
            local tvars `tvars' `v'
            local fvars `fvars' `v'
        }
        else {
            capture confirm numeric variable `t', exact
            if _rc exit
            local kinds `kinds' plain
            local tvars `tvars' `t'
        }
    }
    local fvars : list uniq fvars
    if "`fvars'" == "" exit
    capture program ctools_plugin, plugin using("`plugin'")
    if _rc != 0 & _rc != 110 exit
    local threadopt
    if `threads' > 0 local threadopt threads(`threads')
    local nf : word count `fvars'
    forvalues j = 1/`nf' {
        local ctools_fvl_`j'
        local ctools_fvl_ok_`j' 0
    }
    capture plugin call ctools_plugin `fvars' `touse', "fvlevels `threadopt'"
    if _rc exit
    forvalues j = 1/`nf' {
        if "`ctools_fvl_ok_`j''" != "1" exit
    }
    local names
    local vars
    local levels
    local i = 0
    foreach t of local terms {
        local ++i
        local kind : word `i' of `kinds'
        if "`kind'" == "plain" {
            local names `names' `t'
            local vars `vars' `t'
            local levels `levels' -1
            local counts `counts' 1
            continue
        }
        local v : word `i' of `tvars'
        local j : list posof "`v'" in fvars
        local all `ctools_fvl_`j''
        local nl : word count `all'
        local base
        if "`kind'" == "first" local base : word 1 of `all'
        else if "`kind'" == "last" local base : word `nl' of `all'
        * as fvexpand: a factor with one level in the sample has no base
        * (0.foreign), so the level is estimated and then omitted as
        * collinear (0o.foreign), unless ib#. names that level
        if inlist("`kind'", "first", "last") & `nl' == 1 local base
        else if "`kind'" != "bn" & !inlist("`kind'", "first", "last") {
            * ib#.v: a base that is not a level is still listed, in order
            local base = real("`kind'")
            if missing(`base') | `base' < 0 | `base' > 65535 | `base' != floor(`base') exit
            local base = strofreal(`base', "%12.0f")
            if !`: list base in all' {
                local merged
                local placed = 0
                foreach l of local all {
                    if !`placed' & `l' > `base' {
                        local merged `merged' `base'
                        local placed = 1
                    }
                    local merged `merged' `l'
                }
                if !`placed' local merged `merged' `base'
                local all `merged'
            }
        }
        local first = 1
        foreach l of local all {
            if "`kind'" == "bn" local name = cond(`first', "`l'bn.`v'", "`l'.`v'")
            else local name = cond("`l'" == "`base'", "`l'b.`v'", "`l'.`v'")
            local first = 0
            local names `names' `name'
            local vars `vars' `v'
            local levels `levels' `l'
        }
        local counts `counts' `: word count `all''
    }
    c_local __fvn_names `names'
    c_local __fvn_vars `vars'
    c_local __fvn_levels `levels'
    c_local __fvn_counts `counts'
    c_local __fvn_ok 1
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

* Absorbed effects of creghdfe and civreghdfe.
* _ctools_hdfe_absorb terms, touse(varname) cmd(name) [slopes]
*
* Each term of absorb() is a variable list (abbreviations, wildcards and
* ranges expand to one effect per variable), an i.-prefixed variable (ib#.
* and ibn. as well: the base level does not matter to an absorbed effect),
* or an interaction var1#var2 of such variables, as in reghdfe; string variables
* are allowed; a##b of categorical variables is the interaction a#b, as in
* reghdfe. Without option slopes, heterogeneous slopes (c.), newvar=
* targets and other operators are rejected. Marks out touse for missing
* values (empty strings included) and returns r(n) effects with, for
* g = 1..r(n):
*   r(name_g)   the effect as reghdfe names it: rep78, i.rep78, rep78#foreign
*   r(vars_g)   its variables
*   r(group_g)  1 when they must be numbered with _ctools_group first (a
*               string variable or an interaction), 0 when the numeric
*               variable goes to the plugin as it is
* Option slopes also accepts reghdfe's heterogeneous slopes, id#c.x (slope
* only), id##c.x (intercept and slope), id##c.(x z) and id##(c.x c.z), and
* a newvar= target before any term (with option replace it may name an
* existing variable, which the caller replaces), and returns in addition
*   r(intercept_g)  1 when the effect has an intercept, 0 for slopes only
*   r(cvars_g)      its slope variables, in order (empty without slopes)
*   r(target_g)     the newvar= target, or empty
* Option nomark skips marking when the caller has already checked these
* variables together with the model variables in marksample.
program define _ctools_hdfe_absorb, rclass
    version 14.1
    * (touse() is used only without nomark: creghdfe's nosample has no marker)
    syntax anything(name=terms id="absorb()" equalok), CMD(name) [TOUSE(varname) SLOPES REPLACE NOMARK]
    local n = 0
    * Plain terms are marked out in one pass over the data at the end
    local markvars
    * A plain varlist can use the ordinary parser in one call even when
    * slopes are allowed. Targets and operators still need the term parser.
    if "`slopes'" != "" & ustrregexm(`"`terms'"', "[.=#()]") {
        * Terms are bound by parentheses, c.(x z); a target may be written
        * with spaces around the equal sign, as reghdfe allows
        local terms = ustrregexra(`"`terms'"', "\s*=\s*", "=")
        while `"`terms'"' != "" {
            gettoken term terms : terms, bind
            local target
            if strpos(`"`term'"', "=") {
                gettoken target term : term, parse("=")
                gettoken equal term : term, parse("=")
                if "`target'" == "" | `"`term'"' == "" | strpos(`"`term'"', "=") Unsupported `cmd' `"`target'=`term'"'
                if "`replace'" != "" confirm name `target'
                else confirm new variable `target'
            }
            * a##b of categorical variables is the interaction a#b, as in reghdfe
            if strpos(`"`term'"', "##") & !strpos(`"`term'"', "c.") {
                local term : subinstr local term "##" "#", all
            }
            if strpos(`"`term'"', "c.") {
                SlopeTerm `cmd' `"`term'"'
                local ++n
                return scalar group_`n' = (`: word count `s_ivars'' > 1)
                return local name_`n' `"`s_name'"'
                return local vars_`n' `s_ivars'
                return scalar intercept_`n' = `s_intercept'
                return local cvars_`n' `s_cvars'
                return local target_`n' `target'
                if "`nomark'" == "" markout `touse' `s_ivars' `s_cvars'
                continue
            }
            local before = `n'
            PlainTerm `cmd' `"`term'"' `n'
            local n = `r_n'
            local markvars `markvars' `r_markvars'
            forvalues g = `=`before'+1'/`n' {
                return scalar group_`g' = `r_group_`g''
                return local name_`g' `r_name_`g''
                return local vars_`g' `r_vars_`g''
                return scalar intercept_`g' = 1
                return local cvars_`g'
                return local target_`g' `target'
            }
            if "`target'" != "" & `n' != `before' + 1 {
                di as error `"`cmd': absorb() target `target'= must name one absorbed effect"'
                exit 198
            }
        }
        if "`nomark'" == "" & "`markvars'" != "" markout `touse' `markvars', strok
        return scalar n = `n'
        exit
    }
    foreach term of local terms {
        * a##b of categorical variables is the interaction a#b, as in reghdfe
        if strpos(`"`term'"', "##") & !strpos(`"`term'"', "c.") {
            local term : subinstr local term "##" "#", all
        }
        if strpos(`"`term'"', "c.") | strpos(`"`term'"', "##") | strpos(`"`term'"', "=") | ///
            strpos(`"`term'"', "(") | strpos(`"`term'"', ",") {
            Unsupported `cmd' `"`term'"'
        }
        if !strpos("`term'", "#") & !strpos("`term'", ".") {
            unab expanded : `term', name(absorb())
            foreach v of local expanded {
                local ++n
                capture confirm numeric variable `v'
                return scalar group_`n' = (_rc != 0)
                return local name_`n' `v'
                return local vars_`n' `v'
                local markvars `markvars' `v'
            }
            continue
        }
        local parts : subinstr local term "#" " ", all
        local group = (`: word count `parts'' > 1)
        local name
        local vars
        foreach part of local parts {
            local prefix
            if substr("`part'", 1, 2) == "i." {
                local prefix "i."
                local part = substr("`part'", 3, .)
            }
            else if regexm("`part'", "^(ib(n|[0-9]+)[.])(.+)$") {
                local prefix = regexs(1)
                local part = regexs(3)
            }
            if "`part'" == "" | strpos("`part'", ".") Unsupported `cmd' `"`term'"'
            unab v : `part', max(1) name(absorb())
            capture confirm numeric variable `v'
            if _rc local group = 1
            local vars `vars' `v'
            if "`name'" != "" local name "`name'#"
            local name "`name'`prefix'`v'"
        }
        local ++n
        return scalar group_`n' = `group'
        return local name_`n' `name'
        return local vars_`n' `vars'
        local markvars `markvars' `vars'
    }
    if "`nomark'" == "" & "`markvars'" != "" markout `touse' `markvars', strok
    if "`slopes'" != "" {
        forvalues g = 1/`n' {
            return scalar intercept_`g' = 1
            return local cvars_`g'
            return local target_`g'
        }
    }
    else return local markvars `markvars'
    return scalar n = `n'
end

* One term without slopes (the default parser above), for the slopes mode:
* caller locals r_n and r_name_g, r_vars_g, r_group_g for the new effects
program define PlainTerm
    args cmd term n
    if strpos(`"`term'"', "##") | strpos(`"`term'"', "(") | strpos(`"`term'"', ",") {
        Unsupported `cmd' `"`term'"'
    }
    _ctools_hdfe_absorb `term', cmd(`cmd') nomark
    c_local r_markvars `r(markvars)'
    forvalues g = 1/`r(n)' {
        local ++n
        c_local r_name_`n' `r(name_`g')'
        c_local r_vars_`n' `r(vars_`g')'
        c_local r_group_`n' = r(group_`g')
    }
    c_local r_n `n'
end

* A term with heterogeneous slopes. Factor-variable syntax expands it, as
* it does for reghdfe: id##c.(x z) is i.id x z i.id#c.x i.id#c.z. Its
* indicator variables (i.) form the effect; its continuous ones (c.) are the
* slopes; it has an intercept when a term of the expansion has no c. part.
* Caller locals s_name (the term with its variables unabbreviated, as
* e(absvars) shows it), s_ivars, s_cvars and s_intercept.
program define SlopeTerm
    args cmd term
    ExpandTerm `"`term'"'
    local expanded `r_expanded'
    local ivars
    local cvars
    local intercept = 0
    foreach factor of local expanded {
        if !strpos("`factor'", ".") continue
        local parts : subinstr local factor "#" " ", all
        local has_c = 0
        foreach part of local parts {
            local v
            if inlist(substr("`part'", 1, 2), "c.", "i.") local v = substr("`part'", 3, .)
            else if regexm("`part'", "^ib(n|[0-9]+)[.](.+)$") local v = regexs(2)
            if "`v'" == "" | strpos("`v'", ".") Unsupported `cmd' `"`term'"'
            if substr("`part'", 1, 2) == "c." {
                local cvars `cvars' `v'
                local has_c = 1
            }
            else local ivars `ivars' `v'
        }
        if !`has_c' local intercept = 1
    }
    local ivars : list uniq ivars
    local unique : list uniq cvars
    if "`ivars'" == "" | "`cvars'" == "" Unsupported `cmd' `"`term'"'
    if !`: list unique == cvars' {
        di as error `"`cmd': absorb() term `term' repeats a slope variable"'
        exit 198
    }
    c_local s_ivars `ivars'
    c_local s_cvars `cvars'
    c_local s_intercept `intercept'
    c_local s_name `"`r_name'"'
end

* The expansion of a slope term by factor-variable syntax (r_expanded) and
* the term itself with every variable name unabbreviated (r_name)
program define ExpandTerm
    args term
    local rest `"`term'"'
    local name
    while `"`rest'"' != "" {
        gettoken token rest : rest, parse(" #.()")
        local next = substr(`"`rest'"', 1, 1)
        if inlist(`"`token'"', "#", ".", "(", ")") | "`next'" == "." local name `"`name'`token'"'
        else {
            unab vars : `token', name(absorb())
            local name `"`name'`vars'"'
        }
        if "`next'" == " " local name `"`name' "'
    }
    local 0 `"`name'"'
    syntax varlist(numeric fv)
    c_local r_expanded `varlist'
    c_local r_name `"`name'"'
end

program define Unsupported
    args cmd term
    di as error `"`cmd': absorb() term `term' is not supported"'
    di as error "specify variables, i.var, or interactions such as var1#var2"
    exit 198
end

* Bootstrap options and Stata-RNG draws of the HDFE estimators.
* Design: docs/development/REGRESSION.md, "Bootstrap for the HDFE estimators".
*
* _ctools_hdfe_boot parse, spec(string) [fe]
*     spec is the text of vce() or fevce(): bootstrap[, bootopts]. Returns
*     r(kind) = bootstrap, or empty when spec is not a bootstrap, and
*     r(reps) r(seed) r(cluster) r(strata) r(mse) r(level) r(dots)
*     r(saving) r(draws) r(bsdraws) r(designopts) (1 when any of reps(),
*     seed(), cluster(), strata() or draws() was given), r(given) (which of
*     level, mse and dots, for dots() or nodots, were given). With fe, also the
*     fixed-effect options r(sestub) r(ci) r(nreps) r(dse); without it they
*     are errors. saving(filename [, replace double every(#)]) is checked as
*     bootstrap checks it and returned split: r(save_file) r(save_double)
*     r(save_every) r(save_replace). The hidden _bsdraws(varlist) takes one
*     multiplicity variable per replicate in place of the draws; r(draws)
*     is then supplied.
*
* _ctools_hdfe_boot run, cmd(name) reps(#) draws(fast|stata|supplied)
*     dots(#) kb(#) [seed(string) threads(string) targets(string)
*     bsdraws(varlist) savefile(string) every(#) strataobs]
*     The replicates of the fit cmd's plugin retained, in chunks of about
*     50 (dots and Break between chunks; a multiple of the replicates the
*     plugin runs at once, scalar __cmd_bs_par, so that no thread idles at
*     a chunk's end): plugin call "cmd threads boot_chunk ... targets".
*     draws(stata) draws bsample's uniforms with Stata's generator for the
*     scalar __cmd_bs_U units and the plugin maps them as bsample does;
*     draws(fast) takes a master seed from Stata's generator;
*     draws(supplied) passes the
*     bsdraws() variables. With savefile(), the kb coefficients of each
*     replicate are posted to that file (variables _r1 ... _rkb, double),
*     for savefinish. Returns r(rngstate), the random-number state before
*     the first draw.
*
* _ctools_hdfe_boot savefinish, tmp(file) file(filename) map(matrix)
*     [double replace command() seed() n(#) cluster() nclust(#) strata()
*     nstrata(#) cmdname(name)]
*     After e(b) is posted: the replicates in tmp written to file as
*     bootstrap's saving() writes them (one variable per e(b) term, named
*     and labeled as bootstrap names and labels them, and its
*     characteristics, so that bstat reads the file). map is 1 x colsof(e(b)):
*     the replicate column of each term, or 0 for a term fixed at zero
*     (omitted and base levels). Floats unless double.
*
* _ctools_hdfe_boot level, cmd(name) bslevel(#) bsgiven(0|1) [diopts(string)
*     cmdlevel(string) cmdopts(string)]
*     The level of vce(bootstrap)'s results when the command's own level()
*     can also be given (in cmdopts(), the options before _get_diopts saw
*     them, or as cmdlevel()), as Stata's bootstrap treats them: the command's level()
*     sets the bootstrap's unless vce(bootstrap, level()) gave another, an
*     error (r(198)). Returns r(level) (bslevel when the command gave none)
*     and r(diopts), diopts with level(r(level)), so that the table at
*     estimation shows the bootstrap's intervals (a replay shows c(level)).
*     cmdlevel() is checked as level() is checked.
*
* _ctools_hdfe_boot seed [, seed(string) fast]
*     Runs set seed when seed() is given and returns r(rngstate), the
*     random-number state before any draw (posted as e(rngstate)). With
*     fast, also takes the draws(fast) master seed from Stata's generator
*     as two exact 31-bit halves, r(seedhi) and r(seedlo), as cbsample does.
*
* _ctools_hdfe_boot uniforms, units(#) reps(#) generate(stub) [strataobs(cmd)]
*     For draws(stata): the uniforms bsample takes, in its order, for reps
*     successive replicates of a frame of units units: per replicate, units
*     uniforms for the draws, then units for the tie-breaks. With
*     strataobs (observations resampled within strata), bsample as the
*     bootstrap prefix calls it (without weight()) then takes units more
*     that do not change the sample when expand added rows, that is when a
*     stratum drew one of its units twice: its by strata: check then fails
*     on the expanded data, which expand left unsorted, and it redraws an
*     order (StrSRSWR). They are taken and discarded. The strata that can
*     draw a unit twice are those the plugin of cmd saved at retain
*     (scalars __cmd_bs_dupK, __cmd_bs_dupo#, __cmd_bs_dupn#; dupK missing:
*     so many that a replicate without a repeated draw has probability
*     below 2^-64, and the extras are always taken). Packed in that
*     order into double variables stub1, stub2, ... (value q, 0-based, in
*     variable floor(q / _N) + 1, observation mod(q, _N) + 1), as few as hold
*     the 2 * reps * units values; variables left by an earlier call are
*     reused. Returns r(varlist), the variables of this call's values. The
*     plugin applies bsample's mapping to them.
*
* _ctools_hdfe_boot strata, touse(varname) strata(varlist) cmd(name)
*     [model(varlist)]
*     vce(bootstrap, strata()): takes the rows with a missing stratum out of
*     touse, so that fit and replicates use the same rows (the bootstrap
*     prefix leaves them out of the replicates alone), and says how many
*     there were, not counting those with a missing model() variable.
*
* _ctools_hdfe_boot complete, touse(varname) complete(varname) vars(names)
*     cmd(name)
*     r(459) when an observation of the final sample touse is not in
*     complete, the rows with values of the resampling variables vars: the
*     replicates would come from another sample than the fit.
*
* _ctools_hdfe_boot wildparse, spec(string)
*     spec is the text of wildbootstrap() (its options, or empty). Returns
*     r(reps) (default 999) r(seed) r(weighttype) r(null) r(coefs) r(ptype)
*     r(ptype_code) (0 symmetric, 1 equaltail, 2 lower, 3 upper)
*     r(enumerate) r(fedgp) (full or partialled) r(ci) r(noci) r(level)
*     r(bootcluster) r(dots) r(projected) (hidden _projected: the projected
*     path even for nested effects, for validation).
*
* _ctools_hdfe_boot wilddraw, clusters(#) reps(#) type(name) [noenumerate]
*     The wild bootstrap's weights for clusters bootstrap clusters (in
*     sorted order) and reps replicates, drawn from Stata's generator
*     exactly as boottest draws them: one clusters x (reps + 1) matrix (two
*     for webb) whose first column is discarded, so that the same seed gives
*     boottest's replicates. type is rademacher, mammen, webb, normal or
*     gamma; the weights have mean 0 and variance 1. With rademacher and
*     2^clusters <= reps (boottest's rule), all 2^clusters sign vectors are
*     used instead and nothing is drawn (unless noenumerate); the plugin
*     generates them. Returns r(enumerate) and r(reps) (2^clusters when
*     enumerating). The draws are kept in Mata (_ctools_wild_v) until
*     wildclear.
*
* _ctools_hdfe_boot wildweights, first(#) count(#) generate(stub)
*     Replicates first .. first + count - 1 (1-based) of the last wilddraw,
*     replicate after replicate (clusters values each), packed into double
*     variables stub1, stub2, ... as uniforms packs its values, and returned
*     in r(varlist).
*
* _ctools_hdfe_boot wildclear
*     Drops the draws.

program define _ctools_hdfe_boot, rclass
    version 14.1
    gettoken sub 0 : 0, parse(" ,")
    if "`sub'" == "parse" Parse `0'
    else if "`sub'" == "seed" Seed `0'
    else if "`sub'" == "uniforms" Uniforms `0'
    else if "`sub'" == "wildparse" WildParse `0'
    else if "`sub'" == "wilddraw" WildDraw `0'
    else if "`sub'" == "wildweights" WildWeights `0'
    else if "`sub'" == "wildclear" WildClear `0'
    else if "`sub'" == "run" Run `0'
    else if "`sub'" == "savefinish" SaveFinish `0'
    else if "`sub'" == "level" BootLevel `0'
    else if "`sub'" == "strata" BootStrata `0'
    else if "`sub'" == "complete" BootComplete `0'
    else {
        di as error "_ctools_hdfe_boot: unknown subcommand `sub'"
        exit 198
    }
    return add
end

program define BootStrata
    version 14.1
    syntax, TOUSE(varname) STRATA(varlist) CMD(name) [MODEL(varlist)]
    tempvar kept lost
    quietly generate byte `kept' = `touse'
    markout `kept' `strata', strok
    quietly generate byte `lost' = `touse' & !`kept'
    if "`model'" != "" markout `lost' `model'
    quietly count if `lost'
    if r(N) {
        di as text "note: " as result r(N) as text " observation" cond(r(N) == 1, "", "s") ///
            " with missing values in `strata' left out of the sample"
    }
    quietly replace `touse' = `kept'
end

program define BootComplete
    version 14.1
    syntax, TOUSE(varname) COMPLETE(varname) VARS(string) CMD(name)
    capture assert `complete' if `touse', fast
    if _rc == 9 {
        di as error "`cmd': missing values in `vars' not allowed: the bootstrap would resample other observations than the fit uses"
        exit 459
    }
    else if _rc exit _rc
end

program define Parse, rclass
    syntax, [SPEC(string) FE]
    gettoken word rest : spec, parse(" ,")
    _ctools_vce kind unused : `word'
    if "`kind'" != "bootstrap" {
        return local kind `kind'
        exit
    }
    local rest = strtrim(`"`rest'"')
    if `"`rest'"' != "" {
        gettoken comma rest : rest, parse(",")
        if "`comma'" != "," {
            di as error `"bootstrap options must follow a comma: `spec'"'
            exit 198
        }
    }
    local 0 `", `rest'"'
    local feopts
    if "`fe'" != "" local feopts SEstub(name) CI NREPS DSE(name)
    syntax [, Reps(integer -1) SEED(string) CLuster(string) STRata(varlist) MSE ///
        Level(string) NODOTS DOTS(integer -1) SAVing(string asis) DRAWs(string) ///
        _BSDRAWS(varlist numeric) `feopts']
    * level() checked as cilevel checks it, and remembered as given
    local given
    if `"`level'"' != "" {
        local given level
        local 0 `", level(`level')"'
        syntax [, Level(cilevel)]
    }
    else local level = c(level)
    if "`mse'" != "" local given `given' mse
    if "`nodots'" != "" | `dots' != -1 local given `given' dots

    local designopts = (`reps' != -1 | `"`seed'"' != "" | `"`cluster'"' != "" | ///
        "`strata'" != "" | "`draws'" != "")
    if `reps' == -1 local reps 50
    if `reps' < 2 {
        di as error "bootstrap option reps() requires an integer greater than 1"
        exit 198
    }
    if `"`seed'"' != "" {
        * Validate as set seed would, without changing the state yet
        capture confirm integer number `seed'
        if _rc & substr(`"`seed'"', 1, 1) != "X" {
            di as error `"bootstrap option seed(`seed') invalid"'
            exit 198
        }
    }
    if `: word count `cluster'' > 1 {
        di as error "bootstrap option cluster() takes one term: one resampling dimension"
        exit 198
    }
    local draws = lower(strtrim("`draws'"))
    if "`_bsdraws'" != "" {
        if "`draws'" != "" {
            di as error "bootstrap options draws() and _bsdraws() may not be combined"
            exit 198
        }
        if `: word count `_bsdraws'' != `reps' {
            di as error "bootstrap option _bsdraws() takes one variable per replicate (reps(`reps'))"
            exit 198
        }
        local draws supplied
    }
    * draws(stata), bsample's draws, by default: the
    * results reproduce bootstrap ...: cmd for the same seed
    if "`draws'" == "" local draws stata
    if !inlist("`draws'", "fast", "stata", "supplied") {
        di as error "bootstrap option draws() must be fast or stata"
        exit 198
    }
    if `"`saving'"' != "" {
        _prefix_saving `saving'
        return local save_file `"`s(filename)'"'
        return local save_double `s(double)'
        return local save_every = cond(`"`s(every)'"' != "", substr(`"`s(every)'"', 7, strlen(`"`s(every)'"') - 7), "")
        return local save_replace `s(replace)'
    }
    if "`nodots'" != "" & `dots' != -1 {
        di as error "bootstrap options nodots and dots() may not be combined"
        exit 198
    }
    if `dots' == -1 local dots = cond("`nodots'" != "", 0, 1)
    if `dots' < 0 {
        di as error "bootstrap option dots() requires a nonnegative integer"
        exit 198
    }

    return local kind bootstrap
    return scalar reps = `reps'
    return scalar designopts = `designopts'
    return local seed `"`seed'"'
    return local cluster `"`cluster'"'
    return local strata `"`strata'"'
    return scalar mse = ("`mse'" != "")
    return scalar level = `level'
    return scalar dots = `dots'
    return local given `given'
    return local saving `"`saving'"'
    return local draws `draws'
    return local bsdraws `_bsdraws'
    if "`fe'" != "" {
        return local sestub `sestub'
        return scalar ci = ("`ci'" != "")
        return scalar nreps = ("`nreps'" != "")
        return local dse `dse'
    }
end

program define Run, rclass
    syntax, CMD(name) REPS(integer) DRAWS(name) DOTS(integer) KB(integer) ///
        [SEED(string) THREADS(string) TARGETS(string) BSDRAWS(varlist numeric) ///
        SAVEFILE(string) EVERY(string) STRATAOBS]
    local fast = cond("`draws'" == "fast", "fast", "")
    Seed, seed(`"`seed'"') `fast'
    local rngstate `"`r(rngstate)'"'
    local how
    if "`draws'" == "fast" local how " seedhi=`r(seedhi)' seedlo=`r(seedlo)'"
    else if "`draws'" == "stata" local how " stata"
    else if "`draws'" == "supplied" {
        local how " supplied"
        if `: word count `bsdraws'' != `reps' {
            di as error "`cmd': _bsdraws() takes one variable per replicate"
            exit 198
        }
    }
    local U = scalar(__`cmd'_bs_U)
    local par = scalar(__`cmd'_bs_par)
    if missing(`par') | `par' < 1 local par 1
    local chunk = min(`par' * ceil(50 / `par'), 400)
    if "`draws'" == "stata" {
        * At most about 1000 variables of uniforms per chunk (2 U values per
        * replicate; U exceeds _N when fweighted rows stand for more
        * observations), and about 2^26 values (512 MB) unless one replicate
        * needs more
        local vmax = min(1000, c(maxvar) - c(k) - 10)
        local nmax = floor(`vmax' * _N / (2 * `U'))
        if `nmax' >= 1 local nmax = min(`nmax', max(1, floor(2^26 / (2 * `U'))))
        if `nmax' < 1 {
            di as error "`cmd': draws(stata) needs " ceil(2 * `U' / _N) " variables of uniforms " ///
                "for one replicate (the frequency weights stand for `U' observations); use draws(fast)"
            exit 900
        }
        local chunk = min(`chunk', `nmax')
    }
    local rows
    if `"`savefile'"' != "" {
        local chunk = min(`chunk', c(matsize))
        local rows " rows"
        tempname post
        local vars
        forvalues k = 1/`kb' {
            local vars `vars' _r`k'
        }
        local everyopt
        if "`every'" != "" local everyopt every(`every')
        postfile `post' `vars' using `"`savefile'"', double `everyopt'
    }
    * The plugin, as this file sees it (a plugin program is local to the
    * ado-file that defines it; the library and its retained fit are shared)
    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if `dots' _dots 0, title(Bootstrap replications) reps(`reps')
    * draws(stata): each chunk's uniforms, packed into variables reused
    * across chunks
    * Own every scratch variable individually; tempvars also clean up on Break.
    local uniform_vars
    local first 0
    * Any failure or Break between chunks (the uniforms, post, _dots) leaves
    * neither the uniform variables nor the rows matrix behind
    capture noisily {
        if "`draws'" == "stata" {
            forvalues j = 1/`=ceil(2 * `chunk' * `U' / _N)' {
                tempvar uniform
                quietly generate double `uniform' = .
                local uniform_vars `uniform_vars' `uniform'
            }
        }
        while `first' < `reps' {
            local n = min(`chunk', `reps' - `first')
            matrix __`cmd'_bs_status = J(1, `n', .)
            if "`rows'" != "" matrix __`cmd'_bs_rows = J(`n', `kb', .)
            local vars
            if "`draws'" == "stata" {
                Uniforms, units(`U') reps(`n') variables(`uniform_vars') ///
                    `=cond("`strataobs'" != "", "strataobs(`cmd')", "")'
                local vars `r(varlist)'
            }
            else if "`draws'" == "supplied" {
                forvalues r = `=`first' + 1'/`=`first' + `n'' {
                    local vars `vars' `: word `r' of `bsdraws''
                }
            }
            capture noisily plugin call ctools_plugin `vars', ///
                "`cmd' `threads' boot_chunk first=`first' count=`n' total=`reps'`how'`targets'`rows'"
            local rc = _rc
            if !`rc' & "`rows'" != "" {
                forvalues r = 1/`n' {
                    local exp
                    forvalues k = 1/`kb' {
                        local exp `exp' (__`cmd'_bs_rows[`r', `k'])
                    }
                    post `post' `exp'
                }
            }
            if `rc' {
                if "`uniform_vars'" != "" capture drop `uniform_vars'
                capture matrix drop __`cmd'_bs_rows
                exit `rc'
            }
            if `dots' {
                forvalues r = 1/`n' {
                    _dots `=`first' + `r'' `=(__`cmd'_bs_status[1, `r'] != 0)'
                }
            }
            local first = `first' + `n'
        }
    }
    local rc = _rc
    if `rc' {
        capture drop `uniform_vars'
        capture matrix drop __`cmd'_bs_rows
        if "`rows'" != "" capture postclose `post'
        exit `rc'
    }
    if "`uniform_vars'" != "" capture drop `uniform_vars'
    if "`rows'" != "" {
        postclose `post'
        capture matrix drop __`cmd'_bs_rows
    }
    if `dots' di as text ""
    return local rngstate `"`rngstate'"'
end

program define SaveFinish
    syntax, TMP(string) FILE(string) MAP(name) [DOUBLE REPLACE COMMAND(string) ///
        SEED(string) N(string) CLUSTER(string) NCLUST(string) STRATA(string) ///
        NSTRATA(string) CMDNAME(name)]
    tempname b
    matrix `b' = e(b)
    local K = colsof(`b')
    if colsof(`map') != `K' {
        di as error "_ctools_hdfe_boot savefinish: map() does not match e(b)"
        exit 198
    }
    local colnames : colnames `b'
    * Variable names as bootstrap gives them (_prefix_expand): _b_name, or
    * _bs_# where that is not a valid name
    local names
    forvalues j = 1/`K' {
        local na : word `j' of `colnames'
        if bsubstr("`na'", 1, 1) != "_" local na _`na'
        local id _b`na'
        if `: list id in names' local id `id'`j'
        capture confirm name `id'
        if _rc local id _bs_`j'
        local names `names' `id'
    }
    local type = cond("`double'" != "", "double", "float")
    preserve
    quietly use `"`tmp'"', clear
    forvalues j = 1/`K' {
        local id : word `j' of `names'
        local src = `map'[1, `j']
        * A replicate that failed is missing in every term; the others hold
        * zero for the terms fixed at zero
        if `src' > 0 quietly generate `type' `id' = _r`src'
        else quietly generate `type' `id' = cond(missing(_r1), ., 0)
    }
    keep `names'
    order `names'
    label data `"bootstrap: `cmdname'"'
    char _dta[command] `"`command'"'
    char _dta[seed] `"`seed'"'
    if "`nclust'" != "" char _dta[N_cluster] `nclust'
    if "`cluster'" != "" char _dta[cluster] `cluster'
    if "`strata'" != "" char _dta[strata] `strata'
    if "`nstrata'" != "" char _dta[N_strata] `nstrata'
    char _dta[N] `n'
    char _dta[bs_version] 3
    char _dta[k_eq] 1
    char _dta[k_extra] 0
    forvalues j = 1/`K' {
        local id : word `j' of `names'
        local na : word `j' of `colnames'
        char `id'[observed] `=`b'[1, `j']'
        label variable `id' `"`=usubstr("_b[`na']", 1, 80)'"'
        char `id'[expression] `"_b[`na']"'
        char `id'[coleq] _
        char `id'[colname] `na'
        char `id'[is_eexp] 1
    }
    if "`replace'" != "" quietly save `"`file'"', replace
    else quietly save `"`file'"'
    restore
end

program define BootLevel, rclass
    syntax, CMD(name) BSLEVEL(real) BSGIVEN(integer) [DIOPTS(string) CMDLEVEL(string) CMDOPTS(string asis)]
    if `"`cmdopts'"' != "" {
        * _get_diopts drops a level() equal to c(level), so diopts lacks it
        local 0 `", `cmdopts'"'
        syntax [, Level(string) *]
        local cmdlevel `"`level'"'
    }
    local 0 `", `diopts'"'
    syntax [, Level(string) *]
    if `"`cmdlevel'"' == "" local cmdlevel `"`level'"'
    local rest `"`options'"'
    local lev `bslevel'
    if `"`cmdlevel'"' != "" {
        local 0 `", level(`cmdlevel')"'
        syntax [, Level(cilevel)]
        if `bsgiven' & `level' != `bslevel' {
            di as error "option level() of vce(bootstrap) conflicts with option level() of `cmd'"
            exit 198
        }
        local lev `level'
    }
    return scalar level = `lev'
    return local diopts `"`rest' level(`lev')"'
end

program define Seed, rclass
    syntax [, SEED(string) FAST]
    if `"`seed'"' != "" set seed `seed'
    return local rngstate `"`c(rngstate)'"'
    if "`fast'" != "" {
        return local seedhi = string(floor(runiform() * 2147483647), "%10.0f")
        return local seedlo = string(floor(runiform() * 2147483647), "%10.0f")
    }
end

program define Uniforms, rclass
    syntax, UNITS(integer) REPS(integer) [GENerate(name) VARIABLES(varlist numeric) STRATAOBS(name)]
    if `units' < 1 | `reps' < 1 {
        di as error "_ctools_hdfe_boot uniforms: units() and reps() must be positive"
        exit 198
    }
    Packed `generate' `=2 * `reps' * `units'', variables(`variables')
    local vars `r(varlist)'
    * Stata's sequence: per replicate the draws, then the tie-breaks, then
    * within strata the uniforms bsample takes when a unit was drawn twice
    mata: _ctools_boot_uniforms("`vars'", `units', `reps', "`strataobs'")
    return local varlist `vars'
end

* Double variables stub1 ... stubV holding n packed values (V = ceil(n /
* _N)): those that exist already are reused, the others created. Returns
* r(varlist).
program define Packed, rclass
    syntax [anything], [VARIABLES(varlist numeric)]
    if "`variables'" != "" {
        local n `anything'
        local V = ceil(`n' / _N)
        if `: word count `variables'' < `V' exit 198
        local vars
        forvalues v = 1/`V' {
            local vars `vars' `: word `v' of `variables''
        }
    }
    else {
        gettoken stub n : anything
        if "`stub'" == "" | "`n'" == "" exit 198
        local V = ceil(`n' / _N)
        local vars
        forvalues v = 1/`V' {
            capture confirm variable `stub'`v', exact
            if _rc quietly generate double `stub'`v' = .
            local vars `vars' `stub'`v'
        }
    }
    return local varlist `vars'
end

program define WildParse, rclass
    syntax, [SPEC(string)]
    * noci and ci are both options, which syntax cannot declare as a pair:
    * noci is taken out of the options as a word, after coefs() and
    * bootcluster(), whose variable names could include one called noci
    local 0 `", `spec'"'
    syntax [, COEFs(string) BOOTCLuster(string) *]
    local noci : subinstr local options "noci" "", word count(local n_noci)
    local 0 `", `noci'"'
    local noci = cond(`n_noci', "noci", "")
    syntax [, Reps(integer 999) SEED(string) WEIGHTtype(string) NONULL ///
        Ptype(string) NOENUMerate FEDGP(string) CI Level(cilevel) ///
        NODOTS DOTS(integer -1) _PROJected]
    if `reps' < 1 {
        di as error "wildbootstrap option reps() requires a positive integer"
        exit 198
    }
    if `"`seed'"' != "" {
        capture confirm integer number `seed'
        if _rc & substr(`"`seed'"', 1, 1) != "X" {
            di as error `"wildbootstrap option seed(`seed') invalid"'
            exit 198
        }
    }
    local type = lower(strtrim("`weighttype'"))
    if "`type'" == "" local type rademacher
    local found
    foreach t in rademacher mammen webb normal gamma {
        if strlen("`type'") >= 3 & "`type'" == substr("`t'", 1, strlen("`type'")) local found `t'
    }
    if "`found'" == "" {
        di as error "wildbootstrap option weighttype() must be rademacher, mammen, webb, normal or gamma"
        exit 198
    }
    local ptype = lower(strtrim("`ptype'"))
    if "`ptype'" == "" local ptype symmetric
    local code = cond("`ptype'" == "symmetric", 0, cond("`ptype'" == "equaltail", 1, ///
        cond("`ptype'" == "lower", 2, cond("`ptype'" == "upper", 3, .))))
    if `code' == . {
        di as error "wildbootstrap option ptype() must be symmetric, equaltail, lower or upper"
        exit 198
    }
    local fedgp = lower(strtrim("`fedgp'"))
    if "`fedgp'" == "" local fedgp full
    if "`fedgp'" == substr("partialled", 1, max(4, strlen("`fedgp'"))) local fedgp partialled
    if !inlist("`fedgp'", "full", "partialled") {
        di as error "wildbootstrap option fedgp() must be full or partialled"
        exit 198
    }
    if "`ci'" != "" & "`noci'" != "" {
        di as error "wildbootstrap options ci and noci may not be combined"
        exit 198
    }
    if `: word count `bootcluster'' > 1 {
        di as error "wildbootstrap option bootcluster() takes one term: one clustering dimension"
        exit 198
    }
    if "`nodots'" != "" & `dots' != -1 {
        di as error "wildbootstrap options nodots and dots() may not be combined"
        exit 198
    }
    if `dots' == -1 local dots = cond("`nodots'" != "", 0, 1)
    return scalar reps = `reps'
    return local seed `"`seed'"'
    return local weighttype `found'
    return scalar null = ("`nonull'" == "")
    return local coefs `"`coefs'"'
    return local ptype `ptype'
    return scalar ptype_code = `code'
    return scalar enumerate = ("`noenumerate'" == "")
    return local fedgp `fedgp'
    return scalar ci = ("`ci'" != "")
    return scalar noci = ("`noci'" != "")
    return scalar level = `level'
    return local bootcluster `"`bootcluster'"'
    return scalar dots = `dots'
    return scalar projected = ("`_projected'" != "")
end

program define WildDraw, rclass
    syntax, CLusters(integer) REPS(integer) TYPE(name) [NOENUMerate]
    local type = lower("`type'")
    if !inlist("`type'", "rademacher", "mammen", "webb", "normal", "gamma") {
        di as error "wild bootstrap weight type `type' not allowed: rademacher, mammen, webb, normal or gamma"
        exit 198
    }
    if `clusters' < 1 | `reps' < 1 {
        di as error "_ctools_hdfe_boot wilddraw: clusters() and reps() must be positive"
        exit 198
    }
    capture mata: mata drop _ctools_wild_v
    * boottest: enumerate when clusters * ln(2) < ln(reps) + 1e-6
    * (at most 30 clusters: the plugin enumerates up to 2^30 vectors)
    if "`type'" == "rademacher" & "`noenumerate'" == "" & `clusters' <= 30 & ///
        `clusters' * ln(2) < ln(`reps') + 1e-6 {
        return scalar enumerate = 1
        return scalar reps = 2^`clusters'
        exit
    }
    local C `clusters'
    local B1 = `reps' + 1
    * boottest's MakeWildWeights for its WRE (unit-variance) weights, m = 1
    if "`type'" == "rademacher" {
        mata: _ctools_wild_v = (runiform(`C', `B1') :< .5) * -2 :+ 1
    }
    else if "`type'" == "webb" {
        mata: _ctools_wild_v = sqrt(2 * ceil(runiform(`C', `B1') * 3)) :* ((runiform(`C', `B1') :>= .5) :- .5)
    }
    else if "`type'" == "mammen" {
        mata: _ctools_wild_v = (rdiscrete(`C', `B1', 1.727c9716ffb76X-001 \ 1.1b06d1d200914X-002) :- 1.5) * 1.1e3779b97f4a8X+001 :+ .5
    }
    else if "`type'" == "normal" {
        mata: _ctools_wild_v = rnormal(`C', `B1', 0, 1)
    }
    else {
        mata: _ctools_wild_v = rgamma(`C', `B1', 4, .5) :- 2
    }
    mata: _ctools_wild_v = _ctools_wild_v[|1, 2 \ ., .|]
    return scalar enumerate = 0
    return scalar reps = `reps'
end

program define WildWeights, rclass
    syntax, FIRST(integer) COUNT(integer) [GENerate(name) VARIABLES(varlist numeric)]
    capture mata: st_local("C", strofreal(rows(_ctools_wild_v)))
    if _rc {
        di as error "_ctools_hdfe_boot wildweights: no draws (wilddraw first)"
        exit 198
    }
    mata: st_local("B", strofreal(cols(_ctools_wild_v)))
    if `first' < 1 | `count' < 1 | `first' + `count' - 1 > `B' {
        di as error "_ctools_hdfe_boot wildweights: replicates `first' to `=`first'+`count'-1' out of range 1 to `B'"
        exit 198
    }
    if `C' > _N {
        di as error "_ctools_hdfe_boot wildweights: more clusters than observations"
        exit 198
    }
    Packed `generate' `=`count' * `C'', variables(`variables')
    local vars `r(varlist)'
    mata: _ctools_boot_wildweights("`vars'", `first', `count')
    return local varlist `vars'
end

program define WildClear
    syntax
    capture mata: mata drop _ctools_wild_v
end

* All three estimators carry these same Mata functions. Loading another
* estimator in this session must allow them to be defined again.
capture mata: mata drop _ctools_boot_uniforms()
capture mata: mata drop _ctools_boot_wildweights()
capture mata: mata drop _ctools_boot_store()
mata:
/* Store x at the 0-based packed position q0 of the supplied variable list
 * (value q in variable floor(q / N) + 1, observation mod(q, N) + 1) */
void _ctools_boot_store(string scalar stub, real scalar q0, real colvector x)
{
    real scalar N, q, done, v, o, take
    string rowvector names

    names = tokens(stub)

    N = st_nobs()
    q = q0
    done = 0
    while (done < rows(x)) {
        v = floor(q / N) + 1
        o = mod(q, N) + 1
        take = min((rows(x) - done, N - o + 1))
        st_store((o, o + take - 1), names[v], x[|done + 1 \ done + take|])
        done = done + take
        q = q + take
    }
}

/* bsample's uniforms for reps replicates of units units, in Stata's order.
 * With cmd (observations resampled within strata), the units more the
 * prefix's bsample takes when a stratum drew a unit twice are drawn and
 * discarded: the strata are those the plugin of cmd saved (dupK of them;
 * missing: always) */
void _ctools_boot_uniforms(string scalar stub, real scalar units, real scalar reps,
    string scalar cmd)
{
    real scalar r, K, j, o, n, dup
    real colvector u, d, skip
    real rowvector off, size

    K = 0
    if (cmd != "") {
        K = st_numscalar("__" + cmd + "_bs_dupK")
        if (rows(K) == 0) K = .
        if (K < .) {
            off = J(1, K, .)
            size = J(1, K, .)
            for (j = 1; j <= K; j++) {
                off[j] = st_numscalar("__" + cmd + "_bs_dupo" + strofreal(j))
                size[j] = st_numscalar("__" + cmd + "_bs_dupn" + strofreal(j))
            }
        }
    }
    for (r = 0; r < reps; r++) {
        u = runiform(units, 1)
        _ctools_boot_store(stub, 2 * r * units, u)
        _ctools_boot_store(stub, (2 * r + 1) * units, runiform(units, 1))
        if (cmd == "") continue
        /* bsample's draw within a stratum of n: int(uniform() * _N + 1) */
        dup = (K == .)
        for (j = 1; j <= K & !dup; j++) {
            o = off[j]
            n = size[j]
            d = sort(floor(u[|o + 1 \ o + n|] :* n :+ 1), 1)
            dup = any(d[|2 \ n|] :== d[|1 \ n - 1|])
        }
        if (dup) skip = runiform(units, 1)
    }
}

/* Columns first .. first + count - 1 of _ctools_wild_v, one after another */
void _ctools_boot_wildweights(string scalar stub, real scalar first, real scalar count)
{
    external real matrix _ctools_wild_v
    real scalar C, j

    C = rows(_ctools_wild_v)
    for (j = 0; j < count; j++) {
        _ctools_boot_store(stub, j * C, _ctools_wild_v[., first + j])
    }
}
end

* dofadjustments() of the HDFE estimators.
* _ctools_hdfe_dof [, all none firstpair pairwise clusters continuous]
*
* all (the default), none, or any of firstpair|pairwise, clusters and
* continuous, with reghdfe's abbreviations and exclusions; all stands for
* pairwise clusters continuous. Returns
*   s(flags)     pairwise = 1, firstpair = 2, clusters = 4, continuous = 8
*   s(methods)   the selected adjustments in that order, as e(dofmethod)
*   s(type)      0 = all, 1 = none, 2 = firstpair, 3 = pairwise
*   s(clusters)  1 when the cluster-nesting adjustment applies
program define _ctools_hdfe_dof, sclass
    version 14.1
    syntax [, ALL NONE FIRSTpair PAIRwise CLusters CONTinuous]
    if "`none'`firstpair'`pairwise'`clusters'`continuous'" == "" local all all
    opts_exclusive "`all' `none' `firstpair' `pairwise'" dofadjustments
    opts_exclusive "`all' `none' `clusters'" dofadjustments
    opts_exclusive "`all' `none' `continuous'" dofadjustments
    if "`all'" != "" {
        local pairwise pairwise
        local clusters clusters
        local continuous continuous
    }
    sreturn local flags = ("`pairwise'" != "") + 2 * ("`firstpair'" != "") + ///
        4 * ("`clusters'" != "") + 8 * ("`continuous'" != "")
    sreturn local methods `pairwise' `firstpair' `clusters' `continuous'
    sreturn local type = cond("`all'" != "", 0, cond("`firstpair'" != "", 2, cond("`pairwise'" != "", 3, 1)))
    sreturn local clusters = "`all'`clusters'" != ""
end

* Native sample preparation before factor expansion or weight staging
program define _ctools_hdfe_screen
    version 14.1
    gettoken action 0 : 0
    if "`action'" == "plan" {
        syntax anything(name=model)
        * list strips factor operators without choosing levels or rejecting
        * invalid categories on observations that will be excluded later.
        * Keep time-series operators on the original marksample path. Remove
        * parentheses first so ib(first), ib(last), ib(freq) remain eligible.
        local ops = ustrregexra(`" `model'"', "\([^)]*\)", "")
        local ok = !regexm(`"`ops'"', "[ #][^ .#]*[LlFfDdSs][^ .#]*[.]")
        local inputs
        if `ok' {
            tempname rhold
            _return hold `rhold'
            capture fvrevar `model', list
            local ok = (_rc == 0)
            if `ok' {
                local inputs `r(varlist)'
                capture confirm numeric variable `inputs'
                local ok = (_rc == 0)
            }
            _return restore `rhold'
        }
        c_local __screen_ok = `ok'
        c_local __screen_inputs `inputs'
        exit
    }
    if "`action'" != "mark" error 198
    syntax varlist(numeric), TOUSE(varname numeric) PLUGIN(string) [THREADS(integer 0)]
    local inputs : list uniq varlist
    capture program ctools_plugin, plugin using("`plugin'")
    if _rc != 0 & _rc != 110 exit 601
    local threadopt
    if `threads' > 0 local threadopt threads(`threads')
    plugin call ctools_plugin `inputs' `touse', "hdfe_markout `threadopt'"
end

* vce() of the HDFE estimators.
* _ctools_hdfe_vce, spec(string) touse(varname) cmd(name)
*
* Classifies spec with _ctools_vce: r(kind) is cluster, robust, unadjusted,
* ols, iid, bootstrap, or empty for anything else. Which kinds and how many
* cluster dimensions a command accepts, and its messages, stay with the
* command. For cluster (vce(cluster a b) or vce(cluster(a b))), each term
* is a dimension: a variable (abbreviations and wildcards expand to one
* dimension per variable), an i.-prefixed variable, or an interaction
* var1#var2 of such variables, as in reghdfe; string variables are allowed.
* Marks out touse for missing cluster values (empty strings included) and
* returns r(ndims) dimensions with, for d = 1..r(ndims):
*   r(name_d)   the dimension as reghdfe names it: turn, turn#foreign
*   r(vars_d)   its variables
*   r(group_d)  1 when they must be numbered with _ctools_group first (a
*               string variable or an interaction), 0 when the numeric
*               variable goes to the plugin as it is
* Option nomark leaves the dimensions with r(group_d) 0 in touse: the
* caller's plugin drops the rows where such a variable is missing (its
* native missing-value screen), so a markout would be a second pass.
program define _ctools_hdfe_vce, rclass
    version 14.1
    syntax, CMD(name) [TOUSE(varname) SPEC(string) NOMARK]
    _ctools_vce kind unused : `spec'
    return local kind `kind'
    local n = 0
    if "`kind'" == "cluster" {
        gettoken first terms : spec, parse(" (")
        local terms : subinstr local terms "(" " ", all
        local terms : subinstr local terms ")" " ", all
        foreach term of local terms {
            if !strpos("`term'", "#") & !strpos("`term'", ".") {
                unab expanded : `term', name(vce(cluster))
                foreach v of local expanded {
                    local ++n
                    capture confirm numeric variable `v'
                    local group = (_rc != 0)
                    return scalar group_`n' = `group'
                    return local name_`n' `v'
                    return local vars_`n' `v'
                    if `group' | "`nomark'" == "" markout `touse' `v', strok
                }
                continue
            }
            local parts : subinstr local term "#" " ", all
            local group = (`: word count `parts'' > 1)
            local name
            local vars
            foreach part of local parts {
                if substr("`part'", 1, 2) == "i." local part = substr("`part'", 3, .)
                if "`part'" == "" | strpos("`part'", ".") {
                    di as error `"`cmd': vce(cluster) term `term' is not supported"'
                    di as error "specify variables, i.var, or interactions such as var1#var2"
                    exit 198
                }
                unab v : `part', max(1) name(vce(cluster))
                capture confirm numeric variable `v'
                if _rc local group = 1
                local vars `vars' `v'
                if "`name'" != "" local name "`name'#"
                local name "`name'`v'"
            }
            local ++n
            return scalar group_`n' = `group'
            return local name_`n' `name'
            return local vars_`n' `vars'
            if `group' | "`nomark'" == "" markout `touse' `vars', strok
        }
    }
    return scalar ndims = `n'
end

* ctools: seconds since the previous lap of a caller-local wall clock
* _ctools_lap <target> <clock> <clock value> stores the elapsed seconds in the
* caller's local <target> and restarts the clock, a local the caller starts
* with _ctools_clock <clock> and passes back expanded:
*     _ctools_clock __ct_lap
*     ...
*     _ctools_lap __time_setup __ct_lap `__ct_lap'
program define _ctools_lap
    version 14.1
    args target clock start
    quietly _ctools_clock now
    c_local `target' = `now' - `start'
    c_local `clock' `now'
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

* Stata's mark for an if condition, evaluated by the plugin on all threads.
* _ctools_mark newvar if exp [in range]
* newvar gets 1 for the observations in the sample and 0 for the others, as
* after mark (1.9 ms instead of 6.3 for a million rows and one comparison,
* 3.4 instead of 12.4 for a string). From 100,000 observations a condition of the grammar of cgenerate is
* evaluated in C; mark does the rest, and every error. Not for a program that
* runs under by with byable(recall), where mark also selects the group. The
* caller passes the condition through macval(), so that dollar signs and left
* quotes in its string literals survive.
program define _ctools_mark
    version 14.1
    if _N >= 100000 & c(k) & "$CTOOLS_mark" != "stata" {
        capture program list ctools_plugin
        if _rc {
            capture _ctools_load
            if !_rc capture program ctools_plugin, plugin using("`__ctools_plugin'")
        }
    }
    _ctools_mark_loaded `macval(0)'
end

* Evaluate a qualifier after the caller has registered the plugin.
program define _ctools_mark_loaded
    version 14.1
    gettoken touse 0 : 0
    local _ctm_ok
    if _N >= 100000 & c(k) & "$CTOOLS_mark" != "stata" {
        capture plugin call ctools_plugin, "mark scan"
        if _rc local _ctm_ok
    }
    local names
    local __ctools_strw
    if "`_ctm_ok'" != "" {
        * a name is a variable, by its exact name and not strL, or a scalar
        foreach v of local _ctm_vars {
            capture confirm variable `v', exact
            if _rc {
                capture confirm variable `v'
                if _rc capture confirm scalar `v'
                else capture error 1
                if _rc {
                    local _ctm_ok
                    continue, break
                }
                local _ctm_scalars `_ctm_scalars' `v'
                continue
            }
            local type : type `v'
            if "`type'" == "strL" {
                local _ctm_ok
                continue, break
            }
            local names `names' `v'
            local width = cond(substr("`type'", 1, 3) == "str", substr("`type'", 4, .), "0")
            local __ctools_strw "`__ctools_strw'`width',"
        }
    }
    if "`_ctm_ok'" != "" {
        * Stata parses each literal once, into a scalar the plugin reads
        local values
        foreach literal of local _ctm_literals {
            tempname value
            capture scalar `value' = `literal'
            if _rc {
                local _ctm_ok
                continue, break
            }
            local values `values' `value'
        }
        local _ctm_scalars `values' `_ctm_scalars'
    }
    local _ctm_done
    if "`_ctm_ok'" != "" {
        local _ctm_vars `names' `touse'
        local __ctools_strw "`__ctools_strw'0"
        nobreak {
            capture confirm new variable `touse'
            if !_rc {
                capture mata: (void) st_addvar("byte", st_local("touse"), 1)
                if !_rc capture plugin call ctools_plugin `_ctm_vars', "mark fill"
                if _rc | "`_ctm_done'" == "" {
                    local _ctm_done
                    capture drop `touse'
                }
            }
        }
    }
    if "`_ctm_done'" == "" {
        mark `touse' `macval(0)'
    }
end

* ctools output-name validation
program define _ctools_newvars
    version 14.1
    syntax anything(name=outputs)
    local seen ""
    foreach name of local outputs {
        if `: list name in seen' {
            di as error "ctools: duplicate output variable `name'"
            exit 198
        }
        confirm new variable `name'
        local seen `seen' `name'
    }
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

* Narrow delegation of unsupported reference options; no work on native paths
program define _ctools_reference
    version 14.1
    gettoken command 0 : 0
    local caller = _caller()
    * Leave weights, time-series expressions and if/in exactly as typed.
    * syntax anything(everything) still rejects [] weights in this position.
    gettoken anything 0 : 0, parse(",") bind quotes
    syntax [, THReads(integer 0) SNAPshot FAST COMPAT(string) *]
    if `threads' < 0 error 198
    if "`snapshot'`fast'" == "snapshotfast" error 198
    * ctools also accepts bare verbose; reference estimators require
    * a numeric level. Bind option arguments so quoted text is untouched.
    if strpos(`"`options'"', "verbose") {
        local rest `"`macval(options)'"'
        local options
        while `"`rest'"' != "" {
            gettoken token rest : rest, bind quotes
            if `"`token'"' == "verbose" local token verbose(1)
            local options `"`macval(options)' `macval(token)'"'
        }
    }
    capture noisily version `caller': `command' `macval(anything)', `macval(options)'
    local rc = _rc
    if `rc' == 199 {
        di as error "This specification needs `command' and its dependencies. See help c`command' for the reference version."
    }
    exit `rc'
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

* ctools: classify a vce() specification
* _ctools_vce <kind> <rest> : <specification> sets two locals of the caller:
* <kind> is cluster (any word starting with cl), robust (robust, r),
* unadjusted, ols, iid, bootstrap (any word starting with boot), or empty for
* anything else, case-insensitively; <rest> is the text after the first word.
* Which kinds a command accepts, and its messages, stay with the command.
program define _ctools_vce
    version 14.1
    gettoken kind_macro 0 : 0
    gettoken rest_macro 0 : 0
    gettoken colon 0 : 0, parse(":")
    local lower = lower(trim(`"`0'"'))
    local kind
    if substr(`"`lower'"', 1, 2) == "cl" local kind cluster
    else if inlist(`"`lower'"', "robust", "r") local kind robust
    else if inlist(`"`lower'"', "unadjusted", "ols", "iid") local kind `lower'
    else if substr(`"`lower'"', 1, 4) == "boot" local kind bootstrap
    gettoken first rest : 0
    local rest = trim(`"`rest'"')
    c_local `kind_macro' `kind'
    c_local `rest_macro' `rest'
end

* ctools weight-expression staging; caller owns generate() tempvar
* Sets the caller's local __ctools_wvar to the variable that holds the
* weights: generate(), filled here and checked. With option marked the
* caller's marksample has seen this weight: the sample then leaves out zero
* and missing weights, and Stata has refused negative weights (r(402)) and
* noninteger frequency weights (r(401)). A weight that is one numeric
* variable is then used as it is, and generate() is not created.
program define _ctools_weight
    version 14.1
    syntax, Generate(name) TOUse(varname) TYPE(string) EXPression(string) [MARKED]
    c_local __ctools_wvar `generate'
    if "`marked'" != "" {
        local wexp = strtrim(substr(strtrim(`"`expression'"'), 2, .))
        if `: word count `wexp'' == 1 {
            capture confirm numeric variable `wexp', exact
            if !_rc {
                c_local __ctools_wvar `wexp'
                exit
            }
        }
    }
    confirm new variable `generate'
    quietly generate double `generate' `expression' if `touse'
    markout `touse' `generate'
    quietly count if `generate' <= 0 & `touse'
    if r(N) {
        di as error "ctools: weights must be positive"
        exit 198
    }
    if "`type'" == "fweight" {
        quietly count if `generate' != floor(`generate') & `touse'
        if r(N) {
            di as error "frequency weights must be integers"
            exit 401
        }
    }
end

* The wild bootstrap table after the coefficient table of an HDFE estimator.
*
* _ctools_wild_table
*     Shows, from the current e(): the tested coefficients with e(b), their
*     analytic t (e(wb_t)), the bootstrap p-values (e(wb_p)) and, when
*     posted, the confidence sets by test inversion (e(wb_ci),
*     e(wb_cistatus)); for the score bootstrap the score statistic
*     (e(wb_score)) in place of e(wb_t); then notes on the p-value type, enumeration, few
*     Rademacher clusters, open, disjoint or empty sets, trial values whose p could
*     not be evaluated, restricted fits that failed
*     (e(wb_fail)) and replicates without a statistic (e(wb_misreps)).
*     e(wb_method): wcr, wcu (creghdfe), wre, wue (civreghdfe) or score
*     (cppmlhdfe).

program define _ctools_wild_table
    version 14.1
    tempname t p ci st fail
    matrix `t' = e(wb_t)
    * the score bootstrap studentizes the score statistic, not the Wald z
    local score_t = 0
    if "`e(wb_method)'" == "score" {
        capture confirm matrix e(wb_score)
        if !_rc {
            matrix `t' = e(wb_score)
            local score_t = 1
        }
    }
    matrix `p' = e(wb_p)
    local hasci = 0
    capture confirm matrix e(wb_ci)
    if !_rc {
        local hasci = 1
        matrix `ci' = e(wb_ci)
        matrix `st' = e(wb_cistatus)
    }
    local hasfail = 0
    capture confirm matrix e(wb_fail)
    if !_rc {
        local hasfail = 1
        matrix `fail' = e(wb_fail)
    }
    if "`e(wb_method)'" == "score" {
        local kind = cond("`e(wb_bootclust)'" != "", "Score cluster bootstrap", "Score bootstrap")
        local how null imposed
    }
    else {
        local kind = cond("`e(wb_bootclust)'" != "", "Wild cluster bootstrap", "Wild bootstrap")
        local how = cond("`e(wb_method)'" == "wcr", "restricted (WCR)", ///
            cond("`e(wb_method)'" == "wre", "restricted efficient (WRE)", ///
            cond("`e(wb_method)'" == "wue", "unrestricted efficient (WUE)", "unrestricted (WCU)")))
    }
    local wt `e(wb_weighttype)'
    if inlist("`wt'", "rademacher", "mammen", "webb") local wt = strproper("`wt'")
    local who = cond("`e(wb_bootclust)'" != "", "(`e(wb_bootclust)')", "(observations)")
    local stat = cond("`e(wb_method)'" == "score", "z", "t")
    local pl = cond("`e(wb_ptype)'" == "lower", "P<`stat'", cond("`e(wb_ptype)'" == "upper", "P>`stat'", "P>|`stat'|"))
    di as text ""
    di as text "`kind': `how', `wt' weights"
    di as text "Replications = " as result strtrim(string(e(wb_reps), "%12.0fc")) as text ///
        _col(40) "Bootstrap clusters = " as result strtrim(string(e(wb_N_clust), "%12.0fc")) ///
        as text " `who'"
    di as text "{hline 13}{c TT}{hline 64}"
    di as text %12s abbrev("`e(depvar)'", 12) " {c |}" _col(20) "Coef." _col(34) "`stat'" _col(39) "`pl'" ///
        _col(50) "[`=strofreal(e(wb_level))'% Conf. Interval]"
    di as text "{hline 13}{c +}{hline 64}"
    local names : colnames `p'
    local j 0
    local open
    local disjoint
    local empty
    local trialfail
    local failed
    foreach c of local names {
        local ++j
        local lo .
        local hi .
        if `hasci' {
            local lo = `ci'[`j', 1]
            local hi = `ci'[`j', 2]
            if `st'[`j', 1] | `st'[`j', 2] local open `open' `c'
            if `st'[`j', 3] local disjoint `disjoint' `c'
            if `st'[`j', 4] local empty `empty' `c'
            if colsof(`st') >= 5 {
                if `st'[`j', 5] local trialfail `trialfail' `c'
            }
        }
        if `hasfail' {
            if `fail'[1, `j'] local failed `failed' `c'
        }
        di as text %12s abbrev("`c'", 12) " {c |}" as result _col(15) %10.0g _b[`c'] ///
            _col(27) %8.2f `t'[1, `j'] _col(38) %6.4f `p'[1, `j'] _col(49) %10.0g `lo' ///
            _col(62) %10.0g `hi'
    }
    di as text "{hline 13}{c BT}{hline 64}"
    local pdesc = cond("`e(wb_ptype)'" == "symmetric", "symmetric", cond("`e(wb_ptype)'" == "equaltail", "equal-tailed", "`e(wb_ptype)'-tailed"))
    di as text "P-values are `pdesc' bootstrap-`stat'" _c
    if `hasci' di as text "; intervals invert the bootstrap test." _c
    di as text ""
    if `score_t' di as text "z is the score statistic (e(wb_score)); e(wb_t) holds the Wald z."
    if e(wb_enumerated) == 1 {
        di as text "All " as result e(wb_reps) as text " Rademacher sign vectors were enumerated (no random draws)."
    }
    if "`e(wb_weighttype)'" == "rademacher" & e(wb_N_clust) <= 11 {
        di as text "{p 0 6 2}Note: with " e(wb_N_clust) " bootstrap clusters, Rademacher weights allow only " ///
            2^e(wb_N_clust) " distinct draws; consider weighttype(webb).{p_end}"
    }
    if "`e(wb_fe_path)'" == "partialled" {
        di as text "{p 0 6 2}Note: absorbed effects not nested in the bootstrap clusters enter the bootstrap as partialled out (fedgp(partialled)).{p_end}"
    }
    if "`open'" != "" di as text "{p 0 6 2}Note: the confidence set of `open' is unbounded (missing bound) within 1000 standard errors.{p_end}"
    if "`disjoint'" != "" di as text "{p 0 6 2}Note: the confidence set of `disjoint' is not an interval; the bounds enclose it.{p_end}"
    if "`empty'" != "" di as text "{p 0 6 2}Note: no trial value of `empty' was accepted, or its interval could not be searched: no bounds.{p_end}"
    if "`trialfail'" != "" di as text "{p 0 6 2}Note: the p-value could not be evaluated at some trial values for `trialfail'; they were treated as not rejected, so the interval may be wider than the confidence set.{p_end}"
    if "`failed'" != "" di as text "{p 0 6 2}Note: the fit under the null did not converge for `failed'; no bootstrap result.{p_end}"
    if e(wb_misreps) > 0 & e(wb_misreps) < . {
        di as text "Note: " e(wb_misreps) " replicates had no defined statistic and were left out."
    }
end
* ctools-helpers:end
