*! version 1.7.2 20261230 github.com/mdroste/stata-ctools
*! original: reghdfe 6.13.1 (January 10, 2026) by Sergio Correia and Noah Constantine
*! original: see help creghdfe for details

program define creghdfe, eclass
    version 14.1
    _ctools_protect creghdfe
    nobreak {
        capture noisily break version `=_caller()': _creghdfe_run `macval(0)'
        local __ct_rc = _rc
        if "`__ct_saved'" != "" _ctools_protect restore `__ct_saved'
    }
    exit `__ct_rc'
end

program define _creghdfe_run, eclass
    version 14.1
    * Replay never enters the estimation transaction or clears existing e().
    if replay() {
        if "`e(ctools_cmd)'" == "creghdfe" & "`e(cmd)'" == "reghdfe" {
            reghdfe `0'
            exit
        }
        if "`e(cmd)'" != "creghdfe" error 301
        _creghdfe_display `0'
        exit
    }
    * A failed or interrupted regression leaves the data as they were without
    * a snapshot of the dataset: creghdfe only adds variables at the end
    * (residuals, groupvar(), savefe and temporary variables) and writes into
    * nothing else, so _ctools_undo drops them and resets c(changed). Option
    * snapshot preserves the whole dataset instead (on disk above
    * c(max_preservemem)); option fast undoes nothing.
    _ctools_mode `0'
    * Break is recognized only inside _creghdfe_impl.
    nobreak {
        if "`mode'" == "snapshot" preserve
        else if "`mode'" == "" _ctools_undo record CTOOLS_u_creghdfe_
        capture noisily break _creghdfe_impl `0'
        local rc = _rc
        if `rc' {
            if "`mode'" == "snapshot" restore
            else if "`mode'" == "" _ctools_undo rollback CTOOLS_u_creghdfe_
            * a failure in the varlist or options leaves the previous results,
            * as reghdfe; one after the sample is marked leaves e() empty
            if "`__creghdfe_cleared'" != "" ereturn clear
            * nothing of the failed run stays: the retained fit, the
            * bootstrap's scalars and matrices, the draws' variables (option
            * fast undoes nothing) and the wild bootstrap's Mata draws
            capture _creghdfe_bs_release
            capture _ctools_cleanup creghdfe
            capture _ctools_hdfe_boot wildclear
            exit `rc'
        }
        if "`mode'" == "snapshot" restore, not
        else if "`mode'" == "" _ctools_undo clear CTOOLS_u_creghdfe_
    }
end

program define _creghdfe_impl, eclass
    version 14.1

    * Start wall clock timer immediately
    local __do_timing = 0
    quietly _ctools_clock __ct_lap98

    * Drop whatever an interrupted run left behind
    _ctools_cleanup creghdfe

    * A refit on the singleton-free sample (see after the plugin call) passes
    * that sample and the first run's singleton count here
    local __refit_sample : word 1 of $CTOOLS_creghdfe_refit_
    local __refit_singletons : word 2 of $CTOOLS_creghdfe_refit_
    global CTOOLS_creghdfe_refit_
    local __creghdfe_args `"`0'"'

    * reghdfe's options with its abbreviations; its solver and memory
    * options are parsed as reghdfe parses them (see _creghdfe_solver_opts)
    * numeric: a string variable stops with r(109) as in reghdfe
    syntax varlist(min=1 numeric fv ts) [aw fw pw] [if] [in] [, Absorb(string) NOABsorb VCE(string) FEVCE(string) ///
        CLuster(string) Verbose ///
        TOLerance(real 1e-8) ITERATE(real 16000) NOSTANDardize ///
        DOFadjustments(string) GROUPVar(name) THReads(integer 0) QUAD SNAPshot FAST ///
        noCONstant KEEPSINgletons noHEader noTABle noFOOTnote NOWILDtable ///
        NOSAMPle TIMEit noWARN VERSION(integer -1) ///
        TEChnique(string) TRAnsform(string) ACCELeration(string) PREConditioner(string) ///
        PRUNE POOLsize(numlist integer max=1) COMPACT PARallel(string asis) FASTREGress ///
        noPARTIALout noREGress KEEPMATA varlist_is_touse ///
        Group_id(string) Individual_id(string) AGgregation(string) COMPAT(string) *]

    * Delegate before sample or parsing helpers replace results that the
    * original qualifier may read. Native individual-effects LSMR stays here.
    if "`compat'" != "" | "`technique'" == "lsqr" | ("`technique'" == "lsmr" & "`individual_id'" == "") {
        if !inlist("`compat'", "", "reghdfe") {
            di as error "compat() must be reghdfe"
            exit 198
        }
        if inlist(`version', 3, 5) {
            tempname prior
            _return hold `prior'
            capture findfile reghdfe`version'.ado
            local missing = _rc
            _return restore `prior'
            if `missing' {
                di as error "version(`version') requires reghdfe`version'.ado from the reghdfe package"
                exit 601
            }
        }
        _ctools_reference reghdfe `macval(__creghdfe_args)'
        * Staged calls leave HDFE in Mata without posting an estimator.
        if "`partialout'`regress'" == "" ereturn local ctools_cmd creghdfe
        exit
    }

    * Check observation limit (Stata plugin API limitation)
    if _N > 2147483647 {
        di as error "ctools does not support datasets exceeding 2^31 (2.147 billion) observations"
        di as error "This is a limitation of Stata's plugin API"
        exit 920
    }

    * A refit must reuse the already evaluated sample, including random or
    * incoming-r() qualifiers, before any mark or helper evaluates them again.
    if "`__refit_sample'" != "" {
        local if "if `__refit_sample'"
        local in
    }
    * Freeze incoming-r() qualifiers before parsing helpers replace r().
    * An if that names no r() or s() result goes to marksample as it is,
    * which saves a marker variable (a pass over the data).
    if `"`if'"' != "" & ustrregexm(`"`if'"', "(^|[^A-Za-z0-9_])[rs][(]") {
        tempvar __incoming_sample
        mark `__incoming_sample' `if' `in'
        local if "if `__incoming_sample'"
    }
    * Likewise a weight expression that names an r() or s() result is
    * evaluated once here; e(wexp) keeps the expression as typed.
    local __exp_typed `"`exp'"'
    if "`weight'" != "" & ustrregexm(`"`exp'"', "(^|[^A-Za-z0-9_])[rs][(]") {
        tempvar __incoming_weight
        quietly generate double `__incoming_weight' `exp'
        local exp "= `__incoming_weight'"
    }

    * version(3|5) runs a historical reghdfe in reghdfe; creghdfe implements
    * reghdfe 6 only
    if `version' != -1 {
        if !inlist(`version', 3, 5) {
            di as error "assert failed: inlist(`version', 3, 5)"
            exit 9
        }
        di as error "specify compat(reghdfe) to run the historical estimator with version(`version')"
        exit 198
    }
    * reghdfe's programming options hand its Mata FixedEffects object to
    * other commands; creghdfe, a compiled plugin, has none to hand over
    foreach __o in `partialout' `regress' `keepmata' `varlist_is_touse' {
        di as error "specify compat(reghdfe) for `__o' and the Mata HDFE object"
        exit 198
    }

    * residuals(newvar) (also resid2(newvar)), or residuals without a name
    * for _reghdfe_resid, which is replaced, as in reghdfe
    * As in reghdfe: verbose(#) (a positive level gives the timing
    * breakdown), and the display options of estimation commands
    * wildbootstrap[(wildopts)]: the wild bootstrap of the coefficients
    * (without options left over, these find nothing)
    if `"`options'"' != "" {
        _creghdfe_resid_opt, `options'
        _creghdfe_wild_opt, `__resid_rest'
        _creghdfe_verbose_opt, `__wild_rest'
    }
    else {
        local __resid_default = 0
        local __wild = 0
        local __verbose_level = 0
    }
    local verbose = cond("`verbose'" != "" | `__verbose_level' > 0, "verbose", "")
    if `"`__options'"' != "" _get_diopts diopts __undoc, `__options'
    * reghdfe sets any remaining key(value) on its Mata object; creghdfe
    * takes those its solver has: abort(0|1), and accepts miniter(),
    * min_ok(), accel_start() and accel_freq() (no effect, see the help)
    local __abort = 1
    if `"`__undoc'"' != "" {
        _creghdfe_undoc_opts `__undoc'
        local __abort = `s(abort)'
    }
    * technique(), transform(), acceleration(), preconditioner() and
    * parallel() checked as reghdfe checks them; none given: what
    * _creghdfe_solver_opts returns for the default solver, which the plugin
    * chooses (src/hdfe/hdfe_solver.h), without its 0.3 ms of parsing
    if `"`technique'`transform'`acceleration'`preconditioner'`parallel'"' == "" {
        local __technique map
        local __transform_code = 0
        local __accel_code = 1
        local __kcg = 0
        local __map = 0
    }
    else {
        _creghdfe_solver_opts, technique(`technique') transform(`transform') ///
            acceleration(`acceleration') preconditioner(`preconditioner') parallel(`parallel')
        local __technique `s(technique)'
        local __transform_code = `s(transform_code)'
        local __accel_code = `s(accel_code)'
        local __kcg = `s(kcg)'
        local __map = `s(explicit)'
    }
    if `"`poolsize'`compact'`fastregress'`parallel'"' != "" {
        di as text "(creghdfe uses its own solver and thread settings. Specify compat(reghdfe) for reghdfe's memory and worker options.)"
    }
    if "`individual_id'" != "" & "`preconditioner'" != "" {
        di as text "(individual() uses diagonal preconditioning. Specify compat(reghdfe) to select another preconditioner.)"
    }
    local __timeit = ("`timeit'" != "")
    * reghdfe's group() and individual() (groupvar() is spelled out, as in
    * reghdfe): the regression has one row per group (a patent), and with
    * individual() an absorbed individual effect (its inventors) enters each
    * group's row as the mean, or with aggregation(sum) the sum, of the
    * effects of the group's individuals
    local __teams = 0
    local __indiv = 0
    local __indiv_mean = 1
    if `"`group_id'`individual_id'`aggregation'"' != "" {
        _creghdfe_teams_opt, group_id(`group_id') individual_id(`individual_id') aggregation(`aggregation')
        local group_id `s(group_id)'
        local individual_id `s(individual_id)'
        local __teams = ("`group_id'" != "")
        local __indiv = ("`individual_id'" != "")
        local __indiv_mean = ("`s(aggregation)'" == "mean")
    }
    if `__indiv' & "`technique'" != "" & "`__technique'" != "lsmr" {
        di as error "creghdfe: individual() supports technique(lsmr) only; no estimates computed"
        exit 198
    }
    * reghdfe's verbose(-1) suppresses its notes and warnings
    local __quiet = (`__verbose_level' < 0)

    * cluster(varlist) is vce(cluster varlist); vce(conventional) is the
    * unadjusted VCE; noabsorb is the default without absorb()
    if `"`cluster'"' != "" {
        if `"`vce'"' != "" {
            di as error "only one of cluster() and vce() can be specified"
            exit 198
        }
        local vce `"cluster `cluster'"'
    }
    * vce() types as reghdfe reads them (case matters): ols* and un* are
    * unadjusted, as is conventional; r* is robust, cl* cluster, dk*
    * dkraay; vce(bootstrap) is creghdfe's own
    if `"`vce'"' != "" {
        gettoken __vw __vrest : vce, parse(" ,(")
        if lower(substr("`__vw'", 1, 4)) != "boot" {
            if substr("`__vw'", 1, 3) == "ols" | substr("`__vw'", 1, 2) == "un" | "`__vw'" == "conventional" local __vw unadjusted
            else if substr("`__vw'", 1, 1) == "r" local __vw robust
            else if substr("`__vw'", 1, 2) == "cl" local __vw cluster
            else if substr("`__vw'", 1, 2) == "dk" local __vw dkraay
            else if substr("`__vw'", 1, 4) == "conl" local __vw conley
            if !inlist("`__vw'", "unadjusted", "robust", "cluster", "dkraay", "conley") {
                di as error "vcetype '`__vw'' not allowed"
                exit 9
            }
            local vce `"`__vw'`__vrest'"'
        }
    }
    if "`keepsingletons'" != "" & !`__quiet' & "`warn'" != "nowarn" {
        di as error `"WARNING: Singleton observations not dropped; statistical significance is biased {browse "http://scorreia.com/reghdfe/nested_within_cluster.pdf":(link)}"'
    }

    if `iterate' == . local iterate 2147483646
    if !inrange(`iterate', 1, 2147483646) | `iterate' != floor(`iterate') | missing(`tolerance') | `tolerance' <= 0 {
        di as error "creghdfe: iterate() and tolerance() must be positive"
        exit 198
    }
    local __do_timing = ("`verbose'" != "")
    * the Stata phases are timed only for verbose and timeit
    local __lap = (`__do_timing' | `__timeit')


    * If absorb is not specified, create a constant FE (absorb the intercept only)
    local __noabsorb = 0
    if `"`absorb'"' == "" {
        local __noabsorb = 1
        tempvar _cons_fe
        quietly mark `_cons_fe', noby
        local absorb "`_cons_fe'"
    }

    * Parse absorb option for suboptions (savefe)
    local savefe = 0
    local absorb_vars "`absorb'"
    local absorb_noisily = 0
    local absorb_replace = 0
    local absorb_badopts
    if strpos(`"`absorb'"', ",") > 0 {
        gettoken absorb_vars absorb_opts : absorb, parse(",")
        _creghdfe_absorb_opts `absorb_opts'
    }

    * Parse dofadjustments option as reghdfe does
    * 0=all (default), 1=none, 2=firstpair, 3=pairwise; all implies clusters
    local dof_adjust_type = 0
    local dof_clusters = 1
    local dofmethods pairwise clusters continuous
    if `"`dofadjustments'"' != "" {
        local dof_lower = lower(`"`dofadjustments'"')
        _ctools_hdfe_dof, `dof_lower'
        local dof_adjust_type = `s(type)'
        local dof_clusters = `s(clusters)'
        local dofmethods `s(methods)'
    }

    * Numeric absorb varlists can share marksample's missing-value pass.
    * Interactions, slopes, strings and named targets use the parser below.
    local __absorb_mark
    capture confirm numeric variable `absorb_vars'
    if !_rc local __absorb_mark nomark
    local __model_varlist `varlist'
    if "`__absorb_mark'" != "" local varlist `varlist' `absorb_vars'
    * A weight that is one numeric variable is passed to the plugin as it is
    * (see _ctools_weight): no preparation of it depends on the sample
    local __wbare = 0
    if "`weight'" != "" {
        local __wexp = strtrim(substr(strtrim(`"`exp'"'), 2, .))
        if `: word count `__wexp'' == 1 {
            capture confirm numeric variable `__wexp', exact
            if !_rc local __wbare = 1
        }
    }

    * Plain inputs screen after loading, also with a weight variable whose
    * rows marksample has checked. Weight expressions and factors
    * use the streaming native pass before sample-dependent
    * preparation. marksample still validates weights and handles if/in/by
    * restrictions.
    local __ctools_plugin_hdfe_screen = 0
    local __ctools_plugin_hdfe_markout = 0
    _ctools_load
    local __native_screen = 0
    if "`fevce'" == "" & !`__teams' & !`__wild' & ///
        substr(lower(strtrim(`"`vce'"')), 1, 4) != "boot" {
        capture confirm numeric variable `__model_varlist'
        if !_rc & "`__absorb_mark'" != "" & ("`weight'" == "" | (`__wbare' & `"`individual_id'"' == "")) ///
            local __native_screen = `__ctools_plugin_hdfe_screen'
        else if `__ctools_plugin_hdfe_markout' {
            _ctools_hdfe_screen plan `__model_varlist'
            if `__screen_ok' local __native_screen = 2
        }
    }
    * __all_rows: the sample is every observation of the data (no if, in,
    * weight or option below that marks out rows; the plugin screens the
    * missing values), so the marker is 1 throughout and need not be read
    local __all_rows = 0
    if `__native_screen' == 1 & `"`if'`in'`weight'"' == "" {
        gettoken __vw __vrest : vce, parse(" (")
        if inlist(`"`__vw'"', "", "robust", "unadjusted") & strtrim(`"`__vrest'"') == "" local __all_rows = 1
        else if `"`__vw'"' == "cluster" {
            * cluster variables that are numeric are passed as they are
            local __vrest : subinstr local __vrest "(" " ", all
            local __vrest : subinstr local __vrest ")" " ", all
            capture confirm numeric variable `__vrest'
            local __all_rows = (_rc == 0 & !strpos(`"`__vrest'"', "#") & !strpos(`"`__vrest'"', "."))
        }
    }
    * With nosample nothing needs the marker then: none is made (plain
    * names only, as factor expansion reads the sample; not with
    * vce(cluster), whose one-cluster diagnostic reads it)
    local __no_marker = 0
    if `__all_rows' & "`nosample'" != "" & `"`__vw'"' != "cluster" & ///
        !strpos("`__model_varlist'", ".") & !strpos("`__model_varlist'", "#") {
        local __no_marker = 1
    }
    * Otherwise a plain sample with plain names takes a marker made without
    * a pass over the data (st_addvar's nofill), which only the plugin
    * reads: its load writes the 1s, then it clears the rows it drops
    local __fill_marker = (`__all_rows' & !`__no_marker' & ///
        !strpos("`__model_varlist'", ".") & !strpos("`__model_varlist'", "#"))
    * Stata can reuse the old e(sample) storage when it is released before
    * marksample allocates a new marker (posting is about 45 ms faster at
    * 10M rows). Keep previous results when the qualifiers, weights or
    * options can refer to them: e() or _b[], _se[], _coef[] as a token. A
    * word ending in "e(" (vce(, tolerance(, iterate(, technique() is not
    * such a reference. Errors in the varlist and options come before this
    * point and leave the previous results, as reghdfe does; from here on a
    * failure leaves e() empty (__creghdfe_cleared tells the caller).
    * confirm numeric variable already checked a plain numeric varlist.
    if !`__noabsorb' & "`__absorb_mark'" == "" _ctools_absorb_check `absorb_vars'
    * As in reghdfe, a factor-variable depvar must name one indicator
    * (1.foreign, not i.foreign); r() stays for the if and weight expressions
    gettoken __dv : varlist
    if strpos("`__dv'", ".") {
        tempname __dvhold
        _return hold `__dvhold'
        fvexpand `__dv'
        if `: word count `r(varlist)'' > 1 {
            di as error "more than one depvar specified: `r(varlist)'"
            exit 9
        }
        _return restore `__dvhold'
    }
    c_local __creghdfe_cleared 1
    if !ustrregexm(`"`__creghdfe_args'"', "(^|[^A-Za-z0-9_])(e[(]|_b\[|_se\[|_coef\[)") {
        ereturn clear
    }
    if `__no_marker' local touse
    else if `__fill_marker' {
        tempvar touse
        quietly mata: (void) st_addvar("byte", st_local("touse"), 1)
    }
    else if `__native_screen' == 1 & !_by() & "`weight'" == "" & `"`macval(if)'"' != "" {
        tempvar touse
        _ctools_mark `touse' `macval(if)' `in'
    }
    else if `__native_screen' marksample touse, novarlist
    else marksample touse
    local __touse_opt
    if !`__no_marker' local __touse_opt touse(`touse')
    local varlist `__model_varlist'
    if `__native_screen' == 2 {
        local __early_inputs `__screen_inputs'
        if "`__absorb_mark'" != "" local __early_inputs `__early_inputs' `absorb_vars'
        _ctools_hdfe_screen mark `__early_inputs', touse(`touse') plugin(`__ctools_plugin') threads(`threads')
    }
    if "`__refit_sample'" != "" quietly replace `touse' = 0 if !`__refit_sample'

    * One variable per absorbed effect, in order: the FE count and every
    * plugin variable position are computed from this list. A numeric
    * variable goes to the plugin as it is; string variables and
    * interactions are numbered first (the plugin renumbers every effect on
    * the estimation sample). absorb_names holds the effects as reghdfe
    * names them, for e(absorb) and the output.
    capture noisily _ctools_hdfe_absorb `absorb_vars', `__touse_opt' cmd(creghdfe) slopes `__absorb_mark' ///
        `=cond(`absorb_replace', "replace", "")'
    if _rc {
        local __rc = _rc
        if `__rc' == 110 di as error "error in option absorb()"
        exit `__rc'
    }
    * reghdfe checks the suboptions of absorb() after its variables
    if `"`absorb_badopts'"' != "" {
        di as error `"invalid suboptions in absorb(): `absorb_badopts'"'
        exit 198
    }
    local nfe = r(n)
    forvalues g = 1/`nfe' {
        local absorb_name_`g' `"`r(name_`g')'"'
        local absorb_vars_`g' `r(vars_`g')'
        local absorb_group_`g' = r(group_`g')
        local absorb_int_`g' = r(intercept_`g')
        local absorb_cvars_`g' `r(cvars_`g')'
        local absorb_target_`g' `r(target_`g')'
    }
    * individual(): its variable is one of the absorbed effects, which the
    * plugin absorbs as the individual effect rather than as a factor;
    * __indiv_g is that effect and __indiv_pos the factors before it (its
    * row in e(dof_table))
    local __indiv_g = 0
    local __indiv_pos = 0
    if `__indiv' {
        forvalues g = 1/`nfe' {
            if "`absorb_vars_`g''" == "`individual_id'" local __indiv_g = `g'
        }
        if !`__indiv_g' | `__noabsorb' {
            di as error "individual id not found on absorb()"
            exit 100
        }
        forvalues g = 1/`nfe' {
            if "`absorb_cvars_`g''" != "" {
                di as error "creghdfe: use compat(reghdfe) for heterogeneous slopes with individual()"
                exit 198
            }
        }
        if `savefe' | "`absorb_target_`__indiv_g''" != "" {
            di as error "creghdfe: the individual fixed effects cannot be saved (savefe or newvar=), as in reghdfe"
            exit 198
        }
    }
    * Heterogeneous slopes and newvar= targets: the plugin partials out one
    * factor per intercept and per slope (the extended absorbed effects of
    * reghdfe, e(extended_absvars)), a slope centered within its levels when
    * its effect has an intercept. ext_* describe these factors in order.
    local absorb
    local absorb_names
    local next = 0
    local any_slopes = 0
    local any_target = 0
    local any_intercept = 0
    local ext_names
    local ext_outvars
    forvalues g = 1/`nfe' {
        local absorb_names `"`absorb_names' `absorb_name_`g''"'
        if `g' == `__indiv_g' {
            local __indiv_pos = `next'
            local __indiv_name `"`absorb_vars_`g''"'
            continue
        }
        if `absorb_group_`g'' {
            tempvar absorb_id_`g'
            quietly _ctools_group `absorb_vars_`g'' if `touse', generate(`absorb_id_`g'')
            local fe_var `absorb_id_`g''
        }
        else local fe_var `absorb_vars_`g''
        local ivlabel : subinstr local absorb_vars_`g' " " "#", all
        local stub `absorb_target_`g''
        if "`stub'" != "" local any_target = 1
        else if `savefe' local stub __hdfe`g'__
        if `absorb_int_`g'' {
            local ++next
            local any_intercept = 1
            local absorb `absorb' `fe_var'
            local ext_slope_`next'
            local ext_absvar_`next' `g'
            local ext_names `ext_names' `ivlabel'
            if "`absorb_cvars_`g''" == "" local ext_label_`next' `"`absorb_name_`g''"'
            else local ext_label_`next' `ivlabel'
            local ext_out_`next' `stub'
        }
        local h = 0
        foreach cv of local absorb_cvars_`g' {
            local ++h
            local ++next
            local any_slopes = 1
            local absorb `absorb' `fe_var'
            local ext_slope_`next' `cv'
            local ext_absvar_`next' `g'
            local ext_names `ext_names' `ivlabel'#c.`cv'
            local ext_label_`next' `ivlabel'#c.`cv'
            local ext_out_`next' = cond("`stub'" != "", "`stub'Slope`h'", "")
        }
    }
    local absorb_names : list retokenize absorb_names
    * absorb(..., noisily) shows the absorbed effects as parsed, as reghdfe
    if `absorb_noisily' & !`__noabsorb' di as result "{bf:`absorb_names'}"
    * absorb(..., replace): a newvar= target that exists is replaced (its
    * slope variables, newvarSlope#, must still be new), as in reghdfe
    local __replace_targets
    if `absorb_replace' {
        forvalues g = 1/`nfe' {
            if "`absorb_target_`g''" != "" local __replace_targets `__replace_targets' `absorb_target_`g''
        }
    }
    * The individual effect counts as an absorbed intercept: reghdfe reports
    * the constant with it, whatever the aggregation
    if `__indiv' local any_intercept = 1
    * Slopes alone (absorb(id#c.x)) absorb no constant: as reghdfe, the
    * model is then fitted without one (e(report_constant) is 0)
    if !`any_intercept' & `: word count `varlist'' < 2 {
        di as error "creghdfe: a model without an absorbed intercept needs a regressor"
        exit 198
    }
    if `next' > 10 {
        di as error "creghdfe: use compat(reghdfe) for more than ten absorbed intercepts and slopes"
        exit 198
    }
    * Saved fixed effects: savefe, or a newvar= target on any effect. Every
    * factor has an output variable for the plugin (a temporary one where
    * nothing is saved).
    if `any_target' local savefe = 1
    if `savefe' {
        * The IV caller owns one temporary variable per factor. In particular,
        * slope suffixes are never appended to the caller's temporary names.
        local __ivtemps $CTOOLS_creghdfe_keephdfe
        gettoken __owner __ivtemps : __ivtemps
        if "`__owner'" == "ivtemps" & `: word count `__ivtemps'' != `next' error 198
        forvalues g = 1/`next' {
            if "`__owner'" == "ivtemps" local ext_out_`g' : word `g' of `__ivtemps'
            if "`ext_out_`g''" == "" {
                tempvar ext_tmp_`g'
                local ext_out_`g' `ext_tmp_`g''
            }
            else local ext_saved `ext_saved' `ext_out_`g''
            local ext_outvars `ext_outvars' `ext_out_`g''
        }
    }

    * Parse weights
    local weight_var ""
    local weight_type = 0   // 0=none, 1=aweight, 2=fweight, 3=pweight
    if "`weight'" != "" {
        * A lone numeric variable was identified above and checked by marksample.
        if `__wbare' local weight_var "`__wexp'"
        else {
            tempvar evaluated_weight
            _ctools_weight, generate(`evaluated_weight') touse(`touse') type(`weight') expression(`"`exp'"') marked
            local weight_var "`__ctools_wvar'"
        }
        local weight_type = cond("`weight'" == "aweight", 1, cond("`weight'" == "fweight", 2, 3))
    }

    * vce(bootstrap): a pairs bootstrap of the coefficients, run by the
    * plugin on the retained fit. The
    * fit itself uses the unadjusted VCE, posted as e(V_modelbased). Its
    * cluster and strata variables are marked out here, as the vce() cluster.
    local __bs = 0
    local bs_unitvar
    local bs_stratavar
    local bs_save_file
    local bs_bsdraws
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
            local bs_designopts = r(designopts)
            local bs_bsdraws `r(bsdraws)'
            local bs_save_file `"`r(save_file)'"'
            local bs_save_double `r(save_double)'
            local bs_save_every `r(save_every)'
            local bs_save_replace `r(save_replace)'
            local vce
        }
    }
    * The command's level() sets vce(bootstrap)'s, as for bootstrap; the
    * table at estimation shows the bootstrap's level
    if `__bs' {
        _ctools_hdfe_boot level, cmd(creghdfe) bslevel(`bs_level') bsgiven(`bs_lgiven') diopts(`"`diopts'"') ///
            cmdopts(`__options')
        local bs_level = r(level)
        local diopts `"`r(diopts)'"'
    }
    * fevce(bootstrap): bootstrap standard errors of the saved fixed effects
    *. With vce(bootstrap) it shares its replicates; options
    * given to both must agree.
    local __fe = 0
    local fe_nreps = 0
    local fe_ci = 0
    local fe_dse
    local fe_sestub
    if `"`fevce'"' != "" {
        _ctools_hdfe_boot parse, spec(`"`fevce'"') fe
        if "`r(kind)'" != "bootstrap" {
            di as error "creghdfe: fevce() takes bootstrap[, options]: the fixed effects use the pairs bootstrap"
            exit 198
        }
        if !`savefe' {
            di as error "creghdfe: fevce(bootstrap) needs saved fixed effects: absorb(..., savefe)"
            exit 198
        }
        if `__bs' & (`"`r(saving)'"' != "" | "`r(bsdraws)'" != "") {
            di as error "creghdfe: with vce(bootstrap), specify saving() and _bsdraws() there"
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
                di as error "creghdfe: with vce(bootstrap), fevce(bootstrap) uses the level(), mse and dots() of vce(); specify them once, in vce()"
                exit 198
            }
        }
        if `__bs' & r(designopts) {
            if r(reps) != `bs_reps' | `"`r(seed)'"' != `"`bs_seed'"' | `"`r(cluster)'"' != `"`bs_cluster'"' | ///
                `"`r(strata)'"' != `"`bs_strata'"' | "`r(draws)'" != "`bs_draws'" {
                di as error "creghdfe: vce(bootstrap) and fevce(bootstrap) share one set of replicates; specify the resampling options once"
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
    * fevce() names its outputs after savefe's
    if `__fe' & `any_target' {
        di as error "creghdfe: fevce(bootstrap) is not supported with newvar= targets in absorb(); use absorb(..., savefe)"
        exit 198
    }
    * wildbootstrap(): p-values and intervals of the coefficients by the wild
    * (cluster) bootstrap, after the analytic fit
    if `__wild' {
        if `__bs' {
            di as error "creghdfe: wildbootstrap() and vce(bootstrap) are two bootstraps of the coefficients; choose one"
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
    * group()/individual(): rows with a missing group or individual leave the
    * sample before the factor variables are expanded, as reghdfe marks them
    * out with the regression variables (their levels and bases follow it)
    if `__teams' markout `touse' `group_id' `individual_id'
    * The resampling variables may not narrow the sample of the fit: they are
    * marked out in a copy of the marker, compared once touse is final
    local rs_vars
    if `__bsrun' | `__wild' {
        tempvar rs_ok
        quietly generate byte `rs_ok' = `touse'
    }
    if `__bsrun' {
        if `"`bs_cluster'"' != "" {
            _ctools_hdfe_vce, spec(`"cluster `bs_cluster'"') touse(`rs_ok') cmd(creghdfe)
            local bs_cluster_name `r(name_1)'
            local rs_vars `r(name_1)'
            tempvar bs_unit
            if r(group_1) quietly _ctools_group `r(vars_1)' if `rs_ok', generate(`bs_unit')
            else quietly generate double `bs_unit' = `r(vars_1)' if `touse'
            local bs_unitvar `bs_unit'
        }
        if "`bs_strata'" != "" {
            * vce(bootstrap) leaves rows without a stratum out of the fit too
            if `__bs' _ctools_hdfe_boot strata, touse(`touse') strata(`bs_strata') cmd(creghdfe)
            else {
                markout `rs_ok' `bs_strata', strok
                local rs_vars `rs_vars' `bs_strata'
            }
            tempvar bs_str
            quietly _ctools_group `bs_strata' if `touse'`=cond(`__bs', "", " & `rs_ok'")', generate(`bs_str')
            local bs_stratavar `bs_str'
        }
    }

    * Parse VCE option. Its cluster variables are marked out before the
    * factor variables are expanded, so that their levels come from the
    * estimation sample.
    local vcetype = 0   // 0=unadjusted, 1=robust, 2=cluster, 3=dkraay
    local clustervar ""
    local clustervar_orig ""
    * Cluster variables passed to the plugin: one per dimension of
    * vce(cluster), or the time variable of vce(dkraay)
    local ncl = 0
    local dkraay_bw = 0

    * pweight forces robust VCE (unless clustering)
    if `weight_type' == 3 {
        local vcetype = 1
    }

    * vce(dkraay [#]): Driscoll-Kraay standard errors over the time variable
    * of tsset or xtset, with bandwidth # (lags + 1); reghdfe's rules
    if `"`vce'"' != "" {
        local vce_word
        local vce_dkrest `"`vce'"'
        gettoken vce_word vce_dkrest : vce_dkrest, parse(" ,")
        if substr(`"`vce_word'"', 1, 2) == "dk" {
            if strpos(`"`vce_dkrest'"', ",") {
                gettoken vce_dkarg vce_dkopts : vce_dkrest, parse(",")
                gettoken comma vce_dkopts : vce_dkopts, parse(",")
                di as error `"VCE options not supported: `=strtrim(`"`vce_dkopts'"')'"'
                exit 9
            }
            local vce_dkrest = strtrim(`"`vce_dkrest'"')
            if `"`vce_dkrest'"' != "" {
                capture confirm integer number `vce_dkrest'
                if _rc {
                    di as error "vce(dkraay #): # must be a positive integer (bandwidth = lags + 1)"
                    exit 9
                }
                if `vce_dkrest' < 1 {
                    di as error "vce(dkraay #): # must be >= 1 (bandwidth = lags + 1)"
                    exit 9
                }
                local dkraay_bw = `vce_dkrest'
            }
            local timevar "`_dta[_TStvar]'"
            if "`timevar'" == "" {
                di as error "vce(dkraay) requires data to be tsset or xtset with a time variable"
                exit 9
            }
            markout `touse' `timevar'
            local vcetype = 3
            local ncl = 1
            local clustervar `timevar'
            local clustervar_orig `timevar'
            local vce
        }
        * vce(conley #, latitude() longitude() ...): Conley spatial HAC;
        * the coordinates (and time, panel) go in the cluster slots
        else if substr(`"`vce_word'"', 1, 4) == "conl" {
            _ctools_conley_vce, spec(`"`vce'"') touse(`touse') cmd(creghdfe) prefix(__creghdfe_)
            local vcetype = 4
            local ncl = r(nvars)
            local clustervar `r(vars)'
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
            local vce
        }
    }

    if `"`vce'"' != "" {
        * with the native screen the plugin drops missing cluster values
        _ctools_hdfe_vce, spec(`"`vce'"') `__touse_opt' cmd(creghdfe) `=cond(`__native_screen' == 1, "nomark", "")'
        local vce_kind `r(kind)'
        if "`vce_kind'" == "cluster" {
            local vcetype = 2
            local ncl = r(ndims)
            if `ncl' == 0 {
                di as error "creghdfe: cluster variable required with vce(cluster)"
                exit 198
            }
            if `ncl' > 10 {
                di as error "creghdfe: at most ten cluster variables are supported"
                exit 198
            }
            * Reported as reghdfe names them; a string variable or an
            * interaction is numbered first, as egen group() would
            forvalues d = 1/`ncl' {
                local cl_name_`d' `r(name_`d')'
                local cl_vars_`d' `r(vars_`d')'
                local cl_group_`d' = r(group_`d')
            }
            forvalues d = 1/`ncl' {
                local clustervar_orig `clustervar_orig' `cl_name_`d''
                if `cl_group_`d'' {
                    tempvar clustervar_numeric_`d'
                    quietly _ctools_group `cl_vars_`d'' if `touse', generate(`clustervar_numeric_`d'')
                    local clustervar `clustervar' `clustervar_numeric_`d''
                }
                else local clustervar `clustervar' `cl_vars_`d''
            }
        }
        else if "`vce_kind'" == "robust" {
            local vcetype = 1
        }
        else if inlist("`vce_kind'", "unadjusted", "ols") {
            * As in reghdfe: pweights need robust or clustered standard errors
            if `weight_type' == 3 {
                di as error "pweights do not work with vce(unadjusted), use a different vce()"
                exit 9
            }
            local vcetype = 0
        }
        else {
            di as error "creghdfe: unrecognized vce() option"
            exit 9
        }
    }

    * wildbootstrap(): it studentizes with the robust or cluster VCE; the
    * bootstrap clusters are the vce() cluster or bootcluster()
    local wb_bootvar
    local wb_bootname
    if `__wild' {
        if `vcetype' == 0 | `vcetype' >= 3 | `ncl' > 1 {
            di as error "creghdfe: wildbootstrap() needs vce(robust) or vce(cluster {it:clustvar})"
            exit 198
        }
        if `"`wb_bootcluster'"' != "" {
            _ctools_hdfe_vce, spec(`"cluster `wb_bootcluster'"') touse(`rs_ok') cmd(creghdfe)
            if r(ndims) != 1 {
                di as error "creghdfe: wildbootstrap(bootcluster()) takes one variable"
                exit 198
            }
            local wb_bootname `r(name_1)'
            local rs_vars `rs_vars' `r(name_1)'
            tempvar wb_boot
            if r(group_1) quietly _ctools_group `r(vars_1)' if `rs_ok', generate(`wb_boot')
            else quietly generate double `wb_boot' = `r(vars_1)' if `touse'
            local wb_bootvar `wb_boot'
        }
        else if `vcetype' == 2 local wb_bootname `clustervar_orig'
        if `vcetype' == 1 & "`wb_bootvar'" == "" & `weight_type' == 2 {
            di as error "creghdfe: wildbootstrap() draws one weight per observation under vce(robust); with fweights a row stands for several observations. Use bootcluster()"
            exit 198
        }
    }

    if "`rs_vars'" != "" {
        local rs_vars : list uniq rs_vars
        _ctools_hdfe_boot complete, touse(`touse') complete(`rs_ok') vars(`rs_vars') cmd(creghdfe)
    }

    * Parse variable list
    gettoken depvar indepvars : varlist

    * Save original depvar name for labeling (before ts expansion)
    local depvar_orig "`depvar'"
    * syntax writes a factor-variable depvar 1.foreign as i1.foreign
    if regexm("`depvar_orig'", "^i([0-9]+[bno]*[.].+)$") local depvar_orig = regexs(1)

    * Expand factor-variable and time-series operators on depvar (creates
    * a temporary variable if needed); it names one indicator (checked above)
    * (syntax has spelled out a plain name)
    if strpos("`depvar'", ".") {
        fvrevar `depvar'
        local depvar "`r(varlist)'"
    }

    * Factor-variable or time-series operators among the regressors; plain
    * names are their own expansion
    local __indepops = (strpos("`indepvars'", ".") | strpos("`indepvars'", "#"))

    * Expand factor variables to temporary numeric variables
    local __fvn_ok 0
    local __fvn_kept
    if "`indepvars'" != "" {
        * Plain i.f terms: the plugin builds the indicators from f and the
        * levels come from one plugin pass (_ctools_fvnative), not from
        * fvrevar and fvexpand (about 0.2 s each per term at 10M rows).
        * The bootstrap, wild bootstrap, savefe, fevce() and group() paths
        * read the regressors again, so they keep fvrevar's variables.
        if `__ctools_plugin_hdfe_fvlevels' & !`__bs' & !`__fe' & !`__wild' & !`__teams' & !`savefe' & ///
            strpos("`indepvars'", ".") {
            _ctools_fvnative `indepvars', touse(`touse') plugin(`__ctools_plugin') threads(`threads')
        }
        * Interactions: Stata names the terms from a few rows and the plugin
        * makes the products (_ctools_fvcross); on the paths above every
        * indicator becomes a variable too, as fvrevar's
        local __fvx_ok 0
        if !`__fvn_ok' & `__ctools_plugin_hdfe_fvlevels' & strpos("`indepvars'", "#") {
            local __fvx_all = cond(`__bs' | `__fe' | `__wild' | `__teams' | `savefe', "all", "")
            _ctools_fvcross `indepvars', touse(`touse') plugin(`__ctools_plugin') threads(`threads') `__fvx_all'
            if `__fvx_ok' {
                local __fvx_new
                forvalues __k = 1/`__fvx_n' {
                    tempvar __fvx_v
                    local __fvx_new `__fvx_new' `__fvx_v'
                }
                _ctools_fvcross_make `__fvx_new', vars(`__fvx_vars') src(`__fvx_src') touse(`touse') ///
                    plugin(`__ctools_plugin') threads(`threads')
            }
            if `__fvx_ok' & "`__fvx_all'" == "" {
                local __fvn_ok 1
                local __fvn_vars `__fvx_vars'
                local __fvn_names `__fvx_names'
                local __fvn_levels `__fvx_levels'
            }
        }
        if `__fvx_ok' & !`__fvn_ok' {
            local __indepvars_all `__fvx_vars'
            local coef_names_all `__fvx_names'
        }
        else if `__fvn_ok' {
            local __indepvars_all `__fvn_vars'
            local coef_names_all `__fvn_names'
        }
        else if !`__indepops' {
            local __indepvars_all `indepvars'
            local coef_names_all `indepvars'
        }
        else {
            * Expand factor variables to temp numeric vars
            fvrevar `indepvars' if `touse'
            local __indepvars_all "`r(varlist)'"

            * Get coefficient names (same count as fvrevar, one per level)
            fvexpand `indepvars' if `touse'
            local coef_names_all "`r(varlist)'"
        }

        * Base/omitted placeholders are not sent to the plugin, which also
        * detects collinearity (detect_collinearity)
        if `__fvn_ok' {
            * the level of each estimated term (-1: not an indicator)
            _ctools_fvsplit, names(`coef_names_all') vars(`__fvn_levels')
            local __fvn_kept "`r(vars)'"
        }
        if strpos(`"`coef_names_all'"', ".") {
            _ctools_fvsplit, names(`coef_names_all') vars(`__indepvars_all')
            local indepvars_expanded "`r(vars)'"
            local coef_names "`r(names)'"
            local coef_is_base "`r(base)'"
        }
        else {
            * no factor-variable terms: every term is estimated, as
            * _ctools_fvsplit would return (without its 0.25 ms)
            local indepvars_expanded : list retokenize __indepvars_all
            local coef_names : list retokenize coef_names_all
            local coef_is_base
            foreach __n of local coef_names {
                local coef_is_base `coef_is_base' 0
            }
        }

        * Build expanded varlist for plugin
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

    * group(): as reghdfe's ValidateGroups, the regression, cluster and
    * weight variables must be constant within each group, a group and an
    * individual identify an observation, and the regression sample is one
    * row per group (the first in group and individual order). With
    * individual(), __itouse marks every row of those groups and the plugin
    * gets the groups and individuals numbered.
    if `__teams' {
        if `__indiv' {
            if `weight_type' == 2 {
                di as error "fweights are incompatible with individual ids as there cannot be two observations for a given group-individual touple"
                exit 198
            }
            if `__bs' | `__fe' | `__wild' | "`groupvar'" != "" {
                di as error "creghdfe: vce(bootstrap), fevce(), wildbootstrap() and groupvar() are not available with individual()"
                if "`groupvar'" != "" di as error "Use compat(reghdfe) for groupvar() with individual()."
                exit 198
            }
        }
        markout `touse' `group_id' `individual_id'
        local __gvars
        if `"`varlist'"' != "" {
            fvrevar `varlist', list
            local __gvars `r(varlist)'
        }
        forvalues d = 1/`ncl' {
            local __gvars `__gvars' `cl_vars_`d''
        }
        if `vcetype' == 3 local __gvars `__gvars' `timevar'
        if `vcetype' == 4 local __gvars `__gvars' `clustervar'
        local __gvars : list uniq __gvars
        tempvar __itouse
        _creghdfe_groups, touse(`touse') itouse(`__itouse') group(`group_id') ///
            individual(`individual_id') vars(`__gvars') weightvar(`weight_var') weightexp(`"`exp'"')
        if `__indiv' {
            tempvar __gnum __inum
            quietly _ctools_group `group_id' if `__itouse', generate(`__gnum')
            quietly _ctools_group `individual_id' if `__itouse', generate(`__inum')
        }
    }

    * An empty sample (assert stops at the first observation in the sample)
    if `__no_marker' | `__fill_marker' local __empty = (_N == 0)
    else {
        capture assert !`touse', fast
        local __empty = (_rc == 0)
    }
    if `__empty' {
        * reghdfe stops with error(2001) here
        di as error "insufficient observations"
        exit 2001
    }

    * Identity and capabilities were checked before sample preparation.
    * Stata scopes plugin registrations to the calling ado program.
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    capture confirm number 0

    * Handle resid option - determine residual variable name
    local resid_varname ""
    local compute_resid = 0
    if "`__resid_name'" != "" | `__resid_default' {
        local compute_resid = 1
        if "`__resid_name'" != "" local resid_varname "`__resid_name'"
        else local resid_varname "_reghdfe_resid"
    }

    * Validate the entire output list before creating any destination.
    * As reghdfe, every run drops the variables __hdfe* that savefe saved
    * before, residuals without a name replace _reghdfe_resid, and
    * absorb(, replace) replaces the newvar= targets (their checks below
    * come first, so that a failed check leaves them)
    local output_names `resid_varname' `groupvar'
    if `savefe' {
        local output_names `output_names' `ext_saved'
    }
    local __replaced
    if `__resid_default' local __replaced _reghdfe_resid
    foreach __t of local __replace_targets {
        capture confirm variable `__t', exact
        if !_rc local __replaced `__replaced' `__t'
    }
    local fe_sevars
    local fe_nrepvars
    local fe_lbvars
    local fe_ubvars
    if `__fe' {
        * One output per saved factor (intercept or slope), named after
        * savefe's __hdfe#__ and __hdfe#__Slope#: __fese#__, __fese#__Slope#
        * (or sestub#, sestub#Slope#)
        local fe_nint = 0
        forvalues f = 1/`next' {
            local a = `ext_absvar_`f''
            if "`ext_slope_`f''" == "" local ++fe_nint
            local sfx : subinstr local ext_out_`f' "__hdfe`a'__" ""
            if "`fe_sestub'" != "" {
                local fe_sevars `fe_sevars' `fe_sestub'`a'`sfx'
                if `fe_nreps' local fe_nrepvars `fe_nrepvars' `fe_sestub'`a'`sfx'_nrep
                if `fe_ci' local fe_lbvars `fe_lbvars' `fe_sestub'`a'`sfx'_lb
                if `fe_ci' local fe_ubvars `fe_ubvars' `fe_sestub'`a'`sfx'_ub
            }
            else {
                * named after savefe's variables and replaced like them
                local fe_sevars `fe_sevars' __fese`a'__`sfx'
                if `fe_nreps' local fe_nrepvars `fe_nrepvars' __fenrep`a'__`sfx'
                if `fe_ci' local fe_lbvars `fe_lbvars' __felb`a'__`sfx'
                if `fe_ci' local fe_ubvars `fe_ubvars' __feub`a'__`sfx'
            }
        }
        local output_names `output_names' `fe_sevars' `fe_nrepvars' `fe_lbvars' `fe_ubvars' `fe_dse'
        if "`fe_sestub'" == "" {
            foreach __t in `fe_sevars' `fe_nrepvars' `fe_lbvars' `fe_ubvars' {
                capture confirm variable `__t', exact
                if !_rc local __replaced `__replaced' `__t'
            }
        }
    }
    if "`output_names'" != "" {
        * duplicates and names that must be new, then what is replaced
        local __checked
        foreach __v of local output_names {
            * Replacement targets still have to be legal variable names,
            * including any generated Slope# or bootstrap suffix.
            capture confirm name `__v'
            if _rc exit 198
            if !`: list __v in __replaced' & substr("`__v'", 1, 6) != "__hdfe" local __checked `__checked' `__v'
        }
        local __dups : list dups output_names
        if "`__dups'" != "" {
            di as error "ctools: duplicate output variable `: word 1 of `__dups''"
            exit 198
        }
        if "`__checked'" != "" _ctools_newvars `__checked'
    }
    * Every output is private until estimation, bootstrap and display have
    * succeeded. Inputs may themselves be replacement destinations.
    local __publish_names `output_names'
    local __publish_temps
    foreach __v of local __publish_names {
        tempvar __out
        local __publish_temps `__publish_temps' `__out'
        foreach __local in resid_varname groupvar fe_sevars fe_nrepvars fe_lbvars fe_ubvars fe_dse {
            local __mapped
            foreach __name of local `__local' {
                if "`__name'" == "`__v'" local __name `__out'
                local __mapped `__mapped' `__name'
            }
            local `__local' `__mapped'
        }
        forvalues __g = 1/`next' {
            if "`ext_out_`__g''" == "`__v'" local ext_out_`__g' `__out'
        }
    }
    * st_addvar initializes to missing without generate's expression pass.
    * Excluded observations in all optional outputs must remain missing.
    if `compute_resid' quietly mata: st_addvar("double", "`resid_varname'")

    * Set up parameters via Stata scalars (expected by C plugin)
    scalar __creghdfe_K = `nvars'           // depvar + indepvars
    scalar __creghdfe_G = `next'            // number of FE factors (intercepts and slopes)
    * i.f indicators the plugin builds: the level of each regressor in the
    * plugin varlist (-1: an ordinary variable)
    if "`__fvn_kept'" != "" {
        local __fvk : word count `__fvn_kept'
        matrix __creghdfe_fvlev = J(1, `__fvk', -1)
        forvalues __c = 1/`__fvk' {
            matrix __creghdfe_fvlev[1, `__c'] = `: word `__c' of `__fvn_kept''
        }
        scalar __creghdfe_fvspec = 1
        * the first regressor on the same variable, read once from Stata
        matrix __creghdfe_fvsrc = J(1, `__fvk', 0)
        forvalues __c = 2/`__fvk' {
            local __p : list posof "`: word `__c' of `indepvars_expanded''" in indepvars_expanded
            if `__p' < `__c' & `: word `__c' of `__fvn_kept'' >= 0 matrix __creghdfe_fvsrc[1, `__c'] = `__p'
        }
    }
    scalar __creghdfe_drop_singletons = ("`keepsingletons'" == "")
    scalar __creghdfe_verbose = ("`verbose'" != "")
    scalar __creghdfe_maxiter = `iterate'
    scalar __creghdfe_tolerance = `tolerance'
    scalar __creghdfe_standardize = ("`nostandardize'" == "")
    scalar __creghdfe_vce_type = `vcetype'
    scalar __creghdfe_compute_dof = 1
    scalar __creghdfe_df_a_nested = 0
    scalar __creghdfe_compute_resid = `compute_resid'
    scalar __creghdfe_has_weights = (`weight_type' > 0)
    scalar __creghdfe_weight_type = `weight_type'
    scalar __creghdfe_dof_adjust_type = `dof_adjust_type'
    scalar __creghdfe_dof_clusters = `dof_clusters'
    scalar __creghdfe_savefe = `savefe'
    * without _cons in e(b), the saved effects include the constant
    scalar __creghdfe_savefe_cons = ("`constant'" == "noconstant")
    scalar __creghdfe_compute_groupvar = ("`groupvar'" != "")
    scalar __creghdfe_use_quad = ("`quad'" != "")
    scalar __creghdfe_num_cluster = `ncl'
    scalar __creghdfe_dkraay_bw = `dkraay_bw'
    scalar __creghdfe_dof_continuous = strpos(" `dofmethods' ", " continuous ") > 0
    * transform() and acceleration() of reghdfe's MAP solver, and abort();
    * map: a solver option was given, so that iteration runs (the default
    * solves for the coefficients of the effects, see the help)
    scalar __creghdfe_transform = `__transform_code'
    scalar __creghdfe_acceleration = `__accel_code'
    scalar __creghdfe_abort = `__abort'
    scalar __creghdfe_map = `__map'

    * Build threads option string
    local threads_code ""
    if `threads' > 0 {
        local threads_code "threads(`threads')"
    }

    * Record setup time
    if `__lap' _ctools_lap __time_setup __ct_lap98 `__ct_lap98'

    * A cluster variable that is also an absorbed effect's variable is read
    * once: the plugin takes its values from that effect (1-based position)
    forvalues d = 1/`ncl' {
        local __clv : word `d' of `clustervar'
        local __clg = 0
        local __g = 0
        foreach __fv of local absorb {
            local ++__g
            if `__clg' == 0 & "`__fv'" == "`__clv'" & `vcetype' != 4 local __clg = `__g'
        }
        scalar __creghdfe_cl_fe_`d' = `__clg'
    }

    * Build varlist for plugin: depvar indepvars fe_vars [cluster_var] [weight_var] [resid_var]
    * Use expanded varlist (factor variables converted to temp numeric vars)
    local plugin_varlist `varlist_expanded' `absorb'
    if `vcetype' >= 2 {
        local plugin_varlist `plugin_varlist' `clustervar'
    }
    * Add weight variable to plugin varlist if using weights
    if `weight_type' > 0 {
        local plugin_varlist `plugin_varlist' `weight_var'
    }
    * Add residual variable to the plugin varlist if computing residuals
    if `compute_resid' {
        * Position in varlist = K + G + (1 if cluster) + (1 if weights) + 1
        local resid_var_pos = `nvars' + `next' + `ncl' + (`weight_type' > 0) + 1
        local plugin_varlist `plugin_varlist' `resid_varname'
        scalar __creghdfe_resid_var_idx = `resid_var_pos'
    }
    else {
        scalar __creghdfe_resid_var_idx = 0
    }

    * Handle groupvar - create variable and add to plugin varlist
    local groupvar_var_pos = 0
    if "`groupvar'" != "" {
        quietly mata: st_addvar("long", "`groupvar'")
        local groupvar_var_pos = `nvars' + `next' + `ncl' + (`weight_type' > 0) + `compute_resid' + 1
        local plugin_varlist `plugin_varlist' `groupvar'
        scalar __creghdfe_groupvar_idx = `groupvar_var_pos'
    }
    else {
        scalar __creghdfe_groupvar_idx = 0
    }

    * Handle savefe - create FE variables and add to plugin varlist
    if `savefe' {
        forval g = 1/`next' {
            quietly mata: st_addvar("double", "`ext_out_`g''")
            if `__fe' quietly gen double `: word `g' of `fe_sevars'' = .
            if `__fe' & `fe_nreps' quietly gen long `: word `g' of `fe_nrepvars'' = .
            if `__fe' & `fe_ci' quietly gen double `: word `g' of `fe_lbvars'' = .
            if `__fe' & `fe_ci' quietly gen double `: word `g' of `fe_ubvars'' = .
            local plugin_varlist `plugin_varlist' `ext_out_`g''
        }
        * First savefe var position
        local savefe_var_pos = `nvars' + `next' + `ncl' + (`weight_type' > 0) + `compute_resid' + ("`groupvar'" != "") + 1
        scalar __creghdfe_savefe_idx = `savefe_var_pos'
    }
    else {
        scalar __creghdfe_savefe_idx = 0
    }

    * The plugin returns the final sample after internal row removals: the
    * sample marker itself, in which it clears the rows it removes
    * (without a marker there is no sample variable either: nosample)
    local final_sample `touse'
    scalar __creghdfe_sample_prefilled = !`__no_marker'
    scalar __creghdfe_no_sample = `__no_marker'
    local plugin_varlist `plugin_varlist' `final_sample'
    local sample_idx = 0
    if !`__no_marker' local sample_idx : word count `plugin_varlist'
    scalar __creghdfe_sample_idx = `sample_idx'

    * vce(bootstrap): the resampling units and strata (numbered in sorted
    * order, as bsample orders them)
    scalar __creghdfe_bs_unit_idx = 0
    scalar __creghdfe_bs_strata_idx = 0
    if "`bs_unitvar'" != "" {
        local plugin_varlist `plugin_varlist' `bs_unitvar'
        scalar __creghdfe_bs_unit_idx = `: word count `plugin_varlist''
    }
    if "`bs_stratavar'" != "" {
        local plugin_varlist `plugin_varlist' `bs_stratavar'
        scalar __creghdfe_bs_strata_idx = `: word count `plugin_varlist''
    }

    * Slope variables of the extended absorbed effects, and the absorbed
    * effect each factor belongs to
    forvalues g = 1/`next' {
        scalar __creghdfe_slope_`g' = 0
        scalar __creghdfe_absvar_`g' = `ext_absvar_`g''
        if "`ext_slope_`g''" != "" {
            local plugin_varlist `plugin_varlist' `ext_slope_`g''
            scalar __creghdfe_slope_`g' = `: word count `plugin_varlist''
        }
    }

    * individual(): the group and individual numbers and the rows of the
    * groups (the plugin reads the individuals of each group from them)
    scalar __creghdfe_indiv = `__indiv'
    if `__indiv' {
        local plugin_varlist `plugin_varlist' `__gnum'
        scalar __creghdfe_indiv_gidx = `: word count `plugin_varlist''
        local plugin_varlist `plugin_varlist' `__inum'
        scalar __creghdfe_indiv_iidx = `: word count `plugin_varlist''
        local plugin_varlist `plugin_varlist' `__itouse'
        scalar __creghdfe_indiv_tidx = `: word count `plugin_varlist''
        scalar __creghdfe_indiv_mean = `__indiv_mean'
    }

    * The sample marker goes last, in place of if `touse': the plugin reads
    * it in parallel, where Stata answers an if one observation at a time
    local plugin_varlist `plugin_varlist' `touse'
    scalar __creghdfe_touse = !`__no_marker'
    scalar __creghdfe_screen = (`__native_screen' == 1)
    scalar __creghdfe_marker_all = cond(`__fill_marker', 2, `__all_rows')

    * Create matrix to store results (plugin will fill __creghdfe_V)
    local K_x = `nvars' - 1  // number of indepvars (excluding depvar)
    matrix __creghdfe_V = J(`K_x' + 1, `K_x' + 1, 0)
    matrix __creghdfe_V_psd = J(`K_x' + 1, `K_x' + 1, 0)

    * Validation hook: fail as Break would once the outputs exist
    if "$CTOOLS_creghdfe_fault" == "outputs" error 1

    * Stata's e(sample) post reads every observation (about 65 ms at 10M
    * rows). Where the post needs nothing the fit decides, the plugin's
    * fitstart returns once the sample is final, Stata posts e(sample) while
    * the fit goes on, and fitfinish collects it (ctools_async.h): no
    * factor-variable or time-series terms, which may need buildfvinfo or a
    * refit, no outputs written to the data (residuals, groupvar, savefe), no
    * bootstrap or wild bootstrap, no fweights (e(N) is their sum), and none
    * of the covariances that may need a positive semidefinite repair
    * (multi-way clusters, dkraay, conley). Below 100,000 rows the post
    * (about 6.5 ms per million rows) is not much longer than what the
    * thread and the second call cost: such fits, and those whose sample
    * turns out that small, finish in one call.
    local __async_n : word count `coef_names_all'
    local __async_cons = !("`constant'" == "noconstant" | !`any_intercept')
    local __async = ("`nosample'" == "" & !`__no_marker' & !`__bs' & !`__bsrun' & !`__wild' & ///
        "`resid_varname'" == "" & "`groupvar'" == "" & !`savefe' & !`__indiv' & !`__indepops' & ///
        `weight_type' != 2 & (`vcetype' <= 1 | (`vcetype' == 2 & `ncl' == 1)) & ///
        `__async_n' >= 1 & (`__async_cons' | `__async_n' > 1) & "$CTOOLS_creghdfe_async" != "off" & ///
        _N >= 100000)
    local __async_n = `__async_n' + `__async_cons'

    * Call the C plugin with full_regression subcommand
    if `__async' {
        capture noisily plugin call ctools_plugin `plugin_varlist', "creghdfe `threads_code' fitstart"
        local reg_rc = _rc
        local __async = 0
        if !`reg_rc' local __async = (scalar(__creghdfe_started) == 1)
        if "$CTOOLS_creghdfe_async" == "trace" global CTOOLS_creghdfe_async_last 0 0
        if `__async' {
            capture noisily _creghdfe_async, n(`__async_n') touse(`final_sample') ///
                depname(`depvar_orig') obs(`=scalar(__creghdfe_N)') threads(`threads_code') `verbose'
            local reg_rc = _rc
            * (for tests: whether the fit overlapped, and its stalls)
            if "$CTOOLS_creghdfe_async" == "trace" & !`reg_rc' ///
                global CTOOLS_creghdfe_async_last 1 `=scalar(__creghdfe_async_stalls)'
            if `reg_rc' {
                * as below, with the sample now in e(sample)
                if `reg_rc' == 498 & `vcetype' == 2 {
                    local __cl_i = 0
                    foreach __cl_v of local clustervar {
                        local ++__cl_i
                        quietly summarize `__cl_v' if e(sample), meanonly
                        if r(N) > 0 & r(min) == r(max) {
                            local __cl_name : word `__cl_i' of `clustervar_orig'
                            di as error "creghdfe: cluster variable `__cl_name' has only one retained cluster"
                        }
                    }
                }
                ereturn clear
                capture plugin call ctools_plugin, "creghdfe fitdrop"
                _ctools_cleanup creghdfe
                di as error "Error in regression (rc=`reg_rc')"
                exit `reg_rc'
            }
        }
    }
    else {
        capture noisily plugin call ctools_plugin `plugin_varlist', ///
            "creghdfe `threads_code' full_regression`=cond(`__bsrun' | `__wild', " retain", "")'"
        local reg_rc = _rc
    }
    if !`reg_rc' {
        * a plugin that did not update the marker would leave the dropped
        * rows in e(sample)
        capture confirm scalar __creghdfe_marked
        * and one that did not build the i.f indicators would have
        * regressed on the factor variables themselves
        if !_rc & "`__fvn_kept'" != "" capture confirm scalar __creghdfe_fvdone
        * (and one that did not fill the marker would have read it unfilled)
        if !_rc & `__fill_marker' capture confirm scalar __creghdfe_marker_filled
        if _rc {
            di as error "creghdfe: rebuild the ctools plugin alongside the ado files"
            local reg_rc = 601
        }
    }
    if `reg_rc' {
        if `reg_rc' == 498 & `vcetype' == 2 {
            local __cl_i = 0
            foreach __cl_v of local clustervar {
                local ++__cl_i
                quietly summarize `__cl_v' if `touse', meanonly
                if r(N) > 0 & r(min) == r(max) {
                    local __cl_name : word `__cl_i' of `clustervar_orig'
                    di as error "creghdfe: cluster variable `__cl_name' has only one retained cluster"
                }
            }
        }
        _ctools_cleanup creghdfe
        di as error "Error in regression (rc=`reg_rc')"
        exit `reg_rc'
    }

    * Record plugin call time
    if `__lap' _ctools_lap __time_plugin_call __ct_lap98 `__ct_lap98'

    * Retrieve results from scalars set by C plugin
    local N_final = scalar(__creghdfe_N)
    local num_singletons = scalar(__creghdfe_num_singletons)

    * Factor variables were expanded on the sample before singleton removal.
    * As reghdfe (which expands after its singleton pass), refit on the final
    * sample when that changes the terms, e.g. a level or the base level that
    * occurs only on singleton rows. Singletons are a fixed point, so the
    * refit drops none; it reports the first run's count.
    if `num_singletons' > 0 & `__indepops' & "`__refit_sample'" == "" {
        local __names_final
        if `__fvn_ok' {
            * the same terms' levels on the final sample (one plugin pass)
            local __fvn_save_kept `__fvn_kept'
            _ctools_fvnative `indepvars', touse(`final_sample') plugin(`__ctools_plugin') threads(`threads')
            if `__fvn_ok' local __names_final `__fvn_names'
            local __fvn_ok 1
            local __fvn_kept `__fvn_save_kept'
        }
        if "`__names_final'" == "" & `__ctools_plugin_hdfe_fvlevels' & strpos("`indepvars'", "#") {
            _ctools_fvcross `indepvars', touse(`final_sample') plugin(`__ctools_plugin') threads(`threads') namesonly
            if `__fvx_ok' local __names_final `__fvx_names'
        }
        if "`__names_final'" == "" {
            fvexpand `indepvars' if `final_sample'
            local __names_final `r(varlist)'
        }
        if "`__names_final'" != "`coef_names_all'" {
            if "`resid_varname'" != "" drop `resid_varname'
            if "`groupvar'" != "" drop `groupvar'
            if `savefe' {
                forvalues g = 1/`next' {
                    drop `ext_out_`g''
                }
            }
            * fevce(bootstrap)'s outputs were created with savefe's; the refit
            * creates them again
            if `__fe' drop `fe_sevars' `fe_nrepvars' `fe_lbvars' `fe_ubvars'
            _ctools_cleanup creghdfe
            * individual(): the refit keeps every row of the groups kept
            local __refit_var `final_sample'
            if `__indiv' {
                tempvar __refit_var
                quietly generate byte `__refit_var' = 0
                _creghdfe_group_sample `__gnum' `final_sample' `__refit_var'
            }
            global CTOOLS_creghdfe_refit_ "`__refit_var' `num_singletons'"
            _creghdfe_impl `__creghdfe_args'
            exit
        }
    }

    * wildbootstrap(): before the pairs replicates of fevce(), which then
    * reuse the fit the plugin keeps
    if `__wild' {
        _creghdfe_wild, reps(`wb_reps') type(`wb_type') null(`wb_null') ptype(`wb_ptype_code') ///
            enumerate(`wb_enumerate') partialled(`=("`wb_fedgp'" == "partialled")') ci(`wb_ci') ///
            level(`wb_level') dots(`wb_dots') names(`coef_names') coefs(`wb_coefs') ///
            seed(`"`wb_seed'"') threads(`"`threads_code'"') ///
            vcevar(`=cond(`vcetype' == 2, "`clustervar'", "")') bootvar(`wb_bootvar') ///
            keep(`__fe') projected(`wb_projected')
        local wb_rngstate `"`r(rngstate)'"'
        local wb_test `r(test)'
        local wb_B = r(reps)
        local wb_enum = r(enumerated)
        local wb_C = r(C)
        local wb_path = r(path)
    }

    * vce(bootstrap): the replicates, in chunks, so that the dots advance and
    * Break is honored between them (the plugin keeps the fit meanwhile)
    if `__bsrun' {
        if "`fe_dse'" != "" quietly gen double `fe_dse' = .
        local bs_savetmp
        if `"`bs_save_file'"' != "" tempfile bs_savetmp
        _creghdfe_bootstrap, reps(`bs_reps') seed(`"`bs_seed'"') draws(`bs_draws') ///
            dots(`bs_dots') level(`bs_level') mse(`bs_mse') threads(`"`threads_code'"') ///
            coef(`__bs') fe(`__fe') fevars(`fe_sevars' `fe_nrepvars' `fe_lbvars' `fe_ubvars' `fe_dse') ///
            nfe(`next') nreps(`=0`fe_nreps'') ci(`=0`fe_ci'') dse(`=("`fe_dse'" != "")') ///
            bsdraws(`bs_bsdraws') savefile(`"`bs_savetmp'"') every(`bs_save_every') ///
            `=cond("`bs_strata'" != "" & "`bs_unitvar'" == "", "strataobs", "")'
        local bs_rngstate `"`r(rngstate)'"'
        local bs_nunits = scalar(__creghdfe_bs_U)
        local bs_nstrata = scalar(__creghdfe_bs_S)
    }
    if "`__refit_singletons'" != "" local num_singletons = `__refit_singletons'

    local K_keep = scalar(__creghdfe_K_keep)
    local df_a = scalar(__creghdfe_df_a)
    capture local num_iters = scalar(__creghdfe_iterations)
    if _rc != 0 local num_iters = 1
    * abort(0) after iterate() iterations without convergence: as reghdfe,
    * e(converged) is 0, and its MAP solver then reports no iterations
    capture local __converged = scalar(__creghdfe_converged)
    if _rc local __converged = 1
    if !`__converged' & "`__technique'" == "map" local num_iters = 0

    * Get number of levels and nested status for each FE (computed by C plugin)
    local df_a_nested = 0
    forval g = 1/`next' {
        capture local fe_levels_`g' = scalar(__creghdfe_num_levels_`g')
        if _rc != 0 local fe_levels_`g' = .

        * Get nested status from C plugin (replaces slow egen-based check)
        capture local fe_nested_`g' = scalar(__creghdfe_fe_nested_`g')
        if _rc != 0 local fe_nested_`g' = 0

        * Accumulate df_a_nested
        if `fe_nested_`g'' == 1 {
            local df_a_nested = `df_a_nested' + `fe_levels_`g''
        }
    }

    * Record post-processing time (nested FE now computed in C plugin)
    if `__lap' _ctools_lap __time_postproc __ct_lap98 `__ct_lap98'

    * Adjust df_a for nested FEs
    local df_a_adjusted = `df_a' - `df_a_nested'
    if `df_a_adjusted' < 0 {
        local df_a_adjusted = 0
    }

    * Calculate R-squared and adjusted R-squared
    * Use scalars for precision-critical computations to avoid local precision loss
    tempname cr_rss cr_tss cr_tss_w cr_mss cr_mss_w
    scalar `cr_rss' = scalar(__creghdfe_rss)
    scalar `cr_tss' = scalar(__creghdfe_tss)
    scalar `cr_tss_w' = scalar(__creghdfe_tss_within)
    local r2 = 1 - scalar(`cr_rss') / scalar(`cr_tss')
    local r2_within = 1 - scalar(`cr_rss') / scalar(`cr_tss_w')
    local df_m = `K_keep'

    * df_r depends on VCE type:
    * - For unadjusted/robust: N - K - df_a
    * - For cluster: min(num_clusters - 1, N - K - df_a) (like reghdfe)
    local df_r_ols_base = `N_final' - `K_keep' - `df_a_adjusted'
    if `vcetype' == 2 | `vcetype' == 3 {
        * Cluster VCE: df_r = min(num_clusters - 1, df_r_ols), with the
        * fewest clusters of any dimension (the time periods for dkraay)
        * reghdfe uses the minimum to ensure internal consistency
        local num_clusters = scalar(__creghdfe_N_clust)
        local nclust_list
        forvalues d = 1/`ncl' {
            local nclust_list `nclust_list' `=scalar(__creghdfe_N_clust_`d')'
        }
        local df_r_cluster = `num_clusters' - 1
        if `df_r_ols_base' < `df_r_cluster' {
            local df_r = `df_r_ols_base'
        }
        else {
            local df_r = `df_r_cluster'
        }
    }
    else {
        * Unadjusted or robust: df_r = N - K - df_a
        local df_r = `df_r_ols_base'
    }
    * A saturated model has no residual degrees of freedom, as in reghdfe
    if `df_r' < 0 {
        local df_r = 0
    }

    * R2_a and RMSE use df_r adjusted for nested FEs (like reghdfe)
    * used_df_r = N - df_a - df_m - df_a_nested
    * (both missing or rss itself without residual degrees of freedom)
    local df_r_ols = `N_final' - `df_a_adjusted' - `K_keep' - `df_a_nested'
    local r2_a = 1 - (scalar(`cr_rss')/`df_r_ols') / (scalar(`cr_tss')/(`N_final'-`any_intercept'))
    local rmse = cond(`df_r_ols' == 0, sqrt(scalar(`cr_rss')), sqrt(scalar(`cr_rss') / `df_r_ols'))
    * reghdfe's r2_a_within, ll and ll_0
    local r2_a_within = 1 - (scalar(`cr_rss')/`df_r_ols') / (scalar(`cr_tss_w')/(`df_r_ols' + `K_keep'))
    local ll = -0.5 * `N_final' * (1 + ln(2*_pi) + ln(scalar(`cr_rss') / `N_final'))
    local ll_0 = -0.5 * `N_final' * (1 + ln(2*_pi) + ln(scalar(`cr_tss_w') / `N_final'))

    * Calculate F-statistic
    * For unadjusted VCE: use traditional MSS/MSE formula with within-group variation
    * For robust/cluster VCE: use Wald test F = b'*V^-1*b / k
    * e(mss) = TSS - RSS (total model sum of squares for reporting)
    * But F uses within-group MSS = tss_within - rss
    scalar `cr_mss' = scalar(`cr_tss') - scalar(`cr_rss')
    scalar `cr_mss_w' = scalar(`cr_tss_w') - scalar(`cr_rss')

    * e(b) and e(V) as reghdfe posts them: every term in order, with zeros for
    * omitted regressors (o. prefix) and for factor-variable base levels
    tempname b V b_kept
    _ctools_ebv `b' `V', names(`coef_names_all') base(`coef_is_base') ///
        stub(__creghdfe) kkeep(`K_keep') vmatrix(__creghdfe_V) cons(__creghdfe_cons) kept(`b_kept')
    * HDFE-27: reghdfe's PSD correction of multi-way clustered and dkraay
    * covariances can leave e(V) indefinite, and Stata's ereturn post then
    * sets it to zero or keeps it depending on rounding. In that case the
    * plugin also returns a positive semidefinite version with the same
    * coefficient block, posted only when reghdfe's would be set to zero.
    local __psd = 0
    capture local __psd = !`__bs' & scalar(__creghdfe_psd_made) == 1
    if `__psd' != 1 local __psd = 0
    if `__psd' {
        tempname V_psd __b_psd
        _ctools_ebv `__b_psd' `V_psd', names(`coef_names_all') base(`coef_is_base') ///
            stub(__creghdfe) kkeep(`K_keep') vmatrix(__creghdfe_V_psd) cons(__creghdfe_cons)
    }
    if `__bs' {
        * e(V_modelbased) is the fit's own covariance; e(V) and the bootstrap
        * vectors take the same layout (zeros for omitted and base terms)
        tempname V_mb
        matrix `V_mb' = `V'
        local __ebv names(`coef_names_all') base(`coef_is_base') stub(__creghdfe) ///
            kkeep(`K_keep') cons(__creghdfe_cons)
        tempname __bx __bd __D
        _ctools_ebv `__bx' `V', `__ebv' vmatrix(__creghdfe_bs_V)
        foreach __v in b se bias z0 {
            tempname bs_`__v'
            matrix `__D' = diag(__creghdfe_bs_`__v')
            _ctools_ebv `__bx' `__bd', `__ebv' vmatrix(`__D')
            matrix `bs_`__v'' = vecdiag(`__bd')
        }
        foreach __v in ci_normal ci_percentile ci_bc {
            tempname bs_`__v'
            forvalues __r = 1/2 {
                matrix `__D' = diag(__creghdfe_bs_`__v'[`__r', 1...])
                _ctools_ebv `__bx' `__bd', `__ebv' vmatrix(`__D')
                matrix `bs_`__v'' = nullmat(`bs_`__v'') \ vecdiag(`__bd')
            }
        }
        * As _bs_sum: a term that is zero in every replicate has no
        * bias-corrected interval or z0
        forvalues __j = 1/`=colsof(`b')' {
            if `V'[`__j', `__j'] == 0 & `b'[1, `__j'] == 0 {
                matrix `bs_z0'[1, `__j'] = .
                matrix `bs_ci_bc'[1, `__j'] = .
                matrix `bs_ci_bc'[2, `__j'] = .
            }
        }
    }

    * saving(): the replicate file's column of each e(b) term (0 for terms
    * fixed at zero), by the layout of e(b)
    if `"`bs_save_file'"' != "" {
        tempname bs_map __smv __smx __smV
        local __Kb = `K_keep' + 1
        matrix `__smv' = J(1, `__Kb', 0)
        forvalues __k = 1/`__Kb' {
            matrix `__smv'[1, `__k'] = `__k'
        }
        matrix `__smv' = diag(`__smv')
        _ctools_ebv `__smx' `__smV', names(`coef_names_all') base(`coef_is_base') stub(__creghdfe) ///
            kkeep(`K_keep') cons(__creghdfe_cons) vmatrix(`__smv')
        matrix `bs_map' = vecdiag(`__smV')
    }

    * Label the residual variable (already filled by C plugin)
    if "`resid_varname'" != "" {
        label var `resid_varname' "Residuals"
    }

    * Label the groupvar variable (mobility group identifier), as reghdfe
    * labels the groups of the first pair of absorbed effects not nested in
    * the clusters. Where reghdfe forms no such pair (effects nested in the
    * clusters, dofadjustments() without mobility groups) it creates no
    * variable, and neither does creghdfe.
    if "`groupvar'" != "" {
        if scalar(__creghdfe_groupvar_created) == 0 {
            drop `groupvar'
        }
        else if scalar(__creghdfe_groupvar_fe2) > 0 {
            local __fe1 : word `=scalar(__creghdfe_groupvar_fe1)' of `ext_names'
            local __fe2 : word `=scalar(__creghdfe_groupvar_fe2)' of `ext_names'
            label var `groupvar' "Mobility group between `__fe1' and `__fe2'"
        }
        else label var `groupvar' "Mobility group"
    }

    * Label the savefe variables (fixed effect estimates)
    if `savefe' {
        forval g = 1/`next' {
            local fevar `ext_label_`g''
            label var `ext_out_`g'' "FE for `fevar'"
            if `__fe' label var `: word `g' of `fe_sevars'' "Bootstrap SE of FE for `fevar'"
            if `__fe' & `fe_nreps' label var `: word `g' of `fe_nrepvars'' "Replicates estimating FE for `fevar'"
            if `__fe' & `fe_ci' label var `: word `g' of `fe_lbvars'' "Bootstrap lower bound of FE for `fevar'"
            if `__fe' & `fe_ci' label var `: word `g' of `fe_ubvars'' "Bootstrap upper bound of FE for `fevar'"
        }
    }

    * The Wald F-statistic of all kept regressors, computed by the plugin as
    * reghdfe computes it for every VCE (in the units of the standardized
    * regression; missing when V is rank deficient: too few clusters, a
    * perfect fit, a saturated model)
    local F = scalar(__creghdfe_F)

    * noconstant: as reghdfe, _cons is not reported (the constant is still
    * absorbed with the fixed effects); without an absorbed intercept there
    * is no constant
    if ("`constant'" == "noconstant" | !`any_intercept') & colsof(`b') > 1 {
        local __kb = colsof(`b') - 1
        matrix `b' = `b'[1, 1..`__kb']
        matrix `V' = `V'[1..`__kb', 1..`__kb']
        if `__bs' {
            matrix `V_mb' = `V_mb'[1..`__kb', 1..`__kb']
            foreach __v in b se bias z0 ci_normal ci_percentile ci_bc {
                matrix `bs_`__v'' = `bs_`__v''[1..., 1..`__kb']
            }
        }
        if `"`bs_save_file'"' != "" matrix `bs_map' = `bs_map'[1, 1..`__kb']
    }

    * Record results building time
    if `__lap' _ctools_lap __time_build __ct_lap98 `__ct_lap98'

    * Post results. With factor variables, buildfvinfo lets margins check
    * estimability, as after reghdfe. Without it the coefficient table also
    * lists base levels as "0 (empty)" and pwcompare takes the design as
    * balanced, so a full-rank design needs it too.
    local bfv
    * Overlapped fits exclude factor and time-series terms.
    if !`__async' {
        _ms_op_info `b'
        if r(fvops) local bfv buildfvinfo
    }
    * HDFE-27: a trial post (no e(sample)) tells whether Stata keeps
    * reghdfe's indefinite e(V); when it would be set to zero, the PSD version
    * is posted instead. Without a constant the coefficient block is PSD.
    if `__psd' {
        if colsof(`V') != colsof(`V_psd') local __psd = 0
    }
    if `__psd' {
        tempname __b_try __V_try
        matrix `__b_try' = `b'
        matrix `__V_try' = `V'
        capture quietly ereturn post `__b_try' `__V_try'
        local __vzero = 0
        if !_rc mata: st_local("__vzero", strofreal(allof(st_matrix("e(V)"), 0) & !allof(st_matrix("`V'"), 0)))
        if `__vzero' {
            matrix `V' = `V_psd'
            di as text "Note: covariance repaired to be positive semidefinite; the constant's variance may differ from reghdfe."
        }
        ereturn clear
    }
    * As reghdfe: a coefficient with zero b and zero variance is omitted
    _ms_findomitted `b' `V'
    * nosample: no e(sample), as reghdfe
    local __esample esample(`final_sample')
    if "`nosample'" != "" local __esample
    * (an overlapped fit has posted e(sample) already: _creghdfe_async)
    if `__async' ereturn repost b = `b' V = `V', rename
    else if ("`constant'" == "noconstant" | !`any_intercept') & "`coef_names_all'" == "" & `K_keep' == 0 {
        ereturn post, `__esample' depname(`depvar_orig') obs(`N_final')
    }
    else if "`bfv'" != "" & "`nosample'" == "" & `__ctools_plugin_hdfe_fvlevels' {
        * buildfvinfo on rows that hold every combination of the factor
        * variables, when that gives the whole sample's information
        scalar __ctools_fvx_nhrows = 0
        _ctools_fvpost_setup `indepvars', stub(__ctools_fvx) names(`: word count `coef_names_all'')
        if `__fvh_ok' {
            capture program ctools_plugin, plugin using("`__ctools_plugin'")
            capture plugin call ctools_plugin `__fvh_append' `final_sample', "fvlevels rows `threads_code'"
            if _rc scalar __ctools_fvx_nhrows = 0
        }
        _ctools_fvpost `b' `V', touse(`final_sample') stub(__ctools_fvx) terms(`indepvars') ///
            depname(`depvar_orig') obs(`N_final')
        _ctools_fvcross_drop
    }
    else ereturn post `b' `V', `__esample' depname(`depvar_orig') obs(`N_final') `bfv'
    * The weights, which margins and other postestimation commands reuse
    if "`weight'" != "" {
        ereturn local wtype "`weight'"
        ereturn local wexp `"`__exp_typed'"'
    }

    * Store additional e() results
    ereturn scalar N = `N_final'
    ereturn scalar df_m = `df_m'
    * Bootstrap inference is z-based, as after vce(bootstrap): no e(df_r)
    if !`__bs' ereturn scalar df_r = `df_r'
    ereturn scalar r2 = `r2'
    ereturn scalar r2_within = `r2_within'
    ereturn scalar r2_a = `r2_a'
    ereturn scalar rmse = `rmse'
    ereturn scalar rss = scalar(`cr_rss')
    ereturn scalar mss = scalar(`cr_mss')
    ereturn scalar tss = scalar(`cr_tss')
    ereturn scalar tss_within = scalar(`cr_tss_w')
    ereturn scalar df_a = `df_a_adjusted'
    ereturn scalar df_a_nested = `df_a_nested'
    if !`__bs' ereturn scalar F = `F'
    ereturn scalar rank = `df_m'
    ereturn scalar num_singletons = `num_singletons'
    ereturn scalar drop_singletons = ("`keepsingletons'" == "")
    ereturn scalar N_full = `N_final' + `num_singletons'
    * Likelihood, fit and solver results reghdfe posts
    ereturn scalar r2_a_within = `r2_a_within'
    ereturn scalar ll = `ll'
    ereturn scalar ll_0 = `ll_0'
    ereturn scalar sumweights = scalar(__creghdfe_sumweights)
    ereturn scalar ic = `num_iters'
    ereturn scalar converged = `__converged'
    ereturn scalar report_constant = ("`constant'" != "noconstant") & `any_intercept'

    * The absorbed effects and their intercepts and slopes, the absorbed
    * degrees of freedom table and the covariance labels, as reghdfe posts
    * them; the model without absorb() absorbs _cons
    local extended
    if `__noabsorb' {
        ereturn local absorb ""
        local absvars _cons
    }
    else {
        ereturn local absorb `"`absorb_names'"'
        local absvars `"`absorb_names'"'
        local extended extended(`ext_names')
    }
    local vcename = cond(`vcetype'==0, "unadjusted", cond(`vcetype'==1, "robust", cond(`vcetype'==2, "cluster", cond(`vcetype'==3, "dkraay", "conley"))))
    local cluster_post
    if `vcetype' == 2 | `vcetype' == 3 {
        local cluster_post clustvars(`clustervar_orig') nclust(`nclust_list')
    }
    * individual(): the individual effect's row of e(dof_table), in its
    * place among the absorbed effects: its individuals, none counted as
    * redundant, and that count marked inexact, as reghdfe reports them
    if `__indiv' {
        forvalues g = `next'(-1)`=`__indiv_pos' + 1' {
            foreach s in num_levels fe_redundant fe_exact fe_nested {
                scalar __creghdfe_`s'_`=`g' + 1' = scalar(__creghdfe_`s'_`g')
            }
        }
        local __p = `__indiv_pos' + 1
        scalar __creghdfe_num_levels_`__p' = scalar(__creghdfe_indiv_levels)
        scalar __creghdfe_fe_redundant_`__p' = 0
        scalar __creghdfe_fe_exact_`__p' = 0
        scalar __creghdfe_fe_nested_`__p' = 0
        local __ext
        forvalues g = 1/`__indiv_pos' {
            local __ext `__ext' `: word `g' of `ext_names''
        }
        local __ext `__ext' `__indiv_name'
        forvalues g = `=`__indiv_pos' + 1'/`next' {
            local __ext `__ext' `: word `g' of `ext_names''
        }
        local extended extended(`__ext')
    }
    _ctools_hdfe_post, stub(__creghdfe) absvars(`absvars') nhdfe(`nfe') vce(`vcename') ///
        `extended' dofmethod(`dofmethods') `cluster_post' reghdfenames
    if `vcetype' >= 2 {
        ereturn local title3 "Statistics robust to heteroskedasticity"
    }
    if `vcetype' == 3 {
        ereturn local title4 "and autocorrelation (Driscoll-Kraay)"
        ereturn scalar dkraay_bw = scalar(__creghdfe_dkraay_bw)
    }
    if `vcetype' == 4 {
        _ctools_conley_post, prefix(__creghdfe_) lat(`conley_lat') lon(`conley_lon') ///
            time(`conley_time') panel(`conley_panel') kernel(`conley_kernel') ///
            method(`conley_method') cutoff(`conley_cutoff') lag(`conley_lag') ///
            lagdist(`conley_lagdist') hac(`conley_hac')
    }
    * reghdfe calls the unadjusted VCE ols
    if `vcetype' == 0 & !`__bs' ereturn local vce "ols"
    if `__fe' {
        if "`fe_dse'" != "" label var `fe_dse' "Bootstrap SE of the summed fixed effects"
        _creghdfe_fe_post, sevars(`fe_sevars') nrepvars(`fe_nrepvars') dse(`fe_dse') ///
            lbvars(`fe_lbvars') ubvars(`fe_ubvars') level(`bs_level') ///
            absvars(`ext_names') nint(`fe_nint') rngstate(`"`bs_rngstate'"') draws(`bs_draws') ///
            cluster(`bs_cluster') strata(`bs_strata')
    }
    if `__bs' {
        _creghdfe_bootstrap_post, vmb(`V_mb') bsb(`bs_b') bsse(`bs_se') bsbias(`bs_bias') ///
            bsz0(`bs_z0') cinormal(`bs_ci_normal') cipercentile(`bs_ci_percentile') ///
            cibc(`bs_ci_bc') level(`bs_level') rngstate(`"`bs_rngstate'"') ///
            cluster(`bs_cluster_name') strata(`bs_strata') draws(`bs_draws') ///
            command(`"creghdfe `__creghdfe_args'"') dfm(`df_m') mse(`bs_mse')
    }
    if `__wild' {
        _creghdfe_wild_post, test(`wb_test') names(`coef_names') method(`=cond(`wb_null', "wcr", "wcu")') ///
            type(`wb_type') ptype(`wb_ptype') reps(`wb_B') enum(`wb_enum') nclust(`wb_C') ///
            level(`wb_level') path(`wb_path') ci(`wb_ci') bootclust(`wb_bootname') ///
            rngstate(`"`wb_rngstate'"')
    }
    if `"`bs_save_file'"' != "" {
        local __nclust
        local __nstrata
        if "`bs_unitvar'" != "" local __nclust `bs_nunits'
        if "`bs_strata'" != "" local __nstrata `bs_nstrata'
        _ctools_hdfe_boot savefinish, tmp(`"`bs_savetmp'"') file(`"`bs_save_file'"') map(`bs_map') ///
            `bs_save_double' `bs_save_replace' command(`"creghdfe `__creghdfe_args'"') ///
            seed(`"`bs_rngstate'"') n(`N_final') cluster(`bs_cluster_name') nclust(`__nclust') ///
            strata(`bs_strata') nstrata(`__nstrata') cmdname(creghdfe)
    }
    ereturn local model "ols"
    ereturn local marginsnotok "Residuals SCore"
    ereturn local title "HDFE Linear regression"
    ereturn local title2 = "Absorbing `nfe' HDFE " + cond(`nfe' > 1, "groups", "group")
    ereturn local depvar "`depvar_orig'"
    * As reghdfe: the regressors partialled out (base levels left out,
    * levels in bn form) and _cons when it is reported
    local __indep
    local __k = 0
    foreach __n of local coef_names_all {
        local ++__k
        if `: word `__k' of `coef_is_base'' continue
        local __parts : subinstr local __n "#" " ", all
        local __t
        foreach __p of local __parts {
            if regexm("`__p'", "^([0-9]+)[bno]*([LFDS0-9]*)[.](.+)$") {
                local __p = regexs(1) + "bn" + regexs(2) + "." + regexs(3)
            }
            local __t = cond("`__t'" == "", "`__p'", "`__t'#`__p'")
        }
        local __indep `__indep' `__t'
    }
    if e(report_constant) local __indep `__indep' _cons
    ereturn local indepvars "`__indep'"
    if "`resid_varname'" != "" {
        ereturn local resid "`resid_varname'"
    }
    ereturn local predict "creghdfe_p"
    * estat (summarize, vce, ic with e(df_m) + 1 degrees of freedom) and
    * the absorbed-degrees-of-freedom footnote of prefix displays, as reghdfe
    ereturn local estat_cmd "_creghdfe_estat"
    ereturn local footnote "_creghdfe_footnote"
    ereturn local cmd "creghdfe"
    ereturn local cmdline "creghdfe `0'"

    * Record ereturn posting time
    if `__lap' _ctools_lap __time_ereturn __ct_lap98 `__ct_lap98'

    * Display singleton and convergence messages (before header, like reghdfe)
    if `num_singletons' > 0 & !`__quiet' {
        di as text "(dropped " as result `num_singletons' as text " singleton observations)"
    }
    * reghdfe warns of Kaczmarz with conjugate gradient (with more than one
    * absorbed effect), and runs it
    if `__kcg' & `nfe' > 1 di as error "(WARNING: convergence is {bf:unlikely} with transform=kaczmarz and accel=CG)"
    * reghdfe's LSMR and LSQR warn when they stop at iterate() under abort(0)
    if !`__converged' & "`__technique'" != "map" & `__verbose_level' >= 0 {
        di as error "convergence not achieved in " strtrim(string(`num_iters', "%8.0fc")) " iterations (stop code=13); try increasing maxiter() or decreasing tol()."
    }
    * reghdfe shows the convergence line only at the default verbosity
    if `__verbose_level' == 0 di as text `"({browse "http://scorreia.com/research/hdfe.pdf":MWFE estimator} converged in "' as result `num_iters' as text " iterations)"
    * reghdfe's notes on the regressors it omits, and its warning when the
    * fixed effects explain the dependent variable (which is then zeroed),
    * after the convergence line, as there
    local __coltol = min(1e-6, `tolerance'/10)
    if scalar(__creghdfe_depvar_explained) == 1 & !`__quiet' {
        di as text "warning: dependent variable {res}`depvar_orig'{txt} is likely perfectly explained by the fixed effects (tol =" %3.1e `__coltol' ")"
    }
    local __k = 0
    foreach __v of local coef_names {
        local ++__k
        if `__quiet' continue
        if scalar(__creghdfe_fe_collinear_`__k') == 1 {
            di as text "note: {res}`__v'{txt} is probably collinear with the fixed effects (all partialled-out values are close to zero; tol =" %3.1e `__coltol' ")"
        }
        else if scalar(__creghdfe_collinear_`__k') == 1 {
            di as text "note: {res}`__v'{txt} omitted because of collinearity"
        }
    }
    * reghdfe's warnings from the covariance step: a dkraay bandwidth beyond
    * the time periods, and the eigenvalue correction of a multi-way
    * clustered covariance
    if `vcetype' == 3 & !`__quiet' {
        if `dkraay_bw' > scalar(__creghdfe_N_clust) {
            di as text "Warning: bandwidth `dkraay_bw' too large for `=scalar(__creghdfe_N_clust)' time periods; reducing to `=scalar(__creghdfe_N_clust)'"
        }
    }
    if `vcetype' == 2 & `ncl' > 1 & !`__quiet' {
        if scalar(__creghdfe_psd_fixed) == 1 di as text "Warning: VCV matrix was non-positive semi-definite; adjustment from Cameron, Gelbach & Miller applied."
    }
    * reghdfe's warning when the F test cannot be computed (a rank-deficient
    * covariance matrix: too few clusters, collinear regressors)
    if !`__bs' & `df_m' > 0 & missing(`F') & !`__quiet' {
        di as text "warning: missing F statistic; dropped variables due to collinearity or too few clusters"
    }

    * Header, coefficient table and absorbed degrees of freedom, as replay
    * shows them
    _creghdfe_show, `header' `table' `footnote' `nowildtable' `diopts'

    * Record display time and compute total
    if `__lap' _ctools_lap __time_display __ct_lap98 `__ct_lap98'
    if `__lap' local __time_total = `__time_setup' + `__time_plugin_call' + `__time_postproc' + `__time_build' + `__time_ereturn' + `__time_display'

    * Display timing if requested
    if `__do_timing' {
        di as text ""
        di as text "{hline 55}"
        di as text "creghdfe timing breakdown:"
        di as text "{hline 55}"
        di as text "  C plugin internals:"
        di as text "    Data load (SPI):        " as result %8.4f scalar(_creghdfe_time_load) " sec"
        if `__native_screen' == 1 di as text "    Missing screening:      " as result %8.4f scalar(_creghdfe_time_screen) " sec"
        di as text "    Data copy + sums:       " as result %8.4f scalar(_creghdfe_time_copy) " sec"
        di as text "    FE remap + counts:      " as result %8.4f scalar(_creghdfe_time_remap) " sec"
        di as text "    Singleton removal:      " as result %8.4f scalar(_creghdfe_time_singleton) " sec"
        di as text "    DOF computation:        " as result %8.4f scalar(_creghdfe_time_dof) " sec"
        di as text "    HDFE partial out:       " as result %8.4f scalar(_creghdfe_time_partial) " sec"
        di as text "    OLS estimation:         " as result %8.4f scalar(_creghdfe_time_ols) " sec"
        di as text "    VCE computation:        " as result %8.4f scalar(_creghdfe_time_vce) " sec"
        di as text "  {hline 53}"
        di as text "    C plugin total:         " as result %8.4f scalar(_creghdfe_time_total) " sec"
        di as text ""
        di as text "  Stata overhead:"
        di as text "    Setup (parsing, etc):   " as result %8.4f `__time_setup' " sec"
        di as text "    Plugin call overhead:   " as result %8.4f (`__time_plugin_call' - scalar(_creghdfe_time_total)) " sec"
        di as text "    Post-processing:        " as result %8.4f `__time_postproc' " sec"
        di as text "    Results building:       " as result %8.4f `__time_build' " sec"
        di as text "    ereturn posting:        " as result %8.4f `__time_ereturn' " sec"
        di as text "    Display output:         " as result %8.4f `__time_display' " sec"
        di as text "  {hline 53}"
        local __stata_overhead = `__time_setup' + (`__time_plugin_call' - scalar(_creghdfe_time_total)) + `__time_postproc' + `__time_build' + `__time_ereturn' + `__time_display'
        di as text "    Stata overhead total:   " as result %8.4f `__stata_overhead' " sec"
        di as text "{hline 55}"
        di as text "    Wall clock total:       " as result %8.4f `__time_total' " sec"
        di as text "{hline 55}"
        if `__async' {
            di as text "  Overlapped fit (included above)"
            di as text "    Post e(sample):         " as result %8.4f `__time_sample' " sec"
            di as text "    Wait and collect fit:   " as result %8.4f `__time_finish' " sec"
        }

        * Display thread diagnostics
        capture local __threads_max = scalar(_creghdfe_threads_max)
        if _rc == 0 {
            capture local __openmp_enabled = scalar(_creghdfe_openmp_enabled)
            if _rc != 0 local __openmp_enabled = 0
            di as text ""
            di as text "  Thread diagnostics:"
            di as text "    OpenMP enabled:         " as result %8.0f `__openmp_enabled'
            di as text "    Max threads available:  " as result %8.0f `__threads_max'
            di as text "{hline 55}"
        }
    }

    * timeit: reghdfe's two timer tables, with creghdfe's steps, and their
    * last one in r(timer), as reghdfe leaves it
    if `__timeit' {
        _creghdfe_timeit, setup(`__time_setup') total(`__time_total') ///
            plugin(`__time_plugin_call') post(`=`__time_postproc' + `__time_build' + `__time_ereturn'')
    }
    _ctools_cleanup creghdfe
    * Validation hook: fail after the plugin filled the outputs and e() was posted
    if "$CTOOLS_creghdfe_fault" == "post" error 1
    * Publication is an indivisible rename of already allocated variables.
    nobreak {
        * Move replaced columns to temporary names in the same group rename.
        * Stata checks the full mapping before it changes any variable.
        local __from
        local __to
        local __j = 0
        foreach __v of local __publish_names {
            local ++__j
            local __tmp : word `__j' of `__publish_temps'
            capture confirm variable `__tmp', exact
            if _rc continue
            capture confirm variable `__v', exact
            if !_rc {
                tempvar __old
                local __from `__from' `__v'
                local __to `__to' `__old'
            }
            local __from `__from' `__tmp'
            local __to `__to' `__v'
            * Only the macros naming output variables change. In particular,
            * leave the command line and weight expression as typed.
            foreach __m in resid fe_se fe_nrep fe_lb fe_ub fe_dse {
                local __text `e(`__m')'
                if `: list __tmp in __text' {
                    local __text : subinstr local __text "`__tmp'" "`__v'", word
                    ereturn local `__m' "`__text'"
                }
            }
        }
        * As reghdfe, remove earlier __hdfe* variables only on success.
        * Internal calls from IV and PPML keep the user's variables.
        local __discard
        if "$CTOOLS_creghdfe_keephdfe" == "" {
            capture unab __discard : __hdfe*
            local __discard : list __discard - __publish_names
        }
        if "`__from'" != "" rename (`__from') (`__to')
        if "`__discard'" != "" drop `__discard'
    }
end

* Extend the retained group sample without creating user-visible Mata globals.
program define _creghdfe_group_sample, sortpreserve
    version 14.1
    args group sample destination
    quietly bysort `group': replace `destination' = sum(`sample')
    quietly by `group': replace `destination' = `destination'[_N] > 0 if `group' < .
end

* Results as reghdfe shows them, after estimation and on replay: the header
* (reghdfe_header's layout), the coefficient table (display options as for
* any estimation command) and the absorbed degrees of freedom (e(dof_table),
* _creghdfe_footnote), each of which noheader, notable and nofootnote
* suppress
program define _creghdfe_display
    version 14.1
    syntax [, noHEader noTABle noFOOTnote NOWILDtable *]
    _get_diopts diopts, `options'
    _creghdfe_show, `header' `table' `footnote' `nowildtable' `diopts'
end

* The display itself, with the display options as _get_diopts returns them
* (the estimation passes those it parsed: a second _get_diopts costs about
* 0.5 ms and returns the same). The table is _coef_table's, as reghdfe's
* Replay draws it (ereturn display draws the same table about 0.7 ms later).
program define _creghdfe_show
    version 14.1
    syntax [, noHEader noTABle noFOOTnote NOWILDtable *]
    local diopts `"`options'"'
    if "`header'" == "" _creghdfe_header
    capture confirm matrix e(b)
    if "`table'" == "" & !_rc {
        if "`header'" == "" di as text ""
        _coef_table, `diopts'
        if "`e(vce)'" == "bootstrap" & e(N_misreps) > 0 & e(N_misreps) < . {
            di as text "Note: One or more parameters could not be estimated in " ///
                as result e(N_misreps) as text " bootstrap replicates;"
            di as text "      standard-error estimates include only complete replications."
        }
        if "`e(wb_method)'" != "" & "`nowildtable'" == "" _creghdfe_wild_table
    }
    if "`e(fevce)'" == "bootstrap" & e(fe_norm_warning) == 1 _creghdfe_fe_warning
    * The absorbed degrees of freedom (only when absorb() was specified)
    if "`footnote'" == "" _creghdfe_footnote
end

* reghdfe's header: on the right the sample size, the F (or chi2) test and
* the fit statistics; on the left the titles, then (aligned to the bottom)
* one line per cluster variable and the Driscoll-Kraay bandwidth. After
* creghdfe's own vce(bootstrap) the right column also has its replications.
program define _creghdfe_header
    version 14.1
    if !c(noisily) exit
    local C1 _col(1)
    local C2 _col(30)
    local C3 _col(51)
    local C4 _col(67)
    local nr = 0
    local R`++nr' `"`C3' "Number of obs" `C4' "= " as result %10.0fc e(N)"'
    capture confirm matrix e(boot_status)
    if !_rc & "`e(vce)'" == "bootstrap" {
        local R`++nr' `"`C3' "Replications" `C4' "= " as result %10.0fc e(N_reps)"'
    }
    if `"`e(chi2)'"' != "" | "`e(df_r)'" == "" {
        local type `e(chi2type)'
        if `"`type'"' == "" local type Wald
        if !missing(e(chi2)) {
            local R`++nr' `"`C3' "`type' chi2(" as result e(df_m) as text ")" `C4' "= " as result %10.2f e(chi2)"'
            local R`++nr' `"`C3' "Prob > chi2" `C4' "= " as result %10.4f chi2tail(e(df_m), e(chi2))"'
        }
        else {
            local R`++nr' `"`C3' "{help j_robustsingular##|_new:`type' chi2(`e(df_m)')}" as text `C4' "= " as result %10s ".""'
            local R`++nr' `"`C3' "Prob > chi2" `C4' "= " as result %10s ".""'
        }
    }
    else if !missing(e(F)) {
        local R`++nr' `"`C3' "F(" as result %4.0f e(df_m) as text "," as result %7.0f e(df_r) as text ")" `C4' "= " as result %10.2f e(F)"'
        local R`++nr' `"`C3' "Prob > F" `C4' "= " as result %10.4f Ftail(e(df_m), e(df_r), e(F))"'
    }
    else {
        local dfm_l : di %4.0f e(df_m)
        local dfm_l2 : di %7.0f e(df_r)
        local R`++nr' `"`C3' "{help j_robustsingular##|_new:F(`dfm_l',`dfm_l2')}" as text `C4' "= " as result %10s ".""'
        local R`++nr' `"`C3' "Prob > F" `C4' "= " as result %10s ".""'
    }
    if !missing(e(r2)) local R`++nr' `"`C3' "R-squared" `C4' "= " as result %10.4f e(r2)"'
    if !missing(e(r2_a)) local R`++nr' `"`C3' "Adj R-squared" `C4' "= " as result %10.4f e(r2_a)"'
    if !missing(e(r2_within)) local R`++nr' `"`C3' "Within R-sq." `C4' "= " as result %10.4f e(r2_within)"'
    if !missing(e(rmse)) local R`++nr' `"`C3' "Root MSE" `C4' "= " as result %10.4f e(rmse)"'

    * The titles go on the left when they fit, followed by an empty line
    local len = strlen(`"`e(title)'"')
    forvalues i = 2/4 {
        if `"`e(title`i')'"' != "" local len = max(`len', strlen(`"`e(title`i')'"'))
    }
    local nl = 0
    local above = (`len' >= 49)
    if !`above' {
        local L`++nl' `""`e(title)'""'
        forvalues i = 2/4 {
            if `"`e(title`i')'"' != "" local L`++nl' `""`e(title`i')'""'
        }
        local L`++nl'
    }
    local nc = cond(missing(e(N_clustervars)), 0, e(N_clustervars))
    local space = `nr' - `nl' - `nc'
    forvalues i = 1/`space' {
        local L`++nl'
    }
    local clustvars `e(clustvar)'
    forvalues d = 1/`nc' {
        gettoken cv clustvars : clustvars
        local L`++nl' `"`C1' "Number of clusters (" as result "`cv'" as text ") " `C2' as text "= " as result %10.0fc e(N_clust`d')"'
    }
    if "`e(vce)'" == "dkraay" & e(dkraay_bw) < . {
        local L`++nl' `"`C1' "DK Bandwidth" `C2' "= " as result %10.0fc e(dkraay_bw)"'
    }
    if "`e(vce)'" == "conley" & e(conley_cutoff) < . {
        local L`++nl' `"`C1' "Conley cutoff (km)" `C2' "= " as result %10.0g e(conley_cutoff)"'
        if e(conley_lag) > 0 local L`++nl' `"`C1' "Conley lag cutoff" `C2' "= " as result %10.0fc e(conley_lag)"'
    }
    local K = max(`nl', `nr')
    di
    if `above' {
        di as text `"`e(title)'"'
        forvalues i = 2/4 {
            if `"`e(title`i')'"' != "" di as text `"`e(title`i')'"'
        }
        if `K' di
    }
    forvalues i = 1/`K' {
        di as text `L`i'' as text `R`i''
    }
end

* wildbootstrap or wildbootstrap(wildopts) among the remaining options:
* caller locals __wild (0/1), __wildspec and __wild_rest (the other options)
program define _creghdfe_wild_opt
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

* verbose(#) among the remaining options, returned in caller locals
program define _creghdfe_verbose_opt
    version 14.1
    syntax [, VERbose(integer 0) *]
    c_local __verbose_level `verbose'
    c_local __options `"`options'"'
end

* absorb(absvars, suboptions): reghdfe's savefe (or its synonym generate),
* replace (newvar= targets that exist are replaced) and noisily (the parsed
* effects are shown); anything else (in caller local absorb_badopts) is an
* error, as in reghdfe
program define _creghdfe_absorb_opts
    version 14.1
    syntax [, SAVEfe Generate NOIsily REPLACE *]
    c_local absorb_badopts `"`options'"'
    c_local savefe = ("`savefe'`generate'" != "")
    c_local absorb_noisily = ("`noisily'" != "")
    c_local absorb_replace = ("`replace'" != "")
end

* residuals(newvar), also resid2(newvar) and reghdfe's abbreviations res()
* and resid(); residuals (or res, resid) without a name, for _reghdfe_resid.
* Caller locals __resid_name (the new variable or empty), __resid_default
* (1 for _reghdfe_resid) and __resid_rest (the other options).
program define _creghdfe_resid_opt
    version 14.1
    * resid2() first: its name is spelled out, so it takes no other spelling
    syntax [, RESID2(name) *]
    local named `resid2'
    local 0 `", `options'"'
    syntax [, RESiduals(name) RESiduals2 *]
    if "`named'" != "" & "`residuals'" != "" {
        di as error "option residuals() invalid: specify residuals() once"
        exit 198
    }
    if "`named'" == "" local named `residuals'
    opts_exclusive "`named' `residuals2'" residuals
    c_local __resid_name `named'
    c_local __resid_default = ("`residuals2'" != "")
    c_local __resid_rest `"`options'"'
end

* reghdfe's undocumented key(value) options, which it assigns to its Mata
* FixedEffects object: s(abort) is abort() (1 by default: stop with r(430)
* when the projection does not converge in iterate() iterations; 0: keep
* it, with e(converged) = 0). miniter(), min_ok(), accel_start() and
* accel_freq() are accepted; they tune parts of reghdfe's solvers that
* creghdfe's does not have (miniter() applies to LSMR and LSQR only, and
* creghdfe's Aitken acceleration starts at iteration 6, every third, as
* reghdfe's defaults). Anything else is an error, as in reghdfe.
program define _creghdfe_undoc_opts, sclass
    version 14.1
    local abort = 1
    local rest `"`0'"'
    if `"`rest'"' != "" {
        local all = strtrim(`"`rest'"')
        while `"`rest'"' != "" {
            gettoken key rest : rest, parse(" (")
            if `"`key'"' == "" continue, break
            local open = substr(`"`rest'"', 1, 1)
            if `"`open'"' != "(" {
                di as error `"options {bf:`all'} not allowed"'
                exit 198
            }
            gettoken value rest : rest, match(paren)
            local known abort miniter min_ok accel_start accel_freq
            if !`: list key in known' {
                di as error `"option {bf:`key'} not allowed"'
                exit 198
            }
            capture confirm number `value'
            if _rc {
                di as error `"option {bf:`key'} not allowed"'
                exit 198
            }
            if "`key'" == "abort" local abort = (`value' != 0)
            else local schedule 1
        }
    }
    sreturn clear
    sreturn local abort `abort'
    if "`schedule'" != "" di as text "(custom stopping and acceleration schedules require compat(reghdfe))"
end

* technique(), transform(), acceleration() and preconditioner() with
* reghdfe's names, abbreviations and errors, and parallel() as reghdfe
* parses it. creghdfe runs reghdfe's MAP solver (symmetric Kaczmarz with
* conjugate gradient by default); transform() and acceleration() select
* its variants, as in reghdfe. The caller rejects unsupported LSMR/LSQR
* requests after resolving individual() (which implements LSMR).
* Returns s(technique), s(transform_code) (0
* symmetric Kaczmarz, 1 Kaczmarz, 2 Cimmino) and s(accel_code) (0 none, 1
* conjugate gradient, 2 steepest descent, 3 Aitken).
program define _creghdfe_solver_opts, sclass
    version 14.1
    syntax [, TECHnique(string) TRANSform(string) ACCELeration(string) PRECONDitioner(string) ///
        PARALLEL(string asis)]
    * any of the four given: that iteration is run, at its defaults too
    local explicit = (`"`technique'`transform'`acceleration'`preconditioner'"' != "")
    if "`technique'" == "" local technique map
    if !inlist("`technique'", "map", "cg", "lsmr", "lsqr") {
        di as error "invalid technique: `technique'"
        exit 9
    }
    if "`technique'" == "cg" {
        di as error `"invalid algorithm "cg""'
        exit 3498
    }
    if "`transform'" == "" local transform symmetric_kaczmarz
    local transform = lower("`transform'")
    foreach x in cimmino kaczmarz symmetric_kaczmarz rand_kaczmarz {
        if strpos("`x'", "`transform'") == 1 local transform `x'
    }
    if !inlist("`transform'", "cimmino", "kaczmarz", "symmetric_kaczmarz", "rand_kaczmarz") {
        di as error "invalid transform: `transform'"
        exit 9
    }
    if "`acceleration'" == "" local acceleration conjugate_gradient
    local acceleration = lower("`acceleration'")
    if "`acceleration'" == "cg" local acceleration conjugate_gradient
    if "`acceleration'" == "sd" local acceleration steepest_descent
    if "`acceleration'" == "off" local acceleration none
    foreach x in conjugate_gradient steepest_descent aitken none {
        if strpos("`x'", "`acceleration'") == 1 local acceleration `x'
    }
    if !inlist("`acceleration'", "conjugate_gradient", "steepest_descent", "aitken", "none") {
        di as error "invalid acceleration: `acceleration'"
        exit 9
    }
    if "`preconditioner'" == "" local preconditioner block_diagonal
    local preconditioner = lower("`preconditioner'")
    if "`preconditioner'" == "off" local preconditioner none
    foreach x in none diagonal block_diagonal {
        if strpos("`x'", "`preconditioner'") == 1 local preconditioner `x'
    }
    if !inlist("`preconditioner'", "none", "diagonal", "block_diagonal") {
        di as error "invalid preconditioner: `preconditioner'"
        exit 9
    }
    * reghdfe's MAP has no random Kaczmarz transform
    if "`technique'" == "map" & "`transform'" == "rand_kaczmarz" {
        di as error "NULL transform function"
        exit 3498
    }
    * parallel(#[, options]): reghdfe's worker processes; creghdfe runs in
    * threads (threads()) and ignores it
    if `"`parallel'"' != "" {
        local 0 `"`parallel'"'
        syntax anything(name=maxprocesses id="number of worker processes"), ///
            [MAXprocesses2(integer 0) ID(integer 0) TMP_path(string) FORCE *]
        confirm integer number `maxprocesses'
        if !inrange(`maxprocesses', 0, 1000) {
            di as error "assertion is false"
            exit 9
        }
        if `maxprocesses' == 1 & "`force'" == "" {
            di as text "(ignoring parallel(1) as it's slower than parallel(0)"
        }
        else if `maxprocesses' > 1 {
            di as text "(creghdfe ignores parallel(): it runs in threads; see threads())"
        }
    }
    local tcode = cond("`transform'" == "kaczmarz", 1, cond("`transform'" == "cimmino", 2, 0))
    local acode = cond("`acceleration'" == "none", 0, cond("`acceleration'" == "steepest_descent", 2, ///
        cond("`acceleration'" == "aitken", 3, 1)))
    * LSMR and LSQR have no transform or acceleration
    if "`technique'" != "map" {
        local tcode 0
        local acode 1
    }
    sreturn clear
    sreturn local kcg = ("`transform'" == "kaczmarz" & "`acceleration'" == "conjugate_gradient")
    sreturn local explicit `explicit'
    sreturn local technique `technique'
    sreturn local transform_code `tcode'
    sreturn local accel_code `acode'
end

* timeit: reghdfe's timer tables (top level and partialling out) with
* creghdfe's steps, in seconds and as a percentage of the total; r(timer)
* is the second, as reghdfe leaves it
program define _creghdfe_timeit, rclass
    version 14.1
    syntax, SETUP(real) TOTAL(real) PLUGIN(real) POST(real)
    tempname top part
    local load = scalar(_creghdfe_time_load) + scalar(_creghdfe_time_copy)
    local hdfe = scalar(_creghdfe_time_remap) + scalar(_creghdfe_time_singleton)
    local dof = scalar(_creghdfe_time_dof)
    local partial = scalar(_creghdfe_time_partial)
    local ols = scalar(_creghdfe_time_ols) + scalar(_creghdfe_time_vce)
    local other = max(0, `plugin' - scalar(_creghdfe_time_total))
    matrix `top' = (`hdfe' \ `dof' \ `setup' \ `load' + `partial' \ `ols' \ 0)
    local sum = 0
    forvalues i = 1/6 {
        local sum = `sum' + `top'[`i', 1]
    }
    matrix `top' = `top' \ (`total' - `sum')
    matrix `top' = `top', 100 * `top' / max(`total', 1e-12)
    matrix rownames `top' = "HDFE" "DoF" "Expand factors/Lags" "Partial out" "Solve OLS" "Store alphas" "(Remainder)"
    matrix colnames `top' = "Time" "(% Total)"
    di as text _n `"{bf: Timer results:} Top-level"'
    matlist `top', noblank cspec(& %25s | %10.2fc | %9.1f &) rspec(||&&&&&&|) rowtitle(Step)
    local tp = `load' + `partial'
    matrix `part' = (`load' \ 0 \ `partial' \ 0)
    matrix `part' = `part', 100 * `part' / max(`tp', 1e-12)
    matrix rownames `part' = "Load data" "Standardize/etc" "MAP/LSMR" "(Remainder)"
    matrix colnames `part' = "Time" "(% Total)"
    di as text _n `"{bf: Timer results:} Partial-out"'
    matlist `part', noblank cspec(& %25s | %10.2fc | %9.1f &) rspec(||&&&|) rowtitle(Step)
    return matrix timer = `part'
end

* vce(bootstrap): run the replicates on the fit the plugin retained, in
* chunks of about 50 (dots and Break between chunks; a multiple of the
* replicates the plugin runs at once, __creghdfe_bs_par, so that no thread
* idles at a chunk's end), then summarize them into the
* __creghdfe_bs_* matrices. Returns r(rngstate), the random-number state
* before the first draw. draws(stata) draws bsample's uniforms with Stata's
* generator and the plugin maps them as bsample does; draws(fast) takes a
* master seed from Stata's generator.
program define _creghdfe_bootstrap, rclass
    version 14.1
    syntax, REPS(integer) DRAWS(name) DOTS(integer) LEVEL(real) MSE(integer) ///
        [SEED(string) THREADS(string) COEF(integer 1) FE(integer 0) FEVARS(string) ///
        NFE(integer 1) NREPS(integer 0) CI(integer 0) DSE(integer 0) BSDRAWS(string) ///
        SAVEFILE(string) EVERY(string) STRATAOBS]
    local targets = cond(`fe', " fe", "") + cond(`dse', " dse", "") + cond(`ci', " ci", "")
    local Kb = scalar(__creghdfe_K_keep) + 1
    _ctools_hdfe_boot run, cmd(creghdfe) reps(`reps') draws(`draws') dots(`dots') kb(`Kb') ///
        seed(`"`seed'"') threads(`"`threads'"') targets(`"`targets'"') bsdraws(`bsdraws') ///
        savefile(`"`savefile'"') every(`every') `strataobs'
    return local rngstate `"`r(rngstate)'"'
    matrix __creghdfe_bs_V = J(`Kb', `Kb', .)
    foreach m in b se bias z0 {
        matrix __creghdfe_bs_`m' = J(1, `Kb', .)
    }
    foreach m in ci_normal ci_percentile ci_bc {
        matrix __creghdfe_bs_`m' = J(2, `Kb', .)
    }
    matrix __creghdfe_bs_counts = J(1, 5, .)
    if `fe' matrix __creghdfe_bs_fe_table = J(`nfe', 5, .)
    local finish = cond(`coef', " coef", "") + cond(`fe', " fe", "") + ///
        cond(`nreps', " nreps", "") + cond(`ci', " ci", "") + cond(`dse', " dse", "") + ///
        cond(`mse', " mse", "")
    plugin call ctools_plugin `fevars', ///
        "creghdfe `threads' boot_finish level=`level'`finish'"
end

* wildbootstrap(): the wild bootstrap on the fit the plugin retained. The
* weights come from Stata's generator as boottest draws them (enumerated in
* the plugin when all 2^C Rademacher vectors fit in reps), passed in chunks
* of 50 replicates. Results: matrices __creghdfe_wb_p, _ci, _cistat; r(test)
* (tested regressor positions), r(reps), r(enumerated), r(C), r(path),
* r(rngstate) (before the first draw).
program define _creghdfe_wild, rclass
    version 14.1
    syntax, REPS(integer) TYPE(name) NULL(integer) PTYPE(integer) ENUMERATE(integer) ///
        PARTIALLED(integer) CI(integer) LEVEL(real) DOTS(integer) ///
        [NAMES(string) COEFS(string) SEED(string) THREADS(string) VCEVAR(string) ///
        BOOTVAR(string) KEEP(integer 0) PROJECTED(integer 0)]
    local K : word count `names'
    local test
    if `"`coefs'"' == "" {
        forvalues k = 1/`K' {
            if scalar(__creghdfe_collinear_`k') != 1 & scalar(__creghdfe_fe_collinear_`k') != 1 ///
                local test `test' `k'
        }
    }
    else {
        foreach c of local coefs {
            local p : list posof `"`c'"' in names
            if !`p' {
                di as error "creghdfe: wildbootstrap(coefs()): `c' is not a regressor"
                exit 198
            }
            if scalar(__creghdfe_collinear_`p') == 1 | scalar(__creghdfe_fe_collinear_`p') == 1 {
                di as error "creghdfe: wildbootstrap(coefs()): `c' was omitted"
                exit 198
            }
            local test `test' `p'
        }
    }
    local T : word count `test'
    if `T' == 0 {
        di as error "creghdfe: wildbootstrap() has no coefficient to test"
        exit 198
    }
    matrix __creghdfe_wb_test = J(1, `T', .)
    forvalues j = 1/`T' {
        matrix __creghdfe_wb_test[1, `j'] = `: word `j' of `test''
    }
    if `"`seed'"' != "" set seed `seed'
    return local rngstate `"`c(rngstate)'"'
    local flags = cond("`vcevar'" != "", " vce", "") + cond("`bootvar'" != "", " boot", "") + ///
        cond(!`null', " nonull", "") + cond(`partialled', " partialled", "") + ///
        cond(`projected', " projected", "")
    plugin call ctools_plugin `vcevar' `bootvar', "creghdfe `threads' wild_setup`flags'"
    local C = scalar(__creghdfe_wb_C)
    local path = scalar(__creghdfe_wb_path)
    * Any failure or Break while the weights are drawn and passed leaves
    * neither their variables nor the Mata draws behind
    capture noisily {
        _ctools_hdfe_boot wilddraw, clusters(`C') reps(`reps') type(`type') ///
            `=cond(`enumerate', "", "noenumerate")'
        local B = r(reps)
        local enum = r(enumerate)
        if `dots' _dots 0, title(Wild bootstrap replications) reps(`B')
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
                    "creghdfe `threads' wild_chunk first=`first' count=`n' total=`B' enum"
            }
            else {
                _ctools_hdfe_boot wildweights, first(`=`first' + 1') count(`n') variables(`owned_weights')
                local wvars `r(varlist)'
                capture noisily plugin call ctools_plugin `wvars', ///
                    "creghdfe `threads' wild_chunk first=`first' count=`n' total=`B'"
                local rc = _rc
                if `rc' {
                    capture drop `owned_weights'
                    _ctools_hdfe_boot wildclear
                    exit `rc'
                }
            }
            if `dots' {
                forvalues r = 1/`n' {
                    _dots `=`first' + `r'' 0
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
    if `dots' di as text ""
    _ctools_hdfe_boot wildclear
    matrix __creghdfe_wb_p = J(1, `T', .)
    matrix __creghdfe_wb_ci = J(`T', 2, .)
    matrix __creghdfe_wb_cistat = J(`T', 5, 0)
    plugin call ctools_plugin, "creghdfe `threads' wild_finish level=`level' ptype=`ptype'`=cond(`ci', " ci", "")'`=cond(`keep', " keep", "")'"
    return local test `test'
    return scalar reps = `B'
    return scalar enumerated = `enum'
    return scalar C = `C'
    return scalar path = `path'
end

* wildbootstrap(): its e() results, with the prefix wb_
program define _creghdfe_wild_post, eclass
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
    matrix `p' = __creghdfe_wb_p
    matrix colnames `t' = `coefs'
    matrix colnames `p' = `coefs'
    ereturn matrix wb_t = `t'
    ereturn matrix wb_p = `p'
    if `ci' {
        matrix `cim' = __creghdfe_wb_ci
        matrix `stm' = __creghdfe_wb_cistat
        matrix rownames `cim' = `coefs'
        matrix colnames `cim' = ll ul
        matrix rownames `stm' = `coefs'
        matrix colnames `stm' = open_lower open_upper disjoint empty failed
        ereturn matrix wb_ci = `cim'
        ereturn matrix wb_cistatus = `stm'
    }
    ereturn scalar wb_reps = `reps'
    ereturn scalar wb_misreps = scalar(__creghdfe_wb_misreps)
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

* wildbootstrap(): the table after the coefficient table
program define _creghdfe_wild_table
    version 14.1
    tempname t p ci st
    matrix `t' = e(wb_t)
    matrix `p' = e(wb_p)
    local hasci = 0
    capture confirm matrix e(wb_ci)
    if !_rc {
        local hasci = 1
        matrix `ci' = e(wb_ci)
        matrix `st' = e(wb_cistatus)
    }
    local kind = cond("`e(wb_bootclust)'" != "", "Wild cluster bootstrap", "Wild bootstrap")
    local how = cond("`e(wb_method)'" == "wcr", "restricted (WCR)", "unrestricted (WCU)")
    local wt `e(wb_weighttype)'
    if inlist("`wt'", "rademacher", "mammen", "webb") local wt = strproper("`wt'")
    local who = cond("`e(wb_bootclust)'" != "", "(`e(wb_bootclust)')", "(observations)")
    local pl = cond("`e(wb_ptype)'" == "lower", "P<t", cond("`e(wb_ptype)'" == "upper", "P>t", "P>|t|"))
    di as text ""
    di as text "`kind': `how', `wt' weights"
    di as text "Replications = " as result strtrim(string(e(wb_reps), "%12.0fc")) as text ///
        _col(40) "Bootstrap clusters = " as result strtrim(string(e(wb_N_clust), "%12.0fc")) ///
        as text " `who'"
    di as text "{hline 13}{c TT}{hline 64}"
    di as text %12s abbrev("`e(depvar)'", 12) " {c |}" _col(20) "Coef." _col(34) "t" _col(39) "`pl'" ///
        _col(50) "[`=strofreal(e(wb_level))'% Conf. Interval]"
    di as text "{hline 13}{c +}{hline 64}"
    local names : colnames `p'
    local j 0
    local open
    local disjoint
    local empty
    local trialfail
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
        di as text %12s abbrev("`c'", 12) " {c |}" as result _col(15) %10.0g _b[`c'] ///
            _col(27) %8.2f `t'[1, `j'] _col(38) %6.4f `p'[1, `j'] _col(49) %10.0g `lo' ///
            _col(62) %10.0g `hi'
    }
    di as text "{hline 13}{c BT}{hline 64}"
    local pdesc = cond("`e(wb_ptype)'" == "symmetric", "symmetric", cond("`e(wb_ptype)'" == "equaltail", "equal-tailed", "`e(wb_ptype)'-tailed"))
    di as text "P-values are `pdesc' bootstrap-t" _c
    if `hasci' di as text "; intervals invert the bootstrap test." _c
    di as text ""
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
    if e(wb_misreps) > 0 & e(wb_misreps) < . {
        di as text "Note: " e(wb_misreps) " replicates had no defined statistic and were left out."
    }
end

* vce(bootstrap): the e() results Stata's vce(bootstrap) posts, so that
* estat bootstrap works, and the Wald chi2 of the kept regressors
program define _creghdfe_bootstrap_post, eclass
    version 14.1
    syntax, VMB(name) BSB(name) BSSE(name) BSBIAS(name) BSZ0(name) CINORMAL(name) ///
        CIPERCENTILE(name) CIBC(name) LEVEL(real) DFM(integer) COMMAND(string asis) ///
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
    * Under a caller's version 14 or 15 Stata refuses matrix functions of
    * e(b) in expressions: a copy is used
    tempname reps counts eb
    matrix `eb' = e(b)
    matrix `reps' = J(1, colsof(`eb'), scalar(__creghdfe_bs_N_reps))
    matrix colnames `reps' = `names'
    matrix rownames `reps' = y1
    matrix `counts' = __creghdfe_bs_counts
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
    ereturn scalar N_reps = scalar(__creghdfe_bs_N_reps)
    ereturn scalar N_misreps = scalar(__creghdfe_bs_N_misreps)
    ereturn scalar level = `level'
    ereturn scalar bs_version = 3
    ereturn scalar k_exp = 0
    ereturn scalar k_eexp = colsof(`eb')
    ereturn scalar k_extra = 0
    ereturn scalar k_eq = 1
    mata: _creghdfe_bs_wald()
    ereturn scalar chi2 = `__chi2'
    ereturn scalar p = chi2tail(`dfm', `__chi2')
    ereturn local chi2type Wald
    local i 0
    foreach name of local names {
        local ++i
        ereturn local exp`i' "_b[`name']"
    }
    ereturn local command `"`command'"'
    ereturn local cmdname creghdfe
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
program define _creghdfe_fe_post, eclass
    version 14.1
    syntax, SEVARS(string) ABSVARS(string) [NREPVARS(string) DSE(string) ///
        LBVARS(string) UBVARS(string) LEVEL(real 95) NINT(integer -1) ///
        RNGSTATE(string) DRAWS(name) CLUSTER(string) STRATA(string)]
    * the normalization concerns the absorbed intercepts (a slope is
    * identified within its level)
    if `nint' < 0 local nint : word count `absvars'
    tempname table
    matrix `table' = __creghdfe_bs_fe_table
    matrix colnames `table' = levels never always min_reps median_reps
    matrix rownames `table' = `absvars'
    ereturn matrix fe_bs_table = `table'
    ereturn scalar fe_N_reps = scalar(__creghdfe_bs_fe_N_reps)
    ereturn scalar fe_split_reps = scalar(__creghdfe_bs_fe_split_reps)
    ereturn scalar fe_norm_warning = (`nint' >= 2)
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
program define _creghdfe_fe_warning
    version 14.1
    local G : word count `e(absvars)'
    di as text ""
    di as text "{p 0 9 2}warning: with `G' absorbed effects (`e(absvars)'), individual fixed effects are " ///
        "identified only up to a normalization within each connected set of levels. The bootstrap " ///
        "standard errors in `e(fe_se)' depend on that normalization and can be large where the sets " ///
        "are thinly connected. " _c
    if "`e(fe_dse)'" != "" di as text "The summed fixed effect d does not depend on it; its " ///
        "standard errors are in `e(fe_dse)'.{p_end}"
    else di as text "The summed fixed effect d does not depend on it: specify " ///
        "fevce(bootstrap, dse({it:newvar})) for its standard errors.{p_end}"
    if e(fe_split_reps) > 0 & e(fe_split_reps) < . {
        di as text "{p 9 9 2}In " e(fe_split_reps) " of " e(fe_N_reps) " replicates a connected set " ///
            "split; levels in a split set were treated as not estimable in those replicates (see " ///
            "e(fe_bs_table)).{p_end}"
    }
end

* Release the fit the plugin retained for vce(bootstrap), after a failure
program define _creghdfe_bs_release
    version 14.1
    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    plugin call ctools_plugin, "creghdfe boot_release"
end

capture mata: mata drop _creghdfe_bs_wald()
mata:
/* Wald chi2 of the regressors estimated (not omitted, not _cons) under
 * e(V), in the caller's local __chi2 (missing when V is singular there) */
void _creghdfe_bs_wald()
{
    real rowvector b, keep
    real matrix V, Vi
    string colvector names
    real scalar chi2

    b = st_matrix("e(b)")
    V = st_matrix("e(V)")
    names = st_matrixcolstripe("e(b)")[., 2]
    keep = selectindex((diagonal(V)' :!= 0) :& (names' :!= "_cons"))
    chi2 = .
    if (cols(keep)) {
        Vi = invsym(V[keep, keep])
        if (rank(Vi) == cols(keep)) chi2 = b[keep] * Vi * b[keep]'
    }
    st_local("__chi2", strofreal(chi2, "%21.17g"))
}
end


* group(), individual() and aggregation(), checked as reghdfe checks them:
* s(group_id) and s(individual_id) (variable names, or empty) and
* s(aggregation) (mean or sum)
program define _creghdfe_teams_opt, sclass
    version 14.1
    syntax [, group_id(string) individual_id(string) aggregation(string)]
    sreturn clear
    local opts
    if `"`group_id'"' != "" local opts `"`opts' group(`group_id')"'
    if `"`individual_id'"' != "" local opts `"`opts' individual(`individual_id')"'
    local 0 `", `opts'"'
    syntax [, Group(varname numeric) Individual(varname numeric)]
    if "`individual'" != "" & "`group'" == "" {
        di as error "cannot set the individual() identifiers without the group() identifiers"
        exit 198
    }
    if `"`aggregation'"' == "" local aggregation mean
    if inlist(`"`aggregation'"', "average", "avg") local aggregation mean
    if !inlist(`"`aggregation'"', "mean", "sum") {
        di as error "assertion is false"
        exit 9
    }
    sreturn local group_id `group'
    sreturn local individual_id `individual'
    sreturn local aggregation `aggregation'
end

* group(): reghdfe's ValidateGroups. The variables (and the weight) must be
* constant within each group, and a group and an individual must identify
* the observations of touse. itouse is created as touse, and touse is then
* set to the first row of each group (in group and individual order).
program define _creghdfe_groups, sortpreserve
    version 14.1
    syntax, TOUSE(name) ITOUSE(name) GROUP(varname) [INDIVIDUAL(string) VARS(string) ///
        WEIGHTVAR(string) WEIGHTEXP(string asis)]
    sort `touse' `group' `individual'
    foreach var of local vars {
        capture by `touse' `group': assert `var' == `var'[1] if `touse'
        if _rc {
            di as error "variable `var' is not constant within `group'"
            exit 498
        }
    }
    if "`weightvar'" != "" {
        capture by `touse' `group': assert `weightvar' == `weightvar'[1] if `touse'
        if _rc {
            local weightexp = strtrim(subinstr(`"`weightexp'"', "=", "", 1))
            di as error `"variable `weightexp' is not constant within `group'"'
            exit 498
        }
    }
    if "`individual'" != "" {
        capture by `touse' `group' `individual': assert _n == 1 if `touse'
        if _rc {
            di as error "identifiers for group (`group') and individual (`individual') do not uniquely identify the observations'"
            exit 459
        }
    }
    quietly generate byte `itouse' = `touse'
    quietly by `touse' `group': replace `touse' = (_n == 1) & `itouse'
end

* The overlapped fit (fitstart, ctools_async.h): post e(sample) with
* placeholder coefficients of the final size, n, while the plugin's fit goes
* on, then collect the fit (fitfinish); the caller reposts e(b) and e(V).
* $CTOOLS_creghdfe_fault: "between" fails as Break would between the two
* calls, "finish" makes the second call fail.
program define _creghdfe_async, eclass
    syntax, n(integer) touse(name) depname(string) obs(string) [threads(string) verbose]
    tempname b0 V0
    matrix `b0' = J(1, `n', 0)
    matrix `V0' = J(`n', `n', 0)
    local cn : colnames `b0'
    matrix rownames `V0' = `cn'
    matrix colnames `V0' = `cn'
    if "`verbose'" != "" quietly _ctools_clock t0
    ereturn post `b0' `V0', esample(`touse') depname(`depname') obs(`obs')
    if "`verbose'" != "" quietly _ctools_clock t1
    if "$CTOOLS_creghdfe_fault" == "between" exit 1
    local op fitfinish
    if "$CTOOLS_creghdfe_fault" == "finish" local op fitfault
    plugin call ctools_plugin, "creghdfe `threads' `op'"
    if "`verbose'" != "" {
        quietly _ctools_clock t2
        c_local __time_sample = `t1' - `t0'
        c_local __time_finish = `t2' - `t1'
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

* e() results shared by creghdfe and cppmlhdfe.
* _ctools_hdfe_post, stub(name) absvars(string) nhdfe(#) vce(name)
*     [extended(string) clustvars(string) nclust(numlist) dofmethod(string)]
*
* Call after ereturn post, while the plugin's per-effect scalars
* <stub>_num_levels_g, <stub>_fe_redundant_g and <stub>_fe_nested_g (and
* <stub>_fe_exact_g where the plugin knows it) exist, g = 1..the number of
* words in extended(). Posts, as reghdfe does:
*   e(absvars), e(extended_absvars) (default: absvars without i. prefixes),
*   e(N_hdfe) = nhdfe, e(N_hdfe_extended)
*   e(dof_table): Categories, Redundant, Num_Coefs, Inexact (missing where
*   unknown) and Nested per effect; e(df_a_initial) and e(df_a_redundant).
*   Option reghdfenames names its rows and columns exactly as reghdfe does:
*   rows 1.var, 1.var1#1.var2, 1.var#c.slope (_cons without absorb()),
*   columns "Categories" "Redundant" "Num Coefs" "Inexact?" "Nested?"
*   e(dofmethod); e(vce), and e(vcetype) Robust unless vce is unadjusted
*   with clustvars: e(clustvar), e(N_clustervars), e(clustvar#), e(N_clust#)
*   from nclust (one count per variable), e(N_clust) their minimum
program define _ctools_hdfe_post, eclass
    version 14.1
    syntax, STUB(name) ABSvars(string) NHDFE(integer) VCE(name) ///
        [EXTended(string) CLUSTvars(string) NCLUST(numlist integer) DOFmethod(string) REGHDFEnames]
    if `"`extended'"' == "" local extended : subinstr local absvars "i." "", all
    local nfe : word count `extended'
    tempname table
    matrix `table' = J(`nfe', 5, .)
    local initial = 0
    local redundant = 0
    forvalues g = 1/`nfe' {
        matrix `table'[`g', 1] = scalar(`stub'_num_levels_`g')
        matrix `table'[`g', 2] = scalar(`stub'_fe_redundant_`g')
        matrix `table'[`g', 3] = `table'[`g', 1] - `table'[`g', 2]
        capture confirm scalar `stub'_fe_exact_`g'
        if !_rc matrix `table'[`g', 4] = 1 - scalar(`stub'_fe_exact_`g')
        matrix `table'[`g', 5] = scalar(`stub'_fe_nested_`g')
        local initial = `initial' + `table'[`g', 1]
        local redundant = `redundant' + `table'[`g', 2]
    }
    matrix colnames `table' = Categories Redundant Num_Coefs Inexact Nested
    matrix rownames `table' = `extended'

    ereturn local absvars `"`absvars'"'
    ereturn local extended_absvars `"`extended'"'
    ereturn scalar N_hdfe = `nhdfe'
    ereturn scalar N_hdfe_extended = `nfe'
    ereturn scalar df_a_initial = `initial'
    ereturn scalar df_a_redundant = `redundant'
    ereturn matrix dof_table = `table'
    if "`reghdfenames'" != "" {
        local rows
        foreach e of local extended {
            if "`e'" != "_cons" {
                local parts : subinstr local e "#" " ", all
                local e
                foreach p of local parts {
                    if substr("`p'", 1, 2) != "c." local p 1.`p'
                    local e = cond("`e'" == "", "`p'", "`e'#`p'")
                }
            }
            local rows `rows' `e'
        }
        mata: _ctools_hdfe_post_names("`rows'")
    }
    ereturn local dofmethod `"`dofmethod'"'
    ereturn local vce `vce'
    if "`vce'" != "unadjusted" ereturn local vcetype "Robust"

    local ndims : word count `clustvars'
    if `ndims' {
        if `: word count `nclust'' != `ndims' {
            di as error "_ctools_hdfe_post: one cluster count per cluster variable"
            exit 198
        }
        local fewest .
        forvalues d = 1/`ndims' {
            local count : word `d' of `nclust'
            ereturn local clustvar`d' `: word `d' of `clustvars''
            ereturn scalar N_clust`d' = `count'
            local fewest = min(`fewest', `count')
        }
        ereturn local clustvar `"`clustvars'"'
        ereturn scalar N_clustervars = `ndims'
        ereturn scalar N_clust = `fewest'
    }
end

capture mata: mata drop _ctools_hdfe_post_names()
mata:
// e(dof_table) row and column names as reghdfe posts them (with
// st_matrix*stripe, so that 1.var and "Num Coefs" stay as they are)
void _ctools_hdfe_post_names(string scalar rows)
{
    string colvector r, c
    r = tokens(rows)'
    c = ("Categories" \ "Redundant" \ "Num Coefs" \ "Inexact?" \ "Nested?")
    st_matrixrowstripe("e(dof_table)", (J(rows(r), 1, ""), r))
    st_matrixcolstripe("e(dof_table)", (J(5, 1, ""), c))
}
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

* Failure-handling mode in a ctools wrapper's options.
* Sets local mode in the caller to snapshot, fast or empty (the default: an
* exact undo without a snapshot of the dataset). Options are parsed after the
* first comma outside parentheses and quotes, so if-expressions such as
* inlist(g,1,2) are skipped. A command line syntax cannot parse leaves the
* default; the wrapper's own syntax then reports the error.
program define _ctools_mode
    version 14.1
    gettoken lhs 0 : 0, parse(",") bind
    capture syntax [, SNAPshot FAST *]
    if _rc {
        c_local mode
        exit
    }
    if "`snapshot'" != "" & "`fast'" != "" {
        di as error "options snapshot and fast may not be combined"
        exit 198
    }
    c_local mode `snapshot'`fast'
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

* Exact undo of a ctools wrapper's changes without a dataset snapshot.
* The wrappers that use it only add observations and variables at the end of
* the dataset, add value labels and _dta characteristics or notes, change
* variable labels they name, and lose the sort marker; the plugin restores any
* values it overwrote first. The record lives in globals named <prefix>*.
*
*   _ctools_undo record <prefix>
*       before the first change: _N, c(k), the sort marker, c(changed), the
*       value-label names and the _dta characteristics (notes included)
*   _ctools_undo varlabels <prefix> <varlist>
*       add the variable labels of varlist to the record
*   _ctools_undo rollback <prefix>
*       drop what was added and put the recorded state back (call under
*       nobreak, after the plugin has restored overwritten values)
*   _ctools_undo clear <prefix>
*       drop the record after success
program define _ctools_undo
    version 14.1
    gettoken sub 0 : 0
    gettoken p 0 : 0
    if "`sub'" == "record" _ctools_undo_record `p'
    else if "`sub'" == "varlabels" _ctools_undo_varlabels `p' `0'
    else if "`sub'" == "rollback" _ctools_undo_rollback `p'
    else if "`sub'" == "clear" macro drop `p'*
    else exit 198
end

program define _ctools_undo_record
    args p
    macro drop `p'*
    global `p'N = _N
    global `p'k = c(k)
    global `p'sortedby : sortedby
    global `p'changed = c(changed)
    tempname caller_r
    _return hold `caller_r'
    quietly label dir
    global `p'labels `r(names)'
    _return restore `caller_r'
    local names : char _dta[]
    global `p'dn `names'
    local i = 0
    foreach c of local names {
        local ++i
        mata: st_global("`p'd`i'", st_global("_dta[`c']"))
    }
    global `p'nl = 0
    global `p'active 1
end

program define _ctools_undo_varlabels
    gettoken p 0 : 0
    if "${`p'active}" == "" exit
    local i = ${`p'nl}
    foreach v of local 0 {
        local ++i
        global `p'lv`i' `v'
        mata: st_global("`p'll`i'", st_varlabel("`v'"))
    }
    global `p'nl = `i'
end

program define _ctools_undo_rollback
    args p
    if "${`p'active}" == "" {
        macro drop `p'*
        exit
    }
    local N0 = ${`p'N}
    local k0 = ${`p'k}
    if _N > `N0' quietly drop in `=`N0'+1'/l
    if c(k) > `k0' {
        mata: st_local("added", invtokens(st_varname((`k0'+1)..st_nvar())))
        drop `added'
    }
    quietly label dir
    local now `r(names)'
    local before ${`p'labels}
    local added : list now - before
    if "`added'" != "" label drop `added'
    local now : char _dta[]
    local old ${`p'dn}
    foreach c of local now {
        if !`: list c in old' char _dta[`c']
    }
    local i = 0
    foreach c of local old {
        local ++i
        mata: st_global("_dta[`c']", st_global("`p'd`i'"))
    }
    forvalues i = 1/${`p'nl} {
        mata: st_varlabel(st_global("`p'lv`i'"), st_global("`p'll`i'"))
    }
    local sortedby ${`p'sortedby}
    if "`: sortedby'" != "`sortedby'" {
        * The observations are back in their order: a stable sort only sets
        * the marker again
        if "`sortedby'" != "" sort `sortedby', stable
        else _ctools_unsort
    }
    mata: st_updata(${`p'changed})
    macro drop `p'*
end

* Clear a sort marker without changing values, order or the dirty flag.
program define _ctools_unsort
    version 14.1
    local marked : sortedby
    if "`marked'" == "" exit
    local changed = c(changed)
    local v : word 1 of `marked'
    local alias 0
    if c(stata_version) >= 18 mata: st_local("alias", strofreal(st_isalias(st_local("v"))))
    nobreak {
        if `alias' | !_N | "`: type `v''" == "strL" {
            * Aliases are read-only. A stable sort on a constant preserves
            * every position. Dropping its only key removes the marker.
            tempvar constant
            quietly generate byte `constant' = 0
            sort `constant', stable
            drop `constant'
        }
        else {
            * For writable, fixed-width keys avoid allocating a column.
            * Stata notices replace, while a plugin or Mata store is silent.
            tempname held
            capture confirm string variable `v'
            if _rc {
                mata: `held' = st_data(1, "`v'")
                quietly replace `v' = cond(`v' == 0, 1, 0) in 1
                mata: st_store(1, "`v'", `held')
            }
            else {
                mata: `held' = st_sdata(1, "`v'")
                quietly replace `v' = cond(`v' == "", "x", "") in 1
                mata: st_sstore(1, "`v'", `held')
            }
            mata: mata drop `held'
        }
        mata: st_updata(`changed')
    }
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
* ctools-helpers:end
