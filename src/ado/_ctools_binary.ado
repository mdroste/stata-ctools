*! version 1.7.2 20261230 github.com/mdroste/stata-ctools
*! ctools: the shared implementation of clogistic and cprobit
* _ctools_binary <logit|probit> <caller version> <by marker|.> <arguments>
*
* Fits logit (clogistic) or probit (cprobit) models as Stata's logit and
* probit fit them and posts what they post, with e(cmd) logit or probit:
* Stata's logit_p, probit_p, logit_estat, probit_estat, lroc, lsens, suest,
* margins and replay read those results as their own. e(ctools_cmd) records
* clogistic or cprobit. The by marker is the by-group sample of a call
* under by: (the wrappers are byable(recall)), "." otherwise.
*
* The plugin (src/binary) runs logit's checks and the fit: the outcome must
* vary, the perfect-prediction screen of _rmcoll's logit option, _rmcoll's
* collinearity rule, ml's Newton-Raphson iteration and the covariance
* (oim, opg, robust, one-way clusters). This file marks the sample, expands
* factor variables (i.f terms by the plugin; other factor-variable forms
* through _rmcoll itself, whose checks then stand; time-series operators
* through fvrevar), prints logit's notes and iteration log, posts e() and
* displays the results with Stata's own _prefix_display.
*
* Routes away from the plugin, each with a note:
*   - vce(bootstrap) and vce(jackknife) run the prefix (_vce_parserun) on
*     the command itself, as logit does;
*   - compat(logit|probit), from(), technique(), difficult, constraints(),
*     collinear, ml's trace and tolerance-display options, crittype(),
*     score(), multiway clusters, a time-series depvar, and options this
*     file does not know run Stata's logit or probit;
*   - after the plugin: collinearity within reach of _rmcoll's bound, a
*     negative Hessian ml would call not concave (it then steps another
*     way), or a final one too close to singular for the covariance's
*     seven digits run Stata's command too.
*
* Plugin contract (src/binary/binary_impl.c): the varlist is the source
* variables (the outcome first; each variable once), [offset], [cluster
* variable], [weight variable], sample marker. Matrix __cbinary_cols (3 x K)
* gives each term's source variable, the level it indicates (-1: the
* variable itself) and whether it is a base placeholder. Scalars
* __cbinary_* carry the settings in and the results out; __cbinary_b,
* __cbinary_V, __cbinary_Vmb and __cbinary_g are in e(b)'s layout (the
* terms, then the constant), __cbinary_flags flags each term (0 estimated,
* 1 base, 2 omitted as collinear, 3 omitted by a perfect-prediction rule,
* 4 a base level, named by ib#., that has no observations),
* __cbinary_rules holds the rules (operator, value, code, observations, term)
* and __cbinary_lls the iteration log.
program define _ctools_binary, eclass
    version 14.1
    * A failure or Break leaves none of the plugin's scalars and matrices, no
    * running fit and, from the post to the last result (__cbinary_posting,
    * set by _cbinary_fit), no placeholders or partial results in e(). Break
    * is recognized only inside _cbinary_fit.
    local __cbinary_posting
    _ctools_protect cbinary
    nobreak {
        capture noisily break _cbinary_fit `0'
        local rc = _rc
        if `rc' {
            if "`__cbinary_posting'" != "" ereturn clear
            local cmd = cond("`: word 1 of `0''" == "logit", "clogistic", "cprobit")
            capture plugin call ctools_plugin, "`cmd' fitdrop"
            capture _ctools_cleanup cbinary
        }
        if "`__ct_saved'" != "" _ctools_protect restore `__ct_saved'
        if `rc' exit `rc'
    }
end

* The estimation, with _ctools_binary's arguments
program define _cbinary_fit, eclass
    version 14.1
    gettoken link 0 : 0
    gettoken ver 0 : 0
    gettoken bymark 0 : 0
    local cmd = cond("`link'" == "logit", "clogistic", "cprobit")
    local vv "version `ver':"

    if replay() {
        if "`bymark'" != "." error 190
        if "`link'" == "logit" & !inlist("`e(cmd)'", "logit", "blogit", "logistic") error 301
        if "`link'" == "probit" & !inlist("`e(cmd)'", "probit", "bprobit", "dprobit") error 301
        `vv' `link' `0'
        exit
    }

    quietly _ctools_clock __ct_start
    _ctools_cleanup cbinary
    local cmdline `"`cmd' `0'"'
    local zero : copy local 0

    * The plugin addresses at most 2^31 - 1 observations
    if _N > 2147483647 {
        _cbinary_orig `link' `ver' `bymark' "more than 2,147,483,647 observations" "" "" `zero'
        exit
    }

    * vce(bootstrap) and vce(jackknife): the prefix runs the command itself
    syntax [anything(equalok)] [if] [in] [fw pw iw aw] [, VCE(string) *]
    if "`bymark'" != "." & "`in'" != "" {
        di as error "'in' may not be combined with 'by'"
        exit 190
    }
    if `"`vce'"' != "" {
        local vk = strlower(word(`"`vce'"', 1))
        local vk : subinstr local vk "," ""
        local len = strlen("`vk'")
        local native = (`len' >= 2 & "`vk'" == substr("cluster", 1, `len')) | ///
            ("`vk'" == substr("robust", 1, max(`len', 1))) | inlist("`vk'", "oim", "opg")
        if !`native' {
            * _vce_parserun refuses by:, which it cannot see from here
            if "`bymark'" != "." _cbinary_by_vce `"`vce'"' `"`options'"'
            local 0 : copy local zero
            `vv' _vce_parserun `cmd', mark(OFFset CLuster) : `0'
            if "`s(exit)'" != "" {
                ereturn local cmdline `"`cmdline'"'
                exit
            }
        }
    }

    * Mark the qualifier once before any helper or fallback can draw a
    * new sample or replace the caller's stored results. Keep the typed
    * expressions for e(cmdline) and e(wexp).
    local if_typed
    local exp_typed
    if `"`if'"' != "" {
        tempvar ifmark
        mark `ifmark' `if' `in'
        local if_typed : copy local if
        local if "if `ifmark'"
    }
    if "`weight'" != "" {
        * marksample, the native fit and any Stata fallback must all
        * use the very same draws for expression weights.
        local wexpr = strtrim(substr(strtrim(`"`macval(exp)'"'), 2, .))
        capture confirm numeric variable `wexpr', exact
        if _rc | `: word count `wexpr'' != 1 {
            tempvar wtvar
            quietly generate double `wtvar' `exp'
            local exp_typed : copy local exp
            local exp "= `wtvar'"
        }
    }
    if `"`if_typed'`exp_typed'"' != "" {
        local zero `"`anything' `if' `in'"'
        if "`weight'" != "" local zero `"`zero' [`weight'`exp']"'
        if `"`vce'"' != "" local options `"vce(`vce') `options'"'
        local zero `"`zero', `options'"'
    }

    local 0 : copy local zero
    syntax varlist(fv ts) [if] [in] [fw pw iw] [, noCONstant OFFset(varname numeric) ASIS ///
        VCE(string) Robust CLuster(passthru) OR noTABle noHEader NOCOEF GROUPED ///
        NOLOg LOg ITERate(integer -1) TOLerance(real 1e-6) LTOLerance(real 1e-7) ///
        NRTOLerance(real 1e-5) NONRTOLerance noWARNing ///
        THReads(integer 0) Verbose COMPat(string) *]
    local exp_shown : copy local exp
    if `"`exp_typed'"' != "" local exp_shown : copy local exp_typed
    local hasfv = ("`s(fvops)'" == "true")
    local hasts = ("`s(tsops)'" == "true")
    _get_diopts diopts options, `options'
    * or is logit's (probit refuses it, as an option it does not have)
    if "`or'" != "" & "`link'" == "probit" {
        di as error "option {bf:or} not allowed"
        exit 198
    }
    opts_exclusive "`log' `nolog'"
    if "`robust'" != "" & `"`vce'"' != "" {
        di as error "options {bf:vce()} and {bf:robust} may not be combined"
        exit 198
    }
    if !inlist("`compat'", "", "`link'") {
        di as error "`cmd': compat() must be compat(`link')"
        exit 198
    }
    if !inrange(`threads', 0, 256) {
        di as error "`cmd': threads() must be between 0 and 256"
        exit 198
    }

    * What the plugin does not do: Stata's command, with a note
    * (any option not parsed above: ml's other options, from(), technique(),
    * constraints(), collinear, score(), crittype(), ... and ones logit
    * itself refuses)
    local why
    if "`compat'" != "" local why compat
    else if `"`options'"' != "" local why options
    else if `iterate' < -1 | `tolerance' < 0 | `ltolerance' < 0 | `nrtolerance' < 0 | ///
        missing(`tolerance', `ltolerance', `nrtolerance') local why options
    gettoken depvar rhs : varlist
    local rhs : list retokenize rhs
    if "`why'" == "" & strpos("`depvar'", ".") local why "a time-series operator on the outcome"
    if "`why'" == "" & "`rhs'" == "" & "`constant'" != "" local why options
    * the covariance, as logit reads it
    local vcekind oim
    local e2 0
    local clustvar
    if "`why'" == "" & (`"`vce'"' != "" | "`weight'" != "" | `"`cluster'"' != "" | "`robust'" != "") {
        local vceo
        if `"`vce'"' != "" local vceo vce(`vce')
        _vce_parse, argopt(CLuster) opt(OIM OPG Robust) old : [`weight'`exp'], `vceo' `robust' `cluster'
        if "`r(cluster)'" != "" {
            local vcekind cluster
            local clustvar `r(cluster)'
            local e2 1
        }
        else if "`r(robust)'" != "" {
            local vcekind robust
            local e2 1
        }
        else if "`r(vce)'" != "" {
            local vcekind `r(vce)'
            local e2 1
        }
        if `: word count `clustvar'' > 1 local why "clusters in more than one variable"
    }
    if "`why'" != "" {
        if inlist("`why'", "compat", "options") local why
        _cbinary_orig `link' `ver' `bymark' "`why'" `"`if_typed'"' `"`exp_typed'"' `zero'
        exit
    }
    _fv_check_depvar `depvar'
    if "`nocoef'" != "" {
        local table notable
        local header noheader
    }
    local nolog = ("`nolog'" != "" | ("`log'" == "" & "`c(iterlog)'" == "off"))
    * ml ends with r(430) when the default maximum of iterations is reached
    * without convergence, with r(0) when iterate() gave the maximum
    local itgiven = (`iterate' != -1)
    if !`itgiven' local iterate = c(maxiter)

    * The plugin, before the sample marker and _ctools_fvnative need it
    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    capture confirm number 0
    local thropt
    if `threads' > 0 local thropt threads(`threads')

    * The sample. With plain numeric names the plugin drops the rows with a
    * missing value as it loads (screen 1), so marksample reads only the
    * qualifiers and the weight. The same holds with i.f terms of the forms
    * _ctools_fvnative builds (screen 3): their levels are then found before
    * the missing values are dropped, and the plugin checks that each still
    * has a row; when one has none (logit would name other levels) the terms
    * are built again on the marker as the plugin left it (screen 0).
    local screen 0
    local fvbase
    if !`hasts' {
        if !`hasfv' {
            capture confirm numeric variable `varlist' `offset' `clustvar', exact
            if !_rc local screen 1
        }
        else if "`__ctools_plugin_hdfe_fvlevels'" == "1" {
            local fvok 1
            foreach term of local rhs {
                if !ustrregexm("`term'", "^((i|ib[0-9]+|ibn|ib\(first\)|ib\(last\))\.)?[A-Za-z_][A-Za-z0-9_]*$") {
                    local fvok 0
                }
            }
            if `fvok' {
                capture fvrevar `rhs', list
                if !_rc {
                    local fvbase `r(varlist)'
                    capture confirm numeric variable `depvar' `fvbase' `offset' `clustvar', exact
                    if !_rc local screen 3
                }
            }
        }
    }
    * Without qualifiers, let the loader initialize the marker while screening.
    local fill_now = !_by() & `screen' == 1 & "`bymark'" == "." & `"`macval(if)'`in'`weight'"' == ""
    if `fill_now' {
        tempvar touse
        quietly mata: (void)st_addvar("byte", st_local("touse"), 1)
    }
    else if !_by() & `screen' == 1 & "`bymark'" == "." & "`weight'" == "" & `"`macval(if)'"' != "" {
        tempvar touse
        _ctools_mark_loaded `touse' `macval(if)' `in'
    }
    else if `screen' marksample touse, novarlist
    else {
        marksample touse
        if "`offset'" != "" markout `touse' `offset'
        if "`clustvar'" != "" markout `touse' `clustvar', strok
    }
    if "`bymark'" != "." quietly replace `touse' = 0 if !`bymark'

    * Twice at most: a second time when the i.f terms of screen 3 do not
    * serve (they are then built on a marker without missing values)
    forvalues pass = 1/2 {
        * The terms: i.f by the plugin (_ctools_fvnative), time-series
        * operators through fvrevar and fvexpand, plain names as they are
        local names
        local tvars
        local tlev
        local isbase
        local rmcoll 0
        if "`rhs'" != "" {
            if `hasfv' {
                local __fvn_ok 0
                if !`hasts' & "`__ctools_plugin_hdfe_fvlevels'" == "1" {
                    _ctools_fvnative `rhs', touse(`touse') plugin(`__ctools_plugin') `thropt'
                }
                if `screen' == 3 & !`__fvn_ok' {
                    * not the plugin's terms after all: the missing values here
                    markout `touse' `depvar' `fvbase' `offset'
                    if "`clustvar'" != "" markout `touse' `clustvar'
                    local screen 0
                    continue
                }
                if `__fvn_ok' {
                    local names `__fvn_names'
                    local tvars `__fvn_vars'
                    local tlev `__fvn_levels'
                }
                else {
                    * Other factor-variable forms (interactions, c., time-series
                    * operators with factor variables): _rmcoll's own
                    * expansion, checks and notes, called as logit calls it; the
                    * plugin then fits its terms as they are (asis), and
                    * e(rules) and e(mns) are its
                    local rmopts `constant' `asis'
                    if "`offset'" != "" local rmopts `rmopts' offset(`offset')
                    if `nolog' local rmopts `rmopts' noskipline
                    local wgt0
                    if "`weight'" != "" local wgt0 [`weight'`exp']
                    `vv' _rmcoll `depvar' `rhs' `wgt0' if `touse', `link' expand touse(`touse') `rmopts'
                    local rmlist `r(varlist)'
                    tempname rmrules rmmns
                    matrix `rmrules' = r(rules)
                    matrix `rmmns' = r(mns)
                    gettoken rmdep names : rmlist
                    local names : list retokenize names
                    if "`names'" != "" {
                        fvrevar `names' if `touse'
                        local tvars `r(varlist)'
                    }
                    local rmcoll 1
                }
                _ctools_fvsplit, names(`names')
                local isbase `r(base)'
            }
            else if `hasts' {
                fvrevar `rhs' if `touse'
                local tvars `r(varlist)'
                fvexpand `rhs' if `touse'
                local names `r(varlist)'
            }
            else {
                local names `rhs'
                local tvars `rhs'
            }
            local dups : list dups names
            if "`dups'" != "" {
                _cbinary_orig `link' `ver' `bymark' "" `"`if_typed'"' `"`exp_typed'"' `zero'
                exit
            }
        }
        local K : word count `names'
        local cons = ("`constant'" == "")
        local T = `K' + `cons'

        * Weights: one numeric variable is read as it is
        local wcode 0
        local wvar
        if "`weight'" != "" {
            local wcode = cond("`weight'" == "fweight", 2, cond("`weight'" == "pweight", 3, 4))
            local wexp = strtrim(substr(strtrim(`"`exp'"'), 2, .))
            capture confirm numeric variable `wexp', exact
            if _rc | `: word count `wexp'' != 1 {
                tempvar wvar
                quietly generate double `wvar' `exp' if `touse'
                local wexp `wvar'
            }
            local wvar `wexp'
        }
        * A string cluster variable is numbered first
        local clvar_p
        if "`clustvar'" != "" {
            local clvar_p `clustvar'
            capture confirm numeric variable `clustvar'
            if _rc {
                tempvar clnum
                quietly _ctools_group `clustvar' if `touse', generate(`clnum')
                local clvar_p `clnum'
            }
        }

        mata: _cbinary_columns("`depvar'", "`tvars'", "`tlev'", "`isbase'")
        local nsrc : word count `srcvars'
        * With factor variables, the plugin picks the rows on which e(b) is
        * posted with buildfvinfo (_ctools_fvpost); their factor variables come
        * before the marker
        local fvh_vars
        if `hasfv' {
            _ctools_fvpost_setup `rhs', stub(__cbinary) names(`K') ///
                varlist(`srcvars' `offset' `clvar_p' `wvar')
            if `__fvh_ok' local fvh_vars `__fvh_append'
        }
        local vcecode = cond("`vcekind'" == "oim", 0, cond("`vcekind'" == "opg", 1, ///
            cond("`vcekind'" == "robust", 2, 3)))
        scalar __cbinary_K = `K'
        scalar __cbinary_nsrc = `nsrc'
        scalar __cbinary_cons = `cons'
        scalar __cbinary_wtype = `wcode'
        scalar __cbinary_vce = `vcecode'
        scalar __cbinary_offset = ("`offset'" != "")
        scalar __cbinary_cluster = (`vcecode' == 3)
        scalar __cbinary_asis = ("`asis'" != "" | `rmcoll')
        scalar __cbinary_screen = (`screen' > 0) + `fill_now'
        scalar __cbinary_levelcheck = (`screen' == 3)
        scalar __cbinary_verbose = ("`verbose'" != "")
        scalar __cbinary_iterate = `iterate'
        scalar __cbinary_tol = `tolerance'
        scalar __cbinary_ltol = `ltolerance'
        scalar __cbinary_nrtol = `nrtolerance'
        scalar __cbinary_use_nrtol = ("`nonrtolerance'" == "")
        local nlog = min(`iterate', 799) + 1
        matrix __cbinary_lls = J(2, `nlog', .)
        matrix __cbinary_rules = J(`K' + 1, 5, 0)
        matrix __cbinary_flags = J(1, max(`K', 1), 0)
        matrix __cbinary_mns = J(1, max(`K', 1), 0)
        matrix __cbinary_ilog = J(1, 20, 0)
        if `T' > 0 {
            matrix __cbinary_b = J(1, `T', 0)
            matrix __cbinary_g = J(1, `T', 0)
            matrix __cbinary_V = J(`T', `T', 0)
            if `vcecode' >= 2 matrix __cbinary_Vmb = J(`T', `T', 0)
        }

        * The fit's computation overlaps Stata's e(sample) pass (ereturn post
        * reads every observation: about 5 ms at 1M rows): fitstart reads the
        * data, runs the checks and the perfect-prediction screen and writes the
        * sample marker, then leaves the computation running; e(sample) is
        * posted with placeholders for e(b) and e(V), and fitfinish returns the
        * results, which ereturn repost puts in place. Only without factor
        * variables (their estimability information is posted with the fit's
        * names). fitstart finishes a small fit, or one its checks settle,
        * itself (__cbinary_started 0) and the usual post follows. A failure or
        * Break from the post to the results leaves no results.
        local async = !`hasfv'
        local fitop = cond(`async', "fitstart", "fit")
        if "`verbose'" != "" quietly _ctools_clock __ct_call
        capture noisily plugin call ctools_plugin `srcvars' `offset' `clvar_p' `wvar' `fvh_vars' `touse', ///
            "`cmd' `fitop' `thropt'"
        local rc = _rc
        if "`verbose'" != "" quietly _ctools_clock __ct_called
        if `rc' exit `rc'
        if `screen' == 3 {
            if scalar(__cbinary_status) == 6 {
                local screen 0
                continue
            }
        }
        continue, break
    }
    if `async' local async = (scalar(__cbinary_started) == 1)
    if `async' {
        * (a failure from here on: _ctools_binary clears the placeholders
        * and the plugin's fit)
        c_local __cbinary_posting 1
        _cbinary_async, n(`T') touse(`touse') depname(`depvar') ///
            obs(`=scalar(__cbinary_N)') fitop(`cmd' fitfinish `thropt') `verbose'
        if "$CTOOLS_cbinary_fault" == "post" exit 1
    }
    local status = scalar(__cbinary_status)
    if `status' == 4 {
        local w = scalar(__cbinary_why)
        local msg = cond(`w' == 1, "collinearity near _rmcoll's tolerance", ///
            cond(`w' == 2, "a Hessian that is not concave", ///
            cond(`w' == 3, "a nearly singular Hessian", "")))
        _ctools_cleanup cbinary
        * the overlapped fit's placeholders are nobody's results
        if `async' ereturn clear
        c_local __cbinary_posting
        _cbinary_orig `link' `ver' `bymark' "`msg'" `"`if_typed'"' `"`exp_typed'"' `zero'
        exit
    }
    * no observations and a single one leave the previous results, as
    * logit; the outcome's checks clear them
    if `status' == 1 {
        _ctools_cleanup cbinary
        error 2000
    }
    if `status' == 5 {
        _ctools_cleanup cbinary
        error 2001
    }
    if `status' == 2 {
        _ctools_cleanup cbinary
        ereturn clear
        di as err "outcome does not vary; remember:"
        di as err _col(35) "0 = negative outcome,"
        di as err _col(9) "all other nonmissing values = positive outcome"
        exit 2000
    }

    * The notes, as _rmcoll prints them: the perfect-prediction rules (a
    * blank line before the first note and after each rule when the
    * iteration log is shown), then the terms omitted as collinear
    local nrules = scalar(__cbinary_nrules)
    if !`nolog' & !`rmcoll' di
    forvalues i = 1/`nrules' {
        local term = el(__cbinary_rules, `i', 5)
        local name : word `term' of `names'
        local op = el(__cbinary_rules, `i', 1)
        local val = el(__cbinary_rules, `i', 2)
        local code = el(__cbinary_rules, `i', 3)
        local n = el(__cbinary_rules, `i', 4)
        local nn : subinstr local name "bn." ".", all
        local nn : subinstr local nn "b." ".", all
        if `code' == -2 {
            * the term's variables without levels or operators
            mata: st_local("vn", _cbinary_plain("`name'"))
            if `op' == 2 di as smcl as txt "outcome = {bf:`vn'} > " el(__cbinary_rules, `i', 2) " predicts data perfectly"
            else di as smcl as txt "outcome = {bf:`vn'} <= " el(__cbinary_rules, `i', 2) " predicts data perfectly"
            _ctools_cleanup cbinary
            ereturn clear
            exit 2000
        }
        if `code' == 0 | `code' == 1 {
            local what = cond(`code' == 0, "failure", "success")
            di as txt "note: " _c
            di "`nn' != " el(__cbinary_rules, `i', 2) " predicts `what' perfectly;"
            di as smcl "      {bf:`nn'} omitted and " el(__cbinary_rules, `i', 4) " obs not used."
        }
        else {
            local rel = cond(`op' == 2, ">", "<")
            di as txt "note: " _c
            di "outcome = `nn' `rel' " el(__cbinary_rules, `i', 2) " predicts data perfectly except for"
            di "      `nn' == " el(__cbinary_rules, `i', 2) " subsample:"
            di as smcl "      {bf:`nn'} omitted and " el(__cbinary_rules, `i', 4) " obs not used."
        }
        if !`nolog' di
    }
    if !`rmcoll' mata: _cbinary_collnotes("`names'")

    * The iteration log
    local ic = scalar(__cbinary_ic)
    local conv = scalar(__cbinary_converged)
    local crit = cond("`weight'" == "pweight" | inlist("`vcekind'", "robust", "cluster"), ///
        "log pseudolikelihood", "log likelihood")
    if !`nolog' {
        local Crit = cond(c(stata_version) >= 18, strupper(substr("`crit'", 1, 1)) + substr("`crit'", 2, .), "`crit'")
        local last = min(`ic', `nlog' - 1)
        forvalues k = 0/`last' {
            local f = el(__cbinary_lls, 1, `k' + 1)
            if c(stata_version) >= 18 {
                local lab = cond(`k' < 10, "Iteration `k':  ", "Iteration `k': ")
            }
            else local lab = cond(`k' < 10, "Iteration `k':   ", "Iteration `k':  ")
            local mark
            if el(__cbinary_lls, 2, `k' + 1) == 1 local mark (backed up)
            di as txt "`lab'`Crit' = " as res %10.0g `f' as txt "  `mark'"
        }
        if !`conv' & "`warning'" == "" di as txt "convergence not achieved"
    }

    * e(b), e(V), e(Cns), e(sample)
    local N = scalar(__cbinary_N)
    tempname b V Cns
    mata: _cbinary_results("`b'", "`V'", "`Cns'", "`names'", `cons', "`depvar'")
    local ncns = `ncns'
    c_local __cbinary_posting 1
    local cnsopt
    if `ncns' > 0 local cnsopt cns(`Cns')
    if `async' {
        * e(sample) is posted, with placeholders of b's size
        if `ncns' > 0 ereturn repost b = `b' V = `V' Cns = `Cns', rename
        else ereturn repost b = `b' V = `V', rename
    }
    else if `hasfv' {
        _ctools_fvpost `b' `V', touse(`touse') stub(__cbinary) terms(`rhs') ///
            depname(`depvar') obs(`N') `cnsopt'
    }
    else if `ncns' > 0 ereturn post `b' `V' `Cns', esample(`touse') depname(`depvar') obs(`N')
    else ereturn post `b' `V', esample(`touse') depname(`depvar') obs(`N')

    * e(rank) as ml counts it, from invsym(e(V))
    tempname Vi
    matrix `Vi' = e(V)
    matrix `Vi' = invsym(`Vi')
    local rank = rowsof(`Vi') - diag0cnt(`Vi')
    local ll = scalar(__cbinary_ll)
    ereturn scalar rank = `rank'
    ereturn scalar ic = `ic'
    ereturn scalar k = `T'
    ereturn scalar k_eq = 1
    ereturn scalar k_dv = 1
    ereturn scalar converged = `conv'
    ereturn scalar rc = cond(!`conv' & !`itgiven', 430, 0)
    ereturn scalar ll = `ll'
    ereturn scalar k_eq_model = 1
    if `vcecode' == 3 ereturn scalar N_clust = scalar(__cbinary_N_clust)
    local hasll0 = `cons' & "`offset'" == ""
    if `hasll0' {
        local b0 = scalar(__cbinary_b0)
        local n0 = scalar(__cbinary_n0)
        local n1 = scalar(__cbinary_n1)
        if "`link'" == "logit" local lf0 = `n1' * ln(invlogit(`b0')) + `n0' * ln(invlogit(-`b0'))
        else local lf0 = `n1' * ln(normal(`b0')) + `n0' * ln(normal(-`b0'))
        if missing(`lf0') local hasll0 0
    }
    if `hasll0' {
        ereturn scalar ll_0 = `lf0'
        ereturn scalar df_m = `rank' - 1
    }
    if !`hasll0' | inlist("`vcekind'", "robust", "cluster") {
        _prefix_model_test, minimum
        * logit and probit report no Wald statistic when e(V) cannot test
        * every coefficient that is not omitted (fewer clusters than
        * coefficients): chi2 and p are missing. Which constraints test
        * drops from a singular e(V) depends on rounding, so count instead.
        if inlist("`vcekind'", "robust", "cluster") & !missing(e(chi2)) {
            tempname omit
            _ms_omit_info e(b), nocons
            matrix `omit' = r(omit)
            local free 0
            forvalues j = 1/`=colsof(`omit')' {
                if !`omit'[1, `j'] local ++free
            }
            if `free' > e(df_m) {
                ereturn scalar chi2 = .
                ereturn scalar p = .
            }
        }
    }
    else {
        ereturn scalar chi2 = 2 * (e(ll) - e(ll_0))
        ereturn scalar p = chi2tail(e(df_m), e(chi2))
        ereturn local chi2type "LR"
    }
    ereturn scalar N_cdf = scalar(__cbinary_N_cdf)
    ereturn scalar N_cds = scalar(__cbinary_N_cds)
    if !missing(e(ll_0)) ereturn scalar r2_p = 1 - e(ll) / e(ll_0)
    ereturn hidden scalar noconstant = !`cons'
    ereturn hidden scalar consonly = (`K' == 0)
    ereturn hidden scalar k_autoCns = `ncns'

    tempname rules mns ilog grad Vmb
    if `rmcoll' {
        matrix `rules' = `rmrules'
        matrix `mns' = `rmmns'
    }
    else {
        mata: _cbinary_rules_matrix("`rules'", "`names'")
        mata: _cbinary_named("`mns'", "__cbinary_mns", "`names'", `cons', "", 1)
    }
    mata: _cbinary_named("`grad'", "__cbinary_g", "`names'", `cons', "`depvar'", 0)
    matrix `ilog' = __cbinary_ilog
    ereturn matrix rules = `rules'
    ereturn matrix mns = `mns'
    ereturn matrix ilog = `ilog'
    ereturn matrix gradient = `grad'
    if `vcecode' >= 2 {
        matrix `Vmb' = __cbinary_Vmb
        local cn : colfullnames e(b)
        matrix colnames `Vmb' = `cn'
        matrix rownames `Vmb' = `cn'
        ereturn matrix V_modelbased = `Vmb'
    }

    ereturn local cmdline `"`cmdline'"'
    if "`weight'" != "" {
        ereturn local wtype `weight'
        ereturn local wexp `"`exp_shown'"'
    }
    if "`offset'" != "" ereturn local offset `offset'
    ereturn local deriv_useminbound "off"
    ereturn local opt "moptimize"
    if "`vcekind'" == "opg" ereturn local vcetype "OPG"
    else if inlist("`vcekind'", "robust", "cluster") ereturn local vcetype "Robust"
    if "`vcekind'" == "cluster" ereturn local clustvar `clustvar'
    ereturn local vce `vcekind'
    local meth = cond(`e2', "e2", "d2")
    ereturn local user "mopt__`link'_`meth'()"
    ereturn local ml_method `meth'
    ereturn local technique "nr"
    ereturn local which "max"
    ereturn hidden local crittype "`crit'"
    ereturn hidden local singularHmethod "m-marquardt"
    if "`link'" == "logit" {
        ereturn local title "Logistic regression"
        ereturn local marginsnotok stdp DBeta DEviance DX2 DDeviance Hat Number Residuals RStandard SCore
        ereturn local predict logit_p
        ereturn local estat_cmd logit_estat
    }
    else {
        ereturn local title "Probit regression"
        ereturn local marginsnotok stdp DEviance SCore
        ereturn local predict probit_p
        ereturn local estat_cmd probit_estat
    }
    ereturn local marginsok default Pr
    ereturn hidden local marginsderiv default Pr
    ereturn local ctools_cmd `cmd'
    ereturn local cmd `link'
    c_local __cbinary_posting
    if "`verbose'" != "" quietly _ctools_clock __ct_posted

    * The display: logit's and probit's replay
    local title
    if "`grouped'" != "" {
        local title = cond("`link'" == "logit", "title(Logistic regression for grouped data)", ///
            "title(Probit regression for grouped data)")
    }
    * (it ends with the error e(rc) names, as after logit and probit; the
    * results stay)
    capture noisily _prefix_display, `table' `header' norules `or' `title' `diopts'
    local rc = _rc
    if "`verbose'" != "" {
        if `async' _cbinary_timing `cmd' `__ct_start' `__ct_call' `__ct_called' `__ct_posted' ///
            `__ct_post' `__ct_finished'
        else _cbinary_timing `cmd' `__ct_start' `__ct_call' `__ct_called' `__ct_posted'
    }
    _ctools_cleanup cbinary
    exit `rc'
end

* The overlap of the fit with e(sample): posts e(sample) from the marker
* fitstart wrote, with zero placeholders for e(b) and e(V) of the fit's
* size (ereturn repost replaces them), while the plugin computes; then waits
* for the fit (fitop: the plugin's fitfinish). $CTOOLS_cbinary_fault, for
* the tests: "between" fails between the two plugin calls (as Break there
* would), "finish" makes the second call fail, "post" fails after it, before
* the results replace the placeholders.
program define _cbinary_async, eclass
    syntax, n(integer) touse(name) depname(string) obs(string) fitop(string) [Verbose]
    tempname b0 V0
    matrix `b0' = J(1, `n', 0)
    matrix `V0' = J(`n', `n', 0)
    local cn : colnames `b0'
    matrix rownames `V0' = `cn'
    matrix colnames `V0' = `cn'
    ereturn post `b0' `V0', esample(`touse') depname(`depname') obs(`obs')
    if "`verbose'" != "" {
        quietly _ctools_clock post
        c_local __ct_post `post'
    }
    if "$CTOOLS_cbinary_fault" == "between" exit 1
    if "$CTOOLS_cbinary_fault" == "finish" local fitop : subinstr local fitop "fitfinish" "fitfault"
    plugin call ctools_plugin, "`fitop'"
    if "`verbose'" != "" {
        quietly _ctools_clock finished
        c_local __ct_finished `finished'
    }
end

* Refuses vce(bootstrap) and vce(jackknife) under by:, as _vce_parserun does
* (which refuses the option robust with them first)
program define _cbinary_by_vce
    args vce options
    local 0 `", `options'"'
    capture syntax [, Robust *]
    if "`robust'" != "" exit
    gettoken type : vce, parse(" ,")
    local 0 `", `type'"'
    capture syntax [, BOOTstrap BStrap JACKknife JACKNife JKnife *]
    if "`bootstrap'`bstrap'`jackknife'`jacknife'`jknife'" != "" {
        di as err "prefix {bf:by} may not be combined with option {bf:vce(`type')}"
        exit 190
    }
end

* Stata's own logit or probit, with the arguments the command was given
* (less threads(), verbose and compat()); under by: on the by group. why:
* the reason in the note, empty for a plain note. if_typed and exp_typed:
* the if and the weight as typed where the arguments name variables that
* hold their values, or empty; e(cmdline) and e(wexp) are posted with them.
* After r(430) (no convergence) logit leaves results, but no e(cmdline).
program define _cbinary_orig, eclass
    gettoken link 0 : 0
    gettoken ver 0 : 0
    gettoken bymark 0 : 0
    gettoken why 0 : 0
    gettoken if_typed 0 : 0
    gettoken exp_typed 0 : 0
    local cmd = cond("`link'" == "logit", "clogistic", "cprobit")
    syntax [anything(equalok)] [if] [in] [fw pw iw aw] [, THReads(passthru) Verbose COMPat(passthru) *]
    if `"`options'"' != "" local options , `options'
    if "`weight'" != "" local wgt [`weight'`exp']
    if `"`why'"' != "" di as text `"(`cmd': `why'; estimated by Stata's `link')"'
    else di as text "(`cmd': estimated by Stata's `link')"
    if "`bymark'" == "." & `"`if_typed'`exp_typed'"' == "" {
        version `ver': `link' `anything' `if' `in' `wgt' `options'
        exit
    }
    if `"`if_typed'"' == "" local if_typed : copy local if
    if `"`exp_typed'"' == "" local exp_typed : copy local exp
    if "`weight'" != "" local wgt_typed [`weight'`exp_typed']
    if "`bymark'" != "." {
        if `"`if'"' == "" local if if `bymark'
        else local if `"if (`=substr(`"`if'"', 4, .)') & `bymark'"'
    }
    capture noisily version `ver': `link' `anything' `if' `in' `wgt' `options'
    local rc = _rc
    if !`rc' ereturn local cmdline `"`link' `anything' `if_typed' `in' `wgt_typed'`options'"'
    if inlist(`rc', 0, 430) & "`weight'" != "" ereturn local wexp `"`exp_typed'"'
    exit `rc'
end

* verbose: the timing breakdown. With the overlap (post and finished given),
* the e(sample) post between the plugin's two calls has a row of its own,
* and the time the plugin computed during it is taken off ("Overlap with
* the plugin"), so that the C plugin and Stata totals add up to the wall
* clock.
program define _cbinary_timing
    args cmd start call called posted post finished
    quietly _ctools_clock now
    local ctotal = scalar(__cbinary_time_total)
    local c `""Data load" `=scalar(__cbinary_time_load)' "Checks and screen" `=scalar(__cbinary_time_screen)'"'
    local c `"`c' "Collinearity" `=scalar(__cbinary_time_coll)' "Iterations" `=scalar(__cbinary_time_iter)' "(`=e(ic)' iterations)""'
    local c `"`c' "Covariance" `=scalar(__cbinary_time_vce)'"'
    if "`finished'" == "" {
        local s `""Plugin call overhead" `=`called' - `call' - `ctotal''"'
        local s `"`s' "Results and ereturn" `=`posted' - `called''"'
    }
    else {
        local overlap = max(0, min(scalar(__cbinary_time_end), `post') - `called')
        local s `""Plugin call overhead" `=`called' - `call' + `finished' - `post' - `ctotal' + `overlap''"'
        local s `"`s' "e(sample) post" `=`post' - `called'' "Overlap with the plugin" `=-`overlap''"'
        local s `"`s' "Results and ereturn" `=`posted' - `finished''"'
    }
    _ctools_timing `cmd', c(`c') ctotal(`ctotal') ///
        stata("Pre-plugin setup" `=`call' - `start'' `s' "Display output" `=`now' - `posted'') ///
        wall(`=`now' - `start'') threads(`=scalar(__cbinary_threads_max)') ///
        openmp(`=scalar(__cbinary_openmp_enabled)')
end

* The Mata functions below use _ctools_ebv's _ctools_ebv_omit() for the
* names of omitted terms.
capture mata: mata drop _cbinary_columns()
capture mata: mata drop _cbinary_results()
capture mata: mata drop _cbinary_named()
capture mata: mata drop _cbinary_rules_matrix()
capture mata: mata drop _cbinary_collnotes()
capture mata: mata drop _cbinary_plain()
mata:
/* The plugin's term map __cbinary_cols: row 1 each term's source (1-based;
 * the outcome is source 1), row 2 the level it indicates (-1 for the
 * variable itself), row 3 1 for a base placeholder. Sets the caller's local
 * srcvars. */
void _cbinary_columns(string scalar dep, string scalar tvars, string scalar tlev,
    string scalar isbase)
{
    string rowvector x, src
    real rowvector lev, base
    real matrix cols
    real scalar K, k, pos
    transmorphic A

    x = tokens(tvars)
    K = cols(x)
    lev = (tlev == "" ? J(1, K, -1) : strtoreal(tokens(tlev)))
    base = (isbase == "" ? J(1, K, 0) : strtoreal(tokens(isbase)))
    A = asarray_create()
    src = dep
    asarray(A, dep, 1)
    cols = J(3, max((K, 1)), 0)
    for (k = 1; k <= K; k++) {
        if (asarray_contains(A, x[k]) & x[k] != dep) pos = asarray(A, x[k])
        else {
            src = src, x[k]
            pos = cols(src)
            asarray(A, x[k], pos)
        }
        cols[1, k] = pos
        cols[2, k] = lev[k]
        cols[3, k] = base[k]
    }
    st_matrix("__cbinary_cols", cols)
    st_local("srcvars", invtokens(src))
}

/* e(b), e(V) and e(Cns) from the plugin's results (in e(b)'s layout): the
 * terms (a base keeps its name, an omitted term gets the o operator), then
 * _cons; equation dep. Cns has a row for every base or omitted term, as
 * ml's automatic constraints. Sets the caller's local ncns. */
void _cbinary_results(string scalar bname, string scalar Vname, string scalar Cname,
    string scalar names, real scalar cons, string scalar dep)
{
    string rowvector nm, out
    real rowvector flags, b
    real matrix V, C
    real scalar K, T, k, r, nc

    nm = tokens(names)
    K = cols(nm)
    T = K + cons
    flags = (K ? st_matrix("__cbinary_flags")[1, 1..K] : J(1, 0, .))
    b = st_matrix("__cbinary_b")
    V = st_matrix("__cbinary_V")
    out = J(1, T, "")
    for (k = 1; k <= K; k++) {
        out[k] = (flags[k] == 2 | flags[k] == 3) ? _ctools_ebv_omit(nm[k]) : nm[k]
    }
    if (cons) out[T] = "_cons"
    nc = sum(flags :!= 0)
    st_matrix(bname, b)
    st_matrix(Vname, V)
    stata("matrix colnames " + bname + " = " + invtokens(out))
    stata("matrix coleq " + bname + " = " + dep)
    stata("matrix colnames " + Vname + " = " + invtokens(out))
    stata("matrix rownames " + Vname + " = " + invtokens(out))
    stata("matrix coleq " + Vname + " = " + dep)
    stata("matrix roweq " + Vname + " = " + dep)
    if (nc) {
        C = J(nc, T + 1, 0)
        r = 0
        for (k = 1; k <= K; k++) {
            if (flags[k] == 0) continue
            r++
            C[r, k] = 1
        }
        st_matrix(Cname, C)
        stata("matrix colnames " + Cname + " = " + invtokens(out) + " _r")
        stata("matrix coleq " + Cname + " = " + invtokens(J(1, T, dep)) + " _Cns")
    }
    st_local("ncns", strofreal(nc))
}

/* A 1 x T matrix named from the plugin's 1 x K (or T) results src: the
 * terms' names (with o. for omitted ones), then _cons; with ones, the
 * constant's entry is 1 (e(mns)); eq, when given, the equation */
void _cbinary_named(string scalar mname, string scalar src, string scalar names,
    real scalar cons, string scalar eq, real scalar ones)
{
    string rowvector nm, out
    real rowvector flags, x, v
    real scalar K, T, k

    nm = tokens(names)
    K = cols(nm)
    T = K + cons
    flags = (K ? st_matrix("__cbinary_flags")[1, 1..K] : J(1, 0, .))
    x = st_matrix(src)
    v = J(1, T, 0)
    if (K) v[1..K] = x[1..K]
    if (cons) v[T] = (ones ? 1 : x[T])
    out = J(1, T, "")
    for (k = 1; k <= K; k++) {
        out[k] = (flags[k] == 2 | flags[k] == 3) ? _ctools_ebv_omit(nm[k]) : nm[k]
    }
    if (cons) out[T] = "_cons"
    st_matrix(mname, v)
    stata("matrix colnames " + mname + " = " + invtokens(out))
    if (eq != "") stata("matrix coleq " + mname + " = " + eq)
}

/* e(rules): the perfect-prediction rules in order, then a row (4, 0, 0, 0)
 * for each term omitted as collinear and (7, 0, 0, 0) for a base level
 * without observations, in term order; rows named by the terms; J(1, 4, 0)
 * when there are none */
void _cbinary_rules_matrix(string scalar mname, string scalar names)
{
    string rowvector nm, rn
    real matrix R, P
    real rowvector flags
    real scalar n, K, k

    nm = tokens(names)
    K = cols(nm)
    n = st_numscalar("__cbinary_nrules")
    R = J(0, 4, .)
    rn = J(1, 0, "")
    if (n > 0) {
        P = st_matrix("__cbinary_rules")
        for (k = 1; k <= n; k++) {
            R = R \ P[k, 1..4]
            rn = rn, nm[P[k, 5]]
        }
    }
    flags = (K ? st_matrix("__cbinary_flags")[1, 1..K] : J(1, 0, .))
    for (k = 1; k <= K; k++) {
        if (flags[k] != 2 & flags[k] != 4) continue
        R = R \ ((flags[k] == 2 ? 4 : 7), 0, 0, 0)
        rn = rn, nm[k]
    }
    if (rows(R) == 0) {
        st_matrix(mname, J(1, 4, 0))
        return
    }
    st_matrix(mname, R)
    stata("matrix rownames " + mname + " = " + invtokens(rn))
}

/* "note: x omitted because of collinearity." for each term omitted as
 * collinear, and "note: x identifies no observations in the sample." for a
 * base level without any, in term order */
void _cbinary_collnotes(string scalar names)
{
    string rowvector nm
    real rowvector flags
    real scalar K, k

    nm = tokens(names)
    K = cols(nm)
    if (!K) return
    flags = st_matrix("__cbinary_flags")[1, 1..K]
    for (k = 1; k <= K; k++) {
        if (flags[k] == 2) printf("{txt}note: {bf:%s} omitted because of collinearity.\n", nm[k])
        if (flags[k] == 4) {
            printf("{txt}note: {bf:%s} identifies no observations in the sample.\n",
                subinstr(nm[k], "b.", ".", 1))
        }
    }
}

/* A term's variables without levels or operators (1.rep78 -> rep78,
 * 5.rep78#0.foreign -> rep78#foreign), as _rmcoll names a term in its
 * message when the term separates the outcomes */
string scalar _cbinary_plain(string scalar name)
{
    string rowvector parts
    real scalar i, dot

    parts = tokens(subinstr(name, "#", " "))
    for (i = 1; i <= cols(parts); i++) {
        dot = strrpos(parts[i], ".")
        if (dot) parts[i] = substr(parts[i], dot + 1, .)
    }
    return(invtokens(parts, "#"))
}
end
