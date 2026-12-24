*! version 1.7.0 20261216 github.com/mdroste/stata-ctools
*! original: Stata's regress (regress.ado 1.6.4, December 1, 2025)
*! original: Stata's areg (areg.ado 2.6.5, January 7, 2026)
*! original: see help cregress for details

* Linear regression as regress, and with one absorbed variable as areg. The
* plugin (src/cregress) fits the model: means, cross products, collinearity,
* coefficients and the OLS, robust (HC1, HC2, HC3) and clustered (one or
* more cluster variables) covariances. This file marks the sample, expands factor variables, posts
* e() and displays the results.
*
* Routes away from the plugin:
*   - vce(bootstrap) and vce(jackknife) run the prefix (_vce_parserun) on
*     cregress itself, as regress does.
*   - vce(hac ...), more than 8 cluster variables, vce(hc2|hc3 clustvar[,
*     dfadjust]), dfci and dfpvalues (but for multiway clusters) and
*     compat(regress) run Stata's regress (areg with absorb()).
*   - absorb() with more than one variable, or with i./# terms, runs
*     creghdfe.
*
* Postestimation is in cregress_p.ado: e(predict) must be one program name
* with the default_xb property (margins reads the property by name), and
* e(estat_cmd) is "cregress_p @estat".
*
* Plugin contract (src/cregress/cregress_impl.c): the varlist is the source
* variables (y first; each variable once), [absorbed variable], [cluster
* variables, less the absorbed one], [weight variable], sample marker. Matrix __cregress_cols (2 x
* K) gives each column's source variable and the level it indicates (-1:
* the variable itself). Scalars __cregress_* carry the settings in and the
* results out; __cregress_V (and __cregress_Vmb) the covariance of the kept
* coefficients with the constant last.
program define cregress, eclass byable(recall) prop(svyb svyj swml mi)
    version 14.1
    local ver = string(_caller())
    local by = _by()
    local typed : copy local 0
    local zero : copy local 0
    if replay() & `by' error 190

    * Under by:, the by-group exists only in mark/marksample here: every
    * route of _cregress_fit (regress, areg, creghdfe, the plugin) gets it as an
    * explicit marker. regress refuses by: with vce(bootstrap|jackknife).
    if `by' & !replay() {
        syntax [anything(equalok)] [if] [in] [aw fw iw pw] [, VCE(string) *]
        local by_opts : copy local options
        local by_k = strlower(word(`"`vce'"', 1))
        local by_k : subinstr local by_k "," ""
        if "`by_k'" != "" {
            local 0 , `by_k'
            capture syntax [, BOOTstrap BStrap JACKknife JACKNife JKnife *]
            if "`bootstrap'`bstrap'`jackknife'`jacknife'`jknife'" != "" {
                local by_t = cond("`bootstrap'`bstrap'" != "", "bootstrap", "jackknife")
                di as error "the by prefix may not be used with vce(`by_t') option"
                exit 190
            }
        }
        tempvar bytouse
        mark `bytouse' `if' `in'
        local zero `"`anything' if `bytouse'"'
        if "`weight'" != "" local zero `"`zero' [`weight'`exp']"'
        if `"`vce'"' != "" local by_opts `"vce(`vce') `by_opts'"'
        if `"`by_opts'"' != "" local zero `"`zero', `by_opts'"'
        local 0 : copy local zero
    }

    * A failure or Break leaves none of the plugin's scalars and matrices, no
    * running fit and, from the post to the last result (__cregress_posting,
    * set by _cregress_fit), no placeholders or partial results in e(). Break
    * is recognized only inside _cregress_fit.
    local __cregress_posting
    nobreak {
        capture noisily break _cregress_fit `ver' `by' `"`typed'"' `zero'
        local rc = _rc
        if `rc' {
            if "`__cregress_posting'" != "" ereturn clear
            capture plugin call ctools_plugin, "cregress fitdrop"
            foreach x in hX hvl hlab hval htxt {
                capture mata: rmexternal("_cregress_`x'")
            }
            capture _ctools_cleanup cregress
            exit `rc'
        }
    }
end

* _cregress_fit <caller version> <under by:> <arguments as typed> <arguments>
* (under by: the arguments carry the by-group as an if)
program define _cregress_fit, eclass
    version 14.1
    gettoken ver 0 : 0
    gettoken by 0 : 0
    gettoken typed 0 : 0
    local vv version `ver', missing:

    if replay() {
        * results cregress routed to regress or areg replay as theirs
        if inlist("`e(cmd)'", "regress", "areg") & "`e(cregress_route)'" == "1" {
            `e(cmd)' `0'
            exit
        }
        if "`e(cmd)'" != "cregress" error 301
        _cregress_replay `0'
        exit
    }

    quietly _ctools_clock __ct_start
    _ctools_cleanup cregress
    local cmdline `"cregress `typed'"'
    local zero : copy local 0

    * The plugin addresses at most 2^31 - 1 observations: larger datasets
    * are regress's
    if _N > 2147483647 {
        local 0 : copy local zero
        syntax [anything(equalok)] [if] [in] [aw fw iw pw] [, Absorb(passthru) THReads(passthru) Verbose COMPat(passthru) *]
        if "`weight'" != "" local wgt [`weight'`exp']
        local native = cond(`"`absorb'"' == "", "regress", "areg")
        di as text "(cregress: more than 2,147,483,647 observations; estimated by Stata's `native')"
        `vv' `native' `anything' `if' `in' `wgt', `absorb' `options'
        ereturn hidden local cregress_route 1
        exit
    }

    * vce(bootstrap) and vce(jackknife): the prefix runs cregress
    syntax [anything(equalok)] [if] [in] [aw fw iw pw] [, VCE(string) *]
    * (vce(cluster ...) is not a resampling request; _vce_parserun would
    * also refuse multiway clusters from a caller not named regress)
    local vce_k0 = strlower(word(`"`vce'"', 1))
    local vce_k0 : subinstr local vce_k0 "," ""
    local vce_cl0 = strlen("`vce_k0'") >= 2 & "`vce_k0'" == substr("cluster", 1, strlen("`vce_k0'"))
    if `"`vce'"' != "" & !`vce_cl0' {
        local 0 : copy local zero
        `vv' _vce_parserun cregress, smark(CLuster) eq(NOConstant) : `0'
        if "`s(exit)'" != "" {
            ereturn local cmdline `"`cmdline'"'
            exit
        }
    }

    local 0 : copy local zero
    syntax varlist(fv ts) [if] [in] [aw fw iw pw] [, ///
        noCONStant Hascons TSScons VCE(string) Robust CLuster(passthru) HC2 HC3 ///
        Level(cilevel) beta EForm(passthru) DEPname(name) MSE1 ///
        noHEader noTABle PLus Absorb(string) NOABSorbtest ///
        dfci DFPValues CLUSTERTable ///
        THReads(integer 0) Verbose COMPat(string) *]
    * With factor-variable operators regress removes collinear regressors in
    * order (later ones go), as _rmcoll; without, its sweep pivots on the
    * largest remaining diagonal
    local hasfv = ("`s(fvops)'" == "true")
    local hasts = ("`s(tsops)'" == "true")
    _get_diopts diopts options, `options'
    if `"`options'"' != "" {
        gettoken bad : options, bind
        di as error "option {bf:`bad'} not allowed"
        exit 198
    }
    if !inlist("`compat'", "", "regress") {
        di as error "cregress: compat() must be compat(regress)"
        exit 198
    }
    if !inrange(`threads', 0, 256) {
        di as error "cregress: threads() must be between 0 and 256"
        exit 198
    }
    local displayopts level(`level') `beta' `eform' `header' `table' `plus' `diopts'

    * an empty absorb() is refused, as by areg: a program whose macro of
    * absorbed variables is empty would otherwise get a model without them
    if `"`absorb'"' == "" & ustrregexm(`"`zero'"', "a[bsor]*\( *\)") {
        local 0 : copy local zero
        syntax [anything(equalok)] [if] [in] [aw fw iw pw] [, *]
        while `"`options'"' != "" {
            gettoken opt options : options, bind
            if ustrregexm(`"`opt'"', "^a(b(s(o(r(b)?)?)?)?)?\( *\)$") {
                di as error "option {bf:absorb()} incorrectly specified"
                exit 198
            }
        }
        local 0 : copy local zero
    }

    * absorb(): one variable is areg's model, here; more go to creghdfe
    local absvar
    if `"`absorb'"' != "" {
        local abs : list retokenize absorb
        local nabs : word count `abs'
        local simple = !strpos(`"`abs'"', ".") & !strpos(`"`abs'"', "#") & !strpos(`"`abs'"', ",")
        if `simple' & `nabs' == 1 {
            confirm variable `abs'
            unab absvar : `abs', max(1)
            * as areg: no iweights, hc2/hc3 options or depname()
            if "`weight'" == "iweight" {
                di as error "iweights not allowed"
                exit 101
            }
            if "`hc2'`hc3'`depname'" != "" {
                local bad = cond("`depname'" != "", "depname()", "`hc2'`hc3'")
                if "`hc2'" != "" & "`hc3'" != "" local bad hc2
                di as error "option {bf:`bad'} not allowed"
                exit 198
            }
            if `"`constant'`hascons'`tsscons'`mse1'`beta'`eform'`plus'"' != "" {
                local bad : word 1 of `constant' `hascons' `tsscons' `mse1' `beta' `plus' `=cond(`"`eform'"' != "", "eform()", "")'
                di as error "option {bf:`bad'} not allowed with {bf:absorb()}"
                exit 198
            }
        }
        else {
            if "`compat'" != "" {
                di as error "cregress: compat(regress) allows one variable in absorb()"
                exit 198
            }
            if "`constant'`hascons'`tsscons'`mse1'`beta'`depname'`dfci'`dfpvalues'`clustertable'" != "" {
                di as error "cregress: with more than one absorbed effect only creghdfe's options are allowed"
                exit 198
            }
            di as text "(cregress: absorb(`abs') estimated by creghdfe)"
            local vceopt
            if `"`vce'"' != "" local vceopt vce(`vce')
            if "`weight'" != "" local wgt [`weight'`exp']
            local thropt
            if `threads' local thropt threads(`threads')
            `vv' creghdfe `varlist' `if' `in' `wgt', absorb(`absorb') `vceopt' `robust' ///
                `cluster' `hc2' `hc3' `displayopts' `thropt' `verbose'
            exit
        }
    }

    * Covariance. vce(hac ...), vce(hc2|hc3 clustvar ...) and dfadjust are
    * not in the plugin: those fits are regress's own.
    local fallback = ("`compat'" == "regress")
    local vce_l = strlower(strtrim(`"`vce'"'))
    gettoken vce_k vce_rest : vce_l, parse(" ,")
    if "`vce_k'" == "hac" local fallback 1
    if inlist("`vce_k'", "hc2", "hc3") & strtrim(`"`vce_rest'"') != "" {
        local fallback 1
        if `by' {
            di as error `"vce(`vce') may not be combined with by"'
            exit 190
        }
    }
    * under by, vce(cluster a b) is refused on every route
    local vce_len = strlen("`vce_k'")
    if `by' & `vce_len' >= 2 & "`vce_k'" == substr("cluster", 1, `vce_len') {
        gettoken vce_cl : vce_rest, parse(",")
        if `: word count `vce_cl'' > 1 {
            di as error "multiway cluster may not be combined with by"
            exit 190
        }
    }
    local multi 0
    local nclust 0
    if !`fallback' {
        * cluster() without vce() takes one variable, as in regress
        if `"`vce'"' == "" & regexm(`"`cluster'"', "\((.*)\)$") {
            if wordcount(regexs(1)) > 1 {
                di as error "too many variables specified"
                di as error "option {bf:cluster()} incorrectly specified"
                exit 198
            }
        }
        _vce_parse, argopt(CLuster) opt(OLS Robust HC2 HC3) old pwallowed(hc2) ///
            : [`weight'`exp'], vce(`vce') `robust' `cluster'
        local vcekind `r(vce)'
        local clustvar `r(cluster)'
        * (_vce_parse accepts robust with vce(cluster ...); regress does not)
        if "`robust'" != "" & `"`vce'"' != "" {
            di as error "options {bf:vce()} and {bf:robust} may not be combined"
            exit 198
        }
        if "`vcekind'" == "" {
            * robust and cluster() without vce(); pweights imply robust
            if "`robust'" != "" | "`weight'" == "pweight" local vcekind robust
            else local vcekind ols
        }
        * several cluster variables: the plugin takes up to 8
        local nclust : word count `clustvar'
        local multi = (`nclust' > 1)
        if `multi' {
            if `nclust' > 8 local fallback 1
            else {
                if "`beta'" != "" {
                    di as error "{p}options {bf:vce(cluster} {it:varlist}{bf:)} and {bf:beta} may not be combined{p_end}"
                    exit 184
                }
                opts_exclusive "`dfci' `dfpvalues'"
                if "`clustertable'" != "" {
                    capture findfile cluster_multiway_table.ado
                    if _rc {
                        di as error "option {bf:clustertable} requires Stata 18 or later"
                        exit 199
                    }
                }
                local displayopts `displayopts' `dfci' `dfpvalues' `clustertable'
                * regress ignores hascons with several cluster variables: it
                * fits the regressors without a constant
                if "`hascons'" != "" & "`absvar'" == "" {
                    local constant noconstant
                    local hascons
                }
            }
        }
        * The hc2 and hc3 options, as regress reads them: vce() conflicts
        * with them, and cluster(), robust and pweights take precedence
        * (both: HC2, as regress computes them, which posts e(vce) "hc2 hc3")
        local hcopt = cond("`hc2'" != "", "hc2", "`hc3'")
        if "`hc2'`hc3'" != "" {
            if `"`vce'"' != "" {
                if !inlist("`vcekind'", "ols", "robust", "`hc2'", "`hc3'") {
                    opts_exclusive "vce(`vcekind') `hcopt'"
                }
                local vcekind `hcopt'
            }
            else if "`cluster'`robust'" == "" & "`weight'" != "pweight" local vcekind `hcopt'
        }
        * the reporting options of vce(hc2), vce(hc3) and one cluster variable
        if !`multi' & "`dfci'`dfpvalues'`clustertable'" != "" local fallback 1
    }
    if `fallback' {
        local fopts `constant' `hascons' `tsscons' `robust' `cluster' `hc2' `hc3' `beta' ///
            `eform' `mse1' `header' `table' `plus' `dfci' `dfpvalues' `clustertable' ///
            level(`level') `diopts'
        if `"`vce'"' != "" local fopts vce(`vce') `fopts'
        if "`depname'" != "" local fopts depname(`depname') `fopts'
        if "`weight'" != "" local wgt [`weight'`exp']
        if "`absvar'" != "" {
            di as text "(cregress: estimated by Stata's areg)"
            `vv' areg `varlist' `if' `in' `wgt', absorb(`absvar') `fopts' `noabsorbtest'
            ereturn hidden local cregress_route 1
        }
        else {
            di as text "(cregress: estimated by Stata's regress)"
            `vv' regress `varlist' `if' `in' `wgt', `fopts'
            ereturn hidden local cregress_route 1
        }
        exit
    }
    if "`absvar'" != "" & inlist("`vcekind'", "hc2", "hc3") {
        local fopts vce(`vcekind') level(`level') `header' `table' `diopts' `noabsorbtest'
        if "`weight'" != "" local wgt [`weight'`exp']
        di as text "(cregress: estimated by Stata's areg)"
        `vv' areg `varlist' `if' `in' `wgt', absorb(`absvar') `fopts'
        ereturn hidden local cregress_route 1
        exit
    }
    local vcecode = cond("`vcekind'" == "ols", 0, cond("`vcekind'" == "robust", 1, ///
        cond("`vcekind'" == "hc2", 2, cond("`vcekind'" == "hc3", 3, 4))))
    if `vcecode' == 4 & "`clustvar'" == "" local vcecode 1

    gettoken depvar indepvars : varlist
    _fv_check_depvar `depvar'
    if "`depname'" == "" local depname `depvar'
    if "`indepvars'" == "" & "`constant'" != "" {
        * nothing to estimate: regress's answer
        di as text "(cregress: estimated by Stata's regress)"
        if "`weight'" != "" local wgt [`weight'`exp']
        local fopts `constant' `hascons' `tsscons' `robust' `cluster' `hc2' `hc3' `mse1' ///
            `displayopts'
        if `"`vce'"' != "" local fopts vce(`vce') `fopts'
        `vv' regress `varlist' `if' `in' `wgt', `fopts'
        ereturn hidden local cregress_route 1
        exit
    }
    * with both, hascons wins, as in regress (several cluster variables: above)
    if "`hascons'" != "" local constant

    * The plugin, before the sample marker and _ctools_fvnative need it
    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    capture confirm number 0
    local thropt
    if `threads' > 0 local thropt threads(`threads')

    * Missing values. With plain numeric names (and a numeric cluster and
    * absorbed variable) the plugin drops the rows that have one as it
    * loads, and marks them 0, so no marksample or markout pass reads the
    * data first (about 55 ms at 10M rows with 6 variables, 170 ms with 21,
    * and 50 ms more for each of the cluster and absorbed variables).
    * Without if, in or by (and with no weight or one numeric variable) the
    * marker is made without a pass too: the plugin's load writes its 1s and
    * applies the weight rules (screen 2; screen 1 marks if, in, weights and
    * by first). The same holds with i.f terms of the forms
    * _ctools_fvnative builds (screen 3): their levels are then found before
    * the missing values are dropped, and the plugin checks that each still
    * has a row; when one has none (regress would name other levels) the
    * terms are built again on the marker as the plugin left it (screen 0).
    * Other models mark the sample here (a string variable marks out every
    * observation, as in regress).
    local screen 0
    local fvbase
    * fillok: no if, in or by, and no weight or a numeric variable as one,
    * whose rules (mark's) the plugin applies
    local fillok = !`by' & `"`if'`in'"' == ""
    if "`weight'" != "" {
        local wexp0 = strtrim(substr(strtrim(`"`exp'"'), 2, .))
        capture confirm numeric variable `wexp0', exact
        if _rc | `: word count `wexp0'' != 1 local fillok 0
    }
    * regress drops the rows with a negative iweight when the covariance is
    * robust, hc2, hc3 or clustered by one variable: the marker leaves them
    * out (dropneg)
    local dropneg
    if "`weight'" == "iweight" & `vcecode' & !`multi' {
        local fillok 0
        local dropneg = strtrim(substr(strtrim(`"`exp'"'), 2, .))
    }
    if !strpos("`varlist'", "#") & !`hasts' {
        if !strpos("`varlist'", ".") {
            capture confirm numeric variable `varlist' `clustvar' `absvar'
            if !_rc local screen = cond(`fillok', 2, 1)
        }
        else if "`__ctools_plugin_hdfe_fvlevels'" == "1" & !strpos("`depvar'", ".") {
            local fvok 1
            foreach term of local indepvars {
                if !ustrregexm("`term'", "^((i|ib[0-9]+|ibn|ib\(first\)|ib\(last\))\.)?[A-Za-z_][A-Za-z0-9_]*$") {
                    local fvok 0
                }
            }
            if `fvok' {
                capture fvrevar `indepvars', list
                if !_rc {
                    local fvbase `r(varlist)'
                    capture confirm numeric variable `depvar' `fvbase' `clustvar' `absvar'
                    if !_rc local screen 3
                }
            }
        }
    }

    * The previous results are released before the marker is made: posting
    * a new e(sample) while the old one is held costs a pass over the data
    * (about 170 ms at 10M rows). They stay when the qualifiers, weights or
    * options may read them (e( or _b[, _se[, _coef[ as a token), and when
    * regress could refuse the model before it estimates, which keeps them:
    * an if, in or weight expression that does not evaluate (tried on one
    * observation), time-series operators on data not tsset, a noninteger
    * fweight or a negative or noninteger factor
    * variable (r(401), r(452); the plugin's check reads every observation,
    * so under by: those models keep the old order). Of the refusals regress
    * makes with the previous results kept, r(2001) alone (one observation)
    * comes after the release.
    local clear = !ustrregexm(`"`zero'"', "(^|[^A-Za-z0-9_])(e[(]|_b\[|_se\[|_coef\[)")
    if `clear' & _N > 0 {
        if `"`if'"' != "" {
            capture quietly count `if' in 1
            if _rc local clear 0
        }
        if `"`in'"' != "" {
            capture quietly count `in'
            if _rc local clear 0
        }
        if "`weight'" != "" {
            local wexp0 = substr(strtrim(`"`exp'"'), 2, .)
            capture quietly count if (`wexp0') in 1
            if _rc local clear 0
        }
        * time-series operators without tsset data: r(111)
        if `hasts' & "`: char _dta[_TStvar]'" == "" local clear 0
    }
    * Screen 3: the levels of the i.f terms first, on a marker of the
    * qualifiers and weights alone (marksample refuses a noninteger fweight
    * here, _ctools_fvnative declines negative or noninteger levels); that
    * marker, the last variable, is then dropped at no cost before the
    * release. Otherwise the plugin's check reads the fweight and the factor
    * variables.
    local fvn_tried 0
    local touse
    if `screen' == 3 {
        marksample tq, novarlist
        if `"`dropneg'"' != "" quietly replace `tq' = 0 if (`dropneg') < 0
        _ctools_fvnative `indepvars', touse(`tq') plugin(`__ctools_plugin') `thropt'
        local fvn_tried 1
        if !`__fvn_ok' local clear 0
        if `clear' drop `tq'
        else local touse `tq'
    }
    else if `clear' & ("`weight'" == "fweight" | `hasfv') {
        local chkvars
        local chkopt
        if "`weight'" == "fweight" {
            local wexp0 = strtrim(substr(strtrim(`"`exp'"'), 2, .))
            capture confirm numeric variable `wexp0', exact
            if _rc | `: word count `wexp0'' != 1 local clear 0
            local chkvars `wexp0'
            local chkopt fw
        }
        if `hasfv' {
            mata: st_local("fvars", _cregress_fvars(st_local("indepvars")))
            if "`fvars'" == "?" local clear 0
            else local chkvars `chkvars' `fvars'
        }
        if `by' local clear 0
        if `clear' & "`chkvars'" != "" {
            capture plugin call ctools_plugin `chkvars' `in', "cregress check `chkopt'"
            if _rc local clear 0
            else if scalar(__cregress_check) != 1 local clear 0
        }
    }
    if `clear' ereturn clear
    * The fit's computation overlaps Stata's e(sample) pass (ereturn post
    * reads every observation: 65 ms at 10M rows of 188 bytes): fitstart
    * reads and marks the data and leaves the computation running, e(sample)
    * is posted with placeholders for e(b) and e(V), and fitfinish returns
    * the results, which ereturn repost puts in place. Only where the post
    * needs nothing the fit decides: no factor variables (their estimability
    * information is posted with the fit's names), no hascons (the fit
    * decides the constant), and the previous results already released (a
    * failure after the post then leaves none, as it does without the
    * overlap). fitstart finishes a small fit itself (__cregress_started 0:
    * the overlap would cost more than it hides) and the usual post follows.
    local async = `clear' & !`hasfv' & "`hascons'" == ""

    * The sample. The plugin counts it: r(2000) when it is empty, r(2001)
    * with one observation; a count here would read the marker again.
    * plug_screen: what the plugin does with the marker (CREG_SCREEN_*)
    local plug_screen = cond(inlist(`screen', 1, 2, 3), 1, 0)
    if "`touse'" == "" {
        if `screen' == 2 | (`screen' == 3 & `fillok') {
            tempvar touse
            quietly mata: (void) st_addvar("byte", st_local("touse"), 1)
            local plug_screen 2
        }
        else if inlist(`screen', 1, 3) marksample touse, novarlist
        else {
            marksample touse
            if "`clustvar'" != "" markout `touse' `clustvar', strok
            if "`absvar'" != "" markout `touse' `absvar', strok
        }
        if `"`dropneg'"' != "" quietly replace `touse' = 0 if (`dropneg') < 0
    }
    if `hasfv' & "`weight'" != "" {
        _ctools_fvfreq `varlist' [`weight'`exp'], touse(`touse')
        gettoken depvar indepvars : varlist
    }
    local depsrc `depvar'
    if strpos("`depvar'", ".") {
        tsrevar `depvar'
        local depsrc `r(varlist)'
    }

    * Twice at most: a second time when the i.f terms of screen 3 do not
    * serve (they are then built on a marker without missing values)
    forvalues pass = 1/2 {
        * Regressors: i.f terms built by the plugin (_ctools_fvnative), plain
        * names as they are, anything else through fvrevar and fvexpand
        * (screen 3 found its levels above, the first time)
        local fvn_now = (`pass' > 1 | !`fvn_tried')
        if `fvn_now' local __fvn_ok 0
        local names_all
        local termvars
        local termlev
        if "`indepvars'" != "" {
            local ops = strpos("`indepvars'", ".") | strpos("`indepvars'", "#")
            if `fvn_now' & `ops' & "`__ctools_plugin_hdfe_fvlevels'" == "1" {
                _ctools_fvnative `indepvars', touse(`touse') plugin(`__ctools_plugin') `thropt'
            }
            if `screen' == 3 & !`__fvn_ok' {
                * not the plugin's terms after all: the missing values here
                markout `touse' `depvar' `fvbase'
                if "`clustvar'" != "" markout `touse' `clustvar', strok
                if "`absvar'" != "" markout `touse' `absvar', strok
                local screen 0
                local plug_screen 0
                continue
            }
            if `__fvn_ok' {
                local termvars `__fvn_vars'
                local names_all `__fvn_names'
                local termlev `__fvn_levels'
            }
            else if !`ops' {
                local termvars : list retokenize indepvars
                local names_all `termvars'
            }
            else {
                fvrevar `indepvars' if `touse'
                local termvars `r(varlist)'
                fvexpand `indepvars' if `touse'
                local names_all `r(varlist)'
            }
        }
        local is_base
        local est_names `names_all'
        local est_vars `termvars'
        local est_lev `termlev'
        if strpos("`names_all'", ".") {
            _ctools_fvsplit, names(`names_all') vars(`termvars')
            local is_base `r(base)'
            local est_names `r(names)'
            local est_vars `r(vars)'
            if `__fvn_ok' {
                _ctools_fvsplit, names(`names_all') vars(`termlev')
                local est_lev `r(vars)'
            }
        }
        local Kx : word count `est_vars'
        local K = `Kx' + 1
        local T : word count `names_all'

        * Weights: one numeric variable is read as it is
        local wcode 0
        local wvar
        if "`weight'" != "" {
            local wcode = cond("`weight'" == "aweight", 1, cond("`weight'" == "fweight", 2, ///
                cond("`weight'" == "pweight", 3, 4)))
            local wexp = strtrim(substr(strtrim(`"`exp'"'), 2, .))
            capture confirm numeric variable `wexp', exact
            if _rc | `: word count `wexp'' != 1 {
                tempvar wvar
                quietly generate double `wvar' `exp' if `touse'
                local wexp `wvar'
            }
            local wvar `wexp'
        }

        * String or wide identifiers are numbered first
        * (a cluster variable that is the absorbed one is passed once: clabs
        * is its place among the cluster variables)
        local clvar_p
        local clabs 0
        local cl_i 0
        foreach cv of local clustvar {
            local ++cl_i
            if "`cv'" == "`absvar'" & !`clabs' {
                local clabs `cl_i'
                continue
            }
            capture confirm numeric variable `cv'
            if _rc {
                tempvar clnum
                quietly _ctools_group `cv' if `touse', generate(`clnum')
                local clvar_p `clvar_p' `clnum'
            }
            else local clvar_p `clvar_p' `cv'
        }
        local absvar_p
        if "`absvar'" != "" {
            local absvar_p `absvar'
            capture confirm numeric variable `absvar'
            if _rc {
                tempvar absnum
                quietly _ctools_group `absvar' if `touse', generate(`absnum')
                local absvar_p `absnum'
            }
        }

        * The source variables, each once, and every column's source and level;
        * with i.f terms built by the plugin, also each base level (the rows
        * _cregress_post copies into its small frame must show every level)
        local base_vars
        local base_lev
        if `__fvn_ok' & "`is_base'" != "" {
            mata: _cregress_bases("`is_base'", "`termvars'", "`termlev'")
        }
        * (screen 3: every variable of the terms is read, to drop its missing
        * values, also one whose only level is the base)
        local extra = cond(`screen' == 3, "`fvbase'", "")
        mata: _cregress_columns("`depsrc'", "`est_vars'", "`est_lev'", "`base_vars'", "`base_lev'", "`extra'")
        local nsrc : word count `srcvars'

        local cons = ("`constant'" == "" & "`hascons'" == "")
        if "`absvar'" != "" local cons 1
        scalar __cregress_K = `K'
        scalar __cregress_nsrc = `nsrc'
        scalar __cregress_cons = `cons'
        scalar __cregress_hascons = ("`hascons'" != "" & "`constant'" == "")
        scalar __cregress_tsscons = ("`tsscons'" != "" & "`constant'" != "")
        scalar __cregress_wtype = `wcode'
        scalar __cregress_vce = `vcecode'
        scalar __cregress_absorb = ("`absvar'" != "")
        scalar __cregress_cluster = cond(`vcecode' == 4, `nclust', 0)
        scalar __cregress_clabs = `clabs'
        if `multi' matrix __cregress_kcluster = J(1, 2^`nclust' - 1, 0)
        scalar __cregress_mse1 = ("`mse1'" != "")
        scalar __cregress_absorbtest = ("`noabsorbtest'" == "" & `vcecode' == 0)
        scalar __cregress_verbose = ("`verbose'" != "")
        scalar __cregress_ordered = (`hasfv' | "`absvar'" != "")
        scalar __cregress_projection = ("`absvar'" != "" & `vcecode' == 4 & "`clustvar'" != "`absvar'")
        scalar __cregress_screen = `plug_screen'
        scalar __cregress_levelcheck = (`screen' == 3)
        local m = `K'
        matrix __cregress_V = J(`m', `m', 0)
        matrix __cregress_Vmb = J(`m', `m', 0)
        matrix __cregress_sd = J(1, `K', .)
        * Rows for the estimability information (_cregress_post): with factor
        * variables, in a frame, so from Stata 16, and not through time-series
        * operators, whose variables a frame of copied rows would not have
        * (a square matrix: Stata names every row and column, and a 1 x 2000
        * matrix costs 7 ms to make, a 45 x 45 one 0.03 ms)
        local hframe = c(stata_version) >= 16 & `hasfv' & !`hasts' & `T' > 0 & "`absvar'" == ""
        if `hframe' {
            local hcap = 2000 + 2 * (`K' + `ncover') + 16
            local hc = ceil(sqrt(`hcap'))
            local hr = ceil(`hcap' / `hc')
            scalar __cregress_hcap = `hr' * `hc'
            matrix __cregress_hrows = J(`hr', `hc', 0)
        }

        if "`verbose'" != "" quietly _ctools_clock __ct_call
        local fitop = cond(`async', "fitstart", "fit")
        capture noisily plugin call ctools_plugin `srcvars' `absvar_p' `clvar_p' `wvar' `touse', ///
            "cregress `thropt' `fitop'"
        local rc = _rc
        if "`verbose'" != "" quietly _ctools_clock __ct_called
        if `rc' {
            * no observations: regress keeps no earlier results
            if `rc' == 2000 & "`absvar'" == "" ereturn clear
            exit `rc'
        }
        if `screen' == 3 {
            if scalar(__cregress_levels_lost) == 1 {
                local screen 0
                local plug_screen 0
                continue
            }
        }
        continue, break
    }

    * (a small fit is finished in fitstart: the post is the usual one)
    if `async' local async = (scalar(__cregress_started) == 1)
    * a failure, or Break, from here to the last result leaves no results
    * (cregress clears the placeholders and the plugin's fit)
    c_local __cregress_posting 1
    if `async' {
        _cregress_async, n(`=`T' + `cons'') touse(`touse') ///
            depname(`depname') obs(`=scalar(__cregress_N)') fitop(`thropt' fitfinish) `verbose'
        if "$CTOOLS_cregress_fault" == "post" exit 1
    }
    local K_keep = scalar(__cregress_K_keep)
    local has_cons = scalar(__cregress_has_cons)
    if scalar(__cregress_cons_added) di as text "note: option hascons false."

    * e(b), e(V), e(V_modelbased) and e(beta) (_cregress_results): every
    * term in order, zeros for base levels and omitted regressors; with
    * hascons that holds, the constant as an omitted column, as regress
    tempname b V Vmb betam
    local ocons = (!`has_cons' & "`hascons'" != "" & "`constant'" == "")
    local vce_post = cond(`vcecode' == 0, "ols", cond(`vcecode' == 1, "robust", ///
        cond(`vcecode' == 2, "hc2", cond(`vcecode' == 3, "hc3", "cluster"))))
    if `vcecode' == 2 & "`hc2'" != "" & "`hc3'" != "" & `"`vce'"' == "" local vce_post hc2 hc3
    * standardized coefficients (regress's e(beta)) of the regressors' terms
    local wantbeta = ("`absvar'" == "" & (`vcecode' != 4 | `multi'))
    local nb 0
    local dropped 0
    mata: _cregress_results("`b'", "`V'", "`Vmb'", "`betam'", `T', `K_keep', `has_cons', ///
        `ocons', `vcecode' != 0, `wantbeta')

    * e(b), e(V), e(sample) and the factor-variable information
    local N_post = scalar(__cregress_N)
    local nhrows 0
    if `hframe' local nhrows = scalar(__cregress_nhrows)
    _cregress_post `b' `V', touse(`touse') depname(`depname') obs(`N_post') ///
        hasfv(`hasfv') native(`__fvn_ok') nhrows(`nhrows') model(`varlist') ///
        base(`is_base') kx(`Kx') hascons(`has_cons') ocons(`ocons') dropped(`dropped') ///
        kkeep(`K_keep') names(`names_all') async(`async')
    * the notes, in e(b)'s order as regress: collinear terms and empty cells;
    * an empty cell's standardized coefficient is missing, also a base's
    local empty
    mata: _cregress_notes("`names_all'", "`is_base'", "`est_names'", `hasfv')
    if `nb' > 0 & "`absvar'" == "" & (`vcecode' != 4 | `multi') {
        foreach t of local empty {
            if `t' <= `nb' matrix `betam'[1, `t'] = .
        }
    }
    if "`absvar'" != "" {
        _cregress_post_areg, absvar(`absvar') vce(`vce_post') clustvar(`clustvar') vmb(`Vmb') ///
            weight(`weight')
        ereturn local cmdline `"`cmdline'"'
        if "`weight'" != "" {
            ereturn local wexp `"`exp'"'
            ereturn local wtype `weight'
        }
    }
    else {
        ereturn scalar sum_w = scalar(__cregress_sum_w)
        ereturn scalar df_m = scalar(__cregress_df_m)
        ereturn scalar df_r = scalar(__cregress_df_r)
        if "`mse1'" != "" & `vcecode' == 0 ereturn scalar df_r = scalar(__cregress_N)
        ereturn scalar F = scalar(__cregress_F)
        ereturn scalar r2 = scalar(__cregress_r2)
        ereturn scalar rmse = scalar(__cregress_rmse)
        ereturn scalar mss = scalar(__cregress_mss)
        ereturn scalar rss = scalar(__cregress_rss)
        local r2a = scalar(__cregress_r2_a)
        if "`mse1'" != "" {
            * the total's degrees of freedom over the sum of the weights
            * (with OLS iweights not truncated, unlike e(N))
            local ctss = (`has_cons' | "`hascons'`tsscons'" != "")
            local r2a = 1 - (1 - e(r2)) * (e(N) - `ctss') / ///
                cond("`weight'" == "iweight" & !`vcecode', scalar(__cregress_sum_w), e(N))
        }
        ereturn scalar r2_a = `r2a'
        ereturn scalar ll = scalar(__cregress_ll)
        if `has_cons' | ("`hascons'" != "" & "`constant'" == "") {
            ereturn scalar ll_0 = scalar(__cregress_ll_0)
        }
        ereturn scalar rank = scalar(__cregress_rank)
        if `vcecode' == 4 & !`multi' ereturn scalar N_clust = scalar(__cregress_N_clust)
        if `multi' {
            * a model with only the constant has no test
            if `T' == 0 ereturn local F
            else ereturn scalar p = Ftail(e(df_m), e(df_r), e(F))
            if "`weight'" == "iweight" {
                * regress scales these weights before it fits
                ereturn hidden scalar rmse_mb = sqrt(e(rss) * scalar(__cregress_sum_w) / e(N) ///
                    / (scalar(__cregress_sum_w) - `K_keep' - `has_cons'))
                if "`mse1'" != "" ereturn hidden scalar rmse_mb = 1
                ereturn scalar sum_w = e(N)
            }
        }
        ereturn local cmdline `"`cmdline'"'
        ereturn local title "Linear regression"
        ereturn local marginsok "XB default"
        ereturn local vce `vce_post'
        ereturn local depvar `depname'
        ereturn local cmd cregress
        ereturn local properties "b V"
        ereturn local predict cregress_p
        ereturn local model ols
        ereturn local estat_cmd "cregress_p @estat"
        if "`weight'" != "" {
            ereturn local wexp `"`exp'"'
            ereturn local wtype `weight'
        }
        if `vcecode' {
            ereturn local vcetype = cond(`vcecode' == 2, "Robust HC2", ///
                cond(`vcecode' == 3, "Robust HC3", "Robust"))
        }
        if `vcecode' == 4 ereturn local clustvar `clustvar'
        if `nb' > 0 & (`vcecode' != 4 | `multi') ereturn matrix beta = `betam'
        if `vcecode' ereturn matrix V_modelbased = `Vmb'
        ereturn hidden local marginsprop minus
        * the total's degrees of freedom in the header: N less one with a
        * centered total sum of squares (also under mse1)
        ereturn hidden scalar cregress_ctss = (`has_cons' | "`hascons'`tsscons'" != "")
        * the specification regress refits for predict and estat
        local spec_opts `constant' `hascons' `tsscons' `mse1'
        if `vcecode' == 1 local spec_opts `spec_opts' vce(robust)
        else if `vcecode' == 2 local spec_opts `spec_opts' vce(hc2)
        else if `vcecode' == 3 local spec_opts `spec_opts' vce(hc3)
        else if `vcecode' == 4 local spec_opts `spec_opts' vce(cluster `clustvar')
        ereturn hidden local cregress_vars `"`varlist'"'
        if "`weight'" != "" ereturn hidden local cregress_wgt `"[`weight'`exp']"'
        ereturn hidden local cregress_opts `"`spec_opts'"'
    }
    if `multi' _cregress_post_multi `clustvar'
    c_local __cregress_posting
    if "`verbose'" != "" quietly _ctools_clock __ct_posted

    * "(sum of wgt is #)", as regress
    if inlist("`weight'", "aweight", "pweight") | ("`weight'" == "iweight" & `vcecode' & !`multi') {
        di as text "(sum of wgt is " strtrim(string(e(sum_w), "%18.0gc")) ")"
    }
    if `multi' _cregress_multi_notes
    _cregress_display, `displayopts'
    if "`verbose'" != "" {
        if `async' _cregress_timing `__ct_start' `__ct_call' `__ct_called' `__ct_posted' ///
            `__ct_post' `__ct_finished'
        else _cregress_timing `__ct_start' `__ct_call' `__ct_called' `__ct_posted'
    }
    _ctools_cleanup cregress
end

* The combinations of several cluster variables: e(kcluster), the clusters
* of each, and e(cluster1), e(cluster2), ..., its variables (those of one
* variable, then of two, ..., in lexicographic order, as the plugin fills
* __cregress_kcluster)
program define _cregress_post_multi, eclass
    local q : word count `0'
    tempname kc
    matrix `kc' = __cregress_kcluster
    local cols
    forvalues i = 1/`=colsof(`kc')' {
        local cols `cols' cluster`i'
    }
    matrix colnames `kc' = `cols'
    matrix rownames `kc' = "#Groups"
    mata: _cregress_combinations(tokens(st_local("0")))
    ereturn matrix kcluster = `kc'
    forvalues i = `=wordcount("`cols'")'(-1)1 {
        ereturn local cluster`i' `combo`i''
    }
end

* regress's notes about them
program define _cregress_multi_notes
    tempname kc
    matrix `kc' = e(kcluster)
    local ones 0
    forvalues i = 1/`=colsof(`kc')' {
        if `kc'[1, `i'] == 1 local ++ones
    }
    if `ones' == 1 di as text "{p 0 6 2}note: one cluster combination has only one level{p_end}"
    else if `ones' di as text "{p 0 6 2}note: `ones' cluster combinations have only one level{p_end}"
    if scalar(__cregress_clipped) == 1 {
        local dash = uchar(8211)
        di as text "{p 0 6 2}note: multiway-cluster variance`dash'covariance " ///
            "{help j_cluster_multiway_pd:matrix} is not positive semidefinite.{p_end}"
    }
end

* e() of an areg fit (one absorbed variable)
program define _cregress_post_areg, eclass
    syntax, absvar(string) vce(string) [clustvar(string) vmb(string) weight(string)]
    * clusters other than the absorbed variable: areg's alternating
    * projections route, whose results areg_p and the display read
    local map = "`vce'" == "cluster" & "`clustvar'" != "`absvar'"
    local multi = `: word count `clustvar'' > 1
    ereturn scalar sum_w = scalar(__cregress_sum_w)
    ereturn scalar df_m = scalar(__cregress_df_m)
    ereturn scalar df_r = scalar(__cregress_df_r)
    ereturn scalar F = scalar(__cregress_F)
    ereturn scalar r2 = scalar(__cregress_r2)
    ereturn scalar rmse = scalar(__cregress_rmse)
    ereturn scalar mss = scalar(__cregress_mss)
    ereturn scalar rss = scalar(__cregress_rss)
    ereturn scalar tss = scalar(__cregress_tss)
    ereturn scalar r2_a = scalar(__cregress_r2_a)
    ereturn scalar ll = scalar(__cregress_ll)
    ereturn scalar ll_0 = scalar(__cregress_ll_0)
    ereturn scalar df_a = scalar(__cregress_k_absorb) - 1
    ereturn scalar k_absorb = scalar(__cregress_k_absorb)
    ereturn scalar rank = scalar(__cregress_rank)
    ereturn scalar rc = 0
    if "`vce'" == "cluster" & !`multi' ereturn scalar N_clust = scalar(__cregress_N_clust)
    if e(F) == 0 {
        ereturn scalar df_m = 0
        ereturn scalar F = .
    }
    ereturn scalar p = Ftail(e(df_m), e(df_r), e(F))
    if `map' {
        * that route tests nothing in a model with only the constant, and
        * without a variance of the constant takes the total mean square
        * over N (copies of e(b) and e(V): with version below 16 in the
        * calling do-file Stata refuses colsof(e(b)) in an expression)
        tempname eb eV
        matrix `eb' = e(b)
        matrix `eV' = e(V)
        local k = colsof(`eb')
        if `k' == 1 {
            ereturn local F
            ereturn local p
        }
        if el(`eV', `k', `k') == 0 {
            ereturn scalar r2_a = 1 - (e(rss) / scalar(__cregress_df_r_ols)) / (e(tss) / e(N))
        }
    }
    if !missing(scalar(__cregress_r2_c)) {
        ereturn hidden scalar r2_c = scalar(__cregress_r2_c)
        ereturn scalar F_absorb = ((e(r2) - e(r2_c)) / e(df_a)) / ((1 - e(r2)) / e(df_r))
        ereturn scalar p_absorb = Ftail(e(df_a), e(df_r), e(F_absorb))
    }
    ereturn historical(9.2) scalar ar2 = e(r2_a)
    ereturn local footnote areg_footnote
    ereturn local title "Linear regression, absorbing indicators"
    ereturn hidden local title2 "Absorbed variable: `absvar'"
    ereturn local predict areg_p
    ereturn local marginsnotok Residuals SCore D XBD
    ereturn hidden local marginsprop nolinearize
    ereturn local vce `vce'
    ereturn local properties "b V"
    ereturn local model ols
    ereturn local absvar `absvar'
    if "`vce'" != "ols" {
        ereturn local vcetype Robust
        * the projection route keeps the scaled weights' units
        if `map' & inlist("`weight'", "aweight", "pweight") {
            matrix `vmb' = `vmb' * (scalar(__cregress_sum_w) / e(N))
        }
        ereturn matrix V_modelbased = `vmb'
    }
    if "`vce'" == "cluster" ereturn local clustvar `clustvar'
    ereturn hidden local estmethod = cond(`map', "MAP", "areg")
    if `map' {
        ereturn local apm projection
        ereturn hidden local map_method projection
        tempname ks dfa ka
        matrix `ks' = (scalar(__cregress_ksingle))
        matrix rownames `ks' = singletons
        matrix colnames `ks' = `absvar'
        matrix `dfa' = (e(df_a))
        matrix rownames `dfa' = df
        matrix colnames `dfa' = `absvar'
        matrix `ka' = (e(k_absorb))
        matrix rownames `ka' = absvar
        matrix colnames `ka' = `absvar'
        ereturn matrix ksingle = `ks'
        ereturn matrix dfabsorb = `dfa'
        ereturn matrix kabsorb = `ka'
        ereturn hidden scalar df_r_mb = scalar(__cregress_df_r_ols)
        tempname vmbi
        matrix `vmbi' = invsym(e(V_modelbased))
        ereturn hidden scalar rank_mb = `k' - diag0cnt(`vmbi')
        ereturn hidden scalar adjdf = 0
        ereturn hidden scalar tss_w = scalar(__cregress_tss_w)
        ereturn hidden scalar mss_w = scalar(__cregress_tss_w) - e(rss)
        ereturn hidden scalar r2_w = 1 - e(rss) / scalar(__cregress_tss_w)
    }
    ereturn local cmd cregress
end

* The plugin's column map __cregress_cols: row 1 each column's source
* (1-based), row 2 the level it indicates, -1 for the variable itself. Sets
* the caller's local srcvars: the sources, then the variables of extra that
* are not among them (read only for their missing values). bvars and blev:
* base levels (variable,
* level) for the rows of the estimability information, as __cregress_cover
* (2 x __cregress_ncover: source, level; those whose variable is a source),
* and the caller's local ncover.
capture mata: mata drop _cregress_columns()
capture mata: mata drop _cregress_bases()
capture mata: mata drop _cregress_fvars()
capture mata: mata drop _cregress_notes()
capture mata: mata drop _cregress_combinations()
capture mata: mata drop _cregress_hget()
capture mata: mata drop _cregress_hput()
capture mata: mata drop _cregress_hcheck()
mata:
void _cregress_columns(string scalar dep, string scalar xvars, string scalar xlev,
    string scalar bvars, string scalar blev, string scalar extra)
{
    string rowvector x, src, bv, ex
    real rowvector lev, bl
    real matrix cols, cover
    real scalar K, k, pos, nc
    transmorphic A

    x = tokens(xvars)
    K = cols(x) + 1
    lev = (xlev == "" ? J(1, K - 1, -1) : strtoreal(tokens(xlev)))
    A = asarray_create()
    src = dep
    asarray(A, dep, 1)
    cols = J(2, K, -1)
    cols[1, 1] = 1
    for (k = 1; k < K; k++) {
        if (asarray_contains(A, x[k])) pos = asarray(A, x[k])
        else {
            src = src, x[k]
            pos = cols(src)
            asarray(A, x[k], pos)
        }
        cols[1, k + 1] = pos
        cols[2, k + 1] = lev[k]
    }
    ex = tokens(extra)
    for (k = 1; k <= cols(ex); k++) {
        if (asarray_contains(A, ex[k])) continue
        src = src, ex[k]
        asarray(A, ex[k], cols(src))
    }
    st_matrix("__cregress_cols", cols)
    st_local("srcvars", invtokens(src))

    bv = tokens(bvars)
    bl = (blev == "" ? J(1, 0, .) : strtoreal(tokens(blev)))
    cover = J(2, cols(bv), .)
    nc = 0
    for (k = 1; k <= cols(bv); k++) {
        if (!asarray_contains(A, bv[k]) | missing(bl[k])) continue
        nc++
        cover[1, nc] = asarray(A, bv[k])
        cover[2, nc] = bl[k]
    }
    if (nc) st_matrix("__cregress_cover", cover[., 1..nc])
    st_numscalar("__cregress_ncover", nc)
    st_local("ncover", strofreal(nc))
}

/* The variables of the factor-variable parts of terms (what regress
 * refuses with r(452) when a value is negative or noninteger): i., ib#.,
 * #. ... parts and the unprefixed parts of interactions, not c. parts.
 * "?" for a form not read here (a parenthesized group). */
string scalar _cregress_fvars(string scalar terms)
{
    string rowvector tok, parts
    string scalar out, p, op
    real scalar i, j, dot

    tok = tokens(terms)
    out = ""
    for (i = 1; i <= cols(tok); i++) {
        parts = tokens(subinstr(tok[i], "#", " "))
        for (j = 1; j <= cols(parts); j++) {
            p = parts[j]
            if (ustrregexm(p, "^ib\((first|last|freq)\)\.")) p = "i" + substr(p, strpos(p, ")") + 1, .)
            if (strpos(p, "(") | strpos(p, ")")) return("?")
            dot = strrpos(p, ".")
            if (!dot) {
                if (cols(parts) > 1) out = out + " " + p
                continue
            }
            op = substr(p, 1, dot - 1)
            if (op == "c" | op == "co") continue
            out = out + " " + substr(p, dot + 1, .)
        }
    }
    return(out)
}

/* The base levels among the terms (_ctools_fvnative's variables and levels):
 * the caller's locals base_vars and base_lev */
void _cregress_bases(string scalar isbase, string scalar tvars, string scalar tlev)
{
    real rowvector base, lev
    string rowvector v
    real scalar t
    string scalar bv, bl

    base = strtoreal(tokens(isbase))
    v = tokens(tvars)
    lev = strtoreal(tokens(tlev))
    bv = bl = ""
    if (cols(v) != cols(base) | cols(lev) != cols(base)) return
    for (t = 1; t <= cols(base); t++) {
        if (!base[t] | lev[t] < 0) continue
        bv = bv + " " + v[t]
        bl = bl + " " + strofreal(lev[t], "%18.0g")
    }
    st_local("base_vars", bv)
    st_local("base_lev", bl)
}

/* combo1, combo2, ... in the caller: every combination of the cluster
 * variables, joined by #, by size and then in lexicographic order */
void _cregress_combinations(string rowvector v)
{
    real scalar q, k, i, l, c
    real rowvector pick

    q = cols(v)
    c = 0
    for (k = 1; k <= q; k++) {
        pick = 1..k
        while (1) {
            st_local("combo" + strofreal(++c), invtokens(v[pick], "#"))
            for (i = k; i >= 1; i--) if (pick[i] < q - k + i) break
            if (i < 1) break
            pick[i] = pick[i] + 1
            for (l = i + 1; l <= k; l++) pick[l] = pick[l - 1] + 1
        }
    }
}

/* regress's notes, in e(b)'s order: "omitted because of collinearity" for a
 * regressor the fit dropped, "identifies no observations in the sample" for
 * an empty cell (from the posted factor-variable information), named
 * without the o operator. The empty cells' positions go to the caller's
 * local empty. */
void _cregress_notes(string scalar names, string scalar isbase, string scalar estnames,
    real scalar hasfv)
{
    string rowvector nm, est
    real rowvector base
    real scalar T, t, k
    string scalar empty

    nm = tokens(names)
    T = cols(nm)
    base = (isbase == "" ? J(1, T, 0) : strtoreal(tokens(isbase)))
    est = tokens(estnames)
    empty = ""
    k = 0
    for (t = 1; t <= T; t++) {
        if (base[t]) {
            if (!hasfv) continue
            stata("quietly _ms_element_info, element(" + strofreal(t) + ") matrix(e(b))")
            if (st_global("r(note)") == "(empty)") {
                printf("{txt}note: %s identifies no observations in the sample.\n",
                    ustrregexra(nm[t], "([0-9]+b?)o\.", "$1."))
                empty = empty + " " + strofreal(t)
            }
            continue
        }
        k++
        if (st_numscalar("__cregress_collinear_" + strofreal(k)) != 0) {
            printf("{txt}note: %s omitted because of collinearity.\n", est[k])
        }
    }
    st_local("empty", empty)
}

/* The rows of __cregress_hrows (Stata observation numbers, row by row) of vars, with
 * their variable and value labels (the table names levels by the labels the
 * post finds), into externals; _cregress_hput stores them in the current
 * frame */
void _cregress_hget(real scalar n, string scalar vars)
{
    external real matrix _cregress_hX
    external string rowvector _cregress_hvl, _cregress_hlab
    external pointer(real colvector) rowvector _cregress_hval
    external pointer(string colvector) rowvector _cregress_htxt
    string rowvector v
    real rowvector r
    real colvector values
    string colvector text
    real scalar j

    v = tokens(vars)
    r = vec(st_matrix("__cregress_hrows")')'
    _cregress_hX = st_data(r[|1 \ n|]', v)
    _cregress_hvl = _cregress_hlab = J(1, cols(v), "")
    _cregress_hval = J(1, cols(v), NULL)
    _cregress_htxt = J(1, cols(v), NULL)
    for (j = 1; j <= cols(v); j++) {
        _cregress_hlab[j] = st_varlabel(v[j])
        _cregress_hvl[j] = st_varvaluelabel(v[j])
        if (_cregress_hvl[j] == "") continue
        if (!st_vlexists(_cregress_hvl[j])) {
            _cregress_hvl[j] = ""
            continue
        }
        st_vlload(_cregress_hvl[j], values, text)
        _cregress_hval[j] = &(values[.])
        _cregress_htxt[j] = &(text[.])
    }
}

void _cregress_hput(string scalar vars)
{
    external real matrix _cregress_hX
    external string rowvector _cregress_hvl, _cregress_hlab
    external pointer(real colvector) rowvector _cregress_hval
    external pointer(string colvector) rowvector _cregress_htxt
    string rowvector v
    real scalar j

    v = tokens(vars)
    st_addobs(rows(_cregress_hX))
    for (j = 1; j <= cols(v); j++) {
        (void) st_addvar("double", v[j])
        st_varlabel(v[j], _cregress_hlab[j])
        if (_cregress_hvl[j] == "") continue
        if (!st_vlexists(_cregress_hvl[j])) {
            st_vlmodify(_cregress_hvl[j], *_cregress_hval[j], *_cregress_htxt[j])
        }
        st_varvaluelabel(v[j], _cregress_hvl[j])
    }
    st_store(., v, _cregress_hX)
}

/* Whether H (from buildfvinfo) drops exactly the columns this fit dropped:
 * base levels and empty cells (isbase), collinear regressors
 * (__cregress_collinear_#) and the constant when it is not kept. 1: it
 * does (its block on the kept columns is the identity, its other rows
 * zero), and it is the whole sample's H. 0: it also drops a kept column
 * (rows that lost a dependency's rank; the whole sample's buildfvinfo may
 * serve). -1: it keeps a column the fit dropped, which buildfvinfo does for
 * a continuous regressor: it sees only factor-variable dependencies. */
real scalar _cregress_hcheck(string scalar Hname, string scalar isbase, real scalar Kx,
    real scalar hascons, real scalar ocons)
{
    real matrix H
    real rowvector base, kept, zero, kix
    real scalar T, n, t, k

    H = st_matrix(Hname)
    base = (isbase == "" ? J(1, Kx, 0) : strtoreal(tokens(isbase)))
    T = cols(base)
    n = T + (hascons | ocons)
    if (rows(H) != n | cols(H) != n) return(-1)
    kept = J(1, n, 0)
    k = 0
    for (t = 1; t <= T; t++) {
        if (base[t]) continue
        k++
        kept[t] = (st_numscalar("__cregress_collinear_" + strofreal(k)) == 0)
    }
    if (hascons) kept[n] = 1
    zero = (rowmax(abs(H)) :<= 1e-7)'
    if (any(!kept :& !zero)) return(-1)
    if (any(kept :& zero)) return(0)
    kix = selectindex(kept)
    if (any(abs(H[kix, kix] - I(cols(kix))) :> 1e-7)) return(0)
    return(1)
}

/* e(b), e(V), e(V_modelbased) and e(beta) from the plugin's results. b and
 * V as _ctools_ebv builds them (stub __cregress; its Mata functions
 * _ctools_ebv_scalar() and _ctools_ebv_omit() are used here, which keeps
 * that helper inlined in this file): every term of the caller's local
 * names_all in order, base placeholders (its local is_base) and collinear
 * regressors zero, the latter named with the o operator, then _cons (with
 * T == 0 the constant alone); ocons appends the omitted constant o._cons
 * with a zero row and column. e(beta) as regress: 0 for a base level (also
 * 1b.f#co.x and 2o.f#0b.g) and a collinear regressor, missing for a
 * regressor without variance (and an empty cell, which _cregress_notes
 * finds after the post). Sets the caller's locals nb (e(beta)'s
 * columns) and dropped (1 when a column has the o operator). Stata parses
 * every name each time a matrix is named or copied (about 5 us a
 * factor-variable name), so each matrix is named once. */
void _cregress_results(string scalar bname, string scalar Vname, string scalar Vmbname,
    string scalar betaname, real scalar T, real scalar Kkeep, real scalar hascons,
    real scalar ocons, real scalar wantvmb, real scalar wantbeta)
{
    string rowvector names, out
    string scalar nm
    real rowvector base, sent, coll, kept, pos, bsrc, b, beta, sd
    real matrix V, Vmb, Vsrc, v
    real scalar Ks, Kk, n, m, i, t, k, cons, nb, hasbase

    names = (T ? tokens(st_local("names_all")) : J(1, 0, ""))
    hasbase = (st_local("is_base") != "")
    base = (hasbase ? strtoreal(tokens(st_local("is_base"))) : J(1, T, 0))
    if (cols(base) != T | cols(names) != T | missing(base)) {
        errprintf("ctools: %g terms but %g base flags\n", T, cols(base))
        exit(498)
    }
    Ks = T - sum(base :!= 0)
    sent = (Ks ? selectindex(base :== 0) : J(1, 0, .))
    coll = J(1, Ks, 1)
    if (Kkeep > 0) {
        for (i = 1; i <= Ks; i++) {
            coll[i] = (_ctools_ebv_scalar("__cregress_collinear_" + strofreal(i)) != 0)
        }
    }
    Kk = Ks - sum(coll)
    kept = (Kk ? selectindex(coll :== 0) : J(1, 0, .))
    bsrc = J(1, Kk, 0)
    for (i = 1; i <= Kk; i++) bsrc[i] = _ctools_ebv_scalar("__cregress_beta_" + strofreal(i))

    /* the constant: the model's, or the whole model when T == 0 */
    cons = (hascons | T == 0)
    n = T + cons
    pos = (cols(kept) ? sent[kept] : J(1, 0, .))
    if (cons) {
        pos = pos, n
        if (T) bsrc = bsrc, _ctools_ebv_scalar("__cregress_cons")
        else {
            v = st_numscalar("__cregress_cons")
            bsrc = bsrc, (rows(v) ? v : .)
        }
    }
    m = cols(pos)
    b = J(1, n, 0)
    V = J(n, n, 0)
    if (wantvmb) Vmb = J(n, n, 0)
    if (m) {
        Vsrc = st_matrix("__cregress_V")
        if (cols(bsrc) != m | rows(Vsrc) < m | cols(Vsrc) < m) {
            errprintf("ctools: plugin results do not match the %g estimated coefficients\n", m)
            exit(498)
        }
        b[pos] = bsrc
        V[pos, pos] = Vsrc[|1, 1 \ m, m|]
        if (wantvmb) {
            Vsrc = st_matrix("__cregress_Vmb")
            if (rows(Vsrc) < m | cols(Vsrc) < m) {
                errprintf("ctools: plugin results do not match the %g estimated coefficients\n", m)
                exit(498)
            }
            Vmb[pos, pos] = Vsrc[|1, 1 \ m, m|]
        }
    }
    out = names
    for (i = 1; i <= Ks; i++) {
        if (coll[i]) out[sent[i]] = _ctools_ebv_omit(names[sent[i]])
    }
    if (cons) out = out, "_cons"
    if (ocons) {
        b = b, 0
        V = (V, J(n, 1, 0)) \ J(1, n + 1, 0)
        if (wantvmb) Vmb = (Vmb, J(n, 1, 0)) \ J(1, n + 1, 0)
        out = out, "o._cons"
    }

    /* e(beta): the regressors' terms */
    nb = (ocons ? cols(b) - 1 : T)
    if (wantbeta & nb > 0) {
        sd = st_matrix("__cregress_sd")
        beta = J(1, nb, 0)
        k = 0
        for (t = 1; t <= nb; t++) {
            if (hasbase & t <= T) {
                if (base[t]) continue
            }
            k++
            /* a collinear regressor: 0, or missing without variance */
            v = st_numscalar("__cregress_collinear_" + strofreal(k))
            if (rows(v) ? v != 0 : 1) beta[t] = 0 * sd[k + 1]
            else beta[t] = b[t] * sd[k + 1]
        }
    }

    nm = invtokens(out)
    st_matrix(bname, b)
    stata("matrix colnames " + bname + " = " + nm)
    st_matrix(Vname, V)
    stata("matrix colnames " + Vname + " = " + nm)
    stata("matrix rownames " + Vname + " = " + nm)
    if (wantvmb) {
        st_matrix(Vmbname, Vmb)
        stata("matrix colnames " + Vmbname + " = " + nm)
        stata("matrix rownames " + Vmbname + " = " + nm)
    }
    if (wantbeta & nb > 0) {
        st_matrix(betaname, beta)
        stata("matrix colnames " + betaname + " = " + invtokens(out[|1 \ nb|]))
    }
    st_local("nb", strofreal(nb))
    st_local("dropped", strofreal(ustrregexm(" " + invtokens(out), "[ #]([0-9]+|c)?o\.")))
}
end

* Posts e(b), e(V) and e(sample) with the factor-variable information.
* Stata's margins checks estimability against the H matrix (get(H)) that
* ereturn post's buildfvinfo computes from the data (seconds at 10M rows),
* and warns that it cannot check without it. With the rows the plugin chose
* (nhrows, in __cregress_hrows) the post is made in a small frame holding
* only those rows, with buildfvinfo, and e(sample) is then reposted from
* touse (the cost of an ordinary post). Rows that keep every dependency of
* the regressors give the whole sample's H; that is checked: H must drop
* exactly the columns this fit dropped (_cregress_hcheck). For i.f terms
* built by the plugin (native) the rows show every level, so the empty
* cells are right too; otherwise _ms_build_info marks them from the whole
* sample. When the rows lost a dependency's rank and a column was dropped,
* H comes from the whole sample instead. Without factor variables
* buildfvinfo gives the identity, which keeps a dropped column, so no H is
* posted and no rows are used. buildfvinfo sees only factor-variable
* dependencies: with a continuous regressor dropped (or when that
* whole-sample H does not check either) no H is posted, and margins notes
* that it cannot check estimability (regress's own H would report such
* margins as not estimable). Without a dropped column only _ms_build_info
* runs when the rows do not serve (0.4 s at 10M rows against 2 s): every
* margin is estimable then. "if e(sample)" is left out when the plugin used
* every observation; it only adds a pass. dropped: whether a column of b
* has the o operator. When a post with buildfvinfo does not serve, b and V
* are made again from the plugin's results (copies made beforehand would
* cost a parse of every name, about 1 ms with 50 factor levels).
program define _cregress_post, eclass
    syntax namelist(min=2 max=2), TOUSE(name) DEPname(string) OBS(string) ///
        HASFV(integer) NATive(integer) NHRows(integer) MODEL(string) KX(integer) ///
        HAScons(integer) OCONS(integer) DROPped(integer) KKeep(integer) ///
        [BASE(string) NAMES(string) ASYNC(integer 0)]
    gettoken b V : namelist
    local V : list retokenize V
    local all_rows = (scalar(__cregress_nobs) == _N)
    local hmode none
    if `hasfv' {
        if `nhrows' > 0 local hmode frame
        else if `dropped' local hmode full
    }
    tempname H
    local names_all `"`names'"'
    local is_base `"`base'"'
    local T : word count `names_all'
    if "`hmode'" == "frame" {
        tempname fr
        tempvar s
        * the variables e(b) names
        quietly fvrevar `model', list
        local hvars `r(varlist)'
        local hvars : list uniq hvars
        capture {
            mata: _cregress_hget(`nhrows', "`hvars'")
            frame create `fr'
            frame `fr' {
                mata: _cregress_hput("`hvars'")
                generate byte `s' = 1
                ereturn post `b' `V', esample(`s') depname(`depname') obs(`obs') buildfvinfo
            }
        }
        local rc = _rc
        if !`rc' ereturn repost, esample(`touse')
        capture frame drop `fr'
        foreach x in hX hvl hlab hval htxt {
            capture mata: rmexternal("_cregress_`x'")
        }
        local hok -1
        if !`rc' {
            capture matrix `H' = get(H)
            if !_rc mata: st_local("hok", strofreal(_cregress_hcheck("`H'", "`base'", `kx', `hascons', `ocons')))
            if `hok' == 1 {
                if !`native' {
                    if `all_rows' _ms_build_info e(b)
                    else _ms_build_info e(b) if e(sample)
                }
                exit
            }
            * post again, from e(sample)
            tempvar again
            quietly generate byte `again' = e(sample)
            local touse `again'
        }
        local hmode = cond(`hok' == 0 & `hasfv' & `dropped', "full", "none")
        mata: _cregress_results("`b'", "`V'", "", "", `T', `kkeep', `hascons', `ocons', 0, 0)
    }
    if "`hmode'" == "full" {
        ereturn post `b' `V', esample(`touse') depname(`depname') obs(`obs') buildfvinfo
        local hok -1
        capture matrix `H' = get(H)
        if !_rc mata: st_local("hok", strofreal(_cregress_hcheck("`H'", "`base'", `kx', `hascons', `ocons')))
        if `hok' == 1 exit
        tempvar again2
        quietly generate byte `again2' = e(sample)
        local touse `again2'
        mata: _cregress_results("`b'", "`V'", "", "", `T', `kkeep', `hascons', `ocons', 0, 0)
    }
    * (async: e(sample) is posted, with placeholders of b's size)
    if `async' ereturn repost b = `b' V = `V', rename
    else ereturn post `b' `V', esample(`touse') depname(`depname') obs(`obs')
    if `hasfv' {
        if `all_rows' _ms_build_info e(b)
        else _ms_build_info e(b) if e(sample)
    }
end

* The overlap of the fit with e(sample) (async in cregress): posts
* e(sample) from the marker fitstart wrote, with zero placeholders for e(b)
* and e(V) of the fit's size (ereturn repost replaces them), while the
* plugin computes; then waits for the fit (fitop: the plugin's fitfinish).
* $CTOOLS_cregress_fault, for the tests: "between" fails between the two
* plugin calls (as Break there would), "finish" makes the second call fail,
* "post" fails after it, before the results replace the placeholders.
program define _cregress_async, eclass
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
    if "$CTOOLS_cregress_fault" == "between" exit 1
    if "$CTOOLS_cregress_fault" == "finish" local fitop fitfault
    plugin call ctools_plugin, "cregress `fitop'"
    if "`verbose'" != "" {
        quietly _ctools_clock finished
        c_local __ct_finished `finished'
    }
end

* Display: regress's header and table, or areg's
program define _cregress_replay
    syntax [, Level(cilevel) beta EForm(passthru) noHEader noTABle PLus *]
    * regress's display options of multiway clusters
    if "`e(kcluster)'" == "matrix" {
        local 0 , `options'
        syntax [, dfci DFPValues CLUSTERTable *]
        opts_exclusive "`dfci' `dfpvalues'"
    }
    _get_diopts diopts options, `options'
    if `"`options'"' != "" {
        gettoken bad : options, bind
        di as error "option {bf:`bad'} not allowed"
        exit 198
    }
    _cregress_display, level(`level') `beta' `eform' `header' `table' `plus' `diopts' ///
        `dfci' `dfpvalues' `clustertable'
end

program define _cregress_display, eclass
    syntax [, Level(cilevel) beta EForm(passthru) noHEader noTABle PLus *]
    if "`e(absvar)'" != "" {
        * areg_replay reads e() alone; it insists on e(cmd) areg
        ereturn local cmd areg
        capture noisily areg_replay, level(`level') `header' `table' `options'
        local rc = _rc
        ereturn local cmd cregress
        exit `rc'
    }
    if "`e(prefix)'" != "" {
        * bootstrap, jackknife and the other prefixes display their own way
        _prefix_display, level(`level') `eform' `header' `table' `plus' `options'
        exit
    }
    if "`beta'" != "" & "`e(vce)'" == "cluster" {
        di as error "{p}options {bf:vce(cluster} {it:clustvar}{bf:)} and {bf:beta} may not be combined{p_end}"
        exit 184
    }
    if "`e(kcluster)'" == "matrix" {
        * several cluster variables: regress's display of those
        local 0 , `options'
        syntax [, CLUSTERTable *]
        if "`header'" == "" _coef_table_header, title(`e(title)')
        if "`clustertable'" != "" cluster_multiway_table
        if "`table'" == "" {
            if "`header'" == "" di
            _coef_table, level(`level') `eform' `plus' `options'
            local cv `e(clustvar)'
            local list
            local n : word count `cv'
            forvalues i = 1/`n' {
                local v {bf:`: word `i' of `cv''}
                if `i' == 1 local list `v'
                else if `i' < `n' local list `list', `v'
                else local list = `"`list'"' + cond(`n' > 2, ",", "") + `" and `v'"'
            }
            di as text "{p 0 4 2}Cluster combinations formed by `list'.{p_end}"
        }
        exit
    }
    if "`header'" == "" _cregress_header
    if "`table'" == "" {
        if "`header'" == "" di
        * _coef_table takes the Beta column from regress's internal results,
        * so cregress draws that table itself
        * regress does not show the omitted constant of a hascons fit
        local bv
        local names : colnames e(b)
        if "`: word `: word count `names'' of `names''" == "o._cons" {
            tempname b0 V0
            matrix `b0' = e(b)
            local k = colsof(`b0') - 1
            matrix `b0' = `b0'[1, 1..`k']
            matrix `V0' = e(V)
            matrix `V0' = `V0'[1..`k', 1..`k']
            local bv bmatrix(`b0') vmatrix(`V0')
        }
        if "`beta'" != "" _cregress_beta_table, `plus' `options'
        else _coef_table, level(`level') `eform' `plus' `bv' `options'
    }
end

* The coefficient table with standardized coefficients in place of the
* confidence interval, laid out as _coef_table lays out regress's (the
* rows' labels, factor-variable headings and notes from _ms_display)
program define _cregress_beta_table
    syntax [, PLus *]
    tempname T b V be
    matrix `b' = e(b)
    matrix `V' = e(V)
    capture matrix `be' = e(beta)
    local hasbe = !_rc
    local k = colsof(`b')
    local cfmt = c(cformat)
    if "`cfmt'" == "" local cfmt %9.0g
    local sfmt = c(sformat)
    if "`sfmt'" == "" local sfmt %8.2f
    local pfmt = c(pformat)
    if "`pfmt'" == "" local pfmt %5.3f
    .`T' = ._tab.new, col(7) lmargin(0) ignore(.b)
    .`T'.width    13    |11      11       9       9    12    12
    .`T'.titlefmt  .   %11s    %12s     %7s       .  %12s  %12s
    .`T'.strfmt    .   %11s     %1s       .       .     .     .
    .`T'.pad       .      2       2       1       3     3     3
    .`T'.numfmt    . `cfmt' `cfmt' `sfmt' `pfmt'  %9.0g  %9.0g
    .`T'.strcolor  . result       .       .       .     .     .
    * the title rows as _b_table centers them
    di as text "{hline 13}{c TT}{hline 64}"
    if "`e(vcetype)'" != "" {
        local vw = length("`e(vcetype)'")
        local nw = `vw' + ceil((34 - `vw') / 2 + 1)
        di as text "{space 13}{c |}" %`nw's " `e(vcetype)'"
    }
    local se = cond("`e(vcetype)'" != "", "std. err.", "Std. err.")
    di as text %12s abbrev("`e(depvar)'", 12) " {c |} Coefficient  `se'      t    P>|t|" ///
        _col(75) "Beta"
    di as text "{hline 13}{c +}{hline 64}"
    local first first
    local df = e(df_r)
    forvalues i = 1/`k' {
        _ms_display, eq(#1) el(`i') `first'
        if r(output) local first
        else {
            if r(first) local first first
            continue
        }
        local note `"`r(note)'"'
        .`T'.width . 12 . . . . ., noreformat
        if inlist(`"`note'"', "(omitted)", "(base)", "(empty)") {
            * as regress: a zero coefficient and a zero Beta (none for an
            * empty cell)
            di as result %11.0g 0 as text "  `note'" as result _col(70) ///
                %9.0g cond("`note'" == "(empty)", ., 0)
            continue
        }
        else {
            local bi = `b'[1, `i']
            local se = sqrt(`V'[`i', `i'])
            local ti = `bi' / `se'
            local pi = 2 * ttail(`df', abs(`ti'))
            local bei .
            if `hasbe' & `i' <= colsof(`be') local bei = `be'[1, `i']
            .`T'.row "" `bi' `se' `ti' `pi' .b `bei'
        }
        .`T'.width . |11 . . . . ., noreformat
    }
    if "`plus'" != "" di as text "{hline 13}{c +}{hline 64}"
    else di as text "{hline 13}{c BT}{hline 64}"
end

* regress's header: the analysis-of-variance table with the OLS covariance,
* the summary block otherwise
program define _cregress_header
    local dfm = e(df_m)
    local dfr = e(df_r)
    local flab "F(`dfm', `dfr')"
    local pF = Ftail(e(df_m), e(df_r), e(F))
    if missing(e(F)) local pF .
    * an F above 99999 is shown as > 99999.00
    local feq "="
    local fval = e(F)
    if !missing(e(F)) & e(F) > 99999 {
        local feq ">"
        local fval 99999
    }
    di
    if "`e(vce)'" == "ols" {
        * the total's degrees of freedom: N, less one about the mean
        local ctss = e(cregress_ctss)
        if missing(`ctss') local ctss 1
        local dft = e(N) - `ctss'
        local tss = e(mss) + e(rss)
        local mms = cond(e(df_m) > 0, e(mss) / e(df_m), .)
        local rms = e(rss) / e(df_r)
        local tms = `tss' / `dft'
        di as text "      Source {c |}       SS           df       MS      Number of obs   =" ///
            as result " " %9.0fc e(N)
        di as text "{hline 13}{c +}{hline 34}   " as text %-16s "`flab'" "`feq'" ///
            as result " " %9.2f `fval'
        di as text "       Model {c |} " as result %11.0g e(mss) " " %9.0fc e(df_m) " " ///
            %11.0g `mms' as text "   Prob > F        =" as result " " %9.4f `pF'
        di as text "    Residual {c |} " as result %11.0g e(rss) " " %9.0fc e(df_r) " " ///
            %11.0g `rms' as text "   R-squared       =" as result " " %9.4f e(r2)
        di as text "{hline 13}{c +}{hline 34}   Adj R-squared   =" as result " " %9.4f e(r2_a)
        di as text "       Total {c |} " as result %11.0g `tss' " " %9.0fc `dft' " " ///
            %11.0g `tms' as text "   Root MSE        =" as result " " %9.5g e(rmse)
    }
    else {
        di as text "`e(title)'" _col(49) "Number of obs     =" as result " " %10.0fc e(N)
        di as text _col(49) %-18s "`flab'" "`feq'" as result " " %10.2f `fval'
        di as text _col(49) "Prob > F          =" as result " " %10.4f `pF'
        di as text _col(49) "R-squared         =" as result " " %10.4f e(r2)
        di as text _col(49) "Root MSE          =" as result " " %10.5g e(rmse)
    }
end

* verbose: the timing breakdown (_ctools_timing). With the overlap (post and
* finished given): the e(sample) post between the plugin's two calls has a
* row of its own, and the time the plugin computed during it is taken off
* ("Overlap with the plugin"), so that the C plugin and Stata totals still
* add up to the wall clock.
program define _cregress_timing
    args start call called posted post finished
    quietly _ctools_clock now
    local ctotal = scalar(__cregress_time_total)
    local c `""Data load" `=scalar(__cregress_time_load)' "Means and design" `=scalar(__cregress_time_prep)'"'
    local c `"`c' "Cross products" `=scalar(__cregress_time_cross)' "Solve" `=scalar(__cregress_time_solve)'"'
    local c `"`c' "Covariance" `=scalar(__cregress_time_vce)'"'
    if "`finished'" == "" {
        local s `""Plugin call overhead" `=`called' - `call' - `ctotal''"'
        local s `"`s' "Results and ereturn" `=`posted' - `called''"'
    }
    else {
        local overlap = max(0, min(scalar(__cregress_time_end), `post') - `called')
        local s `""Plugin call overhead" `=`called' - `call' + `finished' - `post' - `ctotal' + `overlap''"'
        local s `"`s' "e(sample) post" `=`post' - `called'' "Overlap with the plugin" `=-`overlap''"'
        local s `"`s' "Results and ereturn" `=`posted' - `finished''"'
    }
    _ctools_timing cregress, c(`c') ctotal(`ctotal') ///
        stata("Pre-plugin setup" `=`call' - `start'' `s' "Display output" `=`now' - `posted'') ///
        wall(`=`now' - `start'') threads(`=scalar(__cregress_threads_max)') ///
        openmp(`=scalar(__cregress_openmp_enabled)')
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
    local __ado_protocol "9"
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

* _ctools_strw — set string width metadata for ctools flat buffer optimization
* 
* Usage:  _ctools_strw varlist
* 
* Sets local __ctools_strw in CALLER's scope containing comma-separated
* string variable widths (0 = numeric, >0 = str width e.g. 17 for str17).
* The ctools C plugin reads this local automatically via SF_macro_use
* to enable flat buffer string I/O (eliminates per-string strlen, memcpy,
* and arena atomic CAS overhead).
* 
* Example:
* _ctools_strw `allvars'
* plugin call ctools_plugin `allvars', "mycommand args"
* * C plugin automatically detects __ctools_strw local

program define _ctools_strw
    syntax varlist

    local __strw ""
    local __sep ""
    foreach v of local varlist {
        local __type : type `v'
        if substr("`__type'", 1, 3) == "str" {
            local __w = real(substr("`__type'", 4, .))
            if missing(`__w') local __w = 0
        }
        else {
            local __w = 0
        }
        local __strw "`__strw'`__sep'`__w'"
        local __sep ","
    }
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
