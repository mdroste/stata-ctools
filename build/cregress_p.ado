*! version 1.7.1 20261227 github.com/mdroste/stata-ctools
*! predict and estat after cregress

* predict after cregress (e(predict)): xb (the default), stdp, residuals
* and scores from the posted results. regress's other statistics (hat, cooksd, rstudent,
* rstandard, stdf, stdr, dfbeta, dfits, welsch, covratio, pr, e, ystar)
* come from Stata's regres_p on a refit with regress of the same model on
* e(sample); cregress's results are put back afterwards.
*
* estat after cregress (e(estat_cmd) is "cregress_p @estat", a first word
* no variable can have): regress's subcommands (hettest, imtest, ovtest,
* szroeter, vif, esize, and the time-series and spatial dwatson, durbinalt,
* bgodfrey, archlm, sbknown, sbsingle, sbcusum, moran) on the same refit,
* the others as estat_default.
*
* default_xb: margins reads it by the name in e(predict) and then treats the
* default prediction as linear in the coefficients, as for regress.
* The program is not rclass: predict leaves r() (r(table)) alone, as after
* regress, and estat's r() is what the rclass program Estat returns.
program define cregress_p, properties(default_xb)
    version 14.1
    if "`e(cmd)'" != "cregress" error 301
    gettoken first rest : 0, parse(" ,")
    if `"`first'"' == "@estat" {
        local vv : di "version " string(_caller()) ":"
        `vv' Estat `rest'
        exit
    }
    local zero : copy local 0
    * margins, vce(unconditional) asks for the scores with a stub* and the
    * option scores in full; one name or a stub*, as regres_p. suest asks with
    * the abbreviation score, which stays on the path below and refuses the
    * stub*: suest treats only results named regress as linear regressions,
    * and would combine these scores with a covariance in other units.
    capture syntax [anything] [if] [in] [, SCORES *]
    if !_rc & "`scores'" != "" {
        _score_spec `anything', `options'
        local vtyp `s(typlist)'
        local varn `s(varlist)'
        tempvar xb
        quietly _predict double `xb' `if' `in', xb
        generate `vtyp' `varn' = `e(depvar)' - `xb' `if' `in'
        label variable `varn' "equation-level score from cregress"
        exit
    }
    local 0 : copy local zero
    local myopts Residuals SCores Cooksd Hat Leverage RSTAndard RSTUdent STDF STDR ///
        COVratio DFBeta(string) DFIts Welsch E(string) Pr(string) YStar(string)
    _pred_se "`myopts'" `0'
    if `s(done)' exit
    local vtyp `s(typ)'
    local varn `s(varn)'
    local 0 `"`s(rest)'"'
    syntax [if] [in] [, Residuals SCores Cooksd Hat Leverage RSTAndard RSTUdent STDF STDR ///
        COVratio DFBeta(string) DFIts Welsch E(string) Pr(string) YStar(string) noOFFset]
    local other `cooksd'`hat'`leverage'`rstandard'`rstudent'`stdf'`stdr'`covratio'
    local other `other'`dfits'`welsch'`dfbeta'`e'`pr'`ystar'
    if "`other'`residuals'`scores'" == "" {
        * the default, as regres_p: x*e(b) on the current data
        di in smcl as text "(option {bf:xb} assumed; fitted values)"
        _predict `vtyp' `varn' `if' `in', `offset'
        label variable `varn' "Fitted values"
        exit
    }
    if "`other'" == "" & "`residuals'`scores'" != "" {
        opts_exclusive "`residuals' `scores'"
        tempvar xb
        quietly _predict double `xb' `if' `in', xb
        generate `vtyp' `varn' = `e(depvar)' - `xb' `if' `in'
        if "`scores'" != "" label variable `varn' "equation-level score from cregress"
        else label variable `varn' "Residuals"
        exit
    }
    Refit, call(regres_p `zero')
end

program define Estat, rclass
    gettoken key : 0, parse(" ,")
    local l = length(`"`key'"')
    local regsub 0
    foreach s in ovtest:3 hettest:4 szroeter:3 vif:3 imtest:3 esize:3 ///
        dwatson:3 durbinalt:3 bgodfrey:3 archlm:6 moran:3 sbknown:7 sbsingle:8 sbcusum:7 {
        gettoken name min : s, parse(":")
        local min = substr("`min'", 2, .)
        if `"`key'"' == bsubstr("`name'", 1, max(`min', `l')) local regsub 1
    }
    if `regsub' {
        local vv : di "version " string(_caller()) ":"
        Refit, call(`vv' regress_estat `0')
        return add
        exit
    }
    estat_default `0'
    return add
end

* Runs call() with regress's results for the same model and sample in e(),
* then puts cregress's back (also after an error or Break)
program define Refit, rclass
    syntax, call(string asis)
    if `"`e(cregress_vars)'"' == "" {
        di as error "cregress_p: these statistics need the results of a cregress fit without absorb()"
        exit 301
    }
    tempname hold
    tempvar touse
    quietly generate byte `touse' = e(sample)
    local vars `"`e(cregress_vars)'"'
    local wgt `"`e(cregress_wgt)'"'
    local opts `"`e(cregress_opts)'"'
    * A refit cannot reproduce random draws or stored results from the
    * original command. Re-evaluating them changes the diagnostic silently.
    local rng runiform(int)?|rnormal|rbeta|rbinomial|rcauchy|rchi2|rexponential|rgamma|rgeometric
    local rng `rng'|rhypergeometric|rigaussian|rlaplace|rlogistic|rnbinomial|rpareto|rpoisson|rt|rweibull(ph)?|uniform
    if ustrregexm(strlower(`"`macval(wgt)'"'), "(^|[^a-z0-9_])(`rng'|r|e|s) *[(]|_(b|se|coef) *\[") {
        di as error "cregress_p: generate a weight variable before fitting to use this diagnostic with random or stored-result weights"
        exit 198
    }
    _estimates hold `hold', restore
    quietly regress `vars' if `touse' `wgt', `opts'
    `call'
    return add
end
