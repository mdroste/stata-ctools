*! version 1.7.0 20261216 github.com/mdroste/stata-ctools
*! ctools: the weighted base levels of ib(freq). terms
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
