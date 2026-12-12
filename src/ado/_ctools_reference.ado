*! version 1.6.0 20261212 github.com/mdroste/stata-ctools
*! Narrow delegation of unsupported reference options; no work on native paths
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
