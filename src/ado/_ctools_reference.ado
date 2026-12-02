*! version 1.5.0 20261129 github.com/mdroste/stata-ctools
*! Narrow delegation of unsupported reference options; no work on native paths
program define _ctools_reference
    version 14.1
    gettoken command 0 : 0
    local caller = _caller()
    syntax anything(everything) [, THReads(integer 0) SNAPshot FAST *]
    if `threads' < 0 error 198
    if "`snapshot'`fast'" == "snapshotfast" error 198
    * ctools also accepts bare verbose; both reference estimators require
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
    version `caller': `command' `macval(anything)', `macval(options)'
end
