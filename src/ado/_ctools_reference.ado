*! Narrow delegation of unsupported reference options; no work on native paths
program define _ctools_reference
    version 14.1
    gettoken command 0 : 0
    local caller = _caller()
    syntax anything(everything) [, THReads(integer 0) SNAPshot FAST *]
    if `threads' < 0 error 198
    if "`snapshot'`fast'" == "snapshotfast" error 198
    version `caller': `command' `macval(anything)', `macval(options)'
end
