*! version 1.7.0 20261216 github.com/mdroste/stata-ctools
*! csu: short name for csummarize
program define csu, byable(onecall)
    local caller = _caller()
    if _by() local by "by `_byvars'`_byrc0':"
    version `caller': `by' csummarize `macval(0)'
end
