*! version 1.7.0 20261216 github.com/mdroste/stata-ctools
*! cgen: short name for cgenerate, as gen is for generate
program define cgen, byable(onecall)
    local caller = _caller()
    if _by() local by "by `_byvars'`_byrc0':"
    version `caller': `by' cgenerate `0'
end
