*! version 1.7.0 20261216 github.com/mdroste/stata-ctools
*! creg: short name for cregress, as reg is for regress
program define creg, byable(onecall) prop(svyb svyj swml mi)
    if _by() local by "by `_byvars'`_byrc0':"
    `by' cregress `0'
end
