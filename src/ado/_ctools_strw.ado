*! version 1.7.2 20261230 github.com/mdroste/stata-ctools
*! _ctools_strw — set string width metadata for ctools flat buffer optimization
*!
*! Usage:  _ctools_strw varlist
*!
*! Sets local __ctools_strw in CALLER's scope containing comma-separated
*! string variable widths (0 = numeric or strL, >0 = str width e.g. 17 for str17).
*! The ctools C plugin reads this local automatically via SF_macro_use
*! to enable flat buffer string I/O (eliminates per-string strlen, memcpy,
*! and arena atomic CAS overhead).
*!
*! Example:
*!   _ctools_strw `allvars'
*!   plugin call ctools_plugin `allvars', "mycommand args"
*!   * C plugin automatically detects __ctools_strw local

capture mata: mata drop _ctools_strw_list()
mata:
void _ctools_strw_list()
{
    string rowvector names, widths
    string scalar type
    real scalar j

    names = tokens(st_local("varlist"))
    widths = J(1, cols(names), "0")
    for (j = 1; j <= cols(names); j++) {
        type = st_vartype(names[j])
        if (substr(type, 1, 3) == "str" & type != "strL")
            widths[j] = substr(type, 4, .)
    }
    st_local("__strw", invtokens(widths, ","))
}
end

program define _ctools_strw
    syntax varlist
    mata: _ctools_strw_list()
    c_local __ctools_strw `__strw'
end
