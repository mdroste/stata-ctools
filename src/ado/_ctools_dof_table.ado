*! version 1.7.1 20261227 github.com/mdroste/stata-ctools
* ctools: reghdfe's table of absorbed degrees of freedom (its footnote)
* _ctools_dof_table <matrix>, names(<effects>) width(#)
*
* One row per row of <matrix>, an e(dof_table): the effect's name (the next
* word of names(), without 1. prefixes), its categories, redundant and
* coefficient counts (columns 1-3), with ? where the redundant count is a
* lower bound (column 4) and * for an effect nested within a cluster
* (column 5, which wins), and the notes that explain them. width() is that
* of the first column (at least 13).
*
* reghdfe draws it with a _tab object, col(5) lmargin(0), widths
* `width' | 12 12 14 1 |, pads . 1 1 1 0, %9.0g counts in text, text and
* result. This writes the same SMCL, line by line, with display alone: the
* class system took about 8 ms per table (a third of a fit's display).
* Without a put-table name a _tab object records nothing besides its output,
* Preserve r(table) from the coefficient display; only s(result), the
* width of the last column, is published by this helper.
program define _ctools_dof_table, sclass
    version 14.1
    syntax name(name=table), names(string asis) width(integer)
    * The coefficient table still runs quietly for r(table). The footnote
    * only publishes the width of its last column in s(result).
    if !c(noisily) {
        sreturn clear
        sreturn local result "1"
        exit
    }
    * columns as _tab places them: the bar of column 2 at its start, the
    * other cells at theirs; titles and names in %(width-1)s, as _tab
    local f1 = max(`width' - 1, 1)
    local c2 = `width' + 1
    local c3 = `width' + 14
    local c4 = `width' + 26
    local c5 = `width' + 40
    local c6 = `width' + 41
    local hl "{hline `width'}"
    local hr "{hline 12}{hline 12}{hline 14}{hline 1}"
    di _col(1) "{text}`hl'{c TT}`hr'{c TRC}"
    di _col(1) "{text}" %`f1's "Absorbed FE" _col(`c2') "{c |}" %11s "Categories" ///
        _col(`c3') %11s " - Redundant" _col(`c4') %13s "  = Num. Coefs" _col(`c6') "{c |}"
    di _col(1) "{text}`hl'{c +}`hr'{c RT}"
    local explain_exact = 0
    local explain_nested = 0
    local rows = rowsof(`table')
    forvalues i = 1/`rows' {
        gettoken var names : names
        local var = subinstr("`var'", "1.", "", .)
        local note " "
        if `table'[`i', 4] == 1 {
            local note "?"
            local explain_exact = 1
        }
        if `table'[`i', 5] == 1 {
            local note "*"
            local explain_nested = 1
        }
        local v1 = `table'[`i', 1]
        local v2 = `table'[`i', 2]
        local v3 = `table'[`i', 3]
        di _col(1) "{text}" %`f1's "`var'" _col(`c2') "{c |}{space 1}" %9.0g `v1' ///
            _col(`c3') "{space 1}" %9.0g `v2' _col(`c4') "{result}{space 1}" %9.0g `v3' ///
            _col(`c5') "{text}" %1s "`note'" _col(`c6') "{c |}"
    }
    di _col(1) "{text}`hl'{c BT}`hr'{c BRC}"
    if `explain_exact' di as text "? = number of redundant parameters may be higher"
    if `explain_nested' di as text "* = FE nested within cluster; treated as redundant for DoF computation"
    sreturn clear
    sreturn local result "1"
end

* An r-class program that returns nothing: r() is empty after it
program define _ctools_dof_table_rclear, rclass
    version 14.1
end
