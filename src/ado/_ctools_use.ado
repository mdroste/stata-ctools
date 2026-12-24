*! version 1.7.0 20261216 github.com/mdroste/stata-ctools
*! _ctools_use — load key and keepusing() variables of a file, each named once
*!
*! Usage:  _ctools_use `"filename"' "keys" `"keepusing"'
*!
*! Replaces the data in memory by variables keys (full names) and keepusing (a
*! varlist: abbreviations, wildcards and ranges of the file's variables).
*! The names go to -use varlist using- without repeats: it sizes its list for
*! the variables of the file, and a longer list, as two keys and
*! keepusing(_all) make, ends in r(103) after a write past the end of the list
*! that can crash Stata later.
program define _ctools_use
    version 14.1
    args using keys keepusing
    quietly describe using `"`using'"', varlist
    local names `"`r(varlist)'"'
    * -use- would take a missing key for the abbreviation of another variable,
    * which the list may then name again
    local absent : list keys - names
    if `"`absent'"' != "" {
        gettoken absent : absent
        di as error "variable {bf:`absent'} not found in using data"
        exit 111
    }
    local other : list keepusing - names
    if `"`other'"' != "" {
        * Expand the list on an empty dataset with the file's variables. A file
        * with more variables than Stata can hold is left to -use-.
        drop _all
        mata: st_local("added", strofreal(_st_addvar("byte", tokens(st_local("names")), 1)[1]))
        if `added' > 0 unab keepusing : `keepusing'
    }
    local load `keys' `keepusing'
    local load : list uniq load
    quietly use `load' using `"`using'"', clear
end
