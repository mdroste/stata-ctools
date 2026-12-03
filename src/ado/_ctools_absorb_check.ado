*! version 1.5.3 20261203 github.com/mdroste/stata-ctools
*! ctools: an absorb() list names variables that exist
* _ctools_absorb_check terms: the base variables of absorb() terms (i.x,
* x#y, id##c.(x z), newvar=term) must exist, so that a misspelled name is an
* error of the command line, raised (r(111), as unab gives it) before an
* estimator releases the previous estimation results. Only tokens that are
* plain names are checked; anything else is left to the full parser.
program define _ctools_absorb_check
    version 14.1
    * the terms, without suboptions (, savefe ...)
    local terms `"`0'"'
    if strpos(`"`terms'"', ",") local terms = substr(`"`terms'"', 1, strpos(`"`terms'"', ",") - 1)
    * savefe-style targets (newvar=term) are new names, not checked
    local terms = ustrregexra(`"`terms'"', "[A-Za-z_][A-Za-z0-9_]*[ ]*=", " ")
    local terms : subinstr local terms "#" " ", all
    local terms : subinstr local terms "(" " ", all
    local terms : subinstr local terms ")" " ", all
    foreach term of local terms {
        * the variable of a factor or continuous prefix (i., c., ib2.)
        local base = ustrregexra(`"`term'"', "^.*[.]", "")
        if !ustrregexm(`"`base'"', "^[A-Za-z_][A-Za-z0-9_]*$") continue
        capture unab __ctools_chk : `base', max(1)
        if _rc unab __ctools_chk : `base', max(1)
    }
end
