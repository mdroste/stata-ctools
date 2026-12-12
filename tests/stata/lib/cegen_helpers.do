* cegen_helpers.do: comparisons with egen for tests/stata/commands/cegen/.
* Load with do, after validate_setup.do.

* _cegen_cmp [extra|xtile] [by varlist] [tol(#)] [keeplab] : <egen
* arguments, NEW for the new variable and NEWL for a value label it names>
* Runs egen (into e_out) and then cegen (into c_out) on the data in memory.
* They must return the same code. cegen must keep the sort marker and _N; on
* an error it must add no variable and leave the data unchanged; on success
* it must add one variable that egen's equals in storage type, format,
* variable label, notes, kind, values and value label (_cegen_why). tol(0),
* the default, requires identical values; tol(#) allows that relative
* difference where the order of a sum is not egen's. keeplab leaves existing
* value labels e_lab, c_lab, e_out and c_out in place. The check is named
* "cegen <by prefix>:<arguments>"; extra names it "cegen_extra ..." and xtile
* "cegen_xtile <by prefix> :<arguments>" and drops e_out and c_out after.
* egen must succeed unless the word fails is given: then both must fail with
* the same return code (an error is the test), leaving the data unchanged.
capture program drop _cegen_cmp
program define _cegen_cmp
    gettoken head 0 : 0, parse(":")
    if `"`head'"' == ":" local head ""
    else gettoken colon 0 : 0, parse(":")
    local tol 0
    local keeplab 0
    local fails 0
    local kind cegen
    local pre ""
    foreach w of local head {
        if regexm("`w'", "^tol\((.*)\)$") local tol = regexs(1)
        else if "`w'" == "keeplab" local keeplab 1
        else if "`w'" == "fails" local fails 1
        else if "`w'" == "extra" local kind cegen_extra
        else if "`w'" == "xtile" local kind cegen_xtile
        else local pre `pre' `w'
    }
    local shown : subinstr local 0 `"""' "'", all
    if "`pre'" != "" {
        if "`kind'" == "cegen_xtile" local shown "`pre' :`shown'"
        else local shown "`pre':`shown'"
        local pre "`pre':"
    }
    local a : subinstr local 0 "NEWL" "e_lab", all
    local b : subinstr local 0 "NEWL" "c_lab", all
    local a : subinstr local a "NEW" "e_out", all
    local b : subinstr local b "NEW" "c_out", all
    foreach v in e_out c_out {
        capture drop `v'
        if !`keeplab' capture label drop `v'
    }
    if !`keeplab' {
        capture label drop e_lab
        capture label drop c_lab
    }
    capture `pre' egen `a'
    local rc_e = _rc
    quietly datasignature
    local sig1 "`r(datasignature)'"
    local sort1 : sortedby
    local n1 = _N
    local k1 = c(k)
    capture `pre' cegen `b'
    local rc_c = _rc
    local why ""
    if "`: sortedby'" != "`sort1'" local why "sortedby `sort1' to `: sortedby'"
    if _N != `n1' local why "`why' _N"
    if `rc_e' != `rc_c' local why "`why' rc egen=`rc_e' cegen=`rc_c'"
    else if `rc_e' {
        if !`fails' local why "`why' egen failed r(`rc_e'), so nothing was compared"
        if c(k) != `k1' local why "`why' variables left behind"
        quietly datasignature
        if "`r(datasignature)'" != "`sig1'" local why "`why' data changed"
    }
    else if `fails' local why "`why' both succeeded where an error was expected"
    else {
        if c(k) != `k1' + 1 local why "`why' `=c(k) - `k1'' variables added"
        _cegen_why e_out c_out `tol'
        local why "`why'`diff'"
    }
    if "`kind'" == "cegen_xtile" {
        capture drop e_out
        capture drop c_out
    }
    if `"`why'"' == "" test_pass "`kind' `shown'"
    else test_fail "`kind' `shown'" "`why'"
end

* _cegen_why evar cvar tol: in local diff of the caller, how cvar (made by
* cegen) differs from evar (made by egen): storage type, format, variable
* label, notes, kind, values (tol > 0 allows that relative difference between
* nonmissing values; missing values must be the same missing value), and the
* value label (attached or not, every value and text it defines, and the
* texts of the values in the data).
capture program drop _cegen_why
program define _cegen_why
    args e c tol
    local why
    if "`: type `e''" != "`: type `c''" local why "`why' type `: type `e''/`: type `c''"
    if "`: format `e''" != "`: format `c''" local why "`why' format `: format `e''/`: format `c''"
    if `"`: variable label `e''"' != `"`: variable label `c''"' local why "`why' label"
    forvalues j = 0/2 {
        if `"`: char `e'[note`j']'"' != `"`: char `c'[note`j']'"' local why "`why' note`j'"
    }
    capture confirm string variable `e'
    if _rc == 0 {
        capture confirm string variable `c'
        if _rc local why "`why' kind"
        else {
            quietly count if `e' != `c'
            if r(N) local why "`why' `r(N)' values"
        }
    }
    else {
        capture confirm numeric variable `c'
        if _rc local why "`why' kind"
        else {
            if `tol' == 0 quietly count if `e' != `c'
            else quietly count if (reldif(`e', `c') > `tol' & !missing(`e') & !missing(`c')) | ///
                (missing(`e') != missing(`c')) | (missing(`e') & `e' != `c')
            if r(N) local why "`why' `r(N)' values"
        }
    }
    local le : value label `e'
    local lc : value label `c'
    if ("`le'" == "") != ("`lc'" == "") local why "`why' value label"
    else if "`le'" != "" {
        mata: st_local("same", strofreal(_cegen_same_label("`le'", "`lc'")))
        if !`same' local why "`why' value label entries"
        tempvar de dc
        capture decode `e', gen(`de')
        local rc_de = _rc
        capture decode `c', gen(`dc')
        if _rc | `rc_de' local why "`why' decode r(`rc_de')/r(`=_rc')"
        else {
            quietly count if `de' != `dc'
            if r(N) local why "`why' `r(N)' label texts"
        }
    }
    c_local diff `"`why'"'
end

capture mata: mata drop _cegen_same_label()
mata:
/* Whether two value labels define the same values with the same texts */
real scalar _cegen_same_label(string scalar a, string scalar b)
{
    real colvector va, vb
    string colvector ta, tb

    if (st_vlexists(a) != st_vlexists(b)) return(0)
    st_vlload(a, va, ta)
    st_vlload(b, vb, tb)
    if (rows(va) != rows(vb)) return(0)
    if (rows(va) == 0) return(1)
    return(va == vb & ta == tb)
}
end
