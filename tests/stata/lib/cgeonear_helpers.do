* cgeonear_helpers.do: comparison helpers of tests/stata/commands/cgeonear/
* (against SSC geonear 2.0.3 and geodist 1.1.0). Load with do, after
* validate_setup.do.

* Metadata signature of the data in memory: data label, dataset and variable
* characteristics (in name order), types, formats, labels, value-label
* definitions, and optionally the sort marker
capture mata: mata drop _cgn_chars()
capture mata: mata drop _cgn_sig()
mata:
string scalar _cgn_chars(string scalar name)
{
    string rowvector c
    string scalar s
    real scalar k

    c = tokens(st_macroexpand("`" + ": char " + name + "[]" + "'"))
    if (cols(c)) c = sort(c', 1)'
    s = ""
    for (k = 1; k <= cols(c); k++) s = s + c[k] + "=" + st_global(name + "[" + c[k] + "]") + ";"
    return(s)
}

string scalar _cgn_sig(real scalar withsort)
{
    string scalar s
    string colvector labs, text
    real colvector values
    real scalar j

    s = "label=" + st_macroexpand("`" + ": data label" + "'") + "|dta " + _cgn_chars("_dta")
    for (j = 1; j <= st_nvar(); j++) {
        s = s + "|var " + st_varname(j) + " " + st_vartype(j) + " " + st_varformat(j) +
            " [" + st_varlabel(j) + "] (" + st_varvaluelabel(j) + ") " + _cgn_chars(st_varname(j))
    }
    stata("quietly label dir")
    labs = tokens(st_global("r(names)"))'
    if (rows(labs)) labs = sort(labs, 1)
    for (j = 1; j <= rows(labs); j++) {
        st_vlload(labs[j], values, text)
        s = s + "|vl " + labs[j] + ":" + invtokens(strofreal(values', "%21x")) + "=" + invtokens(text')
    }
    if (withsort) s = s + "|sorted " + st_macroexpand("`" + ": sortedby" + "'")
    return(s)
}
end

* Wide form against geonear. Rows of one baseid may come in any order from
* geonear; cgeonear keeps their order and marks the data as sorted by baseid
* when it reordered them. Distances are compared exactly, or to tol
* (relative) when given (ellipsoid: geonear measures some pairs from the
* neighbor to the base).
capture program drop _cgn_wide
program define _cgn_wide
    syntax, master(string) using(string) vars(string) n(string) name(string) ///
        [opts(string) tol(real 0)]
    tempfile ref
    use `"`master'"', clear
    unab vars : `vars'
    gettoken baseid : vars
    gen long __obs = _n
    capture geonear `vars' using `"`using'"', n(`n') `opts'
    if _rc {
        test_fail "`name'" "geonear r(`=_rc')"
        exit
    }
    mata: st_local("sig_ref", _cgn_sig(0))
    sort `baseid' __obs
    save `ref'
    use `"`master'"', clear
    gen long __obs = _n
    capture cgeonear `vars' using `"`using'"', n(`n') `opts'
    if _rc {
        test_fail "`name'" "cgeonear r(`=_rc')"
        exit
    }
    mata: st_local("sig", _cgn_sig(0))
    * ordered by baseid, observations of one baseid in their original order
    local sorted : sortedby
    tempvar pos
    gen long `pos' = _n
    sort `baseid' __obs
    capture assert `pos' == _n
    local order_ok = !_rc & inlist("`: word 1 of `sorted''", "", "`baseid'")
    drop `pos'
    if `"`sig'"' != `"`sig_ref'"' {
        test_fail "`name'" "metadata differ: `sig' vs `sig_ref'"
        exit
    }
    if !`order_ok' {
        test_fail "`name'" "not ordered by `baseid' with ties in their order (sortedby `sorted')"
        exit
    }
    if `tol' == 0 {
        capture cf _all using `ref', all
        if _rc test_fail "`name'" "results differ from geonear"
        else test_pass "`name'"
        exit
    }
    * identifiers exactly, distances to tol
    local dvars
    foreach stub in km_to_* mi_to_* {
        capture unab more : `stub'
        if !_rc local dvars `dvars' `more'
    }
    local ok 1
    foreach v of local dvars {
        rename `v' __c_`v'
    }
    merge 1:1 `baseid' __obs using `ref', nogenerate
    foreach v of local dvars {
        capture assert reldif(__c_`v', `v') <= `tol' | (missing(__c_`v') & missing(`v'))
        if _rc local ok 0
        drop `v' __c_`v'
    }
    * every other variable exactly (cf ignores the distances left in ref)
    capture cf _all using `ref'
    if _rc local ok 0
    if `ok' test_pass "`name'"
    else test_fail "`name'" "results differ from geonear beyond `tol'"
end

* Long form against geonear: same observations in the same order, the same
* metadata and sort marker
capture program drop _cgn_long
program define _cgn_long
    syntax, master(string) using(string) vars(string) n(string) name(string) [opts(string)]
    tempfile ref
    use `"`master'"', clear
    capture geonear `vars' using `"`using'"', n(`n') long `opts'
    if _rc {
        test_fail "`name'" "geonear r(`=_rc')"
        exit
    }
    mata: st_local("sig_ref", _cgn_sig(1))
    local N_ref = _N
    save `ref'
    use `"`master'"', clear
    capture cgeonear `vars' using `"`using'"', n(`n') long `opts'
    if _rc {
        test_fail "`name'" "cgeonear r(`=_rc')"
        exit
    }
    mata: st_local("sig", _cgn_sig(1))
    if `"`sig'"' != `"`sig_ref'"' {
        test_fail "`name'" "metadata differ: `sig' vs `sig_ref'"
        exit
    }
    if _N != `N_ref' {
        test_fail "`name'" "`=_N' observations, geonear `N_ref'"
        exit
    }
    capture cf _all using `ref', all
    if _rc test_fail "`name'" "results differ from geonear"
    else test_pass "`name'"
end

* The same error code as geonear, and the data left as they were
capture program drop _cgn_error
program define _cgn_error
    syntax, master(string) cmd(string asis) name(string)
    use `"`master'"', clear
    capture geonear `cmd'
    local rc_ref = _rc
    use `"`master'"', clear
    tempfile before
    save `before'
    capture cgeonear `cmd'
    local rc = _rc
    if `rc' != `rc_ref' test_fail "`name'" "r(`rc'), geonear r(`rc_ref')"
    else if `rc' == 0 test_fail "`name'" "no error"
    else {
        capture cf _all using `before', all
        if _rc test_fail "`name'" "data changed after the error"
        else test_pass "`name'"
    }
end

* Distance form, variables: geodist and cgeonear into __g and __c, the same
* return code, type and format. Distances agree to the last digit except
* where Stata's atan2 and the runtime's differ in the last bit (a few
* distances in 10,000, by at most a few units in the last place). After an
* error, no generate() variable is left.
capture program drop _cgd_vars
program define _cgd_vars
    syntax anything, name(string) [opts(string) copts(string) ifin(string asis) STOPS RUNS]
    capture drop __g
    capture drop __c
    capture geodist `anything' `ifin', gen(__g) `opts'
    local rc_ref = _rc
    capture cgeonear `anything' `ifin', gen(__c) `opts' `copts'
    local rc = _rc
    * stops: a case about an error, where geodist must stop (else the two
    * would be compared on a success); runs: geodist must not stop
    * (not "error"/"noerror": syntax reads noerror as error's negation)
    if "`stops'" != "" & !`rc_ref' {
        test_fail "`name'" "geodist did not stop (cgeonear r(`rc')), so no error was compared"
        exit
    }
    if "`runs'" != "" & `rc_ref' {
        test_fail "`name'" "geodist stopped with r(`rc_ref') (cgeonear r(`rc'))"
        exit
    }
    if `rc' != `rc_ref' {
        test_fail "`name'" "r(`rc'), geodist r(`rc_ref')"
        exit
    }
    if `rc' {
        capture confirm variable __c
        if !_rc test_fail "`name'" "generate() variable left after the error"
        else test_pass "`name'"
        exit
    }
    quietly count if __g != __c
    local ndiff = r(N)
    capture assert reldif(__g, __c) < 1e-14 | __g == __c
    local close = !_rc
    quietly count if __g == .a
    local na_ref = r(N)
    quietly count if __c == .a
    local na = r(N)
    if "`: type __c'" != "`: type __g'" | "`: format __c'" != "`: format __g'" {
        test_fail "`name'" "type/format `: type __c' `: format __c' vs `: type __g' `: format __g'"
    }
    else if !`close' | `na' != `na_ref' | `ndiff' > ceil(_N / 1000) {
        test_fail "`name'" "`ndiff' distances differ (.a: `na' vs `na_ref')"
    }
    else test_pass "`name'"
end

* Distance form, numbers: the same return code as geodist and, when there is
* none, the same r(distance), r(iterations) and r() scalars. opts() is one
* option set; optsets() a list of them, each checked in turn.
capture program drop _cgd_scalar
program define _cgd_scalar
    syntax anything, name(string) [opts(string) optsets(string asis)]
    if `"`optsets'"' == "" local optsets `"`"`opts'"'"'
    local ok 1
    local why
    foreach o of local optsets {
        tempname d_ref
        capture geodist `anything', `o'
        local rc_ref = _rc
        scalar `d_ref' = r(distance)
        local i_ref "`r(iterations)'"
        local r_ref : r(scalars)
        capture cgeonear `anything', `o'
        local rc = _rc
        local same = (r(distance) == scalar(`d_ref')) | (missing(r(distance)) & ///
            missing(scalar(`d_ref')) & string(r(distance)) == string(scalar(`d_ref')))
        if `rc' != `rc_ref' {
            local ok 0
            local why `why' [`o': r(`rc') vs r(`rc_ref')]
        }
        else if !`rc' & (!`same' | "`r(iterations)'" != "`i_ref'" | "`: r(scalars)'" != "`r_ref'") {
            local ok 0
            local why `why' [`o': `=r(distance)' vs `=scalar(`d_ref')', iter `r(iterations)' vs `i_ref']
        }
    }
    if `ok' test_pass "`name'"
    else test_fail "`name'" "`why'"
end
