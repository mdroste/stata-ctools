*! version 1.7.0 20261216 github.com/mdroste/stata-ctools
*! ctools: ereturn post with buildfvinfo, on a few rows when that gives the same results
* _ctools_fvpost_setup <terms>, stub(name) names(#) varlist(string)
* _ctools_fvpost <b> <V>, touse(varname) stub(name) [terms(string) depname() obs() cns(name)]
*
* ereturn post's buildfvinfo computes the estimability matrix H (get(H),
* which margins checks) and the factor-variable information (empty cells,
* value labels) from the data: about 2 s at 10M rows with 50 levels. It
* forces a zero row of H for every column the stripe marks base or omitted,
* and fills the other rows from the data's values: row k of a kept column
* holds the coefficients of each column on the kept columns. So rows that
* hold every cell of every factor-variable term and keep the kept columns
* independent give the whole sample's H and information, provided each
* omitted column is an exact combination of the kept columns (a column that
* is not, such as a regressor dropped as nearly collinear, gets coefficients
* that depend on the rows).
*
* _ctools_fvpost_setup asks the plugin for such rows (ctools_fv_hrows in
* src/ctools_fvinfo.c): terms is the independent-variable list as syntax
* varlist(fv) leaves it, names() the number of its terms (fvexpand's names),
* varlist() the plugin's variables before the sample marker. For each term
* with factor variables the plugin finds the first two rows of every
* combination of their values. It sets the caller's locals
*     __fvh_ok      1 when the rows are asked for (otherwise 0, and nothing
*                   else is set or made)
*     __fvh_append  factor variables to add to the plugin's variables, after
*                   varlist() and before the marker
* and makes <stub>_hvar, <stub>_hterm, <stub>_hrows, <stub>_hcap and
* <stub>_nhrows (0) for the plugin. Not before Stata 16 (frames), and not
* with time-series operators (copied rows would lose the lags) or forms
* other than i., ib#., ibn., ib(first|last|freq)., i#. and c. parts.
*
* _ctools_fvpost posts as ereturn post `b' `V', buildfvinfo esample(touse)
* depname() obs() does. With <stub>_nhrows rows from the plugin, it posts
* in a frame holding those rows (the variables of terms with their labels
* and characteristics), reposts e(sample) from touse and keeps the post when
* H has a zero row exactly for each base or omitted column, the identity on
* the kept columns and integers elsewhere (exact combinations; with all
* cells there, those are the whole sample's). Otherwise, or when the frame
* post fails, it posts on the whole sample. b and V are consumed, as by
* ereturn post; cns() names a constraint matrix posted with them (ereturn
* post b V Cns), also consumed.
program define _ctools_fvpost_setup
    version 14.1
    syntax anything(name=terms), STUB(name) NAMES(integer) [VARLIST(string)]
    c_local __fvh_ok 0
    if c(stata_version) < 16 exit
    local __fvh_ok 0
    mata: _ctools_fvh_groups(`"`terms'"', "`varlist'", "`stub'")
    if !`__fvh_ok' exit
    * the rows: 2,000 spaced (CTOOLS_FVH_SPACED) and two of each cell, at
    * most one cell for each of the terms' names (a square matrix: Stata
    * names every row and column, and a 1 x 2000 matrix costs 7 ms to make,
    * a 45 x 45 one 0.03 ms)
    local hcap = 2000 + 2 * `names' + 16
    local hc = ceil(sqrt(`hcap'))
    local hr = ceil(`hcap' / `hc')
    scalar `stub'_hcap = `hr' * `hc'
    scalar `stub'_nhrows = 0
    matrix `stub'_hrows = J(`hr', `hc', 0)
    c_local __fvh_append `__fvh_append'
    c_local __fvh_ok 1
end

program define _ctools_fvpost, eclass
    version 14.1
    syntax namelist(min=2 max=2), TOUSE(name) STUB(name) ///
        [TERMS(string) DEPname(string) OBS(string) CNS(name)]
    gettoken b V : namelist
    local V : list retokenize V
    local opts
    if `"`depname'"' != "" local opts depname(`depname')
    if `"`obs'"' != "" local opts `opts' obs(`obs')
    local n 0
    capture local n = scalar(`stub'_nhrows)
    if !(`n' > 0 & `n' < .) {
        ereturn post `b' `V' `cns', buildfvinfo esample(`touse') `opts'
        exit
    }
    tempname b0 V0 C0 fr H rhold
    tempvar s
    matrix `b0' = `b'
    matrix `V0' = `V'
    local cns0
    if "`cns'" != "" {
        matrix `C0' = `cns'
        local cns0 `C0'
    }
    * (r() as the caller left it)
    _return hold `rhold'
    * the variables e(b) names
    quietly fvrevar `terms', list
    local hvars `r(varlist)'
    local hvars : list uniq hvars
    capture {
        mata: _ctools_fvh_get(`n', "`stub'_hrows", "`hvars'")
        frame create `fr'
        frame `fr' {
            mata: _ctools_fvh_put("`hvars'")
            generate byte `s' = 1
            ereturn post `b' `V' `cns', buildfvinfo esample(`s') `opts'
        }
    }
    local rc = _rc
    capture frame drop `fr'
    foreach x in X lab vl val txt chr {
        capture mata: rmexternal("_ctools_fvh_`x'")
    }
    if !`rc' {
        capture ereturn repost, esample(`touse')
        local rc = _rc
    }
    local ok 0
    if !`rc' {
        capture matrix `H' = get(H)
        if !_rc {
            quietly _ms_omit_info e(b)
            mata: st_local("ok", strofreal(_ctools_fvh_check("`H'", st_matrix("r(omit)"))))
        }
        _return restore `rhold'
        if `ok' exit
        * on the whole sample, from e(sample)
        tempvar again
        quietly generate byte `again' = e(sample)
        local touse `again'
    }
    else _return restore `rhold'
    ereturn post `b0' `V0' `cns0', buildfvinfo esample(`touse') `opts'
end

capture mata: mata drop _ctools_fvh_parse()
capture mata: mata drop _ctools_fvh_fvars()
capture mata: mata drop _ctools_fvh_groups()
capture mata: mata drop _ctools_fvh_get()
capture mata: mata drop _ctools_fvh_put()
capture mata: mata drop _ctools_fvh_check()
mata:
/* The factor variables of each term of terms (as syntax varlist(fv) leaves
 * them): one pointer per term with factor parts, to its variables. The
 * parts of an interaction without an operator are factors, c. parts are
 * not. fail is set to 1 on a form not read here (time-series operators,
 * i(numlist)., a variable that is not there). */
pointer(string rowvector) rowvector _ctools_fvh_parse(string scalar terms, real scalar fail)
{
    string rowvector tok, parts, grp
    string scalar p, op, v
    real scalar i, j, dot, isfac
    pointer(string rowvector) rowvector groups

    fail = 0
    tok = tokens(terms)
    groups = J(1, 0, NULL)
    for (i = 1; i <= cols(tok); i++) {
        if (ustrregexm(tok[i], "[()]") &
            !ustrregexm(tok[i], "^ib\((first|last|freq)\)\.[A-Za-z_][A-Za-z0-9_]*$")) {
            fail = 1
            return(groups)
        }
        parts = tokens(subinstr(tok[i], "#", " "))
        grp = J(1, 0, "")
        for (j = 1; j <= cols(parts); j++) {
            p = parts[j]
            dot = strrpos(p, ".")
            if (!dot) {
                v = p
                isfac = (cols(parts) > 1)
            }
            else {
                op = strlower(substr(p, 1, dot - 1))
                v = substr(p, dot + 1, .)
                if (op == "c" | op == "co") isfac = 0
                else if (ustrregexm(op, "^(i|i[0-9]+|ib[0-9]+|ibn|ib\((first|last|freq)\)|[0-9]+|[0-9]+b|b[0-9]+)$")) isfac = 1
                else {
                    fail = 1
                    return(groups)
                }
            }
            if (!ustrregexm(v, "^[A-Za-z_][A-Za-z0-9_]*$") | _st_varindex(v) >= .) {
                fail = 1
                return(groups)
            }
            if (isfac & !anyof(grp, v)) grp = grp, v
        }
        if (cols(grp)) groups = groups, &(grp[.])
    }
    return(groups)
}

/* The factor variables of terms, each once ("?" for a form not read) */
string scalar _ctools_fvh_fvars(string scalar terms)
{
    pointer(string rowvector) rowvector groups
    string rowvector vars
    real scalar fail, i, k

    groups = _ctools_fvh_parse(terms, fail)
    if (fail) return("?")
    vars = J(1, 0, "")
    for (i = 1; i <= cols(groups); i++) {
        for (k = 1; k <= cols(*groups[i]); k++) {
            if (!anyof(vars, (*groups[i])[k])) vars = vars, (*groups[i])[k]
        }
    }
    return(invtokens(vars))
}

/* The groups of factor variables of terms (one per term with factor parts;
 * a group another holds is dropped) for ctools_fv_hrows: sets the caller's
 * locals __fvh_ok and __fvh_append and makes <stub>_hvar (each variable's
 * position among the plugin's variables: varlist, then __fvh_append) and
 * <stub>_hterm (a row of 1-based positions in <stub>_hvar per group) */
void _ctools_fvh_groups(string scalar terms, string scalar varlist, string scalar stub)
{
    string rowvector plug, vars, app
    string scalar v
    real rowvector keep, pos, at
    real matrix term
    real scalar i, j, k, g, P, G, sub, fail
    pointer(string rowvector) rowvector groups

    groups = _ctools_fvh_parse(terms, fail)
    G = cols(groups)
    if (fail | !G) return
    /* the cells of the larger group show every cell of the smaller */
    keep = J(1, G, 1)
    for (i = 1; i <= G; i++) {
        for (j = 1; j <= G; j++) {
            if (i == j | !keep[j]) continue
            sub = 1
            for (k = 1; k <= cols(*groups[i]); k++) sub = sub & anyof(*groups[j], (*groups[i])[k])
            if (sub & (cols(*groups[i]) < cols(*groups[j]) | i > j)) {
                keep[i] = 0
                break
            }
        }
    }
    plug = tokens(varlist)
    vars = J(1, 0, "")
    app = J(1, 0, "")
    P = 0
    for (i = 1; i <= G; i++) {
        if (!keep[i]) continue
        P = max((P, cols(*groups[i])))
        for (k = 1; k <= cols(*groups[i]); k++) {
            v = (*groups[i])[k]
            if (!anyof(vars, v)) vars = vars, v
        }
    }
    /* (FVH_MAXP in src/ctools_fvinfo.c) */
    if (P > 32) return
    pos = J(1, cols(vars), .)
    for (k = 1; k <= cols(vars); k++) {
        at = (cols(plug) ? selectindex(plug :== vars[k]) : J(1, 0, .))
        if (cols(at)) pos[k] = at[1]
        else {
            app = app, vars[k]
            pos[k] = cols(plug) + cols(app)
        }
    }
    term = J(sum(keep), P, 0)
    g = 0
    for (i = 1; i <= G; i++) {
        if (!keep[i]) continue
        g++
        for (k = 1; k <= cols(*groups[i]); k++) {
            term[g, k] = selectindex(vars :== (*groups[i])[k])
        }
    }
    st_matrix(stub + "_hvar", pos)
    st_matrix(stub + "_hterm", term)
    st_local("__fvh_append", invtokens(app))
    st_local("__fvh_ok", "1")
}

/* The first n observations of matrix rows (read row by row) of vars, with
 * their variable and value labels and characteristics, into externals
 * (_ctools_fvh_*); _ctools_fvh_put stores them in the current frame */
void _ctools_fvh_get(real scalar n, string scalar rows, string scalar vars)
{
    external real matrix _ctools_fvh_X
    external string rowvector _ctools_fvh_lab, _ctools_fvh_vl
    external pointer(real colvector) rowvector _ctools_fvh_val
    external pointer(string colvector) rowvector _ctools_fvh_txt
    external pointer(string matrix) rowvector _ctools_fvh_chr
    string rowvector v
    real rowvector r
    real colvector values
    string colvector text, ch
    string matrix cm
    real scalar j, k

    v = tokens(vars)
    r = vec(st_matrix(rows)')'
    _ctools_fvh_X = st_data(r[|1 \ n|]', v)
    _ctools_fvh_lab = _ctools_fvh_vl = J(1, cols(v), "")
    _ctools_fvh_val = J(1, cols(v), NULL)
    _ctools_fvh_txt = J(1, cols(v), NULL)
    _ctools_fvh_chr = J(1, cols(v), NULL)
    for (j = 1; j <= cols(v); j++) {
        _ctools_fvh_lab[j] = st_varlabel(v[j])
        ch = st_dir("char", v[j], "*")
        cm = J(rows(ch), 2, "")
        for (k = 1; k <= rows(ch); k++) {
            cm[k, 1] = ch[k]
            cm[k, 2] = st_global(v[j] + "[" + ch[k] + "]")
        }
        _ctools_fvh_chr[j] = &(cm[., .])
        _ctools_fvh_vl[j] = st_varvaluelabel(v[j])
        if (_ctools_fvh_vl[j] == "") continue
        if (!st_vlexists(_ctools_fvh_vl[j])) {
            _ctools_fvh_vl[j] = ""
            continue
        }
        st_vlload(_ctools_fvh_vl[j], values, text)
        _ctools_fvh_val[j] = &(values[.])
        _ctools_fvh_txt[j] = &(text[.])
    }
}

void _ctools_fvh_put(string scalar vars)
{
    external real matrix _ctools_fvh_X
    external string rowvector _ctools_fvh_lab, _ctools_fvh_vl
    external pointer(real colvector) rowvector _ctools_fvh_val
    external pointer(string colvector) rowvector _ctools_fvh_txt
    external pointer(string matrix) rowvector _ctools_fvh_chr
    string rowvector v
    string matrix cm
    real scalar j, k

    v = tokens(vars)
    st_addobs(rows(_ctools_fvh_X))
    for (j = 1; j <= cols(v); j++) {
        (void) st_addvar("double", v[j])
        st_varlabel(v[j], _ctools_fvh_lab[j])
        cm = *_ctools_fvh_chr[j]
        for (k = 1; k <= rows(cm); k++) st_global(v[j] + "[" + cm[k, 1] + "]", cm[k, 2])
        if (_ctools_fvh_vl[j] == "") continue
        if (!st_vlexists(_ctools_fvh_vl[j])) {
            st_vlmodify(_ctools_fvh_vl[j], *_ctools_fvh_val[j], *_ctools_fvh_txt[j])
        }
        st_varvaluelabel(v[j], _ctools_fvh_vl[j])
    }
    st_store(., v, _ctools_fvh_X)
}

/* 1 when H (from buildfvinfo) is the whole sample's: a zero row exactly
 * for each omitted or base column (omit, from _ms_omit_info), the identity
 * on the kept columns, and integers (exact combinations) elsewhere */
real scalar _ctools_fvh_check(string scalar Hname, real rowvector omit)
{
    real matrix H
    real rowvector kix, dix
    real scalar n

    H = st_matrix(Hname)
    n = cols(omit)
    if (rows(H) != n | cols(H) != n | !n) return(0)
    if (hasmissing(H)) return(0)
    if (any(H :!= round(H))) return(0)
    kix = selectindex(omit :== 0)
    dix = selectindex(omit :!= 0)
    if (!cols(kix)) return(0)
    if (cols(dix)) {
        if (any(H[dix, .] :!= 0)) return(0)
    }
    if (any(H[kix, kix] :!= I(cols(kix)))) return(0)
    return(1)
}
end
