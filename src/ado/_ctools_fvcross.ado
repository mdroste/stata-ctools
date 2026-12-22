*! version 1.7.0 20261216 github.com/mdroste/stata-ctools
*! ctools: the names and columns of factor-variable terms with interactions, without fvexpand and fvrevar on the data
* _ctools_fvcross <terms>, touse(varname) plugin(string) [threads(#) sizes(numlist) all namesonly]
* _ctools_fvcross_make <newvars>, vars(string) src(string) touse(varname) plugin(string) [threads(#)]
*
* fvexpand and fvrevar read every row for every term: with i.g##c.x (6
* levels) about 2 s at 5M rows. The names depend only on which combinations
* of the factor variables' values the sample has, so the plugin finds rows
* that hold all of them (ctools_fv_hrows, as for _ctools_fvpost) and Stata's
* own fvexpand names the terms in a frame of those rows. The plugin then
* makes the columns of the interactions (hdfe_fvlevels.c).
*
* terms is an independent-variable list as syntax varlist(fv) leaves it, with
* at least one #. sizes() splits it into consecutive lists of that many
* terms, each expanded on its own. Sets the caller's locals
*     __fvx_ok      1 (otherwise 0, and nothing else is set)
*     __fvx_names   the names fvexpand gives, list after list
*     __fvx_sizes   how many names each list has
*     __fvx_vars    one variable per name; @k for the k-th column to make
*     __fvx_levels  one value per name: the level of an i.f term's name, for
*                   the plugin to build its indicator, or -1
*     __fvx_n       how many columns to make
*     __fvx_src     the variables they are made from
* and matrix __ctools_fvx_spec for _ctools_fvcross_make, which adds the
* columns under newvars (temporary names of the caller's), fills them on the
* touse rows and puts them in the caller's __fvx_vars in place of @k; it sets
* __fvx_ok to 0, with no variable left, when that fails. all: indicators of
* single levels are columns too. namesonly: just the names and sizes.
*
* The caller keeps Stata's own path, and its messages, for everything else:
* before Stata 16 (frames), time-series operators, ib(freq)., i(numlist).,
* a variable with an fvset base, more than about 5,000 combinations, or any
* error here.
program define _ctools_fvcross
    version 14.1
    syntax anything(name=terms), TOUSE(varname numeric) PLUGIN(string) ///
        [THREADS(integer 0) SIZES(numlist integer >=0) ALL NAMESonly]
    c_local __fvx_ok 0
    if c(stata_version) < 16 | "`c(fvbase)'" == "off" exit
    if !strpos("`terms'", "#") | strpos(strlower("`terms'"), "freq") exit
    mata: st_local("facs", _ctools_fvh_fvars(`"`terms'"'))
    if "`facs'" == "?" exit
    foreach v of local facs {
        capture confirm numeric variable `v', exact
        if _rc exit
        if `"`: char `v'[_fv_base]'"' != "" exit
    }
    if "`sizes'" == "" local sizes : word count `terms'
    local nlists : word count `sizes'
    local rest `terms'
    forvalues g = 1/`nlists' {
        local list`g'
        local size : word `g' of `sizes'
        forvalues t = 1/`size' {
            gettoken term rest : rest, bind
            local list`g' `list`g'' `term'
        }
    }
    tempname fr rhold
    _return hold `rhold'
    local rc 0
    if "`facs'" == "" {
        * products of continuous variables only: no data in the names
        forvalues g = 1/`nlists' {
            local names`g'
            if "`list`g''" != "" & !`rc' {
                capture fvexpand `list`g'' in 1
                local rc = _rc
                if !`rc' local names`g' `r(varlist)'
            }
        }
    }
    else {
        capture program ctools_plugin, plugin using("`plugin'")
        if _rc != 0 & _rc != 110 local rc 601
        local n 0
        if !`rc' {
            local threadopt
            if `threads' > 0 local threadopt threads(`threads')
            _ctools_fvpost_setup `terms', stub(__ctools_fvx) names(5000)
            if `__fvh_ok' {
                capture plugin call ctools_plugin `__fvh_append' `touse', "fvlevels rows `threadopt'"
                if !_rc local n = scalar(__ctools_fvx_nhrows)
            }
        }
        if !(`n' > 0 & `n' < .) local rc 498
        if !`rc' {
            quietly fvrevar `terms', list
            local hvars `r(varlist)'
            local hvars : list uniq hvars
            capture {
                mata: _ctools_fvh_get(`n', "__ctools_fvx_hrows", "`hvars'")
                frame create `fr'
                frame `fr' {
                    mata: _ctools_fvh_put("`hvars'")
                    forvalues g = 1/`nlists' {
                        local names`g'
                        if "`list`g''" != "" {
                            fvexpand `list`g''
                            local names`g' `r(varlist)'
                        }
                    }
                }
            }
            local rc = _rc
            capture frame drop `fr'
            foreach x in X lab vl val txt chr {
                capture mata: rmexternal("_ctools_fvh_`x'")
            }
        }
        _ctools_fvcross_drop
    }
    _return restore `rhold'
    if `rc' exit
    local names
    local counts
    forvalues g = 1/`nlists' {
        local names `names' `names`g''
        local counts `counts' `: word count `names`g'''
    }
    if "`namesonly'" == "" {
        local ok 0
        mata: _ctools_fvcross_spec("`names'", "`all'" != "")
        if !`ok' exit
        c_local __fvx_vars `vars'
        c_local __fvx_levels `levels'
        c_local __fvx_n `made'
        c_local __fvx_src `src'
    }
    c_local __fvx_names `names'
    c_local __fvx_sizes `counts'
    c_local __fvx_ok 1
end

program define _ctools_fvcross_make
    version 14.1
    syntax [anything(name=new)], VARS(string) TOUSE(varname numeric) PLUGIN(string) ///
        [SRC(string) THREADS(integer 0)]
    if "`new'" != "" {
        c_local __fvx_ok 0
        capture program ctools_plugin, plugin using("`plugin'")
        if _rc != 0 & _rc != 110 exit
        local threadopt
        if `threads' > 0 local threadopt threads(`threads')
        * the plugin says how many columns it made: an older one takes the
        * call and makes none
        scalar __ctools_fvx_made = 0
        capture mata: (void) st_addvar("double", tokens("`new'"), 1)
        if !_rc capture noisily plugin call ctools_plugin `src' `new' `touse', "fvlevels make `threadopt'"
        local rc = _rc
        if !`rc' & scalar(__ctools_fvx_made) != `: word count `new'' local rc 498
        _ctools_fvcross_drop
        if `rc' {
            capture drop `new'
            if `rc' == 1 exit 1
            exit
        }
        local k 0
        foreach v of local new {
            local ++k
            local made_`k' `v'
        }
        local out
        foreach v of local vars {
            if substr("`v'", 1, 1) == "@" {
                local k = substr("`v'", 2, .)
                local v `made_`k''
            }
            local out `out' `v'
        }
        c_local __fvx_vars `out'
        c_local __fvx_ok 1
    }
end

program define _ctools_fvcross_drop
    version 14.1
    foreach m in hvar hterm hrows spec {
        capture matrix drop __ctools_fvx_`m'
    }
    foreach s in hcap nhrows made {
        capture scalar drop __ctools_fvx_`s'
    }
end

capture mata: mata drop _ctools_fvcross_spec()
mata:
/* The caller's locals vars, levels, made, src and ok, and __ctools_fvx_spec,
 * for the expanded names (see _ctools_fvcross) */
void _ctools_fvcross_spec(string scalar list, real scalar all)
{
    string rowvector names, parts, src, vars, keys
    string scalar op, v, key
    real rowvector levels, row
    real matrix spec
    real scalar i, j, dot, level, base, at, most
    pointer(real rowvector) rowvector rows

    names = tokens(list)
    src = keys = J(1, 0, "")
    vars = J(1, cols(names), "")
    levels = J(1, cols(names), -1)
    rows = J(1, 0, NULL)
    most = 0
    for (i = 1; i <= cols(names); i++) {
        parts = tokens(subinstr(names[i], "#", " "))
        row = J(1, 0, .)
        base = 1
        key = ""
        for (j = 1; j <= cols(parts); j++) {
            dot = strrpos(parts[j], ".")
            op = dot ? substr(parts[j], 1, dot - 1) : ""
            v = substr(parts[j], dot + 1, .)
            if (_st_varindex(v) >= .) return
            if (op == "" | op == "c" | op == "co") level = -1
            else if (ustrregexm(op, "^([0-9]+)(b|bn|o)*$")) level = strtoreal(ustrregexs(1))
            else return
            /* as _ctools_fvsplit: a term is a placeholder when every part is
             * marked base or omitted */
            if (!regexm(parts[j], "[bo][LFDSc0-9]*\.")) base = 0
            at = cols(src) ? sum(runningsum(src :== v) :== 0) + 1 : 1
            if (at > cols(src)) src = src, v
            row = row, at, level
            key = key + " " + strofreal(at) + ":" + strofreal(level)
        }
        if (cols(parts) == 1 & (row[2] < 0 | !all) | base) {
            vars[i] = v
            if (cols(parts) == 1) levels[i] = row[2]
            continue
        }
        at = cols(keys) ? sum(runningsum(keys :== key) :== 0) + 1 : 1
        if (at > cols(keys)) {
            keys = keys, key
            rows = rows, &(row[.])
            most = max((most, cols(row)))
        }
        vars[i] = "@" + strofreal(at)
    }
    if (cols(rows)) {
        spec = J(cols(rows), most, 0)
        for (i = 1; i <= cols(rows); i++) spec[|i, 1 \ i, cols(*rows[i])|] = *rows[i]
        st_matrix("__ctools_fvx_spec", spec)
    }
    st_local("vars", invtokens(vars))
    st_local("levels", invtokens(strofreal(levels)))
    st_local("made", strofreal(cols(rows)))
    st_local("src", invtokens(src))
    st_local("ok", "1")
}
end
