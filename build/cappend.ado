*! version 1.7.2 20261230 github.com/mdroste/stata-ctools
*! C-accelerated appending of datasets on disk (ctools)
*! original: Stata's append (append.ado 1.0.2, April 23, 2020)
*! original: see help cappend for details

capture mata: mata drop _cappend_nowrite()
capture mata: mata drop _cappend_kept()
capture mata: mata drop _cappend_collision()
capture mata: mata drop _cappend_check()
capture mata: mata drop _cappend_tail()
capture mata: mata drop _cappend_rebuild()
capture mata: mata drop _cappend_undo_vars()
capture mata: mata drop _cappend_undo_restore()
capture mata: mata drop _cappend_cleanup()
capture mata: mata drop _cappend_undo_order()
capture mata: mata drop _cappend_undo_reorder()
mata:
/* Local __cappend_nowrite: the names of the variables in memory that the
   plugin cannot write, strL variables and (Stata 18) frame alias variables */
void _cappend_nowrite()
{
    real scalar j, alias
    string rowvector out

    out = J(1, 0, "")
    alias = st_numscalar("c(stata_version)") >= 18
    for (j = 1; j <= st_nvar(); j++) {
        if (st_vartype(j) == "strL") out = out, st_varname(j)
        else if (alias) {
            if (st_isalias(st_varname(j))) out = out, st_varname(j)
        }
    }
    st_local("__cappend_nowrite", invtokens(out))
}

/* A user characteristic must never be decoded as a source position. */
void _cappend_collision(string scalar names)
{
    string rowvector vars
    real scalar j

    vars = tokens(names)
    st_local("collision", "0")
    for (j = 1; j <= cols(vars); j++) {
        if (_st_varindex(vars[j], 0) >= .) continue
        if (st_global(vars[j] + "[ctools_cappend_src]") == "") continue
        st_local("collision", "1")
        return
    }
}

/* After append of the template: the variables append kept carry the
   characteristic ctools_cappend_src, holding their column in the file.
   Locals __cappend_vars and __cappend_cols list them (gen, the generate()
   variable, gets the file number instead); the characteristic goes. */
void _cappend_kept(string scalar names, string scalar gen)
{
    string rowvector v, vars, cols
    string scalar col
    real scalar j

    v = tokens(names)
    vars = cols = J(1, 0, "")
    for (j = 1; j <= cols(v); j++) {
        if (_st_varindex(v[j], 0) >= .) continue
        col = st_global(v[j] + "[ctools_cappend_src]")
        if (col == "") continue
        if (strtoreal(col) != j) _error(498, "cappend: invalid template column")
        st_global(v[j] + "[ctools_cappend_src]", "")
        if (v[j] == gen) continue
        vars = vars, v[j]
        cols = cols, col
    }
    st_local("__cappend_vars", invtokens(vars))
    st_local("__cappend_cols", invtokens(cols))
}

/* What append of a file with these variables (names, and storage-type
   codes as a .dta holds them) and value labels (vlabs: those it defines and
   attaches) changes in memory.
   Local same: 1 when it changes nothing: each variable is there already, of
   the same kind and at least as wide, so no storage type widens and no
   variable is added, and the master defines each value label already
   (append keeps the master's definition), or nolabel.
   Locals __cappend_wv, __cappend_wt and __cappend_wo: the variables in
   memory it widens, in the file's order, their new storage types and their
   current ones; all empty when a variable of the file meets one of the
   other kind (append's force) or a strL. Local __cappend_nnew: how many of
   the file's variables are new. */
void _cappend_check(string scalar names, string scalar types, string scalar tnames,
    string scalar vlabs, real scalar nolabel)
{
    string rowvector v, t, wv, wt, wo, l
    string scalar mt
    real scalar j, idx, code, us, ms, same, nnew, rm, ru, rn
    real rowvector ix

    v = tokens(names)
    t = tokens(types)
    wv = wt = wo = J(1, 0, "")
    nnew = 0
    same = cols(v) == cols(t)
    if (same & !nolabel) {
        l = tokens(vlabs)
        for (j = 1; j <= cols(l); j++) {
            if (!st_vlexists(l[j])) {
                same = 0
                break
            }
        }
    }
    /* the usual case first: each variable in memory with the same type */
    ix = _st_varindex(v, 0)
    l = tokens(tnames)
    if (!hasmissing(ix) & cols(l) == cols(v)) {
        for (j = 1; j <= cols(v); j++) {
            if (st_vartype(ix[j]) != l[j]) break
        }
        if (j > cols(v)) {
            st_local("same", strofreal(same))
            st_local("__cappend_wv", "")
            st_local("__cappend_wt", "")
            st_local("__cappend_wo", "")
            st_local("__cappend_nnew", "0")
            return
        }
    }
    for (j = 1; j <= min((cols(v), cols(t))); j++) {
        idx = ix[j]
        if (idx >= .) {
            nnew++
            same = 0
            continue
        }
        mt = st_vartype(idx)
        code = strtoreal(t[j])
        us = code >= 1 & code <= 2045
        ms = substr(mt, 1, 3) == "str"
        if (mt == "strL" | ms != us | (!us & (code < 65526 | code > 65530))) {
            same = 0
            wv = wt = wo = J(1, 0, "")
            nnew = 0
            break
        }
        if (us) {
            if (code > strtoreal(substr(mt, 4, .))) {
                wv = wv, v[j]
                wt = wt, "str" + strofreal(code)
                wo = wo, mt
                same = 0
            }
            continue
        }
        /* ranks byte 1 .. double 5; long and float meet as double */
        rm = mt == "byte" ? 1 : (mt == "int" ? 2 : (mt == "long" ? 3 : (mt == "float" ? 4 : 5)))
        ru = 65531 - code
        if (ru <= rm) {
            if (!(rm == 3 & ru == 4) & !(rm == 4 & ru == 3)) continue
        }
        rn = (rm == 5 | ru == 5 | (rm + ru == 7 & rm >= 3)) ? 5 : max((rm, ru))
        if (rn == rm) continue
        wv = wv, v[j]
        wt = wt, ("byte", "int", "long", "float", "double")[rn]
        wo = wo, mt
        same = 0
    }
    st_local("same", strofreal(same))
    st_local("__cappend_wv", invtokens(wv))
    st_local("__cappend_wt", invtokens(wt))
    st_local("__cappend_wo", invtokens(wo))
    st_local("__cappend_nnew", strofreal(nnew))
}

/* The variables from the first one in wvs to the last one in memory, in
   local __cappend_tail, and their storage types after append widens those
   in wvs to the types in wts, in local __cappend_tailt; both empty when
   one is a strL or (Stata 18) a frame alias, which the plugin cannot copy */
void _cappend_tail(string scalar wvs, string scalar wts)
{
    string rowvector wv, wt, tail, types
    real scalar j, first, at, alias

    wv = tokens(wvs)
    wt = tokens(wts)
    st_local("__cappend_tail", "")
    st_local("__cappend_tailt", "")
    first = st_nvar() + 1
    for (j = 1; j <= cols(wv); j++) first = min((first, _st_varindex(wv[j], 0)))
    tail = st_varname(first..st_nvar())
    types = J(1, cols(tail), "")
    alias = st_numscalar("c(stata_version)") >= 18
    for (j = 1; j <= cols(tail); j++) {
        types[j] = st_vartype(tail[j])
        if (types[j] == "strL") return
        if (alias) {
            if (st_isalias(tail[j])) return
        }
        at = selectindex(wv :== tail[j])
        if (length(at)) types[j] = wt[at[1]]
    }
    st_local("__cappend_tail", invtokens(tail))
    st_local("__cappend_tailt", invtokens(types))
}

/* Replace each variable of tail by its copy in tmps (the plugin copied the
   values, in the wider storage types where append widens), as append
   leaves a widened variable: the display format (a number keeps its own; a
   widened string keeps its alignment, with the new type's default width),
   variable and value labels and characteristics go to the copy, then the
   variables are dropped and the copies, already in their order at the end
   of the dataset, take their names. */
void _cappend_rebuild(string scalar tails, string scalar tmps, string scalar wvs)
{
    string rowvector tail, tv, wv
    string colvector cn
    string scalar f, a, t
    real scalar j, i

    tail = tokens(tails)
    tv = tokens(tmps)
    wv = tokens(wvs)
    for (j = 1; j <= cols(tail); j++) {
        f = st_varformat(tail[j])
        t = st_vartype(tv[j])
        if (substr(t, 1, 3) == "str" & anyof(wv, tail[j])) {
            a = substr(f, 2, 1)
            if (a != "-" & a != "~") a = ""
            f = "%" + a + strofreal(max((9, strtoreal(substr(t, 4, .))))) + "s"
        }
        st_varformat(tv[j], f)
        st_varlabel(tv[j], st_varlabel(tail[j]))
        if (st_varvaluelabel(tail[j]) != "") st_varvaluelabel(tv[j], st_varvaluelabel(tail[j]))
        cn = st_dir("char", tail[j], "*")
        for (i = 1; i <= rows(cn); i++) {
            st_global(tv[j] + "[" + cn[i] + "]", st_global(tail[j] + "[" + cn[i] + "]"))
        }
    }
    st_dropvar(tail)
    for (j = 1; j <= cols(tail); j++) st_varrename(tv[j], tail[j])
}

/* Record, for the undo, what append of a file can change in variables the
   master had (positions 1 to k0): the storage type, display format,
   labels and characteristics of those the file names (all of them when
   all is 1, for a file whose names are unknown). Kept in external
   __cappend_undo; a variable is recorded once. */
void _cappend_undo_vars(real scalar k0, string scalar names, real scalar all)
{
    transmorphic A
    string rowvector v
    string colvector cn
    string matrix C
    real scalar j, i, idx
    pointer() scalar p

    if ((p = findexternal("__cappend_undo")) == NULL) {
        p = crexternal("__cappend_undo")
        *p = asarray_create()
    }
    A = *p
    if (all) v = k0 ? st_varname(1..k0) : J(1, 0, "")
    else v = tokens(names)
    for (j = 1; j <= cols(v); j++) {
        idx = _st_varindex(v[j], 0)
        if (idx >= . | idx > k0) continue
        if (asarray_contains(A, v[j])) continue
        cn = st_dir("char", v[j], "*")
        C = J(rows(cn), 2, "")
        for (i = 1; i <= rows(cn); i++) {
            C[i, 1] = cn[i]
            C[i, 2] = st_global(v[j] + "[" + cn[i] + "]")
        }
        asarray(A, v[j], (st_vartype(idx), st_varformat(idx), st_varlabel(idx),
            st_varvaluelabel(idx)) \ (C, J(rows(C), 2, "")))
    }
    *p = A
}

/* Drop the undo record's externals and the plugin's scalars */
void _cappend_cleanup()
{
    string rowvector s
    real scalar j

    if (findexternal("__cappend_undo") != NULL) rmexternal("__cappend_undo")
    if (findexternal("__cappend_order") != NULL) rmexternal("__cappend_order")
    s = "_cappend_" :+ ("time_plan", "time_fill", "time_read", "time_setup", "time_widen",
        "threads_max", "openmp_enabled")
    for (j = 1; j <= cols(s); j++) st_numscalar(s[j], J(0, 0, .))
}

/* Record the order of the variables in memory (external __cappend_order):
   a failure while a widened variable is moved to its place leaves it at the
   end */
void _cappend_undo_order()
{
    pointer() scalar p

    if ((p = findexternal("__cappend_order")) == NULL) p = crexternal("__cappend_order")
    *p = st_nvar() ? st_varname(1..st_nvar()) : J(1, 0, "")
}

/* Put the variables recorded by _cappend_undo_order back in front, in their
   order, when they are not */
void _cappend_undo_reorder()
{
    pointer() scalar p
    string rowvector names

    if ((p = findexternal("__cappend_order")) == NULL) return
    names = *p
    rmexternal("__cappend_order")
    if (cols(names) == 0 | st_nvar() < cols(names)) return
    if (st_varname(1..cols(names)) == names) return
    stata("order " + invtokens(names))
}

/* Put back what _cappend_undo_vars recorded. The observations are the
   master's again, so each variable fits its original storage type. */
void _cappend_undo_restore()
{
    transmorphic A
    string matrix R, C
    string colvector now
    string scalar v
    real scalar k, i
    pointer() scalar p
    transmorphic keys

    if ((p = findexternal("__cappend_undo")) == NULL) return
    A = *p
    keys = asarray_keys(A)
    for (k = 1; k <= rows(keys); k++) {
        v = keys[k]
        if (_st_varindex(v, 0) >= .) continue
        R = asarray(A, v)
        if (st_vartype(v) != R[1, 1]) {
            stata("capture noisily quietly recast " + R[1, 1] + " " + v)
        }
        if (st_varformat(v) != R[1, 2]) st_varformat(v, R[1, 2])
        if (st_varlabel(v) != R[1, 3]) st_varlabel(v, R[1, 3])
        if (st_varvaluelabel(v) != R[1, 4]) st_varvaluelabel(v, R[1, 4])
        C = rows(R) > 1 ? R[|2, 1 \ rows(R), 2|] : J(0, 2, "")
        now = st_dir("char", v, "*")
        for (i = 1; i <= rows(now); i++) {
            if (!anyof(C[., 1], now[i])) st_global(v + "[" + now[i] + "]", "")
        }
        for (i = 1; i <= rows(C); i++) {
            if (st_global(v + "[" + C[i, 1] + "]") != C[i, 2]) {
                st_global(v + "[" + C[i, 1] + "]", C[i, 2])
            }
        }
    }
    rmexternal("__cappend_undo")
}
end

program define cappend
    version 14.1
    * compat(append) runs append itself; snapshot and fast choose the undo
    _cappend_mode `0'
    if "`mode'" == "append" {
        version `=_caller()': append `native'
        exit
    }
    * By default a failed or interrupted append leaves the master as it was
    * without a snapshot of the dataset: append only adds observations and
    * variables at the end, widens storage types and adds value labels,
    * notes and characteristics, and _cappend_impl records what it needs to
    * undo each (_ctools_undo and _cappend_undo_vars). Option snapshot
    * preserves the dataset instead; option fast undoes nothing.
    tempname rhold
    * Break is recognized only inside _cappend_impl.
    nobreak {
        _cappend_drop
        if "`mode'" == "snapshot" preserve
        capture noisily break _cappend_impl `rhold' "`mode'" `0'
        local rc = _rc
        if `rc' {
            _cappend_rollback
            if "`mode'" == "snapshot" restore
            _cappend_drop
            capture _return restore `rhold'
            exit `rc'
        }
        _cappend_drop
        if "`mode'" == "snapshot" restore, not
        * append leaves the r() of describe using for the last file
        capture _return restore `rhold'
    }
end

* The mode requested in cappend's options: local mode in the caller is
* snapshot, fast, append (run the original command, with local native its
* arguments) or empty (the default).
program define _cappend_mode
    version 14.1
    gettoken lhs 0 : 0, parse(",") bind
    capture syntax [, SNAPshot FAST COMPAT(string) *]
    if _rc {
        c_local mode
        exit
    }
    if "`compat'" != "" {
        if "`compat'" != "append" | "`snapshot'`fast'" != "" error 198
        c_local mode append
        c_local native `"`macval(lhs)', `macval(options)'"'
        exit
    }
    if "`snapshot'" != "" & "`fast'" != "" {
        di as error "options snapshot and fast may not be combined"
        exit 198
    }
    c_local mode `snapshot'`fast'
end

* Undo a failed or interrupted append (called under nobreak): drop the added
* observations and variables, recast the master's variables back and put
* back their formats and characteristics, then the value labels, _dta
* characteristics, sort marker and c(changed) (_ctools_undo).
program define _cappend_rollback
    version 14.1
    if "$CTOOLS_u_cappend_active" == "" {
        capture mata: rmexternal("__cappend_undo")
        capture mata: rmexternal("__cappend_order")
        macro drop CTOOLS_u_cappend_*
        exit
    }
    local N0 = $CTOOLS_u_cappend_N
    local k0 = $CTOOLS_u_cappend_k
    if _N > `N0' quietly drop in `=`N0'+1'/l
    mata: _cappend_undo_reorder()
    if c(k) > `k0' {
        mata: st_local("added", invtokens(st_varname((`k0'+1)..st_nvar())))
        drop `added'
    }
    mata: _cappend_undo_restore()
    _ctools_undo rollback CTOOLS_u_cappend_
end

* What one call leaves behind: the undo record, the template and the
* plugin's scalars.
program define _cappend_drop
    version 14.1
    macro drop CTOOLS_u_cappend_*
    if `"$CTOOLS_cappend_tpl"' != "" capture erase `"$CTOOLS_cappend_tpl"'
    global CTOOLS_cappend_tpl
    mata: _cappend_cleanup()
end

program define _cappend_impl
    version 14.1
    gettoken rhold 0 : 0
    gettoken mode 0 : 0
    * the exact undo, unless the dataset is preserved (snapshot) or nothing
    * is to be undone (fast)
    local undo = "`mode'" == ""
    * append's own options, with the abbreviations append accepts; the rest
    * goes to append, which rejects what it does not know
    syntax [anything(everything)] [, GENerate(name) KEEP(passthru) NOLabel NONOTEs ///
        FORCE Verbose THReads(integer 0) SNAPshot FAST *]
    * plainopts: no option but nolabel, nonotes and force, which then
    * change nothing about the variables append keeps (all of them)
    local plainopts = `"`keep'`options'"' == ""
    local options `"`keep' `nolabel' `nonotes' `force' `options'"'
    local timing = "`verbose'" != ""
    if `timing' quietly _ctools_clock __ct_start
    if `threads' < 0 {
        di as error "threads() may not be negative"
        exit 198
    }

    * append's checks and messages
    gettoken using filenames : anything
    if (`"`using'"' != "using") {
        di as err "using required"
        exit 100
    }
    if (`"`filenames'"' == "") {
        di as err "invalid file specification"
        exit 198
    }
    local nfiles 0
    foreach filename of local filenames {
        capture quietly describe using `"`filename'"'
        if (_rc) {
            di as err `"file `filename' not found"'
            exit 601
        }
        local ++nfiles
        local fN`nfiles' = r(N)
        local fk`nfiles' = r(k)
    }
    _return hold `rhold'

    local hasgen = "`generate'" != ""
    local allnative 0
    if `hasgen' {
        confirm new var `generate'
        local value_label 0
        * (a Stata without this function: its own append, with its rules)
        capture mata: st_local("value_label", ///
            __import_check_value_label_name("_append", "__append"))
        if _rc local allnative 1
    }
    * the plugin interface numbers at most 2,147,483,647 observations
    if _N > 2147483647 local allnative 1
    * (CTOOLS_cappend_route: validation hook, the route each file must
    * take: plugin, with or without the template, template, same (without
    * it) or native; any or one of these also keeps small files on the
    * plugin, unless it starts with auto:, as in auto:native)
    local rhook `"$CTOOLS_cappend_route"'
    local smallrule = `"`rhook'"' == "" | substr(`"`rhook'"', 1, 5) == "auto:"
    if substr(`"`rhook'"', 1, 5) == "auto:" local rhook = substr(`"`rhook'"', 6, .)
    if `allnative' & !inlist(`"`rhook'"', "", "any", "native") {
        di as error "cappend: every file would take the native route"
        exit 9
    }
    if `allnative' {
        local opts `"`options'"'
        if `hasgen' local opts `"`opts' generate(`generate')"'
        if `timing' quietly _ctools_clock __ct_native0
        if `undo' _ctools_undo record CTOOLS_u_cappend_
        if `undo' mata: _cappend_undo_vars(`=c(k)', "", 1)
        version `=_caller()': append `anything', `opts'
        if `timing' {
            quietly _ctools_clock __ct_end
            _ctools_timing cappend, stata("Setup" `=`__ct_native0' - `__ct_start'' ///
                "Stata's append" `=`__ct_end' - `__ct_native0'') ///
                wall(`=`__ct_end' - `__ct_start'') info("Route" "append")
        }
        exit
    }

    * Before the first change: what the undo needs (option fast: nothing)
    local k0 = c(k)
    if `undo' {
        _ctools_undo record CTOOLS_u_cappend_
        mata: _cappend_undo_order()
    }
    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    local threadopt
    if `threads' local threadopt threads(`threads')
    if `hasgen' {
        * append's gen byte `generate' = 0: the variable is made without
        * filling it (generate evaluates 0 for each observation, about 4 ns
        * each) and the plugin writes the zeros; gen itself where Stata
        * cannot add it, for append's error
        mata: st_local("grc", strofreal(_st_addvar("byte", st_local("generate"), 1)))
        if `grc' < 0 gen byte `generate' = 0
        else if _N > 0 plugin call ctools_plugin `generate', "cappend `threadopt' zero"
        label variable `generate' "Dataset source"
        label define `value_label' 0 "Master"
        label values `generate' `value_label'
    }
    if "$CTOOLS_cappend_fault" == "gen" exit 1
    local fault
    if "$CTOOLS_cappend_fault" == "store" local fault fault=1

    tempfile tpl
    global CTOOLS_cappend_tpl `"`tpl'"'
    local __cappend_home : environment HOME
    if c(os) == "Windows" local __cappend_home : environment USERPROFILE
    foreach t in plan widen schema setobs fill native {
        local t_`t' 0
    }
    local c_widen 0
    local c_plan 0
    local c_fill 0
    local c_read 0
    local nplugin 0
    local appended 0
    local nnative 0
    local nsame 0
    local ncells 0
    local nthreads
    local openmp
    local gendropped 0
    local nowrite_stale 1
    * Files that change no variable wait, to be set obs and filled together
    * in one plugin call while the next ones hold the same variables (pend
    * of them, of pend_total observations); a pass after the last file
    * fills the last of them
    local pend 0
    local pend_total 0
    local last_batch 0
    local pend_names
    local pend_nobs
    local pend_gens
    forvalues i = 1/`=`nfiles' + 1' {
        local last = `i' > `nfiles'
        local route native
        local same 0
        local __cappend_names
        local __cappend_path
        local fastw 0
        local strlfree 0
        local NN = _N + `pend_total'
        if !`last' {
            local filename : word `i' of `filenames'
            * (the plugin opens it as append does: .dta added to a name without
            * an extension, a leading ~ as the home directory, URLs to append)
            local __cappend_path `"`filename'"'
            * append's first file into an empty dataset (no variables, no
            * observations) loads it as use does, with the value labels in
            * another order than append of the template would leave them
            if c(k) == 0 & `NN' == 0 local __cappend_path
            if `gendropped' local __cappend_path
            * Small files (fewer than 80,000 values). A file that changes no
            * variable goes to the plugin (its plan, set obs and fill cost
            * less than append's pass), except onto fewer than 10,000
            * observations below 20,000 values, where the plan is left out;
            * one that needs the template's append (a second pass over the
            * data) goes to append, unless variables widen and the plugin
            * copies them (append widens at about 70 ns an observation).
            * Ten files of 20 variables, ms through append, cappend and the
            * plugin route: 1,000 observations without the template onto
            * 3,000, 1.9, 2.9 and 2.8; onto 100,000, 3.5, 3.1 and 3.0; 100
            * onto 300,000, 5.4, 2.4 and 2.3; 2,000 with a note onto
            * 100,000, 4.9, 6.9 and 7.8; 4,000, 7.4, 8.1 and 7.7 (workload
            * cappend_thresholds in benchmarks/diagnostics.do). (The
            * validation hook
            * $CTOOLS_cappend_route keeps small files on the plugin, unless
            * it starts with auto:.)
            local small = `fN`i'' * `fk`i'' < 80000 & `smallrule'
            if `small' & `NN' < 10000 & `fN`i'' * `fk`i'' < 20000 local __cappend_path
            if `"`__cappend_path'"' != "" {
                * (append itself can add strL variables; the template cannot)
                if `nowrite_stale' {
                    mata: _cappend_nowrite()
                    local nwlen : length local __cappend_nowrite
                    local nowrite_stale 0
                }
                local sizes n0=`NN' nobs=`fN`i'' nvars=`fk`i'' nwlen=`nwlen'
                if `timing' quietly _ctools_clock __ct_0
                plugin call ctools_plugin, "cappend `threadopt' plan `sizes'"
                if `timing' local c_plan = `c_plan' + scalar(_cappend_time_plan)
                local route `cappend_route'
                * (a file the plugin could read has no strL: append of it
                * adds none)
                local strlfree = "`route'" == "plugin"
                local __cappend_names `"`cappend_names'"'
                local nu = `cappend_N'
                * A file whose variables are all in memory already, as wide, that
                * has no notes or characteristics and whose value labels the
                * master defines already (or nolabel) changes nothing but the
                * observations: the template's append, a pass over the whole
                * dataset, is left out (the sort marker it would drop goes at
                * the end, and its "already defined" messages are shown here)
                * (and the variables append would widen, and whether the plugin
                * copies them: see below)
                if "`route'" == "plugin" & `plainopts' {
                    mata: _cappend_check(st_local("cappend_names"), st_local("cappend_types"), ///
                        st_local("cappend_tnames"), st_local("cappend_vlabs"), "`nolabel'" != "")
                    if `nu' == 0 | "`cappend_meta'" != "0" local same 0
                }
                if "`route'" == "plugin" & !`same' & `plainopts' & `NN' > 0 {
                    local nw : word count `__cappend_wv'
                    local ntail 0
                    if `nw' > 0 {
                        mata: _cappend_tail(st_local("__cappend_wv"), st_local("__cappend_wt"))
                        local ntail : word count `__cappend_tail'
                    }
                    local fastw = `ntail' > 0 & `ntail' <= 16 * `nw' & ///
                        c(k) + `__cappend_nnew' + `ntail' <= c(maxvar)
                }
                if `small' & "`route'" == "plugin" & !`same' & !`fastw' local route native
                * The template identifies kept variables by a characteristic.
                * append retains existing master characteristics in preference
                * to incoming ones, including those of variables keep() omits.
                if "`route'" == "plugin" & !`same' {
                    mata: _cappend_collision(st_local("__cappend_names"))
                    if `collision' {
                        local route native
                        local fastw 0
                    }
                }
                * the template, unless the file changes no variable; one that
                * cannot be written leaves the file to append
                if "`route'" == "plugin" & !`same' {
                    local __cappend_tpl `"`tpl'"'
                    plugin call ctools_plugin, "cappend `threadopt' template `sizes'"
                    if `timing' local c_plan = `c_plan' + scalar(_cappend_time_plan)
                    if "`cappend_route'" != "plugin" {
                        local route native
                        local fastw 0
                    }
                }
                if `timing' {
                    quietly _ctools_clock __ct_1
                    local t_plan = `t_plan' + `__ct_1' - `__ct_0'
                }
            }
            local how = cond(`same', "same", cond("`route'" == "plugin", "template", "native"))
            if !inlist(`"`rhook'"', "", "any", "`how'") & ///
                !(`"`rhook'"' == "plugin" & "`route'" == "plugin") {
                di as error "cappend: file `i' would take the `how' route"
                exit 9
            }
        }
        * the files waiting go in before this one, unless it waits with them
        if `pend' & (!`same' | `"`__cappend_names'"' != `"`pend_names'"') {
            if `timing' quietly _ctools_clock __ct_1
            quietly set obs `=_N + `pend_total''
            if "$CTOOLS_cappend_fault" == "setobs" exit 1
            local glast 0
            if `hasgen' {
                * replace would widen the marker for these numbers
                local glast : word `pend' of `pend_gens'
                local gt : type `generate'
                if `glast' > 100 & "`gt'" == "byte" quietly recast int `generate'
                if `glast' > 32740 & inlist("`gt'", "byte", "int") quietly recast long `generate'
            }
            if `timing' {
                quietly _ctools_clock __ct_2
                local t_setobs = `t_setobs' + `__ct_2' - `__ct_1'
            }
            * every variable of the files, but the generate() marker
            local __cappend_vars `pend_names'
            local __cappend_cols all
            if `hasgen' & `: list generate in pend_names' {
                local __cappend_vars
                local __cappend_cols
                local j 0
                foreach v of local pend_names {
                    local ++j
                    if "`v'" == "`generate'" continue
                    local __cappend_vars `__cappend_vars' `v'
                    local __cappend_cols `__cappend_cols' `j'
                }
            }
            local obs1 = _N - `pend_total' + 1
            if `pend' == 1 {
                local __cappend_path `"`pendf1'"'
                plugin call ctools_plugin `__cappend_vars' `generate', ///
                    "cappend `threadopt' fill obs1=`obs1' nobs=`pend_total' gen=`glast' `fault'"
            }
            else {
                forvalues k = 1/`pend' {
                    local __cappend_path`k' `"`pendf`k''"'
                }
                local __cappend_nobs `pend_nobs'
                local __cappend_gens `pend_gens'
                plugin call ctools_plugin `__cappend_vars' `generate', ///
                    "cappend `threadopt' fill obs1=`obs1' nobs=`pend_total' gen=`hasgen' nfiles=`pend' `fault'"
            }
            if `timing' {
                quietly _ctools_clock __ct_3
                local t_fill = `t_fill' + `__ct_3' - `__ct_2'
                local c_fill = `c_fill' + scalar(_cappend_time_fill) + scalar(_cappend_time_setup)
                local c_read = `c_read' + scalar(_cappend_time_read)
                local nthreads = scalar(_cappend_threads_max)
                local openmp = scalar(_cappend_openmp_enabled)
            }
            local ncells = `ncells' + `pend_total' * (`: word count `__cappend_vars'' + `hasgen')
            local last_batch `pend'
            local pend 0
            local pend_total 0
            local pend_names
            local pend_nobs
            local pend_gens
            if !`last' local __cappend_path `"`filename'"'
        }
        if `last' continue
        local n_before = _N
        if `same' {
            if "$CTOOLS_cappend_fault" == "schema" exit 1
            if "`nolabel'" == "" {
                * what append of the file says of its value labels
                foreach l of local cappend_vlabs {
                    di as txt "(label `l' already defined)"
                }
            }
            local appended 1
            local ++pend
            local pendf`pend' `"`filename'"'
            local pend_total = `pend_total' + `nu'
            local pend_names `"`__cappend_names'"'
            local pend_nobs `pend_nobs' `nu'
            local pend_gens `pend_gens' `i'
            local ++nsame
            local ++nplugin
            if `hasgen' label define `value_label' `i' "Appended dataset `i'", add
            continue
        }
        * what append of this file can change in the master's variables
        if `undo' {
            mata: _cappend_undo_vars(`k0', st_local("__cappend_names"), ///
                st_local("__cappend_names") == "")
        }
        if `timing' quietly _ctools_clock __ct_0
        * Variables append would widen. Stata converts one value at a time,
        * a pass over the dataset for each variable: at 1M observations of
        * 20 variables about 0.07 s for each number and 0.12 s for each
        * string. Instead every variable from the first one to widen to the
        * last (the tail) is copied by the plugin into new variables of the
        * new types, made at the end without filling them, and the tail is
        * dropped: the copies are already in its order. (Moving the wider
        * variables into place with order cost 0.03 to 0.18 s.) Done when
        * the tail has at most 16 variables for each one that widens, no
        * strL or alias in it, and where append of the template then cannot
        * fail and prints its messages in the same order: no keep(), no
        * string/numeric mismatch. Else the template's append widens them.
        * At 1M observations of 20 variables, 1, 3 and 9 widened variables
        * took 0.035, 0.048 and 0.049 s with cappend and 0.14, 0.18 and 0.28
        * s with append (workload cappend_thresholds in
        * benchmarks/diagnostics.do).
        if `fastw' {
            local tmps
            forvalues j = 1/`ntail' {
                tempvar w`j'
                local tmps `tmps' `w`j''
            }
            mata: (void) st_addvar(tokens(st_local("__cappend_tailt")), ///
                tokens(st_local("tmps")), 1)
            plugin call ctools_plugin `__cappend_tail' `tmps', ///
                "cappend `threadopt' copy n=`ntail'"
            if `timing' local c_widen = `c_widen' + scalar(_cappend_time_widen)
            nobreak mata: _cappend_rebuild(st_local("__cappend_tail"), st_local("tmps"), ///
                st_local("__cappend_wv"))
            if "$CTOOLS_cappend_fault" == "widen" exit 1
            * append's messages, in the file's order
            forvalues j = 1/`nw' {
                local v : word `j' of `__cappend_wv'
                local t : word `j' of `__cappend_wt'
                local o : word `j' of `__cappend_wo'
                di as txt "(variable `v' was `o', now `t' to accommodate using data's values)"
            }
            if `timing' {
                quietly _ctools_clock __ct_w
                local t_widen = `t_widen' + `__ct_w' - `__ct_0'
                local __ct_0 `__ct_w'
            }
        }
        * append of the template makes every change but the observations
        local arc 0
        if "`route'" == "plugin" {
            capture noisily version 11: _append using `"`tpl'"', `options'
            local arc = _rc
        }
        else {
            capture noisily version 11: _append using `"`filename'"', `options'
            local arc = _rc
        }
        if `arc' == 1 exit 1
        if `arc' & `hasgen' {
            * as append: after an error of append with generate(), the
            * files' observations and the marker go, and append exits with
            * the return code of its last capture. Inside its loop an exit 0
            * ends only the iteration: append goes on with the next file,
            * which then goes to append itself (its replace of the dropped
            * marker fails with r(111), as does dropping it again after
            * another error).
            capture quietly drop if `generate' > 0
            capture quietly drop `generate'
            local drc = _rc
            local gendropped 1
            if `drc' exit `drc'
            continue
        }
        if `arc' exit `arc'
        local appended 1
        if "`route'" == "plugin" {
            if `timing' {
                quietly _ctools_clock __ct_1
                local t_schema = `t_schema' + `__ct_1' - `__ct_0'
            }
            if "$CTOOLS_cappend_fault" == "schema" exit 1
            * Validation hook: a completed multi-file write preceded this template.
            if "$CTOOLS_cappend_fault" == "batch_schema" & `last_batch' == 2 exit 1
            mata: _cappend_kept(st_local("__cappend_names"), st_local("generate"))
            if `nu' > 0 {
                quietly set obs `=`n_before' + `nu''
                if "$CTOOLS_cappend_fault" == "setobs" exit 1
                if `hasgen' {
                    * replace would widen the marker for these numbers
                    local gt : type `generate'
                    if `i' > 100 & "`gt'" == "byte" quietly recast int `generate'
                    if `i' > 32740 & inlist("`gt'", "byte", "int") quietly recast long `generate'
                }
                if `timing' {
                    quietly _ctools_clock __ct_2
                    local t_setobs = `t_setobs' + `__ct_2' - `__ct_1'
                }
                local gen = cond(`hasgen', `i', 0)
                plugin call ctools_plugin `__cappend_vars' `generate', ///
                    "cappend `threadopt' fill obs1=`=`n_before' + 1' nobs=`nu' gen=`gen' `fault'"
                if `timing' {
                    quietly _ctools_clock __ct_3
                    local t_fill = `t_fill' + `__ct_3' - `__ct_2'
                    local c_fill = `c_fill' + scalar(_cappend_time_fill) + scalar(_cappend_time_setup)
                    local c_read = `c_read' + scalar(_cappend_time_read)
                    local nthreads = scalar(_cappend_threads_max)
                    local openmp = scalar(_cappend_openmp_enabled)
                }
                local ncells = `ncells' + `nu' * (`: word count `__cappend_vars'' + `hasgen')
            }
            else if `hasgen' {
                * as append: replace in an empty range fails
                quietly replace `generate' = `i' in `=`n_before' + 1'/L
            }
            local ++nplugin
        }
        else {
            if "$CTOOLS_cappend_fault" == "native" exit 1
            if `hasgen' quietly replace `generate' = `i' in `=`n_before' + 1'/L
            if `timing' {
                quietly _ctools_clock __ct_1
                local t_native = `t_native' + `__ct_1' - `__ct_0'
            }
            local ++nnative
            if !`strlfree' local nowrite_stale 1
        }
        if `hasgen' label define `value_label' `i' "Appended dataset `i'", add
    }
    * append leaves no sort marker, unless no file was appended (generate()
    * after an error), and c(changed) set
    if `appended' & "`: sortedby'" != "" _ctools_unsort
    mata: st_updata(1)
    if "$CTOOLS_cappend_fault" == "post" exit 1
    if `timing' {
        quietly _ctools_clock __ct_end
        local ctotal = `c_plan' + `c_widen' + `c_fill'
        local crows `""Read headers, templates" `c_plan' "Copy widened variables" `c_widen'"'
        local crows `"`crows' "Read and write rows" `c_fill'"'
        local crows `"`crows' "  of which file reads" `c_read'"'
        local over = `t_plan' + `t_fill' + `c_widen' - `ctotal'
        local srows `""Setup and checks" `=`__ct_end' - `__ct_start' - `t_plan' - `t_widen' - `t_schema' - `t_setobs' - `t_fill' - `t_native''"'
        local srows `"`srows' "Widen variables" `=`t_widen' - `c_widen''"'
        local srows `"`srows' "Append templates" `t_schema' "Set obs" `t_setobs'"'
        if `nnative' local srows `"`srows' "Stata's append" `t_native'"'
        local srows `"`srows' "Plugin call overhead" `over'"'
        local info `""Files" "`nfiles'" "Through the plugin" "`nplugin'""'
        if `nnative' local info `"`info' "Through append" "`nnative'""'
        if `nsame' local info `"`info' "Without template" "`nsame'""'
        local info `"`info' "Values written" "`ncells'""'
        _ctools_timing cappend, c(`crows') ctotal(`ctotal') stata(`srows') ///
            wall(`=`__ct_end' - `__ct_start'') info(`info') threads(`nthreads') ///
            openmp(`openmp')
    }
end

* ctools-helpers:begin (generated by scripts/sync_release.py from src/ado; edit those files)
* Private monotonic timestamp in seconds; no public Stata timer IDs.
program define _ctools_clock
    version 14.1
    args target
    tempname held
    _return hold `held'
    capture noisily {
        * Once registered, this plugin stays loaded for the Stata session.
        * Resolve its path and check its protocol only on first use (or
        * after discard), rather than searching the ado-path at every lap.
        capture plugin call ctools_clock_plugin, "clock"
        if _rc {
            _ctools_load
            capture program ctools_clock_plugin, plugin using("`__ctools_plugin'")
            if _rc != 0 & _rc != 110 exit _rc
            plugin call ctools_clock_plugin, "clock"
        }
    }
    local rc = _rc
    _return restore `held'
    if `rc' exit `rc'
    c_local `target' `ctools_clock_value'
end

* Shared plugin loader and identity contract
program define _ctools_load
    version 14.1
    * Not rclass, and findfile's r() is undone, so the caller's r() survives;
    * identity comes back through c_local.
    local __os = c(os)
    local __machine = c(machine_type)
    local __is_mac = 0
    if "`__os'" == "MacOSX" {
        local __is_mac = 1
    }
    else if strpos(lower("`__machine'"), "mac") > 0 {
        local __is_mac = 1
    }

    local __plugin = ""
    if "`__os'" == "Windows" {
        local __plugin "ctools_windows.plugin"
    }
    else if `__is_mac' {
        local __is_arm = 0
        if strpos(lower("`__machine'"), "apple") > 0 | strpos(lower("`__machine'"), "arm") > 0 | strpos(lower("`__machine'"), "silicon") > 0 {
            local __is_arm = 1
        }
        if `__is_arm' == 0 & !strpos(lower("`__machine'"), "intel") & !strpos(lower("`__machine'"), "x86") {
            tempfile __archfile
            quietly shell uname -m > "`__archfile'" 2>&1
            tempname __fh
            file open `__fh' using "`__archfile'", read text
            file read `__fh' __archline
            file close `__fh'
            capture erase "`__archfile'"
            if strpos("`__archline'", "arm64") > 0 {
                local __is_arm = 1
            }
        }
        if `__is_arm' {
            local __plugin "ctools_mac_arm.plugin"
        }
        else {
            local __plugin "ctools_mac_x86.plugin"
        }
    }
    else if "`__os'" == "Unix" {
        local __plugin "ctools_linux.plugin"
    }
    else {
        local __plugin "ctools.plugin"
    }

    * The ado/plugin argument protocol, stamped from config/release.json.
    local __ado_protocol "12"
    local __reinstall `"net install ctools, from("https://raw.githubusercontent.com/mdroste/stata-ctools/main/build") replace"'

    tempname __rhold
    _return hold `__rhold'
    capture findfile `__plugin'
    local __found = (_rc == 0)
    local __path `"`r(fn)'"'
    _return restore `__rhold'
    local __wanted "`__plugin'"
    if !`__found' & "`__plugin'" != "ctools.plugin" local __plugin "ctools.plugin"
    capture program ctools_plugin, plugin using("`__plugin'")
    local __load_rc = _rc
    if `__load_rc' != 0 & `__load_rc' != 110 {
        di as error "ctools: could not load the plugin `__plugin'"
        di as error `"  Stata reports c(os) "`__os'" and c(machine_type) "`__machine'"; ctools selected `__wanted'."'
        if `__found' di as error `"  The plugin file is `__path'."'
        else di as error "  `__wanted' was not found on the ado-path; reinstall ctools."
        di as error "  Stata's plugin loader reported:"
        capture noisily program ctools_plugin, plugin using("`__plugin'")
        if "`__os'" == "Unix" & !`__is_mac' {
            di as error "  The distribution Linux plugin needs x86-64 and glibc 2.17 or later; OpenMP is linked statically."
            di as error "  Run ldd -r on the plugin to inspect missing libraries or symbols."
        }
        else if `__is_mac' {
            di as error "  On macOS, check that the plugin is the notarized ctools release and is not quarantined."
        }
        di as error "  See https://github.com/mdroste/stata-ctools/blob/main/docs/INSTALLATION.md#troubleshooting"
        exit `__load_rc'
    }
    local ctools_plugin_hdfe_screen
    local ctools_plugin_hdfe_markout
    local ctools_plugin_hdfe_fvlevels
    capture plugin call ctools_plugin, "version"
    local __id_rc = _rc
    if `__id_rc' | "`ctools_plugin_protocol'" != "`__ado_protocol'" {
        local __has = cond("`ctools_plugin_protocol'" == "", "none", "`ctools_plugin_protocol'")
        di as error "ctools: the plugin `__plugin' does not match the installed ado files."
        local __ident = cond("`ctools_plugin_version'" == "", "", " (plugin version `ctools_plugin_version', revision `ctools_plugin_revision')")
        di as error "  The ado files need plugin protocol `__ado_protocol'; the loaded plugin reports `__has'`__ident'."
        di as error "  Reinstall ctools so its ado files and plugins come from the same release:"
        di as error `"    `__reinstall'"'
        di as error "  Then restart Stata, because a plugin stays loaded until Stata exits."
        exit 9
    }
    * Stata keeps a loaded plugin until it exits: ctools, update checks this
    * (Windows cannot replace a loaded plugin file)
    global CTOOLS_PLUGIN_LOADED 1
    c_local __ctools_plugin "`__plugin'"
    c_local __ctools_plugin_version "`ctools_plugin_version'"
    c_local __ctools_plugin_revision "`ctools_plugin_revision'"
    c_local __ctools_plugin_protocol "`ctools_plugin_protocol'"
    c_local __ctools_plugin_hdfe_screen = ("`ctools_plugin_hdfe_screen'" == "1")
    c_local __ctools_plugin_hdfe_markout = ("`ctools_plugin_hdfe_markout'" == "1")
    c_local __ctools_plugin_hdfe_fvlevels = ("`ctools_plugin_hdfe_fvlevels'" == "1")
    capture confirm number 0
end

* ctools: the timing breakdown that verbose displays
* _ctools_timing <title> [, C(rows) CTOTal(#) STata(rows) WALL(#) INFO(rows)
*     THReads(#) OPENmp(#)]
* draws the layout every ctools command uses for verbose:
*
*     -------------------------------------------------------
*     <title> timing breakdown:
*     -------------------------------------------------------
*       C plugin internals:
*         Data load:                0.0012 sec
*       -----------------------------------------------------
*         C plugin total:           0.0012 sec
*
*       Stata overhead:
*         Pre-plugin setup:         0.0010 sec
*       -----------------------------------------------------
*         Stata overhead total:     0.0010 sec
*     -------------------------------------------------------
*         Wall clock total:         0.0022 sec
*     -------------------------------------------------------
*
*       Observations:             2000
*
*       Thread diagnostics:
*         OpenMP enabled:                1
*         Max threads available:        16
*     -------------------------------------------------------
*
* c() and stata() hold "label" seconds pairs; each seconds is one number
* (empty or missing shows as 0), optionally followed by a note in
* parentheses shown after it, as in "IRLS loop" 0.31 "(5 iterations)". A
* label that starts with spaces is part of the row above it: it is indented
* by those spaces and left out of the section total. ctotal() defaults to the sum of the C rows and wall() to the
* two totals; give them when the rows do not add up to the measured total.
* The C section is shown when c() or ctotal() is given, the Stata section
* when stata() is. info() holds "label" "value" pairs shown below the totals,
* and threads() (with openmp()) adds the thread diagnostics. Display only:
* r(), s() and e() are left alone.
program define _ctools_timing
    version 14.1
    syntax anything(name=title) [, C(string asis) CTOTal(string) STata(string asis) ///
        WALL(string) INFO(string asis) THReads(string) OPENmp(string)]
    local csum 0
    local ssum 0
    di as text ""
    di as text "{hline 55}"
    di as text `"`title' timing breakdown:"'
    di as text "{hline 55}"
    local hasc = `"`c'"' != "" | "`ctotal'" != ""
    if `hasc' {
        di as text "  C plugin internals:"
        _ctools_timing_rows csum `c'
        if "`ctotal'" == "" local ctotal `csum'
        di as text "  {hline 53}"
        _ctools_timing_rows csum "C plugin total" `ctotal'
    }
    if `"`stata'"' != "" {
        if `hasc' di as text ""
        di as text "  Stata overhead:"
        _ctools_timing_rows ssum `stata'
        di as text "  {hline 53}"
        _ctools_timing_rows ssum "Stata overhead total" `ssum'
    }
    if "`wall'" == "" local wall = `csum' + `ssum'
    di as text "{hline 55}"
    _ctools_timing_rows wall "Wall clock total" `wall'
    di as text "{hline 55}"
    if `"`info'"' != "" {
        di as text ""
        while `"`info'"' != "" {
            gettoken label info : info
            gettoken value info : info
            di as text `"  `label':"' _col(29) as result `"`value'"'
        }
    }
    if "`threads'" != "" {
        di as text ""
        di as text "  Thread diagnostics:"
        if "`openmp'" != "" di as text "    OpenMP enabled:" _col(29) as result %8.0f `openmp'
        di as text "    Max threads available:" _col(29) as result %8.0f `threads'
        di as text "{hline 55}"
    }
end

* _ctools_timing_rows <total> ["label" seconds ["(note)"] ...] shows the rows
* of one section and puts the sum of its top-level seconds in the caller's
* <total>.
program define _ctools_timing_rows
    version 14.1
    gettoken total 0 : 0
    local sum 0
    while `"`0'"' != "" {
        gettoken label 0 : 0
        gettoken value 0 : 0
        if "`value'" == "" | "`value'" == "." local value 0
        local note
        gettoken next rest : 0
        if substr(`"`next'"', 1, 1) == "(" {
            local note `"  `next'"'
            local 0 `"`rest'"'
        }
        local name = strltrim(`"`label'"')
        local indent = strlen(`"`label'"') - strlen(`"`name'"')
        if !`indent' local sum = `sum' + `value'
        di as text _col(`=5 + `indent'') `"`name':"' _col(29) as result %8.4f `value' ///
            " sec" as text `"`note'"'
    }
    c_local `total' `sum'
end

* Exact undo of a ctools wrapper's changes without a dataset snapshot.
* The wrappers that use it only add observations and variables at the end of
* the dataset, add value labels and _dta characteristics or notes, change
* variable labels they name, and lose the sort marker; the plugin restores any
* values it overwrote first. The record lives in globals named <prefix>*.
*
*   _ctools_undo record <prefix>
*       before the first change: _N, c(k), the sort marker, c(changed), the
*       value-label names and the _dta characteristics (notes included)
*   _ctools_undo varlabels <prefix> <varlist>
*       add the variable labels of varlist to the record
*   _ctools_undo rollback <prefix>
*       drop what was added and put the recorded state back (call under
*       nobreak, after the plugin has restored overwritten values)
*   _ctools_undo clear <prefix>
*       drop the record after success
program define _ctools_undo
    version 14.1
    gettoken sub 0 : 0
    gettoken p 0 : 0
    if "`sub'" == "record" _ctools_undo_record `p'
    else if "`sub'" == "varlabels" _ctools_undo_varlabels `p' `0'
    else if "`sub'" == "rollback" _ctools_undo_rollback `p'
    else if "`sub'" == "clear" macro drop `p'*
    else exit 198
end

program define _ctools_undo_record
    args p
    macro drop `p'*
    global `p'N = _N
    global `p'k = c(k)
    global `p'sortedby : sortedby
    global `p'changed = c(changed)
    tempname caller_r
    _return hold `caller_r'
    quietly label dir
    global `p'labels `r(names)'
    _return restore `caller_r'
    local names : char _dta[]
    global `p'dn `names'
    local i = 0
    foreach c of local names {
        local ++i
        mata: st_global("`p'd`i'", st_global("_dta[`c']"))
    }
    global `p'nl = 0
    global `p'active 1
end

program define _ctools_undo_varlabels
    gettoken p 0 : 0
    if "${`p'active}" == "" exit
    local i = ${`p'nl}
    foreach v of local 0 {
        local ++i
        global `p'lv`i' `v'
        mata: st_global("`p'll`i'", st_varlabel("`v'"))
    }
    global `p'nl = `i'
end

program define _ctools_undo_rollback
    args p
    if "${`p'active}" == "" {
        macro drop `p'*
        exit
    }
    local N0 = ${`p'N}
    local k0 = ${`p'k}
    if _N > `N0' quietly drop in `=`N0'+1'/l
    if c(k) > `k0' {
        mata: st_local("added", invtokens(st_varname((`k0'+1)..st_nvar())))
        drop `added'
    }
    quietly label dir
    local now `r(names)'
    local before ${`p'labels}
    local added : list now - before
    if "`added'" != "" label drop `added'
    local now : char _dta[]
    local old ${`p'dn}
    foreach c of local now {
        if !`: list c in old' char _dta[`c']
    }
    local i = 0
    foreach c of local old {
        local ++i
        mata: st_global("_dta[`c']", st_global("`p'd`i'"))
    }
    forvalues i = 1/${`p'nl} {
        mata: st_varlabel(st_global("`p'lv`i'"), st_global("`p'll`i'"))
    }
    local sortedby ${`p'sortedby}
    if "`: sortedby'" != "`sortedby'" {
        * The observations are back in their order: a stable sort only sets
        * the marker again
        if "`sortedby'" != "" sort `sortedby', stable
        else _ctools_unsort
    }
    mata: st_updata(${`p'changed})
    macro drop `p'*
end

* Clear a sort marker without changing values, order or the dirty flag.
program define _ctools_unsort
    version 14.1
    local marked : sortedby
    if "`marked'" == "" exit
    local changed = c(changed)
    local v : word 1 of `marked'
    local alias 0
    if c(stata_version) >= 18 mata: st_local("alias", strofreal(st_isalias(st_local("v"))))
    nobreak {
        if `alias' | !_N | "`: type `v''" == "strL" {
            * Aliases are read-only. A stable sort on a constant preserves
            * every position. Dropping its only key removes the marker.
            tempvar constant
            quietly generate byte `constant' = 0
            sort `constant', stable
            drop `constant'
        }
        else {
            * For writable, fixed-width keys avoid allocating a column.
            * Stata notices replace, while a plugin or Mata store is silent.
            tempname held
            capture confirm string variable `v'
            if _rc {
                mata: `held' = st_data(1, "`v'")
                quietly replace `v' = cond(`v' == 0, 1, 0) in 1
                mata: st_store(1, "`v'", `held')
            }
            else {
                mata: `held' = st_sdata(1, "`v'")
                quietly replace `v' = cond(`v' == "", "x", "") in 1
                mata: st_sstore(1, "`v'", `held')
            }
            mata: mata drop `held'
        }
        mata: st_updata(`changed')
    }
end
* ctools-helpers:end
