*! version 1.7.2 20261230 github.com/mdroste/stata-ctools
*! C-accelerated joinby: all pairwise combinations within groups (ctools)
*! original: Stata's joinby (joinby.ado 2.1.0, December 22, 2022)
*! original: see help cjoinby for details

* Mata helpers: what the plugin cannot reach through Stata's plugin
* interface (variable creation, labels, formats, characteristics, notes and
* strL values). The observations themselves are joined in the plugin.
capture mata: mata drop _cjoinby_meta_collect()
capture mata: mata drop _cjoinby_meta_apply()
capture mata: mata drop _cjoinby_notes_append()
capture mata: mata drop _cjoinby_addvars()
capture mata: mata drop _cjoinby_undo_record()
capture mata: mata drop _cjoinby_undo_restore()
capture mata: mata drop _cjoinby_aliases()
capture mata: mata drop _cjoinby_strl_hold()
capture mata: mata drop _cjoinby_strl_fill()
capture mata: mata drop _cjoinby_strl_update()
capture mata: mata drop _cjoinby_drop_externals()
capture mata: mata drop _cjoinby_wider()
capture mata: mata drop _cjoinby_first()
capture mata: mata drop _cjoinby_types()
capture mata: mata drop _cjoinby_classify()
capture mata: mata drop _cjoinby_promotions()
capture mata: mata drop _cjoinby_plugin_vars()
capture mata: mata drop _cjoinby_positions()
capture mata: mata drop _cjoinby_strw()
mata:
/* The storage type that holds both a master and a using variable of the same
   generic type, as merge chooses it */
string scalar _cjoinby_wider(string scalar mt, string scalar ut)
{
    string rowvector ranked
    real scalar mr, ur, rank, j

    if (substr(mt, 1, 3) == "str") {
        if (mt == "strL" | ut == "strL") return("strL")
        return("str" + strofreal(max((strtoreal(substr(mt, 4, .)), strtoreal(substr(ut, 4, .))))))
    }
    ranked = ("byte", "int", "long", "float", "double")
    mr = ur = 0
    for (j = 1; j <= 5; j++) {
        if (ranked[j] == mt) mr = j
        if (ranked[j] == ut) ur = j
    }
    rank = max((mr, ur))
    /* float cannot hold every long */
    if ((mr == 3 & ur == 4) | (mr == 4 & ur == 3)) rank = 5
    return(ranked[rank])
}

/* The first n names of v as a macro list */
string scalar _cjoinby_first(string rowvector v, real scalar n)
{
    return(n ? invtokens(v[|1 \ n|]) : "")
}

/* The storage types of the variables in memory, in local mastertypes */
void _cjoinby_types()
{
    real scalar j
    string rowvector types

    types = J(1, st_nvar(), "")
    for (j = 1; j <= st_nvar(); j++) types[j] = st_vartype(j)
    st_local("mastertypes", invtokens(types))
}

/* Run in the using data. Sorts its variables, other than the keys, into
   locals of the caller:
     newvars, newtypes   the variables the master does not have
     newstrl, paynew     the strL ones among them, and the others (which the
                         plugin writes)
     shared, sharedtargets  the variables both have, of one generic type, and
                         the storage type that holds both
     sharedstrl          the shared ones held as strL on either side
     payshared           under update, the other shared ones (the plugin
                         applies update to them)
     mismatched  the shared ones that are a string in one dataset and a
                 number in the other: only their metadata are used
   A frame alias in the master is in none: merge leaves it alone. */
void _cjoinby_classify(string rowvector keys, string rowvector mastervars,
    string rowvector mastertypes, string rowvector aliasvars, real scalar update)
{
    transmorphic M, K, A
    string rowvector newvars, newtypes, newstrl, paynew, shared, targets, sharedstrl, payshared
    string rowvector mismatched
    string scalar name, ut, mt, target
    real scalar j, k, nnew, nstrl, npay, nshared, nsstrl, nspay, nmis

    M = asarray_create()
    for (j = 1; j <= cols(mastervars); j++) asarray(M, mastervars[j], j)
    K = asarray_create()
    for (j = 1; j <= cols(keys); j++) asarray(K, keys[j], 1)
    A = asarray_create()
    for (j = 1; j <= cols(aliasvars); j++) asarray(A, aliasvars[j], 1)
    k = st_nvar()
    newvars = newtypes = newstrl = paynew = J(1, k, "")
    shared = targets = sharedstrl = payshared = mismatched = J(1, k, "")
    nnew = nstrl = npay = nshared = nsstrl = nspay = nmis = 0
    for (j = 1; j <= k; j++) {
        name = st_varname(j)
        if (asarray_contains(K, name)) continue
        ut = st_vartype(j)
        if (!asarray_contains(M, name)) {
            newvars[++nnew] = name
            newtypes[nnew] = ut
            if (ut == "strL") newstrl[++nstrl] = name
            else paynew[++npay] = name
            continue
        }
        if (asarray_contains(A, name)) continue
        mt = mastertypes[asarray(M, name)]
        if ((substr(mt, 1, 3) == "str") != (substr(ut, 1, 3) == "str")) {
            mismatched[++nmis] = name
            continue
        }
        target = _cjoinby_wider(mt, ut)
        shared[++nshared] = name
        targets[nshared] = target
        if (target == "strL") sharedstrl[++nsstrl] = name
        else if (update) payshared[++nspay] = name
    }
    st_local("newvars", _cjoinby_first(newvars, nnew))
    st_local("newtypes", _cjoinby_first(newtypes, nnew))
    st_local("newstrl", _cjoinby_first(newstrl, nstrl))
    st_local("paynew", _cjoinby_first(paynew, npay))
    st_local("shared", _cjoinby_first(shared, nshared))
    st_local("sharedtargets", _cjoinby_first(targets, nshared))
    st_local("sharedstrl", _cjoinby_first(sharedstrl, nsstrl))
    st_local("payshared", _cjoinby_first(payshared, nspay))
    st_local("mismatched", _cjoinby_first(mismatched, nmis))
}

/* The variables of vars whose storage type differs from its target, in
   locals promote (names) and promoteto (types) */
void _cjoinby_promotions(string rowvector vars, string rowvector targets)
{
    string rowvector names, types
    real scalar j, n

    names = types = J(1, cols(vars), "")
    n = 0
    for (j = 1; j <= cols(vars); j++) {
        if (st_vartype(vars[j]) == targets[j]) continue
        names[++n] = vars[j]
        types[n] = targets[j]
    }
    st_local("promote", _cjoinby_first(names, n))
    st_local("promoteto", _cjoinby_first(types, n))
}

/* The master's variables as the plugin sees them now: in local mvars the
   ones it moves, in local mstrl the strL ones, which it cannot write. Frame
   aliases are in neither: their values follow the link variable. */
void _cjoinby_plugin_vars(string rowvector mastervars, string rowvector aliasvars)
{
    transmorphic A
    string rowvector mvars, mstrl
    real scalar j, nm, ns

    A = asarray_create()
    for (j = 1; j <= cols(aliasvars); j++) asarray(A, aliasvars[j], 1)
    mvars = mstrl = J(1, cols(mastervars), "")
    nm = ns = 0
    for (j = 1; j <= cols(mastervars); j++) {
        if (st_vartype(mastervars[j]) == "strL") mstrl[++ns] = mastervars[j]
        else if (!asarray_contains(A, mastervars[j])) mvars[++nm] = mastervars[j]
    }
    st_local("mvars", _cjoinby_first(mvars, nm))
    st_local("mstrl", _cjoinby_first(mstrl, ns))
}

/* The string widths of the plugin varlist, in local __ctools_strw, as
   _ctools_strw sets it (a comma-separated width per variable, 0 for numeric
   and strL variables): the plugin stages fixed-width strings by them. One
   pass here, where _ctools_strw's macro loop grows with the square of the
   number of variables. */
void _cjoinby_strw(string rowvector vars)
{
    string rowvector widths
    string scalar type
    real scalar j

    widths = J(1, cols(vars), "0")
    for (j = 1; j <= cols(vars); j++) {
        type = st_vartype(vars[j])
        if (substr(type, 1, 3) == "str" & type != "strL") widths[j] = substr(type, 4, .)
    }
    st_local("__ctools_strw", invtokens(widths, ","))
}

/* What the plugin's write call reads from locals: the position among mvars
   of each key (__cj_keypos) and of each shared payload variable, followed by
   a 0 for each of the nnew new payload variables (__cj_paymap) */
void _cjoinby_positions(string rowvector mvars, string rowvector keys,
    string rowvector payshared, real scalar nnew)
{
    transmorphic M
    real rowvector keypos, paymap
    real scalar j

    M = asarray_create()
    for (j = 1; j <= cols(mvars); j++) asarray(M, mvars[j], j)
    keypos = J(1, cols(keys), 0)
    for (j = 1; j <= cols(keys); j++) keypos[j] = asarray(M, keys[j])
    paymap = J(1, cols(payshared) + nnew, 0)
    for (j = 1; j <= cols(payshared); j++) paymap[j] = asarray(M, payshared[j])
    st_local("__cj_keypos", invtokens(strofreal(keypos)))
    st_local("__cj_paymap", invtokens(strofreal(paymap)))
}

/* Run in the using data. Keeps in external __cjoinby_M what joinby (through
   merge) passes on from the using data:
     "new"     name, format, variable label and value-label name of each new
               variable
     "common"  name, variable label and value-label name of each key and
               shared variable
     "chars"   owner, name and text of every characteristic (notes included)
               of the new, key and shared variables and of _dta
     "labels"  the value labels to define, with their values ("V:" + name)
               and texts ("T:" + name) */
void _cjoinby_meta_collect(string rowvector newvars, string rowvector common,
    string rowvector labels)
{
    transmorphic A
    string matrix N, K, C
    string rowvector owners
    string colvector names, text, kept
    real colvector values
    real scalar j, i
    pointer() scalar p

    A = asarray_create()
    N = J(cols(newvars), 4, "")
    for (j = 1; j <= cols(newvars); j++) {
        N[j, 1] = newvars[j]
        N[j, 2] = st_varformat(newvars[j])
        N[j, 3] = st_varlabel(newvars[j])
        N[j, 4] = st_varvaluelabel(newvars[j])
    }
    K = J(cols(common), 3, "")
    for (j = 1; j <= cols(common); j++) {
        K[j, 1] = common[j]
        K[j, 2] = st_varlabel(common[j])
        K[j, 3] = st_varvaluelabel(common[j])
    }
    owners = (newvars, common, "_dta")
    C = J(0, 3, "")
    for (j = 1; j <= cols(owners); j++) {
        names = st_dir("char", owners[j], "*")
        for (i = 1; i <= rows(names); i++) {
            C = C \ (owners[j], names[i], st_global(owners[j] + "[" + names[i] + "]"))
        }
    }
    kept = J(0, 1, "")
    for (j = 1; j <= cols(labels); j++) {
        if (!st_vlexists(labels[j])) continue
        st_vlload(labels[j], values, text)
        if (rows(values) == 0) continue
        kept = kept \ labels[j]
        asarray(A, "V:" + labels[j], values)
        asarray(A, "T:" + labels[j], text)
    }
    asarray(A, "new", N)
    asarray(A, "common", K)
    asarray(A, "chars", C)
    asarray(A, "labels", kept)
    rmexternal("__cjoinby_M")
    p = crexternal("__cjoinby_M")
    *p = A
}

/* Append the using notes of owner (a variable or _dta) to the master's, as
   merge does: a note whose text the master's own notes already hold is left
   out, and so is an empty one (a note that notes drop deleted). notes are the
   using note texts, in order. */
void _cjoinby_notes_append(string scalar owner, string colvector notes)
{
    real scalar n0, k, j, h
    string colvector have

    n0 = strtoreal(st_global(owner + "[note0]"))
    if (n0 >= . | n0 < 0 | n0 != trunc(n0)) n0 = 0
    have = J(n0, 1, "")
    for (h = 1; h <= n0; h++) have[h] = st_global(owner + "[note" + strofreal(h) + "]")
    k = n0
    for (j = 1; j <= rows(notes); j++) {
        if (notes[j] == "" | anyof(have, notes[j])) continue
        k++
        st_global(owner + "[note" + strofreal(k) + "]", notes[j])
    }
    if (k != n0 | st_global(owner + "[note0]") == "") st_global(owner + "[note0]", strofreal(k))
}

/* Run in the master, once the new variables exist. Applies what
   _cjoinby_meta_collect kept: the value labels the master does not define;
   formats, labels and characteristics of the new variables; for the key and
   shared variables and for _dta, the using notes and the characteristics the
   master does not have; and, under update, the using variable label and
   value label of a key or shared variable that has none. */
void _cjoinby_meta_apply(real scalar update)
{
    transmorphic A
    string matrix N, K, C
    string colvector labels, notes
    string scalar owner, name
    real scalar j, i, n, isnew
    transmorphic isnewvar
    pointer() scalar p

    p = findexternal("__cjoinby_M")
    if (p == NULL) _error(3498, "cjoinby: the using metadata are gone")
    A = *p
    labels = asarray(A, "labels")
    for (j = 1; j <= rows(labels); j++) {
        if (st_vlexists(labels[j])) continue
        st_vlmodify(labels[j], asarray(A, "V:" + labels[j]), asarray(A, "T:" + labels[j]))
    }
    N = asarray(A, "new")
    isnewvar = asarray_create()
    for (j = 1; j <= rows(N); j++) {
        asarray(isnewvar, N[j, 1], 1)
        st_varformat(N[j, 1], N[j, 2])
        st_varlabel(N[j, 1], N[j, 3])
        if (N[j, 4] != "") st_varvaluelabel(N[j, 1], N[j, 4])
    }
    C = asarray(A, "chars")
    i = 1
    while (i <= rows(C)) {
        owner = C[i, 1]
        isnew = asarray_contains(isnewvar, owner)
        n = 0
        for (j = i; j <= rows(C); j++) {
            if (C[j, 1] != owner) break
            if (C[j, 2] == "note0") n = strtoreal(C[j, 3])
        }
        if (n >= . | n < 0 | n != trunc(n)) n = 0
        notes = J(n, 1, "")
        for (j = i; j <= rows(C); j++) {
            if (C[j, 1] != owner) break
            name = C[j, 2]
            if (regexm(name, "^note[0-9]+$")) {
                if (name != "note0" & strtoreal(substr(name, 5, .)) <= n) {
                    notes[strtoreal(substr(name, 5, .))] = C[j, 3]
                }
                continue
            }
            if (isnew | st_global(owner + "[" + name + "]") == "") {
                st_global(owner + "[" + name + "]", C[j, 3])
            }
        }
        if (n > 0) _cjoinby_notes_append(owner, notes)
        i = j
    }
    if (update) {
        K = asarray(A, "common")
        for (j = 1; j <= rows(K); j++) {
            if (K[j, 2] != "" & st_varlabel(K[j, 1]) == "") st_varlabel(K[j, 1], K[j, 2])
            if (K[j, 3] == "" | !st_isnumvar(K[j, 1])) continue
            if (st_varvaluelabel(K[j, 1]) == "") {
                st_varvaluelabel(K[j, 1], K[j, 3])
            }
        }
    }
}

/* Add variables at the end of the dataset. The plugin writes every
   observation of the fixed-width ones, so they are not filled first; strL
   variables start empty. */
void _cjoinby_addvars(string rowvector names, string rowvector types)
{
    real scalar j

    for (j = 1; j <= cols(names); j++) {
        (void) st_addvar(types[j], names[j], types[j] != "strL")
    }
}

/* Record what a join may change in the key and shared variables: storage
   type, format, labels and characteristics (kept in external
   __cjoinby_undo for _cjoinby_undo_restore). */
void _cjoinby_undo_record(string rowvector vars)
{
    transmorphic A
    string matrix V, C
    string colvector names, text
    real colvector values
    real scalar j, i
    pointer() scalar p

    V = J(cols(vars), 5, "")
    C = J(0, 3, "")
    for (j = 1; j <= cols(vars); j++) {
        V[j, 1] = vars[j]
        V[j, 2] = st_vartype(vars[j])
        V[j, 3] = st_varformat(vars[j])
        V[j, 4] = st_varlabel(vars[j])
        V[j, 5] = st_varvaluelabel(vars[j])
        names = st_dir("char", vars[j], "*")
        for (i = 1; i <= rows(names); i++) {
            C = C \ (vars[j], names[i], st_global(vars[j] + "[" + names[i] + "]"))
        }
    }
    A = asarray_create()
    asarray(A, "vars", V)
    asarray(A, "chars", C)
    /* A prior join's label may be replaced before the join commits. */
    if (st_vlexists("__MERGE")) {
        if (st_vlmap("__MERGE", 9999) == "signature") {
            st_vlload("__MERGE", values, text)
            asarray(A, "merge_values", values)
            asarray(A, "merge_text", text)
        }
    }
    rmexternal("__cjoinby_undo")
    p = crexternal("__cjoinby_undo")
    *p = A
}

/* Put back what _cjoinby_undo_record kept. The observations are the
   master's again, so every variable fits its original storage type. */
void _cjoinby_undo_restore()
{
    transmorphic A
    string matrix V, C
    string colvector now, old
    real scalar j, i
    pointer() scalar p

    p = findexternal("__cjoinby_undo")
    if (p == NULL) return
    A = *p
    V = asarray(A, "vars")
    C = asarray(A, "chars")
    if (asarray_contains(A, "merge_values")) {
        if (st_vlexists("__MERGE")) st_vldrop("__MERGE")
        st_vlmodify("__MERGE", asarray(A, "merge_values"), asarray(A, "merge_text"))
    }
    for (j = 1; j <= rows(V); j++) {
        if (_st_varindex(V[j, 1]) >= .) continue
        if (st_vartype(V[j, 1]) != V[j, 2]) {
            stata("capture noisily recast " + V[j, 2] + " " + V[j, 1])
        }
        st_varformat(V[j, 1], V[j, 3])
        st_varlabel(V[j, 1], V[j, 4])
        if (st_varvaluelabel(V[j, 1]) != V[j, 5]) st_varvaluelabel(V[j, 1], V[j, 5])
        now = st_dir("char", V[j, 1], "*")
        old = select(C[., 2], C[., 1] :== V[j, 1])
        for (i = 1; i <= rows(now); i++) {
            if (!anyof(old, now[i])) st_global(V[j, 1] + "[" + now[i] + "]", "")
        }
    }
    for (i = 1; i <= rows(C); i++) {
        if (_st_varindex(C[i, 1]) >= .) continue
        if (st_global(C[i, 1] + "[" + C[i, 2] + "]") != C[i, 3]) {
            st_global(C[i, 1] + "[" + C[i, 2] + "]", C[i, 3])
        }
    }
    rmexternal("__cjoinby_undo")
}

/* The frame alias variables (Stata 18) of the data in memory, in local
   aliasvars: values of an alias follow its link variable, and the plugin's
   stores into it would have no effect. */
void _cjoinby_aliases()
{
    real scalar j
    string scalar found

    found = ""
    for (j = 1; j <= st_nvar(); j++) {
        if (st_isalias(st_varname(j))) found = found + " " + st_varname(j)
    }
    st_local("aliasvars", strtrim(found))
}

/* Run in the using data: keep the values of the named variables, which the
   plugin cannot write (strL), in external __cjoinby_U. */
void _cjoinby_strl_hold(string rowvector names)
{
    pointer() scalar p

    rmexternal("__cjoinby_U")
    p = crexternal("__cjoinby_U")
    *p = st_sdata(., names)
}

/* Store column col of __cjoinby_U in observations 1..n of strL variable
   name, by the using observation uobs holds; observations without one keep
   "". In blocks of rows, to bound the strings held at once. */
void _cjoinby_strl_fill(string scalar name, real scalar col, string scalar uobs,
    real scalar n)
{
    pointer() scalar p
    real scalar a, b
    real colvector idx, sel
    string colvector values

    p = findexternal("__cjoinby_U")
    if (p == NULL) _error(3498, "cjoinby: the using strL values are gone")
    for (a = 1; a <= n; a = b + 1) {
        b = min((a + 99999, n))
        idx = st_data((a, b), uobs)
        sel = selectindex(idx :< .)
        if (rows(sel) == 0) continue
        values = J(rows(idx), 1, "")
        values[sel] = (*p)[idx[sel], col]
        st_sstore((a, b), name, values)
    }
}

/* update for a shared variable held as strL: in observations 1..n with a
   using observation, an empty value takes the using value (column col of
   __cjoinby_U); with replace, so does any value when the using value is not
   empty. */
void _cjoinby_strl_update(string scalar name, real scalar col, string scalar uobs,
    real scalar replace, real scalar n)
{
    pointer() scalar p
    real scalar a, b
    real colvector idx, sel, take
    string colvector values, incoming

    p = findexternal("__cjoinby_U")
    if (p == NULL) _error(3498, "cjoinby: the using strL values are gone")
    for (a = 1; a <= n; a = b + 1) {
        b = min((a + 99999, n))
        idx = st_data((a, b), uobs)
        sel = selectindex(idx :< .)
        if (rows(sel) == 0) continue
        values = st_sdata((a, b), name)
        incoming = (*p)[idx[sel], col]
        take = values[sel] :== ""
        if (replace) take = take :| (incoming :!= "")
        if (!any(take)) continue
        values[select(sel, take)] = select(incoming, take)
        st_sstore((a, b), name, values)
    }
}

void _cjoinby_drop_externals()
{
    rmexternal("__cjoinby_M")
    rmexternal("__cjoinby_U")
    rmexternal("__cjoinby_undo")
}
end

program define cjoinby, rclass
    version 14.1
    _ctools_protect cjoinby
    nobreak {
        capture noisily break version `=_caller()': _cjoinby_run `macval(0)'
        local __ct_rc = _rc
        if "`__ct_saved'" != "" _ctools_protect restore `__ct_saved'
    }
    return add
    exit `__ct_rc'
end

program define _cjoinby_run, rclass
    version 14.1
    syntax [varlist(default=none)] using/ [, UNMatched(string) noLabel UPDATE REPLACE ///
        _merge(string) Verbose THReads(integer 0) SNAPshot FAST COMPAT(string)]
    if "`compat'" != "" {
        if "`compat'" != "joinby" | "`snapshot'`fast'" != "" | !inrange(`threads',0,256) error 198
        * Keep implicit keys implicit, even for an empty using dataset.
        syntax anything(everything), COMPAT(string) [THReads(integer 0) Verbose *]
        version `=_caller()': joinby `macval(anything)', `macval(options)'
        return add
        exit
    }
    if "`snapshot'" != "" & "`fast'" != "" {
        di as error "options snapshot and fast may not be combined"
        exit 198
    }
    * On Stata 16 or later the default is to undo each change after a
    * failed or interrupted join. The using data are read in
    * a frame of their own; the master only gains variables, value labels,
    * notes and characteristics and observations at the end; _cjoinby_impl
    * records what else it changes (storage types, labels and
    * characteristics of the key and shared variables); and the plugin keeps
    * the master observations it moves, writing them back after a failure.
    * A final sort or destructive strL rewrite also needs a preserve
    * around the commit. Option snapshot preserves the whole dataset (on disk above
    * c(max_preservemem)), as does every join before Stata 16, where the
    * using data can only be read in place of the master. Option fast keeps
    * no copy and undoes nothing.
    * (validation hook: $CTOOLS_cjoinby_noframes runs the path of Stata 14
    * and 15 on a later Stata). Without frames _cjoinby_impl preserves the
    * master itself, around reading the using data in its place; Stata then
    * restores it when _cjoinby_impl ends in an error.
    local noframes = c(stata_version) < 16 | "$CTOOLS_cjoinby_noframes" == "1"
    local mode `snapshot'`fast'
    if `noframes' local mode snapshot
    local undo = "`mode'" == ""
    local presnap = "`mode'" == "snapshot" & !`noframes'
    local caller_frame
    if c(stata_version) >= 16 local caller_frame `c(frame)'
    * Stata keeps e(sample) in a hidden column that joinby moves with each
    * master observation (0 on using-only ones) but the plugin cannot reach.
    * When it is set, hold the estimates, which turns the column into a master
    * variable that the join carries, and unhold them afterwards. (Hold's copy
    * option would rewrite the column twice; see csort.ado.)
    local esample : e(functions)
    local esample : list posof "sample" in esample
    if `esample' {
        tempname eshold
        tempvar esvar
    }
    * Break is recognized only inside _cjoinby_impl.
    nobreak {
        macro drop CTOOLS_cjoinby_plugin CTOOLS_cjoinby_mvars CTOOLS_cjoinby_esvar CTOOLS_cjoinby_done
        if `esample' {
            _estimates hold `eshold', restore varname(`esvar')
            global CTOOLS_cjoinby_esvar `esvar'
        }
        if `presnap' preserve
        if `undo' _ctools_undo record CTOOLS_u_cjoinby_
        capture noisily break _cjoinby_impl `macval(0)'
        local rc = _rc
        if "`caller_frame'" != "" capture frame change `caller_frame'
        if `rc' {
            if "$CTOOLS_cjoinby_done" == "1" & `undo' {
                _ctools_undo clear CTOOLS_u_cjoinby_
                local undo 0
            }
            if "$CTOOLS_cjoinby_plugin" != "" {
                capture program ctools_plugin, plugin using("$CTOOLS_cjoinby_plugin")
                if `undo' & "$CTOOLS_cjoinby_mvars" != "" {
                    * Observations first, while the master variables have
                    * the storage types the plugin copied them with
                    if _N < $CTOOLS_u_cjoinby_N quietly set obs $CTOOLS_u_cjoinby_N
                    capture noisily plugin call ctools_plugin $CTOOLS_cjoinby_mvars, "cjoinby rollback"
                    if _rc di as error "cjoinby: the master observations could not be restored"
                }
                capture plugin call ctools_plugin, "cjoinby clear"
            }
            if `undo' {
                * storage types, labels and characteristics go back once the
                * added observations are gone; putting them back marks the
                * data changed again
                local changed0 = 0${CTOOLS_u_cjoinby_changed}
                local sorted0 ${CTOOLS_u_cjoinby_sortedby}
                _ctools_undo rollback CTOOLS_u_cjoinby_
                mata: _cjoinby_undo_restore()
                if "`sorted0'" != "" & "`: sortedby'" != "`sorted0'" sort `sorted0', stable
                mata: st_updata(`changed0')
            }
            if `presnap' restore
            macro drop CTOOLS_cjoinby_plugin CTOOLS_cjoinby_mvars CTOOLS_cjoinby_esvar CTOOLS_cjoinby_done
            mata: _cjoinby_drop_externals()
            if `esample' _cjoinby_esample `eshold' `esvar'
            capture _ctools_cleanup cjoinby
            exit `rc'
        }
        return add
        * Free what the plugin kept for a rollback
        if "$CTOOLS_cjoinby_plugin" != "" {
            capture program ctools_plugin, plugin using("$CTOOLS_cjoinby_plugin")
            capture plugin call ctools_plugin, "cjoinby clear"
        }
        if `undo' _ctools_undo clear CTOOLS_u_cjoinby_
        if `presnap' restore, not
        macro drop CTOOLS_cjoinby_plugin CTOOLS_cjoinby_mvars CTOOLS_cjoinby_esvar CTOOLS_cjoinby_done
        mata: _cjoinby_drop_externals()
        if `esample' _cjoinby_esample `eshold' `esvar'
        capture _ctools_cleanup cjoinby
    }
end

* Unhold the estimates cjoinby held, with e(sample) taken from the master
* variable the join carried: 0 on using-only observations, as joinby leaves
* them (_cjoinby_impl left it on the first pairing of each master
* observation only). Without that variable (option fast after a failure) the
* estimates return with an empty e(sample).
program define _cjoinby_esample
    args hold var
    capture confirm variable `var', exact
    if !_rc {
        quietly count if missing(`var')
        if r(N) quietly replace `var' = 0 if missing(`var')
    }
    _estimates unhold `hold'
end

program define _cjoinby_impl, rclass
    version 14.1
    syntax [varlist(default=none)] using/ [, UNMatched(string) noLabel UPDATE REPLACE ///
        _merge(string) Verbose THReads(integer 0) SNAPshot FAST]

    local timing = "`verbose'" != ""
    if `timing' quietly _ctools_clock t_begin

    * =========================================================================
    * Options
    * =========================================================================
    if `threads' < 0 {
        di as error "threads() must be an integer from 1 through 256"
        exit 198
    }
    if _N > 2147483647 {
        di as error "ctools does not support datasets exceeding 2^31 (2.147 billion) observations"
        di as error "This is a limitation of Stata's plugin API"
        exit 920
    }
    _cjoinby_unmatched `"`unmatched'"'
    if "`replace'" != "" & "`update'" == "" {
        di as error "option {bf:replace} may not be specified without {bf:update}"
        exit 198
    }
    local mode `snapshot'`fast'
    if c(stata_version) < 16 | "$CTOOLS_cjoinby_noframes" == "1" local mode snapshot
    local undo = "`mode'" == ""
    local nolabel `label'

    * joinby creates _merge only with unmatched() or _merge()
    * (a default _merge the master already has is r(110); a name given in
    * _merge() is refused by joinby's merge, r(198), after the using data
    * were checked for it, r(110)). joinby takes _merge() as a string: more
    * than one word fails in that merge too, r(198), after the using check;
    * one word is checked as a name, as before.
    local mergewords
    if `: word count `_merge'' > 1 {
        local mergewords `_merge'
        local _merge
    }
    else if `"`_merge'"' != "" {
        * (syntax resets varlist and using)
        local hold_varlist `varlist'
        local hold_using `"`macval(using)'"'
        local 0 , _merge(`_merge')
        syntax [, _merge(name)]
        local varlist `hold_varlist'
        local using `"`macval(hold_using)'"'
    }
    local mergevar `_merge'
    if "`mergevar'" == "" & "`unmatch'" != "none" & "`mergewords'" == "" local mergevar _merge
    local mergeclash 0
    if "`mergevar'" != "" {
        capture confirm new variable `mergevar'
        if _rc {
            if "`_merge'" == "" {
                di as error "variable `mergevar' already defined"
                exit 110
            }
            local mergeclash 1
        }
    }

    * =========================================================================
    * The master, before anything changes
    * =========================================================================
    if c(k) == 0 {
        * Only without a varlist (syntax refused a varlist already). joinby
        * looks in the using data for common variables first, so an
        * unreadable using file fails as it does there.
        quietly describe using `"`macval(using)'"', short
        di as error "no variables in common to master and using data"
        di as error "thus a join is not possible"
        exit 198
    }
    local N0 = _N
    unab mastervars : _all
    local sortedby : sortedby
    mata: _cjoinby_types()
    local aliasvars
    if c(stata_version) >= 18 mata: _cjoinby_aliases()
    quietly label dir
    local masterlabels `r(names)'

    _ctools_load
    * Stata scopes plugin registrations to the calling ado program.
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    local threadopt
    if `threads' local threadopt threads(`threads')

    * =========================================================================
    * The using data: in a frame of their own (Stata 16 or later), or in
    * place of the preserved master. The plugin stages and indexes them; only
    * their metadata return to the master.
    * =========================================================================
    local useframes = c(stata_version) >= 16 & "$CTOOLS_cjoinby_noframes" != "1"
    if `useframes' {
        local masterframe `c(frame)'
        tempname uframe
        frame create `uframe'
        frame change `uframe'
    }
    else preserve
    capture noisily {
        if `timing' quietly _ctools_lap t_setup t_begin `t_begin'
        quietly use `"`macval(using)'"', clear
        if `timing' quietly _ctools_lap t_use t_begin `t_begin'
        if _N > 2147483647 exit 920
        local usingvars
        if c(k) > 0 unab usingvars : _all

        * Key variables: the varlist, or the variables the datasets share
        if "`varlist'" == "" {
            local keys : list mastervars & usingvars
            if "`keys'" == "" {
                di as error "no variables in common to master and using data"
                di as error "thus a join is not possible"
                exit 198
            }
            di as text "join on common variables: " as result "`keys'"
        }
        else local keys : list uniq varlist
        local keytargets
        foreach v of local keys {
            if !`: list v in usingvars' {
                di as error "variable `v' not found"
                exit 111
            }
            local mt : word `: list posof "`v'" in mastervars' of `mastertypes'
            local ut : type `v'
            if `: list v in aliasvars' {
                di as error "variable `v' is alias in master data but `ut' in using data"
                di as error "{p 4 4 2}Key variables (on which observations are matched) may be"
                di as error "type alias in {bf:joinby}, but {bf:cjoinby} matches stored values:"
                di as error "use {bf:frunalias} to recast the key variables in the master data.{p_end}"
                exit 106
            }
            if "`mt'" == "strL" | "`ut'" == "strL" {
                if "`mt'" == "strL" di as error "key variable `v' is strL"
                else di as error "key variable `v' is strL in using data."
                di as error "{p 4 4 2}The key variables (on which observations are matched)"
                di as error "can be str#, but they cannot be strLs.{p_end}"
                exit 106
            }
            if (substr("`mt'", 1, 3) == "str") != (substr("`ut'", 1, 3) == "str") {
                di as error "key variable `v' is `mt' in master but `ut' in using data"
                di as error "{p 4 4 2}Each key variable (on which observations are matched)"
                di as error "must be of the same generic type in the master and using"
                di as error "datasets.  Same generic type means both numeric or both string.{p_end}"
                exit 106
            }
            mata: st_local("target", _cjoinby_wider("`mt'", "`ut'"))
            local keytargets `keytargets' `target'
        }
        if "`mergevar'" != "" {
            if `: list mergevar in usingvars' {
                di as error "variable `mergevar' already defined"
                exit 110
            }
            if `mergeclash' {
                di as error "`mergevar' invalid name"
                exit 198
            }
        }
        if "`mergewords'" != "" {
            * joinby's confirm new var on the using data, word by word,
            * then its merge refusing the list
            local mergerc 0
            foreach w of local mergewords {
                if `mergerc' continue, break
                capture confirm name `w'
                if _rc {
                    di as error "`w' invalid name"
                    local mergerc 198
                }
                else if `: list w in usingvars' {
                    di as error "variable `w' already defined"
                    local mergerc 110
                }
            }
            if !`mergerc' {
                di as error "option {bf:_merge()} incorrectly specified"
                local mergerc 198
            }
            exit `mergerc'
        }

        * The other using variables. A variable the master also has is
        * shared: the master's values stand, unless update fills them in. A
        * shared variable that is a string in one dataset and a number in
        * the other keeps its values but takes the using metadata; a frame
        * alias in the master is left alone. Both as in merge.
        mata: _cjoinby_classify(tokens(st_local("keys")), tokens(st_local("mastervars")), ///
            tokens(st_local("mastertypes")), tokens(st_local("aliasvars")), `="`update'" != ""')

        * Value labels: every one the using file defines, or with nolabel
        * only those of its key variables (joinby's first merge, of the
        * using keys, takes no nolabel)
        quietly label dir
        local ulabels `r(names)'
        if "`nolabel'" != "" {
            local ulabels
            foreach v of local keys {
                local ulabels `ulabels' `: value label `v''
            }
            local ulabels : list uniq ulabels
        }
        local newlabels : list ulabels - masterlabels
        local commonvars `keys' `shared'
        mata: _cjoinby_meta_collect(tokens(st_local("newvars")), ///
            tokens(st_local("commonvars") + " " + st_local("mismatched")), tokens(st_local("newlabels")))

        * strL values the plugin cannot write: kept in Mata, found by the
        * using observation number the plugin gives each output row
        local ustrl `newstrl'
        if "`update'" != "" local ustrl `ustrl' `sharedstrl'
        if "`ustrl'" != "" mata: _cjoinby_strl_hold(tokens(st_local("ustrl")))

        local payload `payshared' `paynew'
        local nkeys : word count `keys'
        local npay : word count `payload'
        mata: _cjoinby_strw(tokens(st_local("keys") + " " + st_local("payload")))
        * Set before the plugin holds the using data, so that cjoinby
        * releases them when a later step fails
        global CTOOLS_cjoinby_plugin "`__ctools_plugin'"
        if `timing' quietly _ctools_lap t_umeta t_begin `t_begin'
        plugin call ctools_plugin `keys' `payload', ///
            "cjoinby `threadopt' using `nkeys' `npay' `N0'"
        if `timing' quietly _ctools_lap t_ucall t_begin `t_begin'
        local using_N = _N
    }
    local rc = _rc
    if `useframes' {
        frame change `masterframe'
        capture frame drop `uframe'
    }
    else if `rc' == 0 restore, preserve
    if `rc' exit `rc'
    if `timing' quietly _ctools_lap t_uframe t_begin `t_begin'

    * =========================================================================
    * Plan the join in the untouched master: an error here leaves nothing
    * to undo.
    * =========================================================================
    * joinby is a sortpreserve program: a sorted master gives a result in
    * the same sort order, with the using-only observations placed by their
    * values of the sort variables (their keys; missing elsewhere). The
    * plugin lays the output out that way when it can read the sort
    * variables; otherwise the joined data are sorted at the end.
    local keepusing = inlist("`unmatch'", "both", "using")
    local keepmaster = inlist("`unmatch'", "both", "master")
    local planextra
    local sortcols
    local nsort 0
    local needsort 0
    if "`sortedby'" != "" {
        local changed : list sortedby & shared
        if "`update'" != "" & "`changed'" != "" local needsort 1
        else if `keepusing' {
            local readable 1
            foreach v of local sortedby {
                if `: list v in keys' continue
                local mt : word `: list posof "`v'" in mastervars' of `mastertypes'
                if "`mt'" == "strL" | `: list v in aliasvars' local readable 0
                local planextra `planextra' `v'
            }
            local planextra : list uniq planextra
            if `readable' {
                local planvars `keys' `planextra'
                foreach v of local sortedby {
                    local sortcols `sortcols' `: list posof "`v'" in planvars'
                }
                local nsort : word count `sortcols'
            }
            else local planextra
        }
    }
    local planvars `keys' `planextra'
    local __cj_sortcols `sortcols'
    mata: _cjoinby_strw(tokens(st_local("planvars")))
    if `timing' quietly _ctools_lap t_pprep t_begin `t_begin'
    plugin call ctools_plugin `planvars', ///
        "cjoinby `threadopt' plan `nkeys' `=`keepmaster' + 2 * `keepusing'' `nsort'"
    if `timing' quietly _ctools_lap t_pcall t_begin `t_begin'
    local nout = scalar(_cjoinby_N)
    local n1 = scalar(_cjoinby_N_1)
    local n2 = scalar(_cjoinby_N_2)
    local n3 = scalar(_cjoinby_N_3)
    local stage_from = scalar(_cjoinby_stage_from)
    local placed = scalar(_cjoinby_placed)
    * using-only observations the plugin did not place by the sort variables
    if "`sortedby'" != "" & `n2' > 0 & !`placed' local needsort 1

    * =========================================================================
    * Change the master: storage types, new variables and their metadata,
    * observations
    * =========================================================================
    if `undo' mata: _cjoinby_undo_record(tokens(st_local("commonvars") + " " + st_local("mismatched")))
    * Validation hook: fail as Break would before the first change
    if "$CTOOLS_cjoinby_fault" == "record" exit 1

    * Key and shared variables take the wider of the two storage types
    mata: _cjoinby_promotions(tokens(st_local("commonvars")), ///
        tokens(st_local("keytargets") + " " + st_local("sharedtargets")))
    local i 0
    foreach v of local promote {
        local ++i
        local to : word `i' of `promoteto'
        quietly recast `to' `v'
        if substr("`to'", 1, 3) == "str" & "`to'" != "strL" {
            * merge widens a string's display format with its storage type
            local fmt : format `v'
            if regexm("`fmt'", "^%(-?)([0-9]+)s$") {
                if real(regexs(2)) < real(substr("`to'", 4, .)) {
                    format `v' %`=regexs(1)'`=substr("`to'", 4, .)'s
                }
            }
        }
    }
    * The master's variables the plugin moves, and its strL variables
    mata: _cjoinby_plugin_vars(tokens(st_local("mastervars")), tokens(st_local("aliasvars")))

    * The plugin carries the observation numbers of each output row's
    * master and using observation for the strL values copied afterwards.
    local moved = `stage_from' < `N0'
    local strlupdate
    if "`update'" != "" local strlupdate `sharedstrl'
    * strL master variables whose values must be rebuilt: all of them when
    * observations move; the ones update may change always (into copies,
    * so that the originals stay for a rollback)
    local mcopy
    if `moved' local mcopy `mstrl'
    else local mcopy `strlupdate'
    * e(sample), which cjoinby carries in a master variable, stays with one
    * pairing of each master observation in joinby (expand's copies are new
    * observations): the first one here.
    local esvar $CTOOLS_cjoinby_esvar
    local mobs
    local uobs
    if ("`mcopy'`esvar'" != "") & `moved' tempvar mobs
    if "`ustrl'" != "" tempvar uobs

    local addnames `mergevar' `newvars' `mobs' `uobs'
    local addtypes
    if "`mergevar'" != "" local addtypes byte
    local addtypes `addtypes' `newtypes'
    if "`mobs'" != "" local addtypes `addtypes' double
    if "`uobs'" != "" local addtypes `addtypes' double
    if "`addnames'" != "" {
        mata: _cjoinby_addvars(tokens(st_local("addnames")), tokens(st_local("addtypes")))
    }
    mata: _cjoinby_meta_apply(`="`update'" != ""')
    if `nout' > _N quietly set obs `nout'
    if `timing' quietly _ctools_lap t_schema t_begin `t_begin'
    * Validation hook: fail as Break would once the schema has changed
    if "$CTOOLS_cjoinby_fault" == "schema" exit 1

    * =========================================================================
    * Write the join
    * =========================================================================
    local nmaster : word count `mvars'
    local nnew : word count `paynew'
    mata: _cjoinby_positions(tokens(st_local("mvars")), tokens(st_local("keys")), ///
        tokens(st_local("payshared")), `nnew')
    local flags `update' `replace'
    if "`mergevar'" != "" local flags `flags' merge
    if "`mobs'" != "" local flags `flags' mobs
    if "`uobs'" != "" local flags `flags' uobs
    if `undo' local flags `flags' undo
    if "$CTOOLS_cjoinby_fault" == "store" local flags `flags' fault_store
    * cjoinby's rollback hands the plugin the variables it staged
    global CTOOLS_cjoinby_mvars `mvars'
    local wvars `mvars' `paynew' `mergevar' `mobs' `uobs'
    mata: _cjoinby_strw(tokens(st_local("wvars")))
    if `timing' quietly _ctools_lap t_wprep t_begin `t_begin'
    plugin call ctools_plugin `wvars', "cjoinby `threadopt' write `nmaster' `nnew' `flags'"
    if `timing' quietly _ctools_lap t_wcall t_begin `t_begin'
    * Validation hook: an interruption after the plugin has returned
    if "$CTOOLS_cjoinby_fault" == "post" exit 1

    if "`esvar'" != "" & "`mobs'" != "" & `nout' > 1 {
        quietly replace `esvar' = 0 if `mobs' == `mobs'[_n - 1] in 2/`nout'
    }

    * =========================================================================
    * strL values, by the observation numbers the plugin wrote
    * =========================================================================
    local copies
    if `nout' > 0 {
        foreach v of local mcopy {
            tempvar copy
            if `moved' quietly generate strL `copy' = `v'[`mobs'] in 1/`nout'
            else quietly generate strL `copy' = `v' in 1/`nout'
            local copies `copies' `copy'
        }
        local col 0
        foreach v of local ustrl {
            local ++col
            if `: list v in newstrl' {
                mata: _cjoinby_strl_fill("`v'", `col', "`uobs'", `nout')
            }
            else {
                local dest : word `: list posof "`v'" in mcopy' of `copies'
                mata: _cjoinby_strl_update("`dest'", `col', "`uobs'", ///
                    `="`replace'" != ""', `nout')
            }
        }
    }
    * Validation hook: fail as Break would once the strL values are in place
    if "$CTOOLS_cjoinby_fault" == "strl" exit 1

    * =========================================================================
    * Resolve labels while all original rows and strL columns are still
    * available to rollback. A label can contain arbitrary user text.
    * =========================================================================
    if `nout' > 0 {
        if "$CTOOLS_cjoinby_fault" == "label" error 1
        _cjoinby_mergelabel "`mergevar'" "`update'"
        if "$CTOOLS_cjoinby_fault" == "labeled" error 1
    }
    nobreak {
        * A final sort can move unstaged rows. Dropping a strL column or
        * truncating its tail would also remove the only copy of its data.
        * Guard these cases until the replacement columns and order stand.
        local guard = `undo' & (`needsort' | ("`mstrl'" != "" & ///
            (_N > `nout' | ("`mcopy'" != "" & `nout' > 0))))
        if `guard' preserve
        if _N > `nout' {
            if `nout' == 0 quietly drop in 1/l
            else quietly drop in `=`nout' + 1'/l
        }
        * The sort order of the master: the output is in it already unless
        * the plugin could not place the using-only observations or update
        * changed a sort variable. Sorted here, while a failure can still be
        * undone, unless a sort variable is one of the strL variables about
        * to be rebuilt.
        local sortlate : list sortedby & mcopy
        if `needsort' & "`sortlate'" == "" & `nout' > 0 {
            sort `sortedby', stable
            local needsort 0
        }
        * Each copy takes its variable's place: format, label and
        * characteristics (notes included)
        if "`mcopy'" != "" & `nout' > 0 {
            local left `copies'
            foreach v of local mcopy {
                gettoken copy left : left
                format `copy' `: format `v''
                mata: st_varlabel(st_local("copy"), st_varlabel(st_local("v")))
                local chars : char `v'[]
                foreach c of local chars {
                    mata: st_global(st_local("copy") + "[" + st_local("c") + "]", ///
                        st_global(st_local("v") + "[" + st_local("c") + "]"))
                }
                drop `v'
                rename `copy' `v'
            }
        }
        if "`mobs'`uobs'" != "" drop `mobs' `uobs'
        if "`mcopy'" != "" & `nout' > 0 order `mastervars' `mergevar' `newvars'

        if `nout' == 0 di as text "(joinby on `keys' is empty)"

        * A sort of data already in order only sets the marker again
        * (recast and the strL copies drop it).
        if "`sortedby'" != "" & `nout' > 0 {
            if `needsort' | "`: sortedby'" != "`sortedby'" sort `sortedby', stable
        }
        if `guard' {
            if "$CTOOLS_cjoinby_fault" == "finalize" error 1
            restore, not
        }
        global CTOOLS_cjoinby_done 1
        * joinby marks the data changed; plugin stores do not
        mata: st_updata(1)
        * As after joinby, the result has no file name: save without one would
        * overwrite the master's file
        global S_FN
        global S_FNDATE
        if "$CTOOLS_cjoinby_fault" == "committed" error 1
    }

    * (without frames: the result stands, not the preserved master)
    if !`useframes' restore, not

    local elapsed = .
    if `timing' {
        quietly _ctools_lap t_post t_begin `t_begin'
        local elapsed = `t_setup' + `t_use' + `t_umeta' + `t_ucall' + `t_uframe' + ///
            `t_pprep' + `t_pcall' + `t_schema' + `t_wprep' + `t_wcall' + `t_post'
        _cjoinby_timing `elapsed' `t_setup' `t_use' `=`t_umeta' + `t_uframe'' `t_pprep' ///
            `=`t_schema' + `t_wprep'' `=`t_ucall' + `t_pcall' + `t_wcall'' `t_post' ///
            `N0' `using_N' `nout' "`keys'"
    }

    return scalar N = _N
    return scalar N_1 = `n1'
    return scalar N_2 = `n2'
    return scalar N_3 = `n3'
    return scalar time = `elapsed'
    return local using `"`using'"'
    return local keyvars "`keys'"
end

* verbose: the timing breakdown (_ctools_timing). The C rows are the phases
* of the plugin's using, plan and write calls (scalars _cjoinby_t_*, dropped
* with the rest at the end); the Stata rows are the steps between them, in
* order, the three calls beyond the plugin's own time, and the strL copies
* and sort after the write. Not rclass, so r() stays as cjoinby leaves it.
program define _cjoinby_timing
    version 14.1
    args wall setup use umeta pprep schema calls post N0 using_N nout keys
    local load = scalar(_cjoinby_t_using_load)
    local index = scalar(_cjoinby_t_using_index)
    local mload = scalar(_cjoinby_t_master_load)
    local match = scalar(_cjoinby_t_match)
    local stage = scalar(_cjoinby_t_stage)
    local write = scalar(_cjoinby_t_write)
    local ctotal = `load' + `index' + `mload' + `match' + `stage' + `write'
    local groups = scalar(_cjoinby_groups)
    local lookup = cond(scalar(_cjoinby_direct), "direct", "hashed")
    local staged = scalar(_cjoinby_staged)
    _ctools_timing cjoinby, c("Load using data" `load' "Index using keys" `index' ///
        "Load master keys" `mload' "Match and lay out" `match' ///
        "Stage master rows" `stage' "Write joined data" `write') ctotal(`ctotal') ///
        stata("Pre-plugin setup" `setup' "Read using file" `use' "Using metadata" `umeta' ///
        "Plan setup" `pprep' "New variables, obs" `schema' ///
        "Plugin call overhead" `=`calls' - `ctotal'' "Finish (strL, sort)" `post') ///
        wall(`wall') info("Key variables" `"`keys'"' "Master / using obs" "`N0' / `using_N'" ///
        "Key groups in using" "`groups' (`lookup' lookup)" "Output obs" `nout' ///
        "Master obs staged" `staged') ///
        threads(`=scalar(_cjoinby_threads_max)') openmp(`=scalar(_cjoinby_openmp_enabled)')
end

* unmatched(): none (the default), both, master or using, abbreviated as
* joinby allows. Sets local unmatch in the caller.
program define _cjoinby_unmatched
    args value
    if `"`value'"' == "" {
        c_local unmatch none
        exit
    }
    local value = lower(`"`value'"')
    local len = length(`"`value'"')
    local found
    foreach word in both master using none {
        if `"`value'"' == substr("`word'", 1, `len') {
            local found `word'
            continue, break
        }
    }
    if "`found'" == "" {
        di as error `"`value' is invalid value for unmatch()"'
        exit 198
    }
    c_local unmatch `found'
end

* joinby's value label for _merge. Like joinby, it is defined even when no
* _merge variable is kept, replaces a __MERGE that joinby (or cjoinby)
* defined, and leaves alone a __MERGE of the user's.
program define _cjoinby_mergelabel
    args mergevar update
    capture label list __MERGE
    if !_rc {
        mata: st_local("ours", strofreal(st_vlmap("__MERGE", 9999) == "signature"))
        if `ours' label drop __MERGE
        else {
            if "`mergevar'" != "" di as text "value label __MERGE for `mergevar' already exists"
            exit
        }
    }
    if "`update'" == "" {
        label define __MERGE 1 "only in master data" 2 "only in using data" ///
            3 "both in master and using data" 9999 "signature"
    }
    else {
        label define __MERGE 1 "only in master data" 2 "only in using data" ///
            3 "in both, master agrees with using data" ///
            4 "in both, missing in master data updated" ///
            5 "in both, master disagrees with using data" 9999 "signature"
    }
    if "`mergevar'" != "" label values `mergevar' __MERGE
end

* ctools-helpers:begin (generated by scripts/sync_release.py from src/ado; edit those files)
* ctools: drop the scalars and matrices a command and its plugin leave behind
* _ctools_cleanup <command> [<command> ...] drops every scalar and matrix
* named __<command>_* or _<command>_*.
program define _ctools_cleanup
    version 14.1
    foreach command of local 0 {
        foreach pattern in __`command'_* _`command'_* {
            local found : all scalars "`pattern'"
            if "`found'" != "" capture scalar drop `found'
            local found : all matrices "`pattern'"
            if "`found'" != "" capture matrix drop `found'
        }
    }
end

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

* ctools: seconds since the previous lap of a caller-local wall clock
* _ctools_lap <target> <clock> <clock value> stores the elapsed seconds in the
* caller's local <target> and restarts the clock, a local the caller starts
* with _ctools_clock <clock> and passes back expanded:
*     _ctools_clock __ct_lap
*     ...
*     _ctools_lap __time_setup __ct_lap `__ct_lap'
program define _ctools_lap
    version 14.1
    args target clock start
    quietly _ctools_clock now
    c_local `target' = `now' - `start'
    c_local `clock' `now'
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

* Protect caller scalars and matrices while the fixed-name plugin interface runs.
* The saved objects live only until the
* matching restore, including across nested invocations of the same command.
program define _ctools_protect
    version 14.1
    args command holder
    if "`command'" == "restore" {
        if "`holder'" == "" exit
        mata: _ctools_putback(`holder')
        mata: mata drop `holder'
        exit
    }
    local scalars
    local matrices
    foreach prefix in _`command'_ __`command'_ {
        local ss : all scalars "`prefix'*"
        local mm : all matrices "`prefix'*"
        local scalars `scalars' `ss'
        local matrices `matrices' `mm'
    }
    if "`scalars'`matrices'" == "" {
        c_local __ct_saved
        exit
    }
    * Only allocate storage on collisions. Reserve a distinct Mata name even
    * when a nested command has the same Stata temporary name.
    local i 0
    local busy 1
    while `busy' {
        local ++i
        local holder _ctools_backup_`i'
        mata: st_local("busy", strofreal(findexternal(st_local("holder")) != NULL))
    }
    mata: `holder' = _ctools_getbackup(tokens(st_local("scalars")), tokens(st_local("matrices")))
    c_local __ct_saved `holder'
end

capture mata: mata drop _ctools_getbackup()
capture mata: mata drop _ctools_putback()
mata:
transmorphic scalar _ctools_getbackup(string rowvector ss, string rowvector mm)
{
    transmorphic scalar saved
    real scalar i
    saved = asarray_create()
    asarray(saved, "scalars", ss)
    asarray(saved, "matrices", mm)
    for (i=1; i<=cols(ss); i++) {
        if (length(st_numscalar(ss[i]))) asarray(saved, "s"+ss[i], st_numscalar(ss[i]))
        else asarray(saved, "s"+ss[i], st_strscalar(ss[i]))
    }
    for (i=1; i<=cols(mm); i++) {
        asarray(saved, "m"+mm[i], st_matrix(mm[i]))
        asarray(saved, "r"+mm[i], st_matrixrowstripe(mm[i]))
        asarray(saved, "c"+mm[i], st_matrixcolstripe(mm[i]))
    }
    return(saved)
}
void _ctools_putback(transmorphic scalar saved)
{
    string rowvector ss, mm
    real scalar i
    transmorphic matrix value
    ss = asarray(saved, "scalars")
    mm = asarray(saved, "matrices")
    for (i=1; i<=cols(ss); i++) {
        value = asarray(saved, "s"+ss[i])
        if (eltype(value) == "real") st_numscalar(ss[i], value)
        else st_strscalar(ss[i], value)
    }
    for (i=1; i<=cols(mm); i++) {
        st_matrix(mm[i], asarray(saved, "m"+mm[i]))
        st_matrixrowstripe(mm[i], asarray(saved, "r"+mm[i]))
        st_matrixcolstripe(mm[i], asarray(saved, "c"+mm[i]))
    }
}
end

* _ctools_strw — set string width metadata for ctools flat buffer optimization
* 
* Usage:  _ctools_strw varlist
* 
* Sets local __ctools_strw in CALLER's scope containing comma-separated
* string variable widths (0 = numeric or strL, >0 = str width e.g. 17 for str17).
* The ctools C plugin reads this local automatically via SF_macro_use
* to enable flat buffer string I/O (eliminates per-string strlen, memcpy,
* and arena atomic CAS overhead).
* 
* Example:
* _ctools_strw `allvars'
* plugin call ctools_plugin `allvars', "mycommand args"
* * C plugin automatically detects __ctools_strw local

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
