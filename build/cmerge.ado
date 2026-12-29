*! version 1.7.1 20261227 github.com/mdroste/stata-ctools
*! original: Stata's merge (merge.ado 3.2.13, September 12, 2023)
*! original: see help cmerge for details

* Mata helpers for optimized operations
capture mata: mata drop _cmerge_shared_flags()
capture mata: mata drop _cmerge_chars_record()
capture mata: mata drop _cmerge_char_add()
capture mata: mata drop _cmerge_chars_restore()
capture mata: mata drop _cmerge_any_alias()
capture mata: mata drop _cmerge_notes_append()
capture mata: mata drop _cmerge_dta_meta_save()
capture mata: mata drop _cmerge_dta_meta_restore()
capture mata: mata drop _cmerge_tpl_meta_save()
capture mata: mata drop _cmerge_tpl_addvars()
capture mata: mata drop _cmerge_tpl_meta_apply()
capture mata: mata drop _cmerge_tpl_check()
capture mata: mata drop _cmerge_meta_collect()
capture mata: mata drop _cmerge_meta_apply()
capture mata: mata drop _cmerge_strw()
capture mata: mata drop _cmerge_force_missing()
mata:
/* Run in the using data. Keeps in external _cmerge_M what merge passes on
   from them:
     "new"     name, storage type, format, variable label and value-label name
               of each new variable
     "shared"  name, variable label and value-label name of each key and
               shared variable
     "chars"   owner, name and text of the characteristics (notes included,
               unless nonotes) of the new and shared variables and of _dta
     "labels"  the value labels to define, their values ("V:" + name) and
               texts ("T:" + name) */
void _cmerge_meta_collect(string rowvector newvars, string rowvector shared,
    string rowvector labels, real scalar nonotes)
{
    transmorphic A
    string matrix N, K, C
    string rowvector owners
    string colvector names, text
    real colvector values
    real scalar j, i, at
    pointer(string colvector) rowvector P
    pointer() scalar p

    A = asarray_create()
    N = J(cols(newvars), 5, "")
    for (j = 1; j <= cols(newvars); j++) {
        N[j, 1] = newvars[j]
        N[j, 2] = st_vartype(newvars[j])
        N[j, 3] = st_varformat(newvars[j])
        N[j, 4] = st_varlabel(newvars[j])
        N[j, 5] = st_varvaluelabel(newvars[j])
    }
    K = J(cols(shared), 3, "")
    for (j = 1; j <= cols(shared); j++) {
        K[j, 1] = shared[j]
        K[j, 2] = st_varlabel(shared[j])
        K[j, 3] = st_varvaluelabel(shared[j])
    }
    owners = (newvars, shared, "_dta")
    P = J(1, cols(owners), NULL)
    at = 0
    for (j = 1; j <= cols(owners); j++) {
        P[j] = &(st_dir("char", owners[j], "*"))
        at = at + rows(*P[j])
    }
    C = J(at, 3, "")
    at = 0
    for (j = 1; j <= cols(owners); j++) {
        names = *P[j]
        for (i = 1; i <= rows(names); i++) {
            if (nonotes) {
                if (regexm(names[i], "^note[0-9]+$")) continue
            }
            at++
            C[at, 1] = owners[j]
            C[at, 2] = names[i]
            C[at, 3] = st_global(owners[j] + "[" + names[i] + "]")
        }
    }
    for (j = 1; j <= cols(labels); j++) {
        st_vlload(labels[j], values, text)
        asarray(A, "V:" + labels[j], values)
        asarray(A, "T:" + labels[j], text)
    }
    asarray(A, "new", N)
    asarray(A, "shared", K)
    asarray(A, "chars", at ? C[|1, 1 \ at, 3|] : J(0, 3, ""))
    asarray(A, "labels", labels)
    rmexternal("_cmerge_M")
    p = crexternal("_cmerge_M")
    *p = A
}

/* Run in the master. Creates the new variables and those named in marks
   (byte), without filling them when nofill (the plugin writes every row of
   each), and applies what _cmerge_meta_collect kept: value labels the master
   does not define; formats, labels and characteristics of the new variables;
   for the key and shared variables and _dta the using notes and the
   characteristics the master does not have; and, under update, the using
   variable label and value-label name of a variable without one (as merge does
   with nolabel too, which leaves out only the definitions). */
void _cmerge_meta_apply(string rowvector marks, real scalar nofill, real scalar update)
{
    transmorphic A, isnewvar
    string matrix N, K, C
    string rowvector labels
    string colvector notes, have
    string scalar owner, name, count
    real scalar j, i, n, isnew, k, n0, h, last
    pointer() scalar p

    p = findexternal("_cmerge_M")
    if (p == NULL) _error(3498, "cmerge: the using metadata are gone")
    A = *p
    labels = asarray(A, "labels")
    for (j = 1; j <= cols(labels); j++) {
        if (st_vlexists(labels[j])) continue
        _cmerge_labels_define(labels[j], asarray(A, "V:" + labels[j]), asarray(A, "T:" + labels[j]))
    }
    N = asarray(A, "new")
    if (rows(N) + cols(marks)) {
        (void) st_addvar((N[., 2]', J(1, cols(marks), "byte")), (N[., 1]', marks), nofill)
    }
    isnewvar = asarray_create()
    for (j = 1; j <= rows(N); j++) {
        asarray(isnewvar, N[j, 1], 1)
        st_varformat(N[j, 1], N[j, 3])
        st_varlabel(N[j, 1], N[j, 4])
        if (N[j, 5] != "") st_varvaluelabel(N[j, 1], N[j, 5])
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
        last = i
        while (last < rows(C)) {
            if (C[last + 1, 1] != owner) break
            last++
        }
        /* As merge adds them, so that Stata lists them in the same order: the
           characteristics that are not notes first, in the using data's order
           (one the master has stays), then the notes by number, without gaps
           and without those whose text the master's own notes hold, then
           their count */
        notes = J(n, 1, "")
        for (j = i; j <= last; j++) {
            name = C[j, 2]
            if (regexm(name, "^note[0-9]+$")) {
                // a note beyond the count is not one for merge
                k = strtoreal(substr(name, 5, .))
                if (k >= 1 & k <= n) notes[k] = C[j, 3]
                continue
            }
            if (isnew) st_global(owner + "[" + name + "]", C[j, 3])
            else if (st_global(owner + "[" + name + "]") == "") st_global(owner + "[" + name + "]", C[j, 3])
        }
        if (n) {
            count = st_global(owner + "[note0]")
            n0 = (isnew | count == "" ? 0 : strtoreal(count))
            // merge adds none to a master whose count is no whole number
            if (n0 >= . | n0 < 0 | n0 != trunc(n0)) {
                i = last + 1
                continue
            }
            have = J(n0, 1, "")
            for (h = 1; h <= n0; h++) have[h] = st_global(owner + "[note" + strofreal(h) + "]")
            k = n0
            for (h = 1; h <= n; h++) {
                if (notes[h] == "") continue
                if (anyof(have, notes[h])) continue
                k++
                st_global(owner + "[note" + strofreal(k) + "]", notes[h])
            }
            if (k != n0 | count == "") st_global(owner + "[note0]", strofreal(k))
        }
        i = last + 1
    }
    if (update) {
        K = asarray(A, "shared")
        for (j = 1; j <= rows(K); j++) {
            if (K[j, 2] != "" & st_varlabel(K[j, 1]) == "") st_varlabel(K[j, 1], K[j, 2])
            if (K[j, 3] == "") continue
            if (!st_isnumvar(K[j, 1])) continue
            /* label values, unlike st_varvaluelabel(), also widens the
               display format to the longest label, as merge does */
            if (st_varvaluelabel(K[j, 1]) == "") {
                stata("capture label values " + K[j, 1] + " " + K[j, 3])
            }
        }
    }
    rmexternal("_cmerge_M")
}

/* Option force, run in the using data: replace variable v by a missing one of
   the master's storage type. It keeps its variable label, notes and
   characteristics, which merge copies; a value label is left out, as the
   string side cannot hold one. */
void _cmerge_force_missing(string scalar v, string scalar type)
{
    string scalar label
    string colvector names, text
    real scalar i

    label = st_varlabel(v)
    names = st_dir("char", v, "*")
    text = J(rows(names), 1, "")
    for (i = 1; i <= rows(names); i++) text[i] = st_global(v + "[" + names[i] + "]")
    st_dropvar(v)
    (void) st_addvar(type, v)
    st_varlabel(v, label)
    // Stata lists the characteristic set last first: keep their order
    for (i = rows(names); i >= 1; i--) st_global(v + "[" + names[i] + "]", text[i])
}

/* What _ctools_strw sets for every variable in memory, in one pass (its macro
   loop grows with the square of their number) */
void _cmerge_strw()
{
    string rowvector widths
    string scalar type
    real scalar j

    widths = J(1, st_nvar(), "0")
    for (j = 1; j <= st_nvar(); j++) {
        type = st_vartype(j)
        if (substr(type, 1, 3) == "str" & type != "strL") widths[j] = substr(type, 4, .)
    }
    st_local("__ctools_strw", invtokens(widths, ","))
}
/* The variables of the template _cmerge_template saves (the current data):
   names, storage types, display formats, variable labels and value-label
   names, kept in an external for _cmerge_tpl_addvars and
   _cmerge_tpl_meta_apply */
void _cmerge_tpl_meta_save()
{
    real scalar k, j
    string matrix M
    pointer(string matrix) scalar p

    k = st_nvar()
    M = J(k, 5, "")
    for (j = 1; j <= k; j++) {
        M[j, 1] = st_varname(j)
        M[j, 2] = st_vartype(j)
        M[j, 3] = st_varformat(j)
        M[j, 4] = st_varlabel(j)
        M[j, 5] = st_varvaluelabel(j)
    }
    if ((p = findexternal("_cmerge_tpl_meta")) == NULL) p = crexternal("_cmerge_tpl_meta")
    *p = M
}

/* 1 in local __cm_nofill when the template's variables can be created in the
   master without filling them: none is a strL */
void _cmerge_tpl_check()
{
    pointer(string matrix) scalar p

    p = findexternal("_cmerge_tpl_meta")
    st_local("__cm_nofill", p == NULL ? "0" :
        (rows(*p) == 0 ? "0" : (anyof((*p)[., 2], "strL") ? "0" : "1")))
}

/* Add the template's variables to the master, in its order, without filling
   them (append would fill them, a pass over every observation; the plugin
   writes every row of each). append then adds no variable but brings the
   characteristics, notes, _dta characteristics and value-label definitions
   it brings for new ones */
void _cmerge_tpl_addvars()
{
    pointer(string matrix) scalar p

    p = findexternal("_cmerge_tpl_meta")
    (void) st_addvar((*p)[., 2]', (*p)[., 1]', 1)
}

/* What append does not bring for a variable the master already has: the
   display format, variable label and value-label name */
void _cmerge_tpl_meta_apply()
{
    pointer(string matrix) scalar p
    real scalar j

    p = findexternal("_cmerge_tpl_meta")
    for (j = 1; j <= rows(*p); j++) {
        st_varformat((*p)[j, 1], (*p)[j, 3])
        st_varlabel((*p)[j, 1], (*p)[j, 4])
        if ((*p)[j, 5] != "") st_varvaluelabel((*p)[j, 1], (*p)[j, 5])
    }
}

void _cmerge_shared_flags(string rowvector keepusing, string rowvector master_vars)
{
    real scalar i, j, n_ku, n_mv, is_shared
    string scalar result, vname
    transmorphic A

    n_ku = cols(keepusing)
    n_mv = cols(master_vars)

    /* Build associative array for O(1) lookup */
    A = asarray_create()
    for (j = 1; j <= n_mv; j++) {
        asarray(A, master_vars[j], 1)
    }

    /* Check each keepusing var against the hash */
    result = ""
    for (i = 1; i <= n_ku; i++) {
        is_shared = asarray_contains(A, keepusing[i]) ? 1 : 0
        result = result + (i > 1 ? " " : "") + strofreal(is_shared)
    }

    st_local("shared_var_flags", result)
}

/* Characteristics of evarname ev (a variable or _dta), kept in the globals
   <p>n (the names) and <p>1, <p>2, ... (the values) */
void _cmerge_chars_record(string scalar ev, string scalar p)
{
    string colvector names
    real scalar i

    names = st_dir("char", ev, "*")
    st_global(p + "n", invtokens(names'))
    for (i = 1; i <= rows(names); i++) {
        st_global(p + strofreal(i), st_global(ev + "[" + names[i] + "]"))
    }
}

/* Put back the characteristics _cmerge_chars_record kept: drop the ones added
   since and rewrite the ones whose values changed */
void _cmerge_char_add(string scalar v, string scalar name, string scalar value)
{
    if (st_global(v+"["+name+"]")=="") st_global(v+"["+name+"]",value)
}

void _cmerge_chars_restore(string scalar ev, string scalar p)
{
    string rowvector old
    string colvector now
    string scalar value
    real scalar i

    old = tokens(st_global(p + "n"))
    now = st_dir("char", ev, "*")
    for (i = 1; i <= rows(now); i++) {
        if (!anyof(old, now[i])) st_global(ev + "[" + now[i] + "]", "")
    }
    for (i = 1; i <= cols(old); i++) {
        value = st_global(p + strofreal(i))
        if (st_global(ev + "[" + old[i] + "]") != value) {
            st_global(ev + "[" + old[i] + "]", value)
        }
    }
}

/* Append the using notes of shared variable v, kept in locals <prefix>1 ..
   <prefix>n, as merge does: a deleted note is skipped, and so is a note whose
   text the master's own notes of v already hold (repeats among the using notes
   are kept). A master whose number of notes, note0, is no whole number gets none */
void _cmerge_notes_append(string scalar v, string scalar prefix, real scalar n)
{
    real scalar n0, k, j, h
    string colvector have
    string scalar note, count

    count = st_global(v + "[note0]")
    n0 = (count == "" ? 0 : strtoreal(count))
    if (n0 >= . | n0 < 0 | n0 != trunc(n0)) return
    have = J(n0, 1, "")
    for (h = 1; h <= n0; h++) have[h] = st_global(v + "[note" + strofreal(h) + "]")
    k = n0
    for (j = 1; j <= n; j++) {
        note = st_local(prefix + strofreal(j))
        if (note == "" | anyof(have, note)) continue
        k++
        st_global(v + "[note" + strofreal(k) + "]", note)
    }
    if (k != n0 | count == "") st_global(v + "[note0]", strofreal(k))
}

/* 1 in local __cm_alias when a variable is a frame alias (Stata 18), which a
   .dta cannot hold */
void _cmerge_any_alias()
{
    real scalar j, any

    any = 0
    for (j = 1; j <= st_nvar() & !any; j++) any = st_isalias(st_varname(j))
    st_local("__cm_alias", strofreal(any))
}

/* Option tempdta: what use replaces besides the data. The display formats,
   variable labels, value-label names, characteristics (notes included) and
   value-label definitions of the dataset in memory, kept in externals for
   _cmerge_dta_meta_restore */
void _cmerge_dta_meta_save()
{
    real scalar k, j, i
    string matrix V, C
    string colvector cn, labs, text
    string scalar owner
    real colvector values
    transmorphic A
    pointer() scalar p

    k = st_nvar()
    V = J(k, 4, "")
    for (j = 1; j <= k; j++) {
        V[j, 1] = st_varname(j)
        V[j, 2] = st_varformat(j)
        V[j, 3] = st_varlabel(j)
        V[j, 4] = st_varvaluelabel(j)
    }
    C = J(0, 3, "")
    for (j = 0; j <= k; j++) {
        owner = j ? V[j, 1] : "_dta"
        cn = st_dir("char", owner, "*")
        for (i = 1; i <= rows(cn); i++) {
            C = C \ (owner, cn[i], st_global(owner + "[" + cn[i] + "]"))
        }
    }
    stata("quietly label dir")
    labs = tokens(st_global("r(names)"))'
    A = asarray_create()
    for (i = 1; i <= rows(labs); i++) {
        st_vlload(labs[i], values, text)
        asarray(A, labs[i], (strofreal(values, "%21.0g"), text))
    }
    rmexternal("__cmerge_meta_V")
    rmexternal("__cmerge_meta_C")
    rmexternal("__cmerge_meta_L")
    rmexternal("__cmerge_meta_A")
    p = crexternal("__cmerge_meta_V")
    *p = V
    p = crexternal("__cmerge_meta_C")
    *p = C
    p = crexternal("__cmerge_meta_L")
    *p = labs
    p = crexternal("__cmerge_meta_A")
    *p = A
}

/* Put back what _cmerge_dta_meta_save kept, after use loaded the merged data
   (the same variables, in the same order) */
void _cmerge_dta_meta_restore()
{
    real scalar j, i
    string matrix V, C, M
    string colvector labs
    transmorphic A

    V = *findexternal("__cmerge_meta_V")
    C = *findexternal("__cmerge_meta_C")
    labs = *findexternal("__cmerge_meta_L")
    A = *findexternal("__cmerge_meta_A")
    if (rows(V) != st_nvar()) _error(3200, "cmerge: the merged data do not match")
    for (i = 1; i <= rows(labs); i++) {
        M = asarray(A, labs[i])
        if (rows(M)) _cmerge_labels_define(labs[i], strtoreal(M[., 1]), M[., 2])
    }
    for (j = 1; j <= rows(V); j++) {
        if (st_varname(j) != V[j, 1]) _error(3200, "cmerge: the merged data do not match")
        st_varformat(j, V[j, 2])
        st_varlabel(j, V[j, 3])
        if (V[j, 4] != "") st_varvaluelabel(j, V[j, 4])
    }
    for (i = 1; i <= rows(C); i++) st_global(C[i, 1] + "[" + C[i, 2] + "]", C[i, 3])
    rmexternal("__cmerge_meta_V")
    rmexternal("__cmerge_meta_C")
    rmexternal("__cmerge_meta_L")
    rmexternal("__cmerge_meta_A")
}
end

program define cmerge, rclass
    * The pre-11 syntax (merge [varlist] using f1 [f2 ...], unique ...) has no
    * match type: merge hands it to merge_10, its own implementation of that
    * syntax, and so does cmerge, through merge, unchanged.
    gettoken __cm_mtype : 0, parse(" ,")
    if !strpos(`"`__cm_mtype'"', ":") & `"`__cm_mtype'"' != "" {
        version `=_caller()': merge `0'
        return add
        exit
    }
    * Parse once, before any temporary keys, sample variables or undo state.
    _cmerge_mode `0'
    if "`mode'" == "merge" {
        version `=_caller()': merge `native'
        return add
        exit
    }
    * merge's behavior depends on the caller's version (strL fallback below)
    global CTOOLS_cmerge_caller = _caller()
    global CTOOLS_cmerge_assert_failed
    version 14.1
    local caller_frame ""
    if c(stata_version) >= 16 local caller_frame "`c(frame)'"
    * By default a failed or interrupted merge leaves the master as it was
    * without a snapshot of the whole dataset: _cmerge_impl records what it is
    * about to change (_cmerge_record), the plugin keeps a copy of every master
    * observation before it overwrites one, and _cmerge_rollback undoes both.
    * The few paths that need a snapshot keep it in memory, in this frame.
    * Option snapshot preserves the whole dataset instead (on disk once it
    * exceeds c(max_preservemem)); option fast keeps no copy at all.
    tempname snapframe
    * Stata keeps e(sample) in a hidden column that merge moves with each
    * master observation (0 on using-only ones) but the plugin cannot reach.
    * When it is set, hold the estimates, which turns the column into a master
    * variable that the merge carries, and unhold them afterwards. (Hold's copy
    * option would rewrite the column twice; see csort.ado.)
    local esample : e(functions)
    local esample : list posof "sample" in esample
    if `esample' {
        tempname eshold
        tempvar esvar
    }
    * Break is recognized only inside _cmerge_impl.
    nobreak {
        macro drop CTOOLS_cmu_* CTOOLS_cmerge_plugin
        global CTOOLS_cmerge_snapframe `snapframe'
        if `esample' _estimates hold `eshold', restore varname(`esvar')
        if "`mode'" == "snapshot" preserve
        * The last committed merge's diagnostics are public to the path
        * checks and benchmarks. Replace them on commit, but restore them
        * if the merge rolls back. The duplicate-key flag is scratch only.
        tempname nonunique
        capture scalar `nonunique' = scalar(_cmerge_nonunique)
        local hadnonunique = !_rc
        local previous : all scalars "_cmerge_*"
        _ctools_protect cmerge
        capture noisily break _cmerge_impl `0'
        local rc = _rc
        if !`rc' | (`rc' == 9 & "$CTOOLS_cmerge_assert_failed" == "1") {
            if "`__ct_saved'" != "" mata: mata drop `__ct_saved'
            if `hadnonunique' scalar _cmerge_nonunique = scalar(`nonunique')
        }
        global CTOOLS_cmerge_caller
        if "`caller_frame'" != "" frame change `caller_frame'
        * Like merge, a failed assert() leaves the merged result in memory
        if `rc' == 9 & "$CTOOLS_cmerge_assert_failed" == "1" {
            global CTOOLS_cmerge_assert_failed
            _cmerge_commit
            if "`mode'" == "snapshot" restore, not
            if `esample' _cmerge_esample `eshold' `esvar'
            * The failed assertion retains the merged data, including any
            * direct plugin updates that Stata did not see.
            mata: st_updata(1)
            exit 9
        }
        global CTOOLS_cmerge_assert_failed
        if `rc' {
            _cmerge_rollback
            capture mata: rmexternal("_cmerge_M"); rmexternal("_cmerge_tpl_meta")
            if "`mode'" == "snapshot" restore
            if `esample' _cmerge_esample `eshold' `esvar'
            local current : all scalars "_cmerge_*"
            local created : list current - previous
            if "`created'" != "" capture scalar drop `created'
            if "`__ct_saved'" != "" _ctools_protect restore `__ct_saved'
            exit `rc'
        }
        local __n2 = r(N_2)
        return add
        _cmerge_commit
        if "`mode'" == "snapshot" restore, not
        if `esample' _cmerge_esample `eshold' `esvar' `__n2'
    }
end

* Unhold the estimates cmerge held, with e(sample) taken from the master
* variable the merge carried: 0 on using-only observations, as merge leaves
* them. Without that variable (option fast after a failure) the estimates
* return with an empty e(sample).
program define _cmerge_esample
    args hold var n2
    capture confirm variable `var', exact
    if !_rc & "`n2'" != "0" {
        quietly count if missing(`var')
        if r(N) quietly replace `var' = 0 if missing(`var')
    }
    _estimates unhold `hold'
end

* The undo mode requested in cmerge's options: local mode in the caller is
* snapshot, fast, merge (use the original command) or empty (the default).
program define _cmerge_mode
    gettoken lhs 0 : 0, parse(",")
    syntax [, SNAPshot FAST COMPAT(string) *]
    if "`compat'" != "" {
        if "`compat'" != "merge" | "`snapshot'`fast'" != "" error 198
        c_local mode merge
        c_local native `"`lhs', `options'"'
        exit
    }
    if "`snapshot'" != "" & "`fast'" != "" {
        di as error "options snapshot and fast may not be combined"
        exit 198
    }
    c_local mode `snapshot'`fast'
end

* Record what _cmerge_impl is about to change in the master, for
* _cmerge_rollback: the observation and variable counts (new variables and
* observations are only ever added at the end), the sort marker, c(changed),
* the value-label names, the storage types and formats of the variables to be
* promoted, and the value labels and characteristics (notes included) of the
* shared variables and of _dta (append copies the using file's).
program define _cmerge_record
    syntax [, Promote(string) Shared(string)]
    macro drop CTOOLS_cmu_*
    global CTOOLS_cmu_N = _N
    global CTOOLS_cmu_k = c(k)
    global CTOOLS_cmu_sortedby : sortedby
    global CTOOLS_cmu_changed = c(changed)
    quietly label dir
    global CTOOLS_cmu_labels `r(names)'
    local i = 0
    foreach v of local promote {
        local ++i
        global CTOOLS_cmu_pv`i' `v'
        global CTOOLS_cmu_pt`i' : type `v'
        global CTOOLS_cmu_pf`i' : format `v'
    }
    global CTOOLS_cmu_np = `i'
    local i = 0
    foreach v of local shared {
        local ++i
        global CTOOLS_cmu_sv`i' `v'
        global CTOOLS_cmu_sl`i' : value label `v'
        mata: st_global("CTOOLS_cmu_svl`i'", st_varlabel(st_local("v")))
        mata: _cmerge_chars_record("`v'", "CTOOLS_cmu_c`i'_")
    }
    global CTOOLS_cmu_ns = `i'
    mata: _cmerge_chars_record("_dta", "CTOOLS_cmu_d_")
    global CTOOLS_cmu_active 1
end

* Undo a failed or interrupted merge (called by cmerge under nobreak). The
* plugin first rewrites the original observations if it holds them; then the
* added observations, variables and value labels go, and the recorded types,
* formats, value labels, characteristics, sort marker and c(changed) return.
* A path that kept an in-memory snapshot frame is restored from it instead.
* Without either (failure before any change, or option fast) only the
* plugin's state is freed.
program define _cmerge_rollback
    local active = "$CTOOLS_cmu_active" != ""
    if `active' {
        local N0 = $CTOOLS_cmu_N
        local k0 = $CTOOLS_cmu_k
    }
    if "$CTOOLS_cmerge_plugin" != "" {
        * Observations first, while the original variables still have their
        * positions and the storage types the plugin copied them with
        local vars ""
        if `active' {
            if _N < `N0' quietly set obs `N0'
            if `k0' > 0 mata: st_local("vars", invtokens(st_varname(1..`k0')))
        }
        capture program ctools_plugin, plugin using("$CTOOLS_cmerge_plugin")
        local unchanged = cond(`active', "", " unchanged")
        capture noisily plugin call ctools_plugin `vars', "cmerge rollback`unchanged'"
        if _rc di as error "cmerge: the master observations could not be restored"
    }
    if c(stata_version) >= 16 {
        capture confirm frame $CTOOLS_cmerge_snapframe
        if !_rc {
            frame copy $CTOOLS_cmerge_snapframe `c(frame)', replace
            frame drop $CTOOLS_cmerge_snapframe
        }
    }
    if `active' {
        if _N > `N0' quietly drop in `=`N0'+1'/l
        if c(k) > `k0' {
            mata: st_local("added", invtokens(st_varname((`k0'+1)..st_nvar())))
            drop `added'
        }
        forvalues i = 1/$CTOOLS_cmu_np {
            local v ${CTOOLS_cmu_pv`i'}
            capture noisily recast ${CTOOLS_cmu_pt`i'} `v'
            format `v' ${CTOOLS_cmu_pf`i'}
        }
        quietly label dir
        local now `r(names)'
        local before $CTOOLS_cmu_labels
        local added : list now - before
        if "`added'" != "" label drop `added'
        forvalues i = 1/$CTOOLS_cmu_ns {
            local v ${CTOOLS_cmu_sv`i'}
            if "`: value label `v''" != "${CTOOLS_cmu_sl`i'}" {
                label values `v' ${CTOOLS_cmu_sl`i'}
            }
            mata: st_varlabel(st_local("v"), st_global("CTOOLS_cmu_svl`i'"))
            mata: _cmerge_chars_restore("`v'", "CTOOLS_cmu_c`i'_")
        }
        mata: _cmerge_chars_restore("_dta", "CTOOLS_cmu_d_")
        local sortedby $CTOOLS_cmu_sortedby
        if "`: sortedby'" != "`sortedby'" {
            if "`sortedby'" != "" sort `sortedby', stable
            else _ctools_unsort
        }
        mata: st_updata($CTOOLS_cmu_changed)
    }
    macro drop CTOOLS_cmu_* CTOOLS_cmerge_plugin CTOOLS_cmerge_snapframe
end

* Release what the plugin and any snapshot frame hold for a merge that stands
* (success, or a failed assert(), whose merged result stays in memory).
program define _cmerge_commit
    if "$CTOOLS_cmerge_plugin" != "" {
        capture program ctools_plugin, plugin using("$CTOOLS_cmerge_plugin")
        capture plugin call ctools_plugin, "cmerge commit"
    }
    if c(stata_version) >= 16 & "$CTOOLS_cmerge_snapframe" != "" {
        capture frame drop $CTOOLS_cmerge_snapframe
    }
    macro drop CTOOLS_cmu_* CTOOLS_cmerge_plugin CTOOLS_cmerge_snapframe
end

program define _cmerge_impl, rclass
    version 14.1
    local __cmdline `"`0'"'

    * Check observation limit (Stata plugin API limitation)
    if _N > 2147483647 {
        di as error "ctools does not support datasets exceeding 2^31 (2.147 billion) observations"
        di as error "This is a limitation of Stata's plugin API"
        exit 920
    }

    * Parse merge type and key variables
    gettoken merge_type 0 : 0, parse(" ")
    local __cm_orig_type "`merge_type'"
    * merge's spellings with n for m
    if "`merge_type'" == "1:n" local merge_type "1:m"
    else if "`merge_type'" == "n:1" local merge_type "m:1"
    else if inlist("`merge_type'", "n:n", "n:m", "m:n") local merge_type "m:m"

    * Validate merge type
    local merge_code = -1
    if "`merge_type'" == "1:1" {
        local merge_code = 0
    }
    else if "`merge_type'" == "m:1" {
        local merge_code = 1
    }
    else if "`merge_type'" == "1:m" {
        local merge_code = 2
    }
    else if "`merge_type'" == "m:m" {
        local merge_code = 3
    }
    else {
        * merge's message and return code
        di as smcl as error "{bf:merge `merge_type'}:  invalid merge type"
        di as smcl as error "{p 4 4 2}"
        if "`merge_type'" == "_n" {
            di as smcl as error "for a sequential merge,specify {bf:1:1 _n}"
        }
        else {
            di as smcl as error "merge types are {bf:1:1}, {bf:1:m},"
            di as smcl as error "{bf:m:1}, or {bf:m:m}"
        }
        di as smcl as error "{p_end}"
        exit 198
    }

    * Check for _n merge (merge by observation number)
    gettoken first_token rest : 0, parse(" ")
    local merge_by_n = 0
    if "`first_token'" == "_n" {
        * Validate: _n only valid with 1:1 merge
        if "`merge_type'" != "1:1" {
            * merge's message
            local __cm_orig = cond("`__cm_orig_type'" != "", "`__cm_orig_type'", "`merge_type'")
            di as smcl as err "{bf:`__cm_orig' _n} invalid"
            di as smcl as err "{p 4 4 2}"
            di as smcl as err ///
            "the syntax for a sequential merge is {bf: merge 1:1 _n} ...{break}"
            di as smcl as err "the syntax for a `__cm_orig' match merge is"
            di as smcl as err "{bf:merge `__cm_orig'} {it:varlist} ..."
            di as smcl as err "{p_end}"
            exit 198
        }
        local merge_by_n = 1
        * Remove _n from 0 and continue parsing
        local 0 "`rest'"
    }

    * Parse key variables and using filename
    if `merge_by_n' {
        * For _n merge, no varlist needed
        syntax using/ [, ///
            Keep(string) ///
            ASSert(string) ///
            GENerate(name) ///
            NOGENerate ///
            KEEPUSing(string) ///
            SORTED ///
            FORCE ///
            NOREPort ///
            Verbose ///
            noLabels ///
            NONotes ///
            UPDATE ///
            REPLACE ///
            PRESERVE_order(integer 0) ///
            THReads(integer 0) ///
            SNAPshot ///
            FAST ///
            TEMPdta ///
            DEBUG ///
            ]

        * As merge: a sequential merge needs a master with variables
        if c(k) == 0 {
            di as error "no dataset in use"
            exit 3
        }
        * No key variables for _n merge
        local nolabel = cond("`labels'" != "", "nolabel", "")
        local keyvars ""
        local nkeys = 0
    }
    else {
        * Standard merge with key variables
        syntax varlist using/ [, ///
            Keep(string) ///
            ASSert(string) ///
            GENerate(name) ///
            NOGENerate ///
            KEEPUSing(string) ///
            SORTED ///
            FORCE ///
            NOREPort ///
            Verbose ///
            noLabels ///
            NONotes ///
            UPDATE ///
            REPLACE ///
            PRESERVE_order(integer 0) ///
            THReads(integer 0) ///
            SNAPshot ///
            FAST ///
            TEMPdta ///
            DEBUG ///
            ]

        * Validate key variables exist in master
        local nolabel = cond("`labels'" != "", "nolabel", "")
        local keyvars `varlist'
        local nkeys : word count `keyvars'

        if `nkeys' == 0 {
            di as error "cmerge: no key variables specified"
            exit 198
        }
    }

    * merge rejects generate() with nogenerate. Its rc is 111: merge.ado's
    * own message line (di as smcl err "{p}") fails on the undefined name
    * err, so match that rc and print the message merge meant to print.
    if "`generate'" != "" & "`nogenerate'" != "" {
        di as error "options generate() and nogenerate may not be specified together"
        exit 111
    }

    * The native command handles exceptionally wide key tuples and empty
    * masters, including sorted/assert metadata semantics.
    if `nkeys' > 32 | _N == 0 {
        local __why = cond(_N == 0, "no observations", "more than 32 key variables")
        _cmerge_native `"`macval(__cmdline)'"' "`__why'"
        return add
        exit
    }

    * verbose: wall-clock timers for the timing breakdown, from here
    local __do_timing = ("`verbose'" != "")
    if `__do_timing' {
        local __ct_elapsed91 = 0
        local __ct_elapsed92 = 0
        local __ct_elapsed93 = 0
        local __ct_elapsed94 = 0
        local __ct_elapsed95 = 0
        quietly _ctools_clock __ct_start90
        quietly _ctools_clock __ct_start91
    }

    * The C join checks the key order promised by sorted (r(5)) and the
    * uniqueness of every key group, unmatched keys included (r(459)), so
    * neither is checked here with isid, which costs a pass and a sort check
    * of its own. Merges with an empty side bypass the C join; see below.

    * Default generate variable name
    if "`generate'" == "" & "`nogenerate'" == "" {
        local generate "_merge"
    }

    * Check _merge variable doesn't already exist (exact name: _merge_prev
    * must not count as an abbreviation of _merge)
    if "`nogenerate'" == "" {
        capture confirm variable `generate', exact
        if !_rc {
            di as error "variable `generate' already exists"
            di as error "use generate() option or drop `generate' first"
            exit 110
        }
    }

    * replace performs an update, so merge requires update with it
    if "`replace'" != "" & "`update'" == "" {
        di as err "option {bf:replace} not allowed"
        di as err "{p 4 4 2}"
        di as err "option {bf:replace} requires you also specify"
        di as err "option {bf:update}, thus demonstrating your"
        di as err "understanding that an update will be performed"
        di as err "{p_end}"
        exit 198
    }

    * keep() and assert() take merge's result words or the codes 1-5
    * (validated before any data manipulation)
    local keep_codes ""
    if "`keep'" != "" _cmerge_results keep_codes : `keep'
    local assert_codes ""
    if "`assert'" != "" _cmerge_results assert_codes : `assert'

    * Validate using file exists (skip check for web URLs)
    local is_url = 0
    if substr(`"`using'"', 1, 7) == "http://" | substr(`"`using'"', 1, 8) == "https://" {
        local is_url = 1
    }
    if !`is_url' {
        capture confirm file `"`using'"'
        if _rc {
            capture confirm file `"`using'.dta"'
            if _rc {
                di as error `"file `using' not found"'
                exit 601
            }
            local using `"`using'.dta"'
        }
    }

    * Get variable types for key variables in master (skip for _n merge)
    local master_keytypes ""
    if !`merge_by_n' {
        foreach var of local keyvars {
            capture confirm string variable `var'
            if !_rc {
                local master_keytypes "`master_keytypes' str"
            }
            else {
                local master_keytypes "`master_keytypes' num"
            }
        }
    }

    * Store master dataset info BEFORE any modifications
    local master_nobs = _N
    local master_nvars = c(k)
    unab master_varlist : _all
    quietly label dir
    local __master_labels `r(names)'
    local master_storage_types ""
    foreach var of local master_varlist {
        local storage : type `var'
        local master_storage_types `master_storage_types' `storage'
    }

    * The plugin cannot write strL values through the SPI: merges involving
    * strL variables run through merge itself (checked before any data are
    * changed), or with option tempdta through a temporary .dta that the
    * plugin writes and use loads. A frame alias variable (Stata 18) cannot go
    * in a .dta.
    local __dta 0
    local __dta_ok = "`tempdta'" != ""
    if `__dta_ok' & c(stata_version) >= 18 & c(k) > 0 {
        mata: _cmerge_any_alias()
        if `__cm_alias' local __dta_ok 0
    }
    if `: list posof "strL" in master_storage_types' {
        if !`__dta_ok' {
            _cmerge_native `"`__cmdline'"' "strL variables"
            return add
            exit
        }
        local __dta 1
    }

    * Allow empty master - will just add using-only observations

    * Get master key variable indices (1-based) using Mata - skip for _n merge
    local master_key_indices ""
    local master_sorted = 0
    if !`merge_by_n' {
        * Use Mata st_varindex() for O(1) lookup instead of O(n*m) nested loops
        mata: st_local("master_key_indices", invtokens(strofreal(st_varindex(tokens(st_local("keyvars"))))))
        * Verify all keys found (check for missing values from st_varindex)
        local n_found : word count `master_key_indices'
        if `n_found' != `nkeys' {
            di as error "cmerge: not all key variables found in master"
            exit 111
        }
        * Check for any zeros (variable not found)
        foreach idx of local master_key_indices {
            if `idx' == . {
                di as error "cmerge: not all key variables found in master"
                exit 111
            }
        }

        * Check if master is already sorted on key variables
        * This allows skipping the sort step in the C plugin
        local sortedby : sortedby
        if "`sortedby'" != "" {
            * Check if keyvars are a prefix of sortedby
            local master_sorted = 1
            local i = 1
            foreach k of local keyvars {
                local s : word `i' of `sortedby'
                if "`k'" != "`s'" {
                    local master_sorted = 0
                    continue, break
                }
                local ++i
            }
        }
    }
    else {
        * For _n merge, data is implicitly "sorted" by row number
        local master_sorted = 1
    }

    * Load the platform-appropriate ctools plugin (cached after first load)
    _ctools_load
    * Stata scopes plugin registrations to the calling ado program.
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    capture confirm number 0
    * Lets cmerge free or roll back what the plugin holds for this merge
    global CTOOLS_cmerge_plugin "`__ctools_plugin'"

    * =========================================================================
    * Phase 1: Load using dataset - ONLY key + keepusing vars
    * =========================================================================

    * Use frames (Stata 16+) for faster context switching vs preserve/restore
    * Frames avoid copying the entire master dataset twice
    local __use_frames = 0
    tempname __using_frame
    local __master_frame ""
    if c(stata_version) >= 16 & "$CTOOLS_cmerge_noframes" != "1" {
        local __master_frame "`c(frame)'"
        capture frame create `__using_frame'
        if _rc == 0 {
            local __use_frames = 1
        }
    }

    * A format 118 or 119 file on disk is read by the plugin itself. describe
    * writes its description, a .dta without observations: what follows looks
    * up names, storage types, the sort order, labels and characteristics in
    * that, and load_using decodes the wanted columns of the file's records.
    local __cm_file 0
    local __udata `"`macval(using)'"'
    if `__use_frames' & !`is_url' {
        tempfile __cm_tpl
        local __cm_path `"`macval(using)'"'
        local __cm_home : environment HOME
        capture plugin call ctools_plugin, "cmerge describe"
        if !_rc & "`cm_route'" == "file" {
            local __cm_file 1
            local __udata `"`__cm_tpl'"'
        }
    }
    if `__use_frames' {
        * Load using data into separate frame (master stays in its caller frame)
        * If keepusing specified, load only key + keepusing vars (much faster for wide datasets)
        if "`keepusing'" != "" & !`merge_by_n' {
            frame `__using_frame': _ctools_use `"`__udata'"' "`keyvars'" `"`keepusing'"'
            if `__cm_file' {
                * Without observations use takes the variables in the order of
                * the list; merge has them in the file's
                frame `__using_frame' {
                    unab __cm_kept : *
                    qui use `"`__udata'"', clear
                    qui keep `__cm_kept'
                }
            }
        }
        else {
            frame `__using_frame': qui use `"`__udata'"', clear
        }
        frame change `__using_frame'
    }
    else {
        * Fallback: preserve/restore for Stata < 16
        preserve
        if "`keepusing'" != "" & !`merge_by_n' {
            _ctools_use `"`using'"' "`keyvars'" `"`keepusing'"'
        }
        else {
            qui use `"`using'"', clear
        }
    }

    local __cm_un = _N
    if `__cm_file' local __cm_un `cm_nobs'
    if `__cm_un' > 2147483647 {
        if `__use_frames' {
            frame change `__master_frame'
            frame drop `__using_frame'
        }
        else restore
        di as error "cmerge: using data exceed the plugin row limit. Use compat(merge)."
        exit 920
    }
    * Check key variables exist in using (skip for _n merge)
    if !`merge_by_n' {
        foreach var of local keyvars {
            capture confirm variable `var', exact
            if _rc {
                di as error "cmerge: key variable `var' not found in using dataset"
                if `__use_frames' {
                    frame change `__master_frame'
                    frame drop `__using_frame'
                }
                else {
                    restore
                }
                exit 111
            }
        }

        * Empty-master merges bypass the C join and still need uniqueness checks.
        if inlist(`merge_code', 0, 1) & _N > 0 & `master_nobs' == 0 {
            capture isid `keyvars', missok
            if _rc {
                di as error plural(`: word count `keyvars'', "variable") " `keyvars' " cond(`: word count `keyvars'' == 1, "does", "do") " not uniquely identify observations in the using data"
                if `__use_frames' {
                    frame change `__master_frame'
                    frame drop `__using_frame'
                }
                else restore
                exit 459
            }
        }

        * Validate key variable types match
        local i = 1
        foreach var of local keyvars {
            local master_type : word `i' of `master_keytypes'
            capture confirm string variable `var'
            if !_rc {
                local using_type "str"
            }
            else {
                local using_type "num"
            }

            if "`master_type'" != "`using_type'" {
                * merge's message, with both storage types
                local __kpos : list posof "`var'" in master_varlist
                local __kmt : word `__kpos' of `master_storage_types'
                local __kut : type `var'
                di as error "key variable `var' is `__kmt' in master but `__kut' in using data"
                di as error "{p 4 4 2}Each key variable (on which observations are matched) must be of the same generic type in the master and using datasets.  Same generic type means both numeric or both string.{p_end}"
                if `__use_frames' {
                    frame change `__master_frame'
                    frame drop `__using_frame'
                }
                else restore
                exit 106
            }
            local ++i
        }
    }

    * Using keys or kept variables stored as strL: run through merge itself
    local __using_strl = 0
    foreach var of varlist _all {
        if "`: type `var''" == "strL" local __using_strl = 1
    }
    if `__using_strl' & !`__dta_ok' {
        if `__use_frames' {
            frame change `__master_frame'
            frame drop `__using_frame'
        }
        else restore
        _cmerge_native `"`__cmdline'"' "strL variables"
        return add
        exit
    }
    if `__using_strl' local __dta 1
    * strL columns are read by Stata (option tempdta)
    if `__using_strl' & `__cm_file' {
        local __cm_file 0
        local __udata `"`macval(using)'"'
        if "`keepusing'" != "" & !`merge_by_n' _ctools_use `"`using'"' "`keyvars'" `"`keepusing'"'
        else qui use `"`using'"', clear
    }

    * Build list of variables to keep: keys + keepusing (no keys for _n merge)
    local using_keep_vars "`keyvars'"
    local keepusing_count = 0
    local keepusing_names ""
    local keepusing_types ""

    if "`keepusing'" != "" {
        * Expand wildcard, abbreviation and range syntax against using data.
        unab keepusing : `keepusing'
        local keepusing : list uniq keepusing
        * merge adds the variables in the file's order, not the list's
        mata: st_local("keepusing", invtokens(st_varname(sort(st_varindex(tokens(st_local("keepusing")))', 1)')))
        if `merge_by_n' keep `keepusing'
        * Build concrete name/type lists
        foreach var of local keepusing {
            local using_keep_vars "`using_keep_vars' `var'"
            local keepusing_names "`keepusing_names' `var'"
            local ++keepusing_count

            * Capture type for placeholder creation (preserve original type)
            local vtype : type `var'
            local keepusing_types "`keepusing_types' `vtype'"
        }
    }
    else {
        * No keepusing specified - get all non-key variables from using
        * Include variables that exist in master (shared vars) - they'll be
        * written only for using-only rows to avoid overwriting master values
        unab all_using_vars : _all
        foreach var of local all_using_vars {
            local is_key = 0
            foreach k of local keyvars {
                if "`var'" == "`k'" {
                    local is_key = 1
                }
            }
            if !`is_key' {
                local keepusing_names "`keepusing_names' `var'"
                local ++keepusing_count

                * Capture type for placeholder creation (preserve original type)
                local vtype : type `var'
                local keepusing_types "`keepusing_types' `vtype'"
            }
        }
        local using_keep_vars "`keyvars' `keepusing_names'"
    }

    * Resolve all shared destinations, including keys for using-only rows,
    * while both input schemas are available. Recast master only after restore.
    local promote_names ""
    local promote_types ""
    * merge's notes on the master's storage types, shown before the merge:
    * first the force conversions, then the widened variables
    local __cm_force_notes ""
    local __cm_forced
    local __cm_promote_notes ""
    local numeric_types "byte int long float double"
    local schema_vars `keyvars' `keepusing_names'
    local schema_vars : list uniq schema_vars
    * In the using data's order, the order of merge's notes below
    unab __cm_uorder : _all
    local schema_vars : list __cm_uorder & schema_vars
    foreach var of local schema_vars {
        local master_pos : list posof "`var'" in master_varlist
        if `master_pos' {
            local mt : word `master_pos' of `master_storage_types'
            local ut : type `var'
            * Like merge, refuse a frame alias in the master: the plugin's
            * stores into it would have no effect
            if c(stata_version) >= 18 & `__use_frames' {
                frame `__master_frame': mata: st_local("__cm_alias", strofreal(st_isalias(st_local("var"))))
                if `__cm_alias' {
                    di as error "variable `var' is alias in master data but `ut' in using data"
                    di as error "    You could use command frunalias to recast `var' in the master data."
                    frame change `__master_frame'
                    frame drop `__using_frame'
                    exit 106
                }
            }
            local mstr = substr("`mt'",1,3) == "str"
            local ustr = substr("`ut'",1,3) == "str"
            if `mstr' != `ustr' {
                * force applies only to non-key using values: discard values
                * whose representation cannot be stored in the master type.
                local is_key : list var in keyvars
                if "`force'" == "" | `is_key' {
                    di as error "variable `var' is `mt' in master but `ut' in using data"
                    if !`is_key' {
                        di as error "{p 4 4 2}You could specify merge's force option to ignore this numeric/string mismatch.  The using variable would then be treated as if it contained numeric missing value.{p_end}"
                    }
                    if `__use_frames' {
                        frame change `__master_frame'
                        frame drop `__using_frame'
                    }
                    else restore
                    exit 106
                }
                mata: _cmerge_force_missing(st_local("var"), st_local("mt"))
                local __cm_forced `__cm_forced' `var'
                local __cm_force_notes `__cm_force_notes' `var' `ut' `mt'
                local ut "`mt'"
            }
            local target "`mt'"
            if `mstr' {
                if "`mt'" == "strL" | "`ut'" == "strL" local target "strL"
                else {
                    local width = max(real(substr("`mt'",4,.)), real(substr("`ut'",4,.)))
                    local target "str`width'"
                }
            }
            else {
                local mr : list posof "`mt'" in numeric_types
                local ur : list posof "`ut'" in numeric_types
                local rank = max(`mr', `ur')
                * float cannot exactly represent every long integer.
                if (`mr' == 3 & `ur' == 4) | (`mr' == 4 & `ur' == 3) local rank = 5
                local target : word `rank' of `numeric_types'
            }
            if "`target'" != "`mt'" {
                local promote_names `promote_names' `var'
                local promote_types `promote_types' `target'
                local __cm_promote_notes `__cm_promote_notes' `var' `mt' `target'
            }
        }
    }
    * An empty using file goes to merge below, which prints these notes itself
    if `__cm_un' == 0 {
        local __cm_force_notes
        local __cm_promote_notes
    }
    while "`__cm_force_notes'" != "" {
        gettoken __v __cm_force_notes : __cm_force_notes
        gettoken __from __cm_force_notes : __cm_force_notes
        gettoken __to __cm_force_notes : __cm_force_notes
        di as txt "(note: variable `__v' was `__from' in the using data, but will be `__to' now)"
    }
    while "`__cm_promote_notes'" != "" {
        gettoken __v __cm_promote_notes : __cm_promote_notes
        gettoken __from __cm_promote_notes : __cm_promote_notes
        gettoken __to __cm_promote_notes : __cm_promote_notes
        di as txt "(variable `__v' was `__from', now `__to' to accommodate using data's values)"
    }
    * A force conversion may have changed the using-side storage metadata.
    local keepusing_types ""
    foreach var of local keepusing_names {
        local storage : type `var'
        local keepusing_types `keepusing_types' `storage'
    }

    * Identify shared variables using Mata (O(n) vs O(n*m) nested loops)
    * A variable is shared if it exists in both master and using
    local shared_var_flags ""
    if `keepusing_count' > 0 {
        mata: _cmerge_shared_flags(tokens(st_local("keepusing_names")), tokens(st_local("master_varlist")))
    }

    local using_nobs = `__cm_un'

    * Check if using is already sorted on key variables
    local using_sorted = 0
    if !`merge_by_n' {
        local sortedby : sortedby
        if "`sortedby'" != "" {
            local using_sorted = 1
            local i = 1
            foreach k of local keyvars {
                local s : word `i' of `sortedby'
                if "`k'" != "`s'" {
                    local using_sorted = 0
                    continue, break
                }
                local ++i
            }
        }
    }
    else {
        * For _n merge, data is implicitly "sorted" by row number
        local using_sorted = 1
    }

    * =========================================================================
    * Special handling for empty datasets (handle entirely in Stata)
    * =========================================================================

    if `master_nobs' == 0 | `using_nobs' == 0 {
        if `__use_frames' {
            frame change `__master_frame'
            frame drop `__using_frame'
        }
        else restore
        _cmerge_native `"`macval(__cmdline)'"' "no observations"
        return add
        exit
    }

    * sorted, as merge: each dataset must carry a sort marker that begins
    * with the keys, even when its rows are in key order. merge checks the
    * master, then (for 1:1 and 1:m) the master's keys are unique, then the
    * using file's marker as saved (a subset load may not keep it)
    if "`sorted'" != "" & !`merge_by_n' & !`using_sorted' & `master_sorted' {
        quietly describe using `"`using'"', varlist short
        local __usort `"`r(sortlist)'"'
        local using_sorted = 1
        local i = 1
        foreach k of local keyvars {
            local s : word `i' of `__usort'
            if "`k'" != "`s'" {
                local using_sorted = 0
                continue, break
            }
            local ++i
        }
    }
    if "`sorted'" != "" & !`merge_by_n' & (!`master_sorted' | !`using_sorted') {
        if `__use_frames' {
            frame change `__master_frame'
            frame drop `__using_frame'
        }
        else restore
        if !`master_sorted' {
            di as error "master data not sorted"
            exit 5
        }
        if inlist(`merge_code', 0, 2) & _N > 1 {
            capture isid `keyvars', missok
            if _rc {
                di as error plural(`: word count `keyvars'', "variable") " `keyvars' " cond(`: word count `keyvars'' == 1, "does", "do") " not uniquely identify observations in the master data"
                exit 459
            }
        }
        di as error "using data not sorted"
        exit 5
    }

    * Get variable indices in the reduced using dataset using Mata
    local using_key_indices ""
    local using_keepusing_indices ""
    unab using_varlist : _all
    if !`merge_by_n' & `nkeys' > 0 {
        * Use Mata for O(1) key index lookup
        mata: st_local("using_key_indices", invtokens(strofreal(st_varindex(tokens(st_local("keyvars"))))))
    }
    if `keepusing_count' > 0 {
        * Use Mata for O(1) keepusing index lookup
        mata: st_local("using_keepusing_indices", invtokens(strofreal(st_varindex(tokens(st_local("keepusing_names"))))))
    }

    * The file's columns by name, keys first; under force a string column
    * against a number (or the reverse) loads as missing
    if `__cm_file' {
        if `nkeys' + `keepusing_count' == 0 {
            local __cm_file 0
            frame `__using_frame': qui use `"`using'"', clear
        }
        local __cm_file_names `keyvars'
        foreach var of local keepusing_names {
            if "`__cm_forced'" != "" {
                if `: list var in __cm_forced' local var = cond(substr("`: type `var''", 1, 3) == "str", "=s", "=n")
            }
            local __cm_file_names `__cm_file_names' `var'
        }
    }
    * Build plugin command for load_using
    local plugin_args "load_using `=cond(`__cm_file', "file", "")' `nkeys' `using_key_indices'"
    local plugin_args "`plugin_args' n_keepusing `keepusing_count'"
    * Per-variable lists go through locals: in the argument they would
    * exceed Stata's plugin-call argument length on wide data
    if `keepusing_count' > 0 {
        local __cm_ku_idx `using_keepusing_indices'
        local plugin_args "`plugin_args' keepusing_local __cm_ku_idx"
    }
    if "`verbose'" != "" {
        local plugin_args "`plugin_args' verbose"
    }
    * The sorted option is verified (r(5) if false); a sort marker found on
    * the keys is a hint: the plugin sorts if the data are not in key order
    if "`sorted'" != "" | (`using_sorted' & `merge_by_n') {
        local plugin_args "`plugin_args' sorted"
    }
    else if `using_sorted' {
        local plugin_args "`plugin_args' sorted_hint"
    }
    if `merge_by_n' {
        local plugin_args "`plugin_args' merge_by_n"
    }
    if `__dta' local plugin_args "`plugin_args' strl"

    * Build threads option string
    local threads_code ""
    if `threads' > 0 {
        local threads_code "threads(`threads')"
    }

    * End pre-plugin1 timer, start plugin1 timer
    if `__do_timing' {
        quietly _ctools_clock __ct_now
        local __ct_elapsed91 = `__ct_elapsed91' + (`__ct_now' - `__ct_start91')
        if "`__ct_elapsed92'" == "" local __ct_elapsed92 = 0
        quietly _ctools_clock __ct_start92
    }

    * Set string width metadata for flat buffer optimization
    if !`__cm_file' _ctools_strw `using_varlist'
    else local using_varlist

    * Call plugin Phase 1 with reduced varlist (using_varlist already computed)
    * debug, as merge: the command that performs the merge
    if "`debug'" != "" {
        di as txt _n "command is"
        di `"plugin call ctools_plugin `using_varlist', "cmerge `threads_code' `plugin_args'""' _n
    }
    capture noisily plugin call ctools_plugin `using_varlist', "cmerge `threads_code' `plugin_args'"
    local plugin_rc = _rc

    * End plugin1 timer
    if `__do_timing' {
        quietly _ctools_clock __ct_now
        local __ct_elapsed92 = `__ct_elapsed92' + (`__ct_now' - `__ct_start92')
    }

    if `plugin_rc' {
        di as error "cmerge: failed to load using data (error `plugin_rc')"
        if `__use_frames' {
            frame change `__master_frame'
            frame drop `__using_frame'
        }
        else {
            restore
        }
        * merge reports duplicate keys in a sorted master before an unsorted
        * using file. The plugin found the using file first, so the master
        * is checked here, on the error path only.
        if `plugin_rc' == 5 & "`sorted'" != "" & !`merge_by_n' & inlist(`merge_code', 0, 2) ///
            & `master_sorted' & _N > 1 {
            capture isid `keyvars', missok
            if _rc {
                di as error plural(`: word count `keyvars'', "variable") " `keyvars' " cond(`: word count `keyvars'' == 1, "does", "do") " not uniquely identify observations in the master data"
                exit 459
            }
        }
        exit `plugin_rc'
    }

    * Start inter-plugin timer
    if `__do_timing' {
        if "`__ct_elapsed93'" == "" local __ct_elapsed93 = 0
        quietly _ctools_clock __ct_start93
    }

    * =========================================================================
    * Phase 2: Execute merge with streaming
    * =========================================================================

    * Sub-timers for inter-plugin breakdown
    if `__do_timing' {
        local __ct_elapsed96 = 0
        local __ct_elapsed97 = 0
        local __ct_elapsed98 = 0
        if "`__ct_elapsed97'" == "" local __ct_elapsed97 = 0
        quietly _ctools_clock __ct_start97
    }

    * Build lists of new variables to create (excluding existing shared vars)
    * Use shared_var_flags (already computed) to determine which vars need creation
    local new_var_names ""
    local new_var_types ""
    local placeholder_num = 1
    foreach vtype of local keepusing_types {
        local vname : word `placeholder_num' of `keepusing_names'
        local is_shared : word `placeholder_num' of `shared_var_flags'
        if `is_shared' == 0 {
            local new_var_names "`new_var_names' `vname'"
            local new_var_types "`new_var_types' `vtype'"
        }
        local ++placeholder_num
    }
    * The plugin leaves out the results keep() drops. Only update's split of
    * the matched rows into 3, 4 and 5 is known too late for that: when
    * keep() names some of the three, Stata drops the others afterwards.
    local __keep_split 0
    local __keep_12 1 2
    if "`keep'" != "" & "`update'" != "" {
        local __c : list keep_codes - __keep_12
        local __keep_split = inlist(`: word count `__c'', 1, 2)
    }
    * Create merge variable if:
    * 1. nogenerate is not specified, OR
    * 2. keep() needs _merge for filtering (dropped later)
    local need_merge_var = 0
    local temp_merge_var = ""
    if "`nogenerate'" == "" {
        local need_merge_var = 1
        local new_var_names "`new_var_names' `generate'"
        local new_var_types "`new_var_types' byte"
    }
    else if "`keep'" != "" & (`__dta' | `__keep_split') {
        * Need temporary merge variable for keep() filtering; a tempvar
        * cannot be the name of a master variable
        local need_merge_var = 1
        tempvar temp_merge_var
        local new_var_names "`new_var_names' `temp_merge_var'"
        local new_var_types "`new_var_types' byte"
    }

    * Count new variables
    local n_new_vars : word count `new_var_names'

    * Like merge, copy every using value-label definition whose name the
    * master does not define (not only those of new variables), give shared
    * variables without a master label the using label under update, and
    * append the using notes of shared variables to the master's
    * One observation of the using file, in a frame of its own, supplies
    * merge's whole label set (keepusing() loaded only the labels of the kept
    * variables) and the template the master appends: use in 1 without a
    * varlist reads that observation alone, where cutting the template from
    * the using frame drops variables and observations of the whole file.
    local __one_frame ""
    if `__cm_file' & "`keepusing'" == "" local __one_frame
    else if `__use_frames' & !`is_url' {
        tempname __one_frame
        frame create `__one_frame'
        if `__cm_file' capture frame `__one_frame': quietly use `"`__udata'"', clear
        else capture frame `__one_frame': quietly use in 1 using `"`using'"', clear
        if _rc {
            frame drop `__one_frame'
            local __one_frame ""
        }
    }
    * The variables' descriptions go through Mata: no template file, and no
    * append, which passes over every observation though it adds none and
    * clears the sort marker. Option tempdta keeps the template (strL).
    local __cm_mata = `__use_frames' & !`__dta'
    if !`__cm_mata' tempfile __using_labels
    local __new_labels ""
    if "`nolabel'" == "" {
        * keepusing() loaded only the labels attached to the kept variables;
        * merge copies the using file's whole label set
        local __label_frame ""
        local __label_reload 0
        if !`__use_frames' tempfile __label_subset
        if "`keepusing'" != "" & "`__one_frame'" != "" local __label_frame `__one_frame'
        else if "`keepusing'" != "" & `__use_frames' {
            tempname __label_frame
            frame create `__label_frame'
            * One observation carries the whole label set; if 0 would read
            * every observation of the file to keep none
            capture frame `__label_frame': quietly use in 1 using `"`using'"', clear
            if _rc capture frame `__label_frame': quietly use if 0 using `"`using'"', clear
            if _rc {
                frame drop `__label_frame'
                local __label_frame ""
            }
        }
        if "`keepusing'" != "" & !`__use_frames' {
            quietly save `"`__label_subset'"'
            capture quietly use in 1 using `"`using'"', clear
            if _rc quietly use if 0 using `"`using'"', clear
            local __label_reload 1
        }
        if "`__label_frame'" != "" frame `__label_frame': quietly label dir
        else quietly label dir
        local __using_label_names `r(names)'
        local __new_labels : list __using_label_names - __master_labels
        if "`__new_labels'" != "" & !`__cm_mata' {
            if "`__label_frame'" != "" {
                frame `__label_frame': mata: _cmerge_labels_write(st_local("__using_labels"), st_local("__new_labels"))
            }
            else mata: _cmerge_labels_write(st_local("__using_labels"), st_local("__new_labels"))
        }
        if "`__label_frame'" != "" & "`__label_frame'" != "`__one_frame'" frame drop `__label_frame'
        if `__label_reload' quietly use `"`__label_subset'"', clear
    }
    local __shared_i = 0
    local __shared_vars ""
    local __ki = 0
    local __metadata_vars : list keyvars | keepusing_names
    local __shared_vars : list __metadata_vars & master_varlist
    if `__cm_mata' {
        local __cm_marks `generate' `temp_merge_var'
        local __cm_new : list new_var_names - __cm_marks
        local __cm_frame `__one_frame'
        if "`__cm_frame'" == "" local __cm_frame `__using_frame'
        frame `__cm_frame': mata: _cmerge_meta_collect(tokens(st_local("__cm_new")), ///
            tokens(st_local("__shared_vars")), tokens(st_local("__new_labels")), `="`nonotes'" != ""')
        local __metadata_vars
    }
    else local __shared_vars
    foreach v of local __metadata_vars {
        if !`: list v in master_varlist' continue
        local ++__shared_i
        local __shared_vars `__shared_vars' `v'
        local __sv_`__shared_i' `v'
        local __sv_lbl_`__shared_i' : value label `v'
        mata: st_local("__sv_varlab_`__shared_i'", st_varlabel(st_local("v")))
        local __sv_chars_`__shared_i' : char `v'[]
        local __ch 0
        foreach c of local __sv_chars_`__shared_i' {
            local ++__ch
            mata: st_local("__sv_char_`__shared_i'_`__ch'", st_global(st_local("v")+"["+st_local("c")+"]"))
        }
        local __sv_nn_`__shared_i' = 0
        if "`nonotes'" == "" {
            local __n : char `v'[note0]
            capture confirm integer number `__n'
            if !_rc {
                forvalues j = 1/`__n' {
                    local __sv_note_`__shared_i'_`j' : char `v'[note`j']
                }
                local __sv_nn_`__shared_i' = `__n'
            }
        }
    }
    local __n_shared = `__shared_i'

    * Create empty template dataset with new variable definitions
    * Using data is already cached in plugin, so we can clear and reuse memory
    * Benchmark shows template+append is 3.5x faster than Mata st_addvar
    if !`__cm_mata' {
    tempfile empty_vars_template
    local __tpl_new `new_var_names'
    local __tpl_merge `generate' `temp_merge_var'
    if `n_new_vars' == 0 {
        * Without new variables, append a placeholder anyway: like merge, the
        * master then gains the using _dta notes and characteristics
        tempvar __meta_var
        local __tpl_new `__meta_var'
        local __tpl_merge `__meta_var'
    }
    if "`__one_frame'" != "" {
        frame `__one_frame': _cmerge_template `"`empty_vars_template'"' "`__tpl_new'" "`__tpl_merge'"
        frame drop `__one_frame'
    }
    else _cmerge_template `"`empty_vars_template'"' "`__tpl_new'" "`__tpl_merge'"
    }
    else if "`__one_frame'" != "" frame drop `__one_frame'

    if `__do_timing' {
        quietly _ctools_clock __ct_now
        local __ct_elapsed97 = `__ct_elapsed97' + (`__ct_now' - `__ct_start97')
        if "`__ct_elapsed96'" == "" local __ct_elapsed96 = 0
        quietly _ctools_clock __ct_start96
    }

    if `__use_frames' {
        frame change `__master_frame'
        frame drop `__using_frame'
    }
    else {
        restore
    }

    if `__do_timing' {
        quietly _ctools_clock __ct_now
        local __ct_elapsed96 = `__ct_elapsed96' + (`__ct_now' - `__ct_start96')
        quietly _ctools_clock __ct_plan_start
    }

    * A master in key order stays where it is under m:1 and 1:1: one pass of
    * the plugin reads the keys, finds the using rows and writes the new
    * variables, which must exist first (they are all it changes). It says
    * whether the master was in order; if not, the join is planned below.
    local __cm_streamed 0
    local __cm_applied 0
    local __cm_stream = inlist(`merge_code', 0, 1) & !`merge_by_n' & `__cm_mata' & ///
        "`promote_names'`update'`sorted'`snapshot'`fast'" == "" & "$CTOOLS_cmerge_fault" != "store"
    local __time_plan 0
    if `__cm_stream' & "`keep'" != "" {
        if !`: list posof "1" in keep_codes' | !`: list posof "3" in keep_codes' local __cm_stream 0
    }
    if `__cm_stream' {
        _cmerge_record, shared(`__shared_vars')
        if "$CTOOLS_cmerge_fault" == "record" exit 1
        mata: _cmerge_meta_apply(tokens(st_local("__cm_marks")), 1, 0)
        local __cm_applied 1
        if "$CTOOLS_cmerge_fault" == "schema" exit 1
        local __cm_args "stream `merge_code' `nkeys' `master_key_indices' n_keepusing `keepusing_count'"
        if `keepusing_count' > 0 {
            mata: st_local("__cm_ph_idx", invtokens(strofreal(st_varindex(tokens(st_local("keepusing_names"))))))
            local __cm_shared `shared_var_flags'
            local __cm_args "`__cm_args' placeholders_local __cm_ph_idx shared_local __cm_shared"
        }
        if "`nogenerate'" == "" {
            mata: st_local("merge_var_idx", strofreal(st_varindex(st_local("generate"))))
            local __cm_args "`__cm_args' merge_var_idx `merge_var_idx'"
        }
        mata: _cmerge_strw()
        capture scalar drop _cmerge_nonunique
        if `__do_timing' quietly _ctools_clock __ct_stream
        capture noisily plugin call ctools_plugin *, "cmerge `threads_code' `__cm_args'"
        local plugin_rc = _rc
        if `plugin_rc' {
            local __nu 0
            capture local __nu = scalar(_cmerge_nonunique)
            capture scalar drop _cmerge_nonunique
            if `plugin_rc' == 459 & inlist(`__nu', 1, 2) {
                local __nk : word count `keyvars'
                di as error plural(`__nk', "variable") " `keyvars' " ///
                    cond(`__nk' == 1, "does", "do") " not uniquely identify observations in the " ///
                    cond(`__nu' == 1, "master", "using") " data"
                exit 459
            }
            di as error "cmerge: C plugin merge failed (error `plugin_rc')"
            exit `plugin_rc'
        }
        local __cm_streamed = scalar(_cmerge_streamed)
        local __cm_n2 0
        if `__cm_streamed' local __cm_n2 = scalar(_cmerge_N_2)
        if `__do_timing' & `__cm_streamed' {
            quietly _ctools_clock __ct_now
            local __ct_elapsed94 = `__ct_now' - `__ct_stream'
        }
        if `__cm_n2' > 0 {
            * the using-only observations: all of them when assert() may leave
            * the merge in memory, none when keep() drops them
            if "`keep'" == "" | `: list posof "2" in keep_codes' | "`assert'" != "" {
                quietly set obs `=`master_nobs' + `__cm_n2''
                if `__do_timing' quietly _ctools_clock __ct_tail
                plugin call ctools_plugin *, "cmerge `threads_code' tail"
                if `__do_timing' {
                    quietly _ctools_clock __ct_now
                    local __ct_elapsed94 = `__ct_elapsed94' + (`__ct_now' - `__ct_tail')
                }
            }
            else scalar _cmerge_N = `master_nobs'
        }
        if `__do_timing' & `__cm_streamed' {
            * Charge set obs and schema work to Stata, both calls to phase 2.
            quietly _ctools_clock __ct_start95
            local __ct_elapsed93 = `__ct_start95' - `__ct_start93' - `__ct_elapsed94'
        }
        if `__cm_streamed' scalar _cmerge_same_order = _N == `master_nobs'
        local __keep_left = `__cm_streamed' & "`keep'" != "" & "`assert'" != "" & _N > `master_nobs'
        local plugin_rc 0
    }
    if !`__cm_streamed' {
    * Plan the join in the untouched master: key, sortedness and uniqueness
    * errors stop here with nothing to undo.
    local plan_args "plan `merge_code' `nkeys' `master_key_indices'"
    local plan_args "`plan_args' master_nobs `master_nobs' preserve_order `preserve_order' orig_nvars `master_nvars'"
    if "`sorted'" != "" | (`master_sorted' & `merge_by_n') {
        local plan_args "`plan_args' sorted"
    }
    else if `master_sorted' {
        local plan_args "`plan_args' sorted_hint"
    }
    * keep() drops observations, which the plugin's copy must then cover;
    * snapshot and fast need no copy at all
    * With the kept codes the plan can tell when keep() drops nothing (all
    * rows kept), which needs no copy; update may split matches into 3/4/5.
    if "`keep'" != "" {
        local __keep_mask = 0
        foreach __c of local keep_codes {
            local __keep_mask = `__keep_mask' + 2^`__c'
        }
        local plan_args "`plan_args' hold_undo keep_mask `__keep_mask'"
        if "`update'" != "" local plan_args "`plan_args' update_split"
        * A failed assert() leaves the whole merge in memory: the plan drops
        * nothing then
        if !`__dta' {
            local plan_args "`plan_args' filter"
            if "`assert'" != "" {
                local __keep_mask = 0
                foreach __c of local assert_codes {
                    local __keep_mask = `__keep_mask' + 2^`__c'
                }
                local plan_args "`plan_args' assert_mask `__keep_mask'"
            }
        }
    }
    if "`snapshot'`fast'" != "" local plan_args "`plan_args' nocopy"
    if `merge_by_n' local plan_args "`plan_args' merge_by_n"
    if `__dta' local plan_args "`plan_args' nocopy"
    local __ctools_strw ""
    if `__cm_mata' mata: _cmerge_strw()
    else if `master_nvars' > 0 _ctools_strw `master_varlist'
    * debug, as merge: the command that performs the merge
    if "`debug'" != "" {
        di as txt _n "command is"
        di `"plugin call ctools_plugin `master_varlist', "cmerge `threads_code' `plan_args'""' _n
    }
    capture scalar drop _cmerge_nonunique
    * (* rather than the names, which Stata parses one by one; the plan reads
    * the first master_nvars variables)
    capture noisily plugin call ctools_plugin *, "cmerge `threads_code' `plan_args'"
    local plugin_rc = _rc
    if `plugin_rc' {
        * keys that are not unique (_cmerge_nonunique: 1 master, 2 using):
        * merge's message, naming the keys
        local __nu 0
        capture local __nu = scalar(_cmerge_nonunique)
        capture scalar drop _cmerge_nonunique
        if `plugin_rc' == 459 & inlist(`__nu', 1, 2) {
            local __nk : word count `keyvars'
            di as error plural(`__nk', "variable") " `keyvars' " ///
                cond(`__nk' == 1, "does", "do") " not uniquely identify observations in the " ///
                cond(`__nu' == 1, "master", "using") " data"
            exit 459
        }
        di as error "cmerge: C plugin merge failed (error `plugin_rc')"
        exit `plugin_rc'
    }
    local __plan_N = scalar(_cmerge_plan_N)
    local __keep_left = scalar(_cmerge_keep_left)
    if `__do_timing' {
        quietly _ctools_clock __ct_now
        local __time_plan = `__ct_now' - `__ct_plan_start'
        if "`__ct_elapsed97'" == "" local __ct_elapsed97 = 0
        quietly _ctools_clock __ct_start97
    }

    if "`snapshot'`fast'" == "" & !`__cm_applied' {
        _cmerge_record, promote(`promote_names') shared(`__shared_vars')
    }
    * Validation hooks: fail as Break would before or after the changes below
    if "$CTOOLS_cmerge_fault" == "record" exit 1

    local p = 0
    foreach var of local promote_names {
        local ++p
        local storage : word `p' of `promote_types'
        quietly recast `storage' `var'
    }

    * Append empty template to add variable definitions. append carries the
    * new variables' formats, labels, notes and characteristics; like merge,
    * a value-label name already defined in the master keeps the master's
    * definition. Adding a variable fills it on every observation (0.04 s at
    * 10 million observations of 137 bytes), so where a failure is undone by
    * dropping the added variables (not option fast) and the output is not a
    * .dta, the variables are created unfilled first: the plugin writes
    * every row of each, and append adds no variable then.
    if `__cm_applied' {
    }
    else if `__cm_mata' {
        mata: _cmerge_meta_apply(tokens(st_local("__cm_marks")), `="`fast'" == ""', ///
            `="`update'" != ""')
    }
    else {
    if "`__new_labels'" != "" {
        mata: _cmerge_labels_read(st_local("__using_labels"))
    }
    local __cm_nofill 0
    if "`fast'" == "" & !`__dta' mata: _cmerge_tpl_check()
    if `__cm_nofill' mata: _cmerge_tpl_addvars()
    qui append using `empty_vars_template', `nolabel' `nonotes'
    if `__cm_nofill' mata: _cmerge_tpl_meta_apply()
    capture mata: rmexternal("_cmerge_tpl_meta")
    if `n_new_vars' == 0 drop `__meta_var'
    forvalues i = 1/`__n_shared' {
        local v `__sv_`i''
        if "`update'" != "" {
            mata: st_local("__sv_unlabeled", strofreal(st_varlabel(st_local("v")) == ""))
            if `__sv_unlabeled' mata: st_varlabel(st_local("v"), st_local("__sv_varlab_`i'"))
        }
        if "`update'" != "" & "`__sv_lbl_`i''" != "" & ///
            "`: value label `v''" == "" {
            capture label values `v' `__sv_lbl_`i''
        }
        local __ch 0
        foreach c of local __sv_chars_`i' {
            local ++__ch
            * only the note slots (note0, note1, ...): notes are appended below
            if regexm("`c'", "^note[0-9]+$") continue
            mata: _cmerge_char_add(st_local("v"), st_local("c"), st_local("__sv_char_`i'_`__ch'"))
        }
        if `__sv_nn_`i'' > 0 {
            mata: _cmerge_notes_append("`v'", "__sv_note_`i'_", `__sv_nn_`i'')
        }
    }
    }

    * Compute keepusing variable indices using Mata (O(1) lookup vs O(n*m) loops)
    local keepusing_placeholder_indices ""
    if `keepusing_count' > 0 {
        mata: st_local("keepusing_placeholder_indices", invtokens(strofreal(st_varindex(tokens(st_local("keepusing_names"))))))
    }

    * Get _merge variable index (the plugin writes the merge codes there)
    local merge_var_idx = 0
    if `need_merge_var' {
        local __merge_var `generate'
        if "`temp_merge_var'" != "" local __merge_var `temp_merge_var'
        mata: st_local("merge_var_idx", strofreal(st_varindex("`__merge_var'")))
    }

    if `__do_timing' {
        quietly _ctools_clock __ct_now
        local __ct_elapsed97 = `__ct_elapsed97' + (`__ct_now' - `__ct_start97')
        if "`__ct_elapsed98'" == "" local __ct_elapsed98 = 0
        quietly _ctools_clock __ct_start98
    }

    * Expand the dataset to the planned output size
    local max_output = `__plan_N'
    if `max_output' > _N & !`__dta' {
        qui set obs `max_output'
    }

    if `__do_timing' {
        quietly _ctools_clock __ct_now
        local __ct_elapsed98 = `__ct_elapsed98' + (`__ct_now' - `__ct_start98')
    }

    * Build plugin command for execute
    local current_nvars = c(k)
    local plugin_args "execute `merge_code' `nkeys' `master_key_indices'"
    local plugin_args "`plugin_args' master_nobs `master_nobs'"
    local plugin_args "`plugin_args' master_nvars `current_nvars'"
    local plugin_args "`plugin_args' n_keepusing `keepusing_count'"
    if `keepusing_count' > 0 {
        local __cm_ph_idx `keepusing_placeholder_indices'
        local plugin_args "`plugin_args' placeholders_local __cm_ph_idx"
    }
    if `need_merge_var' {
        local plugin_args "`plugin_args' merge_var_idx `merge_var_idx'"
    }
    local plugin_args "`plugin_args' preserve_order `preserve_order'"
    if "`verbose'" != "" {
        local plugin_args "`plugin_args' verbose"
    }
    * The sorted option is verified; a master sort marker is only a hint
    if "`sorted'" != "" | (`master_sorted' & `merge_by_n') {
        local plugin_args "`plugin_args' sorted"
    }
    else if `master_sorted' {
        local plugin_args "`plugin_args' sorted_hint"
    }
    if "`update'" != "" {
        local plugin_args "`plugin_args' update"
    }
    if "`replace'" != "" {
        local plugin_args "`plugin_args' replace"
    }
    if `keepusing_count' > 0 {
        local __cm_shared `shared_var_flags'
        local plugin_args "`plugin_args' shared_local __cm_shared"
    }
    if `merge_by_n' {
        local plugin_args "`plugin_args' merge_by_n"
    }
    * tempdta: the file, every variable's storage type and name, and where
    * the sort variables are (an output in master order keeps the marker the
    * data have now, as on the SPI path)
    if `__dta' {
        tempfile __cmerge_dta_path
        local __cmerge_dta_types ""
        local __cmerge_dta_names ""
        foreach v of varlist _all {
            local __cmerge_dta_types `__cmerge_dta_types' `: type `v''
            local __cmerge_dta_names `__cmerge_dta_names' `v'
        }
        local __cmerge_dta_sort ""
        local __cm_sortedby : sortedby
        foreach v of local __cm_sortedby {
            local __cmerge_dta_sort `__cmerge_dta_sort' `: list posof "`v'" in __cmerge_dta_names'
        }
        local plugin_args "`plugin_args' dta"
    }
    if "$CTOOLS_cmerge_fault" == "schema" exit 1
    if "$CTOOLS_cmerge_fault" == "store" local plugin_args "`plugin_args' fault_store"

    * End inter-plugin timer, start plugin2 timer
    if `__do_timing' {
        quietly _ctools_clock __ct_now
        local __ct_elapsed93 = `__ct_elapsed93' + (`__ct_now' - `__ct_start93')
        if "`__ct_elapsed94'" == "" local __ct_elapsed94 = 0
        quietly _ctools_clock __ct_start94
    }

    * Set string width metadata for flat buffer optimization
    unab __all_phase2_vars : _all
    if `__cm_mata' mata: _cmerge_strw()
    else _ctools_strw `__all_phase2_vars'

    * Pass every current variable: SPI indices are relative to this varlist.
    * debug, as merge: the command that performs the merge
    if "`debug'" != "" {
        di as txt _n "command is"
        di `"plugin call ctools_plugin `__all_phase2_vars', "cmerge `threads_code' `plugin_args'""' _n
    }
    capture noisily plugin call ctools_plugin *, "cmerge `threads_code' `plugin_args'"
    local plugin_rc = _rc

    * End plugin2 timer, start post-plugin timer
    if `__do_timing' {
        quietly _ctools_clock __ct_now
        local __ct_elapsed94 = `__ct_elapsed94' + (`__ct_now' - `__ct_start94')
        if "`__ct_elapsed95'" == "" local __ct_elapsed95 = 0
        quietly _ctools_clock __ct_start95
    }

    if `plugin_rc' {
        di as error "cmerge: C plugin merge failed (error `plugin_rc')"
        exit `plugin_rc'
    }
    }
    * Validation hook: an interruption after the plugin has returned. Stata
    * discards a Break pressed during a plugin call that returns 0, so a Break
    * can stop cmerge only between commands, as here.
    if "$CTOOLS_cmerge_fault" == "post" exit 1

    * tempdta: the merged data replace the master in one step, use, with the
    * formats, labels, characteristics and value labels put back as they are
    * now. Until here a failure or Break leaves the master as it was; after
    * it there is nothing to undo.
    if `__dta' {
        nobreak {
            mata: _cmerge_dta_meta_save()
            local __cm_dl : data label
            mata: st_local("__cm_fn", st_global("S_FN")); st_local("__cm_fd", st_global("S_FNDATE"))
            quietly use `"`__cmerge_dta_path'"', clear
            capture erase `"`__cmerge_dta_path'"'
            mata: _cmerge_dta_meta_restore()
            if `: length local __cm_dl' label data `"`macval(__cm_dl)'"'
            mata: st_global("S_FN", st_local("__cm_fn")); st_global("S_FNDATE", st_local("__cm_fd"))
            macro drop CTOOLS_cmu_*
        }
    }
    * Validation hook: an interruption after the merged data were used
    if "$CTOOLS_cmerge_fault" == "dtaused" exit 1

    * Get merge results from scalars (with update, matched rows split into
    * 3 not updated, 4 missing updated, 5 nonmissing conflict)
    local merge_master = scalar(_cmerge_N_1)
    local merge_using = scalar(_cmerge_N_2)
    local merge_matched = scalar(_cmerge_N_3)
    local merge_updated = scalar(_cmerge_N_4)
    local merge_conflict = scalar(_cmerge_N_5)
    local same_order = scalar(_cmerge_same_order)
    local total_obs = scalar(_cmerge_N)

    * Trim excess observations (drop in is 3x faster than keep in)
    if `total_obs' < _N {
        local __drop_start = `total_obs' + 1
        qui drop in `__drop_start'/l
    }

    if "`nogenerate'" == "" _cmerge_label_mergevar `generate'

    * =========================================================================
    * Phase 3: Apply keep/assert options and display results
    * =========================================================================

    * merge checks assert() before applying keep()
    * An assertion failure keeps the merged values, including replacements of
    * sort variables. Make their metadata safe before that early commit.
    if "`assert'" != "" {
        if !`same_order' nobreak _ctools_unsort
        capture noisily _cmerge_assert "`assert_codes'" `merge_master' `merge_using' ///
            `merge_matched' `merge_updated' `merge_conflict'
        if _rc {
            local rc = _rc
            if `__cm_mata' nobreak _ctools_unsort
            exit `rc'
        }
    }

    * Handle keep option (already validated upfront)
    if "`keep'" != "" {
        * Use the appropriate merge variable for filtering
        local filter_var "`generate'"
        if "`temp_merge_var'" != "" {
            local filter_var "`temp_merge_var'"
        }
        local keep_list : subinstr local keep_codes " " ",", all
        * The plugin left the other results out, unless the plan said that
        * some remain (__keep_left); the counts tell whether any row has a
        * code outside keep(); a keep if that drops nothing still passes
        * over every observation.
        local __keep_drops = 0
        local __c 0
        foreach __n in `merge_master' `merge_using' `merge_matched' `merge_updated' `merge_conflict' {
            local ++__c
            if !`: list posof "`__c'" in keep_codes' local __keep_drops = `__keep_drops' + `__n'
        }
        if `__keep_left' & `__keep_drops' {
            if `__cm_streamed' qui drop in `=`master_nobs' + 1'/l
            else qui keep if inlist(`filter_var', `keep_list')
        }

        * Drop temp filter variable if we created one
        if "`temp_merge_var'" != "" {
            qui drop `temp_merge_var'
        }
    }
    if "$CTOOLS_cmerge_fault" == "keep" exit 1

    * Rows were reordered or appended, so Stata's previous sort marker may no
    * longer hold. Like merge, a 1:1 result without using-only rows is sorted
    * by the keys; otherwise clear the marker. When the output kept the master
    * order the plugin may hold no copy of the master, so the sort (a check of
    * data already in key order) and the marker reset must not be interrupted.
    local kept_using = `merge_using'
    if "`keep'" != "" & !`: list posof "2" in keep_codes' local kept_using = 0
    if `merge_code' == 0 & !`merge_by_n' & `kept_using' == 0 & !`preserve_order' {
        * A marker on the keys that the merge left alone is still right
        if `same_order' & `__cm_mata' & "`: sortedby'" == "`keyvars'" {
        }
        else if `same_order' nobreak sort `keyvars'
        else sort `keyvars'
    }
    else if !`same_order' | "`: sortedby'" != "" {
        nobreak _ctools_unsort
    }

    * End the post-plugin timer (the wall clock runs on to the breakdown)
    if `__do_timing' {
        quietly _ctools_clock __ct_now
        local __ct_elapsed95 = `__ct_elapsed95' + (`__ct_now' - `__ct_start95')
        local __ct_post_end = `__ct_now'

        * Extract ado-file timer values
        * Elapsed seconds are held in caller-local timing state.
        local __time_preplugin1 = `__ct_elapsed91'
        * Elapsed seconds are held in caller-local timing state.
        local __time_plugin1 = `__ct_elapsed92'
        * Elapsed seconds are held in caller-local timing state.
        * The plan call runs between the two timed plugin calls; count it
        * as plugin time (the plugin's Phase 2 total includes it)
        local __time_interplugin = `__ct_elapsed93' - `__time_plan'
        * Elapsed seconds are held in caller-local timing state.
        local __time_plugin2 = `__ct_elapsed94' + `__time_plan'
        * Elapsed seconds are held in caller-local timing state.
        local __time_postplugin = `__ct_elapsed95'

        * Extract inter-plugin sub-timers
        * Elapsed seconds are held in caller-local timing state.
        local __time_restore = `__ct_elapsed96'
        * Elapsed seconds are held in caller-local timing state.
        local __time_addvar = `__ct_elapsed97'
        * Elapsed seconds are held in caller-local timing state.
        local __time_setobs = `__ct_elapsed98'

        * Get C plugin timing from scalars (Phase 1)
        local __p1_load_keys = scalar(_cmerge_p1_load_keys)
        local __p1_load_keepusing = scalar(_cmerge_p1_load_keepusing)
        local __p1_sort = scalar(_cmerge_p1_sort)
        local __p1_apply_perm = scalar(_cmerge_p1_apply_perm)
        local __p1_total = scalar(_cmerge_p1_total)

        * Get C plugin timing from scalars (Phase 2)
        local __p2_load_master = scalar(_cmerge_p2_load_master)
        local __p2_sort_master = scalar(_cmerge_p2_sort_master)
        local __p2_merge_join = scalar(_cmerge_p2_merge_join)
        local __p2_reorder = scalar(_cmerge_p2_reorder)
        local __p2_permute = scalar(_cmerge_p2_permute)
        local __p2_store = scalar(_cmerge_p2_store)
        local __p2_write_meta = scalar(_cmerge_p2_write_meta)
        local __p2_cleanup = scalar(_cmerge_p2_cleanup)
        local __p2_total = scalar(_cmerge_p2_total)
        local __n_output_vars = scalar(_cmerge_n_output_vars)

        * Calculate overhead
        local __p1_overhead = `__time_plugin1' - `__p1_total'
        local __p2_overhead = `__time_plugin2' - `__p2_total'
        local __c_total = `__p1_total' + `__p2_total'
        local __ado_total = `__time_preplugin1' + `__time_interplugin' + `__time_postplugin'
        local __overhead_total = `__p1_overhead' + `__p2_overhead'
    }

    * Display merge table
    if "`noreport'" == "" {
        * Counts of the categories kept by keep()
        forvalues c = 1/5 {
            local kept`c' = ("`keep'" == "" | `: list c in keep_codes')
        }
        _cmerge_table "`update'" `=`merge_master'*`kept1'' `=`merge_using'*`kept2'' ///
            `=`merge_matched'*`kept3'' `=`merge_updated'*`kept4'' ///
            `=`merge_conflict'*`kept5'' "`generate'"
    }

    * The timing breakdown (_ctools_timing): one C section, the using load
    * and the merge with their steps indented under them; Stata's steps around
    * and between the plugin calls, then the merge table
    if `__do_timing' {
        quietly _ctools_clock __ct_now
        local __time_display = `__ct_now' - `__ct_post_end'
        local __time_total = `__ct_now' - `__ct_start90'
        local __c `""Load using data" `__p1_total' "  Load keys" `__p1_load_keys'"'
        local __c `"`__c' "  Load keepusing" `__p1_load_keepusing' "  Sort using" `__p1_sort'"'
        local __c `"`__c' "  Apply permutation" `__p1_apply_perm'"'
        local __c `"`__c' "Plan and execute merge" `__p2_total' "  Load master" `__p2_load_master'"'
        local __c `"`__c' "  Sort master" `__p2_sort_master' "  Merge join" `__p2_merge_join'"'
        local __c `"`__c' "  Reorder output" `__p2_reorder' "  Permute data" `__p2_permute'"'
        local __c `"`__c' "  Store to Stata" `__p2_store' "  Write metadata" `__p2_write_meta'"'
        local __c `"`__c' "  Cleanup" `__p2_cleanup'"'
        local __stata `""Pre-plugin parsing" `__time_preplugin1'"'
        local __stata `"`__stata' "Plugin call overhead" `__overhead_total'"'
        local __stata `"`__stata' "  Load using data" `__p1_overhead' "  Plan and execute" `__p2_overhead'"'
        local __stata `"`__stata' "Inter-plugin work" `__time_interplugin'"'
        local __stata `"`__stata' "Post-plugin cleanup" `__time_postplugin' "Display output" `__time_display'"'
        local __keys `keyvars'
        if `merge_by_n' local __keys _n
        local __info `""Merge type" "`merge_type'" "Key variables" "`__keys'""'
        local __info `"`__info' "Master observations" "`master_nobs'" "Using observations" "`using_nobs'""'
        local __info `"`__info' "Using variables kept" "`keepusing_count'""'
        if !`merge_by_n' {
            local __info `"`__info' "Master sorted on keys" "`=cond(`master_sorted', "yes", "no")'""'
            local __info `"`__info' "Using sorted on keys" "`=cond(`using_sorted', "yes", "no")'""'
        }
        local __threads
        local __openmp
        capture confirm scalar _cmerge_threads_max
        if !_rc {
            local __threads = scalar(_cmerge_threads_max)
            local __openmp = scalar(_cmerge_openmp_enabled)
        }
        _ctools_timing cmerge, c(`__c') ctotal(`__c_total') stata(`__stata') ///
            wall(`__time_total') info(`__info') threads(`__threads') openmp(`__openmp')
    }

    * merge marks the data changed even when nothing changed; plugin stores
    * do not
    mata: st_updata(1)

    * Return results
    if `__do_timing' {
        local elapsed = `__time_total'
    }
    else {
        local elapsed = .
    }
    return scalar N = _N
    return scalar N_1 = `merge_master'
    return scalar N_2 = `merge_using'
    return scalar N_3 = `merge_matched'
    if "`update'" != "" {
        return scalar N_4 = `merge_updated'
        return scalar N_5 = `merge_conflict'
    }
    return scalar time = `elapsed'
    return local using `"`using'"'
    if `merge_by_n' {
        return local keyvars "_n"
    }
    else {
        return local keyvars "`keyvars'"
    }

end

* Result codes for keep() and assert(): the numbers 1-5 or merge's words
* (masters, usings, matches/matched, match_updates, match_conflicts and the
* abbreviations merge accepts).

* merge's message when assert() fails (r(9)); counts are _merge 1..5.

* merge's result table; with update, matched rows are split by _merge 3/4/5.

* Clear Stata's sort marker after the plugin reordered or added rows: a real
* change to a marked variable drops the marker, so change observation 1 of the
* first marked variable and restore it.

* Save the using data's new variables with no rows (plus the byte merge
* variables) as the template the master appends. Run in the using data.

* merge's value and variable labels for the generated _merge variable

* Run the merge with merge itself (strL variables are involved), passing the
* options merge accepts; threads and verbose do not apply, and the caller
* restores the order preserve_order() asks for afterwards.

* r(sorted) = 1 when the observations are in ascending order of varlist
* (Stata's sort order: strings bytewise, missing values above numbers)

* The programs below were separate ado files until ctools 1.3.2. Stata's
* net install takes at most 100 files per package, so helpers that only
* this file calls are kept here as its subprograms.

* Private helper for cmerge.
* reason: why Stata's merge does the work, for the verbose breakdown
program define _cmerge_native, rclass
    args cmdline reason
    local 0 `"`cmdline'"'
    gettoken mtype 0 : 0, parse(" ")
    syntax [anything] using/ [, Keep(string) ASSert(string) GENerate(name) ///
        NOGENerate KEEPUSing(string) SORTED FORCE NOREPort Verbose noLabels ///
        NONotes UPDATE REPLACE PRESERVE_order(integer 0) THReads(integer 0) ///
        SNAPshot FAST TEMPdta DEBUG]
    local nolabel = cond("`labels'" != "", "nolabel", "")
    * The table is printed below: merge's would count the observations that
    * keep() drops here, and name the private result variable of nogenerate
    local opts `sorted' `force' noreport `nolabel' `nonotes' `update' `replace' `debug'
    local keyvars `"`anything'"'
    if `"`anything'"' != "_n" capture unab keyvars : `anything'
    local keep_codes
    if "`keep'" != "" _cmerge_results keep_codes : `keep'
    local drop_merge_label 0
    if "`nogenerate'" != "" {
        tempvar marker
        local generate `marker'
        * A private result marker is needed for cmerge's returned counts.
        * merge labels it; remove that label only if neither input owned it.
        mata: st_local("have_merge_label",strofreal(st_vlexists("_merge")))
        if !`have_merge_label' {
            local using_merge_label 0
            if "`nolabel'" == "" {
                if c(stata_version)>=16 {
                    tempname label_frame
                    frame create `label_frame'
                    frame `label_frame': quietly use `"`using'"', clear
                    frame `label_frame': mata: st_local("using_merge_label",strofreal(st_vlexists("_merge")))
                    frame drop `label_frame'
                }
                else {
                    preserve
                    quietly use `"`using'"', clear
                    mata: st_local("using_merge_label",strofreal(st_vlexists("_merge")))
                    restore
                }
            }
            local drop_merge_label = !`using_merge_label'
        }
    }
    if "`assert'" != "" local opts `opts' assert(`assert')
    if "`generate'" != "" local opts `opts' generate(`generate')
    if "`keepusing'" != "" local opts `opts' keepusing(`keepusing')
    * merge prints what it prints; verbose adds the timing breakdown below
    if "`verbose'" != "" quietly _ctools_clock __ct_start
    local caller = cond("$CTOOLS_cmerge_caller" != "", "$CTOOLS_cmerge_caller", "`c(stata_version)'")
    * merge can fail after sorting the master, so by default this path keeps
    * a snapshot: a frame in memory, which cmerge restores after a failure
    * (preserve before Stata 16). Options snapshot (cmerge preserved already)
    * and fast need none here.
    local preserved = 0
    if "`snapshot'`fast'" == "" {
        if c(stata_version) >= 16 frame copy `c(frame)' $CTOOLS_cmerge_snapframe
        else {
            preserve
            local preserved = 1
        }
    }
    if "$CTOOLS_cmerge_fault" == "record" exit 1
    * The native merge sorts by keys. Carry the master's original ordinal so
    * this fallback honors the same order option as the plugin. Missing
    * ordinals put using-only rows after the master, retaining their key order.
    if `preserve_order' {
        tempvar master_order
        quietly gen double `master_order' = _n
    }
    if "`verbose'" != "" quietly _ctools_clock __ct_merge
    capture noisily version `caller': merge `mtype' `anything' using `"`using'"', `opts'
    local rc = _rc
    if "`verbose'" != "" quietly _ctools_clock __ct_merged
    if `preserve_order' & inlist(`rc', 0, 9) {
        sort `master_order', stable
        drop `master_order'
    }
    if `rc' {
        * merge exits 9 only when assert() fails; its result stays in memory
        if `rc' == 9 {
            if `drop_merge_label' capture label drop _merge
            global CTOOLS_cmerge_assert_failed 1
            if `preserved' restore, not
        }
        exit `rc'
    }
    * Validation hook: fail as Break would once the result is in place
    if "$CTOOLS_cmerge_fault" == "post" exit 1
    local mvar = cond("`generate'" != "", "`generate'", "_merge")
    forvalues c = 1/5 {
        quietly count if `mvar' == `c'
        local count`c' = r(N)
    }
    if "`keep'" != "" {
        local keep_list : subinstr local keep_codes " " ",", all
        quietly keep if inlist(`mvar', `keep_list')
        * merge itself never adds the using-only rows a keep() without 2
        * excludes (its option nokeep), so a 1:1 result keeps the sort marker
        * on the keys; here they were added, which cleared it, and dropped
        if "`mtype'" == "1:1" & `"`anything'"' != "_n" & !`preserve_order' ///
            & !`: list posof "2" in keep_codes' {
            sort `anything'
        }
    }
    if "`noreport'" == "" {
        forvalues c = 1/5 {
            local kept`c' = ("`keep'" == "" | `: list c in keep_codes')
        }
        _cmerge_table "`update'" `=`count1'*`kept1'' `=`count2'*`kept2'' `=`count3'*`kept3'' ///
            `=`count4'*`kept4'' `=`count5'*`kept5'' "`=cond("`nogenerate'" == "", "`mvar'", "")'"
    }
    if "`nogenerate'" != "" drop `mvar'
    if `drop_merge_label' capture label drop _merge
    * verbose: the timing breakdown (_ctools_timing); no plugin ran
    if "`verbose'" != "" {
        quietly _ctools_clock __ct_now
        _ctools_timing cmerge, stata("Pre-merge setup" `=`__ct_merge' - `__ct_start'' ///
            "Stata's merge" `=`__ct_merged' - `__ct_merge'' ///
            "Post-merge counts" `=`__ct_now' - `__ct_merged'') ///
            info("Mode" "merge (`reason')" "Merge type" "`mtype'" ///
            "Key variables" "`keyvars'")
    }
    return scalar N = _N
    forvalues c = 1/5 {
        return scalar N_`c' = `count`c''
    }
    return scalar time = .
    return local using `"`using'"'
    return local keyvars "`keyvars'"
    if `preserved' restore, not
end

* Private helper for cmerge.
program define _cmerge_results
    gettoken macname 0 : 0
    gettoken colon 0 : 0
    local codes ""
    foreach w of local 0 {
        local l = strlen(`"`w'"')
        local c ""
        if inlist(`"`w'"', "1", "2", "3", "4", "5") local c `w'
        else if substr("masters", 1, max(3, `l')) == `"`w'"' local c 1
        else if substr("usings", 1, max(2, `l')) == `"`w'"' local c 2
        else if substr("matches", 1, max(3, `l')) == `"`w'"' local c 3
        else if substr("matched", 1, max(3, `l')) == `"`w'"' local c 3
        else if substr("match_updates", 1, max(8, `l')) == `"`w'"' local c 4
        else if substr("match_conflicts", 1, max(8, `l')) == `"`w'"' local c 5
        else {
            di as err `"`w':  invalid {it:resulttype}"'
            di as err "{p 4 4 2}"
            di as err "results, specified in options {bf:assert()} and {bf:keep()},"
            di as err "are the integers 1 through 5, or"
            di as err "{bf:master} (equivalent to 1),"
            di as err "{bf:using} (2),"
            di as err "{bf:match} (3),"
            di as err "{bf:match_update} (4), or"
            di as err "{bf:match_conflict} (5).  The last two arise only when"
            di as err "option {cmd:update} is specified."
            di as err "{p_end}"
            exit 198
        }
        local codes `codes' `c'
    }
    local codes : list uniq codes
    local codes : list sort codes
    c_local `macname' "`codes'"
end

* Private helper for cmerge.
program define _cmerge_template
    args file newvars mergevars
    local keepvars : list newvars - mergevars
    if "`keepvars'" != "" keep `keepvars'
    if _N > 0 {
        quietly keep in 1
        quietly drop in 1
    }
    foreach v of local mergevars {
        quietly generate byte `v' = .
    }
    * keep, unlike drop _all, retains the _dta notes and characteristics
    * that append passes on to the master
    if "`keepvars'" == "" {
        if "`mergevars'" != "" keep `mergevars'
        else drop _all
    }
    quietly save `"`file'"', emptyok replace
    mata: _cmerge_tpl_meta_save()
end

* Private helper for cmerge.
program define _cmerge_keys_sorted, rclass
    syntax varlist
    local n : word count `varlist'
    local v : word `n' of `varlist'
    local cond "(`v'[_n-1] <= `v')"
    forvalues j = `=`n'-1'(-1)1 {
        local v : word `j' of `varlist'
        local cond "(`v'[_n-1] < `v' | (`v'[_n-1] == `v' & `cond'))"
    }
    capture assert `cond' in 2/l
    return scalar sorted = (_rc == 0)
end

* Private helper for cmerge.
program define _cmerge_label_mergevar
    args mergevar
    capture label list _merge
    if _rc {
        label define _merge 1 "Master only (1)" 2 "Using only (2)" ///
            3 "Matched (3)" 4 "Missing updated (4)" 5 "Nonmissing conflict (5)"
    }
    label values `mergevar' _merge
    label variable `mergevar' "Matching result from merge"
end

* Private helper for cmerge.
program define _cmerge_assert
    args codes n1 n2 n3 n4 n5
    local failed = 0
    forvalues c = 1/5 {
        if !`: list c in codes' & `n`c'' > 0 local failed = 1
    }
    if !`failed' exit
    local n : word count `codes'
    local comma = cond(`n' > 2, ",", "")
    di as err "{p 0 4 2}"
    di as err "after {bf:merge}, not all observations"
    local i = 0
    foreach c of local codes {
        local ++i
        if `c' == 1 local text "from master"
        else if `c' == 2 local text "from using"
        else if `c' == 3 local text "matched"
        else if `c' == 4 local text "matched and updated"
        else local text "matched and conflicting"
        if `i' == 1 di as err "`text'`comma'"
        else if `i' < `n' di as err "`text'`comma'"
        else di as err "or `text'"
    }
    di as err "{p_end}"
    di as err "(merged result left in memory)"
    global CTOOLS_cmerge_assert_failed 1
    exit 9
end

* Private helper for cmerge.
program define _cmerge_table
    args isupdate m1 m2 m3 m4 m5 mergevar
    if "`mergevar'" != "" {
        forvalues c = 1/5 {
            local v`c' "(`mergevar'==`c')"
        }
    }
    di
    di as txt _col(5) "Result" _col(33) "Number of obs"
    di as txt _col(5) "{hline 41}"
    di as txt _col(5) "Not matched" _col(30) as res %16.0fc (`m1'+`m2')
    if (`m1' | `m2') {
        di as txt _col(9) "from master" _col(30) as res %16.0fc `m1' as txt "  `v1'"
        di as txt _col(9) "from using" _col(30) as res %16.0fc `m2' as txt "  `v2'"
        di
    }
    if "`isupdate'" == "" {
        di as txt _col(5) "Matched" _col(30) as res %16.0fc `m3' as txt "  `v3'"
    }
    else {
        if (`m1' == 0 & `m2' == 0) di
        di as txt _col(5) "Matched" _col(30) as res %16.0fc (`m3'+`m4'+`m5')
        di as txt _col(9) "not updated" _col(30) as res %16.0fc `m3' as txt "  `v3'"
        di as txt _col(9) "missing updated" _col(30) as res %16.0fc `m4' as txt "  `v4'"
        di as txt _col(9) "nonmissing conflict" _col(30) as res %16.0fc `m5' as txt "  `v5'"
    }
    di as txt _col(5) "{hline 41}"
end

capture mata: mata drop _cmerge_labels_define()
capture mata: mata drop _cmerge_labels_write()
capture mata: mata drop _cmerge_labels_read()
mata:

void _cmerge_labels_define(string scalar name, real colvector values, string colvector text)
{
    real scalar j
    st_vlmodify(name,values,text)
    // Mata deletes empty mappings. The native command creates them; only
    // a validated label identifier, numeric code and literal empty text enter it.
    for(j=1;j<=rows(values);j++) if(text[j]=="")
        stata("label define "+name+" "+strofreal(values[j],"%21.0g")+" "+char(34)+char(34)+", modify")
}

// Labels are data: length-prefixed bytes never pass through Stata's parser.
void _cmerge_labels_write(string scalar path, string scalar names)
{
    real scalar fh, i, j
    real colvector values
    string colvector labels, text
    labels = tokens(names)'
    fh = fopen(path, "w")
    fput(fh, strofreal(rows(labels)))
    for (i=1; i<=rows(labels); i++) {
        st_vlload(labels[i], values, text)
        fput(fh, labels[i])
        fput(fh, strofreal(rows(values)))
        for (j=1; j<=rows(values); j++) {
            fput(fh, strofreal(values[j], "%21.0g"))
            fput(fh, strofreal(strlen(text[j])))
            fwrite(fh, text[j])
        }
    }
    fclose(fh)
}
void _cmerge_labels_read(string scalar path)
{
    real scalar fh, n, i, j, k, bytes
    real colvector values
    string scalar name
    string colvector text
    fh = fopen(path, "r")
    n = strtoreal(fget(fh))
    for (i=1; i<=n; i++) {
        name = fget(fh)
        k = strtoreal(fget(fh))
        values = J(k,1,.)
        text = J(k,1,"")
        for (j=1; j<=k; j++) {
            values[j] = strtoreal(fget(fh))
            bytes = strtoreal(fget(fh))
            if (bytes) text[j] = fread(fh, bytes)
        }
        if (!st_vlexists(name)) _cmerge_labels_define(name, values, text)
    }
    fclose(fh)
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

* _ctools_use — load key and keepusing() variables of a file, each named once
* 
* Usage:  _ctools_use `"filename"' "keys" `"keepusing"'
* 
* Replaces the data in memory by variables keys (full names) and keepusing (a
* varlist: abbreviations, wildcards and ranges of the file's variables).
* The names go to -use varlist using- without repeats: it sizes its list for
* the variables of the file, and a longer list, as two keys and
* keepusing(_all) make, ends in r(103) after a write past the end of the list
* that can crash Stata later.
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
* ctools-helpers:end
