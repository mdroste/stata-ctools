* assert_same_data.do: checks that a ctools command leaves the same data as the command it replaces.
* Loaded by validate_setup.do through comparisons.do.

/*******************************************************************************
 * assert_same_sort - Compare csort vs sort, stable
 *
 * Compare csort's own row order with an independent stable sort. csort
 * promises stability, so tied rows must retain their original order.
 * - nosortedby: without it csort.ado finishes with sort varlist, stable,
 *   which would repair any wrong order the plugin left
 * - the sort marker is cleared first: data already marked as sorted by
 *   varlist take csort's early exit and the plugin would never run
 * - a witness variable holding the original row number makes the order of
 *   tied rows visible even when the data have no other variable
 *
 *   (nowitness: compare the data as they are, for a dataset of one variable)
 *
 * Syntax: assert_same_sort varlist [, testname(string) algorithm(string) stream(#) verbose nowitness]
 ******************************************************************************/
capture program drop assert_same_sort
program define assert_same_sort
    syntax varlist [, testname(string) ALGorithm(string) STReam(integer 0) VERBOSE NOWITness]

    if "`testname'" == "" local testname "sort `varlist'"
    local opts "`verbose' nosortedby"
    if "`algorithm'" != "" {
        local testname "`testname' [alg=`algorithm']"
        local opts "`opts' algorithm(`algorithm')"
    }
    if `stream' > 0 local opts "`opts' stream(`stream')"

    preserve
    if "`nowitness'" == "" {
        tempvar witness
        quietly gen double `witness' = _n
    }
    _ass_clear_sortedby
    tempfile original stata_sorted
    quietly save `original'
    local expected_n = _N
    local expected_k = c(k)
    quietly sort `varlist', stable
    quietly save `stata_sorted'
    quietly use `original', clear
    _ass_clear_sortedby

    capture quietly csort `varlist', `opts'
    local rc = _rc
    if `rc' != 0 {
        restore
        test_fail "`testname'" "csort returned error `rc'"
        exit
    }

    if `stream' > 0 & r(stream) != 1 {
        restore
        test_fail "`testname'" "requested streaming mode was not used"
        exit
    }

    * Never re-sort the result: doing so repairs an incorrect permutation.
    local dimensions_match = (_N == `expected_n' & c(k) == `expected_k')
    local marker : sortedby
    capture quietly cf _all using `stata_sorted'
    local rc = _rc
    restore
    if `dimensions_match' & `rc' == 0 & "`marker'" == "" {
        test_pass "`testname'"
    }
    else if "`marker'" != "" {
        test_fail "`testname'" "nosortedby left the sort marker `marker'"
    }
    else {
        test_fail "`testname'" "csort output differs from sort, stable"
    }
end

* _ass_clear_sortedby: drop Stata's sort marker without changing the data
* (a real change to a marked variable drops it; the value is then put back)
capture program drop _ass_clear_sortedby
program define _ass_clear_sortedby
    local marked : sortedby
    if "`marked'" == "" | _N == 0 exit
    local v : word 1 of `marked'
    capture confirm string variable `v'
    if _rc {
        mata: __ass_sb_hold = st_data(1, "`v'")
        quietly replace `v' = cond(`v' == 0, 1, 0) in 1
        mata: st_store(1, "`v'", __ass_sb_hold)
    }
    else {
        mata: __ass_sb_hold = st_sdata(1, "`v'")
        quietly replace `v' = cond(`v' == "", "x", "") in 1
        mata: st_sstore(1, "`v'", __ass_sb_hold)
    }
    mata: mata drop __ass_sb_hold
    local marked : sortedby
    if "`marked'" != "" {
        di as error "_ass_clear_sortedby: the marker `marked' survived"
        exit 9
    }
end

/*******************************************************************************
 * assert_same_merge - Compare cmerge vs merge
 *
 * Syntax: assert_same_merge mergetype keyvar using filename [, options]
 ******************************************************************************/
capture program drop assert_same_merge
program define assert_same_merge
    syntax anything using/, [keep(string) GENerate(name) NOGENerate KEEPUSing(string) ///
        testname(string) SORTed ASSert(string) UPDATE REPLACE FORCE NOLabel NONotes NOREPort]

    * Parse merge type and key vars
    gettoken mergetype keyvars : anything

    if "`testname'" == "" local testname "merge `mergetype' `keyvars'"

    * Build option string
    local opts ""
    if "`keep'" != "" local opts "`opts' keep(`keep')"
    if "`generate'" != "" local opts "`opts' generate(`generate')"
    if "`nogenerate'" != "" local opts "`opts' nogenerate"
    if "`keepusing'" != "" local opts "`opts' keepusing(`keepusing')"
    if "`sorted'" != "" local opts "`opts' sorted"
    if "`assert'" != "" local opts "`opts' assert(`assert')"
    if "`update'" != "" local opts "`opts' update"
    if "`replace'" != "" local opts "`opts' replace"
    if "`force'" != "" local opts "`opts' force"
    if "`nolabel'" != "" local opts "`opts' nolabel"
    if "`nonotes'" != "" local opts "`opts' nonotes"

    preserve

    * Save original data
    tempfile original
    quietly save `original'

    * merge sorts tied keys in an order set by sortseed; cmerge keeps the
    * existing order (as a stable sort would). The reference therefore runs on
    * copies of the master and using data sorted stably by the keys when they
    * have ties, so that merge's own row order is defined and compared as is.
    local refusing `"`using'"'
    if "`keyvars'" != "_n" {
        quietly use `"`using'"', clear
        capture isid `keyvars', missok
        if _rc == 459 {
            quietly sort `keyvars', stable
            tempfile using_sorted
            quietly save `using_sorted'
            local refusing `"`using_sorted'"'
        }
        quietly use `original', clear
        capture isid `keyvars', missok
        if _rc == 459 quietly sort `keyvars', stable
    }

    * Run Stata merge (quietly)
    capture quietly merge `mergetype' `keyvars' using `"`refusing'"', `opts'
    local stata_rc = _rc

    if `stata_rc' != 0 {
        restore
        test_fail "`testname'" "Stata merge returned error `stata_rc'"
        exit
    }

    * The reference: rows in merge's order, and its metadata
    local expected_n = _N
    local expected_k = c(k)
    quietly unab expected_vars : _all
    _asm_merge_meta
    mata: _asm_merge_ref = _asm_merge_got
    tempfile stata_merged
    quietly save `stata_merged'

    * Restore and run cmerge
    quietly use `original', clear
    capture quietly cmerge `mergetype' `keyvars' using `"`using'"', `opts' noreport
    local cmerge_rc = _rc

    if `cmerge_rc' != 0 {
        restore
        test_fail "`testname'" "cmerge returned error `cmerge_rc'"
        exit
    }

    * Same rows in the same order, same variables in the same order, and the
    * same storage types, formats, variable and value labels (names and
    * texts), notes and other characteristics, data label and sort marker
    local dimensions_match = (_N == `expected_n' & c(k) == `expected_k')
    quietly unab got_vars : _all
    local cf_rc = 9
    if `dimensions_match' & "`got_vars'" == "`expected_vars'" {
        capture quietly cf _all using `stata_merged'
        local cf_rc = _rc
    }
    _asm_merge_meta
    mata: st_local("meta_diff", _asm_merge_firstdiff(_asm_merge_ref, _asm_merge_got))

    restore

    if !`dimensions_match' {
        test_fail "`testname'" "merged dataset dimensions differ: N=`expected_n', k=`expected_k' in merge"
    }
    else if "`got_vars'" != "`expected_vars'" {
        test_fail "`testname'" "variables differ: merge [`expected_vars'] cmerge [`got_vars']"
    }
    else if `cf_rc' != 0 {
        test_fail "`testname'" "merged values or row order differ from Stata merge"
    }
    else if `"`meta_diff'"' != "" {
        test_fail "`testname'" `"metadata differ: `meta_diff'"'
    }
    else test_pass "`testname'"
end

* _asm_merge_meta: the metadata of the data in memory, one line per item, in
* the Mata string vector _asm_merge_got
capture program drop _asm_merge_meta
program define _asm_merge_meta
    local sorted : sortedby
    local dlabel : data label
    quietly label dir
    local labels `r(names)'
    mata: _asm_merge_got = _asm_merge_lines(st_local("sorted"), st_local("dlabel"), st_local("labels"))
end

capture mata: mata drop _asm_merge_lines()
capture mata: mata drop _asm_merge_firstdiff()
mata:
string colvector _asm_merge_lines(string scalar sorted, string scalar dlabel, string scalar labels)
{
    string colvector out, chars, names, texts
    string scalar v
    real colvector values
    real scalar i, j

    out = ("sort marker: " + sorted) \ ("data label: " + dlabel)
    chars = sort(st_dir("char", "_dta", "*"), 1)
    for (j = 1; j <= rows(chars); j++) {
        out = out \ ("_dta[" + chars[j] + "]: " + st_global("_dta[" + chars[j] + "]"))
    }
    for (i = 1; i <= st_nvar(); i++) {
        v = st_varname(i)
        out = out \ (v + ": " + st_vartype(i) + " " + st_varformat(i) +
            " value label (" + st_varvaluelabel(i) + ") variable label (" + st_varlabel(i) + ")")
        chars = sort(st_dir("char", v, "*"), 1)
        for (j = 1; j <= rows(chars); j++) {
            out = out \ (v + "[" + chars[j] + "]: " + st_global(v + "[" + chars[j] + "]"))
        }
    }
    names = sort(tokens(labels)', 1)
    for (i = 1; i <= rows(names); i++) {
        st_vlload(names[i], values, texts)
        out = out \ ("label " + names[i] + ": " + strofreal(rows(values)) + " entries")
        for (j = 1; j <= rows(values); j++) {
            out = out \ ("label " + names[i] + " " + strofreal(values[j], "%21x") + ": " + texts[j])
        }
    }
    return(out)
}

string scalar _asm_merge_firstdiff(string colvector want, string colvector got)
{
    real scalar i
    for (i = 1; i <= min((rows(want), rows(got))); i++) {
        if (want[i] != got[i]) return("merge [" + want[i] + "] cmerge [" + got[i] + "]")
    }
    if (rows(want) != rows(got)) return("merge has " + strofreal(rows(want)) +
        " items, cmerge " + strofreal(rows(got)))
    return("")
}
end

* merge_vs_cmerge <merge arguments>: run merge, then cmerge with the same
* arguments, on the data in memory. Exits 9, saying what differs, unless both
* give the same return code, the same rows in the same order and the same
* metadata. Leaves cmerge's result in memory and its return code in the
* caller's local cm_rc. For checks that test more about the result. merge's
* order within tied master keys follows set sortseed, so use it on masters
* whose keys are unique or already sorted (assert_same_merge handles ties).
* When both fail with an error other than assert()'s r(9), cmerge must leave
* the master exactly as it was (documented; merge leaves it sorted).
capture program drop merge_vs_cmerge
program define merge_vs_cmerge
    tempfile input reference
    _asm_merge_meta
    mata: _asm_merge_in = _asm_merge_got
    quietly save `input'
    capture quietly merge `0'
    local rc_merge = _rc
    _asm_merge_meta
    mata: _asm_merge_ref = _asm_merge_got
    quietly save `reference'
    quietly use `input', clear
    capture quietly cmerge `0'
    local rc_cmerge = _rc
    c_local cm_rc `rc_cmerge'
    if `rc_merge' != `rc_cmerge' {
        di as error "merge r(`rc_merge'), cmerge r(`rc_cmerge')"
        exit 9
    }
    local against "merge's result"
    if !inlist(`rc_merge', 0, 9) {
        local reference `input'
        mata: _asm_merge_ref = _asm_merge_in
        local against "the master before the failed merge"
    }
    capture quietly cf _all using `reference', all
    if _rc {
        di as error "values, variables or row order differ from `against'"
        exit 9
    }
    _asm_merge_meta
    mata: st_local("meta_diff", _asm_merge_firstdiff(_asm_merge_ref, _asm_merge_got))
    if `"`meta_diff'"' != "" {
        di as error `"metadata differ from `against': `meta_diff'"'
        exit 9
    }
end

/*******************************************************************************
 * assert_same_winsor - Compare cwinsor vs gstats winsor
 *
 * Compares cwinsor output against gstats winsor (from gtools).
 * Numeric values compared using significant figures (default 7 sigfigs).
 * Missing patterns must match exactly.
 *
 * Syntax: assert_same_winsor varlist(numeric), testname(string) [cuts(numlist) p(real) q(real) trim by(varlist) suffix(string) prefix(string) cwinsoropts(string)]
 ******************************************************************************/
capture program drop assert_same_winsor
program define assert_same_winsor
    syntax varlist(numeric), testname(string) [Cuts(numlist min=2 max=2) P(real -1) Q(real -1) TRIM BY(varlist) SUFfix(string) PREfix(string) cwinsoropts(string)]

    * Set default percentiles
    if `p' < 0 & `q' < 0 & "`cuts'" == "" {
        local p = 1
        local q = 99
    }

    * Build cuts string for winsor2
    if "`cuts'" != "" {
        local p : word 1 of `cuts'
        local q : word 2 of `cuts'
    }

    * Build suffix for new variables - always use suffix for comparison
    local suf "_cw"
    if "`suffix'" != "" local suf "`suffix'"
    if "`prefix'" != "" local suf ""

    * Build options for cwinsor - always use suffix or prefix for comparison
    local copts ""
    if "`cuts'" != "" {
        local copts "cuts(`cuts')"
    }
    else {
        local copts "p(`p') q(`q')"
    }
    if "`trim'" != "" local copts "`copts' trim"
    if "`by'" != "" local copts "`copts' by(`by')"
    if "`suffix'" != "" {
        local copts "`copts' suffix(`suffix')"
    }
    else if "`prefix'" != "" {
        local copts "`copts' prefix(`prefix')"
    }
    else {
        * Default: use suffix(_cw) for comparison
        local copts "`copts' suffix(_cw)"
    }
    if "`cwinsoropts'" != "" local copts "`copts' `cwinsoropts'"

    * cwinsor replaces winsor2. gstats uses different trim-boundary rounding.
    * Build options for winsor2
    local gopts "cuts(`p' `q')"
    if "`trim'" != "" local gopts "`gopts' trim"
    if "`by'" != "" local gopts "`gopts' by(`by')"

    * For winsor2, always use suffix to create new variable
    local gopts "`gopts' suffix(_gw)"

    * Both commands start from the same saved input, so a cwinsor that
    * reorders or changes the rows cannot pass because winsor2 then reruns
    * on the data cwinsor left.
    local cvars ""
    foreach v of local varlist {
        local cvar "`v'`suf'"
        if "`prefix'" != "" local cvar "`prefix'`v'"
        local cvars `cvars' `cvar'
    }
    preserve
    foreach v of local varlist {
        * with prefix() the suffix is empty: `v'`suf' would be the source
        if "`prefix'" != "" capture drop `prefix'`v'
        else capture drop `v'`suf'
        capture drop `v'_gw
    }
    quietly ds
    local inputvars `r(varlist)'
    tempfile input cres
    quietly save `input'
    capture cwinsor `varlist', `copts'
    local rc_c = _rc
    if !`rc_c' {
        capture cf `inputvars' using `input'
        if _rc {
            restore
            test_fail "`testname'" "cwinsor changed or reordered the input rows"
            exit
        }
        quietly keep `cvars'
        quietly save `cres'
    }

    * Run winsor2 on the same input
    quietly use `input', clear
    capture winsor2 `varlist', `gopts'
    local rc_g = _rc

    * These are valid-input cases: even matching errors must fail.
    if `rc_c' != `rc_g' {
        restore
        test_fail "`testname'" "cwinsor rc=`rc_c', winsor2 rc=`rc_g'"
        exit
    }

    if `rc_c' != 0 {
        restore
        test_fail "`testname'" "both commands unexpectedly failed with rc=`rc_c'"
        exit
    }
    capture cf `inputvars' using `input'
    if _rc {
        restore
        test_fail "`testname'" "winsor2 reordered the input rows: the comparison cannot align them"
        exit
    }
    quietly merge 1:1 _n using `cres', nogenerate

    * Compare results for each variable
    local all_pass = 1
    local fail_reason ""
    foreach v of local varlist {
        * Determine cwinsor output variable name
        local cvar "`v'`suf'"
        if "`prefix'" != "" local cvar "`prefix'`v'"

        * winsor2 output variable name
        local gvar "`v'_gw"

        * Compare using sigfigs
        quietly count if `cvar' != `gvar' & !missing(`cvar') & !missing(`gvar')
        local ndiff = r(N)

        if `ndiff' > 0 {
            * Use significant figures comparison for floating point tolerance
            tempvar sf
            quietly {
                gen double `sf' = 15 if `cvar' == `gvar'
                replace `sf' = 0 if (`sf' == .) & ((`cvar' == 0) | (`gvar' == 0))
                replace `sf' = -log10(abs(`cvar' - `gvar') / max(abs(`cvar'), abs(`gvar'))) if `sf' == .
                replace `sf' = 0 if `sf' < 0
                replace `sf' = 15 if `sf' > 15 & !missing(`sf')
                replace `sf' = 0 if missing(`sf')
            }

            quietly count if `sf' < $DEFAULT_SIGFIGS & !missing(`cvar') & !missing(`gvar')
            local nfail = r(N)
            drop `sf'

            if `nfail' > 0 {
                local all_pass = 0
                local fail_reason "`v': `nfail' values differ beyond tolerance"
            }
        }

        * Also check missing value patterns match
        quietly count if (missing(`cvar') | missing(`gvar')) & `cvar' != `gvar'
        local nmiss_diff = r(N)
        if `nmiss_diff' > 0 {
            local all_pass = 0
            local fail_reason "`v': `nmiss_diff' missing value patterns differ"
        }
    }

    if `all_pass' {
        test_pass "`testname'"
    }
    else {
        test_fail "`testname'" "`fail_reason'"
    }

    restore
end

/*******************************************************************************
 * _asd_same_vl(a, b): 1 when value labels a and b both do not exist, or both
 * exist and hold the same values and the same text. An empty name counts as
 * a label that does not exist.
 ******************************************************************************/
capture mata: mata drop _asd_same_vl()
mata:
real scalar _asd_same_vl(string scalar a, string scalar b)
{
    real colvector va, vb
    string colvector ta, tb
    real scalar ea, eb
    ea = (a != "")
    if (ea) ea = st_vlexists(a)
    eb = (b != "")
    if (eb) eb = st_vlexists(b)
    if (ea != eb) return(0)
    if (!ea) return(1)
    st_vlload(a, va, ta)
    st_vlload(b, vb, tb)
    if (rows(va) != rows(vb)) return(0)
    if (rows(va) == 0) return(1)
    return(va == vb & ta == tb)
}
end

/*******************************************************************************
 * assert_same_encode - Compare cencode vs encode
 *
 * Runs cencode and then encode on the same input and compares what each
 * creates: every code (missing included), the whole value label (values and
 * text, entries no row uses included), the label attached, storage type,
 * format and variable label. cencode must leave every input variable as it
 * was, rows in the same order (checked against a copy saved before the call,
 * so a reordering cannot move the copy along). Both commands must succeed
 * unless rc(#) names the error both must exit with.
 *
 * Syntax: assert_same_encode varname, testname(string) [generate(name)
 *     label(name) noextend if2(string) in2(string) cencodeopts(string) rc(#)]
 ******************************************************************************/
capture program drop assert_same_encode
program define assert_same_encode
    syntax varname, testname(string) [GENerate(name) LABel(name) noextend if2(string) in2(string) cencodeopts(string) rc(integer 0)]

    * Set default generate name
    if "`generate'" == "" local generate = "encoded"

    * Build if/in conditions
    local ifin ""
    if "`if2'" != "" local ifin "`ifin' if `if2'"
    if "`in2'" != "" local ifin "`ifin' in `in2'"

    * Build options for cencode (includes cencodeopts like verbose, threads)
    local opts "generate(`generate'_c)"
    if "`label'" != "" local opts "`opts' label(`label'_c)"
    if "`noextend'" != "" local opts "`opts' noextend"
    if "`cencodeopts'" != "" local opts "`opts' `cencodeopts'"

    * Build options for Stata encode (no cencodeopts - Stata doesn't support them)
    local opts_stata "generate(`generate'_s)"
    if "`label'" != "" local opts_stata "`opts_stata' label(`label'_s)"
    if "`noextend'" != "" local opts_stata "`opts_stata' noextend"

    local lab_c "`generate'_c"
    local lab_s "`generate'_s"
    if "`label'" != "" {
        local lab_c "`label'_c"
        local lab_s "`label'_s"
    }

    * Compare against a copy of the input saved before the call: a tempvar
    * clone would move with the rows if cencode reordered them.
    capture drop `generate'_c `generate'_s
    capture label drop `generate'_c `generate'_s
    if "`label'" != "" capture label drop `label'_c `label'_s
    quietly ds
    local inputvars `r(varlist)'
    tempfile input
    quietly save `input'
    local source_n = _N

    capture cencode `varlist' `ifin', `opts'
    local rc_c = _rc
    capture cf `inputvars' using `input'
    if _rc | _N != `source_n' {
        test_fail "`testname'" "cencode changed or reordered the input data"
        capture drop `generate'_c
        capture label drop `lab_c'
        exit
    }

    * Run native encode on the same, unchanged input
    capture encode `varlist' `ifin', `opts_stata'
    local rc_s = _rc

    local fail ""
    if `rc_c' != `rc_s' local fail "cencode r(`rc_c'), encode r(`rc_s')"
    else if `rc' != 0 & `rc_c' != `rc' local fail "both gave r(`rc_c'), expected r(`rc')"
    else if `rc' == 0 & `rc_c' != 0 local fail "both commands failed with r(`rc_c')"
    else if `rc' != 0 {
        * Expected error: nothing may be left behind
        capture confirm new variable `generate'_c
        if _rc local fail "cencode left `generate'_c after r(`rc_c')"
        mata: st_local("same", strofreal(_asd_same_vl(st_local("lab_c"), "")))
        if !`same' local fail "`fail' cencode left label `lab_c' after r(`rc_c')"
    }
    else {
        quietly count if `generate'_c != `generate'_s
        if r(N) local fail "`r(N)' codes differ;"
        if "`: value label `generate'_c'" != "`lab_c'" ///
            local fail "`fail' attached label `: value label `generate'_c'' (expected `lab_c');"
        mata: st_local("same", strofreal(_asd_same_vl(st_local("lab_c"), st_local("lab_s"))))
        if !`same' local fail "`fail' value label contents differ;"
        if "`: type `generate'_c'" != "`: type `generate'_s'" ///
            local fail "`fail' type `: type `generate'_c'' vs `: type `generate'_s'';"
        if "`: format `generate'_c'" != "`: format `generate'_s'" ///
            local fail "`fail' format differs;"
        if `"`: variable label `generate'_c'"' != `"`: variable label `generate'_s'"' ///
            local fail "`fail' variable label differs;"
    }

    if "`fail'" == "" {
        if `rc' != 0 test_pass "`testname' (both error as expected)"
        else test_pass "`testname'"
    }
    else test_fail "`testname'" "`fail'"

    * Cleanup
    capture drop `generate'_c `generate'_s
    capture label drop `generate'_c `generate'_s
    if "`label'" != "" {
        capture label drop `label'_c `label'_s
    }
end

/*******************************************************************************
 * assert_same_decode - Compare cdecode vs decode
 *
 * Runs cdecode and then decode on the same input and compares every string
 * exactly, the storage type and the variable label. cdecode must leave every
 * input variable as it was, rows in the same order (checked against a copy
 * saved before the call). Both commands must succeed unless rc(#) names the
 * error both must exit with.
 *
 * Syntax: assert_same_decode varname, testname(string) [generate(name)
 *     maxlength(#) if2(string) in2(string) cdecodeopts(string) rc(#)]
 ******************************************************************************/
capture program drop assert_same_decode
program define assert_same_decode
    syntax varname, testname(string) [GENerate(name) MAXLength(integer 0) if2(string) in2(string) cdecodeopts(string) rc(integer 0)]

    * Set default generate name
    if "`generate'" == "" local generate = "decoded"

    * Build if/in conditions
    local ifin ""
    if "`if2'" != "" local ifin "`ifin' if `if2'"
    if "`in2'" != "" local ifin "`ifin' in `in2'"

    * Build options for cdecode (includes cdecodeopts like verbose, threads)
    local opts "generate(`generate'_c)"
    if `maxlength' > 0 local opts "`opts' maxlength(`maxlength')"
    if "`cdecodeopts'" != "" local opts "`opts' `cdecodeopts'"

    * Build options for Stata decode (no cdecodeopts - Stata doesn't support them)
    local opts_stata "generate(`generate'_s)"
    if `maxlength' > 0 local opts_stata "`opts_stata' maxlength(`maxlength')"

    * Compare against a copy of the input saved before the call: a tempvar
    * clone would move with the rows if cdecode reordered them.
    capture drop `generate'_c `generate'_s
    quietly ds
    local inputvars `r(varlist)'
    tempfile input
    quietly save `input'
    local source_n = _N

    capture cdecode `varlist' `ifin', `opts'
    local rc_c = _rc
    capture cf `inputvars' using `input'
    if _rc | _N != `source_n' {
        test_fail "`testname'" "cdecode changed or reordered the input data"
        capture drop `generate'_c
        exit
    }

    * Run native decode on the same, unchanged input
    capture decode `varlist' `ifin', `opts_stata'
    local rc_s = _rc

    local fail ""
    if `rc_c' != `rc_s' local fail "cdecode r(`rc_c'), decode r(`rc_s')"
    else if `rc' != 0 & `rc_c' != `rc' local fail "both gave r(`rc_c'), expected r(`rc')"
    else if `rc' == 0 & `rc_c' != 0 local fail "both commands failed with r(`rc_c')"
    else if `rc' != 0 {
        capture confirm new variable `generate'_c
        if _rc local fail "cdecode left `generate'_c after r(`rc_c')"
    }
    else {
        quietly count if `generate'_c != `generate'_s
        if r(N) local fail "`r(N)' values differ;"
        if "`: type `generate'_c'" != "`: type `generate'_s'" ///
            local fail "`fail' type `: type `generate'_c'' vs `: type `generate'_s'';"
        if `"`: variable label `generate'_c'"' != `"`: variable label `generate'_s'"' ///
            local fail "`fail' variable label differs;"
    }

    if "`fail'" == "" {
        if `rc' != 0 test_pass "`testname' (both error as expected)"
        else test_pass "`testname'"
    }
    else test_fail "`testname'" "`fail'"

    * Cleanup
    capture drop `generate'_c `generate'_s
end

/*******************************************************************************
 * assert_same_destring - Compare cdestring vs destring
 *
 * Runs cdestring and destring on the same saved input and compares the whole
 * dataset each leaves: variable names and order, storage types, formats,
 * variable labels, every value exactly (extended missing codes included),
 * row order and the sort marker. Both must succeed unless rc(#) names the
 * error both must exit with; a failing cdestring must leave the data as they
 * were. The data in memory are restored afterwards.
 *
 * Syntax: assert_same_destring varlist(string), testname(string)
 *     [generate(stems) replace ignore("chars") force float percent dpcomma rc(#)]
 * generate(a b) makes both commands write a_g and b_g. ignore() is passed as
 * written, so ignore("") reaches both commands. destring takes no if or in,
 * so qualified calls are checked in the case files against destring's output.
 ******************************************************************************/
capture program drop assert_same_destring
program define assert_same_destring
    syntax varlist(string), testname(string) [GENerate(string) replace ///
        IGnore(string asis) force float percent dpcomma rc(integer 0)]

    * generate() names stems: both commands write <stem>_g
    local opts ""
    if `"`generate'"' != "" {
        local outputs ""
        foreach v of local generate {
            local outputs "`outputs' `v'_g"
        }
        local opts "generate(`outputs')"
    }
    else if "`replace'" != "" local opts "replace"
    else {
        test_fail "`testname'" "must specify generate or replace"
        exit
    }
    if `"`ignore'"' != "" local opts `"`opts' ignore(`ignore')"'
    foreach o in force float percent dpcomma {
        if "``o''" != "" local opts "`opts' `o'"
    }

    tempfile input candidate
    quietly save `"`input'"'

    capture cdestring `varlist', `opts'
    local rc_c = _rc
    local why ""
    if `rc_c' {
        capture cf _all using `"`input'"', all
        if _rc local why "a failed cdestring changed the data"
        unab vars_now : _all
        quietly describe using `"`input'"', varlist
        if "`vars_now'" != "`r(varlist)'" local why "a failed cdestring changed the variables"
    }
    else {
        local sort_c : sortedby
        quietly save `"`candidate'"'
    }

    quietly use `"`input'"', clear
    capture destring `varlist', `opts'
    local rc_s = _rc

    if `rc_c' != `rc_s' {
        local why "cdestring rc=`rc_c', destring rc=`rc_s'"
    }
    else if `rc_c' != `rc' {
        if `rc' local why "both commands exited with r(`rc_c'), not the expected r(`rc')"
        else local why "both commands failed with r(`rc_c')"
    }
    else if !`rc_c' {
        local sort_s : sortedby
        unab vars_s : _all
        quietly describe using `"`candidate'"', varlist
        local vars_c `r(varlist)'
        if "`vars_c'" != "`vars_s'" {
            local why "variables [`vars_c'] differ from destring's [`vars_s']"
        }
        else if "`sort_c'" != "`sort_s'" {
            local why "sort marker [`sort_c'] differs from destring's [`sort_s']"
        }
        else {
            * Types, formats and labels of the candidate's variables
            local meta_s ""
            foreach v of local vars_s {
                local meta_s `"`meta_s' `v':`: type `v'':`: format `v'':`: variable label `v''"'
            }
            preserve
            quietly use `"`candidate'"', clear
            local meta_c ""
            foreach v of local vars_c {
                local meta_c `"`meta_c' `v':`: type `v'':`: format `v'':`: variable label `v''"'
            }
            restore
            if `"`meta_c'"' != `"`meta_s'"' {
                local why `"types, formats or labels [`meta_c'] vs destring's [`meta_s']"'
            }
            else {
                capture cf _all using `"`candidate'"'
                if _rc {
                    local bad ""
                    foreach v of local vars_s {
                        capture cf `v' using `"`candidate'"'
                        if _rc local bad "`bad' `v'"
                    }
                    local why "values or row order differ in:`bad'"
                }
            }
        }
    }

    quietly use `"`input'"', clear
    if `"`why'"' != "" test_fail "`testname'" `"`why'"'
    else test_pass "`testname'"
end

/*******************************************************************************
 * assert_same_rangestat - Compare crangestat vs rangestat
 *
 * Runs both crangestat and rangestat with the same stat/variable/options,
 * then compares results using significant figures.
 *
 * A missing or failing reference cannot validate numeric parity.
 *
 * Syntax: assert_same_rangestat statname sourcevar, interval(string) [by(varlist) excludeself testname(string) minsf(real 7)]
 ******************************************************************************/
capture program drop assert_same_rangestat
program define assert_same_rangestat
    syntax anything(name=spec), INTerval(string) [BY(varlist) EXCLUDEself testname(string) minsf(real 7)]

    * Parse statname and sourcevar from spec
    gettoken statname sourcevar : spec
    local sourcevar = strtrim("`sourcevar'")

    if "`sourcevar'" == "" {
        di as error "assert_same_rangestat: must specify statname and sourcevar"
        exit 198
    }

    if "`testname'" == "" local testname "rangestat (`statname') `sourcevar', interval(`interval')"

    * Build common options
    local opts ""
    if "`by'" != "" local opts "`opts' by(`by')"
    if "`excludeself'" != "" local opts "`opts' excludeself"

    * Variable names for comparison
    local ctools_var "__brs_ctools"
    local rangestat_var "`sourcevar'_`statname'"

    preserve

    * Clean up pre-existing variables
    capture drop `ctools_var'
    capture drop `rangestat_var'

    * Both commands start from the same saved input, so a crangestat that
    * reorders or changes the rows cannot pass because rangestat then reruns
    * on the data crangestat left.
    quietly ds
    local inputvars `r(varlist)'
    tempfile input cres
    quietly save `input'

    * Run crangestat
    capture quietly crangestat (`statname') `ctools_var'=`sourcevar', interval(`interval') `opts'
    local crangestat_rc = _rc

    if `crangestat_rc' != 0 {
        restore
        test_fail "`testname'" "crangestat returned error `crangestat_rc'"
        exit
    }
    capture confirm variable `ctools_var'
    if !_rc capture cf `inputvars' using `input'
    if _rc {
        restore
        test_fail "`testname'" "crangestat changed or reordered the input rows, or left no output"
        exit
    }
    quietly keep `ctools_var'
    quietly save `cres'

    * Check if rangestat is installed
    capture which rangestat
    if _rc != 0 {
        restore
        test_fail "`testname'" "rangestat reference is not installed"
        exit
    }

    * Run rangestat on the same input (capture in case stat is unsupported)
    quietly use `input', clear
    capture quietly rangestat (`statname') `sourcevar', interval(`interval') `opts'
    local rangestat_rc = _rc

    if `rangestat_rc' != 0 {
        restore
        test_fail "`testname'" "rangestat reference returned error `rangestat_rc'"
        exit
    }
    capture cf `inputvars' using `input'
    if _rc {
        restore
        test_fail "`testname'" "rangestat reordered the input rows: the comparison cannot align them"
        exit
    }
    quietly merge 1:1 _n using `cres', nogenerate

    * Both succeeded — compare results
    * Check for mismatched missing patterns
    quietly count if missing(`ctools_var') != missing(`rangestat_var')
    local nmiss_diff = r(N)

    if `nmiss_diff' > 0 {
        restore
        test_fail "`testname'" "`nmiss_diff' obs with mismatched missing patterns"
        exit
    }

    * Compare using assert_var_equal
    assert_var_equal `ctools_var' `rangestat_var' `minsf' "`testname'"

    restore
end

/*******************************************************************************
 * assert_same_range_pctile - Window percentiles against Stata's _pctile
 *
 * rangestat does not implement these statistics. crangestat follows Stata's
 * default percentile rule (_pctile, summarize, detail, collapse, egen pctile),
 * so the reference runs _pctile on each row's window: the rows whose key lies
 * in [key + low, key + high] (a bound of . is unbounded), within by() groups,
 * with a nonmissing key, and without the row itself under excludeself. IQR is
 * p75 - p25. Rows with a missing key, or windows without a nonmissing source
 * value, have a missing reference.
 ******************************************************************************/
capture program drop assert_same_range_pctile
program define assert_same_range_pctile
    syntax anything(name=spec), INTerval(string) testname(string) [BY(varlist) EXCLUDEself]
    gettoken stat source : spec
    confirm numeric variable `source'
    tokenize `interval'
    local key `1'
    local lower `2'
    local upper `3'
    confirm numeric variable `key'
    if "`stat'" == "iqr" local plist 25 75
    else if "`stat'" == "median" local plist 50
    else {
        assert inlist("`stat'", "p1", "p5", "p10", "p25", "p75", "p90", "p95", "p99")
        local plist = substr("`stat'", 2, .)
    }

    preserve
    tempvar reference row ingroup
    quietly gen double `reference' = .
    quietly gen long `row' = _n
    forvalues i = 1/`=_N' {
        if missing(`key'[`i']) continue
        local cond !missing(`key')
        if "`lower'" != "." local cond `cond' & `key' >= `key'[`i'] + (`lower')
        if "`upper'" != "." local cond `cond' & `key' <= `key'[`i'] + (`upper')
        foreach b of local by {
            local cond `cond' & `b' == `b'[`i']
        }
        if "`excludeself'" != "" local cond `cond' & `row' != `i'
        quietly count if `cond' & !missing(`source')
        if r(N) == 0 continue
        quietly _pctile `source' if `cond', percentiles(`plist')
        if "`stat'" == "iqr" quietly replace `reference' = r(r2) - r(r1) in `i'
        else quietly replace `reference' = r(r1) in `i'
    }
    capture drop __brp_ctools
    quietly ds
    local inputvars `r(varlist)'
    tempfile input
    quietly save `input'
    capture quietly crangestat (`stat') __brp_ctools=`source', interval(`interval') ///
        `=cond("`by'" != "", "by(`by')", "")' `excludeself'
    local rc = _rc
    if `rc' {
        restore
        test_fail "`testname'" "crangestat returned error `rc'"
        exit
    }
    * The reference was computed on the rows in their original order: a
    * crangestat that reorders them would carry the reference along, and one
    * that changes the inputs would not be checked against them.
    capture assert `row' == _n
    if _rc {
        restore
        test_fail "`testname'" "crangestat reordered the rows"
        exit
    }
    capture confirm variable __brp_ctools
    if !_rc capture cf `inputvars' using `input'
    if _rc {
        restore
        test_fail "`testname'" "crangestat changed the input rows, or left no output"
        exit
    }
    assert_var_equal __brp_ctools `reference' $DEFAULT_SIGFIGS "`testname'"
    restore
end
