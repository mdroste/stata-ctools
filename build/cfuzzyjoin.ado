*! version 1.7.1 20261227 github.com/mdroste/stata-ctools
*! C-accelerated fuzzy joins: record linkage, similarity joins and grouping of similar strings (ctools)
*! original: reclink 1.7 (January 14, 2010) by Michael Blasnik
*! original: matchit 1.5.2 (May 2020) by Julio D. Raffo
*! original: strgroup 1.0.4 (December 17, 2021) by Julian Reif
*! original: see help cfuzzyjoin for details

* cfuzzyjoin link   reclink's record linkage: the best fuzzy match of each
*                   master observation, scored from several variables
* cfuzzyjoin match  matchit's similarity join of two datasets (or the
*                   similarity of two columns): every pair above a threshold
* cfuzzyjoin group  strgroup's groups of similar strings (Levenshtein)
*
* The ado file parses, checks and lays out the data; finding the matches,
* scoring them and writing the results is done by the plugin.

capture mata: mata drop _cfj_strl_hold()
capture mata: mata drop _cfj_strl_fill()
mata:
/* Hold the strL variables of the using data (all observations) */
void _cfj_strl_hold(string scalar vars)
{
    external string matrix _cfj_strl_values
    _cfj_strl_values = st_sdata(., tokens(vars))
}

/* Copy them into the output: row r takes using observation urow[r] */
void _cfj_strl_fill(string scalar vars, string scalar urow)
{
    external string matrix _cfj_strl_values
    real colvector u
    real scalar i, j
    string rowvector v

    v = tokens(vars)
    u = st_data(., urow)
    for (i = 1; i <= rows(u); i++) {
        if (u[i] >= .) continue
        for (j = 1; j <= cols(v); j++) st_sstore(i, v[j], _cfj_strl_values[u[i], j])
    }
    _cfj_strl_values = J(0, 0, "")
}
end

program define cfuzzyjoin, rclass byable(onecall)
    version 14.1
    _ctools_protect cfuzzyjoin
    local __ct_by
    if _by() local __ct_by by `_byvars' `_byrc0':
    nobreak {
        capture noisily break version `=_caller()': `__ct_by' _cfuzzyjoin_run `macval(0)'
        local __ct_rc = _rc
        if "`__ct_saved'" != "" _ctools_protect restore `__ct_saved'
    }
    return add
    exit `__ct_rc'
end

program define _cfuzzyjoin_run, rclass byable(onecall)
    version 14.1
    gettoken sub rest : 0, parse(" ,")
    local byvars
    if _by() local byvars `_byvars'
    if !inlist("`sub'", "group", "link", "match") {
        di as error `"cfuzzyjoin: unknown subcommand `sub'; use link, match or group"'
        exit 198
    }
    if "`sub'" != "group" & "`byvars'" != "" {
        di as error "cfuzzyjoin `sub' may not be combined with by"
        exit 190
    }
    * A failure after a plugin call can leave the plugin's scalars behind
    * (_cfuzzyjoin_t_* under verbose); drop them on every error exit.
    if "`sub'" == "group" capture noisily _cfuzzyjoin_group `rest' byvars(`byvars')
    else capture noisily _cfuzzyjoin_`sub' `rest'
    local rc = _rc
    if "`__cfj_match_texts'" != "" {
        capture mata: mata drop _cfj_match_textm
        capture mata: mata drop _cfj_match_textu
    }
    if `rc' {
        capture _ctools_cleanup cfuzzyjoin
        * an error between plugin calls can leave staged data in the plugin
        capture plugin call ctools_plugin, "cfuzzyjoin clear"
        capture mata: mata drop _cfj_strl_values
        exit `rc'
    }
    return add
end

* -----------------------------------------------------------------------------
* Loading the plugin
* -----------------------------------------------------------------------------
program define _cfuzzyjoin_plugin
    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    c_local __cfj_plugin "`__ctools_plugin'"
end

* =============================================================================
* group: strgroup
* =============================================================================
program define _cfuzzyjoin_group, rclass
    version 14.1
    syntax varname [if] [in], GENerate(name) THRESHold(real) [first NORMalize(string) ///
        noCLEAN force Verbose THReads(integer 0) byvars(string) COMPAT(string) LONGText]
    if !inrange(`threads', 0, 256) {
        di as error "threads() must be between 0 and 256"
        exit 198
    }
    if "`compat'" != "" {
        if "`compat'" != "strgroup" | "`longtext'" != "" error 198
        syntax anything(everything), COMPAT(string) [THReads(integer 0) Verbose byvars(string) *]
        if "`byvars'" != "" local prefix by `byvars':
        `prefix' strgroup `macval(anything)', `macval(options)'
        return add
        exit
    }
    if _N > 2147483647 exit 920
    local timing = "`verbose'" != ""
    if `timing' quietly _ctools_clock __ct_start
    * strgroup excludes missing strings (they would spoil the normalization)
    marksample touse, strok
    confirm new var `generate'
    confirm string var `varlist'

    local normalize `"`=lower(`"`normalize'"')'"'
    if !inlist(`"`normalize'"', "", "longer", "shorter", "none") {
        di as error `"Normalization '`normalize'' not allowed"'
        exit 198
    }
    * strgroup means to require an integer threshold under normalize(none),
    * but its check runs after normalize() has become a number and never
    * fires: a fractional threshold is accepted (a distance of at most 1.5 is
    * a distance of at most 1)
    if `threshold' <= 0 {
        di as error "{cmd:threshold(}{it:#}{cmd:)} must be greater than 0"
        exit 198
    }
    local norm = cond("`normalize'" == "longer", 1, cond("`normalize'" == "none", 2, 0))
    * by-groups must be in sort order, as by requires
    local nby : word count `byvars'
    if `nby' {
        local sorted : sortedby
        local lead
        forvalues j = 1/`nby' {
            local lead `lead' `: word `j' of `sorted''
        }
        if "`: list retokenize lead'" != "`: list retokenize byvars'" {
            di as error "not sorted"
            exit 5
        }
    }
    local threadopt
    if `threads' > 0 local threadopt threads(`threads')
    local flags `longtext'
    if "`first'" != "" local flags `flags' first
    if "`clean'" != "noclean" local flags `flags' clean
    if "`verbose'" != "" local flags `flags' verbose

    _cfuzzyjoin_plugin
    * one block, so that Break at any point of it drops the new variable
    capture noisily {
        quietly gen long `generate' = .
        _ctools_strw `varlist' `byvars' `generate' `touse'
        if `timing' quietly _ctools_clock __ct_call
        plugin call ctools_plugin `varlist' `byvars' `generate' `touse', ///
            "cfuzzyjoin `threadopt' group nby=`nby' normalize=`norm' threshold(`threshold') `flags'"
    }
    local rc = _rc
    if `rc' {
        capture drop `generate'
        exit `rc'
    }
    if `timing' quietly _ctools_clock __ct_done
    return scalar N = scalar(_cfuzzyjoin_N)
    return scalar groups = scalar(_cfuzzyjoin_ngroups)
    return scalar distinct = scalar(_cfuzzyjoin_nunique)
    if `timing' {
        quietly _ctools_clock __ct_now
        local load = scalar(_cfuzzyjoin_t_load)
        local group = scalar(_cfuzzyjoin_t_compute)
        local store = scalar(_cfuzzyjoin_t_store)
        local ctotal = `load' + `group' + `store'
        _ctools_timing cfuzzyjoin group, c("Data load" `load' "Grouping" `group' ///
            "Data store" `store') ctotal(`ctotal') ///
            stata("Pre-plugin setup" `=`__ct_call' - `__ct_start'' ///
            "Plugin call overhead" `=`__ct_done' - `__ct_call' - `ctotal'' ///
            "Post-plugin cleanup" `=`__ct_now' - `__ct_done'') wall(`=`__ct_now' - `__ct_start'') ///
            info("Strings" `=scalar(_cfuzzyjoin_N)' ///
            "Distinct strings" `=scalar(_cfuzzyjoin_nunique)' ///
            "Parts compared" `=scalar(_cfuzzyjoin_nparts)' ///
            "Distance computations" `=scalar(_cfuzzyjoin_pairs)' ///
            "Groups" `=scalar(_cfuzzyjoin_ngroups)') ///
            threads(`=scalar(_cfuzzyjoin_threads)') openmp(`=scalar(_cfuzzyjoin_openmp_enabled)')
    }
    capture _ctools_cleanup cfuzzyjoin
end

* =============================================================================
* match: matchit
* =============================================================================
program define _cfuzzyjoin_match, rclass
    version 14.1
    local original `"`0'"'
    syntax varlist(min=2 max=2) [using/] [, IDUsing(name) TXTUsing(name) ///
        SIMilmethod(string asis) Weights(string) WGTFile(string) Score(string) ///
        Threshold(real .5) Flag(real 20) DIagnose STOPWordsauto SWThreshold(real .2) ///
        OVERride Generate(string) KEEPMata TIme Verbose THReads(integer 0) COMPAT(string) STRICTWeights]
    if !inrange(`threads', 0, 256) {
        di as error "threads() must be between 0 and 256"
        exit 198
    }
    * matchit resolves user-defined simf_*, weight_* and score_* Mata
    * callbacks dynamically. Delegate only those extensions; built-in
    * methods keep the compiled path, including their argument checks.
    gettoken method : similmethod, parse(", ")
    local builtin bigram ngram ngram_circ token cotoken scotoken tkngram firstgram soundex soundex_nara soundex_fk soundex_ext nysiis_fk token_soundex tokenwrap
    local custom = ("`method'" != "" & !`: list method in builtin') | ///
        !inlist("`weights'", "", "noweights", "simple", "root", "log") | ///
        !inlist("`score'", "", "jaccard", "simple", "minsimple")
    if "`method'" == "tokenwrap" {
        gettoken method rest : similmethod, parse(",")
        gettoken comma rest : rest, parse(",")
        local wrapped = strtrim(`"`rest'"')
        * the documented form quotes the function: tokenwrap, "soundex"
        gettoken wrapfunc wrapextra : wrapped
        if `"`wrapextra'"' == "" local wrapped `"`wrapfunc'"'
        if !inlist(`"`wrapped'"', "soundex", "soundex_nara", "soundex_fk", "soundex_ext", "nysiis_fk") local custom 1
    }
    if !inlist("`compat'", "", "matchit") error 198
    if "`strictweights'" != "" & (`custom' | "`compat'" != "" | `"`using'"' == "" | ///
        `"`wgtfile'"' == "" | inlist("`weights'", "", "noweights") | "`stopwordsauto'" != "") {
        di as error "strictweights requires a compiled join with weights() and wgtfile() and without stopwordsauto"
        exit 198
    }
    if `custom' | "`compat'" == "matchit" {
        local 0 `"`original'"'
        syntax anything(everything) [, THReads(integer 0) Verbose COMPAT(string) *]
        * matchit 1.5.2 leaves callback pointers to loaded code with
        * keepmata and on some errors. Release them before clear all can
        * unload the ado. Preserve caller objects under these names.
        local callbacks scorefunc_p similfunc_p
        if !inlist("`weights'", "", "noweights") local callbacks `callbacks' weightfunc_p
        foreach cb of local callbacks {
            tempname prior
            capture mata: `prior' = `cb'
            if !_rc local held_`cb' `prior'
        }
        capture noisily matchit `macval(anything)', `macval(options)'
        local rc = _rc
        foreach cb of local callbacks {
            capture mata: mata drop `cb'
            if "`held_`cb''" != "" {
                mata: `cb' = `held_`cb''
                mata: mata drop `held_`cb''
            }
        }
        if `rc' exit `rc'
        return add
        exit
    }
    if _N > 2147483647 exit 920
    * verbose: wall-clock stamps around each plugin call (__ct_*), and the
    * plugin's phase times (scalars _cfuzzyjoin_t_*)
    local timing = "`verbose'" != ""
    if `timing' {
        quietly _ctools_clock __ct_start
        local __t_wcall 0
    }
    if "`using'" == "" {
        local match columns
        tokenize `varlist'
        local str1 `1'
        local str2 `2'
        di "Matching columns `str1' and `str2'"
        confirm string variable `str1'
        confirm string variable `str2'
    }
    else {
        local match index
        tokenize `varlist'
        local idmaster `1'
        local txtmaster `2'
        di "Matching current dataset with `using'"
        confirm numeric variable `idmaster'
        confirm string variable `txtmaster'
        local curtype1 : type `txtmaster'
        * use's rule: .dta is assumed when no extension is given
        local ufile `"`using'"'
        capture confirm file `"`ufile'"'
        if _rc & !strpos(substr(`"`ufile'"', length(`"`ufile'"') - 3, 4), ".") local ufile `"`ufile'.dta"'
        confirm file `"`ufile'"'
        if "`idusing'" == "" | "`txtusing'" == "" {
            di as error "options idusing() and txtusing() are required with using"
            exit 198
        }
        quietly describe
        if r(changed) > 0 & "`override'" == "" {
            di " "
            di "(!) Unsaved changes will be destroyed after running matching procedure."
            di "    (note: use OVERRIDE option to bypass warning)"
            error 4
        }
    }
    if "`weights'" == "" local weights noweights
    local wopt none
    if "`weights'" != "noweights" {
        if !inlist("`weights'", "simple", "root", "log") {
            di "`weights' not found as a weights function. Check spelling."
            exit 3499
        }
        di "Applying weights function: `weights'"
        local wopt `weights'
        if `"`wgtfile'"' != "" {
            local wfile `"`wgtfile'"'
            capture confirm file `"`wfile'"'
            if _rc & !strpos(substr(`"`wfile'"', length(`"`wfile'"') - 3, 4), ".") local wfile `"`wfile'.dta"'
            confirm file `"`wfile'"'
        }
    }
    else local wgtfile
    * similmethod(): a name, then the function's arguments after a comma
    local __cfj_sim `"`similmethod'"'
    if `"`__cfj_sim'"' == "" local __cfj_sim bigram
    gettoken similfunc : __cfj_sim, parse(", ")
    di "Similarity function: `similfunc'"
    if "`score'" == "" local score jaccard
    if !inlist("`score'", "jaccard", "simple", "minsimple") {
        di "`score' not found as a score computing function. Check spelling."
        exit 3499
    }
    if "`time'" != "" di c(current_date) " " c(current_time)
    if `flag' != 20 | "`keepmata'" != "" di as txt "note: use compat(matchit) for progress and retained Mata objects"
    if `flag' <= 0 {
        di "Flag cannot equal or lower than zero."
        exit
    }
    local threadopt
    if `threads' > 0 local threadopt threads(`threads')
    local common score(`score') weights(`wopt')
    if `"`wgtfile'"' != "" local common `common' wgtfile `strictweights'
    local vflag
    if `timing' {
        local vflag verbose
        local common `common' verbose
    }

    _cfuzzyjoin_plugin

    * -------------------------------------------------------------------------
    * Two columns
    * -------------------------------------------------------------------------
    if "`match'" == "columns" {
        if "`generate'" == "" local similscore similscore
        else local similscore `generate'
        capture confirm new variable `similscore'
        if _rc {
            di "`similscore' does not seem a valid name for the score variable."
            error _rc
        }
        if `"`wgtfile'"' != "" {
            di "Loading `wgtfile' as weights file..." _continue
            preserve
            quietly use `"`wfile'"', clear
            if _N > 2147483647 exit 920
            confirm string variable grams
            confirm numeric variable freq
            _ctools_strw grams freq
            if `timing' quietly _ctools_clock __ct_call
            plugin call ctools_plugin grams freq, "cfuzzyjoin `threadopt' match_weights `vflag'"
            if `timing' {
                quietly _ctools_clock __ct_done
                local __t_wcall = `__ct_done' - `__ct_call'
            }
            restore
            di "Done!"
        }
        quietly gen double `similscore' = .
        _ctools_strw `str1' `str2' `similscore'
        if `timing' quietly _ctools_clock __ct_call
        capture noisily plugin call ctools_plugin `str1' `str2' `similscore', ///
            "cfuzzyjoin `threadopt' match_columns `common'"
        local rc = _rc
        if `rc' {
            capture drop `similscore'
            capture plugin call ctools_plugin, "cfuzzyjoin clear"
            exit `rc'
        }
        if `timing' quietly _ctools_clock __ct_done
        di "Done!"
        if "`time'" != "" di c(current_date) " " c(current_time)
        if `timing' {
            quietly _ctools_clock __ct_now
            local wtime 0
            if `"`wgtfile'"' != "" local wtime = scalar(_cfuzzyjoin_t_weights)
            local grams = scalar(_cfuzzyjoin_t_grams)
            local scores = scalar(_cfuzzyjoin_t_compute)
            local ctotal = `wtime' + `grams' + `scores'
            local wrow
            if `"`wgtfile'"' != "" local wrow `""Weights file" `wtime'"'
            local calls = `__t_wcall' + `__ct_done' - `__ct_call'
            _ctools_timing cfuzzyjoin match, c(`wrow' "Grams" `grams' ///
                "Scores and store" `scores') ctotal(`ctotal') ///
                stata("Pre-plugin setup" `=`__ct_call' - `__ct_start' - `__t_wcall'' ///
                "Plugin call overhead" `=`calls' - `ctotal'' ///
                "Post-plugin cleanup" `=`__ct_now' - `__ct_done'') wall(`=`__ct_now' - `__ct_start'') ///
                info("Observations" `=_N') ///
                threads(`=scalar(_cfuzzyjoin_threads)') openmp(`=scalar(_cfuzzyjoin_openmp_enabled)')
        }
        capture _ctools_cleanup cfuzzyjoin
        exit
    }

    * -------------------------------------------------------------------------
    * Two datasets: the result replaces the data in memory
    * -------------------------------------------------------------------------
    local mopts `common' threshold(`threshold')
    if "`stopwordsauto'" != "" local mopts `mopts' stopwords swthreshold(`swthreshold')
    if "`diagnose'" != "" local mopts `mopts' diagnose
    preserve
    _ctools_strw `idmaster' `txtmaster'
    if `timing' {
        local __n_master = _N
        quietly _ctools_clock __ct_call
    }
    if "`curtype1'" == "strL" {
        c_local __cfj_match_texts 1
        mata: _cfj_match_textm = st_sdata(., st_local("txtmaster"))
    }
    plugin call ctools_plugin `idmaster' `txtmaster', "cfuzzyjoin `threadopt' match_master `vflag'"
    if `timing' {
        quietly _ctools_clock __ct_done
        local __t_setup = `__ct_call' - `__ct_start'
        local __t_calls = `__ct_done' - `__ct_call'
        local __ct_mark `__ct_done'
    }
    if `"`wgtfile'"' != "" {
        di "Loading `wgtfile' as weights file..." _continue
        quietly use `"`wfile'"', clear
        if _N > 2147483647 exit 920
        confirm string variable grams
        confirm numeric variable freq
        _ctools_strw grams freq
        if `timing' quietly _ctools_clock __ct_call
        plugin call ctools_plugin grams freq, "cfuzzyjoin `threadopt' match_mweights `vflag'"
        if `timing' {
            quietly _ctools_clock __ct_done
            local __t_wcall = `__ct_done' - `__ct_call'
        }
        di "Done!"
    }
    di "Loading USING file: `using'"
    quietly use `"`ufile'"', clear
    if _N > 2147483647 exit 920
    confirm numeric variable `idusing'
    confirm string variable `txtusing'
    local curtype2 : type `txtusing'
    if "`curtype2'" == "strL" {
        c_local __cfj_match_texts 1
        mata: _cfj_match_textu = st_sdata(., st_local("txtusing"))
    }
    if "`stopwordsauto'" != "" {
        di "Generating stopwords automatically, threshold set at:" `swthreshold'
    }
    di "Indexing USING file."
    di "Computing results"
    _ctools_strw `idusing' `txtusing'
    if `timing' {
        local __n_using = _N
        quietly _ctools_clock __ct_call
        local __t_read = `__ct_call' - `__ct_mark' - `__t_wcall'
    }
    capture noisily plugin call ctools_plugin `idusing' `txtusing', ///
        "cfuzzyjoin `threadopt' match_using `mopts'"
    local rc = _rc
    if `timing' {
        quietly _ctools_clock __ct_done
        local __t_calls = `__t_calls' + `__t_wcall' + `__ct_done' - `__ct_call'
        local __ct_mark `__ct_done'
    }
    if `rc' {
        capture plugin call ctools_plugin, "cfuzzyjoin clear"
        exit `rc'
    }
    if "`strictweights'" != "" & "`cfj_imputed'" == "" {
        capture plugin call ctools_plugin, "cfuzzyjoin clear"
        di as error "strictweights requires an updated ctools plugin"
        exit 601
    }
    if "`cfj_imputed'" != "" {
        if `cfj_imputed' > 0 di as txt "note: assigned frequency 1 to `cfj_imputed' distinct grams absent from wgtfile()"
        return scalar N_imputed = `cfj_imputed'
    }
    if "`stopwordsauto'" != "" di "Done!"

    * Names: matchit renames the using variables (and the score) that clash
    * with the master's
    if "`generate'" == "" local similscore similscore
    else local similscore `generate'
    local i 1
    local vartemp `idusing'
    while inlist("`vartemp'", "`idmaster'", "`txtmaster'") {
        local vartemp `idusing'`i'
        local ++i
    }
    local idusing `vartemp'
    local i 1
    local vartemp `txtusing'
    while inlist("`vartemp'", "`idmaster'", "`txtmaster'", "`idusing'") {
        local vartemp `txtusing'`i'
        local ++i
    }
    local txtusing `vartemp'
    local i 1
    local vartemp `similscore'
    while inlist("`vartemp'", "`idmaster'", "`txtmaster'", "`idusing'", "`txtusing'") {
        local vartemp `similscore'`i'
        local ++i
    }
    local similscore `vartemp'

    * Storage types: those compress leaves (matchit compresses its result)
    local npairs = scalar(_cfuzzyjoin_npairs)
    local tnames byte int long float double
    if `npairs' > 0 {
        local t1 : word `=scalar(_cfuzzyjoin_type_idm)' of `tnames'
        local t2 = "str" + string(scalar(_cfuzzyjoin_len_txtm))
        local t3 : word `=scalar(_cfuzzyjoin_type_idu)' of `tnames'
        local t4 = "str" + string(scalar(_cfuzzyjoin_len_txtu))
        local t5 : word `=scalar(_cfuzzyjoin_type_score)' of `tnames'
        if scalar(_cfuzzyjoin_len_txtm) > 2045 local t2 strL
        if scalar(_cfuzzyjoin_len_txtu) > 2045 local t4 strL
    }
    else {
        local t1 double
        local t2 `curtype1'
        local t3 double
        local t4 `curtype2'
        local t5 double
    }
    local longtext
    local rowvars
    if `npairs' > 0 & ("`t2'" == "strL" | "`t4'" == "strL") {
        tempvar mrow urow
        local rowvars `mrow' `urow'
        local longtext longtext
    }
    nobreak {
        quietly drop _all
        label drop _all
        quietly set obs `npairs'
        mata: (void) st_addvar(tokens("`t1' `t2' `t3' `t4' `t5'"), ///
            tokens("`idmaster' `txtmaster' `idusing' `txtusing' `similscore'"), 1)
        if "`longtext'" != "" mata: (void) st_addvar(("long", "long"), tokens(st_local("rowvars")), 1)
        * matchit makes them double, and compress keeps the format
        format `idmaster' `idusing' `similscore' %10.0g
        if `timing' quietly _ctools_clock __ct_call
        capture noisily plugin call ctools_plugin `idmaster' `txtmaster' `idusing' `txtusing' `similscore' `rowvars', ///
            "cfuzzyjoin `threadopt' match_store `vflag' `longtext'"
        local rc = _rc
        if !`rc' & "`longtext'" != "" {
            if "`t2'" == "strL" mata: st_sstore(., st_local("txtmaster"), _cfj_match_textm[st_data(., st_local("mrow"))])
            if "`t4'" == "strL" mata: st_sstore(., st_local("txtusing"), _cfj_match_textu[st_data(., st_local("urow"))])
            drop `rowvars'
        }
        if `timing' quietly _ctools_clock __ct_done
    }
    if `rc' {
        capture plugin call ctools_plugin, "cfuzzyjoin clear"
        exit `rc'
    }
    di "{tab}Done!"
    di "Total search space saved by index: " scalar(_cfuzzyjoin_saved) "%"
    restore, not
    global S_FN
    global S_FNDATE
    if "`time'" != "" di c(current_date) " " c(current_time)
    return scalar N = `npairs'
    if `timing' {
        quietly _ctools_clock __ct_now
        local master = scalar(_cfuzzyjoin_t_master)
        local wtime 0
        local wrow
        if `"`wgtfile'"' != "" {
            local wtime = scalar(_cfuzzyjoin_t_weights)
            local wrow `""Weights file" `wtime'"'
        }
        local grams = scalar(_cfuzzyjoin_t_grams)
        local index = scalar(_cfuzzyjoin_t_index)
        local scores = scalar(_cfuzzyjoin_t_compute)
        local store = scalar(_cfuzzyjoin_t_store)
        local ctotal = `master' + `wtime' + `grams' + `index' + `scores' + `store'
        local calls = `__t_calls' + `__ct_done' - `__ct_call'
        _ctools_timing cfuzzyjoin match, c("Load master" `master' `wrow' "Grams" `grams' ///
            "Index" `index' "Scores" `scores' "Store results" `store') ctotal(`ctotal') ///
            stata("Pre-plugin setup" `__t_setup' "Read using file" `__t_read' ///
            "Result dataset" `=`__ct_call' - `__ct_mark'' ///
            "Plugin call overhead" `=`calls' - `ctotal'' ///
            "Post-plugin cleanup" `=`__ct_now' - `__ct_done'') wall(`=`__ct_now' - `__ct_start'') ///
            info("Master / using obs" "`__n_master' / `__n_using'" ///
            "Distinct grams" `=scalar(_cfuzzyjoin_ngrams)' ///
            "Stopwords" `=scalar(_cfuzzyjoin_nstop)' ///
            "Pairs scored" `=scalar(_cfuzzyjoin_pairs)' "Pairs kept" `npairs') ///
            threads(`=scalar(_cfuzzyjoin_threads)') openmp(`=scalar(_cfuzzyjoin_openmp_enabled)')
    }
    capture _ctools_cleanup cfuzzyjoin
end

* =============================================================================
* link: reclink
* =============================================================================
program define _cfuzzyjoin_link, rclass
    version 14.1
    syntax varlist using/ , IDMaster(str) IDUsing(str) Gen(str) [WMatch(str) WNOMatch(str) ///
        EXClude(str) UVarlist(str) MINScore(real 0.6) MINBigram(real 0.6) ORBLock(str) ///
        REQuired(str) _Merge(str) UPRefix(str) EXActstr(str) DEBug(str) ///
        Verbose THReads(integer 0) COMPAT(string)]
    if `"`debug'"' != "" {
        * Check the dataset save() will create, including its default suffix.
        _getfilename `"`macval(debug)'"'
        if !strpos(`"`r(filename)'"', ".") local debug `"`macval(debug)'.dta"'
        confirm new file `"`macval(debug)'"'
    }
    if !inrange(`threads', 0, 256) {
        di as error "threads() must be between 0 and 256"
        exit 198
    }
    * verbose: wall-clock stamps around each plugin call (__ct_*), and the
    * plugin's phase times (scalars _cfuzzyjoin_t_*)
    local timing = "`verbose'" != ""
    if `timing' {
        quietly _ctools_clock __ct_start
        local __t_xcall 0
    }
    * Keep the debug-file guard above even when the user explicitly
    * requests reclink's sort-dependent many-to-many pairing.
    if "`compat'" != "" {
        if "`compat'" != "reclink" error 198
        _parse comma lhs rhs : 0
        local 0 `"`macval(rhs)'"'
        syntax , COMPAT(string) [THReads(integer 0) Verbose *]
        version `=_caller()': reclink `macval(lhs)', `macval(options)'
        exit
    }
    if _N > 2147483647 exit 920
    * reclink runs under version 8.2, whose syntax keeps a real option as text
    * of about seven significant digits: it compares scores with minscore()
    * and scales bigram scores with minbigram() as that text gives them
    _cfuzzyjoin_v8real, minscore(`minscore') minbigram(`minbigram')

    * reclink's checks, in its order
    if "`_merge'" == "" local _merge "_merge"
    capture confirm variable `_merge'
    if _rc == 0 {
        di as err "`_merge' already exists"
        exit 198
    }
    local nvars : word count `varlist'
    if `nvars' > 64 {
        di as error "link compares at most 64 matching variables"
        exit 103
    }
    if "`wmatch'" == "" local wmatch : di _dup(`nvars') " 1 "
    if "`wnomatch'" == "" local wnomatch "`wmatch'"
    if "`uprefix'" == "" local uprefix "U"
    * (reclink checks the wmatch() weights only)
    foreach val of local wmatch {
        capture confirm number `val'
        if _rc | `val' < 1 {
            di as error " weights must be >=1"
            exit 198
        }
    }
    foreach val of local wnomatch {
        capture confirm number `val'
        if _rc {
            di as error " weights must be numbers"
            exit 198
        }
    }
    local nwms : word count `wmatch'
    local nwnms : word count `wnomatch'
    if `nvars' != `nwnms' | `nvars' != `nwms' {
        di as error "wmatch and wnomatch must each have the same # of elements as varlist"
        exit 198
    }
    if "`uvarlist'" == "" local uvarlist "`varlist'"
    local nuvars : word count `uvarlist'
    if `nvars' != `nuvars' {
        di as error "uvarlist must have the same # of elements as varlist"
        exit 198
    }
    * Resolve exactstr() in the master before adding any temporary columns.
    * A misspelled name must never silently change an exact comparison to fuzzy.
    if "`exactstr'" != "" {
        unab exactstr : `exactstr'
        if !`: list exactstr in varlist' {
            di as error "all variables in exactstr() must be matching variables"
            exit 198
        }
        confirm string variable `exactstr'
    }
    if `: list required in varlist' == 0 {
        di as error "all variables in required() option must also be in the main varlist"
        exit 198
    }
    if "`orblock'" != "none" & `: list orblock in varlist' == 0 {
        di as error "all variables in orblock() option must also be in the main varlist"
        exit 198
    }
    if "`orblock'" == "" & `nvars' > 3 local orblock "`varlist'"
    if "`orblock'" == "none" local orblock
    local orblock : list orblock - required
    confirm variable `idmaster'
    capture confirm variable `gen', exact
    if !_rc {
        di as error "variable `gen' already defined"
        exit 110
    }
    capture confirm variable `idusing', exact
    if !_rc {
        di as error "variable `idusing' already defined in the master data"
        exit 110
    }
    if "`idmaster'" == "`idusing'" {
        di as error "idmaster() and idusing() must name different variables"
        exit 198
    }

    * Per variable: kind (b bigram, e exact string, n numeric), required,
    * or-blocking, weights
    local __cfj_kind
    local __cfj_req
    local __cfj_orb
    local __cfj_wm
    local __cfj_wnm
    local i 0
    foreach var of local varlist {
        local ++i
        capture confirm string var `var'
        if _rc local kind n
        else if `: list var in exactstr' local kind e
        else local kind b
        local __cfj_kind `__cfj_kind' `kind'
        local __cfj_req `__cfj_req' `: list var in required'
        local __cfj_orb `__cfj_orb' `: list var in orblock'
        local __cfj_wm `__cfj_wm' `: word `i' of `wmatch''
        local __cfj_wnm `__cfj_wnm' `: word `i' of `wnomatch''
    }
    * the scaling of bigram scores, as reclink keeps it in a macro
    local biscale = .5/(1-`minbigram')^(1/3)

    local ufile `"`using'"'
    capture confirm file `"`ufile'"'
    if _rc & !strpos(substr(`"`ufile'"', length(`"`ufile'"') - 3, 4), ".") local ufile `"`ufile'.dta"'
    confirm file `"`ufile'"'
    if `"`exclude'"' != "" {
        local xfile `"`exclude'"'
        capture confirm file `"`xfile'"'
        if _rc & !strpos(substr(`"`xfile'"', length(`"`xfile'"') - 3, 4), ".") local xfile `"`xfile'.dta"'
        confirm file `"`xfile'"'
    }
    local threadopt
    if `threads' > 0 local threadopt threads(`threads')
    local vflag
    if `timing' local vflag verbose

    _cfuzzyjoin_plugin
    unab mastervars : _all
    local mobs = _N

    preserve
    _ctools_strw `idmaster' `varlist'
    if `timing' quietly _ctools_clock __ct_call
    plugin call ctools_plugin `idmaster' `varlist', "cfuzzyjoin `threadopt' link_master id(`idmaster') `vflag'"
    if `timing' {
        quietly _ctools_clock __ct_done
        local __t_setup = `__ct_call' - `__ct_start'
        local __t_calls = `__ct_done' - `__ct_call'
        local __ct_mark `__ct_done'
    }
    if `"`exclude'"' != "" {
        quietly use `idmaster' `idusing' using `"`xfile'"', clear
        if _N > 2147483647 exit 920
        _ctools_strw `idmaster' `idusing'
        if `timing' quietly _ctools_clock __ct_call
        plugin call ctools_plugin `idmaster' `idusing', "cfuzzyjoin `threadopt' link_exclude `vflag'"
        if `timing' {
            quietly _ctools_clock __ct_done
            local __t_xcall = `__ct_done' - `__ct_call'
        }
    }
    quietly use `"`ufile'"', clear
    if _N > 2147483647 exit 920
    confirm variable `idusing'
    confirm variable `uvarlist'
    unab usingvars : _all
    * The using variables brought into the master: every one but idusing; a
    * matching variable named as in the master takes the prefix (reclink's
    * rename, which stops with r(110) when the prefixed name is taken); names
    * the master already has keep the master's variable, widened to hold the
    * using type as merge widens it (values unchanged).
    local payload
    local finals
    local strls
    local strlfinal
    local widen
    foreach v of local usingvars {
        if "`v'" == "`idusing'" continue
        local final `v'
        if `: list v in varlist' {
            local pref `uprefix'`v'
            if `: list pref in usingvars' {
                di as error "variable `pref' already defined"
                exit 110
            }
            local final `pref'
        }
        if `: list final in mastervars' | "`final'" == "`gen'" {
            local widen `widen' `final' `: type `v''
            continue
        }
        if "`final'" == "`_merge'" {
            di as error "variable `_merge' already defined in the using data"
            exit 110
        }
        if "`: type `v''" == "strL" {
            local strls `strls' `v'
            local strlfinal `strlfinal' `final'
        }
        else {
            local payload `payload' `v'
            local finals `finals' `final'
        }
    }
    local npay : word count `payload'
    _ctools_strw `idusing' `uvarlist' `payload'
    if `timing' {
        quietly _ctools_clock __ct_call
        local __t_read = `__ct_call' - `__ct_mark' - `__t_xcall'
    }
    capture noisily plugin call ctools_plugin `idusing' `uvarlist' `payload', ///
        "cfuzzyjoin `threadopt' link_using k=`nvars' p=`npay' id(`idusing') minscore(`minscore') minbigram(`minbigram') biscale(`biscale') `vflag'"
    local rc = _rc
    if `timing' {
        quietly _ctools_clock __ct_done
        local __t_calls = `__t_calls' + `__t_xcall' + `__ct_done' - `__ct_call'
        local __ct_mark `__ct_done'
    }
    if `rc' {
        capture plugin call ctools_plugin, "cfuzzyjoin clear"
        exit `rc'
    }
    local perfectn = scalar(_cfuzzyjoin_perfect)
    local tomatch = scalar(_cfuzzyjoin_tomatch)
    local uobs = scalar(_cfuzzyjoin_using_N)
    local nout = scalar(_cfuzzyjoin_nout)
    local expand = scalar(_cfuzzyjoin_expand)
    if `nout' > `mobs' {
        di as txt "note: retaining all tied best matches expands `mobs' master observations to `nout' rows"
    }

    * The new variables, with everything that describes them: an empty
    * dataset of idusing and the payload, appended to the master
    tempfile template
    * every value label of the using data goes to the master when the master
    * has none of that name, also those of variables not brought in, as
    * reclink's merge copies them
    quietly label dir
    local ulabels `r(names)'
    tempfile labeldata
    mata: _cfj_labels_write(st_local("labeldata"), st_local("ulabels"))
    local tvars `idusing' `payload' `strls'
    local tfinal `idusing' `finals' `strlfinal'
    quietly keep `tvars'
    order `tvars'
    local j 0
    foreach v of local tvars {
        local ++j
        local f : word `j' of `tfinal'
        if "`f'" != "`v'" rename `v' `f'
    }
    if "`strls'" != "" mata: _cfj_strl_hold("`strlfinal'")
    if _N quietly drop in 1/l
    quietly save `"`template'"', emptyok
    restore, preserve

    tempvar cnt mrow ord urow
    nobreak {
        quietly gen float `gen' = .
        format `gen' %5.4f
        quietly append using `"`template'"'
        while "`widen'" != "" {
            gettoken wv widen : widen
            gettoken wt widen : widen
            _cfuzzyjoin_widen `wv' `wt'
        }
        mata: _cfj_labels_read(st_local("labeldata"))
        quietly gen byte `_merge' = .
        quietly gen long `cnt' = .
        if `timing' quietly _ctools_clock __ct_call
        plugin call ctools_plugin `cnt', "cfuzzyjoin `threadopt' link_layout `vflag'"
        if `timing' {
            quietly _ctools_clock __ct_done
            local __t_lcall = `__ct_done' - `__ct_call'
        }
        local rowvar `cnt'
        if `expand' {
            quietly gen long `mrow' = _n
            quietly expand `cnt'
            local rowvar `mrow'
        }
        quietly gen double `ord' = .
        local uflag
        local uvar
        if "`strls'" != "" {
            quietly gen double `urow' = .
            local uflag urow
            local uvar `urow'
        }
        if `timing' {
            quietly _ctools_clock __ct_call
            local __t_result = `__ct_call' - `__ct_mark' - `__t_lcall'
        }
        capture noisily plugin call ctools_plugin `rowvar' `gen' `idusing' `finals' `_merge' `ord' `uvar', ///
            "cfuzzyjoin `threadopt' link_store `uflag' `vflag'"
        local rc = _rc
        if `timing' {
            quietly _ctools_clock __ct_done
            local __t_calls = `__t_calls' + `__t_lcall' + `__ct_done' - `__ct_call'
        }
        if !`rc' {
            if "`strls'" != "" mata: _cfj_strl_fill("`strlfinal'", "`urow'")
            sort `ord'
            drop `ord' `cnt'
            capture drop `mrow'
            capture drop `urow'
            * each prefixed variable after its master counterpart
            foreach v of local varlist {
                capture confirm variable `uprefix'`v', exact
                if !_rc & `: list v in mastervars' order `uprefix'`v', after(`v')
            }
        }
    }
    if `rc' {
        capture plugin call ctools_plugin, "cfuzzyjoin clear"
        exit `rc'
    }
    if `timing' quietly _ctools_clock __ct_fin

    if `"`debug'"' != "" {
        * A separate program owns the temporary result preserve. The master
        * remains preserved here until the debug save has also succeeded.
        _cfuzzyjoin_debug_save using `"`macval(debug)'"', ///
            idmaster(`idmaster') idusing(`idusing') score(`gen') merge(`_merge')
    }
    restore, not
    quietly count if missing(`idusing')
    local nomatch = r(N)
    noi di as result _n "`perfectn' perfect matches found" _n
    if `tomatch' > 1000 {
        noi di as text "Going through `tomatch' observation to assess fuzzy matches, each .=5% complete"
        noi di "...................."
    }
    noi di _n "Added: `idusing'= identifier from `using'   `gen' = matching score"
    noi di as res "Observations:  Master N = `mobs'    `using' N= `uobs' "
    if `"`exclude'"' != "" {
        noi di as res "  # Obs after excluding matches in `exclude':  Master = " ///
            scalar(_cfuzzyjoin_master_left) "    `using': " scalar(_cfuzzyjoin_using_left) " "
    }
    noi di as res "  Unique Master Cases: matched = " `mobs'-`nomatch' " (exact = `perfectn'), unmatched = `nomatch'"
    return scalar N = _N
    return scalar matched = `mobs' - `nomatch'
    return scalar perfect = `perfectn'
    return scalar unmatched = `nomatch'
    if `timing' {
        quietly _ctools_clock __ct_now
        local master = scalar(_cfuzzyjoin_t_master)
        local xtime 0
        local xrow
        if `"`exclude'"' != "" {
            local xtime = scalar(_cfuzzyjoin_t_exclude)
            local xrow `""Exclude file" `xtime'"'
        }
        local index = scalar(_cfuzzyjoin_t_index)
        local scores = scalar(_cfuzzyjoin_t_compute)
        local layout = scalar(_cfuzzyjoin_t_layout)
        local counts = scalar(_cfuzzyjoin_t_counts)
        local store = scalar(_cfuzzyjoin_t_store)
        local ctotal = `master' + `xtime' + `index' + `scores' + `layout' + `counts' + `store'
        _ctools_timing cfuzzyjoin link, c("Load master" `master' `xrow' "Index" `index' ///
            "Scores" `scores' "Layout" `layout' "Match counts" `counts' ///
            "Store results" `store') ctotal(`ctotal') ///
            stata("Pre-plugin setup" `__t_setup' "Read using file" `__t_read' ///
            "Result dataset" `__t_result' "Plugin call overhead" `=`__t_calls' - `ctotal'' ///
            "Finish (strL, sort)" `=`__ct_fin' - `__ct_done'' ///
            "Report" `=`__ct_now' - `__ct_fin'') wall(`=`__ct_now' - `__ct_start'') ///
            info("Master / using obs" "`mobs' / `uobs'" ///
            "Using combinations" `=scalar(_cfuzzyjoin_ncomb)' ///
            "Perfect matches" `perfectn' "Pairs scored" `=scalar(_cfuzzyjoin_pairs)') ///
            threads(`=scalar(_cfuzzyjoin_threads)') openmp(`=scalar(_cfuzzyjoin_openmp_enabled)')
    }
    capture _ctools_cleanup cfuzzyjoin
end

program define _cfuzzyjoin_debug_save
    version 14.1
    syntax using/ , IDMaster(name) IDUsing(name) SCORE(name) MERGE(name)
    preserve
    quietly keep if `merge' == 3
    keep `idmaster' `score' `idusing'
    sort `idmaster'
    * Validation hook, like the other wrappers' late publication faults.
    if "$CTOOLS_cfuzzyjoin_fault" == "debug_save" exit 603
    * Do not replace: the final write must also protect a file created after
    * the initial existence check.
    quietly save `"`macval(using)'"'
    restore
end

* minscore() and minbigram() as reclink's version 8.2 syntax gives them
program define _cfuzzyjoin_v8real
    version 8.2
    syntax , MINScore(real) MINBigram(real)
    c_local minscore `minscore'
    c_local minbigram `minbigram'
end

* _cfuzzyjoin_widen var type: widen master variable var to hold the values of
* a using variable of the given type, as merge does: the longer str#, strL,
* or the numeric type that holds both (a string and a numeric type, or a
* narrower using type, leave var as it is); values and format are unchanged
program define _cfuzzyjoin_widen
    version 14.1
    args var ut
    local mt : type `var'
    if "`mt'" == "`ut'" exit
    local ms = substr("`mt'", 1, 3) == "str"
    local us = substr("`ut'", 1, 3) == "str"
    if `ms' != `us' | "`mt'" == "strL" exit
    if `ms' {
        if "`ut'" != "strL" & real(substr("`ut'", 4, .)) <= real(substr("`mt'", 4, .)) exit
        local nt `ut'
    }
    else {
        local order byte int long float double
        local a : list posof "`mt'" in order
        local b : list posof "`ut'" in order
        if `a' == 5 | `b' == 5 local nt double
        else if `a' == 4 | `b' == 4 local nt = cond(`a' == 3 | `b' == 3, "double", "float")
        else local nt : word `=max(`a', `b')' of `order'
        if "`nt'" == "`mt'" exit
    }
    quietly recast `nt' `var'
end


capture mata: mata drop _cfj_labels_define()
capture mata: mata drop _cfj_labels_write()
capture mata: mata drop _cfj_labels_read()
mata:

void _cfj_labels_define(string scalar name, real colvector values, string colvector text)
{
    real scalar j
    st_vlmodify(name,values,text)
    // Mata deletes empty mappings. The native command creates them; only
    // a validated label identifier, numeric code and literal empty text enter it.
    for(j=1;j<=rows(values);j++) if(text[j]=="")
        stata("label define "+name+" "+strofreal(values[j],"%21.0g")+" "+char(34)+char(34)+", modify")
}

// Labels are data: length-prefixed bytes never pass through Stata's parser.
void _cfj_labels_write(string scalar path, string scalar names)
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
void _cfj_labels_read(string scalar path)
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
        if (!st_vlexists(name)) _cfj_labels_define(name, values, text)
    }
    fclose(fh)
}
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
    local __ado_protocol "11"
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
* ctools-helpers:end
