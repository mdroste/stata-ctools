*! version 1.7.2 20261230 github.com/mdroste/stata-ctools
*! C-accelerated distinct value counts
*! original: distinct 1.4.3 (September 3, 2023) by Gary Longton and Nicholas J. Cox
*! original: see help cdistinct for details
program define cdistinct, rclass byable(recall)
    version 14.1
    if _N > 2147483647 | strpos(`"`macval(0)'"', "compat") {
        syntax [anything(everything)] [, COMPAT(string) THReads(integer 0) Verbose *]
        if !inlist("`compat'", "", "distinct") | !inrange(`threads', 0, 256) error 198
        if "`compat'" != "" | _N > 2147483647 {
            if _by() {
                local refopts : copy local options
                * A nested command does not inherit byable(recall)'s group.
                * Use Stata's existing index, which moves with each sort.
                local 0 `"`macval(anything)'"'
                syntax [varlist] [if/] [in]
                if "`in'" != "" error 190
                local group `_byindex' == `=_byindex()'
                if `"`macval(if)'"' != "" local group `"(`macval(if)') & (`group')"'
                local anything `"`varlist' if `macval(group)'"'
                local options : copy local refopts
            }
            version `=_caller()': distinct `macval(anything)', `macval(options)'
            return add
            exit
        }
    }
    * Options, defaults and messages below are those of distinct 1.4.3.
    * width() and a bare sort are in its syntax but not in its help file.
    syntax [varlist] [if] [in] [, MISSing Abbrev(integer 32) Joint ///
        MINimum(integer 1) MAXimum(integer -1) Width(integer -1) ///
        SORT SORT2(string asis) Verbose THReads(integer 0)]
    if !inrange(`threads', 0, 256) {
        di as error "threads() must be between 0 and 256"
        exit 198
    }
    * verbose: wall-clock stamps, and the plugin's phase times added up over
    * its calls (shown by _cdistinct_timing)
    local __timing = "`verbose'" != ""
    if `__timing' {
        quietly _ctools_clock __ct_start
        local __t_call 0
        local __calls 0
        foreach __p in parse load count cleanup total {
            local __t_`__p' 0
        }
    }
    if `maximum' == -1 local maximum .
    if `minimum' > `maximum' {
        local swap `minimum'
        local minimum `maximum'
        local maximum `swap'
        di as txt "min(`maximum') max(`minimum') interpreted as min(`minimum') max(`maximum')"
    }
    * Column widths: the names as abbreviated, and counts of at least 11
    if "`joint'" == "" {
        local vnl = 1
        foreach v of local varlist {
            local vnl = max(`vnl', length(abbrev("`v'", `abbrev')))
        }
        local w1 = `vnl' + 2
    }
    else local w1 = 11
    if `width' > 0 local w2 = max(11, `width')
    else {
        local w2 = 11
        if _N > 1e7 local w2 = 5 + floor(log10(_N))
    }
    * sort() is read only without joint, as in distinct
    local tosort 0
    foreach opt in total distinct alpha descending {
        local `opt' 0
    }
    if "`joint'" == "" {
        if "`sort'" != "" local sort distinct
        if "`sort2'" != "" local sort `sort' `sort2'
        foreach word of local sort {
            local word = lower("`word'")
            local length = length("`word'")
            if "`word'" == "d" {
                di as err "sort() ambiguous: distinct or descending?"
                exit 198
            }
            if "`word'" == substr("total", 1, `length') {
                local total 1
            }
            else if "`word'" == substr("distinct", 1, `length') {
                local distinct 1
            }
            else if "`word'" == substr("alpha", 1, `length') {
                local alpha 1
            }
            else if "`word'" == substr("descending", 1, `length') {
                local descending 1
            }
            else {
                di as err "sort() option invalid?"
                exit 198
            }
        }
        local tosort = `alpha' + `total' + `distinct'
        if `tosort' > 1 | (`tosort' == 0 & `descending') {
            di as err "sort request invalid"
            exit 198
        }
    }
    local select
    if `"`if'`in'"' == "" & !_by() {
        * Keep the numeric marker position on the wire. With skipif the
        * plugin never reads it, so there is no need to fill the column.
        tempvar touse
        mata: (void) st_addvar("byte", st_local("touse"), 1)
        local select skipif
    }
    else if `"`if'"' != "" & !_by() {
        tempvar touse
        _ctools_mark `touse' `macval(if)' `in'
    }
    else marksample touse, novarlist
    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    local threadopt
    if `threads' local threadopt threads(`threads')
    * strL values the plugin cannot read (binary, or over 2,045 bytes) are
    * counted through stand-in ranks, "" getting a missing one
    local stubs
    foreach v of local varlist {
        tempvar stub
        local stubs `stubs' `stub'
    }
    _ctools_strlkey `varlist', generate(`stubs') missing
    local keylist `__ctools_keys'
    local sets `varlist'
    if "`joint'" != "" local sets joint
    local ctools_count_N 0
    local ctools_count_distinct 0
    * Rows that pass minimum() and maximum(); the counts of the last variable
    * are returned whether or not its row is shown.
    local rows 0
    local index 0
    foreach v of local sets {
        local keys : word `=`index'+1' of `keylist'
        if "`joint'" != "" local keys `keylist'
        local nk : word count `keys'
        _ctools_strw `keys' `touse'
        if _N {
            if `__timing' quietly _ctools_clock __ct_call
            plugin call ctools_plugin `keys' `touse', ///
                "cdistinct `threadopt' nkeys=`nk' `missing' `verbose' `select'"
            if `__timing' {
                quietly _ctools_clock __ct_now
                local __t_call = `__t_call' + `__ct_now' - `__ct_call'
                local ++__calls
                * (a plugin older than this ado saves no phase times)
                capture confirm scalar _cdistinct_time_total
                if !_rc {
                    foreach __p in parse load count cleanup total {
                        local __t_`__p' = `__t_`__p'' + scalar(_cdistinct_time_`__p')
                    }
                    local __threads = scalar(_cdistinct_threads_max)
                    local __openmp = scalar(_cdistinct_openmp_enabled)
                    scalar drop _cdistinct_time_parse _cdistinct_time_load ///
                        _cdistinct_time_count _cdistinct_time_cleanup ///
                        _cdistinct_time_total _cdistinct_threads_max _cdistinct_openmp_enabled
                }
            }
        }
        local ++index
        local N = `ctools_count_N'
        local ndistinct = `ctools_count_distinct'
        if "`joint'" != "" & `N' == 0 error 2000
        if `ndistinct' >= `minimum' & `ndistinct' <= `maximum' {
            local ++rows
            if "`joint'" != "" local rowname`rows' "(jointly)"
            else local rowname`rows' = abbrev("`v'", `abbrev')
            local rowN`rows' `N'
            local rowD`rows' `ndistinct'
            local names `names' `rowname`rows''
            local totals `totals' `N'
            local distincts `distincts' `ndistinct'
        }
    }
    if `__timing' {
        quietly _ctools_clock __ct_loop
        local __timing_args `__ct_start' `__ct_loop' `__t_call' `__calls' `__t_parse' ///
            `__t_load' `__t_count' `__t_cleanup' `__t_total' `__threads' `__openmp'
    }
    if `rows' == 0 {
        noi display as txt "note: no distinct values satisfy specification"
        if `__timing' _cdistinct_timing `__timing_args'
        return scalar N = 0
        return scalar ndistinct = 0
        exit 0
    }
    * Row order. distinct leaves rows that tie on the sort key in an order
    * that changes from run to run (Mata's order() breaks ties at random);
    * here they keep the order of varlist.
    local order
    if `tosort' {
        local updn = cond(`descending', -1, 1)
        if `alpha' {
            mata: st_local("order", invtokens(strofreal(order(           ///
                (tokens(st_local("names"))', strofreal(1::`rows', "%010.0f")), ///
                (`updn', 2))')))
        }
        else {
            local keys `totals'
            if `distinct' local keys `distincts'
            mata: st_local("order", invtokens(strofreal(order(           ///
                (strtoreal(tokens(st_local("keys")))', (1::`rows')),     ///
                (`updn', 2))', "%18.0g")))
        }
    }
    * The table, drawn as distinct draws it (a _tab object, col(3)
    * lmargin(0), widths w1 | w2 w2, each cell a string in %(width-1)s,
    * names in text and counts in result), written with display alone: the
    * class system took about 1.5 ms a row.
    di
    local f1 = max(`w1' - 1, 1)
    local f2 = max(`w2' - 1, 1)
    local c2 = `w1' + 1
    local c3 = `w1' + `w2' + 2
    local hr "{hline `w2'}{hline `w2'}"
    di _col(1) "{text}{hline `w1'}{c TT}`hr'"
    di _col(1) "{text}" %`f1's " " _col(`c2') "{c |}" %`f2's "total" _col(`c3') %`f2's "distinct"
    di _col(1) "{text}{hline `w1'}{c +}`hr'"
    forvalues i = 1/`rows' {
        local r `i'
        if `tosort' local r : word `i' of `order'
        di _col(1) "{text}" %`f1's "`rowname`r''" _col(`c2') "{c |}{result}" %`f2's "`rowN`r''" ///
            _col(`c3') %`f2's "`rowD`r''"
    }
    di _col(1) "{text}{hline `w1'}{c BT}`hr'"
    * s() as the _tab object leaves it
    _cdistinct_tab_s `w2'
    if `__timing' _cdistinct_timing `__timing_args'
    return scalar N = `N'
    return scalar ndistinct = `ndistinct'
end

* verbose: the timing breakdown (_ctools_timing). The C rows add up the
* plugin's own times over its calls (one per variable, or one for joint); the
* Stata rows are the rest of the wall clock: setup up to the last count, the
* plugin calls beyond the plugin's own time, then the table. Not rclass, so
* r() and s() stay as cdistinct leaves them.
program define _cdistinct_timing
    version 14.1
    args start loop call calls parse load count cleanup ctotal threads openmp
    quietly _ctools_clock now
    local setup = `loop' - `start' - `call'
    local overhead = `call' - `ctotal'
    local display = `now' - `loop'
    local wall = `now' - `start'
    _ctools_timing cdistinct, c("Argument parsing" `parse' "Data load" `load' ///
        "Count values" `count' "Memory cleanup" `cleanup') ctotal(`ctotal') ///
        stata("Pre-plugin setup" `setup' "Plugin call overhead" `overhead' ///
        "Display output" `display') wall(`wall') info("Plugin calls" `calls') ///
        threads(`threads') openmp(`openmp')
end

* s(result) is the width of the table's last column, which _tab looked up
* last
program define _cdistinct_tab_s, sclass
    version 14.1
    sreturn clear
    sreturn local result "`0'"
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

* Stata's mark for an if condition, evaluated by the plugin on all threads.
* _ctools_mark newvar if exp [in range]
* newvar gets 1 for the observations in the sample and 0 for the others, as
* after mark (1.9 ms instead of 6.3 for a million rows and one comparison,
* 3.4 instead of 12.4 for a string). From 100,000 observations a condition of the grammar of cgenerate is
* evaluated in C; mark does the rest, and every error. Not for a program that
* runs under by with byable(recall), where mark also selects the group. The
* caller passes the condition through macval(), so that dollar signs and left
* quotes in its string literals survive.
program define _ctools_mark
    version 14.1
    if _N >= 100000 & c(k) & "$CTOOLS_mark" != "stata" {
        capture program list ctools_plugin
        if _rc {
            capture _ctools_load
            if !_rc capture program ctools_plugin, plugin using("`__ctools_plugin'")
        }
    }
    _ctools_mark_loaded `macval(0)'
end

* Evaluate a qualifier after the caller has registered the plugin.
program define _ctools_mark_loaded
    version 14.1
    gettoken touse 0 : 0
    local _ctm_ok
    if _N >= 100000 & c(k) & "$CTOOLS_mark" != "stata" {
        capture plugin call ctools_plugin, "mark scan"
        if _rc local _ctm_ok
    }
    local names
    local __ctools_strw
    if "`_ctm_ok'" != "" {
        * a name is a variable, by its exact name and not strL, or a scalar
        foreach v of local _ctm_vars {
            capture confirm variable `v', exact
            if _rc {
                capture confirm variable `v'
                if _rc capture confirm scalar `v'
                else capture error 1
                if _rc {
                    local _ctm_ok
                    continue, break
                }
                local _ctm_scalars `_ctm_scalars' `v'
                continue
            }
            local type : type `v'
            if "`type'" == "strL" {
                local _ctm_ok
                continue, break
            }
            local names `names' `v'
            local width = cond(substr("`type'", 1, 3) == "str", substr("`type'", 4, .), "0")
            local __ctools_strw "`__ctools_strw'`width',"
        }
    }
    if "`_ctm_ok'" != "" {
        * Stata parses each literal once, into a scalar the plugin reads
        local values
        foreach literal of local _ctm_literals {
            tempname value
            capture scalar `value' = `literal'
            if _rc {
                local _ctm_ok
                continue, break
            }
            local values `values' `value'
        }
        local _ctm_scalars `values' `_ctm_scalars'
    }
    local _ctm_done
    if "`_ctm_ok'" != "" {
        local _ctm_vars `names' `touse'
        local __ctools_strw "`__ctools_strw'0"
        nobreak {
            capture confirm new variable `touse'
            if !_rc {
                capture mata: (void) st_addvar("byte", st_local("touse"), 1)
                if !_rc capture plugin call ctools_plugin `_ctm_vars', "mark fill"
                if _rc | "`_ctm_done'" == "" {
                    local _ctm_done
                    capture drop `touse'
                }
            }
        }
    }
    if "`_ctm_done'" == "" {
        mark `touse' `macval(0)'
    }
end

* _ctools_strlkey — numeric stand-ins for strL keys the plugin cannot read
* 
* Usage:  _ctools_strlkey varlist, generate(namelist) [missing]
* _ctools_strlkey varlist, check
* 
* The plugin reads strL text of at most 2,045 bytes and no binary values.
* Each strL variable of varlist that holds another value anywhere in the
* data gets a stand-in: the corresponding name of generate() becomes a long
* holding the rank of the value among the variable's distinct values, in
* Stata's sort order. Grouping by the ranks, ordering by them and counting
* their distinct values give what the strL values give. With missing, ""
* (a missing string) gets a missing rank, so that commands that leave out
* missing keys still leave it out; otherwise "" ranks first, as it sorts.
* 
* Sets local __ctools_keys in the caller: varlist with each such variable
* replaced by its stand-in. Variables the plugin can read stay as they are.
* The order of the observations, the sort marker and r() are left alone.
* check only sets local __ctools_strl_bad in the caller: the variables of
* varlist that would get a stand-in.

program define _ctools_strlkey
    version 14.1
    syntax varlist, [GENerate(namelist) MISSing CHECK]
    if "`check'" == "" & `: word count `generate'' != `: word count `varlist'' exit 198

    local strl
    foreach v of local varlist {
        if "`: type `v''" == "strL" local strl `strl' `v'
    }
    local strl : list uniq strl
    if "`strl'" == "" | _N == 0 {
        c_local __ctools_keys `varlist'
        c_local __ctools_strl_bad
        exit
    }

    * strlcheck reads lengths and binary flags only. If the plugin cannot
    * answer, every strL key gets a stand-in, which is exact anyway.
    local bad `strl'
    capture _ctools_load
    if !_rc {
        capture program ctools_plugin, plugin using("`__ctools_plugin'")
        if !_rc | _rc == 110 {
            local ctools_strl_bad ""
            capture plugin call ctools_plugin `strl', "strlcheck"
            if !_rc & `: word count `ctools_strl_bad'' == `: word count `strl'' {
                local bad
                local i = 0
                foreach v of local strl {
                    local ++i
                    if `: word `i' of `ctools_strl_bad'' local bad `bad' `v'
                }
            }
        }
    }

    if "`check'" != "" {
        c_local __ctools_strl_bad `bad'
        exit
    }

    local keys
    local made
    local i = 0
    foreach v of local varlist {
        local ++i
        if !`: list v in bad' {
            local keys `keys' `v'
            continue
        }
        * A variable named twice shares one stand-in
        local at : list posof "`v'" in made
        if `at' {
            local keys `keys' `: word `at' of `madeid''
            continue
        }
        local id : word `i' of `generate'
        _ctools_strlkey_rank `v' `id' `missing'
        local made `made' `v'
        local madeid `madeid' `id'
        local keys `keys' `id'
    }
    c_local __ctools_keys `keys'
end

* Rank the values of v in Stata's sort order (sortpreserve puts the
* observations, and the sort marker, back; on Break as well).
program define _ctools_strlkey_rank, sortpreserve
    args v id missing
    sort `v'
    quietly by `v': generate long `id' = _n == 1
    quietly replace `id' = sum(`id')
    if "`missing'" != "" quietly replace `id' = . if `v' == ""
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
