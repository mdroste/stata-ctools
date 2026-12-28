*! version 1.7.1 20261227 github.com/mdroste/stata-ctools
*! C-accelerated string splitting (ctools)
*! original: Stata's split (split.ado 2.1.0, November 2, 2021), written by Nicholas J. Cox
*! original: see help csplit for details
program define csplit, rclass
    version 14.1
    syntax varname(string) [if] [in], [Generate(string) noTrim Parse(string asis) ///
        DESTRING force float Ignore(string asis) percent Limit(numlist int >0 max=1) ///
        Verbose THReads(integer 0)]
    * verbose: the timing breakdown (_csplit_timing)
    local __timing = "`verbose'" != ""
    if `__timing' quietly _ctools_clock __ct_start
    * The if is evaluated now, as split does, before any helper replaces
    * the r() or e() results it may name.
    if `"`if'"' != "" {
        tempvar iftouse
        _ctools_mark `iftouse' `macval(if)' `in'
        local if "if `iftouse'"
    }
    if "`limit'" == "" local limit 0
    if `threads' < 0 {
        di as error "threads() must be nonnegative"
        exit 198
    }
    * destring's options and ignore() are checked as split checks them
    if "`destring'" == "" {
        foreach option in force float ignore percent {
            if `"``option''"' != "" {
                di as error "may not specify `option' without specifying destring"
                exit 198
            }
        }
    }
    else if `"`ignore'"' != "" {
        if ustrpos(`"`ignore'"', ",") & !ustrpos(`"`ignore'"', `"""') {
            di as error `"ignore string must be enclosed with quotes to ignore commas or use options"'
            exit 198
        }
        _parse_ignore `ignore'
        sreturn clear
    }
    if "`generate'" == "" local generate `varlist'
    confirm name `generate'
    if `: word count `generate'' != 1 {
        di as error "invalid stub `generate'"
        exit 198
    }
    local trimcode = "`trim'" == ""
    * parse("") is the default, as in split
    if `"`parse'"' == "" | `"`parse'"' == `""""' {
        if "`trim'" != "" {
            di as error "parsing on spaces incompatible with notrim"
            exit 198
        }
        local parse `"" ""'
        local trimcode = 2
    }
    local nparse : word count `parse'
    if !`nparse' {
        di as error "parse() is empty"
        exit 198
    }
    tokenize `"`parse'"'
    forvalues i = 1/`nparse' {
        local csplit_delim`i' `"``i''"'
        if `"`csplit_delim`i''"' == "" {
            di as error "parse() contains an empty delimiter"
            exit 198
        }
    }
    local cap = cond(`limit' == 0, 2046, min(`limit',2046))
    local threadopt
    if `threads' local threadopt threads(`threads')
    local selectopt = cond("`iftouse'" == "", "skipif", "touse")
    local fillall = (`"`if'`in'"' == "")
    if `fillall' local selectopt `selectopt' fillall
    local timing = "`verbose'" != ""
    * SPI cannot write long strings. Native split retains full strL semantics.
    if "`: type `varlist''" == "strL" | _N > 2147483647 {
        local limopt
        if `limit' local limopt limit(`limit')
        local ignopt
        if `"`ignore'"' != "" local ignopt `"ignore(`ignore')"'
        local parseopt
        if `trimcode' != 2 local parseopt `"parse(`parse')"'
        if `timing' quietly _ctools_clock __ct_split
        split `varlist' `if' `in', generate(`generate') `trim' `parseopt' ///
            `destring' `force' `float' `ignopt' `percent' `limopt'
        return add
        if `timing' _csplit_timing_native `__ct_start' `__ct_split'
        exit
    }
    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    _ctools_strw `varlist' `iftouse'
    capture noisily {
        if `timing' quietly _ctools_clock __ct_scan0
        plugin call ctools_plugin `varlist' `iftouse' `in', ///
            "csplit `threadopt' scan `nparse' `cap' `trimcode' `timing' `selectopt'"
        if `timing' {
            quietly _ctools_clock __ct_scan1
            * the plugin's times (none from a plugin older than this ado)
            local __times 0 0 0 . . .
            capture confirm scalar _csplit_time_scan
            if !_rc {
                local __times
                foreach __s in time_load time_tokenize time_scan rows threads_max ///
                    openmp_enabled {
                    local __times `__times' `=scalar(_csplit_`__s')'
                    scalar drop _csplit_`__s'
                }
            }
        }
        local k : word count `csplit_widths'
        local newvars
        forvalues j = 1/`k' {
            local newvars `newvars' `generate'`j'
        }
        capture confirm new variable `newvars'
        if _rc {
            local rc = _rc
            di as error "cannot generate new variables using stub `generate'"
            exit `rc'
        }
        local staged
        foreach width of local csplit_widths {
            tempvar part
            mata: (void) st_addvar("str`width'", "`part'", `fillall')
            local staged `staged' `part'
        }
        if `timing' quietly _ctools_clock __ct_write0
        plugin call ctools_plugin `staged', "csplit `threadopt' write"
        if `timing' {
            quietly _ctools_clock __ct_write1
            local __wtimes 0 0
            capture confirm scalar _csplit_time_write
            if !_rc {
                local __wtimes `=scalar(_csplit_time_write)' `=scalar(_csplit_time_cleanup)'
                scalar drop _csplit_time_write _csplit_time_cleanup
            }
        }
        rename (`staged') (`newvars')
    }
    local rc = _rc
    capture plugin call ctools_plugin, "csplit clear"
    if `rc' exit `rc'
    * split's report: the new variables, listed by ds, then destring's
    * messages for each. destring runs on the final names, so its
    * characteristic destring_cmd names them (split's list ends in a space).
    return local varlist "`newvars' "
    return local nvars `k'
    return scalar k_new = `k'
    local s = cond(`k' > 1, "s", "")
    if "`destring'" != "" di as result "variable`s' born as string: "
    else di as result "variable`s' created as string: "
    if `k' ds `newvars'
    if "`destring'" != "" {
        if `timing' quietly _ctools_clock __ct_destring
        local ignopt
        if `"`ignore'"' != "" local ignopt `"ignore(`ignore')"'
        local dsargs `"`newvars' , replace `force' `float' `ignopt' `percent'"'
        * cdestring stages all converted columns together. Keep destring's
        * one-at-a-time path near maxvar and its empty-list semantics.
        if !`k' | c(k) + `k' > c(maxvar) | `threads' > 256 {
            destring `macval(dsargs)'
        }
        else {
            * cdestring reports counts and timings in scalars. Keep any
            * results from an earlier call intact, even on error or Break.
            local prior : all scalars "_cdestring_*"
            local saved
            foreach name of local prior {
                tempname held
                scalar `held' = scalar(`name')
                local saved `saved' `held'
            }
            nobreak {
                capture noisily break cdestring `macval(dsargs)' `threadopt'
                local rc = _rc
                local after : all scalars "_cdestring_*"
                local created : list after - prior
                if "`created'" != "" scalar drop `created'
                foreach name of local prior {
                    gettoken held saved : saved
                    scalar `name' = scalar(`held')
                }
                if `rc' exit `rc'
                * Match split's characteristic, including spaces and the
                * native command name. Unconverted strings have none.
                foreach v of local newvars {
                    capture confirm numeric variable `v'
                    if !_rc char `v'[destring_cmd] `"destring `macval(dsargs)'"'
                }
            }
        }
    }
    if `timing' {
        _csplit_timing `__ct_start' `__ct_scan0' `__ct_scan1' `__ct_write0' `__ct_write1' ///
            "`__ct_destring'" `k' `__times' `__wtimes'
    }
end

* verbose: the timing breakdown (_ctools_timing). The C rows are the plugin's
* phases over its two calls (split and size the strings, then write them);
* the Stata rows are the rest of the wall clock: the setup before the first
* call, the new variables made between them, the calls beyond the plugin's
* own time, the renames and messages after them, and destring. Not rclass,
* so r() stays as csplit leaves it.
program define _csplit_timing
    version 14.1
    args start scan0 scan1 write0 write1 destring k load tokenize scan rows threads ///
        openmp write cleanup
    quietly _ctools_clock now
    local ctotal = `scan' + `write' + `cleanup'
    local post `now'
    if "`destring'" != "" local post `destring'
    local srows `""Pre-plugin setup" `=`scan0' - `start'' "Add variables" `=`write0' - `scan1''"'
    local srows `"`srows' "Plugin call overhead" `=`scan1' - `scan0' + `write1' - `write0' - `ctotal''"'
    local srows `"`srows' "Post-plugin cleanup" `=`post' - `write1''"'
    if "`destring'" != "" {
        local srows `"`srows' "Run destring" `=`now' - `destring''"'
    }
    _ctools_timing csplit, c("Data load" `load' "Tokenize and size" `tokenize' ///
        "Write" `write' "Memory cleanup" `cleanup') ctotal(`ctotal') stata(`srows') ///
        wall(`=`now' - `start'') info("Observations" "`rows'" "Fields" "`k'") ///
        threads(`threads') openmp(`openmp')
end

* verbose with a strL input, which Stata's split handles: no plugin call
program define _csplit_timing_native
    version 14.1
    args start split
    quietly _ctools_clock now
    _ctools_timing csplit, stata("Setup" `=`split' - `start'' ///
        "Native split (strL)" `=`now' - `split'') wall(`=`now' - `start'') ///
        info("Method" "Stata's split")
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
