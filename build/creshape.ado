*! version 1.7.2 20261230 github.com/mdroste/stata-ctools
*! C-accelerated reshape between wide and long form (ctools)
*! original: Stata's reshape (reshape.ado 4.7.1, October 4, 2023)
*! original: see help creshape for details

program define creshape, rclass
    version 14.1
    _ctools_protect creshape
    nobreak {
        capture noisily break version `=_caller()': _creshape_run `macval(0)'
        local __ct_rc = _rc
        if "`__ct_saved'" != "" _ctools_protect restore `__ct_saved'
    }
    return add
    exit `__ct_rc'
end

program define _creshape_run, rclass
    version 14.1

    * Let the reference parse the original command, including rejected
    * stubs and qualifiers, before creshape changes any ReS_* settings.
    if _N > 2147483647 | strpos(`"`macval(0)'"', "compat") {
        _parse comma lhs rhs : 0
        local original : copy local 0
        local 0 `"`macval(rhs)'"'
        syntax [, COMPAT(string) THReads(integer 0) Verbose *]
        if !inlist("`compat'", "", "reshape") | `threads' < 0 error 198
        if "`compat'" == "reshape" | _N > 2147483647 {
            if `"`macval(options)'"' != "" local rhs `", `macval(options)'"'
            else local rhs
            version `=_caller()': reshape `macval(lhs)' `macval(rhs)'
            return local cmd "reshape"
            exit
        }
        local 0 : copy local original
    }
    * (the message names mi reshape, which exists; mi creshape does not)
    if `"`_dta[_mi_marker]'"' != "" u_mi_not_mi_set reshape other

    gettoken sub : 0, parse(" ,")
    if "`sub'" == "long" | "`sub'" == "wide" {
        gettoken sub 0 : 0, parse(" ,")
        local esample : e(functions)
        local holdsample : list posof "sample" in esample
        if !`holdsample' {
            _creshape_impl "" `sub' `0'
            if `"`__creshape_fellback'"' != "" {
                _creshape_fallback `sub' `__creshape_fellback'
                exit
            }
            return add
            exit
        }
        * The hidden sample becomes a variable that the plugin stages with the
        * others and leaves out of the result; after a failure it is restored
        * with them, so nothing is copied.
        tempname eshold
        tempvar esvar
        nobreak {
            _estimates hold `eshold', restore varname(`esvar')
            capture noisily break _creshape_impl "`esvar'" `sub' `0'
            local rc = _rc
            _estimates unhold `eshold'
        }
        if `rc' exit `rc'
        if `"`__creshape_fellback'"' != "" {
            * e(sample) is active again, so reshape moves it with the rows
            _creshape_fallback `sub' `__creshape_fellback'
            exit
        }
        return add
        exit
    }

    * Everything else declares or reports the settings (creshape i, j, xij,
    * xi, favor, clear, query) or lists problem observations (creshape
    * error). The settings are characteristics of the dataset that reshape
    * and creshape share, so reshape handles these subcommands.
    reshape `0'
end

* _creshape_fallback <dir> <timing> [<t_parse> <t_plancall> <ct_start>] <reason>
* runs Stata's reshape for data the plugin refused (strL and similar), after
* _creshape_impl declared the settings, and shows the verbose breakdown.
program define _creshape_fallback
    version 14.1
    gettoken dir 0 : 0
    gettoken timing 0 : 0
    if `timing' {
        gettoken __t_parse 0 : 0
        gettoken __t_plancall 0 : 0
        gettoken __ct_start 0 : 0
    }
    local reason = strtrim(`"`0'"')
    reshape `dir'
    if `timing' {
        quietly _ctools_lap __t_reshape __ct_start `__ct_start'
        local __threads
        local __openmp
        capture local __threads = scalar(_creshape_threads_max)
        capture local __openmp = scalar(_creshape_openmp_enabled)
        _ctools_cleanup creshape
        _ctools_timing creshape, stata("Settings and checks" `__t_parse' ///
            "Plugin checks" `__t_plancall' "Stata's reshape" `__t_reshape') ///
            info("Reshaped by" "reshape (`reason')") ///
            threads(`__threads') openmp(`__openmp')
    }
end

* creshape long and creshape wide: reshape's basic syntax (stubs and options)
* or its advanced one (no arguments; the settings are already declared).
program define _creshape_impl, rclass
    version 14.1
    * Keep the held e(sample) variable separate from the user's syntax.
    gettoken __creshape_hold 0 : 0
    gettoken dir 0 : 0
    * The stubs are split off first: syntax would take in* for an in qualifier
    _parse comma stubs 0 : 0
    local stubs `stubs'
    local rest `"`stubs'"'
    while `"`rest'"' != "" {
        gettoken word rest : rest, parse(" =[(")
        if inlist(`"`word'"', "if", "in", "using", "=", "[") {
            di as error cond("`word'" == "[", "weights", cond("`word'" == "=", "=exp", "`word'")) " not allowed"
            exit 101
        }
    }
    syntax [, I(string) J(string) ATwl(string) ///
        String FAVor(string) Verbose THReads(integer 0)]

    if `threads' < 0 {
        di as error "threads() must be nonnegative"
        exit 198
    }
    local timing = ("`verbose'" != "")
    if `timing' quietly _ctools_clock __ct_start
    if c(stata_version) >= 18 {
        _alias_not_allowed
    }

    * =========================================================================
    * Basic syntax: declare the settings, as reshape does
    * =========================================================================
    if `"`stubs'"' != "" {
        if `"`i'"' == "" {
            di as error "option {bf:i()} required"
            _creshape_picture
            exit 198
        }
        unab i : `i'
        gettoken jvar jvals : j
        if "`jvar'" == "" local jvar "_j"
        local jvals `jvals'
        if `"`favor'"' != "" {
            if "`favor'" == "space" local favor "memory"
            if !inlist("`favor'", "memory", "speed") {
                di as error "{p}invalid {bf:favor} method;{break}option {bf:favor()} requires argument {bf:speed} or {bf:memory}{p_end}"
                exit 198
            }
        }
        if "`dir'" == "wide" {
            * the stubs and j are variables of the long data
            capture unab stubs : `stubs'
            capture unab jvar : `jvar'
            if _rc {
                if "`jvar'" == "_j" {
                    di as error "option {bf:j()} required"
                    _creshape_picture
                    exit 198
                }
                di as error "variable {bf:`jvar'} not found"
                di as error "{p 4 4 2}Data are already wide.{p_end}"
                exit 111
            }
        }
        else {
            capture confirm new variable `jvar'
            if _rc {
                if _rc == 110 {
                    di as error "variable {bf:`jvar'} already exists"
                    di as error "{p 4 4 2}Data are already long.{p_end}"
                    exit 110
                }
                confirm new variable `jvar'
            }
        }
        if "`string'" != "" local string ", string"
        if `"`atwl'"' != "" local atwl `", atwl(`atwl')"'
        _creshape_settings `"`dir'"' `"`i'"' `"`jvar'"' `"`jvals'"' `"`string'"' `"`stubs'"' `"`atwl'"'
        if "`favor'" != "" char _dta[ReS_favor] "`favor'"
    }
    else if `"`i'`j'`atwl'`string'`favor'"' != "" {
        di as error "options i(), j(), atwl(), string and favor() require the names of the variables to reshape"
        _creshape_picture
        exit 198
    }

    * =========================================================================
    * The settings
    * =========================================================================
    local __creshape_i : char _dta[ReS_i]
    local __creshape_j : char _dta[ReS_j]
    local __creshape_jv : char _dta[ReS_jv]
    local __creshape_xij : char _dta[ReS_Xij]
    local __creshape_xi : char _dta[Res_Xi]
    local __creshape_atwl : char _dta[ReS_atwl]
    local isstr : char _dta[ReS_str]
    local ver : char _dta[ReS_ver]

    * Settings that are incomplete, or were declared in the syntax of Stata
    * 10 and earlier (reshape groups, vars, cons), are left to reshape.
    if "`__creshape_i'" == "" | "`__creshape_j'" == "" | "`__creshape_xij'" == "" | "`ver'" == "v.1" {
        * the caller runs it, once e(sample) is active again
        c_local __creshape_fellback 0 settings
        exit
    }
    if "`isstr'" == "" local isstr 0

    if "`dir'" == "wide" {
        capture confirm variable `__creshape_j', exact
        if _rc {
            di as text "(data are already wide)"
            exit
        }
        confirm variable `__creshape_j' `__creshape_i' `__creshape_xi'
    }
    else {
        confirm variable `__creshape_i' `__creshape_xi'
        capture confirm new variable `__creshape_j'
        if _rc {
            di as text "(data are already long)"
            exit
        }
    }
    local xilist = ("`__creshape_xi'" != "")

    * =========================================================================
    * The plugin stages the data and checks the request; nothing has changed
    * in Stata until it returns
    * =========================================================================
    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    capture confirm number 0

    mata: _creshape_describe()
    local threadopt
    if `threads' > 0 local threadopt "threads(`threads')"

    local N0 = _N
    local k0 = c(k) - ("`__creshape_hold'" != "")
    local changed0 = c(changed)
    local fn0 `"$S_FN"'
    local fndate0 `"$S_FNDATE"'
    local dropped 0
    local saved 0

    * verbose: laps of the wall clock, the plugin calls apart
    if `timing' quietly _ctools_lap __t_parse __ct_start `__ct_start'

    * Break is held from here: between the plan and the store the plugin has
    * the only copy of the observations.
    local fallback 0
    nobreak {
        capture noisily plugin call ctools_plugin *, ///
            "creshape `threadopt' plan `dir' string=`isstr' report=1 xilist=`xilist' maxvar=`c(maxvar)' verbose=`timing'"
        local rc = _rc
        if `timing' quietly _ctools_lap __t_plancall __ct_start `__ct_start'
        if !`rc' & "`__creshape_fallback'" != "" local fallback 1
        if `rc' | `fallback' capture plugin call ctools_plugin, "creshape clear"

        if !`rc' & !`fallback' {
            * The description of the result: Stata saves the dataset without
            * its observations, the plugin rewrites that description, Stata
            * loads it.
            capture noisily {
                tempfile __creshape_template __creshape_schema
                if _N quietly drop in 1/l
                local dropped 1
                * (CTOOLS_creshape_fault: validation hook, a failure at a
                * named stage after the data have started to change)
                if "$CTOOLS_creshape_fault" == "template" error 1
                quietly save `"`__creshape_template'"', emptyok orphans
                local saved 1
                if `timing' quietly _ctools_lap __t_template __ct_start `__ct_start'
                plugin call ctools_plugin, "creshape schema"
                if `timing' quietly _ctools_lap __t_schemacall __ct_start `__ct_start'
                if "`__creshape_rc'" != "0" exit `__creshape_rc'
                if "$CTOOLS_creshape_fault" == "schema" error 1
                quietly use `"`__creshape_schema'"', clear
                if `__creshape_N' {
                    * unfilled: the store writes every cell. set obs reports
                    * the error when the observations cannot be added.
                    mata: st_local("__added", strofreal(_st_addobs(`__creshape_N', 1))); st_updata(1)
                    if "`__added'" != "0" quietly set obs `__creshape_N'
                }
                if "$CTOOLS_creshape_fault" == "store" error 1
                if `timing' quietly _ctools_lap __t_use __ct_start `__ct_start'
                plugin call ctools_plugin *, "creshape `threadopt' store"
                if `timing' quietly _ctools_lap __t_storecall __ct_start `__ct_start'
                if "`__creshape_rc'" != "0" exit `__creshape_rc'
            }
            local rc = _rc
            if `rc' {
                * Put the data back: the template is the dataset as it was,
                * and the plugin still holds its observations.
                if `saved' capture quietly use `"`__creshape_template'"', clear
                if `dropped' & `N0' capture quietly set obs `N0'
                capture noisily plugin call ctools_plugin *, "creshape restore"
                if _rc di as error "creshape: the original data could not be restored"
                global S_FN `"`fn0'"'
                global S_FNDATE `"`fndate0'"'
                mata: st_updata(`changed0')
            }
            else {
                * as reshape leaves them: the data in memory are no longer a
                * file's
                global S_FN
                global S_FNDATE
            }
        }
    }
    if `rc' {
        _ctools_cleanup creshape
        exit `rc'
    }
    if `fallback' {
        * strL variables, which a plugin cannot write: reshape does it. The
        * caller runs it (_creshape_fallback) after restoring e(sample), so
        * that reshape's sort, which stays in place when its checks fail,
        * carries the hidden sample marker.
        if `timing' {
            c_local __creshape_fellback `timing' `__t_parse' `__t_plancall' `__ct_start' `__creshape_fallback'
        }
        else c_local __creshape_fellback 0 `__creshape_fallback'
        exit
    }

    return scalar N = _N
    return scalar k = c(k)
    return scalar N_before = `N0'
    return scalar k_before = `k0'
    foreach stat in load plan levels sort groups schema store {
        capture local __time_`stat' = scalar(_creshape_time_`stat')
        if _rc local __time_`stat' = .
        return scalar time_`stat' = `__time_`stat''
    }
    capture local __threads = scalar(_creshape_threads_max)
    if _rc local __threads = .
    return scalar threads_max = `__threads'
    return local cmd "creshape"

    if `timing' {
        quietly _ctools_lap __t_post __ct_start `__ct_start'
        local __t_c = `__time_load' + `__time_plan' + `__time_schema' + `__time_store'
        local __sub
        if "`dir'" == "wide" {
            local __sub `""  Values of j" `__time_levels' "  Order by i and j" `__time_sort' "  Groups and cells" `__time_groups'"'
        }
        capture local __openmp = scalar(_creshape_openmp_enabled)
        if _rc local __openmp
        _ctools_timing creshape, c("Copy data from Stata" `__time_load' ///
            "Order and check" `__time_plan' `__sub' "Describe the result" `__time_schema' ///
            "Write data to Stata" `__time_store') ctotal(`__t_c') ///
            stata("Settings and checks" `__t_parse' ///
            "Template, use, set obs" `=`__t_template' + `__t_use'' ///
            "Plugin call overhead" `=`__t_plancall' + `__t_schemacall' + `__t_storecall' - `__t_c'' ///
            "Post-plugin cleanup" `__t_post') threads(`__threads') openmp(`__openmp')
    }
    _ctools_cleanup creshape
end

* _creshape_settings <dir> <i> <j> <values> <, string> <stubs> <, atwl()>
* reshape clear, i, j and xij: the characteristics they store, in the order
* they store them. What needs reshape's parser (listed values, atwl()) or its
* error messages (more than 10 i variables, a j of the other kind) is left to
* reshape.
program define _creshape_settings
    version 14.1
    args dir i jvar jvals string stubs atwl
    local plain = `"`jvals'`atwl'"' == "" & `: word count `i'' <= 10 & !strpos(`"`stubs'"', ",")
    if `plain' & "`dir'" == "wide" {
        capture confirm string variable `jvar', exact
        if (_rc == 0) != ("`string'" != "") local plain 0
    }
    if !`plain' {
        reshape clear
        reshape i `i'
        reshape j `jvar' `jvals' `string'
        reshape xij `stubs' `atwl'
        macro drop ReS_Call S_1 S_2
        exit
    }
    local stubs : list retokenize stubs
    local n : char _dta[ReS_Xij_n]
    foreach c in ReS_ver ReS_i ReS_j ReS_jv ReS_Xij Res_Xi ReS_atwl ReS_str {
        char _dta[`c']
    }
    if "`n'" != "" {
        forvalues k = 1/`n' {
            char _dta[ReS_Xij_wide`k']
            char _dta[ReS_Xij_long`k']
        }
        char _dta[ReS_Xij_n]
    }
    char _dta[ReS_i] "`i'"
    char _dta[ReS_ver] "v.2"
    char _dta[ReS_j] "`jvar'"
    char _dta[ReS_str] `=("`string'" != "")'
    char _dta[ReS_Xij] "`stubs'"
end

* reshape's picture of the two forms
program define _creshape_picture
    di as error ""
    di as error _col(9) " {it:long}" _skip(32) "{it:wide}"
    di as error _col(9) "{c TLC}{hline 15}{c TRC}" _skip(19) "{c TLC}{hline 18}{c TRC}"
    di as error _col(9) "{c |} {it:i   j}   a   b {c |}" _skip(19) "{c |} {it:i}   a1 a2  b1 b2 {c |}"
    di as error _col(9) "{c |}{hline 15}{c |} <-- {bf:creshape} ---> {c |}{hline 18}{c |}"
    di as error _col(9) "{c |} 1   1   1   2 {c |}" _skip(19) "{c |} 1   1   3   2  4 {c |}"
    di as error _col(9) "{c |} 1   2   3   4 {c |}" _skip(19) "{c |} 2   5   7   6  8 {c |}"
    di as error _col(9) "{c |} 2   1   5   6 {c |}" _skip(19) "{c BLC}{hline 18}{c BRC}"
    di as error _col(9) "{c |} 2   2   7   8 {c |}"
    di as error _col(9) "{c BLC}{hline 15}{c BRC}"
    di as error ""
    di as error _col(9) "{it:long} to {it:wide}: {bf:creshape wide a b, i(}{it:i}{bf:) j(}{it:j}{bf:)}    ({it:j} existing variable)"
    di as error _col(9) "{it:wide} to {it:long}: {bf:creshape long a b, i(}{it:i}{bf:) j(}{it:j}{bf:)}    ({it:j} new variable)"
end

* The names (local __creshape_vars) and str# widths (__ctools_strw, as
* _ctools_strw gives them) of all variables, in one pass.
version 14.1
capture mata: mata drop _creshape_describe()
mata:
void _creshape_describe()
{
    real scalar j, k
    string rowvector names, widths
    string scalar type

    k = st_nvar()
    names = st_varname(1..k)
    widths = J(1, k, "0")
    for (j = 1; j <= k; j++) {
        if (st_isstrvar(j)) {
            type = st_vartype(j)
            if (type != "strL") widths[j] = substr(type, 4, .)
        }
    }
    st_local("__creshape_vars", invtokens(names))
    st_local("__ctools_strw", invtokens(widths, ","))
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
* ctools-helpers:end
