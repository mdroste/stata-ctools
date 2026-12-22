*! version 1.7.0 20261216 github.com/mdroste/stata-ctools
*! Exploratory accelerator; unrecognized expressions run native replace.
*! original: Stata's replace (built in)
*! original: see help creplace for details
program define creplace, byable(onecall)
    * Avoid parsing and loader work below the measured four-thread crossover.
    * Evaluate _caller() before setting this program's implementation version.
    if _N < 500000 & !_by() {
        version `=_caller()': replace `0'
        exit
    }
    local caller = _caller()
    version 14.1
    if _by() {
        version `caller': by `_byvars'`_byrc0': replace `0'
        exit
    }
    * Small datasets cannot amortize parsing and plugin dispatch. Preserve the
    * caller's version for every native path, including future replace syntax.
    if _N > 2147483647 | `caller' < 14.1 {
        version `caller': replace `0'
        exit
    }
    local original `"`0'"'
    gettoken target rest : 0, parse(" =") quotes
    gettoken equals rest : rest, parse(" =")
    if !regexm(`"`target'"', "^[A-Za-z_][A-Za-z_0-9]*$") {
        version `caller': replace `original'
        exit
    }
    capture confirm variable `target'
    if _rc | `"`equals'"' != "=" {
        version `caller': replace `original'
        exit
    }
    unab target : `target'
    if `: word count `target'' != 1 {
        version `caller': replace `original'
        exit
    }
    * SPI stores into read-only frame aliases can succeed without writing.
    * Keep native validation and messages; aliases used only as inputs are fine.
    if c(stata_version) >= 18 {
        local __cr_alias : isalias `target'
        if `__cr_alias' {
            version `caller': replace `original'
            exit
        }
    }
    local sorted : sortedby
    if `: list target in sorted' {
        version `caller': replace `original'
        exit
    }
    local 0 `"`rest'"'
    capture syntax anything(equalok) [if] [in] [, NOPromote]
    if _rc {
        version `caller': replace `original'
        exit
    }
    local __cr_expr `"`anything'"'
    local __cr_if = substr(`"`if'"', 4, .)
    local __cr_type : type `target'
    * Double targets amortize dispatch at 1M; float, integer and strings at 500k.
    local minrange = cond("`__cr_type'" == "double", 1000000, 500000)
    if _N < `minrange' {
        version `caller': replace `original'
        exit
    }
    * Avoid plugin setup for small in-ranges, strL, promotions, and syntax
    * outside the C grammar. Stata has already validated the in qualifier.
    if `"`in'"' != "" {
        local range = substr("`in'", 4, .)
        gettoken first last : range, parse("/")
        local last = substr("`last'", 2, .)
        if "`last'" == "" local last "`first'"
        foreach bound in first last {
            if "``bound''" == "f" local `bound' 1
            else if "``bound''" == "l" local `bound' = _N
            else local `bound' = real("``bound''")
            if ``bound'' < 0 local `bound' = _N + ``bound'' + 1
        }
        if missing(`first', `last') | `last' - `first' + 1 < `minrange' {
            version `caller': replace `original'
            exit
        }
    }
    local numeric = substr("`__cr_type'", 1, 3) != "str"
    if "`__cr_type'" == "strL" | (`numeric' & !inlist("`__cr_type'", "double", "float") & ///
        !ustrregexm(`"`__cr_expr'"', "^[ ]*-?(([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][+-]?[0-9]+)?|\.[a-z]?)[ ]*$")) {
        version `caller': replace `original'
        exit
    }
    local scan `"`__cr_if'"'
    if `numeric' local scan `"`__cr_expr' `__cr_if'"'
    if strpos(`"`scan'"', "[") | strpos(`"`scan'"', char(34)) | strlen(`"`scan'"') > 8000 {
        version `caller': replace `original'
        exit
    }
    if strpos(`"`scan'"', "(") {
        local check = ustrregexra(`"`scan'"', "\b(abs|sqrt|floor|ceil|int|sign|missing|min|max|inrange|cond)[ ]*(?=\()", " ")
        if ustrregexm(`"`check'"', "[A-Za-z_][A-Za-z_0-9]*[ ]*\(") {
            version `caller': replace `original'
            exit
        }
    }
    * Stata parses each decimal/exponent literal once. The plugin reads these
    * temporary scalars exactly, avoiding a competing decimal-to-binary parser.
    * Match whole numeric tokens only, never digits embedded in variable names.
    local __cr_scalars ""
    local __cr_literals ""
    local unsupported 0
    local fields "__cr_if"
    if `numeric' local fields "__cr_expr __cr_if"
    foreach field of local fields {
        local rest `"``field''"'
        if `"`rest'"' == "" continue
        local rewritten ""
        while ustrregexm(`"`rest'"', "^(.*?)(?<![A-Za-z_0-9.])([0-9]+\.[0-9]*(?:[eE][+-]?[0-9]+)?|\.[0-9]+(?:[eE][+-]?[0-9]+)?|[0-9]+[eE][+-]?[0-9]+|[0-9]{16,})(?![A-Za-z_0-9.])(.*)$") {
            local before = ustrregexs(1)
            local number = ustrregexs(2)
            local rest = ustrregexs(3)
            local replacement "`number'"
            if strpos("`number'", ".") | strpos(lower("`number'"), "e") | strlen("`number'") > 15 {
                local pos : list posof "`number'" in __cr_literals
                if !`pos' {
                    tempname literal
                    capture version `caller': scalar `literal' = `number'
                    if _rc {
                        local unsupported 1
                        continue, break
                    }
                    local __cr_scalars `__cr_scalars' `literal'
                    local __cr_literals `__cr_literals' `number'
                    local replacement "`literal'"
                }
                else local replacement : word `pos' of `__cr_scalars'
            }
            local rewritten `"`rewritten'`before'`replacement'"'
        }
        local `field' `"`rewritten'`rest'"'
        if `unsupported' continue, break
    }
    if `unsupported' {
        version `caller': replace `original'
        exit
    }
    local scan `"`__cr_if'"'
    if `numeric' local scan `"`__cr_expr' `__cr_if'"'
    if strpos(`"`scan'"', "(") {
        local scan = ustrregexra(`"`scan'"', "\b(abs|sqrt|floor|ceil|int|sign|missing|min|max|inrange|cond)[ ]*(?=\()", " ")
    }
    * Pass only the target and referenced columns. Plugin setup can otherwise
    * cost a full scan of unrelated columns on wide data.
    local scan = ustrregexra(`"`scan'"', "\.[a-z]?", " ")
    local tokens = ustrregexra(`"`scan'"', "[^A-Za-z_0-9]", " ")
    local tokens : list uniq tokens
    local __cr_vars `target'
    local unsupported 0
    foreach token of local tokens {
        if !regexm("`token'", "^[0-9]") & !inlist("`token'", "_n", "_N") & !`: list token in __cr_scalars' {
            capture confirm numeric variable `token', exact
            if _rc {
                local unsupported 1
                continue, break
            }
            local __cr_vars `__cr_vars' `token'
        }
    }
    if `unsupported' {
        version `caller': replace `original'
        exit
    }
    local __cr_vars : list uniq __cr_vars
    if strlen(`"`__cr_expr'"') > 8000 | strlen(`"`__cr_if'"') > 8000 | strlen(`"`__cr_vars'"') > 8000 {
        version `caller': replace `original'
        exit
    }
    local __cr_target : list posof "`target'" in __cr_vars
    local __cr_done 0
    local __cr_changes 0
    local __cr_missing 0
    * No marksample, temporary columns, preserve, recast or extra data scans.
    * The C recognizer refuses unsupported syntax before its first write.
    * A loaded plugin can verify its identity without repeating path discovery.
    * Missing or incompatible plugins still use the shared loader diagnostics.
    * Stamped with the loader from config/release.json by sync_release.py.
    local __ado_protocol "8"
    capture plugin call ctools_plugin, "version"
    if _rc | "`ctools_plugin_protocol'" != "`__ado_protocol'" {
        _ctools_load
    }
    local __cr_partial 0
    * SPI stores do not set c(changed); mark it as replace does, also after a
    * write-phase error that may have left some rows updated.
    nobreak {
        capture noisily plugin call ctools_plugin `__cr_vars' `in', "creplace"
        local __cr_rc = _rc
        if `__cr_changes' > 0 | "`__cr_partial'" == "1" {
            mata: st_updata(1)
        }
    }
    if `__cr_rc' {
        exit `__cr_rc'
    }
    if !`__cr_done' {
        version `caller': replace `original'
        exit
    }
    local plural = cond(`__cr_changes' == 1, "", "s")
    local count : display %12.0gc `__cr_changes'
    local count = strtrim("`count'")
    local suffix ""
    if `__cr_missing' {
        local missing : display %12.0gc `__cr_missing'
        local missing = strtrim("`missing'")
        local suffix ", `missing' to missing"
    }
    di as text "(`count' real change`plural' made`suffix')"
end

* ctools-helpers:begin (generated by scripts/sync_release.py from src/ado; edit those files)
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
    local __ado_protocol "8"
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
* ctools-helpers:end
