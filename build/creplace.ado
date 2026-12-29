*! version 1.7.1 20261227 github.com/mdroste/stata-ctools
*! Exploratory accelerator; unrecognized expressions run native replace.
*! original: Stata's replace (built in)
*! original: see help creplace for details

program define creplace, byable(onecall)
    * Until the version statement below, replace inherits the caller's
    * version. Pass local 0 through macval() so literals stay literal.
    * On 10,000-19,999 rows only integer and string targets can benefit.
    if _N < 20000 & "$CTOOLS_creplace_min" == "" & !_by() {
        if _N < 10000 {
            replace `macval(0)'
            exit
        }
        gettoken target : 0, parse(" =")
        capture local type : type `target'
        if inlist("`type'", "float", "double") {
            replace `macval(0)'
            exit
        }
    }
    * Before the plugin is loaded, let syntax resolve even relative
    * bounds to "in first/last". A short range needs no plugin at all.
    if "$CTOOLS_PLUGIN_LOADED" == "" {
        capture syntax anything(equalok) [if] [in] [, NOPromote]
        if !_rc & "`in'" != "" & !_by() & "$CTOOLS_creplace_min" == "" {
            tokenize "`in'", parse(" /")
            if `4' - `2' + 1 < 10000 {
                replace `macval(0)'
                exit
            }
        }
    }
    * Once loaded, the scanner handles ranges and the rest of local 0
    * together. Short ranges leave __cr_ok empty.
    local __ado_protocol "12"
    capture plugin call ctools_plugin, "creplace scan"
    if _rc | "`ctools_plugin_protocol'" != "`__ado_protocol'" {
        _ctools_load
        capture plugin call ctools_plugin, "creplace scan"
    }
    if "`__cr_ok'" == "" & !_by() & "$CTOOLS_creplace_min" == "" {
        replace `macval(0)'
        exit
    }
    if _by() local by "by `_byvars'`_byrc0':"
    if "$CTOOLS_creplace_min" != "" global CTOOLS_creplace_used replace
    if "`__cr_ok'" == "" | ("`__cr_noby'" != "" & "`by'" != "") | _caller() < 14.1 | _N > 2147483647 {
        `by' replace `macval(0)'
        exit
    }
    * The size crossover follows what replace itself costs. It works through
    * integer and string targets one row at a time (20-40 ns), so C pays from
    * 10,000 observations; through floats and doubles with all its processors, so
    * C pays from 20,000 with by, subscripts or sum(), 50,000 with another
    * function or condition, 100,000 for arithmetic. At 100,000 rows benchmarks/creplace.do
    * measures 0.35 ms for arithmetic against replace's 0.44 ms.
    capture local type : type `__cr_target'
    if "$CTOOLS_creplace_min" != "" local minimum $CTOOLS_creplace_min
    else if !inlist("`type'", "float", "double") local minimum 10000
    else if "`by'" != "" | "`__cr_class'" == "subscript" local minimum 20000
    else if "`__cr_class'" == "plain" local minimum 100000
    else {
        local minimum 50000
        if "`__cr_class'" == "function" {
            if strpos("`__cg_expr'", "sum(") local minimum 20000
        }
    }
    if `__cr_rows' < `minimum' {
        `by' replace `macval(0)'
        exit
    }
    local caller = _caller()
    version 14.1
    capture confirm variable `__cr_target' `__cr_names', exact
    if _rc {
        * An abbreviated target, or names of scalars. Variables come first, also
        * abbreviated ones, which the plugin does not resolve.
        capture unab __cr_target : `__cr_target', max(1)
        local ok = !_rc
        local names
        foreach v of local __cr_names {
            capture confirm variable `v', exact
            if !_rc local names `names' `v'
            else {
                capture confirm variable `v'
                if _rc capture confirm scalar `v'
                else local ok 0
                if _rc local ok 0
                local __cr_scalars `__cr_scalars' `v'
            }
        }
        if !`ok' {
            version `caller': `by' replace `macval(0)'
            exit
        }
        local __cr_names `names'
    }
    local target `__cr_target'
    local type : type `target'
    local sorted : sortedby
    local native = "`type'" == "strL" | ("`by'" != "" & `: list target in _byvars')
    if c(stata_version) >= 18 {
        if `: isalias `target'' local native 1
    }
    if `native' {
        version `caller': `by' replace `macval(0)'
        exit
    }
    * Stata parses each literal once, into a temporary scalar the plugin reads.
    local __cg_scalars
    foreach literal of local __cg_literals {
        tempname s
        capture version `caller': scalar `s' = `literal'
        if _rc {
            version `caller': `by' replace `macval(0)'
            exit
        }
        local __cg_scalars `__cg_scalars' `s'
    }
    local __cg_scalars `__cg_scalars' `__cr_scalars'
    local __cg_vars : list target | __cr_names
    local __cg_bypos
    if "`by'" != "" {
        local __cg_vars : list __cg_vars | _byvars
        foreach v of local _byvars {
            local __cg_bypos `__cg_bypos' `: list posof "`v'" in __cg_vars'
        }
    }
    * replace's own results: no fast versions of exp(), ln() and the like
    local __cg_exact 1
    local __cg_type auto
    local __ctools_strw
    if substr("`type'", 1, 3) == "str" _creplace_widths `__cg_vars'
    local __cr_done 0
    local __cr_changes 0
    local __cr_partial
    * SPI stores do not set c(changed) or clear the sort marker: do both as
    * replace does, also after a write error that may have left rows updated.
    nobreak {
        capture noisily plugin call ctools_plugin `__cg_vars', "creplace run `type'"
        local rc = _rc
        if !`rc' & !`__cr_done' & "`by'" == "" & inlist("`type'", "byte", "int", "long") & ///
            `__cr_rows' >= 50000 & inlist("`__cr_class'", "plain", "if") {
            * Commas here mean nopromote. Parentheses include references
            * to c() whose values could change with a scratch column.
            if !strpos("`macval(0)'", ",") & !strpos("`macval(0)'", "(") {
                tempname seed old
                * Constants need no probe. Load the helper only when
                * widening depends on the data.
                if "`__cg_if'" == "" & real("`__cg_expr'") < . {
                    version `caller': scalar `seed' = `__cg_expr'
                    local widen `__cg_in1'
                }
                else {
                    local copy = "`__cg_if'" == "" & `: list __cg_expr in __cr_names'
                    _creplace_probe `type' `caller' `__cg_in1' `__cg_in2' `seed' `copy' ///
                        "`__cg_expr'" "`__cg_if'"
                }
                if "`widen'" != "" {
                    * Stata counts the first misfit even when conversion to
                    * float rounds it back to old. Restore it for self-updates.
                    scalar `old' = `target'[`widen']
                    quietly version `caller': replace `target' = scalar(`seed') in `widen'
                    local rounded = `target'[`widen'] == scalar(`old')
                    quietly replace `target' = scalar(`old') in `widen'
                    local promoted : type `target'
                    capture noisily plugin call ctools_plugin `__cg_vars', "creplace run `promoted'"
                    local rc = _rc
                    if `rounded' & `__cr_done' local ++__cr_changes
                    if c(noisily) di as text "variable `target' was `type' now `promoted'"
                }
            }
        }
        if `__cr_changes' > 0 | "`__cr_partial'" == "1" {
            mata: st_updata(1)
            if `: list target in sorted' _creplace_unsort `target'
        }
    }
    if `rc' exit `rc'
    if !`__cr_done' {
        version `caller': `by' replace `macval(0)'
        exit
    }
    if "$CTOOLS_creplace_min" != "" global CTOOLS_creplace_used c
    if !c(noisily) exit
    * replace writes the counts of a float or double without commas under by
    local fmt = cond("`by'" != "" & inlist("`type'", "float", "double"), "%12.0f", "%12.0gc")
    local count : display `fmt' `__cr_changes'
    local count = strtrim("`count'")
    local plural = cond(`__cr_changes' == 1, "", "s")
    if `__cr_missing' {
        local missing : display `fmt' `__cr_missing'
        local missing ", `=strtrim("`missing'")' to missing"
    }
    di as text "(`count' real change`plural' made`missing')"
end

* String widths of the variables, for the longest result an expression can give.
program define _creplace_widths
    version 14.1
    local widths
    foreach v of local 0 {
        local t : type `v'
        local widths "`widths'`sep'`=cond(substr("`t'", 1, 3) == "str" & "`t'" != "strL", substr("`t'", 4, .), "0")'"
        local sep ,
    }
    c_local __ctools_strw "`widths'"
end

* The target is a key the data are sorted by and has changed: change its first
* value and put it back with replace itself, which cuts the marker to the
* keys before the target, as replacing the whole variable does.
program define _creplace_unsort
    version 14.1
    args v
    tempname s
    scalar `s' = `v'[1]
    capture confirm string variable `v'
    if _rc quietly replace `v' = cond(missing(`v'), 0, .) in 1
    else quietly replace `v' = cond(`v' == "", "b", "") in 1
    quietly replace `v' = `s' in 1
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
* ctools-helpers:end
