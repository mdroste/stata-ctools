*! version 1.7.0 20261216 github.com/mdroste/stata-ctools
*! original: Stata's generate (built in)
*! original: see help cgenerate for details

* generate in C. The plugin (src/cgenerate, with the expression engine of
* src/ctools_expr.c that creplace shares) evaluates the expression and fills
* the new variable; this file parses the statement, creates the variable,
* attaches the value label, moves the variable for before()/after() and
* prints generate's message.
*
* Routes to Stata's generate, silently, as creplace does: datasets below the
* size crossover, expressions outside the C grammar (other functions,
* abbreviated variable names, user scalars, strL), by: with in, version
* control before 14.1 and compat(generate). A refused expression is refused
* before anything is written; a numeric statement whose new variable already
* exists is dropped again (data and c(changed) as before) and generate runs.
*
* Plugin contract (src/cgenerate/cgenerate_impl.h): numeric expressions of
* numeric variables are one call ("fill") into the new variable; anything
* with strings is "eval" (values kept in the plugin), then the variable is
* created with its final type, then "store".
* _cgenerate_scan("local local ..."): reads the expressions in the caller's
* locals and sets __cg_scan (0: not for the C grammar), __cg_sources (the
* variables named, once each, every one an exact name), __cg_strings (one
* is a string), __cg_quotes (a string literal) and __cg_literals (the texts
* of decimal, exponent and 16-digit or longer literals, once each). Names
* followed by "(" must be functions of the C grammar; compound quotes,
* macro characters, abbreviations, scalars and strL variables are refused.
capture mata: mata drop _cgenerate_scan()
mata:
void _cgenerate_scan(string scalar fields)
{
    string rowvector names, functions, sources, literals
    string scalar s, token, type
    real rowvector c
    real scalar f, i, j, k, n, ok, strings, quotes, index, fraction, exponent
    functions = ("abs", "sqrt", "floor", "ceil", "int", "sign", "exp", "ln", "log",
        "log10", "logit", "invlogit", "upper", "strupper", "lower", "strlower", "trim",
        "strtrim", "ltrim", "strltrim", "rtrim", "strrtrim", "strlen", "length",
        "missing", "min", "max", "inrange", "cond", "round", "mod", "inlist", "sum",
        "substr", "strpos")
    names = tokens(fields)
    sources = J(1, 0, "")
    literals = J(1, 0, "")
    ok = 1
    strings = 0
    quotes = 0
    for (f = 1; f <= cols(names) & ok; f++) {
        s = st_local(names[f])
        n = strlen(s)
        if (!n) continue
        c = ascii(s)
        i = 1
        while (i <= n & ok) {
            if (c[i] == 34) {
                quotes = 1
                for (j = i + 1; j <= n; j++) if (c[j] == 34) break
                if (j > n) ok = 0
                else if (j < n) if (c[j + 1] == 39) ok = 0
                i = j + 1
            }
            else if (c[i] == 96 | c[i] == 36) ok = 0
            else if ((c[i] >= 65 & c[i] <= 90) | (c[i] >= 97 & c[i] <= 122) | c[i] == 95) {
                for (j = i; j <= n; j++) {
                    if (!((c[j] >= 65 & c[j] <= 90) | (c[j] >= 97 & c[j] <= 122) |
                        (c[j] >= 48 & c[j] <= 57) | c[j] == 95)) break
                }
                token = substr(s, i, j - i)
                for (k = j; k <= n; k++) if (c[k] != 32) break
                if (k <= n & c[min((k, n))] == 40) {
                    if (!anyof(functions, token)) ok = 0
                }
                else if (!anyof(("_n", "_N", "_pi"), token)) {
                    index = _st_varindex(token, 0)
                    if (index >= .) ok = 0
                    else {
                        type = st_vartype(index)
                        if (type == "strL") ok = 0
                        else {
                            if (substr(type, 1, 3) == "str") strings = 1
                            if (!anyof(sources, token)) sources = sources, token
                        }
                    }
                }
                i = j
            }
            else if ((c[i] >= 48 & c[i] <= 57) |
                (c[i] == 46 & i < n & c[min((i + 1, n))] >= 48 & c[min((i + 1, n))] <= 57)) {
                for (j = i; j <= n; j++) if (c[j] < 48 | c[j] > 57) break
                fraction = 0
                exponent = 0
                if (j <= n) {
                    if (c[j] == 46) {
                        fraction = 1
                        for (j++; j <= n; j++) if (c[j] < 48 | c[j] > 57) break
                    }
                }
                if (j <= n) {
                    if (c[j] == 101 | c[j] == 69) {
                        k = j + 1
                        if (k <= n) if (c[k] == 43 | c[k] == 45) k++
                        if (k <= n) {
                            if (c[k] >= 48 & c[k] <= 57) {
                                exponent = 1
                                for (j = k; j <= n; j++) if (c[j] < 48 | c[j] > 57) break
                            }
                        }
                    }
                }
                if (j <= n) {
                    if ((c[j] >= 65 & c[j] <= 90) | (c[j] >= 97 & c[j] <= 122) |
                        (c[j] >= 48 & c[j] <= 57) | c[j] == 95 | c[j] == 46) ok = 0
                }
                token = substr(s, i, j - i)
                if (fraction | exponent | j - i >= 16) {
                    if (!anyof(literals, token)) literals = literals, token
                }
                i = j
            }
            else if (c[i] == 46 & i < n) {
                if (c[i + 1] >= 97 & c[i + 1] <= 122) i = i + 2
                else i++
            }
            else i++
        }
    }
    st_local("__cg_scan", strofreal(ok))
    st_local("__cg_sources", invtokens(sources))
    st_local("__cg_strings", strofreal(strings))
    st_local("__cg_quotes", strofreal(quotes))
    st_local("__cg_literals", invtokens(literals))
}
end

program define cgenerate, byable(onecall)
    * Evaluate _caller() before setting this program's implementation version.
    local caller = _caller()
    version 14.1
    local by
    if _by() local by "by `_byvars'`_byrc0':"
    * The size crossover, from benchmarks/cgenerate.do (route c): plain
    * numeric statements break even with generate near 200,000 observations,
    * by-groups near 300,000; conditions, subscripts, running sums and string
    * literals win from 50,000, functions from 100,000. Below it, generate
    * runs without parsing unless options must be removed.
    local route "$CTOOLS_cgenerate_route"
    local minimum 200000
    if _by() local minimum 300000
    else if strpos(`"`0'"', `"""') | strpos(`"`0'"', "[") | strpos(`"`0'"', "sum(") | ///
        strpos(`"`0'"', " if ") local minimum 50000
    else if strpos(`"`0'"', "(") local minimum 100000
    if "`route'" == "" & !strpos(`"`0'"', ",") & (_N < `minimum' | `caller' < 14.1) {
        version `caller': `by' generate `0'
        exit
    }
    * (CTOOLS_cgenerate_route: validation hook. "c" skips the size crossover
    * and records the route taken in CTOOLS_cgenerate_used; "native" runs
    * generate.)
    if "`route'" != "" global CTOOLS_cgenerate_used generate
    local original `"`0'"'
    capture syntax anything(equalok) [if] [in] ///
        [, Verbose THReads(integer 0) COMPat(string) *]
    if _rc {
        version `caller': `by' generate `original'
        exit
    }
    if !inlist(`"`compat'"', "", "generate") {
        di as error "cgenerate: compat() must be compat(generate)"
        exit 198
    }
    if !inrange(`threads', 0, 256) {
        di as error "cgenerate: threads() must be between 0 and 256"
        exit 198
    }
    local nativeopts
    if `"`options'"' != "" local nativeopts `", `options'"'
    local native `"`anything' `if' `in'`nativeopts'"'
    local timing = "`verbose'" != ""
    if `timing' quietly _ctools_clock __cg_c0
    if `"`compat'"' != "" | "`route'" == "native" | `caller' < 14.1 | _N > 2147483647 | ///
        _N == 0 | ("`route'" != "c" & _N < `minimum') | ("`by'" != "" & `"`in'"' != "") {
        version `caller': `by' generate `native'
        if `timing' _cgenerate_timing, start(`__cg_c0') route(generate)
        exit
    }

    * [type] newvar[:lblname] = exp
    local eq = strpos(`"`anything'"', "=")
    local lhs = strtrim(substr(`"`anything'"', 1, `eq' - 1))
    local __cg_expr = strtrim(substr(`"`anything'"', `eq' + 1, .))
    local nw : word count `lhs'
    local type
    local name
    if `nw' local name : word `nw' of `lhs'
    if `nw' == 2 local type : word 1 of `lhs'
    local lbl
    local colon = strpos("`name'", ":")
    if `colon' {
        local lbl = substr("`name'", `colon' + 1, .)
        local name = substr("`name'", 1, `colon' - 1)
    }
    local ok = `eq' > 1 & inlist(`nw', 1, 2) & `"`__cg_expr'"' != "" & ///
        regexm("`name'", "^[A-Za-z_][A-Za-z_0-9]*$")
    if `ok' & `colon' local ok = regexm("`lbl'", "^[A-Za-z_][A-Za-z_0-9]*$")
    * str# is read as bytes; strL results are generate's (the plugin
    * interface cannot write strL values)
    local strtype = 0
    if `ok' & "`type'" != "" {
        if regexm("`type'", "^str([0-9]+)$") {
            local strtype = 1
            local ok = inrange(real(regexs(1)), 1, 2045)
        }
        else if "`type'" == "str" local strtype = 1
        else local ok = inlist("`type'", "byte", "int", "long", "float", "double")
    }
    * a storage type alone is not a name (generate: too few variables)
    if `ok' local ok = !regexm("`name'", "^(byte|int|long|float|double|str[0-9]*|strL)$")
    if `ok' {
        capture confirm new variable `name'
        local ok = !_rc
    }
    * (the second syntax resets if and in: keep them first)
    local __cg_if = substr(`"`if'"', 4, .)
    local inrange `"`in'"'
    local before
    local after
    if `ok' & `"`options'"' != "" {
        local 0 `", `options'"'
        capture syntax [, Before(varname) After(varname)]
        local ok = !_rc & ("`before'" == "" | "`after'" == "")
    }
    local in `"`inrange'"'
    local scan `"`__cg_expr' `__cg_if'"'
    if !`ok' | strlen(`"`scan'"') > 8000 {
        version `caller': `by' generate `native'
        if `timing' _cgenerate_timing, start(`__cg_c0') route(generate)
        exit
    }

    * One pass over the text (_cgenerate_scan): the variables it names, each
    * exactly; decimal, exponent and long integer literals; string literals
    * and function names, all outside the C grammar refused.
    mata: _cgenerate_scan("__cg_expr __cg_if")
    if !`__cg_scan' {
        version `caller': `by' generate `native'
        if `timing' _cgenerate_timing, start(`__cg_c0') route(generate)
        exit
    }
    * Stata parses each literal once, into a temporary scalar that the
    * plugin reads exactly, so no second decimal-to-binary parser is needed.
    local __cg_scalars
    foreach literal of local __cg_literals {
        tempname s
        capture version `caller': scalar `s' = `literal'
        if _rc {
            version `caller': `by' generate `native'
            if `timing' _cgenerate_timing, start(`__cg_c0') route(generate)
            exit
        }
        local __cg_scalars `__cg_scalars' `s'
    }
    local sources `__cg_sources'
    local strings `__cg_strings'
    local hasquote `__cg_quotes'
    local bypos
    local strby 0
    local plugvars `sources'
    if "`by'" != "" {
        foreach v of local _byvars {
            local vtype : type `v'
            if "`vtype'" == "strL" {
                version `caller': `by' generate `native'
                if `timing' _cgenerate_timing, start(`__cg_c0') route(generate)
                exit
            }
            if substr("`vtype'", 1, 3) == "str" local strby 1
            local plugvars : list plugvars | v
        }
    }
    local __cg_in1 1
    local __cg_in2 = _N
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
        if missing(`first', `last') | `first' < 1 | `last' > _N | `first' > `last' {
            version `caller': `by' generate `native'
            if `timing' _cgenerate_timing, start(`__cg_c0') route(generate)
            exit
        }
        local __cg_in1 `first'
        local __cg_in2 `last'
    }
    local numeric = !`hasquote' & !`strings' & !`strtype'
    local threadopt
    if `threads' local threadopt "threads(`threads')"
    local verb
    if `timing' local verb verbose
    * (CTOOLS_cgenerate_fault: validation hook. "write" fails the plugin call
    * after it has written every row; "break" stops, as Break would, after
    * the variable is created.)
    local fault "$CTOOLS_cgenerate_fault"
    local faultopt = cond("`fault'" == "write", "fault", "")
    local __ado_protocol "8"
    capture plugin call ctools_plugin, "version"
    if _rc | "`ctools_plugin_protocol'" != "`__ado_protocol'" {
        _ctools_load
    }
    local changed0 = c(changed)
    local __cg_done 0
    foreach t in groups sums main store {
        local __cg_t_`t' 0
    }
    if `numeric' {
        if "`type'" == "" local type = c(type)
        local __cg_type `type'
        local __cg_vars "1 `plugvars'"
        if "`by'" != "" {
            foreach v of local _byvars {
                local p : list posof "`v'" in plugvars
                local bypos `bypos' `=`p' + 1'
            }
        }
        local __cg_bypos `bypos'
        if `strings' | `strby' {
            _ctools_strw `plugvars'
            local __ctools_strw "0,`__ctools_strw'"
        }
        if `timing' quietly _ctools_clock __cg_c1
        local rc 0
        nobreak {
            capture mata: (void) st_addvar(st_local("type"), st_local("name"), 1)
            if !_rc {
                capture noisily plugin call ctools_plugin `name' `plugvars', ///
                    "cgenerate `threadopt' fill `verb' `faultopt'"
                local rc = _rc
                if "`fault'" == "break" local rc 1
                if `rc' | !`__cg_done' {
                    drop `name'
                    mata: st_updata(`changed0')
                }
            }
        }
        if `rc' exit `rc'
        if `timing' quietly _ctools_clock __cg_c2
        if !`__cg_done' {
            version `caller': `by' generate `native'
            if `timing' _cgenerate_timing, start(`__cg_c0') route(generate)
            exit
        }
    }
    else {
        local __cg_type = cond("`type'" == "", "auto", "`type'")
        local __cg_vars `plugvars'
        if "`by'" != "" {
            foreach v of local _byvars {
                local p : list posof "`v'" in plugvars
                local bypos `bypos' `p'
            }
        }
        local __cg_bypos `bypos'
        if (`strings' | `strby') & "`plugvars'" != "" _ctools_strw `plugvars'
        if `timing' quietly _ctools_clock __cg_c1
        capture noisily plugin call ctools_plugin `plugvars', "cgenerate `threadopt' eval `verb'"
        if _rc exit _rc
        if !`__cg_done' {
            version `caller': `by' generate `native'
            if `timing' _cgenerate_timing, start(`__cg_c0') route(generate)
            exit
        }
        if "`__cg_kind'" == "str" {
            if "`type'" == "" | "`type'" == "str" local type str`=max(`__cg_width', 1)'
        }
        else if "`type'" == "" local type = c(type)
        local __cg_type `type'
        local __cg_done 0
        local rc 0
        nobreak {
            capture mata: (void) st_addvar(st_local("type"), st_local("name"), 1)
            if !_rc {
                capture noisily plugin call ctools_plugin `name', ///
                    "cgenerate `threadopt' store `faultopt'"
                local rc = _rc
                if "`fault'" == "break" local rc 1
                if `rc' | !`__cg_done' {
                    drop `name'
                    mata: st_updata(`changed0')
                }
                if !`rc' & !`__cg_done' local rc 198
            }
        }
        if `rc' {
            capture plugin call ctools_plugin, "cgenerate discard"
            exit `rc'
        }
        if !`__cg_done' {
            capture plugin call ctools_plugin, "cgenerate discard"
            version `caller': `by' generate `native'
            if `timing' _cgenerate_timing, start(`__cg_c0') route(generate)
            exit
        }
        if `timing' quietly _ctools_clock __cg_c2
    }
    if "`lbl'" != "" & "`__cg_kind'" != "str" label values `name' `lbl', nofix
    if "`before'" != "" order `name', before(`before')
    if "`after'" != "" order `name', after(`after')
    if `__cg_nmiss' {
        local count : display %20.0gc `__cg_nmiss'
        local count = strtrim("`count'")
        local plural = cond(`__cg_nmiss' == 1, "value", "values")
        di as text "(`count' missing `plural' generated)"
    }
    if "`route'" != "" global CTOOLS_cgenerate_used c
    if `timing' {
        _cgenerate_timing, start(`__cg_c0') route(c) c1(`__cg_c1') c2(`__cg_c2') ///
            groups(`__cg_t_groups') sums(`__cg_t_sums') main(`__cg_t_main') ///
            store(`__cg_t_store') threads(`__cg_threads')
    }
end

* verbose: the timing breakdown (_ctools_timing). The C rows are the plugin's
* steps; the Stata rows are the rest of the wall clock. Display only.
program define _cgenerate_timing
    version 14.1
    syntax, start(real) route(string) [c1(real -1) c2(real -1) groups(real 0) ///
        sums(real 0) main(real 0) store(real 0) threads(integer 1)]
    quietly _ctools_clock now
    if "`route'" == "generate" {
        _ctools_timing cgenerate, stata("Stata's generate" `=`now' - `start'') ///
            wall(`=`now' - `start'') info("Route" "generate")
        exit
    }
    local ctotal = `c2' - `c1'
    local inner = `groups' + `sums' + `main' + `store'
    _ctools_timing cgenerate, c("By-groups" `groups' "Running sums" `sums' ///
        "Evaluate" `main' "Store" `store' "Other plugin work" `=max(`ctotal' - `inner', 0)') ///
        ctotal(`ctotal') stata("Parse and setup" `=`c1' - `start'' ///
        "Label, order and message" `=`now' - `c2'') wall(`=`now' - `start'') ///
        info("Route" "C") threads(`threads')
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

* _ctools_strw — set string width metadata for ctools flat buffer optimization
* 
* Usage:  _ctools_strw varlist
* 
* Sets local __ctools_strw in CALLER's scope containing comma-separated
* string variable widths (0 = numeric, >0 = str width e.g. 17 for str17).
* The ctools C plugin reads this local automatically via SF_macro_use
* to enable flat buffer string I/O (eliminates per-string strlen, memcpy,
* and arena atomic CAS overhead).
* 
* Example:
* _ctools_strw `allvars'
* plugin call ctools_plugin `allvars', "mycommand args"
* * C plugin automatically detects __ctools_strw local

program define _ctools_strw
    syntax varlist

    local __strw ""
    local __sep ""
    foreach v of local varlist {
        local __type : type `v'
        if substr("`__type'", 1, 3) == "str" {
            local __w = real(substr("`__type'", 4, .))
            if missing(`__w') local __w = 0
        }
        else {
            local __w = 0
        }
        local __strw "`__strw'`__sep'`__w'"
        local __sep ","
    }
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
