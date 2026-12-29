*! version 1.7.1 20261227 github.com/mdroste/stata-ctools
*! original: Stata's decode (built in)
*! original: see help cdecode for details

* decode leaves the caller's r() in place, so cdecode keeps it too: it is
* held while cdecode works and returned along with r(N_vars) and
* r(N_plugin). It is in place while the if is evaluated, as it may name it.
program define cdecode, rclass
    version 14.1
    tempname caller_r
    _return hold `caller_r'
    _return restore `caller_r', hold
    capture noisily _cdecode_impl `macval(0)'
    local rc = _rc
    if !`rc' {
        local n_vars = r(N_vars)
        local n_plugin = r(N_plugin)
    }
    _return restore `caller_r'
    return add
    if `rc' {
        capture plugin call ctools_plugin, "cdecode clear"
        exit `rc'
    }
    return scalar N_vars = `n_vars'
    return scalar N_plugin = `n_plugin'
end

program define _cdecode_impl, rclass
    version 14.1
    syntax varlist [if] [in], [Generate(string) replace MAXLength(string) Verbose THReads(integer 0)]
    * verbose: the timing breakdown (_cdecode_timing), with the plugin's phase
    * times added up over its calls (one per variable it decodes)
    local __timing = "`verbose'" != ""
    if `__timing' {
        quietly _ctools_clock __ct_start
        local __t_call 0
        local __t_native 0
        local __calls 0
        foreach __p in map sample decode cleanup total {
            local __t_`__p' 0
        }
    }

    if ("`generate'" == "") == ("`replace'" == "") {
        di as error "cdecode: specify either generate() or replace"
        exit 198
    }
    * As decode: an explicit maxlength() is an integer from 1 to 32000;
    * 0 below means none
    if "`maxlength'" != "" {
        capture confirm integer number `maxlength'
        if _rc | !inrange(real("`maxlength'"), 1, 32000) {
            di as error "maxlength must be between 1 and 32000"
            exit 198
        }
    }
    else local maxlength 0
    if !inrange(`threads', 0, 256) {
        di as error "cdecode: threads() must be between 0 and 256"
        exit 198
    }
    local nvars : word count `varlist'
    if "`replace'" != "" unab original_order : _all
    if "`generate'" != "" {
        local nout : word count `generate'
        local unique : list uniq generate
        local nunique : word count `unique'
        if `nout' != `nvars' | `nunique' != `nout' {
            di as error "cdecode: generate() requires one distinct name per input variable"
            exit 198
        }
        confirm new variable `generate'
    }
    * decode's messages and return codes
    foreach v of local varlist {
        capture confirm numeric variable `v'
        if _rc {
            di as error "not possible with string variable"
            exit 108
        }
        local label : value label `v'
        if "`label'" == "" {
            di as error "`v' not labeled"
            exit 182
        }
    }

    local __stateif = 0
    if strpos(`"`macval(if)'"', "c(") & _N > 0 {
        _ctools_data_if if `"`macval(if)'"'
        local __stateif = !`__ctools_data_if_safe'
    }
    local maxopt ""
    if `maxlength' > 0 local maxopt "maxlength(`maxlength')"
    local threads_code ""
    if `threads' > 0 local threads_code "threads(`threads')"

    * The plugin is an accelerator only: without it every variable is decoded
    * by Stata, as are labels the plugin protocol does not cover. Its outputs
    * are created now, without initial values (the plugin writes every
    * observation), so that an if marker made next is the last variable:
    * Stata drops that one at no cost, and one in the middle at the cost of a
    * pass over the data. Every output is built under a temporary name. The
    * inputs are not touched until all variables have been decoded, so a
    * failure or Break before then leaves the dataset as it was.
    local have_plugin 0
    * Above Stata's plugin limit of 2^31-1 observations Stata decodes everything.
    if !(_N > 2147483647) {
        local __ado_protocol "12"
        capture plugin call ctools_plugin, "version"
        if !_rc & "`ctools_plugin_protocol'" == "`__ado_protocol'" local have_plugin 1
        else {
            capture _ctools_load
            if !_rc {
                capture program ctools_plugin, plugin using("`__ctools_plugin'")
                if _rc == 0 | _rc == 110 local have_plugin 1
            }
        }
    }
    capture confirm number 0
    if `__stateif' & `have_plugin' {
        plugin call ctools_plugin `macval(if)' `in', "cdecode sample"
    }
    local __state_native = `__stateif' & !`have_plugin'
    local staged ""
    local new_names ""
    local new_types ""
    local i = 0
    foreach v of local varlist {
        local ++i
        tempvar decoded
        local staged `staged' `decoded'
        local __cd_ok = 0
        if `have_plugin' & `maxlength' <= 32000 & _N > 0 {
            tempfile __cd_mapfile`i'
            _ctools_labelmap __cd `: value label `v'' `maxlength' `"`__cd_mapfile`i''"'
        }
        local __cd_ok`i' = `__cd_ok'
        if `__cd_ok' {
            local __cd_map`i' : copy local __cd_map
            local __cd_len`i' `__cd_len'
            local __cd_width`i' `__cd_width'
            local __cd_mapflag`i' `__cd_mapflag'
            local new_names `new_names' `decoded'
            local new_types `new_types' str`__cd_width'
        }
        local __cd_map ""
    }
    if `__state_native' {
        _cdecode_state_native `varlist' `macval(if)' `in', outputs(`staged') `maxopt'
    }
    if "`new_names'" != "" {
        mata: (void) st_addvar(tokens(st_local("new_types")), tokens(st_local("new_names")), 1)
    }

    * Stata answers an if one observation at a time, so the plugin is passed
    * the sample as a marker variable, last, and reads it in parallel. An if
    * that names a numeric variable other than a source is that marker. Any
    * other if is marked here, once, before a helper can replace the r() or
    * e() results it may name.
    local sample `"`if' `in'"'
    local plugin_sample `"`sample'"'
    local ifflag = cond(`"`if'"' != "", "ifcond", "")
    local touse ""
    if `"`if'"' != "" & !`__state_native' {
        local touse = strtrim(substr(`"`if'"', 3, .))
        capture confirm numeric variable `touse', exact
        if _rc | wordcount(`"`touse'"') != 1 local touse ""
        else if `: list touse in varlist' local touse ""
        if "`touse'" != "" {
            local plugin_sample `"`in'"'
            local ifflag "ifcond touse"
        }
        else {
            if `__stateif' {
                tempvar touse
                mata: (void) st_addvar("byte", st_local("touse"), 1)
                plugin call ctools_plugin `touse', "cdecode sample_store"
            }
            else if `have_plugin' {
                tempvar touse
                _ctools_mark_loaded `touse' `macval(if)' `in'
            }
            else marksample touse, novarlist
            local sample "if `touse'"
            local plugin_sample ""
            local ifflag "ifcond touse"
        }
    }
    local n_plugin = 0
    local moved = 0
    local i = 0
    if `__timing' quietly _ctools_clock __ct_loop
    foreach v of local varlist {
        local ++i
        local decoded : word `i' of `staged'
        local done = `__state_native'
        if `__cd_ok`i'' {
            local __cd_map : copy local __cd_map`i'
            local __cd_map`i' ""
            local __cd_mapfile `"`__cd_mapfile`i''"'
            * A plugin that knows only v2 refuses v3, and decode does the work.
            if `__timing' quietly _ctools_clock __ct_call
            capture plugin call ctools_plugin `v' `decoded' `touse' `plugin_sample', ///
                "cdecode `threads_code' v3 maplen=`__cd_len`i'' width=`__cd_width`i'' `ifflag' fillrows `__cd_mapflag`i'' `verbose'"
            local plugin_rc = _rc
            if `__timing' {
                quietly _ctools_clock __ct_now
                local __t_call = `__t_call' + `__ct_now' - `__ct_call'
                local ++__calls
                * (none after a failed call, or from a plugin older than this ado)
                capture confirm scalar _cdecode_time_decode
                if !_rc {
                    foreach __p in map sample decode cleanup total {
                        local __t_`__p' = `__t_`__p'' + scalar(_cdecode_time_`__p')
                    }
                    local __threads = scalar(_cdecode_threads_max)
                    local __openmp = scalar(_cdecode_openmp_enabled)
                    scalar drop _cdecode_time_map _cdecode_time_sample _cdecode_time_decode ///
                        _cdecode_time_cleanup _cdecode_time_total _cdecode_threads_max ///
                        _cdecode_openmp_enabled _cdecode_n_decoded
                }
            }
            * the counts the plugin saves on every successful call
            else capture scalar drop _cdecode_n_decoded _cdecode_time_total ///
                _cdecode_threads_max _cdecode_openmp_enabled
            local __cd_map ""
            if `plugin_rc' == 1 exit 1
            if `plugin_rc' {
                drop `decoded'
                local moved = 1
            }
            else {
                mata: st_varlabel("`decoded'", st_varlabel("`v'"))
                local done = 1
                local ++n_plugin
            }
        }
        else if `i' < `nvars' local moved = 1
        if !`done' {
            if `__timing' quietly _ctools_clock __ct_native
            quietly decode `v' `sample', generate(`decoded') `maxopt'
            if `__timing' {
                quietly _ctools_clock __ct_now
                local __t_native = `__t_native' + `__ct_now' - `__ct_native'
            }
        }
    }

    * st_varrename() is built in; rename is an ado file whose first use in a
    * session costs about 10 ms. One order for all outputs moves the data once.
    nobreak {
        local backups
        local repeated : list dups varlist
        if "`replace'" != "" & "`repeated'" == "" {
            foreach v of local varlist {
                tempvar backup
                local backups `backups' `backup'
                mata: st_varrename("`v'", "`backup'")
            }
        }
        local i = 0
        foreach v of local varlist {
            local ++i
            local decoded : word `i' of `staged'
            * replace keeps the source's notes and characteristics
            if "`replace'" != "" {
                if "`repeated'" == "" {
                    local backup : word `i' of `backups'
                    char rename `backup' `decoded'
                }
                else {
                    char rename `v' `decoded'
                    drop `v'
                }
            }
            else local v : word `i' of `generate'
            mata: st_varrename("`decoded'", "`v'")
        }
        if "`replace'" != "" {
            * Drop the originals together before restoring output order, so
            * neither deletion nor reordering moves them one at a time.
            if "`backups'" != "" drop `backups'
            unab current_order : _all
            local after_drop : list current_order & original_order
            if "`after_drop'" != "`original_order'" order `original_order'
        }
        * decode's outputs were made after the plugin's; put them in order.
        else if `moved' order `generate', last
    }
    if `__timing' {
        _cdecode_timing `__ct_start' `__ct_loop' `__t_call' `__t_native' `__calls' ///
            `nvars' `n_plugin' `__t_map' `__t_sample' `__t_decode' `__t_cleanup' ///
            `__t_total' `__threads' `__openmp'
    }
    return scalar N_vars = `nvars'
    return scalar N_plugin = `n_plugin'
end

* The accelerator is optional. In its absence, state-sensitive qualifiers
* still see the original columns on every source. Keep the result strings
* outside the dataset until all sources have been decoded.
program define _cdecode_state_native
    syntax varlist [if] [in], OUTputs(namelist) [MAXLength(integer 0)]
    if `: word count `varlist'' == 1 {
        local maxopt
        if `maxlength' > 0 local maxopt "maxlength(`maxlength')"
        quietly decode `varlist' `if' `in', generate(`outputs') `maxopt'
        exit
    }
    tempname values
    capture noisily _cdecode_state_native_work `0' buffer(`values')
    local rc = _rc
    capture mata: mata drop `values'
    exit `rc'
end

program define _cdecode_state_native_work
    syntax varlist [if] [in], OUTputs(namelist) BUFfer(name) [MAXLength(integer 0)]
    local maxopt
    if `maxlength' > 0 local maxopt "maxlength(`maxlength')"
    local n : word count `varlist'
    mata: `buffer' = J(st_nobs(), `n', "")
    local changed = c(changed)
    local types
    local i = 0
    foreach v of local varlist {
        local ++i
        tempvar decoded
        quietly decode `v' `if' `in', generate(`decoded') `maxopt'
        local types `types' `: type `decoded''
        mata: `buffer'[., `i'] = st_sdata(., "`decoded'")
        * The only added column is last, so dropping it does not move data.
        * Restore c(changed) as well as c(k)/c(width) before the next source.
        drop `decoded'
        mata: st_updata(`changed')
    }
    mata: (void) st_addvar(tokens(st_local("types")), tokens(st_local("outputs")), 1)
    mata: st_sstore(., tokens(st_local("outputs")), `buffer')
    local i = 0
    foreach v of local varlist {
        local ++i
        local dst : word `i' of `outputs'
        mata: st_varlabel("`dst'", st_varlabel("`v'"))
    }
end

* verbose: the timing breakdown (_ctools_timing). The C rows add up the
* plugin's phases over its calls; the Stata rows are the rest of the wall
* clock: the setup before the first variable (label maps, new variables, the
* sample), the plugin calls beyond the plugin's own time, the variables Stata's
* decode handles, and the renames after them. Not rclass, so r() stays as
* cdecode leaves it.
program define _cdecode_timing
    version 14.1
    args start loop call native calls nvars nplugin map sample decode cleanup ctotal ///
        threads openmp
    quietly _ctools_clock now
    local post = `now' - `loop' - `call' - `native'
    local info `""Variables decoded" `nvars' "In the ctools plugin" `nplugin'"'
    local info `"`info' "With Stata's decode" `=`nvars' - `nplugin''"'
    if !`calls' {
        _ctools_timing cdecode, stata("Setup" `=`loop' - `start'' ///
            "Stata's decode" `native' "Post-decode cleanup" `post') ///
            wall(`=`now' - `start'') info(`info')
        exit
    }
    local srows `""Pre-plugin setup" `=`loop' - `start'' "Plugin call overhead" `=`call' - `ctotal''"'
    if `nvars' > `nplugin' local srows `"`srows' "Stata's decode" `native'"'
    _ctools_timing cdecode, c("Read label map" `map' "Mark sample" `sample' ///
        "Decode and store" `decode' "Memory cleanup" `cleanup') ctotal(`ctotal') ///
        stata(`srows' "Post-plugin cleanup" `post') wall(`=`now' - `start'') ///
        info(`info') threads(`threads') openmp(`openmp')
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

* Freeze dataset constants before temporary columns are added.
capture mata: mata drop _ctools_data_if_expression()
mata:
string scalar _ctools_data_if_expression(string scalar expression)
{
    string scalar result, ch, pair, quote, open, close, name, previous
    string rowvector names, values
    real scalar i, n, simple, compound, stop, j, word

    quote = char(34)
    open = char(96) + quote
    close = quote + char(39)
    names = ("k", "width", "changed", "memory")
    values = strtrim(strofreal((c("k"), c("width"), c("changed"), c("memory")), "%21.0f"))
    result = ""
    n = strlen(expression)
    simple = compound = 0
    for (i = 1; i <= n; i++) {
        ch = substr(expression, i, 1)
        pair = substr(expression, i, 2)
        if (compound) {
            if (pair == open | pair == close) {
                compound = compound + (pair == open) - (pair == close)
                result = result + pair
                i++
            }
            else result = result + ch
            continue
        }
        if (simple) {
            result = result + ch
            if (ch == quote) simple = 0
            continue
        }
        if (pair == open) {
            compound = 1
            result = result + pair
            i++
            continue
        }
        if (ch == quote) {
            simple = 1
            result = result + ch
            continue
        }
        word = 0
        if (pair == "c(" & i > 1) {
            previous = substr(expression, i-1, 1)
            word = regexm(previous, "[a-zA-Z0-9_]") | ascii(previous) >= 128
        }
        if (pair == "c(" & !word) {
            stop = strpos(substr(expression, i+2, .), ")")
            if (stop) {
                name = strtrim(substr(expression, i+2, stop-1))
                for (j = 1; j <= cols(names); j++) {
                    if (name == names[j]) {
                        result = result + values[j]
                        i = i + stop + 1
                        break
                    }
                }
                if (j <= cols(names)) continue
            }
        }
        result = result + ch
    }
    st_local("safe", strofreal(simple == 0 & compound == 0))
    if (simple | compound) return(expression)
    return(result)
}
end

program define _ctools_data_if
    version 14.1
    args target expression
    * Only constants that temporary columns can change are substituted.
    * Strings (including nested compound quotes) and other expressions stay
    * intact. Stata still evaluates the qualifier in its usual fast loop.
    mata: st_local("frozen", _ctools_data_if_expression(st_local("expression")))
    c_local `target' `"`macval(frozen)'"'
    c_local __ctools_data_if_safe `safe'
end

* cencode (__ce) and cdecode (__cd) share the same byte-counted label map.
* Only decode can use extended missing codes and truncate label text.
* Hand back literal bytes by copying the local, or use the caller's tempfile
* when the map exceeds Stata's macro limit. A zero ok flag requests Stata.
program define _ctools_labelmap
    version 14.1
    args prefix label maxlength path
    mata: _ctools_labelmap_pack(st_local("label"), st_local("prefix") == "__ce", ///
        `maxlength', st_local("path"))
    c_local `prefix'_ok `ok'
    if `ok' {
        if "`mapflag'" == "" c_local `prefix'_map : copy local map
        else c_local `prefix'_map ""
        c_local `prefix'_mapflag `mapflag'
        c_local `prefix'_len `len'
        c_local `prefix'_width `width'
    }
end

capture mata: mata drop _ctools_labelmap_pack()
capture mata: mata drop _ctools_labelmap_write()
mata:
/* Write text to the file path, replacing any file there; 1 on success. */
real scalar _ctools_labelmap_write(string scalar path, string scalar text)
{
    real scalar fh

    if (fileexists(path)) unlink(path)
    fh = _fopen(path, "w")
    if (fh < 0) return(0)
    if (_fwrite(fh, text) < 0) {
        (void) _fclose(fh)
        return(0)
    }
    return(_fclose(fh) == 0)
}

void _ctools_labelmap_pack(string scalar label, real scalar encode, real scalar maxlength,
                            string scalar path)
{
    real colvector values, lengths
    string colvector text, entries, separators
    string scalar header, packed
    real scalar i, width, pos

    st_local("ok", "0")
    st_local("mapflag", "")
    if (!st_vlexists(label)) return
    st_vlload(label, values, text)
    if (!rows(values)) {
        /* An empty existing label may be extended with strings from the data. */
        if (encode) {
            st_local("map", "0 |")
            st_local("len", "3")
            st_local("ok", "1")
        }
        return
    }
    if (encode) {
        if (rows(values) > 65536 | missing(values) | any(values :!= floor(values))) return
    }
    lengths = strlen(text)
    /* Like decode, the new variable is as wide as the longest label text. */
    width = max((1 \ lengths))
    if (maxlength > 0 & maxlength < width) {
        for (i = 1; i <= rows(text); i++) {
            if (lengths[i] > maxlength) {
                if (max(ascii(text[i])) > 127) return
                text[i] = substr(text[i], 1, maxlength)
                lengths[i] = maxlength
            }
        }
        width = maxlength
    }
    if (width > 2045) return

    /* Format each possible byte length once when there are fewer lengths
       than labels. %16.0g prints every signed 32-bit code in full. */
    if (width < rows(values)) {
        separators = " " :+ strofreal(0::width) :+ " "
        separators = separators[lengths :+ 1]
    }
    else separators = " " :+ strofreal(lengths) :+ " "
    entries = strofreal(values, "%16.0g") :+ separators :+ text

    /* Leave a space between entries and write the bytes in place, without
       transposing the strings or appending a separator to every copy. */
    header = strofreal(rows(values)) + " "
    lengths = strlen(entries) :+ 1
    packed = header + sum(lengths)*" " + "|"
    pos = strlen(header) + 1
    for (i = 1; i <= rows(entries); i++) {
        _substr(packed, entries[i], pos)
        pos = pos + lengths[i]
    }
    if (pos != strlen(packed)) return
    if (strlen(packed) < c("macrolen")) st_local("map", packed)
    else {
        if (!_ctools_labelmap_write(path, packed)) return
        st_local("mapflag", "mapfile")
    }
    st_local("len", strofreal(strlen(packed), "%21.0f"))
    st_local("width", strofreal(width))
    st_local("ok", "1")
}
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
