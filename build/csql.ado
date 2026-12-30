*! version 1.7.2 20261230 github.com/mdroste/stata-ctools
*! SQL queries on Stata data and on Parquet, CSV, JSON and .dta files, through DuckDB (ctools)

program define csql, rclass
    version 14.1

    syntax [varlist(default=none)] [if] [in] [using/] [, Query(string) File(string) CLEAR ///
        SAVing(string asis) ROWs(integer 20) DATAbase(string) READonly MEMory(string) ///
        TEMPdir(string) noLABel noDATEtime STRL(integer 2045) LIBrary(string) ///
        THReads(integer 0) VERBose INSTall REPLACE FROM(string) VERSion CLOSE GENerate ///
        FRAME(string) SCAlar(namelist) LOCal(namelist) MATrix(name) ARGs(string asis) ///
        EXPLain noPROGress]
    * Platform, library and label lookups return results of their own.
    * The if expression must see the results that preceded this command.
    if `: length local if' {
        tempname caller_r
        _return hold `caller_r'
    }
    * verbose: the timing breakdown of a query (_csql_timing)
    local timing = ("`verbose'" != "")
    if `timing' quietly _ctools_clock __ct_start

    if `threads' < 0 {
        di as error "threads() must be nonnegative"
        exit 198
    }

    * the plugin opens names as they are
    if `: length local using' {
        _ctools_home using `"`macval(using)'"'
    }
    if `: length local file' {
        _ctools_home file `"`macval(file)'"'
    }

    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601

    * =========================================================================
    * csql, close: the session ends (no DuckDB library is needed)
    * =========================================================================
    if "`close'" != "" {
        if `"`macval(using)'`macval(query)'`macval(file)'`macval(saving)'`macval(database)'`frame'"' != "" | ///
            "`clear'`generate'`replace'`install'`version'" != "" {
            di as error "option {bf:close} may not be combined with a query or other options"
            exit 198
        }
        plugin call ctools_plugin, "csql close"
        if `"`csql_tempdir'"' != "" capture rmdir `"`csql_tempdir'"'
        if "`csql_closed'" == "1" di as text "(DuckDB session closed)"
        else di as text "(no DuckDB session was open)"
        exit
    }

    * =========================================================================
    * csql, install and csql, version
    * =========================================================================
    _csql_platform `"`__ctools_plugin'"'
    local platform `"`r(platform)'"'

    if "`install'" != "" {
        if `"`macval(using)'`macval(query)'`macval(file)'`macval(saving)'`macval(database)'`frame'"' != "" | "`clear'`generate'" != "" {
            di as error "option {bf:install} may not be combined with a query"
            exit 198
        }
        _csql_install, platform(`platform') `replace' from(`"`from'"') library(`"`macval(library)'"')
        return add
        exit
    }
    if `"`from'"' != "" {
        di as error "option {bf:from()} belongs to {bf:csql, install}"
        exit 198
    }

    _csql_library, platform(`platform') library(`"`macval(library)'"')
    local lib `"`r(path)'"'

    if "`version'" != "" {
        local __csql_lib `"`macval(lib)'"'
        plugin call ctools_plugin, "csql version"
        di as text "DuckDB " as result "`csql_version'" as text `" (`macval(lib)')"'
        return local version "`csql_version'"
        return local library `"`macval(lib)'"'
        return scalar session = ("`csql_session'" == "1")
        exit
    }

    * =========================================================================
    * The query
    * =========================================================================
    if `"`macval(query)'"' != "" & `"`macval(file)'"' != "" {
        di as error "options {bf:query()} and {bf:file()} may not be combined"
        exit 198
    }
    if `"`macval(query)'"' == "" & `"`macval(file)'"' == "" {
        di as error "option {bf:query()} or {bf:file()} required"
        exit 198
    }
    if `rows' < 0 {
        di as error "rows() must be nonnegative"
        exit 198
    }
    if `strl' < 1 | `strl' > 2045 {
        di as error "strl() must be an integer from 1 through 2045"
        exit 198
    }
    if `"`macval(file)'"' != "" {
        confirm file `"`macval(file)'"'
    }
    if "`readonly'" != "" & `"`macval(database)'"' == "" {
        di as error "option {bf:readonly} requires {bf:database()}"
        exit 198
    }
    if `"`macval(database)'"' != "" & "`readonly'" != "" {
        confirm file `"`macval(database)'"'
    }

    * generate, replace: the rows go into the data in memory, each into the
    * observation its column _n names
    local store
    if "`generate'" != "" & "`replace'" != "" {
        di as error "options {bf:generate} and {bf:replace} may not be combined"
        exit 198
    }
    if "`generate'`replace'" != "" {
        local store = cond("`generate'" != "", "generate", "replace")
        if "`clear'" != "" | `"`macval(saving)'"' != "" | `"`frame'"' != "" {
            di as error "{p 0 4 2}option {bf:`store'} stores the rows into the data in memory; it may" ///
                " not be combined with {bf:clear}, {bf:saving()} or {bf:frame()}{p_end}"
            exit 198
        }
        if c(k) == 0 {
            di as error "no variables defined: {bf:`store'} stores the rows into the data in memory"
            exit 111
        }
    }

    * frame(name [, replace]): the rows go into a frame
    local frname
    local frreplace
    if `"`frame'"' != "" {
        if c(stata_version) < 16 {
            di as error "option {bf:frame()} requires Stata 16 or later"
            exit 198
        }
        if "`clear'" != "" {
            di as error "options {bf:frame()} and {bf:clear} may not be combined"
            exit 198
        }
        _csql_frameopt `frame'
        local frname "`r(name)'"
        local frreplace "`r(replace)'"
        * Stata 16 commands, not Mata's frame functions: the ado files
        * keep to Stata 14.1's Mata (this runs only on 16 or later)
        capture version 16: confirm frame `frname'
        local frexists = !_rc
        if `frexists' & "`frreplace'" == "" {
            di as error "frame `frname' already defined (specify {bf:frame(`frname', replace)})"
            exit 110
        }
    }

    * matrix(), explain: the rows go nowhere else
    if "`matrix'`explain'" != "" {
        local what = cond("`matrix'" != "", "matrix()", "explain")
        if "`matrix'" != "" & "`explain'" != "" {
            di as error "options {bf:matrix()} and {bf:explain} may not be combined"
            exit 198
        }
        if "`clear'`store'`frname'" != "" | `"`macval(saving)'"' != "" {
            di as error "option {bf:`what'} may not be combined with {bf:clear}, {bf:frame()}, {bf:saving()}, {bf:generate} or {bf:replace}"
            exit 198
        }
    }

    * varlist, if, in: the variables and observations of the table stata
    if ("`varlist'`in'" != "" | `: length local if') & c(k) == 0 {
        di as error "no variables defined"
        exit 111
    }

    * saving(filename [, replace partition() compression() rowgroupsize()]):
    * .dta through the plugin, other formats through DuckDB's COPY
    local savepath
    local savefile
    local copyfmt
    local copyopts
    local partition
    if `"`macval(saving)'"' != "" {
        _csql_saving `macval(saving)'
        local copyfmt "`r(format)'"
        local copyopts `"`r(copyopts)'"'
        local partition "`r(partition)'"
        _ctools_home savefile `"`macval(savepath)'"'
        if "`r(replace)'" == "" & "`partition'" == "" {
            confirm new file `"`macval(savefile)'"'
        }
        if ("`copyfmt'" != "" | "`partition'" != "") & ("`clear'" != "" | "`frname'" != "") {
            di as error "options {bf:clear} and {bf:frame()} load the result; with {bf:saving()} they require a .dta file and no partition()"
            exit 198
        }
        if ("`scalar'`local'" != "") & "`copyfmt'" != "" {
            di as error "options {bf:scalar()} and {bf:local()} take the first row, which {bf:saving()} to `copyfmt' files does not keep"
            exit 198
        }
    }

    * The SQL goes to the plugin in a file: any length, any characters.
    tempfile sqlfile
    if `"`macval(file)'"' != "" {
        local sqlfile `"`macval(file)'"'
    }
    else {
        tempname fh
        quietly file open `fh' using `"`macval(sqlfile)'"', write text replace
        file write `fh' `"`macval(query)'"'
        file close `fh'
    }

    * The data in memory: the plugin reads it through the SPI; storage types,
    * formats and labels come from this description.
    local meta
    local plugvars
    local iftouse
    local plugin_in
    local vlnames
    if c(k) > 0 {
        quietly label dir
        local vlnames `"`r(names)'"'
    }
    if c(k) > 0 & _N > 2147483647 {
        * Stata's plugin interface numbers observations with 32-bit integers
        if "`store'" != "" {
            di as error "the data in memory have more than 2,147,483,647 observations; {bf:`store'} cannot store into them"
            exit 198
        }
        di as text "{p 0 6 2}note: the data in memory have more than 2,147,483,647 observations;" ///
            " table {bf:stata} is not available{p_end}"
    }
    else if c(k) > 0 {
        unab plugvars : _all
        * An in range is contiguous. Only an if needs a marker and row map.
        local plugin_in `in'
        if `: length local if' {
            _return restore `caller_r'
            marksample touse, novarlist
            local iftouse "if `touse'"
        }
        local dlab : data label
        tempfile meta
        mata: _csql_meta(st_local("meta"), 1, tokens(st_local("plugvars")), ///
            tokens(st_local("vlnames")), st_local("dlab"))
    }

    * Where the rows go
    local out
    local temporary
    if "`copyfmt'" != "" {
        local out `"`macval(savefile)'"'
    }
    else if `"`macval(savepath)'"' != "" {
        local out `"`macval(savefile)'"'
    }
    else if "`clear'" != "" | "`frname'" != "" {
        tempfile result
        local out `"`result'"'
        local temporary "temporary"
    }
    else if "`store'" != "" {
        tempfile plan
        local out `"`plan'"'
    }
    else if "`matrix'" != "" {
        tempfile matfile
        local out `"`matfile'"'
    }

    * The session's folder for data that do not fit in memory, used when the
    * session opens (an in-memory database would spill into the working
    * directory); csql, close removes it.
    tempfile spill
    local tempdef `"`spill'_duckdb"'

    local labels_on = ("`label'" == "")
    local dates_on = ("`datetime'" == "")
    local threadopt
    if `threads' > 0 local threadopt "threads(`threads') "

    * frames.<name> in the SQL: other frames are copied into the session for
    * this call; frames.<current frame> is the data in memory
    local __csql_curframe
    if c(stata_version) >= 16 {
        * frames dir replaces r(): the caller's r() is held around it
        tempname __csql_rhold
        _return hold `__csql_rhold'
        quietly version 16: frames dir
        local __csql_allframes `"`r(frames)'"'
        _return restore `__csql_rhold'
        local __csql_thisframe `"`c(frame)'"'
        mata: _csql_frames_used(st_local("sqlfile"))
        if "`__csql_framelist'" != "" {
            local first first
            foreach fr of local __csql_framelist {
                capture noisily version 16: frame `fr': _csql_frame_load `fr', lib(`"`macval(lib)'"') ///
                    labels(`labels_on') datetime(`dates_on') memory(`"`memory'"') ///
                    tempdir(`"`macval(tempdir)'"') tempdef(`"`tempdef'"') threadopt(`threadopt') `first'
                if _rc {
                    local rc = _rc
                    capture plugin call ctools_plugin, "csql discard"
                    exit `rc'
                }
                local first
            }
        }
    }

    local __csql_lib `"`macval(lib)'"'
    local __csql_sqlfile `"`macval(sqlfile)'"'
    local __csql_meta `"`meta'"'
    local __csql_out `"`macval(out)'"'
    local __csql_using `"`macval(using)'"'
    local __csql_database `"`macval(database)'"'
    local __csql_memory `"`memory'"'
    local __csql_tempdir `"`macval(tempdir)'"'
    local __csql_tempdef `"`tempdef'"'
    local __csql_vlnames
    if "`store'" != "" local __csql_vlnames `"`vlnames'"'
    local __csql_vars "`varlist'"
    local __csql_copyopts `"`copyopts'"'
    local __csql_args
    if `: length local args' > 0 {
        tempfile argfile
        mata: _csql_args(st_local("args"), st_local("argfile"))
        local __csql_args `"`argfile'"'
    }
    local opts "labels=`labels_on' datetime=`dates_on' rows=`rows' linesize=`c(linesize)' strl=`strl'"
    if "`iftouse'" != "" local opts "`opts' if"
    if "`explain'" != "" local opts "`opts' explain"
    if "`progress'" != "" local opts "`opts' noprogress"
    if "`scalar'`local'`matrix'" != "" local opts "`opts' firstrow"
    if "`matrix'" != "" {
        local maxm = c(max_matdim)
        if `maxm' >= . local maxm = c(matsize)
        local opts "`opts' matrix maxrows=`maxm'"
    }
    if "`readonly'" != "" local opts "`opts' readonly"
    if "`copyfmt'" != "" local opts "`opts' copy=`copyfmt'"
    if "`temporary'" != "" local opts "`opts' temporary"
    if "`store'" != "" local opts "`opts' store=`store'"
    if `timing' local opts "`opts' verbose"

    local csql_renamed
    local csql_vnames
    local csql_vkinds
    local __csql_macrolen = c(macrolen)
    * Hold user objects only across the fixed-name plugin exchange. Explicit
    * scalar() and local() destinations below still belong to the caller.
    nobreak {
        _ctools_protect csql
        if "`__ct_saved'" != "" _ctools_cleanup csql
        capture noisily {
            if `timing' quietly _ctools_clock __ct_call
            break plugin call ctools_plugin `plugvars' `iftouse' `plugin_in', "csql `threadopt'run `opts'"
            if `timing' {
                quietly _ctools_clock __ct_done
                * the plugin's times, the .dta size and the threads (none after an
                * error, or from a plugin older than this ado)
                local __times
                capture confirm scalar _csql_time_total
                if !_rc {
                    foreach __s in time_setup time_query time_fetch time_types time_write ///
                        time_display time_cleanup time_total dta_mb duckdb_threads threads_max ///
                        openmp_enabled {
                        local __times `__times' `=scalar(_csql_`__s')'
                        scalar drop _csql_`__s'
                    }
                }
            }
            local N = scalar(__csql_N)
            local k = scalar(__csql_k)
            local changed = scalar(__csql_changed)
            * the first row's numbers move to temporary scalars, which Stata drops
            * however csql ends: after an error, or a Break while the result loads
            local nv : word count `csql_vnames'
            if "`scalar'" != "" | `N' == 1 {
                forvalues j = 1/`nv' {
                    if "`: word `j' of `csql_vkinds''" != "n" continue
                    tempname first`j'
                    scalar `first`j'' = scalar(__csql_v`j')
                }
            }
        }
        local rc = _rc
        _ctools_cleanup csql
        if "`__ct_saved'" != "" _ctools_protect restore `__ct_saved'
    }
    if `rc' {
        if "`temporary'" != "" capture erase `"`macval(out)'"'
        exit `rc'
    }

    * Check host limits before use, clear can discard the current data.
    * This avoids a full input-data snapshot on every successful query.
    if "`clear'`frname'" != "" & `k' > c(maxvar) {
        di as error "SQL result has more columns than allowed by this Stata; see help maxvar"
        exit 900
    }
    if "`clear'`frname'" != "" & `N' > c(max_N_theory) {
        di as error "SQL result has more observations than allowed by this Stata"
        exit 901
    }

    * =========================================================================
    * Results
    * =========================================================================
    local uselbl "Load result"
    if "`store'" != "" {
        if `timing' quietly _ctools_clock __ct_use0
        _csql_store `"`macval(out)'"', n(`N') mode(`store') threadopt(`threadopt')
        if `timing' quietly _ctools_clock __ct_use1
        local uselbl "Store result"
    }
    else if "`frname'" != "" & "`frname'" != c(frame) {
        if `timing' quietly _ctools_clock __ct_use0
        tempname loadedframe
        version 16: frame create `loadedframe'
        capture noisily version 16: frame `loadedframe': quietly use `"`macval(out)'"', clear
        if _rc {
            local rc = _rc
            version 16: frame drop `loadedframe'
            exit `rc'
        }
        nobreak {
            if `frexists' version 16: frame drop `frname'
            version 16: frame rename `loadedframe' `frname'
        }
        version 16: frame `frname': mata: st_updata(1)
        if "`temporary'" != "" {
            capture erase `"`macval(out)'"'
            version 16: frame `frname': mata: st_global("S_FN", ""); st_global("S_FNDATE", "")
        }
        if `timing' quietly _ctools_clock __ct_use1
        di as text "(" as result `k' as text " var" cond(`k' == 1, "", "s") ", " ///
            as result `N' as text " obs in frame `frname')"
    }
    else if "`clear'" != "" | "`frname'" != "" {
        * use names the data after the file it read; a tempfile is no name
        mata: st_local("fn0", st_global("S_FN")); st_local("fndate0", st_global("S_FNDATE"))
        if `timing' quietly _ctools_clock __ct_use0
        quietly use `"`macval(out)'"', clear
        mata: st_updata(1)
        if `timing' quietly _ctools_clock __ct_use1
        if "`temporary'" != "" {
            capture erase `"`macval(out)'"'
            mata: st_global("S_FN", ""); st_global("S_FNDATE", "")
        }
        di as text "(" as result `k' as text " var" cond(`k' == 1, "", "s") ", " ///
            as result `N' as text " obs)"
    }
    else if `"`macval(savepath)'"' != "" & "`partition'" != "" {
        di as text `"(folder `macval(savepath)' saved, partitioned by `partition': "' as result `N' as text ///
            " row" cond(`N' == 1, "", "s") ")"
    }
    else if `"`macval(savepath)'"' != "" {
        di as text `"(file `macval(savepath)' saved: "' as result `N' as text " row" cond(`N' == 1, "", "s") ")"
    }
    else if "`matrix'" != "" {
        mata: _csql_matrix(st_local("out"), st_local("matrix"), st_local("csql_vnames"))
        di as text "(matrix " as result "`matrix'" as text ": " as result `N' as text " x " as result `k' as text ")"
    }
    if `"`csql_renamed'"' != "" & `"`macval(out)'"' != "" & "`copyfmt'" == "" {
        di as text "{p 0 6 2}note: column names changed to valid Stata names: `csql_renamed'; " ///
            "the variable labels hold the original names{p_end}"
    }
    if `timing' {
        local tfmt "`copyfmt'"
        if "`store'" != "" local tfmt "store"
        _csql_timing `__ct_start' `__ct_call' `__ct_done' "`__ct_use0'" "`__ct_use1'" "`uselbl'" ///
            `N' `k' `changed' "`csql_version'" `"`macval(out)'"' "`tfmt'" `__times'
    }

    * the first row: scalar(), local(), and r() for a one-row result
    if "`scalar'`local'" != "" {
        foreach o in scalar local {
            local names ``o''
            local nn : word count `names'
            if `nn' > `nv' & `N' > 0 {
                di as error "`o'(): `nn' names, but the result has `nv' column" cond(`nv' == 1, "", "s")
                exit 198
            }
            forvalues j = 1/`nn' {
                local name : word `j' of `names'
                local kind : word `j' of `csql_vkinds'
                if "`o'" == "scalar" {
                    if `N' == 0 scalar `name' = .
                    else if "`kind'" != "n" {
                        di as error "scalar(): column `j' (`: word `j' of `csql_vnames'') holds text"
                        exit 109
                    }
                    else scalar `name' = scalar(`first`j'')
                }
                else {
                    if `N' == 0 c_local `name'
                    else if "`kind'" == "b" {
                        di as error "local(): column `j' contains a zero byte or is too long for a macro"
                        exit 198
                    }
                    else {
                        c_local `name' : copy local csql_t`j'
                    }
                }
            }
        }
    }
    if `N' == 1 & `nv' > 0 & "`matrix'" == "" {
        local reserved "N k changed version library saving frame renamed"
        forvalues j = 1/`nv' {
            local name : word `j' of `csql_vnames'
            if `: list name in reserved' continue
            local kind : word `j' of `csql_vkinds'
            if "`kind'" == "b" {
                di as text "note: r(`name') omitted because the result contains a zero byte or is too long for a macro"
            }
            else if "`kind'" == "s" {
                return local `name' : copy local csql_t`j'
            }
            else return scalar `name' = scalar(`first`j'')
        }
    }

    return scalar N = `N'
    return scalar k = `k'
    if `changed' < . return scalar changed = `changed'
    return local version "`csql_version'"
    return local library `"`macval(lib)'"'
    if `: length local savepath' {
        return local saving `"`macval(savepath)'"'
    }
    if "`frname'" != "" return local frame "`frname'"
    return local renamed `"`csql_renamed'"'
end

* frame(name [, replace])
program define _csql_frameopt, rclass
    syntax name(name=frname id="frame name") [, REPLACE]
    return local name "`frname'"
    return local replace "`replace'"
end

* Copy the current frame into the session, as table frames.<name>, for the
* query that follows (run under frame <name>:).
program define _csql_frame_load
    version 16
    syntax name(name=frname), lib(string asis) labels(integer) datetime(integer) ///
        [memory(string asis) tempdir(string asis) tempdef(string asis) threadopt(string) first]
    if c(k) == 0 {
        di as error "frame `frname' has no variables"
        exit 111
    }
    if _N > 2147483647 {
        di as error "frame `frname' has more than 2,147,483,647 observations, too many for the plugin interface"
        exit 198
    }
    tempfile meta
    unab fvars : _all
    quietly label dir
    local fvl `"`r(names)'"'
    local fdlab : data label
    mata: _csql_meta(st_local("meta"), 1, tokens(st_local("fvars")), tokens(st_local("fvl")), ///
        st_local("fdlab"))
    local __csql_lib `macval(lib)'
    local __csql_meta `"`meta'"'
    local __csql_frame "`frname'"
    local __csql_memory `memory'
    local __csql_tempdir `macval(tempdir)'
    local __csql_tempdef `tempdef'
    plugin call ctools_plugin _all, "csql `threadopt' frame labels=`labels' datetime=`datetime' `first'"
end

* generate, replace: the plan the query wrote becomes variables (Mata), the
* plugin stores the values, and strL values come through Mata. Break waits:
* a store is not left half done.
program define _csql_store
    syntax anything(name=plan), n(real) mode(string) [threadopt(string)]
    local plan `plan'
    nobreak {
        local __csql_targets
        local __csql_new
        local __csql_old
        local __csql_recast
        capture noisily mata: _csql_plan(st_local("plan"))
        if _rc {
            local rc = _rc
            capture plugin call ctools_plugin, "csql discard"
            if "`__csql_new'" != "" capture drop `__csql_new'
            exit `rc'
        }
        local ok 1
        local i 1
        local nrc : word count `__csql_recast'
        while `i' < `nrc' & `ok' {
            local t : word `i' of `__csql_recast'
            local v : word `=`i' + 1' of `__csql_recast'
            capture noisily recast `t' `v'
            if _rc local ok 0
            local i = `i' + 2
        }
        local rc 0
        if `ok' & "`__csql_targets'" != "" {
            tempfile strls
            local __csql_strlfile `"`strls'"'
            local csql_nstrl 0
            capture noisily plugin call ctools_plugin `__csql_targets', "csql `threadopt' store"
            local rc = _rc
            if !`rc' & `csql_nstrl' > 0 {
                capture noisily mata: _csql_strls(st_local("strls"), st_local("__csql_targets"))
                local rc = _rc
            }
        }
        else if !`ok' local rc 198
        if `rc' {
            capture plugin call ctools_plugin, "csql discard"
            * the new variables go again; replaced ones may hold some new values
            if "`__csql_new'" != "" capture drop `__csql_new'
            exit `rc'
        }
        * a sort variable given new values: the data are no longer known to
        * be sorted (the SPI keeps the sort order; a change Stata sees, put
        * back, clears it)
        local sb : sortedby
        local hit : list sb & __csql_old
        if "`hit'" != "" & _N > 0 {
            local v : word 1 of `hit'
            capture confirm string variable `v'
            if !_rc {
                mata: __csql_keep_s = st_sdata(1, st_local("v"))
                quietly replace `v' = cond(`v'[1] == "", "x", "") in 1
                mata: st_sstore(1, st_local("v"), __csql_keep_s)
                mata: mata drop __csql_keep_s
            }
            else {
                mata: __csql_keep_n = st_data(1, st_local("v"))
                quietly replace `v' = cond(missing(`v'[1]), 0, .) in 1
                mata: st_store(1, st_local("v"), __csql_keep_n)
                mata: mata drop __csql_keep_n
            }
        }
        if "`__csql_targets'" != "" mata: st_updata(1)
    }
    local nnew : word count `__csql_new'
    local nold : word count `__csql_old'
    local what
    if `nnew' local what = "`nnew' new variable" + cond(`nnew' == 1, "", "s")
    if `nnew' & `nold' local what "`what', "
    if `nold' local what "`what'`nold' replaced"
    if "`what'" == "" local what "no variables"
    di as text "(" as result trim(string(`n', "%20.0fc")) as text ///
        " observation" cond(`n' == 1, "", "s") " stored; `what')"
end

* verbose: the timing breakdown (_ctools_timing). The C rows are the
* plugin's phases: DuckDB's setup (library, database, the views of the data),
* the statements, and the rows of the last one fetched and then written to a
* .dta or shown; the Stata rows are the rest of the wall clock: the setup
* before the plugin call, the call beyond the plugin's own time, the use of
* the result with clear, and the messages. Not rclass, so r() stays as csql
* leaves it.
program define _csql_timing
    version 14.1
    args start call done use0 use1 uselbl N k changed version out copyfmt setup query fetch ///
        types write display cleanup ctotal mb dthreads threads openmp
    quietly _ctools_clock now
    foreach v in setup query fetch types write display cleanup ctotal {
        if "``v''" == "" local `v' 0
    }
    local crows `""DuckDB setup" `setup' "Run statements" `query'"'
    if "`copyfmt'" == "" | "`copyfmt'" == "store" local crows `"`crows' "Fetch rows" `fetch'"'
    if "`copyfmt'" == "store" local crows `"`crows' "Check and plan" `types'"'
    else if `"`out'"' != "" & "`copyfmt'" == "" {
        local crows `"`crows' "Column types" `types' "Write .dta" `write'"'
    }
    else if `"`out'"' == "" local crows `"`crows' "Display rows" `display'"'
    local crows `"`crows' "Memory cleanup" `cleanup'"'
    local srows `""Pre-plugin setup" `=`call' - `start'' "Plugin call overhead" `=`done' - `call' - `ctotal''"'
    if "`use0'" != "" {
        local srows `"`srows' "`uselbl'" `=`use1' - `use0''"'
        local srows `"`srows' "Post-plugin cleanup" `=`now' - `done' - (`use1' - `use0')'"'
    }
    else local srows `"`srows' "Post-plugin cleanup" `=`now' - `done''"'
    if "`copyfmt'" == "store" local inforows `""Rows stored" "`N'" "Columns" "`k'""'
    else if "`copyfmt'" != "" local inforows `""Rows saved" "`N'""'
    else if `changed' < . local inforows `""Rows changed" "`changed'""'
    else local inforows `""Rows" "`N'" "Columns" "`k'""'
    if "`mb'" != "" & `"`out'"' != "" & "`copyfmt'" == "" {
        local inforows `"`inforows' ".dta size (MB)" "`=string(`mb', "%12.3f")'""'
    }
    local inforows `"`inforows' "DuckDB version" "`version'" "DuckDB threads" "`dthreads'""'
    _ctools_timing csql, c(`crows') ctotal(`ctotal') stata(`srows') ///
        wall(`=`now' - `start'') info(`inforows') threads(`threads') openmp(`openmp')
end

* =============================================================================
* Platform and DuckDB library
* =============================================================================

* The DuckDB release archive for the plugin this Stata loads.
program define _csql_platform, rclass
    args plugin
    local base = lower(substr(`"`plugin'"', strrpos(subinstr(`"`plugin'"', "\", "/", .), "/") + 1, .))
    if strpos("`base'", "windows") return local platform "windows"
    else if strpos("`base'", "mac_arm") return local platform "mac_arm"
    else if strpos("`base'", "mac_x86") return local platform "mac_x86"
    else if strpos("`base'", "linux") return local platform "linux"
    else return local platform ""
end

* The pinned DuckDB release: archive, its SHA-256 checksum, the library in it,
* and the name csql installs it under.
program define _csql_release, rclass
    syntax, platform(string)
    local v "2.0.1"
    return local version "`v'"
    local base "https://github.com/duckdb/duckdb/releases/download/v`v'"
    if "`platform'" == "windows" {
        return local archive "duckdb-shared-libs-windows-amd64.tar.gz"
        return local sha256 "d51f23831423b82418ee1d5bae324484f9fbe4a2c2424fa5b6be3392453c62ce"
        return local member "duckdb.dll"
        return local file "duckdb_windows.dll"
    }
    else if "`platform'" == "mac_arm" {
        return local archive "duckdb-shared-libs-osx-arm64.tar.gz"
        return local sha256 "d71e4800350f1135bc3f80a2e5cbcc01e199ca03759edf5a376db308b514b341"
        return local member "libduckdb.dylib"
        return local file "duckdb_mac_arm.dylib"
    }
    else if "`platform'" == "mac_x86" {
        return local archive "duckdb-shared-libs-osx-amd64.tar.gz"
        return local sha256 "e12f174ef01575590ec6e27a5d475308680a9e15292691623d9848c0fc5a9ba8"
        return local member "libduckdb.dylib"
        return local file "duckdb_mac_x86.dylib"
    }
    else if "`platform'" == "linux" {
        return local archive "duckdb-shared-libs-linux-amd64.tar.gz"
        return local sha256 "e25502612fed533a243b61f23a2a574daad030e7e88906222a5f0ab30d06769e"
        return local member "libduckdb.so"
        return local file "duckdb_linux.so"
    }
    else {
        di as error "csql: no DuckDB build is known for this platform"
        exit 198
    }
    return local url "`base'/`return(archive)'"
end

* The library to load: library(), then $CSQL_DUCKDB, then the installed file
* on the adopath.
program define _csql_library, rclass
    syntax, platform(string) [library(string)]
    if !`: length local library' local library : copy global CSQL_DUCKDB
    if `: length local library' {
        _ctools_home library `"`macval(library)'"'
        capture confirm file `"`macval(library)'"'
        if _rc {
            di as error `"DuckDB library `macval(library)' not found"'
            exit 601
        }
        * Some hosts require an absolute filename even for a confirmed file.
        mata: st_local("library",pathisabs(st_local("library")) ? st_local("library") : pathjoin(pwd(),st_local("library")))
        return local path `"`macval(library)'"'
        exit
    }
    _csql_release, platform(`platform')
    local name "`r(file)'"
    capture findfile `name'
    if _rc {
        di as error "csql needs the DuckDB library, which is not installed"
        di as error "{p 4 4 2}Type {bf:csql, install} to download DuckDB `r(version)' from"
        di as error "github.com/duckdb/duckdb (about 20 MB), or see {help csql##install:help csql}.{p_end}"
        exit 601
    }
    local library `"`r(fn)'"'
    mata: st_local("library",pathisabs(st_local("library")) ? st_local("library") : pathjoin(pwd(),st_local("library")))
    return local path `"`macval(library)'"'
end

program define _csql_install, rclass
    syntax, platform(string) [replace from(string) library(string)]
    _csql_release, platform(`platform')
    local ver "`r(version)'"
    local url "`r(url)'"
    local sha "`r(sha256)'"
    local member "`r(member)'"
    local name "`r(file)'"
    local archive "`r(archive)'"

    if `"`library'"' != "" local dest `"`library'"'
    else {
        local plus = c(sysdir_plus)
        capture mkdir `"`plus'"'
        capture mkdir `"`plus'd"'
        local dest `"`plus'd/`name'"'
    }
    capture confirm file `"`dest'"'
    if !_rc & "`replace'" == "" {
        di as text `"DuckDB is already installed (`dest'); specify {bf:replace} to install it again"'
        return local library `"`dest'"'
        exit
    }

    local src `"`from'"'
    if `"`src'"' != "" {
        * a folder holding the archive, the archive itself, or the library
        mata: st_local("isdir", strofreal(direxists(st_local("src"))))
        if `isdir' local src `"`src'/`archive'"'
        confirm file `"`src'"'
        if !strpos(lower(`"`src'"'), ".tar.gz") {
            copy `"`src'"' `"`dest'"', replace
            di as text `"(DuckDB library copied to `dest')"'
            return local library `"`dest'"'
            exit
        }
    }
    else {
        tempfile download
        di as text "downloading DuckDB `ver' from github.com/duckdb/duckdb ..."
        capture noisily copy `"`url'"' `"`download'"'
        if _rc {
            di as error "{p 0 4 2}could not download `url'; download it with a web browser and"
            di as error "type {bf:csql, install from(}{it:folder}{bf:)}{p_end}"
            exit _rc
        }
        local src `"`download'"'
    }
    local __csql_archive `"`src'"'
    local __csql_sha256 "`sha'"
    local __csql_member "`member'"
    local __csql_dest `"`dest'"'
    plugin call ctools_plugin, "csql install"
    local __csql_lib `"`dest'"'
    plugin call ctools_plugin, "csql version"
    di as text "DuckDB " as result "`csql_version'" as text `" installed as `dest'"'
    return local version "`csql_version'"
    return local library `"`dest'"'
end

* saving(filename [, replace]): the format follows the extension.
program define _csql_saving, rclass
    syntax anything(name=path id="filename") [, REPLACE PARTition(string) COMPression(name) ///
        ROWGROUPsize(integer 0)]
    local path `macval(path)'
    local low = lower(`"`macval(path)'"')
    local fmt
    if substr(`"`low'"', -4, .) == ".dta" local fmt ""
    else if substr(`"`low'"', -8, .) == ".parquet" | substr(`"`low'"', -5, .) == ".parq" local fmt "parquet"
    else if substr(`"`low'"', -4, .) == ".csv" | substr(`"`low'"', -7, .) == ".csv.gz" local fmt "csv"
    else if substr(`"`low'"', -5, .) == ".json" | substr(`"`low'"', -6, .) == ".jsonl" | ///
        substr(`"`low'"', -7, .) == ".ndjson" local fmt "json"
    else {
        * no extension: a Stata dataset, as save does
        if !strpos(substr(`"`macval(path)'"', strrpos(subinstr(`"`macval(path)'"', "\", "/", .), "/") + 1, .), ".") {
            local path `"`macval(path)'.dta"'
        }
        else {
            di as error "{p 0 4 2}saving(): the file must end in .dta, .parquet, .csv or .json{p_end}"
            exit 198
        }
    }
    * COPY options: PARTITION_BY, COMPRESSION, ROW_GROUP_SIZE
    local opts
    if "`partition'" != "" {
        * the columns as SQL names ("" doubled), in any case
        local cols
        foreach c of local partition {
            local c : subinstr local c `"""' `""""', all
            local cols = cond(`"`cols'"' == "", `""`c'""', `"`cols', "`c'""')
        }
        local opts `"PARTITION_BY (`cols')"'
        if "`replace'" != "" local opts `"`opts', OVERWRITE_OR_IGNORE"'
        * a folder, named by the file name less its extension; .dta files
        * are written by csql's COPY to .dta
        local dot = strrpos(`"`macval(path)'"', ".")
        local slash = max(strrpos(`"`macval(path)'"', "/"), strrpos(`"`macval(path)'"', "\"))
        if `dot' > `slash' + 1 {
            local path = substr(`"`macval(path)'"', 1, `dot' - 1)
        }
        if "`fmt'" == "" local fmt "dta"
    }
    if "`compression'" != "" {
        if inlist("`fmt'", "", "dta") {
            di as error "saving(): compression() is for Parquet, CSV and JSON files"
            exit 198
        }
        local opts = cond("`opts'" == "", "COMPRESSION `compression'", "`opts', COMPRESSION `compression'")
    }
    if `rowgroupsize' != 0 {
        if "`fmt'" != "parquet" | `rowgroupsize' < 1 {
            di as error "saving(): rowgroupsize() is for Parquet files and must be positive"
            exit 198
        }
        local opts = cond("`opts'" == "", "ROW_GROUP_SIZE `rowgroupsize'", "`opts', ROW_GROUP_SIZE `rowgroupsize'")
    }
    c_local savepath `"`macval(path)'"'
    return local format "`fmt'"
    return local replace "`replace'"
    return local copyopts `"`opts'"'
    return local partition "`partition'"
end

* =============================================================================
* The description of the data in memory, for the plugin
* =============================================================================
mata:
string scalar _csql_field(string scalar s)
{
    return(strofreal(strlen(s)) + ":" + s)
}

// The data in memory for the plugin: V per variable of vars, and with
// labels L per value label entry, D the data label, C per characteristic
// (of _dta and of each variable).
void _csql_meta(string scalar path, real scalar labels, string rowvector vars,
    string rowvector vlnames, string scalar dlabel)
{
    real scalar fh, j, i, v, c
    string scalar line, vl, owner
    real colvector vals
    string colvector txt, names

    fh = fopen(path, "w")
    for (j = 1; j <= cols(vars); j++) {
        v = st_varindex(vars[j])
        line = "V " + _csql_field(vars[j]) + _csql_field(st_vartype(v)) +
            _csql_field(st_varformat(v)) +
            _csql_field(labels ? st_varvaluelabel(v) : "") +
            _csql_field(labels ? st_varlabel(v) : "")
        fwrite(fh, line + char(10))
    }
    if (labels) {
        for (j = 1; j <= cols(vlnames); j++) {
            vl = vlnames[j]
            if (!st_vlexists(vl)) continue
            st_vlload(vl, vals, txt)
            for (i = 1; i <= rows(vals); i++) {
                v = vals[i]
                if (v >= .) {
                    line = strofreal(v)
                    v = 2147483621 + (line == "." ? 0 : ascii(substr(line, 2, 1)) - 96)
                }
                fwrite(fh, "L " + _csql_field(vl) + _csql_field(strofreal(v, "%12.0f")) +
                    _csql_field(txt[i]) + char(10))
            }
        }
        if (dlabel != "") fwrite(fh, "D " + _csql_field(dlabel) + char(10))
        for (j = 0; j <= cols(vars); j++) {
            owner = j ? vars[j] : "_dta"
            names = st_dir("char", owner, "*")
            for (c = 1; c <= rows(names); c++) {
                fwrite(fh, "C " + _csql_field(owner) + _csql_field(names[c]) +
                    _csql_field(st_global(owner + "[" + names[c] + "]")) + char(10))
            }
        }
    }
    fclose(fh)
}

// args(): one "A <type> <text>" record per value. A quoted value ("" or
// compound quotes) is text, . is NULL, a number is a number, anything else
// is text. (tokens() would drop the quotes that tell text from numbers.)
void _csql_args(string scalar s, string scalar path)
{
    real scalar fh, pos, n, e
    string scalar q, cq, cqe, type, v

    q = char(34)
    cq = char(96) + char(34)
    cqe = char(34) + char(39)
    n = strlen(s)
    pos = 1
    fh = fopen(path, "w")
    while (pos <= n) {
        if (substr(s, pos, 1) == " ") {
            pos++
            continue
        }
        if (substr(s, pos, 2) == cq) {
            e = strpos(substr(s, pos + 2, .), cqe)
            if (!e) e = n - pos
            v = substr(s, pos + 2, e - 1)
            type = "s"
            pos = pos + e + 3
        }
        else if (substr(s, pos, 1) == q) {
            e = strpos(substr(s, pos + 1, .), q)
            if (!e) e = n - pos + 1
            v = substr(s, pos + 1, e - 1)
            type = "s"
            pos = pos + e + 1
        }
        else {
            e = strpos(substr(s, pos, .), " ")
            if (!e) e = n - pos + 2
            v = substr(s, pos, e - 1)
            pos = pos + e
            if (v == ".") {
                v = ""
                type = "z"
            }
            else type = strtoreal(v) < . ? "n" : "s"
        }
        fwrite(fh, "A " + _csql_field(type) + _csql_field(v) + char(10))
    }
    fclose(fh)
}

// matrix(): the plugin's file (uint32 rows, uint32 columns, then doubles
// row by row, little-endian) as Stata matrix name, its columns named.
void _csql_matrix(string scalar path, string scalar name, string scalar names)
{
    real scalar fh, r, k
    real colvector C
    real matrix X
    string scalar h
    string rowvector nm

    C = bufio()
    bufbyteorder(C, 2)
    fh = fopen(path, "r")
    h = fread(fh, 8)
    r = bufget(C, h, 0, "%4bu")
    k = bufget(C, h, 4, "%4bu")
    if (r == 0 | k == 0) {
        fclose(fh)
        errprintf("matrix(): the result has no rows\n")
        exit(2000)
    }
    X = bufget(C, fread(fh, 8 * r * k), 0, "%8z", r, k)
    fclose(fh)
    st_matrix(name, X)
    nm = tokens(names)
    if (cols(nm) == k) st_matrixcolstripe(name, (J(k, 1, ""), nm'))
}

// One "<len>:<bytes>" field of s at byte pos, which moves past it.
string scalar _csql_take(string scalar s, real scalar pos)
{
    real scalar n, c, len

    n = 0
    len = strlen(s)
    while (1) {
        if (pos > len) _error(3498, "csql: the plan is damaged")
        c = ascii(substr(s, pos, 1))
        if (c == 58) break
        if (c < 48 | c > 57) _error(3498, "csql: the plan is damaged")
        n = n * 10 + c - 48
        pos++
    }
    pos = pos + 1 + n
    return(substr(s, pos - n, n))
}

string scalar _csql_slurp(string scalar path)
{
    real scalar fh, n
    string scalar s

    fh = fopen(path, "r")
    fseek(fh, 0, 1)
    n = ftell(fh)
    fseek(fh, 0, -1)
    s = n > 0 ? fread(fh, n) : ""
    fclose(fh)
    return(s)
}

// generate, replace: the plan the plugin wrote. N (rows, observations),
// T per target (name, new|recast|old, type, format, value label, variable
// label), L per value label entry. Defines the labels, adds the new
// variables (unfilled when every observation gets a value), and leaves the
// targets, new, replaced and recast variables in locals.
void _csql_plan(string scalar path)
{
    real scalar n, pos, total, nobs, nl, cap, i, j, nofill
    string scalar s, rec, name, kind, type, fmt, vl, lab, recast
    string rowvector tg, nn, nt, nf, nv, nlb, old
    string colvector lnames, ltexts
    string colvector cown, cnam, ctxt
    real colvector lvals

    s = _csql_slurp(path)
    n = strlen(s)
    pos = 1
    total = 0
    nobs = 0
    tg = J(1, 0, "")
    nn = tg
    nt = tg
    nf = tg
    nv = tg
    nlb = tg
    old = tg
    recast = ""
    cap = 64
    lnames = J(cap, 1, "")
    cown = J(0, 1, "")
    cnam = cown
    ctxt = cown
    ltexts = J(cap, 1, "")
    lvals = J(cap, 1, .)
    nl = 0
    while (pos <= n) {
        rec = substr(s, pos, 1)
        pos = pos + 2
        if (rec == "N") {
            total = strtoreal(_csql_take(s, pos))
            nobs = strtoreal(_csql_take(s, pos))
        }
        else if (rec == "T") {
            name = _csql_take(s, pos)
            kind = _csql_take(s, pos)
            type = _csql_take(s, pos)
            fmt = _csql_take(s, pos)
            vl = _csql_take(s, pos)
            lab = _csql_take(s, pos)
            tg = tg, name
            if (kind == "new") {
                nn = nn, name
                nt = nt, type
                nf = nf, fmt
                nv = nv, vl
                nlb = nlb, lab
            }
            else {
                old = old, name
                if (kind == "recast") recast = recast + " " + type + " " + name
            }
        }
        else if (rec == "C") {
            cown = cown \ _csql_take(s, pos)
            cnam = cnam \ _csql_take(s, pos)
            ctxt = ctxt \ _csql_take(s, pos)
        }
        else if (rec == "L") {
            if (nl == cap) {
                lnames = lnames \ J(cap, 1, "")
                ltexts = ltexts \ J(cap, 1, "")
                lvals = lvals \ J(cap, 1, .)
                cap = 2 * cap
            }
            nl++
            lnames[nl] = _csql_take(s, pos)
            lvals[nl] = strtoreal(_csql_take(s, pos))
            ltexts[nl] = _csql_take(s, pos)
        }
        else _error(3498, "csql: the plan is damaged")
        pos++
    }
    // value labels: one call each
    i = 1
    while (i <= nl) {
        j = i
        while (j < nl) {
            if (lnames[j + 1] != lnames[i]) break
            j++
        }
        st_vlmodify(lnames[i], lvals[|i \ j|], ltexts[|i \ j|])
        i = j + 1
    }
    if (cols(nn)) {
        nofill = (total == nobs & nobs > 0)
        for (i = 1; i <= cols(nt); i++) {
            if (substr(nt[i], 1, 3) == "str") nofill = 0
        }
        (void) st_addvar(nt, nn, nofill)
        for (i = 1; i <= cols(nn); i++) {
            if (nf[i] != "") st_varformat(nn[i], nf[i])
            if (nlb[i] != "") st_varlabel(nn[i], nlb[i])
            if (nv[i] != "") st_varvaluelabel(nn[i], nv[i])
        }
    }
    // characteristics of the new variables
    for (i = 1; i <= rows(cown); i++) st_global(cown[i] + "[" + cnam[i] + "]", ctxt[i])
    st_local("__csql_targets", invtokens(tg))
    st_local("__csql_new", invtokens(nn))
    st_local("__csql_old", invtokens(old))
    st_local("__csql_recast", strtrim(recast))
}

// strL values of a store (the SPI cannot write strL): per strL target its
// 1-based index among targets, then (observation, length, bytes) records
// ending with (0, 0); 4-byte little-endian integers.
void _csql_strls(string scalar path, string scalar targets)
{
    real scalar fh, t, obs, len, v
    real colvector C
    string scalar h
    string rowvector tg

    tg = tokens(targets)
    C = bufio()
    bufbyteorder(C, 2)
    fh = fopen(path, "r")
    while ((h = fread(fh, 4)) != J(0, 0, "")) {
        t = bufget(C, h, 0, "%4bu")
        v = st_varindex(tg[t])
        while (1) {
            h = fread(fh, 8)
            obs = bufget(C, h, 0, "%4bu")
            len = bufget(C, h, 4, "%4bu")
            if (obs == 0) break
            st_sstore(obs, v, len ? fread(fh, len) : "")
        }
    }
    fclose(fh)
}

// The frames the SQL names as frames.<name> (Stata 16 and later): locals
// __csql_framelist (other frames) and __csql_curframe (the current one).
// The caller lists the frames (__csql_allframes, from frames dir) and the
// current one (__csql_thisframe, c(frame)).
void _csql_frames_used(string scalar sqlpath)
{
    real scalar i, j
    string scalar s, q, pat, cur, used
    string colvector fr, hit

    st_local("__csql_framelist", "")
    st_local("__csql_curframe", "")
    s = _csql_slurp(sqlpath)
    if (!strpos(ustrlower(s), "frames")) return
    fr = tokens(st_local("__csql_allframes"))'
    cur = st_local("__csql_thisframe")
    q = char(34)
    hit = J(0, 1, "")
    used = ""
    for (i = 1; i <= rows(fr); i++) {
        pat = "(?<![\w" + q + "])" + q + "?frames" + q + "?\s*\.\s*" + q + "?" + fr[i] + q + "?(?![\w])"
        if (!ustrregexm(s, pat, 1)) continue
        for (j = 1; j <= rows(hit); j++) {
            if (ustrlower(hit[j]) == ustrlower(fr[i])) {
                errprintf("frames %s and %s differ only in case, which SQL does not tell apart\n", hit[j], fr[i])
                exit(198)
            }
        }
        hit = hit \ fr[i]
        if (fr[i] == cur) st_local("__csql_curframe", cur)
        else used = used + " " + fr[i]
    }
    st_local("__csql_framelist", strtrim(used))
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

* ctools: a file name with a leading ~ read as the home directory
* _ctools_home lname name sets the caller's local lname to name, with a
* leading ~ (alone, or before / or \) replaced by the home directory: HOME,
* or USERPROFILE on Windows, as Stata's own file commands read it. The
* plugin opens names as they are, so ~/data.csv would name a folder ~ in the
* working directory. Other names, URLs included, are left as they are.
program define _ctools_home
    version 14.1
    args lname name
    local home : environment HOME
    if c(os) == "Windows" local home : environment USERPROFILE
    mata: st_local("name", _ctools_home_name(st_local("name"), st_local("home")))
    c_local `lname' `"`macval(name)'"'
end

version 14.1
mata:
string scalar _ctools_home_name(string scalar name, string scalar home)
{
    if (home == "" | substr(name, 1, 1) != "~") return(name)
    if (strlen(name) > 1 & !anyof(("/", "\"), substr(name, 2, 1))) return(name)
    return(home + substr(name, 2, .))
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
