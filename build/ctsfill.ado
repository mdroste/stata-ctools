*! version 1.7.1 20261227 github.com/mdroste/stata-ctools
*! C-accelerated filling of gaps in time-series and panel data (ctools)
*! original: Stata's tsfill (tsfill.ado 6.2.1, May 2, 2007)
*! original: see help ctsfill for details
program define ctsfill, rclass
    version 14.1
    syntax [, Full Generate(name) Verbose THReads(integer 0) RESTORE COMPAT(string)]
    if "`compat'" != "" {
        if "`compat'" != "tsfill" | "`restore'" != "" error 198
        local reference tsfill
    }
    if "`restore'" != "" {
        if "`full'`generate'`verbose'" != "" | `threads' {
            di as error "option restore may not be combined with other options"
            exit 198
        }
        _ctsfill_recover
        exit
    }
    * verbose: the timing breakdown (_ctsfill_timing)
    local __timing = "`verbose'" != ""
    if `__timing' {
        foreach c in plan0 plan1 stage0 stage1 mid write {
            local __ct_`c' -1
        }
        quietly _ctools_clock __ct_start
    }
    * tsfill's checks and messages: the data must be tsset or xtset with a
    * time variable
    _ts timevar panel, panel
    confirm variable `panel' `timevar'
    if "`generate'" != "" confirm new variable `generate'
    if `threads' < 0 {
        di as error "threads() may not be negative"
        exit 198
    }
    local tsdel : char _dta[_TSdelta]
    tempname delta
    if "`tsdel'" == "" scalar `delta' = 1
    else scalar `delta' = `tsdel'
    local isfull = "`full'" != ""
    local hasgen = "`generate'" != ""
    * generate() needs room for one more variable: say so before anything
    * changes (the staged route creates it after emptying the data)
    if `hasgen' & c(k) >= c(maxvar) {
        di as error "no room to add more variables"
        exit 900
    }
    local N0 = _N
    local changed0 = c(changed)
    local route "$CTOOLS_ctsfill_route"
    local nadd 0
    local ptsort = strtrim("`panel' `timevar'")
    local sorted0 : sortedby
    local sorted0 : list retokenize sorted0
    * the plugin interface reads at most 2,147,483,647 observations: more
    * (Stata/MP) go to tsfill
    if _N > 2147483647 | "`reference'" != "" local route tsfill

    * Without observations tsfill only sorts (which sets the sort order).
    * (With a panel variable tsfill itself then fails, r(111), on a variable
    * it could not create; ctsfill does not.)
    if `N0' == 0 & "`route'" != "tsfill" {
        if "`sorted0'" != "`ptsort'" quietly sort `ptsort'
        if `hasgen' quietly gen byte `generate' = .
        return scalar N_added = 0
        if `__timing' _ctsfill_timing, start(`__ct_start') route(none)
        exit
    }

    local rc 0
    if "`route'" != "tsfill" {
        _ctools_load
        capture program ctools_plugin, plugin using("`__ctools_plugin'")
        if _rc != 0 & _rc != 110 exit 601
        local ttype : type `timevar'
        local ttype = cond("`ttype'" == "byte", 1, cond("`ttype'" == "int", 2, ///
            cond("`ttype'" == "long", 3, cond("`ttype'" == "float", 4, 5))))
        local hasp = "`panel'" != ""
        local threadopt
        if `threads' local threadopt threads(`threads')
        * The staged route copies every variable through the plugin, which
        * wins on long data; on wide, short data Stata's own sort (the medium
        * route) is faster. With sorted or shuffled input the
        * two break even near 3,000 observations per variable (6 variables:
        * 18,000; 50: 180,000; 150: 450,000-900,000), and 20,000 observations
        * of 3,000 variables take 0.03 s on the medium route against 0.28 s.
        * (CTOOLS_ctsfill_route stage forces the stage: validation hook.)
        local stage = "`route'" == "stage" | ("`route'" != "medium" & `N0' >= 3000 * c(k))
        local esample : e(functions)
        if `: list posof "sample" in esample' local stage 0
        local staged 0
        local held 0
        * Break is held from here: on the staged route the plugin has the only
        * copy of the observations until it has written them back.
        nobreak {
            if `__timing' quietly _ctools_clock __ct_plan0
            capture noisily plugin call ctools_plugin `panel' `timevar', ///
                "ctsfill `threadopt' plan ppos=`hasp' tpos=`=1 + `hasp'' ttype=`ttype' full=`isfull' delta=`delta' stage=`stage' verbose=`__timing'"
            local rc = _rc
            if `__timing' quietly _ctools_clock __ct_plan1
            if !`rc' {
                local route "`ctsfill_route'"
                local nadd `ctsfill_nadd'
                local nout `ctsfill_nout'
                local ngroups `ctsfill_groups'
                if !inlist("`route'", "error_full", "error_repeated", "toomany", "tsfill", ///
                    "sort", "add") {
                    di as error "ctsfill: the plugin did not return a plan"
                    local rc 198
                }
            }
            if !`rc' & "`route'" == "add" & `stage' {
                * the stage holds each value at its storage width
                if `__timing' quietly _ctools_clock __ct_stage0
                unab __all : _all
                local __ctsfill_types
                foreach v of local __all {
                    local __ctsfill_types `__ctsfill_types' `: type `v''
                }
                local tpos : list posof "`timevar'" in __all
                local ppos 0
                if `hasp' local ppos : list posof "`panel'" in __all
                capture noisily plugin call ctools_plugin `__all', ///
                    "ctsfill `threadopt' write stage=1 tpos=`tpos' ppos=`ppos' verbose=`__timing'"
                local rc = _rc
                if !`rc' local staged = "`ctsfill_staged'" == "1"
                if `__timing' quietly _ctools_clock __ct_stage1
            }
            if !`rc' & "`route'" == "add" & !`staged' {
                * strL data, wide data, or no memory for a stage: the added
                * observations go at the end, and Stata sorts
                local route medium
                if `hasgen' quietly gen byte `generate' = 0
                capture noisily quietly set obs `nout'
                local rc = _rc
                if !`rc' {
                    if `__timing' quietly _ctools_clock __ct_mid
                    local gpos 0
                    if `hasgen' local gpos = 2 + `hasp'
                    capture noisily plugin call ctools_plugin `panel' `timevar' `generate', ///
                        "ctsfill `threadopt' fill ppos=`hasp' tpos=`=1 + `hasp'' gpos=`gpos' verbose=`__timing'"
                    local rc = _rc
                    if !`rc' {
                        if `__timing' quietly _ctools_clock __ct_write
                        quietly sort `ptsort'
                    }
                }
                if `rc' & _N > `N0' quietly drop in `=`N0' + 1'/l
                if `rc' & `hasgen' capture drop `generate'
            }
            else if !`rc' & "`route'" == "add" {
                local route fast
                local nice = c(niceness)
                local grown 0
                local dropped 0
                capture noisily {
                    * niceness 0 keeps the memory of the dropped observations
                    * for set obs
                    set niceness 0
                    * grow first: running out of memory here changes nothing
                    quietly set obs `nout'
                    local grown 1
                    * (CTOOLS_ctsfill_fault: validation hook, failures at each
                    * step)
                    if "$CTOOLS_ctsfill_fault" == "grow" error 909
                    quietly drop in 1/l
                    local dropped 1
                    if "$CTOOLS_ctsfill_fault" == "drop" error 1
                    if `hasgen' quietly gen byte `generate' = .
                    * the sort order, set on no observations, survives set obs
                    quietly sort `ptsort'
                    quietly set obs `nout'
                    if "$CTOOLS_ctsfill_fault" == "setobs" error 901
                    if `__timing' quietly _ctools_clock __ct_mid
                    local keep = inlist("$CTOOLS_ctsfill_fault", "write", "restore")
                    plugin call ctools_plugin `__all' `generate', ///
                        "ctsfill `threadopt' write gen=`hasgen' keep=`keep' verbose=`__timing'"
                    if "`ctsfill_wrc'" != "0" exit `ctsfill_wrc'
                    if `keep' error 1
                    if `__timing' quietly _ctools_clock __ct_write
                }
                local rc = _rc
                set niceness `nice'
                if `rc' & !`dropped' & _N > `N0' quietly drop in `=`N0' + 1'/l
                if `rc' & `dropped' {
                    * put the data back: the plugin still holds the
                    * observations
                    if `hasgen' capture drop `generate'
                    if _N quietly drop in 1/l
                    * the original sort order, set on no observations (or
                    * the one the sort above left removed)
                    if "`sorted0'" != "" quietly sort `sorted0'
                    else {
                        tempvar nosort
                        quietly gen byte `nosort' = .
                        quietly sort `nosort'
                        quietly drop `nosort'
                    }
                    if "$CTOOLS_ctsfill_fault" != "restore" capture quietly set obs `N0'
                    capture noisily plugin call ctools_plugin `__all', ///
                        "ctsfill `threadopt' write restore=1"
                    if _rc | "`ctsfill_wrc'" != "0" {
                        * Leave a tagged empty shell for a later retry. Never
                        * discard rows supplied by the user during recovery.
                        if _N quietly drop in 1/l
                        local held 1
                        tempname tag
                        local chars : char _dta[]
                        while `: list tag in chars' {
                            tempname tag
                        }
                        local frame
                        if c(stata_version) >= 16 local frame `c(frame)'
                        * A unique tempfile name serves as the operation ID.
                        * No file is written, including under memory pressure.
                        tempfile token
                        mata: st_global("_dta[`tag']", st_local("token"))
                        mata: st_global("CTOOLS_ctsfill_held_token", st_local("token"))
                        global CTOOLS_ctsfill_held_tag `tag'
                        global CTOOLS_ctsfill_held_frame `frame'
                        global CTOOLS_ctsfill_held_changed `changed0'
                        global CTOOLS_ctsfill_held_types `__ctsfill_types'
                        global CTOOLS_ctsfill_held_N `N0'
                        global CTOOLS_ctsfill_held_vars `__all'
                        global CTOOLS_ctsfill_held_sort `sorted0'
                        di as error "ctsfill: the original data could not be written back; ctsfill still holds them."
                        di as error "  Free memory if you can (other frames, max_memory), then type {cmd:ctsfill, restore}"
                        di as error "  before running any other ctools command, or reload the data from disk."
                    }
                }
            }
            * (a successful write has released the stage itself)
            if `rc' & !`held' capture plugin call ctools_plugin, "ctsfill clear"
        }
        if `rc' {
            if !`held' {
                if "`sorted0'" != "" quietly sort `sorted0', stable
                mata: st_updata(`changed0')
            }
            _ctsfill_drop
            exit `rc'
        }
    }

    if "`route'" == "error_full" | "`route'" == "error_repeated" {
        * tsfill sorts before it checks, so its errors leave the data sorted
        quietly sort `ptsort'
        if "`route'" == "error_full" {
            di as error "timevar (`timevar') may not contain missing values when option full is specified"
        }
        * (tsfill's two messages are the other way around)
        else if "`panel'" == "" di as error "repeated time values within panel"
        else di as error "repeated time values in sample"
        _ctsfill_drop
        exit 451
    }
    if "`route'" == "toomany" {
        di as error "ctsfill: filling the gaps would make more than 2,147,483,647 observations"
        di as error "  (more than the plugin interface can write; Stata/MP's tsfill may manage, given the memory)"
        _ctsfill_drop
        exit 901
    }
    if "`route'" == "tsfill" {
        * times off the delta grid: tsfill's own arithmetic
        if `__timing' quietly _ctools_clock __ct_mid
        if `hasgen' quietly gen byte `generate' = 0
        capture noisily tsfill, `full'
        if _rc {
            local rc = _rc
            if `hasgen' capture drop `generate'
            _ctsfill_drop
            exit `rc'
        }
        if `hasgen' quietly replace `generate' = 1 if `generate' >= .
        return scalar N_added = _N - `N0'
        if `__timing' _ctsfill_timing, start(`__ct_start') plan0(`__ct_plan0') ///
            plan1(`__ct_plan1') mid(`__ct_mid') route(tsfill)
        _ctsfill_drop
        exit
    }
    if "`route'" == "sort" {
        * nothing to add: tsfill only sorts, which leaves c(changed) alone;
        * data already sorted by panel and time need nothing at all
        if `__timing' quietly _ctools_clock __ct_mid
        if "`sorted0'" != "`ptsort'" quietly sort `ptsort'
        if `hasgen' quietly gen byte `generate' = 0
        return scalar N_added = 0
        if `__timing' _ctsfill_timing, start(`__ct_start') plan0(`__ct_plan0') ///
            plan1(`__ct_plan1') mid(`__ct_mid') route(sort) groups(`ngroups')
        _ctsfill_drop
        exit
    }
    return scalar N_added = `nadd'
    if `__timing' _ctsfill_timing, start(`__ct_start') plan0(`__ct_plan0') ///
        plan1(`__ct_plan1') stage0(`__ct_stage0') stage1(`__ct_stage1') ///
        mid(`__ct_mid') write(`__ct_write') route(`route') groups(`ngroups') added(`nadd')
    _ctsfill_drop
end

* ctsfill, restore: the data ctsfill still holds after a failed write
program define _ctsfill_recover
    version 14.1
    local N0 "$CTOOLS_ctsfill_held_N"
    local vars "$CTOOLS_ctsfill_held_vars"
    local sorted0 "$CTOOLS_ctsfill_held_sort"
    local held 0
    if "`N0'" != "" {
        capture plugin call ctools_plugin, "ctsfill write info=1"
        if !_rc & "`ctsfill_held'" == "`N0'" local held 1
    }
    if !`held' {
        foreach g in N vars sort types frame tag token changed {
            global CTOOLS_ctsfill_held_`g'
        }
        di as error "ctsfill holds no data to restore"
        exit 198
    }
    local frame
    if c(stata_version) >= 16 local frame `c(frame)'
    local tag "$CTOOLS_ctsfill_held_tag"
    local types "$CTOOLS_ctsfill_held_types"
    local ok = _N == 0 & "`frame'" == "$CTOOLS_ctsfill_held_frame" & "`tag'" != ""
    if `ok' mata: st_local("ok", strofreal(st_global("CTOOLS_ctsfill_held_token") != "" & ///
        st_global("_dta[" + st_local("tag") + "]") == st_global("CTOOLS_ctsfill_held_token")))
    if `ok' {
        capture unab all : _all
        if _rc local ok 0
        if !`: list all == vars' local ok 0
    }
    if `ok' {
        local current
        foreach v of local all {
            local current `current' `: type `v''
        }
        if !`: list current == types' local ok 0
    }
    if !`ok' {
        di as error "ctsfill: restore requires the original empty dataset, frame and variable types"
        exit 198
    }
    nobreak {
        if "`sorted0'" != "" quietly sort `sorted0'
        else if "`: sortedby'" != "" _ctools_unsort
        capture noisily quietly set obs `N0'
        local rc = _rc
        if !`rc' {
            capture noisily plugin call ctools_plugin `vars', "ctsfill write restore=1"
            local rc = _rc
            if !`rc' & "`ctsfill_wrc'" != "0" local rc `ctsfill_wrc'
        }
        if `rc' {
            if _N quietly drop in 1/l
        }
        else {
            char _dta[`tag']
            mata: st_updata($CTOOLS_ctsfill_held_changed)
        }
    }
    if `rc' {
        di as error "ctsfill: the data could not be written back yet; ctsfill still holds them"
        exit `rc'
    }
    foreach g in N vars sort types frame tag token changed {
        global CTOOLS_ctsfill_held_`g'
    }
    di as text "(ctsfill: the original data are back)"
end

* The plugin's timing and thread scalars
program define _ctsfill_drop
    version 14.1
    foreach s in time_load time_order time_plan time_stage time_write ///
        threads_max openmp_enabled {
        capture scalar drop _ctsfill_`s'
    }
end

* verbose: the timing breakdown (_ctools_timing). The C rows are the plugin's
* phases; the Stata rows are the rest of the wall clock. Display only.
program define _ctsfill_timing
    version 14.1
    syntax, start(real) route(string) [plan0(real -1) plan1(real -1) stage0(real -1) ///
        stage1(real -1) mid(real -1) write(real -1) groups(string) added(string)]
    quietly _ctools_clock now
    if "`route'" == "none" {
        _ctools_timing ctsfill, stata("Setup and sort" `=`now' - `start'') ///
            wall(`=`now' - `start'') info("Route" "no observations")
        exit
    }
    if "`route'" == "tsfill" & `plan0' < 0 {
        _ctools_timing ctsfill, stata("Setup" `=`mid' - `start'' ///
            "Stata's tsfill" `=`now' - `mid'') wall(`=`now' - `start'') ///
            info("Route" "tsfill")
        exit
    }
    local ctotal 0
    foreach s in load order plan stage write {
        local t_`s' 0
        capture local t_`s' = scalar(_ctsfill_time_`s')
        local ctotal = `ctotal' + `t_`s''
    }
    local threads
    local openmp
    capture local threads = scalar(_ctsfill_threads_max)
    capture local openmp = scalar(_ctsfill_openmp_enabled)
    local planc = `t_load' + `t_order' + `t_plan'
    * Stata's time inside the plugin calls, outside the plugin's phases
    local over = `plan1' - `plan0' - `planc'
    if `stage0' >= 0 local over = `over' + `stage1' - `stage0' - `t_stage'
    if `write' >= 0 local over = `over' + `write' - `mid' - `t_write'
    local crows `""Load panel and time" `t_load' "Order" `t_order' "Find gaps" `t_plan'"'
    if `stage0' >= 0 local crows `"`crows' "Copy data from Stata" `t_stage'"'
    if "`route'" == "fast" local crows `"`crows' "Write data to Stata" `t_write'"'
    if "`route'" == "medium" local crows `"`crows' "Write added rows" `t_write'"'
    local srows `""Pre-plugin setup" `=`plan0' - `start''"'
    local after = cond(`stage1' >= 0, `stage1', `plan1')
    if `stage0' >= 0 local srows `"`srows' "Storage types" `=`stage0' - `plan1''"'
    if "`route'" == "fast" {
        local srows `"`srows' "Empty and set obs" `=`mid' - `after''"'
        local srows `"`srows' "Plugin call overhead" `over'"'
        local srows `"`srows' "Post-plugin cleanup" `=`now' - `write''"'
    }
    else if "`route'" == "medium" {
        local srows `"`srows' "Set obs" `=`mid' - `after''"'
        local srows `"`srows' "Plugin call overhead" `over'"'
        local srows `"`srows' "Stata sort" `=`now' - `write''"'
    }
    else if "`route'" == "sort" {
        local srows `"`srows' "Plugin call overhead" `over'"'
        local srows `"`srows' "Stata sort" `=`now' - `mid''"'
    }
    else {
        local srows `"`srows' "Plugin call overhead" `over'"'
        local srows `"`srows' "Stata's tsfill" `=`now' - `mid''"'
    }
    local info `""Route" "`route'""'
    if "`groups'" != "" local info `"`info' "Panels" "`groups'""'
    if "`added'" != "" local info `"`info' "Observations added" "`added'""'
    _ctools_timing ctsfill, c(`crows') ctotal(`ctotal') stata(`srows') ///
        wall(`=`now' - `start'') info(`info') threads(`threads') openmp(`openmp')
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

* Clear a sort marker without changing values, order or the dirty flag.
program define _ctools_unsort
    version 14.1
    local marked : sortedby
    if "`marked'" == "" exit
    local changed = c(changed)
    local v : word 1 of `marked'
    local alias 0
    if c(stata_version) >= 18 mata: st_local("alias", strofreal(st_isalias(st_local("v"))))
    nobreak {
        if `alias' | !_N | "`: type `v''" == "strL" {
            * Aliases are read-only. A stable sort on a constant preserves
            * every position. Dropping its only key removes the marker.
            tempvar constant
            quietly generate byte `constant' = 0
            sort `constant', stable
            drop `constant'
        }
        else {
            * For writable, fixed-width keys avoid allocating a column.
            * Stata notices replace, while a plugin or Mata store is silent.
            tempname held
            capture confirm string variable `v'
            if _rc {
                mata: `held' = st_data(1, "`v'")
                quietly replace `v' = cond(`v' == 0, 1, 0) in 1
                mata: st_store(1, "`v'", `held')
            }
            else {
                mata: `held' = st_sdata(1, "`v'")
                quietly replace `v' = cond(`v' == "", "x", "") in 1
                mata: st_sstore(1, "`v'", `held')
            }
            mata: mata drop `held'
        }
        mata: st_updata(`changed')
    }
end
* ctools-helpers:end
