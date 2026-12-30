*! version 1.7.2 20261230 github.com/mdroste/stata-ctools
*! original: Stata's sort (built in)
*! original: see help csort for details

program define csort, rclass
    version 14.1
    _ctools_protect csort
    nobreak {
        capture noisily break version `=_caller()': _csort_run `macval(0)'
        local __ct_rc = _rc
        if `__ct_rc' capture _ctools_cleanup csort
        if "`__ct_saved'" != "" _ctools_protect restore `__ct_saved'
    }
    return add
    exit `__ct_rc'
end

program define _csort_run, rclass
    version 14.1
    * Only the explicit native-contract mode needs a return-results save.
    * The ordinary path retains csort's diagnostic r() results.
    if strpos(`"`0'"', "compat") {
        * Even an invalid key can replace r() during varlist expansion.
        tempname held
        _return hold `held'
        capture noisily {
            syntax varlist [in], [COMPAT(string) UNSTABLE STABLE *]
            if !inlist("`compat'", "", "sort") error 198
            if "`unstable'" != "" {
                if "`compat'" != "sort" | "`stable'" != "" error 198
                * Only native sort can replay Stata's sort-seed tie permutation.
                version `=_caller()': sort `varlist' `in', `options'
            }
            else if "`compat'" == "sort" csort `varlist' `in', `options'
        }
        local rc = _rc
        _return restore `held'
        if `rc' | "`compat'" == "sort" {
            return add
            exit `rc'
        }
    }
    * sort's in range and its stable option (csort is always stable, so
    * stable changes nothing)
    syntax varlist [in], [Verbose ALGorithm(string) STReam(integer 0) THReads(integer 0) NOSORTedby NOSTReam STABLE]
    if !inrange(`threads', 0, 256) | `stream' < 0 {
        di as error "threads() must be between 0 and 256 and stream() must be nonnegative"
        exit 198
    }

    * verbose: wall-clock stamps for the timing breakdown, from as early as
    * possible (to match rmsg)
    local __do_timing = ("`verbose'" != "")
    if `__do_timing' quietly _ctools_clock __ct_start

    * =========================================================================
    * UPFRONT VALIDATION - check all options before any data manipulation
    * =========================================================================

    * Count variables for the sort
    local nvars : word count `varlist'
    if (`nvars' == 0) {
        di as error "csort: no sort variables specified"
        exit 198
    }

    * Validate algorithm option early (before any data operations)
    * Default is "auto" which intelligently selects based on data characteristics
    local alg_code ""
    local alg_name "auto"
    if "`algorithm'" != "" {
        local algorithm = lower("`algorithm'")
        if "`algorithm'" == "lsd" | "`algorithm'" == "0" {
            local alg_code "alg=lsd"
            local alg_name "lsd"
        }
        else if "`algorithm'" == "msd" | "`algorithm'" == "1" {
            local alg_code "alg=msd"
            local alg_name "msd"
        }
        else if "`algorithm'" == "timsort" | "`algorithm'" == "tim" | "`algorithm'" == "2" {
            local alg_code "alg=timsort"
            local alg_name "timsort"
        }
        else if "`algorithm'" == "sample" | "`algorithm'" == "3" {
            local alg_code "alg=sample"
            local alg_name "sample"
        }
        else if "`algorithm'" == "counting" | "`algorithm'" == "count" | "`algorithm'" == "4" {
            local alg_code "alg=counting"
            local alg_name "counting"
        }
        else if "`algorithm'" == "merge" | "`algorithm'" == "5" {
            local alg_code "alg=merge"
            local alg_name "merge"
        }
        else if "`algorithm'" == "ips4o" | "`algorithm'" == "6" {
            local alg_code "alg=ips4o"
            local alg_name "ips4o"
        }
        else if "`algorithm'" == "auto" | "`algorithm'" == "7" {
            local alg_code "alg=auto"
            local alg_name "auto"
        }
        else {
            di as error "csort: invalid algorithm '`algorithm''"
            di as error "Valid options: auto (default), lsd, msd, timsort, sample, counting, merge, ips4o"
            exit 198
        }
    }

    * Every column moves, and the plugin cannot write strL values. A dataset
    * with a strL variable, key or not, is sorted by sort itself (stable, as
    * csort is); nosortedby then drops the marker sort sets.
    unab allvars : *
    local __esample : e(functions)
    local __esample : list posof "sample" in __esample
    local __has_strl = 0
    if `__esample' {
        * Stata keeps e(sample) in a hidden column. When variables were added
        * after the estimation, Mata's st_nvar() makes Stata move that column
        * behind them, which rewrites every observation (4 to 5 ms per million
        * at 80 bytes). So _csort_types waits until the column is held, below.
        foreach v of local allvars {
            if "`: type `v''" == "strL" {
                local __has_strl = 1
                continue, break
            }
        }
    }
    else mata: _csort_types()

    * With e(sample) set, the plugin path makes it a variable (below). With no
    * variable slot to spare, at c(maxvar), sort itself moves the hidden
    * e(sample) column instead.
    local __esfull = 0
    if `__esample' & c(k) >= c(maxvar) - 1 local __esfull = 1

    * =========================================================================
    * EARLY EXIT: check if data is already sorted by the requested variables
    * =========================================================================

    * Skip check if if/in specified (sortedby applies to full dataset only)
    if `"`if'"' == "" & `"`in'"' == "" {
        local __sortedby : sortedby
        if "`__sortedby'" == "`varlist'" {
            if "`nosortedby'" != "" _ctools_unsort
            if `__do_timing' _csort_timing `__ct_start' . . "already sorted"
            return scalar N = _N
            foreach __stat in time_load time_sort time_permute time_store time_stream ///
                time_cleanup time_total {
                return scalar `__stat' = 0
            }
            return scalar threads_max = .
            return scalar openmp_enabled = .
            return scalar stream = 0
            return local algorithm "`alg_name'"
            return local sortvars "`varlist'"
            return local cmd "csort"
            exit
        }
    }

    * sort varlist in range orders only the observations in the range and
    * leaves the others where they are; Stata's sort does it, stable as
    * csort is (sortedby is set only when the range is the whole dataset).
    if `"`in'"' != "" {
        if `__do_timing' quietly _ctools_clock __ct_sort
        sort `varlist' `in', stable
        if "`nosortedby'" != "" _ctools_unsort
        if `__do_timing' _csort_timing `__ct_start' `__ct_sort' . "sort (in range)"
        return scalar N = _N
        foreach __stat in time_load time_sort time_permute time_store time_stream ///
            time_cleanup time_total threads_max openmp_enabled {
            return scalar `__stat' = .
        }
        return scalar stream = 0
        return local algorithm "`alg_name'"
        return local sortvars "`varlist'"
        return local cmd "csort"
        exit
    }

    if `__has_strl' | `__esfull' | _N > 2147483647 {
        if `__do_timing' quietly _ctools_clock __ct_sort
        if "`nosortedby'" == "" | _N sort `varlist', stable
        if "`nosortedby'" != "" _ctools_unsort
        if `__do_timing' {
            local __mode = cond(_N > 2147483647, "sort (observation limit)", ///
                cond(`__has_strl', "sort (strL variables)", "sort (no variable slot for e(sample))"))
            _csort_timing `__ct_start' `__ct_sort' . "`__mode'"
        }
        return scalar N = _N
        foreach __stat in time_load time_sort time_permute time_store time_stream ///
            time_cleanup time_total threads_max openmp_enabled {
            return scalar `__stat' = .
        }
        return scalar stream = 0
        return local algorithm "`alg_name'"
        return local sortvars "`varlist'"
        return local cmd "csort"
        exit
    }

    * =========================================================================
    * END UPFRONT VALIDATION
    * =========================================================================

    * Load the platform-appropriate ctools plugin if not already loaded
    _ctools_load
    * Stata scopes plugin registrations to the calling ado program.
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    capture confirm number 0

    * Sort moves the hidden e(sample) column with each observation, but the
    * plugin cannot reach it. When it is set, hold the estimates, which turns
    * the column into a variable the plugin reorders, and unhold them
    * afterwards (stored _est_* samples are ordinary variables and move
    * anyway). Without hold's copy option the column is not rewritten: at 10
    * million observations of 4 variables hold and unhold take 13 ms, with it
    * 75 (benchmarks/sorting.do csort_esample). restore brings the estimates
    * back should Break come before unhold.
    local __t_hold 0
    local __t_unhold 0
    if `__esample' {
        if `__do_timing' quietly _ctools_clock __ct_es0
        tempname __eshold
        tempvar __esvar
        _estimates hold `__eshold', restore varname(`__esvar')
        * (it keeps its place, which need not be the last)
        unab allvars : *
        mata: _csort_types()
        if `__do_timing' {
            quietly _ctools_clock __ct_es1
            local __t_hold = `__ct_es1' - `__ct_es0'
        }
    }

    * Find indices of sort variables within all variables (1-based). A
    * repeated key adds nothing to the order (sorting by x x is sorting by x),
    * so the plugin gets each key once; the final sort keeps varlist as typed.
    local sortkeys : list uniq varlist
    local var_indices ""
    foreach sortvar of local sortkeys {
        local idx : list posof "`sortvar'" in allvars
        local var_indices "`var_indices' `idx'"
    }

    * The string widths (__ctools_strw, from _csort_types) and the key
    * positions stay in locals, which the plugin reads: listed in the plugin
    * argument they exceed Stata's plugin-call argument length on wide data.
    local __csort_keys `var_indices'
    local var_indices "keyslocal"

    * Build stream option string
    * stream(#) enables streaming mode with # variables loaded at a time (1-16)
    local stream_code ""
    if `stream' > 0 {
        * Validate and constrain batch size
        local batch_size = `stream'
        if `batch_size' > 16 {
            local batch_size = 16
        }
        local stream_code "stream(`batch_size')"
    }

    * Build nostream option string (disables auto-streaming)
    local nostream_code ""
    if "`nostream'" != "" {
        local nostream_code "nostream"
    }

    * Build threads option string
    local threads_code ""
    if `threads' > 0 {
        local threads_code "threads(`threads')"
    }

    * The sort marker. Stata sets it only through sort, which passes over the
    * keys of every observation even when they are already in order: about
    * 7 ns an observation for one numeric key, 12 ns for string keys or ties
    * on the first key (StataNow 19.5, 1 to 10 million observations). Instead
    * the plugin can hold the sorted observations ("hold") while the dataset
    * is emptied, sorted at zero observations (which sets the marker) and
    * grown back with set obs (which keeps it), and then write them ("put").
    * Growing back refills every byte of every observation: at 10 million
    * observations about 1.2 ns each at 60 bytes, 2.6 at 250 and 4.8 at 500,
    * and more per observation at 1 million. So hold from 100,000
    * observations with a string key up to 1,024 bytes per observation, two
    * or more numeric keys up to 256 bytes, and one numeric key from 1 million
    * observations up to 128 bytes; with numeric keys up to 512 bytes from 5
    * million. benchmarks/sorting.do csort_hold_breakeven measures both costs.
    * Should set obs fail, the observations are lost: csort says so and
    * frees the held copy.
    local __hold ""
    if "`nosortedby'" == "" & _N >= 100000 {
        local __strkey 0
        foreach __v of local sortkeys {
            capture confirm string variable `__v'
            if !_rc local __strkey 1
        }
        local __nkeys : word count `sortkeys'
        if `__strkey' local __hold = c(width) <= 1024
        else if `__nkeys' > 1 local __hold = c(width) <= cond(_N >= 5000000, 512, 256)
        else local __hold = _N >= 1000000 & c(width) <= cond(_N >= 5000000, 512, 128)
        local __hold = cond(`__hold', "hold", "")
    }
    * Validation hook: replace the measured available memory (bytes) that
    * decides automatic streaming
    local __memavail ""
    if "$CTOOLS_csort_memavail" != "" local __memavail "memavail=$CTOOLS_csort_memavail"
    * no r() value, timing or stream flag of an earlier call may survive one
    * that saves fewer (an empty dataset returns before any is saved)
    _ctools_cleanup csort
    if `__do_timing' quietly _ctools_clock __ct_call

    * Call the C plugin with ALL variables (so it can sort the entire dataset).
    * _all is allvars; Stata looks up each name of a list, 0.4 ms for 500.
    * No copy of the data is kept. The plugin puts the original rows back when
    * its own store fails; Break waits until the sort marker and e(sample)
    * agree with the new order.
    nobreak {
        * Clear the old marker before moving rows. In particular an alias
        * key can require a scratch column, which may fail to allocate.
        if "`nosortedby'" != "" & "`__sortedby'" != "" _ctools_unsort
        capture noisily plugin call ctools_plugin _all `if' `in', "csort `threads_code' `__hold' `var_indices' `alg_code' `stream_code' `nostream_code' `__memavail'"
        local __rc = _rc
        if `__rc' {
            if "`nosortedby'" != "" & "`__sortedby'" != "" sort `__sortedby', stable
            if `__esample' _estimates unhold `__eshold'
            _ctools_cleanup csort
            exit `__rc'
        }

        if `__do_timing' quietly _ctools_clock __ct_called

        * Rows already in order, streaming mode and the column transport
        * write nothing to hold
        local __held 0
        if "`__hold'" != "" {
            capture local __held = scalar(_csort_held)
            if _rc local __held 0
        }

        * Set sort order in Stata (use stable to match csort's stable radix sort)
        * Skip if nosortedby option is specified
        if `__held' == 1 {
            local __marked : sortedby
            local __N = _N
            * drop and set obs mark the data changed, which sort does not:
            * the flag goes back once the observations are in place again
            local __changed = c(changed)
            * Stata may hand the memory of dropped observations back to the
            * system (after c(niceness)'s wait) and fetch it again for set
            * obs, which costs more than the sort saved: hold on to it.
            local __nice = c(niceness)
            set niceness 0
            quietly drop in 1/l
            sort `varlist', stable
            * (validation hook: set obs failing as it would without memory)
            if "$CTOOLS_csort_fault" == "setobs" local __rc 909
            else {
                capture quietly set obs `__N'
                local __rc = _rc
            }
            set niceness `__nice'
            if `__rc' {
                * The sorted observations exist only in the plugin, and there
                * is nowhere to write them: free them and say what happened
                capture plugin call ctools_plugin, "csort release"
                di as error "csort: after sorting, Stata could not make room for the `__N' observations again (error `__rc')."
                di as error "{p 7 7 2}To set the sort marker without a pass over the keys, csort empties the dataset while the plugin holds the sorted observations. They could not be written back and are released; the dataset in memory now has no observations. Reload the data; option {bf:nosortedby} sorts without emptying the dataset.{p_end}"
                if `__esample' capture _estimates unhold `__eshold'
                _ctools_cleanup csort
                exit `__rc'
            }
            if `__do_timing' quietly _ctools_clock __ct_marked
            capture noisily plugin call ctools_plugin _all, "csort `threads_code' put"
            local __rc = _rc
            if `__rc' {
                * The plugin wrote the observations back in their original
                * order, which the marker held before csort describes
                if "`__marked'" != "" sort `__marked', stable
                else _ctools_unsort
                if `__esample' _estimates unhold `__eshold'
                mata: st_updata(`__changed')
                _ctools_cleanup csort
                exit `__rc'
            }
        }
        else if "`nosortedby'" == "" {
            sort `varlist', stable
        }
        if `__esample' {
            if `__do_timing' quietly _ctools_clock __ct_es0
            _estimates unhold `__eshold'
            if `__do_timing' {
                quietly _ctools_clock __ct_es1
                local __t_unhold = `__ct_es1' - `__ct_es0'
            }
        }
        if `__held' == 1 mata: st_updata(`__changed')
    }

    * verbose: the timing breakdown, before r() is set
    if `__do_timing' {
        if `__held' != 1 local __ct_marked
        _csort_timing `__ct_start' `__ct_call' `__ct_called' "" "`__ct_marked'" ///
            `__esample' `__t_hold' `__t_unhold'
    }

    * =========================================================================
    * STORE RESULTS IN r()
    * =========================================================================

    * Get values from scalars set by C plugin
    capture local __time_load = scalar(_csort_time_load)
    if _rc != 0 local __time_load = .
    capture local __time_sort = scalar(_csort_time_sort)
    if _rc != 0 local __time_sort = .
    capture local __time_permute = scalar(_csort_time_permute)
    if _rc != 0 local __time_permute = .
    capture local __time_store = scalar(_csort_time_store)
    if _rc != 0 local __time_store = .
    capture local __time_stream = scalar(_csort_time_stream)
    if _rc != 0 local __time_stream = .
    capture local __time_cleanup = scalar(_csort_time_cleanup)
    if _rc != 0 local __time_cleanup = .
    capture local __time_total_c = scalar(_csort_time_total)
    if _rc != 0 local __time_total_c = .
    capture local __is_stream = scalar(_csort_stream)
    if _rc != 0 local __is_stream = 0
    capture local __threads_max = scalar(_csort_threads_max)
    if _rc != 0 local __threads_max = .
    capture local __openmp_enabled = scalar(_csort_openmp_enabled)
    if _rc != 0 local __openmp_enabled = .

    * Post r() results
    return scalar N = _N
    return scalar time_load = `__time_load'
    return scalar time_sort = `__time_sort'
    return scalar time_permute = `__time_permute'
    return scalar time_store = `__time_store'
    return scalar time_stream = `__time_stream'
    return scalar time_cleanup = `__time_cleanup'
    return scalar time_total = `__time_total_c'
    return scalar stream = `__is_stream'
    return scalar threads_max = `__threads_max'
    return scalar openmp_enabled = `__openmp_enabled'

    return local algorithm "`alg_name'"
    return local sortvars "`varlist'"
    return local cmd "csort"
    * the plugin's scalars are now in r() and need not stay (_csort_held, which
    * says which path ran, stays for the path tests)
    local __left : all scalars "_csort_*"
    local __keep _csort_held
    local __left : list __left - __keep
    if "`__left'" != "" capture scalar drop `__left'

end

* verbose: the timing breakdown (_ctools_timing). After the plugin, its phases
* (in streaming mode the steps of streaming the non-key variables under that
* row), then Stata's setup up to the call, the call beyond the plugin's own
* time and the final sort. When the data were already sorted, or sort did the
* work (mode), Stata's steps alone. marked: the stamp after the sort marker was
* set on zero observations (the observations were held, then put). esample:
* e(sample) was set; holding it took hold seconds of the setup and unholding it
* unhold seconds after the last plugin call, shown as a row of their own. Not
* rclass: csort sets r() after it.
program define _csort_timing
    version 14.1
    args start call called mode marked esample hold unhold
    quietly _ctools_clock now
    if "`mode'" != "" {
        if `call' >= . local stata `""Setup" `=`now' - `start''"'
        else local stata `""Setup" `=`call' - `start'' "Stata sort" `=`now' - `call''"'
        _ctools_timing csort, stata(`stata') info("Mode" "`mode'")
        exit
    }
    foreach t in load sort permute store stream cleanup total {
        local t_`t' 0
        capture confirm scalar _csort_time_`t'
        if !_rc local t_`t' = scalar(_csort_time_`t')
    }
    local stream 0
    capture confirm scalar _csort_stream
    if !_rc local stream = scalar(_csort_stream)
    local info
    if `stream' local info `""Mode" "streaming""'
    * the automatic streaming decision: the standard mode's copy against the
    * memory available
    capture confirm scalar _csort_mem_need
    if !_rc {
        local __need : di %9.2f scalar(_csort_mem_need) / 2^30
        local __avail = scalar(_csort_mem_avail)
        if `__avail' < . {
            local __avail : di %9.2f `__avail' / 2^30
            local info `"`info' "Standard-mode copy" "`=trim("`__need'")' GB of `=trim("`__avail'")' GB available""'
        }
        else local info `"`info' "Standard-mode copy" "`=trim("`__need'")' GB (available memory unknown)""'
    }
    if `stream' {
        local c `""Load key vars" `t_load' "Sort (compute order)" `t_sort' "Permute keys in C" `t_permute' "Store sorted keys" `t_store' "Stream non-key vars" `t_stream'"'
        local detail 1
        foreach t in time_build_inv time_scatter time_writeback time_strings n_numeric n_string {
            capture confirm scalar _csort_stream_`t'
            if _rc local detail 0
            else local s_`t' = scalar(_csort_stream_`t')
        }
        * (the steps of the stream plan, when it moved variables)
        if `detail' {
            if `s_n_numeric' + `s_n_string' == 0 local detail 0
        }
        if `detail' {
            local c `"`c' "  Build inv perm" `s_time_build_inv' "  Scatter (read+buf)" `s_time_scatter' "(`s_n_numeric' numeric vars)" "  Writeback to Stata" `s_time_writeback'"'
            if `s_n_string' > 0 local c `"`c' "  String vars" `s_time_strings' "(`s_n_string' string vars)""'
        }
    }
    else {
        local c `""Data load" `t_load'"'
        if `t_permute' > 0 local c `"`c' "Sort (compute order)" `t_sort' "Sort (apply permute)" `t_permute'"'
        else local c `"`c' "Sort" `t_sort'"'
        local c `"`c' "Data store" `t_store' "Memory cleanup" `t_cleanup'"'
    }
    local threads
    local openmp
    capture confirm scalar _csort_threads_max
    if !_rc {
        local threads = scalar(_csort_threads_max)
        local openmp = scalar(_csort_openmp_enabled)
    }
    local stata `""Pre-plugin parsing" `=`call' - `start' - `hold'' "'
    if `esample' local stata `"`stata' "Hold/restore e(sample)" `=`hold' + `unhold'' "'
    if "`marked'" == "" {
        local stata `"`stata' "Plugin call overhead" `=`called' - `call' - `t_total'' "Post-plugin sort" `=`now' - `called' - `unhold''"'
    }
    else {
        * two plugin calls (hold, put) around the marker steps
        local stata `"`stata' "Plugin call overhead" `=`called' - `call' + `now' - `marked' - `unhold' - `t_total'' "Sort marker (0 obs)" `=`marked' - `called''"'
    }
    _ctools_timing csort, c(`c') ctotal(`t_total') stata(`stata') ///
        wall(`=`now' - `start'') info(`info') threads(`threads') openmp(`openmp')
end

* Variable types, read in one pass: __has_strl is 1 when a variable is strL;
* otherwise __ctools_strw lists the width of each variable (0 when numeric), by
* which the plugin sizes its string buffers.
capture mata: mata drop _csort_types()
mata:
void _csort_types()
{
    real scalar j, k
    string scalar type
    string rowvector width

    k = st_nvar()
    width = J(1, k, "0")
    for (j = 1; j <= k; j++) {
        if (st_isstrvar(j)) {
            type = st_vartype(j)
            if (type == "strL") {
                st_local("__has_strl", "1")
                return
            }
            width[j] = substr(type, 4)
        }
    }
    st_local("__has_strl", "0")
    st_local("__ctools_strw", invtokens(width, ","))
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
