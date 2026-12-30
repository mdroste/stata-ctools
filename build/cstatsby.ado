*! version 1.7.2 20261230 github.com/mdroste/stata-ctools
*! C-accelerated statsby: collect a command's results for each group (ctools)
*! original: Stata's statsby (statsby.ado 3.7.2, April 9, 2024)
*! original: see help cstatsby for details

* statsby's prefix, steps and messages, with two faster ways to run the
* groups. Nothing here changes how statsby parses its arguments, names and
* labels the result variables, or posts its results.
*
*   fast      count, summarize, regress and mean in the forms the plugin computes
*             (src/cstatsby): every group in one pass, without running the
*             command. The command's first call on the whole sample, which
*             decides the result variables and the command's validity, is
*             checked by the plugin and left out. Groups the plugin cannot
*             vouch for (regress with too few observations, a collinear or
*             nearly collinear regressor, a perfect fit) run in Stata as in
*             the generic route, and so does the last group of regress, which
*             leaves e() as statsby leaves it.
*   generic   Stata validates the command and names the results. Plain ci
*             means with direct results needs just one row for this step.
*             The plugin computes grouped summaries for ci means and simple
*             arithmetic on summarize results. Otherwise it lists each
*             group's observations once for Mata or a Stata work frame.
*
* statsby itself runs with compat(statsby), before Stata 16 (no frames), for
* trace, noisily, subsets outside the fast route, no by() variables, a strL
* by() variable, a command that names variables with wildcards or _all (or
* none, where it would read statsby's own temporary variables), and data
* with more than 2,147,483,647 observations.
*
* Nothing changes the data in memory before the result dataset is complete
* (the command's own first call aside, as in statsby): the plugin's calls
* read the data and write only the variables cstatsby creates, and the
* result dataset is made in a frame that replaces the data at the end. On
* any failure the frames, Mata matrices, scalars and plugin state are
* dropped. (Validation hook: global CTOOLS_cstatsby_fault, one of plan, rows,
* store, groups or swap, fails the call with r(1) at that stage.)
*
* Plugin contract (src/cstatsby/cstatsby_impl.h): plan, rows, store.

program define cstatsby, properties(prefix)
    version 14.1
    _ctools_protect cstatsby
    nobreak {
        capture noisily break version `=_caller()': _cstatsby_run `macval(0)'
        local __ct_rc = _rc
        if "`__ct_saved'" != "" _ctools_protect restore `__ct_saved'
    }
    exit `__ct_rc'
end

program define _cstatsby_run, properties(prefix)
    version 14.1
    local version : di "version " string(_caller()) ", missing:"
    _ctools_cleanup cstatsby
    * (validation aid: with global CTOOLS_cstatsby_report set to 1, global
    * CTOOLS_cstatsby_route says which route ran: fast, generic or statsby)
    local report = "$CTOOLS_cstatsby_report" == "1"
    if `report' global CTOOLS_cstatsby_route

    * statsby's old syntax has no colon: statsby takes it, or its error
    capture _on_colon_parse `0'
    if c(rc) | `"`s(after)'"' == "" {
        if `report' global CTOOLS_cstatsby_route statsby
        di as text "(cstatsby: run by Stata's statsby)"
        `version' statsby `0'
        exit
    }
    local after `"`s(after)'"'
    local before `"`s(before)'"'

    * cstatsby's own options: threads() and compat()
    local 0 `"`before'"'
    capture syntax [anything(name=exp_list equalok)] [fw iw pw aw] [if] [in] ///
        [, THReads(string) COMPat(string) *]
    local ref_before `"`before'"'
    if !_rc {
        local ref_before `"`exp_list'"'
        if "`weight'" != "" local ref_before `"`ref_before' [`weight'`exp']"'
        local ref_before `"`ref_before' `if' `in'"'
        if `"`options'"' != "" local ref_before `"`ref_before', `options'"'
        if "`compat'" != "" {
            if "`compat'" != "statsby" {
                di as error "compat() must be compat(statsby)"
                exit 198
            }
            if `report' global CTOOLS_cstatsby_route statsby
            `version' statsby `ref_before' : `after'
            exit
        }
        if "`threads'" != "" {
            capture confirm integer number `threads'
            if _rc | !inrange(real("`threads'"), 0, 256) {
                di as error "threads() must be an integer between 0 and 256"
                exit 198
            }
        }
    }
    if c(stata_version) < 16 | _N > 2147483647 {
        if `report' global CTOOLS_cstatsby_route statsby
        di as text "(cstatsby: run by Stata's statsby)"
        `version' statsby `ref_before' : `after'
        exit
    }

    set prefix statsby
    quietly ssd query
    if (r(isSSD)) {
        di as err "{bf:statsby} not possible with summary statistic data"
        exit 111
    }
    local frame0 `c(frame)'
    * the held estimates live here, so that a failure can put e() back
    tempname hold
    local oldhold `"$CTOOLS_cstatsby_hold"'
    global CTOOLS_cstatsby_hold `hold'
    local __cstatsby_fake 0
    local __cstatsby_redirect 0
    local __cstatsby_route
    local __cstatsby_frames
    local __cstatsby_mata
    `version' capture noisily _cstatsby_impl `before' : `after'
    local rc = c(rc)
    global CTOOLS_cstatsby_hold `"`oldhold'"'
    if `rc' & "`__cstatsby_fake'" == "1" {
        capture estimates restore `hold'
        if _rc ereturn clear
    }
    if `rc' & "`c(frame)'" != "`frame0'" capture frame change `frame0'
    foreach f of local __cstatsby_frames {
        capture frame drop `f'
    }
    foreach m of local __cstatsby_mata {
        capture mata: mata drop `m'
    }
    if `rc' {
        capture _ctools_load
        if !_rc {
            capture program ctools_plugin, plugin using("`__ctools_plugin'")
            capture plugin call ctools_plugin, "cstatsby discard"
        }
    }
    _ctools_cleanup cstatsby
    if "`__cstatsby_redirect'" == "1" & !`rc' {
        if `report' global CTOOLS_cstatsby_route statsby
        di as text "(cstatsby: run by Stata's statsby)"
        `version' statsby `ref_before' : `after'
        exit
    }
    if `report' global CTOOLS_cstatsby_route `__cstatsby_route'
    exit `rc'
end

* statsby's StatsBy, with the groups run by the fast or the generic route
program define _cstatsby_impl, rclass
    version 16
    local version : di "version " string(_caller()) ", missing:"
    local vcaller `"`version'"'
    local timing 0
    quietly _ctools_clock __t0

    // <my_stuff> : <command>
    _on_colon_parse `0'
    local command `"`s(after)'"'
    local 0 `"`s(before)'"'
    syntax [anything(name=exp_list equalok)] [fw iw pw aw] [if] [in] ///
        [, FORCE Level(passthru) *]
    if "`weight'" != "" {
        local wgt [`weight'`exp']
    }
    `version' _prefix_command statsby `wgt' `if' `in' , `level': `command'
    if "`s(wtype)'" == "pweight" {
        di as err "{bf:`s(wtype)'}s are not supported by {bf:statsby}"
        exit 101
    }
    local version   `"`s(version)'"'
    local cmdname   `"`s(cmdname)'"'
    local cmdargs   `"`s(anything)'"'
    local wgt       `"`s(wgt)'"'
    local wtype     `"`s(wtype)'"'
    local wexp      `"`s(wexp)'"'
    local cmdif     `"`s(if)'"'
    local cmdin     `"`s(in)'"'
    local cmdopts   `"`s(options)'"'
    local rest      `"`s(rest)'"'
    local level     `"`s(level)'"'
    if "`level'" != "" {
        local cmdopts `"`cmdopts' level(`level')"'
    }
    local command   `"`s(command)'"'
    * the version statsby's PostGroups runs the whole-sample command under
    local pversion `"`vcaller'"'
    if `"`version'"' != "" local pversion : subinstr local version ":" ", missing:"
    local command1  `"`version' `cmdname' `cmdargs' `wgt'"'
    local command2  `"`cmdopts' `rest'"'
    local command2 : list retok command2

    local exclude permute simulate statsby
    if `:list cmdname in exclude' ///
     | ("`force'" == "" & bsubstr("`cmdname'",1,3) == "svy") {
        di as err "{bf:`cmdname'} is not supported by {bf:statsby}"
        exit 199
    }
    local 0 `", `options'"'
    syntax [, BY(string) BASEpop(string asis) Total Subsets CLEAR ///
        SAving(string asis) DOUBle FORCEDROP noLegend Verbose TRace ///
        THReads(integer 0) COMPat(string) * ]
    local timing = "`verbose'" != ""

    _get_dots_option, `options'
    local dots `"`s(dotsopt)'"'
    local nodots `"`s(nodots)'"'
    local noisily `"`s(noisily)'"'
    local options `"`s(options)'"'
    if `"`options'"' != "" _cstatsby_badopt, `options'

    if `"`saving'"' == "" {
        tempfile saving
        local filetmp "yes"
    }
    else {
        if `"`clear'"' != "" {
            di as err ///
"{bf:clear} and {bf:saving()} are mutually exclusive options"
            exit 198
        }
        _prefix_saving `saving'
        local saving `"`s(filename)'"'
        if "`double'" == "" {
            local double `"`s(double)'"'
        }
        local every `"`s(every)'"'
        local replace `"`s(replace)'"'
    }
    if c(changed) & ("`clear'" == "") & (`"`filetmp'"' == "yes" ) {
        error 4
    }

    if `"`by'"' != "" {
        _parse comma by missing : by
        unab by : `by'
    }
    if bsubstr("`missing'", 1, 1) == "," {
        local missing : subinstr local missing "," ""
        local missing `=trim(`"`missing'"')'
        local lkey = length(`"`missing'"')
        if `"`missing'"' != bsubstr("missing", 1, max(3,`lkey')) {
            di as error "option {bf:by()} incorrectly specified"
            exit 198
        }
    }

    * statsby runs what the routes do not cover
    local nby : word count `by'
    local redirect = "`trace'`noisily'" != "" | `nby' == 0 | `nby' > 64
    foreach v of local by {
        if "`: type `v''" == "strL" local redirect 1
    }
    * a command with no variables, wildcards or _all would read statsby's
    * temporary variables (count names none)
    if `"`cmdargs'"' == "" & "`cmdname'" != "count" local redirect 1
    if ustrregexm(`"`cmdargs'"', "(^|[^A-Za-z0-9_])(_all|[*?~]|_[*?]|__)") local redirect 1
    if !`redirect' & "`subsets'" != "" & `nby' > 16 local redirect 1
    * a command that reads observations by number (_n, _N, x[#]) sees
    * statsby's sorted dataset; time-series operators on tsset data reach
    * observations outside the group
    local cmdtext `"`cmdargs' `cmdopts' `rest' `wexp'"'
    if ustrregexm(`"`cmdtext'"', "(^|[^A-Za-z0-9_])_[nN]([^A-Za-z0-9_]|$)") local redirect 1
    mata: st_local("subscr", strofreal(_cstatsby_subscript(st_local("cmdtext"))))
    if `subscr' local redirect 1
    if "`: char _dta[_TStvar]'" != "" {
        if ustrregexm(`"`cmdtext'"', "(^|[^A-Za-z0-9_])[A-Za-z0-9]*[LFDSlfds][0-9]*[.(]") local redirect 1
    }

    _cstatsby_fastcmd `"`cmdname'"' `"`cmdargs'"' `"`cmdopts'"' `"`rest'"' ///
        `"`wtype'"' `"`wexp'"' `"`level'"' `"`by'"'
    if "`basepop'" != "" {
        local fkind none
        local fci
    }
    if !`redirect' & "`subsets'" != "" & "`fkind'" == "none" local redirect 1
    if `redirect' {
        c_local __cstatsby_redirect 1
        exit
    }

    local star = cond("`nodots'"=="nodots" | "`noisily'" != "", "*", "_dots")
    local threadopt
    if `threads' > 0 local threadopt threads(`threads')
    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    capture confirm number 0

    // the sample of the command's if and in, for the plugin
    tempvar touse
    local marker
    if `"`cmdif'`cmdin'"' != "" {
        _ctools_mark `touse' `macval(cmdif)' `cmdin'
        local marker `touse'
    }

    // set base sample
    if `"`basepop'"' != `""' {
        tempvar basepvar
        mark `basepvar' if `basepop'
        if (`"`cmdif'"' == `""')  local baseif `"if `basepvar'"'
        else                      local baseif `"`cmdif' `basepvar'"'
        local basecnd "& `basepvar'"
    }
    else {
        local baseif `"`cmdif'"'
    }

    // preliminary parse of <exp_list>
    _prefix_explist `exp_list', stub(_stat_)
    local eqlist    `"`s(eqlist)'"'
    local idlist    `"`s(idlist)'"'
    local explist   `"`s(explist)'"'
    local eexplist  `"`s(eexplist)'"'
    * an expression that reads a variable reads observation 1 of statsby's
    * sorted dataset: statsby runs those
    mata: st_local("readsdata", strofreal(_cstatsby_readsdata(st_local("explist"))))
    * The fast identifier scan recognizes ASCII. A Unicode variable may
    * reference the sorted dataset (including implicit observation one).
    if `readsdata' | strlen(`"`macval(explist)'"') != ustrlen(`"`macval(explist)'"') {
        c_local __cstatsby_redirect 1
        exit
    }

    // Save any existing estimation results (under the caller's name)
    local est_hold $CTOOLS_cstatsby_hold
    capture estimates store `est_hold'
    if (c(rc)) local est_hold

    local sortvars0 : sortedby

    * ---------------------------------------------------------------------
    * The fast route: the plugin computes every group
    * ---------------------------------------------------------------------
    local fast = "`fkind'" != "none"
    local fakepost 0
    tempname b
    * Scalars in the order Stata returns them. Use the same list for
    * default columns, named requests and arithmetic on r() results.
    local have
    if "`fkind'" == "count" local have N
    if "`fkind'" == "summarize" {
        if strpos("`fopts'", "meanonly") local have N sum_w sum mean min max
        else if strpos("`fopts'", "detail") {
            local have N sum_w mean Var sd skewness kurtosis sum min max p1 p5 p10 p25 p50 p75 p90 p95 p99
        }
        else local have N sum_w mean Var sd min max sum
    }
    local deflist = `"`exp_list'"' == ""
    local fixed = `deflist' & "`have'" != ""
    if `fixed' {
        * These names need no prefix parsing or equation expansion.
        local f_names `have'
        local f_k_eexp 0
        local K 0
        foreach nm of local have {
            local ++K
            local fx`K' r(`nm')
            local f_express `f_express' (r(`nm'))
            local cstatsby_items `cstatsby_items' r:`nm'
        }
    }
    else if `fast' {
        if `deflist' {
            _prefix_explist _b, stub(_stat_)
            local f_eqlist   `"`s(eqlist)'"'
            local f_idlist   `"`s(idlist)'"'
            local f_explist  `"`s(explist)'"'
            local f_eexplist `"`s(eexplist)'"'
        }
        else {
            local f_eqlist   `"`eqlist'"'
            local f_idlist   `"`idlist'"'
            local f_explist  `"`explist'"'
            local f_eexplist `"`eexplist'"'
        }
        * only expressions the plugin knows; e() with regress, r() with
        * count and summarize
        local fcons = !strpos("`fopts'", "nocons") & "`fkind'" == "regress"
        _cstatsby_known `fkind' `"`f_explist'"' `"`f_eexplist'"' `"`fregs'"' `fcons'
        if !`known' local fast 0
    }
    if `fast' & inlist("`fkind'", "regress", "mean") {
        * e(b) as regress (or mean) posts it on the whole sample, where the
        * plugin checks that every regressor is kept
        local fnames `fregs'
        if "`fkind'" == "regress" & !strpos("`fopts'", "nocons") local fnames `fnames' _cons
        _cstatsby_fakepost `fnames'
        local fakepost 1
        c_local __cstatsby_fake 1
    }
    if `fast' & !`fixed' {
        _prefix_expand `b' `f_explist', stub(_stat_) eexp(`f_eexplist') ///
            colna(`f_idlist') coleq(`f_eqlist')
        local K = `s(k_exp)' + `s(k_eexp)'
        local f_names `"`s(enames)' `s(names)'"'
        local f_express `"`s(explist)'"'
        local f_eexpress `"`s(eexplist)'"'
        local f_k_eexp `s(k_eexp)'
        forval i = 1/`K' {
            local fx`i' `"`s(exp`i')'"'
        }
        local cstatsby_items
        local regs `fregs'
        local nocons = strpos("`fopts'", "nocons") > 0
        forval i = 1/`K' {
            _cstatsby_item `fkind' `"`fx`i''"' `"`regs'"' `nocons' "`have'"
            if "`item'" == "" {
                local fast 0
                continue, break
            }
            local cstatsby_items `cstatsby_items' `item'
        }
    }
    if `fast' {
        local cstatsby_items : list retok cstatsby_items
        local ilen : length local cstatsby_items
        local wvopt none
        local wv
        if "`fwvar'" != "" {
            local wvopt `wtype'
            local wv `fwvar'
        }
        local nvar : word count `fvars'
        local popts `fopts'
        if "`missing'" != "" local popts `popts' missing
        if "`subsets'" != "" local popts `popts' subsets
        else if "`total'" != "" local popts `popts' total
        if "`marker'" != "" local popts `popts' marker
        if inlist("`fkind'", "regress", "mean") local popts `popts' lastrow
        if `timing' local popts `popts' verbose
        _ctools_strw `by' `fvars' `wv' `marker'
        if `timing' quietly _ctools_clock __t2
        plugin call ctools_plugin `by' `fvars' `wv' `marker', ///
            "cstatsby `threadopt' plan nby=`nby' nvar=`nvar' kind=`fkind' wtype=`wvopt' nitems=`K' ilen=`ilen' `popts'"
        if `timing' quietly _ctools_clock __t3
        if "$CTOOLS_cstatsby_fault" == "plan" error 1
        if scalar(__cstatsby_ok) != 1 local fast 0
        if `deflist' & "`fkind'" == "summarize" & scalar(__cstatsby_nfull) == 0 local fast 0
        if inlist("`fkind'", "regress", "mean") & scalar(__cstatsby_nrows) == 0 local fast 0
        if !`fast' {
            capture plugin call ctools_plugin, "cstatsby discard"
            if "`subsets'" != "" {
                c_local __cstatsby_redirect 1
                if `fakepost' & "`est_hold'" != "" quietly estimates restore `est_hold'
                exit
            }
        }
    }
    else if "`subsets'" != "" {
        c_local __cstatsby_redirect 1
        if `fakepost' & "`est_hold'" != "" quietly estimates restore `est_hold'
        exit
    }

    _prefix_note `cmdname', `nodots'

    if `fast' {
        local route fast
        c_local __cstatsby_route fast
        local k_eexp `f_k_eexp'
        local names `"`f_names'"'
        local express `"`f_express'"'
        local eexpress `"`f_eexpress'"'
        forval i = 1/`K' {
            local exp`i' `"`fx`i''"'
        }
        local inable inable
        local ifable ifable
        if ("`forcedrop'" != "") {
            local inable
            local ifable
        }
        * statsby keeps the held estimates of a command that is not an
        * estimation command; regress's results replace them (the held
        * ones are dropped at the end)
        if !`fakepost' & `:length local est_hold' {
            quietly estimates restore `est_hold'
        }
    }
    else {
        local route generic
        c_local __cstatsby_route generic
        c_local __cstatsby_fake 0
        if `fakepost' & "`est_hold'" != "" quietly estimates restore `est_hold'
        * Only the whole-sample retry of a qualified command needs statsby's
        * stouse (1 for grouped rows, missing otherwise). The plugin handles
        * missing keys when it forms groups.
        if `"`basepop'`cmdin'`cmdif'"' != "" {
            tempvar stouse
            _ctools_mark `stouse' `macval(cmdif)' `cmdin'
            if "`missing'" == "" & "`by'" != "" markout `stouse' `by', strok
            quietly replace `stouse' = . if `stouse' == 0
        }

        // run the command using the entire dataset
        _prefix_clear, e r
        if (`"`cmdopts'"' != "") local comma ","
        local inable inable
        local ifable ifable
        if `"`cmdin'"' == "" {
            local commandin `"`command1' `baseif' in 1/l`comma'`command2'"'
            * Plain ci means always returns the same six scalars, even
            * with no usable observations. For names and direct r() items
            * validate on one row. No estimate from this call is posted.
            local checked 0
            if "`fci'" != "" & `"`cmdif'`wgt'`total'"' == "" & _N {
                _cstatsby_known summarize `"`explist'"' `"`eexplist'"' "" 0
                if `known' {
                    tempname probe
                    frame put `fvars' in 1/1, into(`probe')
                    c_local __cstatsby_frames `probe'
                    capture frame `probe': `commandin'
                    local rc = _rc
                    frame drop `probe'
                    c_local __cstatsby_frames
                    if `rc' == 1 error 1
                    local checked = !`rc'
                }
            }
            if !`checked' capture `noisily' `commandin'
            if c(rc) {
                if `:length local est_hold' {
                    quietly estimates restore `est_hold'
                }
                capture `noisily' `commandin'
            }
            if c(rc) local inable
        }
        if "`inable'" == "" | `"`cmdin'"' != "" {
            if (`"`baseif'"' == `""')  local baseif "if 1"
            local commandif `"`command1' `cmdin' `baseif'`comma'`command2'"'
            capture `noisily' `commandif'
            if c(rc) {
                if `:length local est_hold' {
                    quietly estimates restore `est_hold'
                }
                capture `noisily' `commandif'
            }
        }
        if c(rc) {
            // neither ifable nor inable, or not ifable and has cmdin
            if `"`basepop'`cmdin'`cmdif'"' != `""' {
                preserve
                keep if `stouse' `basecnd'
            }
            local commandnor `"`command1' `comma'`command2'"'
            capture `noisily' `version' `commandnor'
            if c(rc) {
                if `:length local est_hold' {
                    quietly estimates restore `est_hold'
                }
                capture noisily quietly `noisily' `commandnor'
            }
            if (`"`basepop'`cmdin'`cmdif'"' != `""') restore
            local ifable
        }
        local rc = c(rc)
        // error occurred while running on entire dataset
        if `rc' {
            _prefix_run_error `rc' statsby `cmdname'
        }

        if ("`forcedrop'" != "") {
            local inable
            local ifable
        }

        // determine default <exp_list>, or generate an error message
        if `"`exp_list'"' == "" {
            _prefix_explist, stub(_stat_) default
            local eqlist    `"`s(eqlist)'"'
            local idlist    `"`s(idlist)'"'
            local explist   `"`s(explist)'"'
            local eexplist  `"`s(eexplist)'"'
        }
        _prefix_expand `b' `explist',     ///
            stub(_stat_)                    ///
            eexp(`eexplist')                ///
            colna(`idlist')                 ///
            coleq(`eqlist')                 ///
            // blank
        local k_eexp    `s(k_eexp)'
        local K = `s(k_exp)' + `s(k_eexp)'
        local names     `"`s(enames)' `s(names)'"'
        local express   `"`s(explist)'"'
        local eexpress  `"`s(eexplist)'"'
        forval i = 1/`K' {
            local exp`i' `"`s(exp`i')'"'
        }

        // restore held estimates, if command was not an estimation command
        if `:length local est_hold' {
           if `"`:e(scalars)'`:e(macros)'`:e(matrices)'`:e(functions)'"'==`""' {
                quietly estimates restore `est_hold'
           }
           else {
                estimates drop `est_hold'
                local est_hold
           }
        }
    }

    local legnames  `"`names'"'
    forval i = 1/`k_eexp' {
        gettoken ename legnames : legnames
        local elegnames `elegnames' `ename'
    }
    local legopts   command(`command')      ///
                    enames(`elegnames)')    ///
                    names(`legnames)')      ///
                    express(`express')      ///
                    `noisily' `verbose'
    forvalues i = 1/`K' {
        local exps `exps' (`exp`i'')
    }

    // display header
    if "`legend'" == "" {
        _prefix_legend statsby, `legopts'
        if `"`by'"' == "" {
            di as txt %`s(col1)'s "By" `": <none>"'
        }
        else    di as txt %`s(col1)'s "By" ": " as res `"`by'"'
    }

    local postby
    local bytypes
    foreach byvar of local by {
        local byvartype : type `byvar'
        local postby `postby' `byvartype' `byvar'
        local bytypes `bytypes' `byvartype'
    }
    local badnames : list names & postby
    if `"`badnames'"' != "" {
        gettoken badname : badnames
        di as err "{bf:`badname'} already defined"
        exit 198
    }
    * statsby's checks of the names and the file: it posts to this file
    tempname postname
    postfile `postname' `postby' `names' using `"`saving'"', `double' ///
        `replace' `every'

    di

    if "`subsets'" != "subsets" {
        if "`nodots'" == "" | "`noisily'" != "" {
            _dots 0, title("Statsby groups:") nodots
        }
    }
    else {
        if "`nodots'" == "" | "`noisily'" != "" {
            _dots 0, title("Statsby subsets:") nodots
        }
    }
    local dotevery 1
    if `"`dots'"' != "" {
        local dotevery = real(substr(`"`dots'"', 6, strlen(`"`dots'"') - 6))
    }
    local showdots = "`star'" == "_dots"
    if `timing' quietly _ctools_clock __t4

    * ---------------------------------------------------------------------
    * The total row: the command on the whole dataset. statsby posts it
    * with missing by() values, which fails with a string by() variable,
    * and when the command fails, with the values of observation 1.
    * ---------------------------------------------------------------------
    local restype = cond("`double'" != "", "double", "float")
    tempname tot
    local total_done 0
    local total_failed 0
    if "`total'" != "" & "`subsets'" == "" {
        local misby
        local pby
        foreach v of local by {
            local misby `misby' (.)
            local pby `pby' (`v'[1])
        }
        local misexps
        local pexps
        forval i = 1/`K' {
            tempname x`i'
            scalar `x`i'' = .
            local misexps `misexps' (.)
            local pexps `pexps' (`x`i'')
        }
        if "`route'" == "generic" {
            capture `pversion' `command'
            if (c(rc) == 1) error 1
            if c(rc) {
                local total_failed 1
                post `postname' `pby' `misexps'
            }
            else {
                forval i = 1/`K' {
                    capture scalar `x`i'' = `exp`i''
                    if (c(rc) == 1) error 1
                    if c(rc) scalar `x`i'' = .
                }
                post `postname' `misby' `pexps'
            }
            mata: `tot' = J(1, `K', .)
            c_local __cstatsby_mata `tot'
            forval i = 1/`K' {
                mata: `tot'[`i'] = st_numscalar("`x`i''")
            }
            local total_done 1
        }
        else post `postname' `misby' `misexps'
    }
    postclose `postname'

    * ---------------------------------------------------------------------
    * The groups
    * ---------------------------------------------------------------------
    local batch 0
    if "`route'" == "generic" {
        local popts
        if "`missing'" != "" local popts missing
        if "`total'" != "" local popts `popts' total
        if "`marker'" != "" local popts `popts' marker
        if `timing' local popts `popts' verbose
        * The first call has established the syntax and result list. For
        * expressions of summary statistics, collect their inputs as doubles
        * and evaluate each expression once over the result rows. ci means
        * also runs on the last group to leave its legacy S_# globals.
        if "`fci'" != "" | "`fkind'" == "summarize" {
            if "`fci'" != "" local have N mean se lb ub level
            local pattern : subinstr local have " " "|", all
            local batch 1
            local inputs
            if "`fci'" != "" local inputs N mean Var
            forvalues i = 1/`K' {
                local calc`i' `"`exp`i''"'
                if !ustrregexm(`"`macval(calc`i')'"', "^(r[(](`pattern')[)]|sqrt[(]|abs[(]|ln[(]|[0-9. ()+*/^-])+$") {
                    local batch 0
                    continue, break
                }
                if "`fci'" == "" {
                    foreach v of local have {
                        if strpos("`calc`i''", "r(`v')") local inputs : list inputs | v
                    }
                }
            }
            if "`inputs'" == "" local batch 0
        }
        local planvars
        local plan nvar=0 kind=none wtype=none nitems=`K'
        if `batch' {
            local cstatsby_items
            local batchvars
            foreach v of local inputs {
                tempvar col_`v'
                local batchvars `batchvars' `col_`v''
                local cstatsby_items `cstatsby_items' r:`v'
            }
            local terms `inputs'
            if "`fci'" != "" {
                tempvar col_se margin
                local col_lb (`col_mean'-`margin')
                local col_ub (`col_mean'+`margin')
                local col_level `fci'
                local terms `have'
                local popts `popts' lastrow
            }
            forvalues i = 1/`K' {
                foreach v of local terms {
                    local calc`i' : subinstr local calc`i' "r(`v')" "(`col_`v'')", all
                }
            }
            local planvars `fvars' `fwvar'
            local wt none
            if "`fwvar'" != "" local wt `wtype'
            local nitems : word count `inputs'
            local ilen : length local cstatsby_items
            local plan nvar=1 kind=summarize wtype=`wt' nitems=`nitems' ilen=`ilen' `fopts'
        }
        _ctools_strw `by' `planvars' `marker'
        local sortvars0 : sortedby
        if `timing' quietly _ctools_clock __t2
        plugin call ctools_plugin `by' `planvars' `marker', ///
            "cstatsby `threadopt' plan nby=`nby' `plan' `popts'"
        if `batch' & scalar(__cstatsby_ok) != 1 {
            local batch 0
            _ctools_strw `by' `marker'
            plugin call ctools_plugin `by' `marker', ///
                "cstatsby `threadopt' plan nby=`nby' nvar=0 kind=none wtype=none nitems=`K' `popts'"
        }
        if `timing' quietly _ctools_clock __t3
        if "$CTOOLS_cstatsby_fault" == "plan" error 1
    }
    local nrows = scalar(__cstatsby_nrows)
    local ngroups = scalar(__cstatsby_ngroups)
    local nstata = scalar(__cstatsby_nstata)
    local lasttotal = scalar(__cstatsby_lasttotal)
    local nobs_marked = scalar(__cstatsby_nobs)
    foreach t in load group stats plan {
        local ct_`t' = scalar(__cstatsby_time_`t')
    }
    * statsby selects the groups of a command that does not take in (and
    * with forcedrop) by numbering them, which fails when there are none:
    * without observations its numbering variable is never made (r(111),
    * naming its temporary variable), otherwise its loop over no groups is
    * invalid (r(198))
    if `ngroups' == 0 & "`subsets'" == "" & "`inable'" == "" {
        capture plugin call ctools_plugin, "cstatsby discard"
        if _N == 0 {
            tempvar group
            di as err "variable `group' not found"
            exit 111
        }
        di as err "invalid syntax"
        exit 198
    }

    * the observations of the groups Stata runs, in a frame of their own
    tempname rowsf
    local sobs __cstatsby_obs
    local sstart __cstatsby_start
    local srow __cstatsby_row
    if `nstata' {
        local L = max(scalar(__cstatsby_nsobs), `nstata' + 1)
        frame create `rowsf'
        c_local __cstatsby_frames `rowsf'
        frame `rowsf' {
            quietly set obs `L'
            mata: (void) st_addvar(("double", "double", "double"), ///
                (st_local("sobs"), st_local("sstart"), st_local("srow")), 1)
            plugin call ctools_plugin `sobs' `sstart' `srow', "cstatsby `threadopt' rows"
        }
        if "$CTOOLS_cstatsby_fault" == "rows" error 1
    }

    * the result dataset, in a frame of its own: the by() variables, the
    * results and their status, as the plugin writes them
    tempname rframe work rows
    local statvar __cstatsby_status
    while `: list statvar in names' | `: list statvar in by' {
        local statvar _`statvar'
    }
    frame create `rframe'
    c_local __cstatsby_frames `rframe' `rowsf'
    frame `rframe' {
        if `nrows' quietly set obs `nrows'
        if `nby' mata: (void) st_addvar(tokens(st_local("bytypes")), tokens(st_local("by")), 1)
        local restypes
        forval i = 1/`K' {
            local restypes `restypes' `restype'
        }
        mata: (void) st_addvar(tokens(st_local("restypes")), tokens(st_local("names")), 1)
        mata: (void) st_addvar("double", st_local("statvar"), 1)
        local storevars `names'
        if `batch' {
            local storevars `batchvars'
            mata: (void) st_addvar("double", tokens(st_local("batchvars")), 1)
        }
        _ctools_strw `by' `storevars' `statvar'
        plugin call ctools_plugin `by' `storevars' `statvar', "cstatsby `threadopt' store"
        if `batch' {
            if "`fci'" != "" {
                quietly generate double `col_se' = sqrt(`col_Var'/`col_N')
                * ci runs under version 6, where invt() is two-tailed, and
                * keeps the critical value in a local, as %18.0g text. Do the
                * same so that the limits agree with ci to the last bit.
                quietly version 6: generate double `margin' = ///
                    real(string(invt(`col_N'-1,`fci'/100),"%18.0g"))*`col_se'
            }
            forvalues i = 1/`K' {
                local name : word `i' of `names'
                quietly replace `name' = `calc`i''
            }
            drop `batchvars' `col_se' `margin'
        }
    }
    local ct_store = scalar(__cstatsby_time_store)
    if `total_done' {
        frame `rframe': mata: st_store(1, tokens(st_local("names")), `tot')
        mata: mata drop `tot'
        c_local __cstatsby_mata
        if `total_failed' {
            mata: _cstatsby_byrow1("`rframe'", tokens(st_local("by")))
        }
    }
    if `timing' quietly _ctools_clock __t5
    if "$CTOOLS_cstatsby_fault" == "store" error 1

    * regress: the whole sample, when it is the last row regress succeeds
    * on, leaves e() (it comes first, before every group)
    if "`route'" == "fast" & inlist("`fkind'", "regress", "mean") & `lasttotal' {
        capture `pversion' `command'
        if (c(rc) == 1) error 1
    }

    * the groups Stata runs, each in the work frame
    local loopgroups 0
    if `nstata' {
        unab allv : _all
        local mine `touse' `basepvar' `stouse'
        local uvars : list allv - mine
        local scal
        forval i = 1/`K' {
            tempname s`i'
            local scal `scal' `s`i''
        }
        local progressive = "`route'" == "generic" & !`batch' & `showdots'
        mata: _cstatsby_cmd = st_local("command1") + " " + st_local("command2")
        if `"`command2'"' != "" {
            mata: _cstatsby_cmd = st_local("command1") + ", " + st_local("command2")
        }
        mata: _cstatsby_exps = J(1, `K', "")
        forval i = 1/`K' {
            mata: _cstatsby_exps[`i'] = st_local("exp`i'")
        }
        * The sort order statsby runs a group's command in. With tsset data and
        * a command that takes in, its tsset sorts by panel and time; for a
        * command without in it sorts back to the order of the data. Otherwise
        * its groups carry no sort order a command could use.
        local worksort
        if "`route'" == "generic" {
            local tskeys `: char _dta[_TSpanel]' `: char _dta[_TStvar]'
            if "`inable'" == "" local worksort `sortvars0'
            else if "`: char _dta[_TStvar]'" != "" {
                capture confirm numeric variable `tskeys', exact
                if !_rc local worksort `tskeys'
                * data already in that order keep their longer sort list
                if !_rc & strpos("`sortvars0' ", "`tskeys' ") == 1 local worksort `sortvars0'
            }
        }
        * Only copy columns the group command reads. The prefix has already
        * applied if/in, and expressions are evaluated in the main frame.
        * Keep the complete frame for user programs and unrestricted syntax.
        local needed
        if "`route'" == "fast" | `batch' {
            local needed `fvars' `fwvar'
        }
        else if `"`rest'"' == "" {
            _cstatsby_inputs "`cmdname'" `"`cmdargs'"' `"`cmdopts'"' `"`wexp'"'
        }
        if "`needed'" != "" {
            local needed `needed' `worksort'
            local unknown : list needed - uvars
            if "`unknown'" == "" local uvars : list uvars & needed
        }
        * Use the generic command's own first call and result names. Only
        * the indicated scalar results can be read directly from a group
        * matrix, or from the built-in regression before regress posts its
        * additional estimates. The final fit always uses the full command.
        local matrixvars
        local slots
        local regcmd
        if "`route'" == "generic" & `"`basepop'`rest'"' == "" & `nstata' > 1 {
            if "`cmdname'" == "mean" & "`wtype'" == "aweight" & "`fvars'" != "" {
                local matrixvars `fvars' `fwvar'
                local p : word count `fvars'
                forvalues i = 1/`K' {
                    _cstatsby_item mean `"`exp`i''"' "`fvars'" 0 ""
                    if "`item'" == "" {
                        local matrixvars
                        continue, break
                    }
                    if "`item'" == "e:N" local j = 2*`p' + 1
                    else if "`item'" == "e:df_r" local j = 2*`p' + 2
                    else {
                        gettoken which index : item, parse(":")
                        local j = 1 + real(substr("`index'", 2, .)) + ("`which'" == "se")*`p'
                    }
                    local slots `slots' `j'
                }
            }
            else if "`cmdname'" == "correlate" & `"`wgt'`cmdopts'"' == "" & "`unknown'" == "" & ///
                `: word count `cmdargs'' == 2 & ustrregexm(`"`cmdargs'"', "^[A-Za-z0-9_ ]+$") {
                local matrixvars `cmdargs'
                forvalues i = 1/`K' {
                    if !inlist(`"`exp`i''"', "r(rho)", "r(N)") {
                        local matrixvars
                        continue, break
                    }
                    local slots `slots' `=cond("`exp`i''"=="r(rho)", 1, 2)'
                }
            }
            else if "`cmdname'" == "regress" & "`needed'" != "" & ///
                inlist(strtrim(`"`cmdopts'"'), "vce(robust)", "robust") {
                local regcmd `"`version' _regress `cmdargs' `wgt', robust noheader notable"'
                forvalues i = 1/`K' {
                    if !ustrregexm(`"`exp`i''"', "^(_(b|se)\[[A-Za-z0-9_]+\]|e[(](N|df_m|df_r|r2|rss|rmse)[)])$") {
                        local regcmd
                        continue, break
                    }
                }
            }
        }
        frame put `uvars' in 1/1, into(`work')
        c_local __cstatsby_frames `rframe' `rowsf' `work'
        * with saving() the data stay, and e(sample) of the last group's
        * results is marked in them (in a work frame it goes with the frame)
        local esvar
        if `"`filetmp'"' == "" & (`fakepost' | `:length local est_hold' == 0) {
            tempvar esvar
        }
        mata: st_local("guard", strofreal(_cstatsby_loop("`c(frame)'", "`work'", ///
            "`rframe'", tokens(st_local("uvars")), _cstatsby_cmd, _cstatsby_exps, ///
            tokens(st_local("scal")), tokens(st_local("names")), st_local("statvar"), ///
            "`rowsf'", st_local("sobs"), st_local("sstart"), st_local("srow"), `nstata', ///
            `progressive', `dotevery', st_local("worksort"), st_local("esvar"))))
        capture mata: mata drop _cstatsby_cmd _cstatsby_exps
        frame drop `work'
        frame drop `rowsf'
        c_local __cstatsby_frames `rframe'
        if `guard' < 0 {
            di as error "cstatsby: {bf:`cmdname'} changed the observations or variables of a group;"
            di as error "  run it with option {bf:compat(statsby)}"
            exit 459
        }
    }
    if `timing' quietly _ctools_clock __t6
    if "$CTOOLS_cstatsby_fault" == "groups" error 1

    * dots: one per group (or subset) in posting order
    local first = cond("`total'" != "" & "`subsets'" == "", 2, 1)
    if `showdots' & ("`route'" == "fast" | `batch' | `nstata' == 0) {
        mata: _cstatsby_dots("`rframe'", st_local("statvar"), `first', `dotevery')
    }
    local count = `nrows' - `first' + 1
    `star' `count', `dots'

    * regress failed on every row: e() holds statsby's first call
    if "`route'" == "fast" & inlist("`fkind'", "regress", "mean") & "`e(cmd)'" == "cstatsby_fakepost" {
        if (`"`cmdopts'"' != "") local comma ","
        capture `command1' `baseif' in 1/l`comma'`command2'
        if (c(rc) == 1) error 1
        if "`e(cmd)'" == "cstatsby_fakepost" ereturn clear
    }

    // save variable labels of by vars
    tokenize `by'
    local j = 1
    while "``j''" != "" {
        local varlb`j' : variable label ``j''
        local lb`j' : value label ``j''
        if "`lb`j''" != "" {
            tempfile f`j'
            quietly label save `lb`j'' using `"`f`j''"'
        }
        local j = `j' + 1
    }

    * the result dataset as statsby makes it from its postfile
    frame `rframe' {
        quietly drop `statvar'
        sort `by'
        tokenize `by'
        local j = 1
        while "``j''" != "" {
            label var ``j'' `"`varlb`j''"'
            if `"`f`j''"' != "" {
                quietly run `"`f`j''"'
                label val ``j'' `lb`j''
            }
            local j = `j' + 1
        }
        // save labels for the generated vars
        forval i = 1/`K' {
            local name : word `i' of `names'
            local label = usubstr(`"`exp`i''"',1,80)
            label variable `name' `"`label'"'
        }
        label data `"statsby: `cmdname'"'
        if `"`filetmp'"' == "" {
            local ofile : copy global S_FN
            local odate : copy global S_FNDATE
            quietly save `"`saving'"', replace
            global S_FN : copy local ofile
            global S_FNDATE : copy local odate
        }
    }

    if `"`filetmp'"' == "" {
        * saving(): the data stay, sorted as statsby's groups left them
        frame drop `rframe'
        c_local __cstatsby_frames
        if "`esvar'" != "" {
            capture confirm variable `esvar', exact
            if !_rc capture _cstatsby_esample `esvar'
        }
        if "`subsets'" == "" {
            _cstatsby_resort `"`cmdif'"' `"`cmdin'"' `"`missing'"' `"`by'"' ///
                `"`sortvars0'"' "`inable'"
        }
    }
    else {
        * the result dataset replaces the data
        local original `c(frame)'
        tempname retired
        if "$CTOOLS_cstatsby_fault" == "swap" error 1
        nobreak {
            frame rename `original' `retired'
            frame rename `rframe' `original'
            frame change `original'
            frame drop `retired'
        }
        c_local __cstatsby_frames
        // make c(changed) != 0
        tempname changed
        unab vlist : *
        gettoken n1 vlist : vlist
        while bsubstr("`n1'",1,1) == "_" {
            gettoken n1 vlist : vlist
        }
        if "`n1'" != "" {
            if bsubstr("`:type `n1''",1,3) == "str" {
                local changed = `n1'[1]
                quietly replace `n1' ///
                    = cond(mi("`changed'"),"junk","") in 1
                quietly replace `n1' = "`changed'" in 1
            }
            else {
                scalar `changed' = `n1'[1]
                quietly replace `n1' ///
                    = cond(missing(`changed'),0,.) in 1
                quietly replace `n1' = `changed' in 1
            }
        }
        else {
            // all the variable start with "_"
            quietly generate changed = . in 1
            drop changed
        }
        global S_FN
        global S_FNDATE
    }
    if "`subsets'" != "subsets" return scalar N_groups = `ngroups'
    else return scalar N_subsets = `ngroups'
    return local by `by'

    // restore held estimates
    if `fakepost' & `:length local est_hold' {
        estimates drop `est_hold'
        local est_hold
    }
    if `:length local est_hold' {
        quietly estimates restore `est_hold' , drop
    }

    if `timing' {
        quietly _ctools_clock __t8
        * stamps: t0 start, t2 and t3 around the plan, t4 after the legend,
        * t5 after the store, t6 after the groups Stata runs, t8 end
        local setup = `__t2' - `__t0'
        local resstart `__t3'
        if "`route'" == "fast" {
            local setup = `setup' + `__t4' - `__t3'
            local resstart `__t4'
        }
        local cstore = `ct_store'
        _ctools_timing cstatsby, ///
            c("Data load" `ct_load' "Groups" `ct_group' "Results" `ct_stats' ///
              "Result store" `cstore') ///
            ctotal(`=`ct_plan' + `cstore'') ///
            stata("Setup, first call, legend" `setup' ///
                  "Plugin call overhead" `=`__t3' - `__t2' - `ct_plan'' ///
                  "Result dataset" `=`__t5' - `resstart' - `cstore' + `__t8' - `__t6''  ///
                  "Groups run by Stata" `=`__t6' - `__t5'') ///
            wall(`=`__t8' - `__t0'') ///
            info("Route" "`route'" "Observations" `nobs_marked' "Rows" `nrows' ///
                 "Groups run by Stata" `loopgroups')
    }
end

* The complete set of variables read by a restricted command. Keep the
* original frame for abbreviations, expressions and unrecognized options.
program define _cstatsby_inputs
    args cmd vars opts wexp
    if !inlist("`cmd'", "ci", "correlate", "summarize", "regress", "mean", ///
        "logit", "probit", "qreg", "poisson") exit
    if "`cmd'" == "ci" {
        gettoken sub vars : vars
        if "`sub'" != "means" exit
    }
    local id "[A-Za-z_][A-Za-z0-9_]*"
    local term "([ic][.])?`id'"
    if !ustrregexm(`"`vars'"', "^ *`term'(( +|##?)`term')* *$") exit
    local vars : subinstr local vars "#" " ", all
    local vars : subinstr local vars "i." "", all
    local vars : subinstr local vars "c." "", all
    if `"`wexp'"' != "" {
        if !ustrregexm(`"`wexp'"', "^ *= *(`id') *$") exit
        local vars `vars' `=ustrregexs(1)'
    }
    if `"`opts'"' != "" {
        local 0 `", `opts'"'
        capture syntax [, Level(cilevel) Robust VCE(string) CLuster(name) ///
            noCONStant Detail MEANonly Quantile(real 0.5)]
        if _rc exit
        if "`vce'" != "" & "`vce'" != "robust" {
            if !ustrregexm("`vce'", "^cluster +(`id')$") exit
            local vars `vars' `=ustrregexs(1)'
        }
        local vars `vars' `cluster'
    }
    c_local needed `vars'
end

* statsby's message for an option it does not know: option ... not allowed
program define _cstatsby_badopt
    syntax [, NOTANOPTION]
    error 198
end

* The fast route's commands. Sets in the caller: fkind (none, count,
* summarize, regress), fvars (the plugin's variables: regress the dependent
* variable and the regressors, summarize the variable whose r() results it
* returns), fregs (the regressors), fwvar (the weight variable) and fopts.
program define _cstatsby_fastcmd
    args cmdname cmdargs cmdopts rest wtype wexp level by
    c_local fkind none
    c_local fci
    c_local fvars
    c_local fregs
    c_local fwvar
    c_local fopts
    if `"`rest'"' != "" exit
    if !inlist("`cmdname'", "count", "summarize", "regress", "mean", "ci") exit
    if "`cmdname'" == "ci" {
        gettoken sub cmdargs : cmdargs
        if "`sub'" != "means" | !inlist("`wtype'", "", "aweight", "fweight") exit
        if `: word count `cmdargs'' != 1 exit
    }
    local wvar
    if "`wtype'" != "" {
        if !inlist("`wtype'", "aweight", "fweight", "iweight") exit
        local wv = strtrim(substr(strtrim(`"`wexp'"'), 2, .))
        if !ustrregexm(`"`wv'"', "^[A-Za-z_][A-Za-z0-9_]*$") exit
        if substr("`wv'", 1, 2) == "__" exit
        capture unab wv : `wv', max(1)
        if _rc exit
        capture confirm numeric variable `wv'
        if _rc exit
        if `: list wv in by' exit
        local wvar `wv'
    }
    * plain variable names only: no operators, wildcards or ranges
    if ustrregexm(`"`cmdargs'"', "[^A-Za-z0-9_ ]") exit
    foreach t of local cmdargs {
        if substr("`t'", 1, 2) == "__" | "`t'" == "_all" exit
    }
    if "`cmdname'" == "count" {
        if `"`cmdargs'`cmdopts'`wtype'`level'"' != "" exit
        c_local fkind count
        exit
    }
    if `"`cmdargs'"' == "" exit
    capture unab vars : `cmdargs'
    if _rc exit
    if `: word count `vars'' != `: word count `cmdargs'' exit
    capture confirm numeric variable `vars'
    if _rc exit
    local shared : list vars & by
    if "`shared'" != "" exit
    if "`wvar'" != "" & `: list wvar in vars' exit
    if "`cmdname'" == "ci" {
        local 0 `", `cmdopts'"'
        capture syntax [, Level(cilevel) SEParator(integer 5)]
        if _rc exit
        c_local fci `level'
        c_local fvars `vars'
        c_local fwvar `wvar'
        exit
    }
    if "`cmdname'" == "summarize" {
        if "`level'" != "" exit
        local 0 `", `cmdopts'"'
        capture syntax [, Detail MEANonly Format SEParator(integer 5)]
        if _rc exit
        if "`detail'" != "" & "`meanonly'" != "" exit
        if "`detail'" != "" & "`wtype'" == "iweight" exit
        local last : word `: word count `vars'' of `vars'
        c_local fkind summarize
        c_local fvars `last'
        c_local fopts `detail' `meanonly'
        c_local fwvar `wvar'
        exit
    }
    if "`cmdname'" == "mean" {
        * Frequency weights run in the plugin. With analytic weights
        * keep the real first call and use the generic loop's group matrix.
        if !inlist("`wtype'", "", "fweight", "aweight") exit
        local 0 `", `cmdopts'"'
        capture syntax [, Level(cilevel)]
        if _rc exit
        if `: word count `vars'' > 60 exit
        local dups : list dups vars
        if "`dups'" != "" exit
        if "`wtype'" != "aweight" c_local fkind mean
        c_local fvars `vars'
        c_local fregs `vars'
        c_local fwvar `wvar'
        exit
    }
    * regress
    local 0 `", `cmdopts'"'
    capture syntax [, noCONStant Level(cilevel) noHEader noTABle]
    if _rc exit
    * (at most 60 regressors in the plugin)
    if `: word count `vars'' < 2 | `: word count `vars'' > 61 exit
    local dups : list dups vars
    if "`dups'" != "" exit
    gettoken depvar regs : vars
    c_local fkind regress
    c_local fvars `vars'
    c_local fregs `regs'
    c_local fwvar `wvar'
    if "`constant'" != "" c_local fopts nocons
end

* 1 in the caller's local known when every expression is one the plugin
* computes for kind: _b and _se (no equation) and e() scalars for regress,
* r() scalars for count and summarize
program define _cstatsby_known
    args kind explist eexplist regs cons
    c_local known 0
    if `cons' local regs `regs' _cons
    local eclass = inlist("`kind'", "regress", "mean")
    while `"`eexplist'"' != "" {
        gettoken e eexplist : eexplist, match(par) bind
        if !`eclass' | !inlist(`"`e'"', "_b", "_se") exit
    }
    local rx = cond(`eclass', ///
        "^((_b|_se)\[[A-Za-z_][A-Za-z0-9_]*\]|e[(][A-Za-z_][A-Za-z0-9_]*[)])$", ///
        "^r[(][A-Za-z_][A-Za-z0-9_]*[)]$")
    while `"`explist'"' != "" {
        gettoken e explist : explist, match(par) bind
        if !ustrregexm(`"`e'"', "`rx'") exit
        * _b[] and _se[] of terms regress estimates
        if ustrregexm(`"`e'"', "^_(b|se)\[([A-Za-z_][A-Za-z0-9_]*)\]$") {
            local nm = ustrregexs(2)
            if !`: list nm in regs' exit
        }
    }
    c_local known 1
end

* The plugin's item for one expression of the result dataset, in the
* caller's local item (empty: not one the plugin computes)
program define _cstatsby_item
    args kind e regs nocons have
    c_local item
    if "`kind'" == "mean" {
        if ustrregexm(`"`e'"', "^_(b|se)\[([A-Za-z_][A-Za-z0-9_]*)\]$") {
            local which = ustrregexs(1)
            local nm = ustrregexs(2)
            local pos : list posof "`nm'" in regs
            if `pos' c_local item `which':`=`pos' - 1'
            exit
        }
        if ustrregexm(`"`e'"', "^e\((N|df_r)\)$") {
            c_local item e:`=ustrregexs(1)'
        }
        exit
    }
    if "`kind'" == "regress" {
        if ustrregexm(`"`e'"', "^_(b|se)\[([A-Za-z_][A-Za-z0-9_]*)\]$") {
            local which = ustrregexs(1)
            local nm = ustrregexs(2)
            local pos : list posof "`nm'" in regs
            if `pos' local j = `pos' - 1
            else if "`nm'" == "_cons" & !`nocons' local j : word count `regs'
            else exit
            c_local item `which':`j'
            exit
        }
        if ustrregexm(`"`e'"', "^e\((N|df_m|df_r|F|r2|rmse|mss|rss|r2_a|ll|ll_0|rank)\)$") {
            c_local item e:`=ustrregexs(1)'
        }
        exit
    }
    if !ustrregexm(`"`e'"', "^r\(([A-Za-z_][A-Za-z0-9_]*)\)$") exit
    local nm = ustrregexs(1)
    if `: list nm in have' c_local item r:`nm'
    else c_local item miss
end

* e(b) and e(V) with regress's columns, for _prefix_expand's names
program define _cstatsby_fakepost, eclass
    local names `0'
    local k : word count `names'
    tempname b V
    matrix `b' = J(1, `k', 0)
    matrix `V' = J(`k', `k', 0)
    matrix colnames `b' = `names'
    matrix colnames `V' = `names'
    matrix rownames `V' = `names'
    ereturn post `b' `V'
    ereturn local cmd cstatsby_fakepost
end

* Mark the estimation sample of the results in e() (the variable is dropped)
program define _cstatsby_esample, eclass
    args sample
    ereturn repost, esample(`sample')
end

* statsby's PostGroups sorts the data by its sample marker and the by()
* variables: with saving(), the data in memory stay that way
program define _cstatsby_resort
    args cmdif cmdin missing by sortvars inable
    tempvar touse
    mark `touse' `cmdif' `cmdin'
    if `"`missing'"' == "" markout `touse' `by', strok
    quietly replace `touse' = . if `touse' == 0
    local is_ts 0
    if "`inable'" == "" local fast 0
    else {
        capture tsset, noquery
        if c(rc) == 111 local fast 1
        else {
            local fast 0
            quietly summarize `touse', meanonly
            if r(min) == r(max) {
                tempvar bygrp
                quietly _ctools_group `by', generate(`bygrp')
                capture assert `bygrp' >= `bygrp'[_n-1] & `touse' >= `touse'[_n-1] in 2/l
                if !c(rc) {
                    local fast 1
                    local is_ts 1
                }
            }
        }
    }
    if !`fast' {
        sort `touse' `by'
        if `"`sortvars'"' != "" sort `sortvars'
    }
    else {
        sort `touse' `by' `sortvars'
        if `is_ts' & `"`sortvars'"' != "" sort `sortvars'
    }
end

capture mata: mata drop _cstatsby_loop()
capture mata: mata drop _cstatsby_matrix()
capture mata: mata drop _cstatsby_frame()
capture mata: mata drop _cstatsby_byrow1()
capture mata: mata drop _cstatsby_subscript()
capture mata: mata drop _cstatsby_readsdata()
capture mata: mata drop _cstatsby_dots()
capture mata: mata drop _cstatsby_dot()
mata:

/* Makes frame name the current frame (a Stata command: Mata's frame
   functions are not in Stata 14, where this file must still load) */
void _cstatsby_frame(string scalar name)
{
    stata("frame change " + name)
}

/* One dot of statsby's _dots for group i (bad: the command or an
   expression failed), with every dots-th group shown */
void _cstatsby_dot(real scalar i, real scalar bad, real scalar dots)
{
    if (mod(i, dots)) return
    printf(bad ? "{err}x" : "{txt}.")
    if (mod(i, 50 * dots) == 0) printf("{txt} %5.0fc\n", i)
}

/* 1 when text subscripts a name other than _b, _se or _coef (x[1]) */
real scalar _cstatsby_subscript(string scalar text)
{
    real scalar i, j, n
    string scalar c, id
    n = strlen(text)
    i = 1
    while (i <= n) {
        c = substr(text, i, 1)
        if (c == char(34)) {
            j = strpos(substr(text, i + 1, .), char(34))
            i = j ? i + j + 1 : n + 1
            continue
        }
        if (regexm(c, "[A-Za-z_]") & (i == 1 | !regexm(substr(text, i - 1, 1), "[A-Za-z0-9_.]"))) {
            j = i
            while (j <= n & regexm(substr(text, j, 1), "[A-Za-z0-9_]")) j++
            id = substr(text, i, j - i)
            if (substr(text, j, 1) == "[" & !anyof(("_b", "_se", "_coef"), id)) return(1)
            i = j
            continue
        }
        i++
    }
    return(0)
}

/* 1 when an expression of the list reads the data: a name outside
   brackets that is a variable (and not a function), a subscript, or
   e(sample) */
real scalar _cstatsby_readsdata(string scalar text)
{
    real scalar i, j, n, depth
    string scalar c, id, nxt
    if (strpos(text, "e(sample)")) return(1)
    if (_cstatsby_subscript(text)) return(1)
    n = strlen(text)
    depth = 0
    i = 1
    while (i <= n) {
        c = substr(text, i, 1)
        if (c == char(34)) {
            j = strpos(substr(text, i + 1, .), char(34))
            i = j ? i + j + 1 : n + 1
            continue
        }
        if (c == "[") depth++
        else if (c == "]") depth--
        else if (depth <= 0 & regexm(c, "[A-Za-z_]") &
                 (i == 1 | !regexm(substr(text, i - 1, 1), "[A-Za-z0-9_.]"))) {
            j = i
            while (j <= n & regexm(substr(text, j, 1), "[A-Za-z0-9_]")) j++
            id = substr(text, i, j - i)
            nxt = strtrim(substr(text, j, .))
            if (substr(nxt, 1, 1) != "(" & !anyof(("_b", "_se", "_coef", "_N", "_n", "_pi"), id)) {
                if (_st_varindex(id, 1) < .) return(1)
            }
            i = j
            continue
        }
        i++
    }
    return(0)
}

/* The by() values of observation 1 of the current frame, into the first
   observation of frame rframe */
void _cstatsby_byrow1(string scalar rframe, string rowvector by)
{
    string scalar cur
    real scalar j
    pointer rowvector v
    cur = c("frame")
    v = J(1, cols(by), NULL)
    for (j = 1; j <= cols(by); j++) {
        if (st_isstrvar(by[j])) v[j] = &(st_sdata(1, by[j]))
        else v[j] = &(st_data(1, by[j]))
    }
    _cstatsby_frame(rframe)
    for (j = 1; j <= cols(by); j++) {
        if (st_isstrvar(by[j])) st_sstore(1, by[j], *v[j])
        else st_store(1, by[j], *v[j])
    }
    _cstatsby_frame(cur)
}

/* The dots of the rows from first on, after the fact */
void _cstatsby_dots(string scalar rframe, string scalar statvar, real scalar first,
                    real scalar dots)
{
    string scalar cur
    real colvector st
    real scalar i
    cur = c("frame")
    _cstatsby_frame(rframe)
    st = st_nobs() ? st_data(., statvar) : J(0, 1, .)
    _cstatsby_frame(cur)
    for (i = first; i <= rows(st); i++) _cstatsby_dot(i - first + 1, st[i] != 0, dots)
    displayflush()
}

/* Plain correlate of two columns, or mean with an analytic weight last.
   Return an empty row for the command itself to handle. Both commands
   drop incomplete rows listwise. With analytic weights N counts rows and
   the sampling variance is sum(w*d^2) / sum(w) / (N - 1). */
real rowvector _cstatsby_matrix(real matrix data, real scalar corr)
{
    real matrix X, C
    real colvector w, d
    real rowvector b, se, skip
    real scalar p, j, n, total
    skip = J(1, 0, .)
    X = select(data, rowmissing(data) :== 0)
    if (rows(X) < 2) return(skip)
    if (corr) {
        C = quadcorrelation(X)
        if (missing(C)) return(skip)
        return((C[1, 2], rows(X)))
    }
    p = cols(X) - 1
    w = X[., p + 1]
    if (min(w) < 0) return(skip)
    if (min(w) == 0) {
        X = select(X, w :> 0)
        if (rows(X) < 2) return(skip)
        w = X[., p + 1]
    }
    n = rows(X)
    total = quadsum(w)
    if (total <= 0 | total >= .) return(skip)
    b = mean(X[., 1..p], w)
    se = J(1, p, .)
    for (j = 1; j <= p; j++) {
        d = X[., j] :- b[j]
        se[j] = sqrt(quadcross(d, w, d) / total / (n - 1))
        /* When the sampling variance is below the resolution of the
           squared mean, small differences in centering can matter.
           Let mean handle that column and constants in its own order. */
        if (se[j] <= sqrt(epsilon(1))*abs(b[j])) return(skip)
    }
    if (missing(b) | missing(se)) return(skip)
    return((b, se, n, n - 1))
}

/* Runs cmd on each listed group in the work frame and evaluates the
   expressions in the main frame, as statsby's PostGroups does: a group
   whose command fails gets missing values, an expression that fails a
   missing value; either counts as failed. The groups' observations are the
   variables permv, startv and rowv of frame rowsf (cstatsby rows). Each
   group is sorted by worksort, if any, before its command runs. The
   results and the status go to the result frame. Returns 0, or -k when the
   command changed group k's observations or variables. */
real scalar _cstatsby_loop(string scalar mainf, string scalar workf, string scalar resf,
                           string rowvector uvars, string scalar cmd,
                           string rowvector exps, string rowvector scal,
                           string rowvector resvars, string scalar statvar,
                           string scalar rowsf, string scalar permv, string scalar startv,
                           string scalar rowv, real scalar nstata, real scalar progressive,
                           real scalar dots, string scalar worksort,
                           string scalar esvar)
{
    real colvector P, S, O, obs, B, E
    real matrix R, X
    string matrix SX
    string rowvector types
    real rowvector numm, strm, numw, strw, retyped, inputs, slots, values
    real scalar corr, last, calls
    string scalar regcmd
    real scalar k, i, n, rc, rce, K, kw, bad, nw, moved, extra
    string scalar idvar

    _cstatsby_frame(rowsf)
    S = st_data((1, nstata + 1), startv)
    O = st_data((1, nstata), rowv)
    P = st_data((1, S[nstata + 1] - 1), permv)
    _cstatsby_frame(mainf)
    K = cols(exps)
    kw = cols(uvars)
    numm = strm = numw = strw = J(1, 0, .)
    types = J(1, kw, "")
    for (i = 1; i <= kw; i++) {
        types[i] = st_vartype(uvars[i])
        if (st_isstrvar(uvars[i])) {
            strm = strm, st_varindex(uvars[i])
            strw = strw, i
        }
        else {
            numm = numm, st_varindex(uvars[i])
            numw = numw, i
        }
    }
    R = J(nstata, K, .)
    B = J(nstata, 1, 0)
    regcmd = st_local("regcmd")
    calls = 0
    last = 0
    if (st_local("matrixvars") != "") {
        inputs = st_varindex(tokens(st_local("matrixvars")))
        slots = strtoreal(tokens(st_local("slots")))
        corr = st_local("cmdname") == "correlate"
        /* A failing mean can leave the previous estimates in e(). Run
           the last regular group and any exceptional groups after it. */
        last = nstata
        while (!corr & last > 1) {
            obs = P[|S[last] \ S[last + 1] - 1|]
            if (cols(_cstatsby_matrix(st_data(obs, inputs), corr))) break
            last--
        }
    }
    for (k = 1; k <= nstata; k++) {
        obs = P[|S[k] \ S[k + 1] - 1|]
        n = rows(obs)
        if (k < last) {
            values = _cstatsby_matrix(st_data(obs, inputs), corr)
            if (cols(values)) {
                R[k, .] = values[slots]
                if (progressive) _cstatsby_dot(k, 0, dots)
                continue
            }
        }
        if (cols(numm)) X = st_data(obs, numm)
        if (cols(strm)) SX = st_sdata(obs, strm)
        _cstatsby_frame(workf)
        nw = st_nobs()
        if (nw > n) st_dropobsin((n + 1, nw))
        else if (nw < n) st_addobs(n - nw)
        if (cols(numw)) st_store(., numw, X)
        if (cols(strw)) st_sstore(., strw, SX)
        extra = 0
        if (k == nstata & esvar != "") {
            /* the rows' observations, which sorts take along */
            idvar = st_tempname()
            st_store(., st_addvar("double", idvar, 1), obs)
            extra = 1
        }
        if (worksort != "") {
            rc = _stata("sort " + worksort + ", stable", 1)
            if (rc) {
                _cstatsby_frame(mainf)
                exit(rc)
            }
        }
        calls++
        if (k < nstata & regcmd != "") {
            rc = _stata(regcmd, 1)
            /* Let regress itself decide whether an exceptional group
               succeeds. A user break must propagate immediately. */
            if (rc > 1) rc = _stata(cmd, 1)
        }
        else rc = _stata(cmd, 1)
        if (rc == 1) {
            _cstatsby_frame(mainf)
            exit(1)
        }
        moved = !rc & (st_nvar() != kw + extra | st_nobs() != n)
        E = J(0, 1, .)
        if (extra & !rc & !moved) {
            /* (generate leaves r() and e() alone) */
            stata("local __csb_efn : e(functions)", 1)
            if (strpos(" " + st_local("__csb_efn") + " ", " sample ")) {
                if (!_stata("quietly generate byte " + esvar + " = e(sample)", 1)) {
                    E = select(st_data(., idvar), st_data(., esvar) :!= 0)
                }
            }
        }
        retyped = J(1, 0, .)
        if (!moved & k < nstata) {
            /* The next group is stored by column: every variable must be in
               its place, also after a command that failed, with a type
               that holds the group's values */
            moved = st_nvar() < kw
            if (!moved) moved = st_varname((1..kw)) != uvars
            for (i = 1; i <= kw & !moved; i++) {
                if (st_vartype(i) == types[i]) continue
                moved = st_isstrvar(i) != (substr(types[i], 1, 3) == "str")
                retyped = retyped, i
            }
        }
        _cstatsby_frame(mainf)
        if (moved) return(-k)
        bad = rc != 0
        if (!rc) {
            for (i = 1; i <= K; i++) {
                rce = _stata("scalar " + scal[i] + " = " + exps[i], 1)
                if (rce == 1) exit(1)
                if (rce) bad = 1
                else R[k, i] = st_numscalar(scal[i])
            }
        }
        if (cols(retyped)) {
            /* after the expressions, because recast replaces r(); the values
               it changes are this group's, which are done with */
            _cstatsby_frame(workf)
            for (i = 1; i <= cols(retyped); i++) {
                stata("recast " + types[retyped[i]] + " " + uvars[retyped[i]] + ", force", 1)
            }
            _cstatsby_frame(mainf)
        }
        B[k] = bad
        if (progressive) {
            _cstatsby_dot(k, bad, dots)
            displayflush()
        }
    }
    st_local("loopgroups", strofreal(calls))
    _cstatsby_frame(resf)
    if (K) st_store(O, resvars, R)
    st_store(O, statvar, B)
    _cstatsby_frame(mainf)
    if (rows(E)) {
        i = st_addvar("byte", esvar, 1)
        st_store(., i, J(st_nobs(), 1, 0))
        st_store(E, i, J(rows(E), 1, 1))
    }
    return(0)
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

* _ctools_group — group identifiers from the ctools plugin, in place of egen group()
* 
* Usage:  _ctools_group varlist [if] [in], generate(newvar) [label]
* _ctools_group varlist [if] [in], count [strict]
* strict returns plugin errors instead of sorting in Stata.
* 
* Numbers the distinct values of varlist 1, 2, ... in sort order, as
* egen group() does: observations excluded by if/in, or with a missing value
* in any variable of varlist (string "" counts as missing), get missing. The
* new variable is a long labeled "group(varlist)". label also defines a value
* label named after the new variable, with egen group(, label)'s text for
* each group. count only counts the groups. Returns r(N_groups), and with
* label r(reps), one observation number of each group in group order.
* 
* The plugin reads, sorts and numbers the keys. Stata numbers them by sorting
* only when the plugin is unavailable or cannot read a key (strL text over
* 2,045 bytes).

program define _ctools_group, rclass
    version 14.1
    syntax varlist [if] [in], [GENerate(name) LABel COUNT STRICT]
    if ("`generate'" == "") == ("`count'" == "") | ("`label'" != "" & "`generate'" == "") {
        di as error "_ctools_group: specify generate() [label] or count"
        exit 198
    }
    if "`generate'" != "" {
        confirm new variable `generate'
        if "`label'" != "" {
            capture label list `generate'
            if !_rc {
                di as error "default label `generate' already defined"
                exit 110
            }
        }
    }
    local nkeys : word count `varlist'

    local rc = 199
    capture _ctools_load
    if !_rc {
        capture program ctools_plugin, plugin using("`__ctools_plugin'")
        if _rc == 0 | _rc == 110 local rc = 0
    }
    capture confirm number 0
    if !`rc' {
        _ctools_strw `varlist'
        local out ""
        if "`generate'" != "" {
            * The plugin writes every observation of the range, so without in
            * the variable is created without initial values.
            if `"`in'"' == "" mata: (void) st_addvar("long", st_local("generate"), 1)
            else quietly generate long `generate' = .
            local out "out"
        }
        local reps = cond("`label'" != "", "reps", "")
        * Stata answers an if one observation at a time. Without one the
        * plugin skips the check; an if that names a numeric variable (the
        * callers' touse) passes that variable last, as a sample marker the
        * plugin reads in parallel. Any other if is marked first, unless in
        * limits the range (marking covers every observation); that marker is
        * the last variable until it is dropped, which is then free.
        local select "skipif"
        local marker ""
        local marked ""
        local ifcond ""
        if `"`if'"' != "" {
            local select "touse"
            local marker = strtrim(substr(`"`if'"', 3, .))
            capture confirm numeric variable `marker', exact
            if _rc | wordcount(`"`marker'"') != 1 {
                local marker ""
                if `"`in'"' == "" {
                    tempvar marker
                    capture mark `marker' `if'
                    local rc = _rc
                    local marked `marker'
                }
                else {
                    local select ""
                    local ifcond `"`if'"'
                }
            }
        }
        local ctools_group_reps ""
        if !`rc' {
            capture plugin call ctools_plugin `varlist' `generate' `marker' `ifcond' `in', ///
                "group nkeys=`nkeys' `out' `reps' `select'"
            local rc = _rc
        }
        if "`marked'" != "" capture drop `marked'
        * Every failure, Break included, drops the unfilled output variable.
        if `rc' & "`generate'" != "" capture drop `generate'
        if `rc' == 1 exit 1
        if `rc' == 134 {
            di as error "too many values for {bf:label define}"
            exit 134
        }
        if !`rc' {
            local n_groups = scalar(_ctools_group_n)
            local group_reps `"`ctools_group_reps'"'
        }
        capture scalar drop _ctools_group_n
    }
    if `rc' & "`strict'" != "" exit `rc'
    if `rc' {
        _ctools_group_sort `varlist' `if' `in', generate(`generate') `count' `label'
        local n_groups = r(N_groups)
        local group_reps `"`r(reps)'"'
    }

    if "`generate'" != "" {
        if udstrlen("group(`varlist')") > 80 {
            note `generate' : group(`varlist')
            label variable `generate' "see notes"
        }
        else {
            label variable `generate' "group(`varlist')"
        }
        if "`label'" != "" {
            if `n_groups' > 0 {
                mata: _ctools_group_label(st_local("varlist"), st_local("group_reps"), ///
                    st_local("generate"))
            }
            capture label list `generate'
            if !_rc label values `generate' `generate'
        }
    }
    return scalar N_groups = `n_groups'
    * label: the observation number of one observation of each group
    if "`label'" != "" return local reps `"`group_reps'"'
end

* Number groups by sorting in Stata (the data and their sort order are restored).
program define _ctools_group_sort, rclass sortpreserve
    syntax varlist [if] [in], [GENerate(name) COUNT LABel]
    marksample touse, strok
    tempvar order g
    quietly generate long `order' = _n
    sort `touse' `varlist' `order'
    quietly by `touse' `varlist': generate long `g' = (_n == 1) if `touse'
    quietly replace `g' = sum(`g') if `touse'
    quietly summarize `g', meanonly
    return scalar N_groups = cond(r(N), r(max), 0)
    if "`label'" != "" {
        mata: _ctools_group_firsts(st_local("g"), st_local("order"))
        return local reps `"`__reps'"'
    }
    if "`generate'" != "" rename `g' `generate'
end

mata:
/* Original observation number of the first observation of each group. */
void _ctools_group_firsts(string scalar g, string scalar order)
{
    real colvector id, obs, previous, first

    id = st_data(., g)
    obs = st_data(., order)
    st_local("__reps", "")
    if (rows(id) == 0) return
    previous = (rows(id) > 1 ? (. \ id[|1 \ rows(id) - 1|]) : .)
    first = selectindex(id :< . :& (id :!= previous))
    if (rows(first)) st_local("__reps", invtokens(strofreal(obs[first], "%12.0g")'))
}

/*
    Value label of egen group(varlist), label for groups 1..G, from one
    observation of each group (reps, in group order). Each variable
    contributes, separated by spaces: a string's value; a numeric value's
    label text when its value label defines one, otherwise the value
    ("%18.0g" for integers, "%9.0g" or "%9,0g" otherwise). Text is cut to 32
    characters and trimmed, and a string's NUL bytes become \0, which is what
    egen group() does when called under version 16 or earlier, as the ctools
    ado files are.
*/
void _ctools_group_label(string scalar varlist, string scalar reps, string scalar lname)
{
    real rowvector v
    real colvector obs, s
    real scalar i, j
    string scalar fmt, vl
    string colvector x, y

    v = st_varindex(tokens(varlist))
    obs = strtoreal(tokens(reps))'
    if (rows(obs) > 65536) {
        errprintf("too many values for {bf:label define}\n")
        exit(134)
    }
    fmt = (st_global("c(dp)") == "comma" ? "%9,0g" : "%9.0g")
    for (j = 1; j <= cols(v); j++) {
        if (st_isnumvar(v[j])) {
            s = st_data(obs, v[j])
            x = J(rows(s), 1, "")
            vl = st_varvaluelabel(v[j])
            if (vl != "") {
                if (st_vlexists(vl)) x = ustrtrim(usubstr(st_vlmap(vl, s), 1, 32))
            }
            for (i = 1; i <= rows(s); i++) {
                if (x[i] == "") x[i] = strofreal(s[i], (s[i] != trunc(s[i]) ? fmt : "%18.0g"))
            }
        }
        else {
            x = st_sdata(obs, v[j])
            x = usubinstr(x, char(0), "\0", .)
            x = ustrtrim(usubstr(x, 1, 32))
        }
        y = (j == 1 ? x : y :+ " " :+ x)
    }
    st_vlmodify(lname, 1::rows(y), y)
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
