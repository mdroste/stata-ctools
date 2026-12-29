*! version 1.7.1 20261227 github.com/mdroste/stata-ctools
*! C-accelerated collapse: make a dataset of summary statistics
*! original: Stata's collapse (collapse.ado 6.2.2, June 28, 2020)
*! original: see help ccollapse for details

program define ccollapse
    local caller = _caller()
    version 14.1
    if c(stata_version)>=16 local original_frame "`c(frame)'"
    capture noisily version `caller': _ccollapse_impl `macval(0)'
    local rc = _rc
    * A successful commit already switched back and released both handles.
    if `rc' {
        if "`original_frame'"!="" frame change `original_frame'
        if "`ccollapse_stage'"!="" capture frame drop `ccollapse_stage'
        if "`ccollapse_labels'"!="" capture mata: mata drop `ccollapse_labels'
        capture _ctools_load
        if !_rc {
            capture program ctools_plugin, plugin using("`__ctools_plugin'")
            capture plugin call ctools_plugin, "ccollapse discard"
        }
    }
    exit `rc'
end

program define _ccollapse_impl
    version 14.1

    * Under version 4 or earlier, collapse runs its old command
    if _caller() < 5 {
        local c = string(_caller())
        version `c': collapse `0'
        exit
    }

    * clist, qualifiers, weights and options are collapse's. frame() is in
    * its syntax, undocumented and unused; it is accepted here the same way.
    syntax [anything(name=clist id=clist equalok)] [if] [in] [aw fw iw pw] ///
        [, BY(varlist) CW FAST CLABEL frame(name) Verbose THReads(integer 0) COMPAT(string)]
    if !inrange(`threads', 0, 256) {
        di as error "threads() must be between 0 and 256"
        exit 198
    }
    if "`weight'" != "" local wgt `"[`weight'`exp']"'
    local command `"`clist' `if' `in' `wgt'"'
    * collapse evaluates a weighted qualifier during weight validation and
    * selection. Match that order for random and running expressions.
    local stateful = "`weight'" != "" & regexm(`"`macval(if)'"', "(^|[^a-zA-Z0-9_])(r[a-z0-9_]+|sum|uniform)[(]")
    if "`compat'" != "" | `stateful' {
        if !inlist("`compat'", "", "collapse") error 198
        * Keep the reference summation order, including weighted percentile ties.
        if "`by'" != "" local by by(`by')
        if "`frame'" != "" local frame frame(`frame')
        version `=_caller()': collapse `command', `by' `cw' `fast' `clabel' `frame'
        exit
    }
    * Check observation limit (Stata plugin API limitation)
    if _N > 2147483647 {
        di as error "ctools does not support datasets exceeding 2^31 (2.147 billion) observations"
        di as error "This is a limitation of Stata's plugin API"
        exit 920
    }

    * verbose: wall-clock stamps around the plugin calls (shown by
    * _ccollapse_timing)
    local __timing = "`verbose'" != ""
    if `__timing' quietly _ctools_clock __ct_start
    local clist : subinstr local clist "[]" "", all

    * ---------------------------------------------------------------------
    * The clist: [(stat)] varlist  and  [(stat)] target = varname
    * ---------------------------------------------------------------------
    * A plain clist (full variable names, nothing wrong with it, no strL) is
    * read by one Mata function, which also settles the storage types.
    * Anything else, every error included, goes through the parser below.
    local quick 0
    local count_note 0
    mata: _ccollapse_quick()
    if `quick' & "`renamed'" != "" {
        capture confirm names `renamed'
        if _rc local quick 0
    }
    if !`quick' {
        local count_note 0
        local stat mean
        local n 0
        local targets
        local sources
        while `"`clist'"' != "" {
            local done `n'
            _ccollapse_stat stat clist : "`stat'" `"`clist'"'
            gettoken first after : clist, parse(" =.") bind
            gettoken second : after, parse(" =.") bind
            if "`second'" == "=" {
                _ccollapse_target lhs rhs clist : `"`clist'"'
                if strpos("`rhs'", ".") {
                    tsrevar `rhs'
                    local rhs_var `r(varlist)'
                }
                else local rhs_var `rhs'
                local ++n
                local src`n' `rhs_var'
                local new`n' `lhs'
                local lab`n' `rhs'
                local stat`n' `stat'
                local fmt`n' : format `src`n''
            }
            else {
                _ccollapse_varlist vars clist : `"`clist'"'
                if strpos("`vars'", ".") {
                    tsrevar `vars'
                    local actual `r(varlist)'
                }
                else local actual `vars'
                foreach name of local vars {
                    gettoken var actual : actual
                    local ++n
                    local src`n' `var'
                    local lab`n' `name'
                    local stat`n' `stat'
                    if "`name'" == "`var'" {
                        local new`n' `var'
                        local fmt`n' : format `var'
                    }
                    else {
                        * a time-series operator: L2.x becomes the target L2x
                        local norm : tsnorm `name', varname
                        local dot = strpos("`norm'", ".")
                        local base = substr("`norm'", `dot' + 1, .)
                        local new`n' = substr("`norm'", 1, `dot' - 1) + "`base'"
                        local fmt`n' : format `base'
                    }
                }
            }
            forvalues i = `=`done' + 1'/`n' {
                local targets `targets' `new`i''
                local sources `sources' `src`i''
            }
        }
        if `n' == 0 error 198
        foreach target of local targets {
            confirm name `target'
            if "`target'" == "_cons" error 198
        }
        if `n' + `: word count `by'' > c(maxvar) error 900

        local shared : list by & targets
        if "`shared'" != "" {
            di as error "`: word 1 of `shared'' may not be both target and by()"
            exit 198
        }

        * strL values cannot cross the plugin interface in both directions: with
        * a strL by() or source variable collapse itself does the work
        local strl 0
        local strings 0
        foreach v in `by' `sources' {
            local ty : type `v'
            if "`ty'" == "strL" local strl 1
            if substr("`ty'", 1, 3) == "str" local strings 1
        }
        if `strl' {
            local options
            if "`by'" != "" local options `options' by(`by')
            if "`frame'" != "" local options `options' frame(`frame')
            if `__timing' quietly _ctools_clock __ct_call
            collapse `command', `options' `cw' `fast' `clabel'
            if `__timing' {
                quietly _ctools_clock __ct_now
                _ctools_timing ccollapse, stata("Setup" `=`__ct_call' - `__ct_start'' ///
                    "collapse (strL data)" `=`__ct_now' - `__ct_call'') ///
                    info("Computed by" "collapse, for the strL variables")
            }
            exit
        }

        * ---------------------------------------------------------------------
        * Checks, in collapse's order: the sample comes before the targets
        * ---------------------------------------------------------------------
        local problem
        local dups : list dups targets
        if "`dups'" != "" {
            forvalues i = 1/`n' {
                forvalues j = `=`i' + 1'/`n' {
                    if "`new`i''" == "`new`j''" & "`problem'" == "" {
                        local problem conflict
                        local pi `i'
                        local pj `j'
                    }
                }
            }
        }
        forvalues i = 1/`n' {
            if "`problem'" != "" continue, break
            local s `stat`i''
            if "`s'" == "count" & "`weight'" == "aweight" local count_note 1
            if ("`weight'" == "pweight" & inlist("`s'", "sd", "semean", "sebinomial", "sepoisson")) | ///
               ("`weight'" == "iweight" & inlist("`s'", "semean", "sebinomial", "sepoisson")) |      ///
               ("`weight'" == "aweight" & inlist("`s'", "sebinomial", "sepoisson")) {
                local problem weight
                local pi `i'
            }
            else if substr("`: type `src`i'''", 1, 3) == "str" & ///
                !inlist("`s'", "first", "last", "firstnm", "lastnm") {
                local problem string
                local pi `i'
            }
        }
        if "`problem'" != "" {
            local needed : list uniq sources
            if "`cw'" != "" local needed cw(`needed')
            else local needed
            _ccollapse_sample `if' `in' `wgt', `needed'
            if "`problem'" == "conflict" {
                di as error "error:" _n _col(8) `"`new`pi'' = (`stat`pi'') `lab`pi''"' ///
                    _n _col(8) `"`new`pj'' = (`stat`pj'') `lab`pj''"' _n "name conflict"
                exit 198
            }
            if "`problem'" == "weight" {
                di as error "`stat`pi'' not allowed with `weight's"
                exit 135
            }
            di as error "string variable {bf:`src`pi''} not allowed with statistic {bf:`stat`pi''}"
            exit 109
        }
        if _N == 0 error 2000

        * ---------------------------------------------------------------------
        * Storage types of the targets, and the plugin's list of them
        * ---------------------------------------------------------------------
        local srclist : list uniq sources
        * The plugin reads the target list from the local ccollapse_targets: a
        * long clist would not fit in the plugin's argument string, which Stata
        * cuts off after a few thousand characters
        local types
        local ccollapse_targets
        local tstats
        local tlabs
        local tfmts
        local sep
        forvalues i = 1/`n' {
            local s `stat`i''
            local ty : type `src`i''
            if substr("`ty'", 1, 3) != "str" {
                if inlist("`s'", "sum", "rawsum", "percent") local ty double
                else if "`s'" == "count" {
                    if inlist("`weight'", "fweight", "iweight", "pweight") local ty double
                    else local ty long
                }
                else if !inlist("`s'", "max", "min", "first", "last", "firstnm", "lastnm") {
                    if !inlist("`ty'", "double", "long") local ty `c(type)'
                    else local ty double
                }
            }
            local types `types' `ty'
            local tstats `tstats' `: subinstr local s " " "_"'
            local tlabs `tlabs' `lab`i''
            local tfmts `tfmts' `fmt`i''
            if substr("`s'", 1, 2) == "p " local s p`=real(substr("`s'", 3, .))'
            local ccollapse_targets `ccollapse_targets'`sep'`: list posof "`src`i''" in srclist':`s'
            local sep ,
        }
    }
    if _N == 0 error 2000
    local tlen : length local ccollapse_targets

    * A weight that is one numeric variable is read as it is; an expression
    * is evaluated once. The sample marker replaces an if condition: Stata
    * answers an if one observation at a time, the plugin reads a marker in
    * parallel. An in range goes to the plugin as it is.
    local wvar
    local wtype none
    if "`weight'" != "" {
        local wtype `weight'
        local wexp = trim(substr(trim(`"`exp'"'), 2, .))
        local direct 0
        if `: word count `wexp'' == 1 {
            capture confirm numeric variable `wexp', exact
            if !_rc & !`: list wexp in by' & !`: list wexp in srclist' local direct 1
        }
        if `direct' local wvar `wexp'
        else {
            tempvar wvar
            quietly generate double `wvar' `exp' `if' `in'
        }
    }
    * On larger data the plugin evaluates a condition of its own grammar
    * itself, in parallel, while it reads the observations (as cgenerate
    * does); any other condition is marked by Stata.
    local touse
    local markeropt
    local range `in'
    local extra
    if `"`if'"' != "" {
        local quick_if 0
        if _N >= 50000 mata: _ccollapse_condition()
        if `quick_if' {
            local ccollapse_scalars
            foreach literal of local ccollapse_literals {
                tempname value
                capture version `=_caller()': scalar `value' = `literal'
                if _rc local quick_if 0
                local ccollapse_scalars `ccollapse_scalars' `value'
            }
        }
        if `quick_if' {
            local used `by' `srclist' `wvar'
            local extra : list ifvars - used
            local ccollapse_vars `used' `extra'
            if `ifstrings' local strings 1
            local markeropt cond nextra=`: word count `extra''
        }
        else {
            tempvar touse
            mark `touse' `if' `in'
            local markeropt marker
            local range
        }
    }
    local threadopt
    if `threads' > 0 local threadopt threads(`threads')
    local nby : word count `by'
    local nsrc : word count `srclist'

    * Once registered here the plugin stays loaded for the Stata session: it
    * then answers for its protocol itself, and the loader's search of the
    * ado-path (most of 0.1 ms) is needed only on first use or after discard.
    local __ado_protocol "12"
    capture plugin call ctools_plugin, "version"
    if _rc | "`ctools_plugin_protocol'" != "`__ado_protocol'" {
        _ctools_load
        * Stata scopes plugin registrations to the calling ado program.
        capture program ctools_plugin, plugin using("`__ctools_plugin'")
        if _rc != 0 & _rc != 110 exit 601
    }
    capture confirm number 0

    * compute: every statistic, in the plugin; the dataset is not changed
    if `strings' _ctools_strw `by' `srclist' `wvar' `extra' `touse'
    if `__timing' quietly _ctools_clock __ct_call
    local ccollapse_retry
    capture noisily plugin call ctools_plugin `by' `srclist' `wvar' `extra' `touse' `range', ///
        "ccollapse `threadopt' compute nby=`nby' nsrc=`nsrc' wtype=`wtype' tlen=`tlen' `markeropt' `cw' `verbose'"
    local rc = _rc
    if !`rc' & "`ccollapse_retry'" == "1" {
        * these keys need the general path, which selects with a marker
        tempvar touse
        mark `touse' `if' `in'
        if `strings' _ctools_strw `by' `srclist' `wvar' `touse'
        capture noisily plugin call ctools_plugin `by' `srclist' `wvar' `touse', ///
            "ccollapse `threadopt' compute nby=`nby' nsrc=`nsrc' wtype=`wtype' tlen=`tlen' marker `cw' `verbose'"
        local rc = _rc
    }
    if `__timing' quietly _ctools_clock __ct_post
    * the sample errors are collapse's, with Stata's messages
    if inlist(`rc', 401, 402, 2000) error `rc'
    if `rc' exit `rc'
    local ngroups = scalar(_ccollapse_ngroups)
    if "$CTOOLS_ccollapse_fault" == "computed" error 1

    * store: one observation per group. Nothing before this point changed
    * the data, and Break waits until the collapsed dataset is complete.
    * The by() variables are made anew with everything that describes them
    * (type, format, labels, characteristics and notes): dropping the data
    * and starting from ngroups observations takes a fraction of the time
    * that cutting a large dataset down to its first observations does.
    local dlabel : data label
    local frame_stage = c(stata_version)>=16
    tempname held
    c_local ccollapse_labels `held'
    if `frame_stage' {
        local original_frame "`c(frame)'"
        tempname result_frame retired_frame
        quietly label dir
        local all_labels `r(names)'
        mata: `held' = _ccollapse_hold()
        frame create `result_frame'
        c_local ccollapse_stage `result_frame'
        frame change `result_frame'
    }
    else {
        mata: `held' = _ccollapse_hold()
        preserve
        quietly drop _all
    }
    nobreak {
        if "$CTOOLS_ccollapse_fault"=="outputs" error 909
        mata: _ccollapse_build(`held', `ngroups')
        if `__timing' quietly _ctools_clock __ct_s0
        capture noisily plugin call ctools_plugin `by' `targets', "ccollapse `threadopt' store"
        local rc = _rc
        if `__timing' quietly _ctools_clock __ct_s1
        mata: _ccollapse_describe(`held', `rc' == 0)
        mata: mata drop `held'
        c_local ccollapse_labels
        * with by(), collapse keeps the data label and the characteristics
        * and notes of the dataset; without by() it starts from an empty one
        * (in a block: the command after an if on one line is expanded twice)
        if `: length local dlabel' & "`by'" != "" {
            label data `"`macval(dlabel)'"'
        }
    }
    if `rc' exit `rc'
    if `frame_stage' {
        nobreak {
            frame rename `original_frame' `retired_frame'
            frame rename `result_frame' `original_frame'
            frame change `original_frame'
            frame drop `retired_frame'
            c_local ccollapse_stage
        }
    }
    else restore, not
    global S_FN
    global S_FNDATE

    if `count_note' di as text "(note: {bf:aweight}s not used to compute {bf:count}s)"
    if `__timing' _ccollapse_timing `__ct_start' `__ct_call' `__ct_post' `__ct_s0' `__ct_s1' ///
        "`ccollapse_method'"
end

* verbose: the timing breakdown (_ctools_timing). The C rows are the phases
* of the plugin's two calls, compute and store; the Stata rows are the setup
* up to the first call, the calls beyond the plugin's own time, and the
* replacement of the dataset around the store call. The scalars documented
* as stored results stay; the thread scalars saved for verbose alone are
* dropped. Not rclass.
program define _ccollapse_timing
    version 14.1
    args start call post s0 s1 method
    quietly _ctools_clock now
    foreach p in load sample group stats store total {
        local `p' = scalar(_ccollapse_time_`p')
    }
    * (saved for verbose only: a plugin older than this ado saves none)
    foreach s in threads_max openmp_enabled {
        local `s'
        capture confirm scalar _ccollapse_`s'
        if !_rc {
            local `s' = scalar(_ccollapse_`s')
            scalar drop _ccollapse_`s'
        }
    }
    local ctotal = `total' + `store'
    _ctools_timing ccollapse, c("Data load" `load' "Sample (weights, cw)" `sample' ///
        "Groups" `group' "(`method')" "Statistics" `stats' "Data store" `store') ///
        ctotal(`ctotal') stata("Pre-plugin setup" `=`call' - `start'' ///
        "Plugin call overhead" `=`post' - `call' + `s1' - `s0' - `ctotal'' ///
        "Replace dataset" `=`s0' - `post' + `now' - `s1'') wall(`=`now' - `start'') ///
        info("Observations" `=scalar(_ccollapse_nobs)' "Groups" `=scalar(_ccollapse_ngroups)' ///
        "Threads used" `=scalar(_ccollapse_threads)') ///
        threads(`threads_max') openmp(`openmp_enabled')
end

* A leading (stat) of the clist, if there is one; otherwise the statistic in
* force stays. Names are collapse's: semean, sebinomial and sepoisson may be
* abbreviated to three letters, median is p50, p# runs from p1 to p99.
program define _ccollapse_stat
    args into remainder colon current line
    gettoken word rest : line, parse("() ") match(paren)
    if "`paren'" == "" {
        c_local `into' "`current'"
        c_local `remainder' `"`line'"'
        exit
    }
    if `: word count `word'' == 1 {
        local word = trim(`"`word'"')
        local found
        if inlist("`word'", "mean", "sd", "sum", "rawsum", "count", "max", "min") | ///
           inlist("`word'", "iqr", "first", "firstnm", "last", "lastnm", "percent") local found `word'
        else if "`word'" == "median" local found "p 50"
        else if strlen("`word'") >= 3 {
            foreach name in semean sebinomial sepoisson {
                if "`word'" == substr("`name'", 1, strlen("`word'")) local found `name'
            }
        }
        if "`found'" == "" & substr("`word'", 1, 1) == "p" {
            * as collapse reports it, without the p
            local word = substr("`word'", 2, .)
            capture confirm integer number `word'
            if !_rc {
                if 1 <= `word' & `word' <= 99 local found "p `word'"
            }
        }
        if "`found'" != "" {
            * a statistic is followed by at least one variable
            if trim(`"`rest'"') == "" {
                local 0
                syntax varlist(ts)
            }
            c_local `into' "`found'"
            c_local `remainder' `"`rest'"'
            exit
        }
    }
    di as error "(`word') invalid statistic"
    exit 198
end

* target = varname at the start of the clist
program define _ccollapse_target
    args lhs_into rhs_into remainder colon line
    gettoken lhs line : line, parse(" =")
    gettoken equal line : line, parse(" =")
    gettoken 0 line : line, parse(" ")
    confirm name `lhs'
    syntax varname(ts)
    c_local `lhs_into' `lhs'
    c_local `rhs_into' `varlist'
    c_local `remainder' `"`line'"'
end

* The varlist at the start of the clist: it ends before the next (stat), and
* before a name that is followed by an equal sign
program define _ccollapse_varlist
    args into remainder colon line
    local taken
    while 1 {
        gettoken word after : line, parse(" =")
        local next = substr(trim(`"`after'"'), 1, 1)
        if "`next'" == "=" {
            c_local `remainder' `"`line'"'
            continue, break
        }
        local taken `taken' `word'
        local line `"`after'"'
        if "`next'" == "(" | "`next'" == "" {
            c_local `remainder' `"`after'"'
            continue, break
        }
    }
    local 0 `"`taken'"'
    syntax varlist(ts)
    c_local `into' `varlist'
end

* collapse's sample, marked the way collapse marks it: stops with Stata's
* error for a bad weight (r(401), r(402)) or an empty sample (r(2000))
program define _ccollapse_sample
    syntax [if] [in] [aw fw iw pw] [, CW(varlist)]
    tempvar touse
    if "`weight'" != "" {
        tempvar w
        quietly generate double `w' `exp' `if' `in'
        mark `touse' `if' `in' [`weight'=`w']
    }
    else mark `touse' `if' `in'
    if "`cw'" != "" markout `touse' `cw'
    quietly count if `touse'
    if r(N) == 0 error 2000
end

capture mata: mata drop _ccollapse_labels_define()
capture mata: mata drop _ccollapse_quick()
capture mata: mata drop _ccollapse_stat_name()
capture mata: mata drop _ccollapse_condition()
capture mata: mata drop _ccollapse_hold()
capture mata: mata drop _ccollapse_build()
capture mata: mata drop _ccollapse_describe()
capture mata: mata drop _ccollapse_info()
mata:

// what describes the by() variables, the dataset and its value labels
struct _ccollapse_info
{
    string rowvector by, type, format, vallab, varlab, labels
    pointer(string colvector) rowvector chars, texts, ltexts
    pointer(real colvector) rowvector lvalues
    string colvector dchars, dtexts
}

// the statistic as collapse reports it ("p 50"), "" for the parser to judge
string scalar _ccollapse_stat_name(string scalar word)
{
    real scalar p

    if (word == "median") return("p 50")
    if (anyof(("mean", "sd", "semean", "sebinomial", "sepoisson", "sum", "rawsum", "count", "max",
        "min", "iqr", "first", "firstnm", "last", "lastnm", "percent"), word)) return(word)
    if (substr(word, 1, 1) == "p" & strlen(word) <= 3) {
        p = strtoreal(substr(word, 2, .))
        if (p >= 1 & p <= 99) {
            if ("p" + strofreal(p) == word) return("p " + strofreal(p))
        }
    }
    return("")
}

// A clist of (stat) names and target=name pairs in which every name is the
// full name of a variable and nothing is wrong: sets the caller's locals and
// quick to 1. Otherwise only leaves quick at 0.
void _ccollapse_quick()
{
    transmorphic t
    string rowvector tok, stats, srcs, news, by, types, uses, renamed
    string scalar stat, weight, deftype, ty, s
    real rowvector idx, slot
    real scalar i, k, n, m, strings, ordered, note

    // a parenthesis without a space before it is an error to report
    if (regexm(st_local("clist"), "[^ ][(]")) return
    t = tokeninit(" ", ("(", ")", "="), "")
    tokenset(t, st_local("clist"))
    tok = tokengetall(t)
    k = cols(tok)
    if (!k) return
    by = tokens(st_local("by"))
    weight = st_local("weight")
    news = srcs = stats = J(1, k, "")
    stat = "mean"
    n = 0
    i = 1
    while (i <= k) {
        if (tok[i] == "(") {
            if (i + 3 > k) return
            if (tok[i + 2] != ")") return
            stat = _ccollapse_stat_name(tok[i + 1])
            if (stat == "") return
            i = i + 3
            if (tok[i] == "(") return
        }
        if (tok[i] == ")" | tok[i] == "=") return
        n++
        news[n] = srcs[n] = tok[i]
        stats[n] = stat
        i++
        if (i <= k) {
            if (tok[i] == "=") {
                if (i == k) return
                srcs[n] = tok[i + 1]
                i = i + 2
            }
        }
    }
    news = news[|1 \ n|]
    srcs = srcs[|1 \ n|]
    stats = stats[|1 \ n|]
    idx = _st_varindex(srcs)
    if (hasmissing(idx)) return
    if (n + cols(by) > c("maxvar")) return
    if (anyof(news, "_cons")) return
    if (n > 1) {
        if (rows(uniqrows(news')) != n) return
    }
    strings = 0
    for (i = 1; i <= cols(by); i++) {
        if (anyof(news, by[i])) return
        ty = st_vartype(by[i])
        if (ty == "strL") return
        if (substr(ty, 1, 3) == "str") strings = 1
    }
    deftype = c("type")
    types = uses = renamed = J(1, n, "")
    slot = J(1, st_nvar(), 0)
    m = note = 0
    for (i = 1; i <= n; i++) {
        s = stats[i]
        ty = st_vartype(idx[i])
        if (ty == "strL") return
        ordered = (s == "max" | s == "min" | s == "first" | s == "last" | s == "firstnm" | s == "lastnm")
        if (substr(ty, 1, 3) == "str") {
            if (!ordered | s == "max" | s == "min") return
            strings = 1
        }
        else if (s == "sum" | s == "rawsum" | s == "percent") ty = "double"
        else if (s == "count") {
            ty = (weight == "fweight" | weight == "iweight" | weight == "pweight" ? "double" : "long")
            if (weight == "aweight") note = 1
        }
        else if (!ordered) ty = (ty == "double" | ty == "long" ? "double" : deftype)
        if (weight != "") {
            if (s == "sebinomial" | s == "sepoisson") {
                if (weight != "fweight") return
            }
            if (s == "semean" & (weight == "pweight" | weight == "iweight")) return
            if (s == "sd" & weight == "pweight") return
        }
        types[i] = ty
        if (!slot[idx[i]]) {
            slot[idx[i]] = ++m
            uses[m] = srcs[i]
        }
        if (news[i] != srcs[i]) renamed[i] = news[i]
        ty = strofreal(slot[idx[i]]) + ":" + subinstr(s, " ", "")
        tok[i] = ty
        stats[i] = subinstr(s, " ", "_")
    }
    st_local("n", strofreal(n, "%12.0f"))
    st_local("targets", invtokens(news))
    st_local("srclist", invtokens(uses[|1 \ m|]))
    st_local("types", invtokens(types))
    st_local("ccollapse_targets", invtokens(tok[|1 \ n|], ","))
    st_local("tstats", invtokens(stats))
    st_local("tlabs", invtokens(srcs))
    for (i = 1; i <= n; i++) srcs[i] = st_varformat(idx[i])
    st_local("tfmts", invtokens(srcs))
    st_local("renamed", strtrim(invtokens(renamed)))
    st_local("strings", strofreal(strings))
    st_local("count_note", strofreal(note))
    st_local("quick", "1")
}

// Reads the condition of the caller's local if. quick_if is 1 when it can be
// tried in C: every name an exact variable name (no strL) or a function of
// the C grammar, no quotes other than plain ones. Sets ccollapse_if, ifvars,
// ifstrings and ccollapse_literals (decimal, exponent and long literals).
void _ccollapse_condition()
{
    string rowvector uses, literals
    string scalar s, token, vtype, functions
    real rowvector c
    real scalar i, j, k, n, strings, decimal

    s = strtrim(substr(strtrim(st_local("if")), 3, .))
    n = strlen(s)
    if (!n | n > 8000) return
    functions = " abs sqrt floor ceil int sign exp ln log log10 missing min max inrange cond round mod inlist " +
        "upper strupper lower strlower trim strtrim ltrim strltrim rtrim strrtrim strlen length substr strpos "
    uses = literals = J(1, 0, "")
    strings = 0
    c = ascii(s)
    i = 1
    while (i <= n) {
        if (c[i] == 34) {
            for (j = i + 1; j <= n; j++) if (c[j] == 34) break
            if (j > n) return
            if (j < n) if (c[j + 1] == 39) return
            strings = 1
            i = j + 1
        }
        else if (c[i] == 96 | c[i] == 36) return
        else if ((c[i] >= 65 & c[i] <= 90) | (c[i] >= 97 & c[i] <= 122) | c[i] == 95) {
            for (j = i; j <= n; j++) {
                if (!((c[j] >= 65 & c[j] <= 90) | (c[j] >= 97 & c[j] <= 122) |
                    (c[j] >= 48 & c[j] <= 57) | c[j] == 95)) break
            }
            token = substr(s, i, j - i)
            for (k = j; k <= n; k++) if (c[k] != 32) break
            if (k <= n & c[min((k, n))] == 40) {
                if (!strpos(functions, " " + token + " ")) return
            }
            else if (token != "_n" & token != "_N" & token != "_pi" & !anyof(uses, token)) {
                if (_stata("confirm variable " + token + ", exact", 1)) return
                vtype = st_vartype(token)
                if (vtype == "strL") return
                if (substr(vtype, 1, 3) == "str") strings = 1
                uses = uses, token
            }
            i = j
        }
        else if ((c[i] >= 48 & c[i] <= 57) |
            (c[i] == 46 & i < n & c[min((i + 1, n))] >= 48 & c[min((i + 1, n))] <= 57)) {
            for (j = i; j <= n; j++) if (c[j] < 48 | c[j] > 57) break
            decimal = 0
            if (j <= n) {
                if (c[j] == 46) {
                    decimal = 1
                    for (j++; j <= n; j++) if (c[j] < 48 | c[j] > 57) break
                }
            }
            if (j <= n) {
                if (c[j] == 101 | c[j] == 69) {
                    k = j + 1
                    if (k <= n) if (c[k] == 43 | c[k] == 45) k++
                    if (k <= n) {
                        if (c[k] >= 48 & c[k] <= 57) {
                            decimal = 1
                            for (j = k; j <= n; j++) if (c[j] < 48 | c[j] > 57) break
                        }
                    }
                }
            }
            if (j <= n) {
                if ((c[j] >= 65 & c[j] <= 90) | (c[j] >= 97 & c[j] <= 122) | c[j] == 95 | c[j] == 46) return
            }
            token = substr(s, i, j - i)
            if (decimal | j - i >= 16) if (!anyof(literals, token)) literals = literals, token
            i = j
        }
        else if (c[i] == 46 & i < n) i = i + 1 + (c[i + 1] >= 97 & c[i + 1] <= 122)
        else i++
    }
    st_local("ccollapse_if", s)
    st_local("ifvars", invtokens(uses))
    st_local("ifstrings", strofreal(strings))
    st_local("ccollapse_literals", invtokens(literals))
    st_local("quick_if", "1")
}

// Everything that describes the by() variables (in the order they have in the
// dataset), the dataset and the value labels. Sets the local bylist.
struct _ccollapse_info scalar _ccollapse_hold()
{
    struct _ccollapse_info scalar a
    real rowvector idx
    real colvector values
    string colvector names, texts
    real scalar i, j, k

    idx = J(1, 0, .)
    if (st_local("by") != "") {
        idx = st_varindex(tokens(st_local("by")))
        if (cols(idx) > 1) idx = uniqrows(idx')'
    }
    k = cols(idx)
    a.by = a.type = a.format = a.vallab = a.varlab = J(1, k, "")
    a.chars = a.texts = J(1, k, NULL)
    for (i = 1; i <= k; i++) {
        a.by[i] = st_varname(idx[i])
        a.type[i] = st_vartype(idx[i])
        a.format[i] = st_varformat(idx[i])
        a.vallab[i] = st_varvaluelabel(idx[i])
        a.varlab[i] = st_varlabel(idx[i])
        names = st_dir("char", a.by[i], "*")
        if (!rows(names)) continue
        // collapse makes an alias variable an ordinary one: the result has
        // no characteristics that point to the linked frame
        if (anyof(names, "fralias_from")) {
            stata("capture local ccollapse_alias : isalias " + a.by[i])
            if (st_local("ccollapse_alias") == "1")
                names = select(names, names :!= "fralias_from" :& names :!= "fralias_varname")
        }
        texts = J(rows(names), 1, "")
        for (j = 1; j <= rows(names); j++) texts[j] = st_global(a.by[i] + "[" + names[j] + "]")
        a.chars[i] = &(names :+ "")
        a.texts[i] = &(texts :+ "")
    }
    if (k) {
        a.dchars = st_dir("char", "_dta", "*")
        a.dtexts = J(rows(a.dchars), 1, "")
        for (j = 1; j <= rows(a.dchars); j++) a.dtexts[j] = st_global("_dta[" + a.dchars[j] + "]")
    }
    a.labels = tokens(st_local("all_labels"))
    a.lvalues = J(1, cols(a.labels), NULL)
    a.ltexts = J(1, cols(a.labels), NULL)
    for (i = 1; i <= cols(a.labels); i++) {
        st_vlload(a.labels[i], values, texts)
        a.lvalues[i] = &(J(1, 1, values))    // a copy; arithmetic would turn .a into .
        a.ltexts[i] = &(texts :+ "")
    }
    return(a)
}

// The collapsed dataset's value labels, variables, sort marker and
// observations. The plugin stores the groups in the order of their keys, so
// only the marker is needed: without observations a sort does nothing else,
// and neither new observations nor the plugin's stores clear it. After the
// store Stata would read every group again to find them in order. Nothing is
// filled in (nofill): the plugin writes every value.
void _ccollapse_build(struct _ccollapse_info scalar a, real scalar groups)
{
    real scalar i

    for (i = 1; i <= cols(a.labels); i++) if (st_vlexists(a.labels[i])) st_vldrop(a.labels[i])
    for (i = cols(a.labels); i >= 1; i--) _ccollapse_labels_define(a.labels[i], *a.lvalues[i], *a.ltexts[i])
    if (cols(a.by)) (void) st_addvar(a.type, a.by, 1)
    (void) st_addvar(tokens(st_local("types")), tokens(st_local("targets")), 1)
    if (cols(a.by)) stata("sort " + st_local("by"), 1)
    st_addobs(groups, 1)
}

void _ccollapse_describe(struct _ccollapse_info scalar a, real scalar complete)
{
    real scalar i, j
    string rowvector news, stats, labs, fmts

    for (i = 1; i <= cols(a.by); i++) {
        st_varformat(a.by[i], a.format[i])
        // nofix: label values would widen the format to the longest label
        if (a.vallab[i] != "") stata("label values " + a.by[i] + " " + a.vallab[i] + ", nofix", 1)
        if (a.varlab[i] != "") st_varlabel(a.by[i], a.varlab[i])
        // Stata lists characteristics newest first: defining them from the
        // end of the list leaves the list as it was
        if (a.chars[i] != NULL) for (j = rows(*a.chars[i]); j >= 1; j--)
            st_global(a.by[i] + "[" + (*a.chars[i])[j] + "]", (*a.texts[i])[j])
    }
    for (j = rows(a.dchars); j >= 1; j--) st_global("_dta[" + a.dchars[j] + "]", a.dtexts[j])
    if (!complete) return
    news = tokens(st_local("targets"))
    stats = subinstr(tokens(st_local("tstats")), "_", " ")
    labs = tokens(st_local("tlabs"))
    fmts = tokens(st_local("tfmts"))
    if (st_local("clabel") == "") labs = "(" :+ stats :+ ") " :+ labs
    else labs = stats :+ " of " :+ labs
    for (i = 1; i <= cols(news); i++) {
        st_varlabel(news[i], labs[i])
        st_varformat(news[i], fmts[i])
    }
}

void _ccollapse_labels_define(string scalar name, real colvector values, string colvector text)
{
    real scalar j
    st_vlmodify(name,values,text)
    // Mata deletes empty mappings. The native command creates them; only
    // a validated label identifier, numeric code and literal empty text enter it.
    for(j=1;j<=rows(values);j++) if(text[j]=="")
        stata("label define "+name+" "+strofreal(values[j],"%21.0g")+" "+char(34)+char(34)+", modify")
}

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
