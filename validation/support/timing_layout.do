* _ct_timing_layout "name" title prefix sections `"plain"' `"verbose"'
*
* Runs a command on copies of the data in memory, without and then with
* verbose (the same seed before each), and passes when the verbose run
* prints what the plain run prints, followed by one timing breakdown in the
* layout of _ctools_timing and nothing else: a rule, "<title> timing
* breakdown:", a rule, the sections listed in sections (c: C plugin
* internals and total; s: Stata overhead and total; threads: thread
* diagnostics), the wall clock total, every "sec" in the column the helper
* puts it in (a label longer than 23 characters pushes it out), no line that
* starts with "<title>:" (the old one-line verbose messages), and, after the
* thread diagnostics, a closing rule. Both runs must succeed and leave the
* same data, sort order, r() (set to a marker before each run, so that a
* command that leaves r() alone must leave the marker), and global scalars
* named <prefix>* with the same names and, except the _time_ ones, the same
* values (prefix . for none).
* Must run with output on (noisily).
capture program drop _ct_timing_layout
program define _ct_timing_layout
    _ct_loud _ct_timing_layout
    args name title prefix sections plain verbose
    if "`prefix'" == "." local prefix
    tempfile want
    preserve
    set seed 20261127
    _ct_timing_marker
    _ct_timing_run q `"`plain'"' "`prefix'"
    quietly save `"`want'"', emptyok
    restore, preserve
    set seed 20261127
    _ct_timing_marker
    _ct_timing_run v `"`verbose'"' "`prefix'"
    capture cf _all using `"`want'"'
    local same = !_rc
    restore
    local rule : di _dup(55) "-"
    local qlen = strlen(`"`macval(qtext)'"')
    local rest = substr(`"`macval(vtext)'"', `qlen' + 1, .)
    local nbreak = (strlen(`"`macval(vtext)'"') - ///
        strlen(subinstr(`"`macval(vtext)'"', "timing breakdown:", "", .))) / 17
    * rows whose " sec" is not where _ctools_timing puts it, after the %8.4f
    * number in columns 29 to 36
    local misaligned 0
    local lines `"`rest'"'
    while `"`lines'"' != "" {
        local p = strpos(`"`lines'"', "|")
        if !`p' local p = strlen(`"`lines'"') + 1
        local line = substr(`"`lines'"', 1, `p' - 1)
        local lines = substr(`"`lines'"', `p' + 1, .)
        if strpos(`"`line'"', " sec") & substr(`"`line'"', 37, 4) != " sec" local ++misaligned
    }
    local threads : list posof "threads" in sections
    local why
    if `qrc' | `vrc' local why "return codes `qrc' and `vrc'"
    else if substr(`"`macval(vtext)'"', 1, `qlen') != `"`macval(qtext)'"' local why "the plain output does not come first"
    else if `nbreak' != 1 local why "`nbreak' timing breakdowns"
    else if substr(`"`rest'"', 1, 2 * 56 + strlen("`title' timing breakdown:|")) != ///
        "`rule'|`title' timing breakdown:|`rule'|" local why "the breakdown does not open with its title between rules"
    else if `threads' & substr(`"`rest'"', -56, .) != "`rule'|" local why "the breakdown does not end with a rule"
    else if strpos("|" + `"`macval(vtext)'"', "|`title':") local why "a `title': message line"
    else if !strpos(`"`rest'"', "|    Wall clock total:") local why "no wall clock total"
    else if `misaligned' local why "`misaligned' rows with sec out of column"
    else if !`same' local why "the data differ"
    else if "`qsorted'" != "`vsorted'" local why "sort order `qsorted' and `vsorted'"
    else if `"`qr'"' != `"`vr'"' local why `"r() differs: `qr' and `vr'"'
    else if "`qsc'" != "`vsc'" local why "scalars differ: `qsc' and `vsc'"
    foreach s of local sections {
        if "`why'" != "" continue, break
        if "`s'" == "c" & !(strpos(`"`rest'"', "|  C plugin internals:|") & ///
            strpos(`"`rest'"', "|    C plugin total:")) local why "no C plugin section"
        if "`s'" == "s" & !(strpos(`"`rest'"', "|  Stata overhead:|") & ///
            strpos(`"`rest'"', "|    Stata overhead total:")) local why "no Stata overhead section"
        if "`s'" == "threads" & !(strpos(`"`rest'"', "|  Thread diagnostics:|    OpenMP enabled:") & ///
            strpos(`"`rest'"', "|    Max threads available:")) local why "no thread diagnostics"
    }
    if "`why'" == "" test_pass `"`name'"'
    else test_fail `"`name'"' `"`why'"'
end

* r() holds only r(marker) = 42
capture program drop _ct_timing_marker
program define _ct_timing_marker, rclass
    return scalar marker = 42
end

* _ct_timing_run p `"command"' prefix runs the command with its output
* logged and leaves in the caller's locals <p>text (the nonblank lines, each
* followed by |), <p>rc, <p>r (r() as name=value), <p>sorted and <p>sc (the
* scalars <prefix>*, their values except the _time_ ones)
capture program drop _ct_timing_run
program define _ct_timing_run
    args p command prefix
    tempfile f
    tempname fh
    capture log close _cttl
    quietly log using `"`f'"', text replace name(_cttl)
    capture noisily `command'
    local rc = _rc
    local rr
    local names : r(scalars)
    foreach s of local names {
        local rr `"`rr' `s'=`=string(r(`s'), "%21.0g")'"'
    }
    local names : r(macros)
    foreach m of local names {
        local rr `"`rr' `m'=`r(`m')'"'
    }
    quietly log close _cttl
    local text
    file open `fh' using `"`f'"', read text
    file read `fh' line
    while !r(eof) {
        if `"`macval(line)'"' != "" & substr(`"`macval(line)'"', 1, 5) != "r; t=" {
            local text `"`macval(text)'`macval(line)'|"'
        }
        file read `fh' line
    }
    file close `fh'
    local sc
    if "`prefix'" != "" {
        local names : all scalars "`prefix'*"
        local names : list sort names
        foreach s of local names {
            if strpos("`s'", "_time_") local sc `sc' `s'
            else local sc `sc' `s'=`=string(scalar(`s'), "%21.0g")'
        }
    }
    local sorted : sortedby
    c_local `p'text `"`macval(text)'"'
    c_local `p'rc `rc'
    c_local `p'r `"`rr'"'
    c_local `p'sorted `sorted'
    c_local `p'sc `sc'
end
