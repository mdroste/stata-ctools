* Helpers for tests that read a command's output back from a log, and an
* instrumental-variables panel. Load with do, after validate_setup.do, which defines _ct_loud.
* run_logged <file> : <command> runs the command with its output also written
* to a text log, and returns the command's return code
capture program drop run_logged
program run_logged
    _ct_loud run_logged
    gettoken file 0 : 0
    gettoken colon 0 : 0
    quietly log using `"`file'"', text replace name(logged)
    capture noisily `0'
    local rc = _rc
    quietly log close logged
    exit `rc'
end

* log_lines <file> <text>: r(n) lines of the log containing text, and
* r(lines) those lines (trimmed, joined by |)
capture program drop log_lines
program log_lines, rclass
    args file text
    tempname fh
    local n = 0
    local lines
    file open `fh' using `"`file'"', read text
    file read `fh' line
    while r(eof) == 0 {
        if strpos(`"`macval(line)'"', `"`text'"') {
            local ++n
            local trimmed = strtrim(`"`macval(line)'"')
            local lines `"`macval(lines)'|`macval(trimmed)'"'
        }
        file read `fh' line
    }
    file close `fh'
    return scalar n = `n'
    return local lines `"`macval(lines)'"'
end

* make_iv_panel: a panel with five instruments, clusters and weights
capture program drop make_iv_panel
program make_iv_panel
    clear
    set obs 400
    gen id = ceil(_n / 20)
    bysort id: gen t = _n
    xtset id t
    gen cl = mod(id, 7)
    gen cl2 = mod(t, 5)
    forvalues j = 1/5 {
        gen z`j' = rnormal()
    }
    gen w = rnormal()
    gen u = rnormal()
    gen x = z1 + .5*z2 + .3*z3 + .2*z4 + .1*z5 + u + rnormal()
    gen x2 = z2 - z3 + .5*z5 + rnormal()
    gen y = 1 + x + .5*w + 2*u + rnormal() + id / 10
    gen wt = runiform() + .5
end

* _ct_output runs a command and returns its output (r(text), lines joined
* by |) and return code (r(rc)). _ct_same_output runs a native and a ctools
* command on copies of the data in memory and passes when the output, return
* code, variable names and types, and (unless "nodata") values agree.
capture program drop _ct_output
program define _ct_output, rclass
    _ct_loud _ct_output
    tempfile f
    tempname fh
    capture log close _ctout
    quietly log using `"`f'"', text replace name(_ctout)
    capture noisily `0'
    local rc = _rc
    quietly log close _ctout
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
    return local text `"`macval(text)'"'
    return scalar rc = `rc'
end
capture program drop _ct_same_output
program define _ct_same_output
    args name native ctools nodata
    tempfile want
    preserve
    _ct_output `native'
    local want_text `"`r(text)'"'
    local want_rc = r(rc)
    local want_vars
    local want_types
    forvalues j = 1/`c(k)' {
        mata: st_local("v", st_varname(`j'))
        local want_vars `want_vars' `v'
        local want_types `want_types' `: type `v''
    }
    capture quietly save `"`want'"', emptyok
    restore, preserve
    _ct_output `ctools'
    local got_text `"`r(text)'"'
    local got_rc = r(rc)
    local got_vars
    local got_types
    forvalues j = 1/`c(k)' {
        mata: st_local("v", st_varname(`j'))
        local got_vars `got_vars' `v'
        local got_types `got_types' `: type `v''
    }
    local same_data = 1
    if "`nodata'" == "" & "`got_vars'" != "" {
        capture cf _all using `"`want'"'
        local same_data = !_rc
    }
    restore
    if "`nodata'" != "" {
        local want_vars
        local got_vars
        local want_types
        local got_types
    }
    if `"`macval(want_text)'"' == `"`macval(got_text)'"' & `want_rc' == `got_rc' & ///
        "`want_vars'" == "`got_vars'" & "`want_types'" == "`got_types'" & `same_data' {
        test_pass "`name'"
    }
    else {
        noisily di as error `"`name': ctools [`macval(got_text)'] rc `got_rc' vars `got_vars' (`got_types')"'
        noisily di as error `"`name': native [`macval(want_text)'] rc `want_rc' vars `want_vars' (`want_types') same data `same_data'"'
        test_fail "`name'" "output, return code, variables or data differ from the native command"
    }
end
