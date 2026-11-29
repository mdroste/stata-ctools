* Helpers for tests that read a command's output back from a log, and an
* instrumental-variables panel. Load with do, after validate_setup.do, which defines _ct_loud.
* run_logged <file> : <command> runs the command with its output also written
* to a text log, and returns the command's return code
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
