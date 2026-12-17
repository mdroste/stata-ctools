* cappend_helpers.do: comparison with append for tests/stata/commands/cappend/.
* Load with do, after validate_setup.do and rollback_helpers.do.

* _cappend_parity, files() testname() [opts() copts() rc(#) master()]:
* run append using files(), opts(options) and cappend with the same
* arguments on the same master (the data in memory, or the file master())
* and compare return codes and, when
* append succeeds, everything it leaves: the values bit for bit (cf, all,
* and datasignature), N, variable order, storage types, formats, variable
* and value labels, value-label definitions, notes and other
* characteristics, the data label, the sort marker and c(changed)
* (_ctools_rb_state), and the r() that describe using leaves. When both
* fail, cappend must leave the master exactly as it was (append may keep
* the files before the one that failed). copts() adds cappend options
* (threads(), verbose, ...). rc() is the return code both must fail with:
* -1 (the default) both must succeed, -2 both must fail with the same code,
* -3 either, the same for both. route() is the route every file must take
* ($CTOOLS_cappend_route): plugin (the default: the plugin writes the
* observations), template (after append of the template), same (without
* it: the file changes no variable), native (append itself) or any; each
* keeps small files on the plugin, auto does not (the hook unset), and
* auto:<route> asserts the route with the small-file rules in force. cappend
* must leave no undo record, scalar, external or frame behind.
capture program drop _cappend_parity
program define _cappend_parity
    syntax, files(string asis) testname(string) [opts(string asis) copts(string asis) ///
        rc(integer -1) master(string) route(string)]
    tempfile input ref
    if `"`master'"' != "" quietly use `"`master'"', clear
    quietly save `"`input'"', emptyok replace
    _ctools_rb_state
    local st_input `"`r(state)'"'
    * both commands start from the same saved master (use can list value
    * labels in another order than the dataset in memory had them)
    quietly use `"`input'"', clear
    mata: st_updata(0)

    capture append using `files', `opts'
    local rc_native = _rc
    local r_native `"N=`r(N)' k=`r(k)' width=`r(width)' label=`r(datalabel)'"'
    _ctools_rb_state
    local st_native `"`r(state)'"'
    quietly save `"`ref'"', emptyok replace

    quietly use `"`input'"', clear
    mata: st_updata(0)
    local frames_before
    if c(stata_version) >= 16 {
        quietly frames dir
        local frames_before `"`r(frames)'"'
    }
    if "`route'" == "" local route plugin
    if "`route'" == "auto" local route
    global CTOOLS_cappend_route `route'
    capture cappend using `files', `opts' `copts'
    local rc_ctools = _rc
    global CTOOLS_cappend_route
    local r_ctools `"N=`r(N)' k=`r(k)' width=`r(width)' label=`r(datalabel)'"'
    _ctools_rb_state
    local st_ctools `"`r(state)'"'
    local left : all globals "CTOOLS_u_cappend*"
    if "$CTOOLS_cappend_tpl" != "" local left `left' CTOOLS_cappend_tpl
    foreach s in time_plan time_fill time_read time_setup time_widen threads_max openmp_enabled {
        capture confirm scalar _cappend_`s'
        if !_rc local left `left' _cappend_`s'
    }
    foreach e in __cappend_undo __cappend_order {
        mata: st_local("ext", strofreal(findexternal("`e'") != NULL))
        if `ext' local left `left' `e'
    }
    local frames_after
    if c(stata_version) >= 16 {
        quietly frames dir
        local frames_after `"`r(frames)'"'
    }

    if `rc_native' != `rc_ctools' {
        test_fail "`testname'" "append r(`rc_native'), cappend r(`rc_ctools')"
        exit
    }
    if (`rc' >= 0 & `rc_native' != `rc') | (`rc' == -2 & !`rc_native') {
        test_fail "`testname'" "both r(`rc_native'), expected r(`rc')"
        exit
    }
    if `rc' == -1 & `rc_native' {
        test_fail "`testname'" "append failed with r(`rc_native'), so nothing was compared"
        exit
    }
    if "`left'" != "" | `"`frames_before'"' != `"`frames_after'"' {
        test_fail "`testname'" "left behind: `left' frames [`frames_after']"
        exit
    }
    if `rc_native' {
        * a failed cappend leaves the master as it was
        mata: st_local("same", strofreal(st_local("st_input") == st_local("st_ctools")))
        capture cf _all using `"`input'"', all
        if !`same' | _rc {
            test_fail "`testname'" "the failed cappend changed the master"
        }
        else test_pass "`testname'"
        exit
    }
    mata: st_local("same", strofreal(st_local("st_native") == st_local("st_ctools")))
    if !`same' {
        mata: st_local("diff", _cappend_firstdiff(st_local("st_native"), st_local("st_ctools")))
        test_fail "`testname'" `"state differs: `diff'"'
        exit
    }
    capture cf _all using `"`ref'"', all
    if _rc {
        test_fail "`testname'" "values differ from append's"
        exit
    }
    if `"`r_native'"' != `"`r_ctools'"' {
        test_fail "`testname'" `"r() differs: append `r_native', cappend `r_ctools'"'
        exit
    }
    test_pass "`testname'"
end

capture mata: mata drop _cappend_firstdiff()
capture mata: mata drop _cappend_cut()
mata:
/* Copy the first n bytes of file from to file to (a damaged dataset) */
void _cappend_cut(string scalar from, string scalar to, real scalar n)
{
    real scalar fh
    string scalar bytes

    fh = fopen(from, "r")
    bytes = fread(fh, n)
    fclose(fh)
    if (fileexists(to)) unlink(to)
    fh = fopen(to, "w")
    fwrite(fh, bytes)
    fclose(fh)
}

/* The first differing item of two _ctools_rb_state strings (items separated
   by " | " or " || ") */
string scalar _cappend_firstdiff(string scalar a, string scalar b)
{
    string rowvector x, y
    real scalar i

    x = tokens(subinstr(a, " || ", " | "), "|")
    y = tokens(subinstr(b, " || ", " | "), "|")
    for (i = 1; i <= min((cols(x), cols(y))); i++) {
        if (x[i] != y[i]) return("append [" + x[i] + "] cappend [" + y[i] + "]")
    }
    return("append has " + strofreal(cols(x)) + " items, cappend " + strofreal(cols(y)))
}
end

* _cappend_values <var> <type> [, ext]: fill numeric variable var with values
* that storage type type holds (its extremes among them), about one in ten
* missing (with ext, extended missing values .a to .z as well). Strings: str#
* values of all lengths up to the width, some empty, some of full width.
capture program drop _cappend_values
program define _cappend_values
    syntax namelist(min=2 max=2) [, EXT]
    gettoken v type : namelist
    local type = strtrim("`type'")
    if substr("`type'", 1, 3) == "str" {
        local w = substr("`type'", 4, .)
        if "`w'" == "L" local w 40
        quietly replace `v' = substr("abcdefghijklmnopqrstuvwxyz0123456789ABCDEFGHIJ" * 50, ///
            1 + mod(_n, 7), mod(_n * 13, `w' + 1))
        quietly replace `v' = "" if mod(_n, 11) == 0
        quietly replace `v' = "é" + substr(`v', 1, `w' - 2) if mod(_n, 17) == 0 & `w' >= 2
        exit
    }
    if "`type'" == "byte" quietly replace `v' = mod(_n * 7, 228) - 127
    else if "`type'" == "int" quietly replace `v' = mod(_n * 7919, 65508) - 32767
    else if "`type'" == "long" quietly replace `v' = (mod(_n * 104729, 2000003) - 1000001) * 2147
    else if "`type'" == "float" quietly replace `v' = (runiform() - 0.5) * 10^floor(runiform() * 60 - 30)
    else quietly replace `v' = (runiform() - 0.5) * 10^floor(runiform() * 600 - 300)
    * the extremes of the type
    quietly replace `v' = cond(mod(_n, 2), c(min`type'), c(max`type')) in 1/2
    quietly replace `v' = . if mod(_n, 10) == 3
    if "`ext'" != "" {
        local k 0
        foreach l in `c(alpha)' {
            quietly replace `v' = .`l' if mod(_n, 10) == 4 & mod(floor(_n / 10), 26) == `k'
            local ++k
        }
    }
end

* _cappend_var <name> <type> [, ext]: a new variable of storage type type,
* filled by _cappend_values
capture program drop _cappend_var
program define _cappend_var
    syntax namelist(min=2 max=2) [, EXT]
    gettoken v type : namelist
    local type = strtrim("`type'")
    if substr("`type'", 1, 3) == "str" quietly gen `type' `v' = ""
    else quietly gen `type' `v' = .
    _cappend_values `v' `type', `ext'
end
