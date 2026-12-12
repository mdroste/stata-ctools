* cjoinby_helpers.do: comparison with joinby for tests/stata/commands/cjoinby/.
* Load with do, after validate_setup.do and rollback_helpers.do.

* _cjoinby_parity: run joinby and cjoinby on the same master and using data
* and compare return codes and, when both succeed, everything joinby leaves:
* the observations (joinby's order within ties depends on the sort seed, so
* both results are compared in the order of all variables), variable order,
* storage types, formats, variable and value labels, value-label definitions,
* notes and other characteristics, the data label, the sort marker and
* c(changed) (_ctools_rb_state). A sort marker must also hold in cjoinby's
* own order. cjoinby must leave no frame and no new CTOOLS_cjoinby* global
* behind. joinby must succeed unless rc() gives the return code both must
* fail with; then the master must be as it was.
capture program drop _cjoinby_parity
program define _cjoinby_parity
    syntax, master(string) using(string) testname(string) [keys(string) ///
        opts(string asis) copts(string asis) rc(integer -1)]
    tempfile ref
    quietly use `"`master'"', clear
    capture joinby `keys' using `"`using'"', `opts'
    local rc_native = _rc
    if !`rc_native' {
        _ctools_rb_state
        local st_native `"`r(state)'"'
        local all
        foreach v of varlist _all {
            local all `all' `v'
        }
        sort `all'
        quietly save `"`ref'"'
    }
    quietly use `"`master'"', clear
    _ctools_rb_state
    local st_before `"`r(state)'"'
    quietly frames dir
    local frames_before `"`r(frames)'"'
    local globals_before : all globals "CTOOLS_cjoinby*"
    capture cjoinby `keys' using `"`using'"', `opts' `copts'
    local rc_ctools = _rc
    quietly frames dir
    local frames_after `"`r(frames)'"'
    local globals_after : all globals "CTOOLS_cjoinby*"
    local left : list globals_after - globals_before
    if `rc_native' != `rc_ctools' {
        test_fail "`testname'" "joinby r(`rc_native'), cjoinby r(`rc_ctools')"
        exit
    }
    if `rc' >= 0 & `rc_native' != `rc' {
        test_fail "`testname'" "both r(`rc_native'), expected r(`rc')"
        exit
    }
    if `rc' < 0 & `rc_native' {
        test_fail "`testname'" "joinby failed with r(`rc_native'), so nothing was compared"
        exit
    }
    if `"`frames_before'"' != `"`frames_after'"' | "`left'" != "" {
        test_fail "`testname'" "left behind: frames [`frames_after'] globals [`left']"
        exit
    }
    if `rc_native' {
        _ctools_rb_state
        local st_after `"`r(state)'"'
        mata: st_local("same", strofreal(st_local("st_before") == st_local("st_after")))
        capture cf _all using `"`master'"', all
        if !`same' | _rc {
            test_fail "`testname'" "the master changed after r(`rc_ctools')"
        }
        else test_pass "`testname'"
        exit
    }
    _ctools_rb_state
    local st_ctools `"`r(state)'"'
    mata: st_local("same", strofreal(st_local("st_native") == st_local("st_ctools")))
    if !`same' {
        mata: _cjoinby_first_difference(st_local("st_native"), st_local("st_ctools"))
        test_fail "`testname'" `"state differs: joinby [`macval(d_native)'] cjoinby [`macval(d_ctools)']"'
        exit
    }
    local sortedby : sortedby
    if "`sortedby'" != "" & _N > 0 {
        tempvar pos
        quietly generate long `pos' = _n
        sort `sortedby', stable
        capture assert `pos' == _n
        if _rc {
            test_fail "`testname'" "the data are not in the order of the sort marker (`sortedby')"
            exit
        }
        drop `pos'
    }
    sort `all'
    capture cf _all using `"`ref'"', all
    if _rc test_fail "`testname'" "observations differ from joinby (cf r(`=_rc'))"
    else test_pass "`testname'"
end

capture mata: mata drop _cjoinby_first_difference()
mata:
/* Where two state strings first differ, with some context, in locals
   d_native and d_ctools */
void _cjoinby_first_difference(string scalar a, string scalar b)
{
    real scalar i, n

    n = min((strlen(a), strlen(b)))
    for (i = 1; i <= n; i++) {
        if (substr(a, i, 1) != substr(b, i, 1)) break
    }
    st_local("d_native", substr(a, max((1, i - 60)), 140))
    st_local("d_ctools", substr(b, max((1, i - 60)), 140))
}
end
