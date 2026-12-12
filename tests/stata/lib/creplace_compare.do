* creplace_compare.do: helpers of tests/stata/commands/creplace/. Load with do,
* after validate_setup.do and logged_output.do (for _ct_output).

* _cr_compare statement [prefix] [allowerror]: runs [prefix] replace and
* [prefix] creplace on copies of the data from the same RNG state; the check
* "[prefix] replace statement" passes with the same return code, output,
* types, sort order, RNG state and data (and, without allowerror, a native
* call that succeeded)
capture program drop _cr_compare
program define _cr_compare
    args statement prefix allowerror
    di as text `"CHECK N=`=_N': `prefix' replace `statement'"'
    tempfile expected
    local state `c(rngstate)'
    preserve
    _ct_output `prefix' replace `statement'
    local native_rc = r(rc)
    local native_output `"`r(text)'"'
    local native_types
    foreach v of varlist _all {
        local native_types "`native_types' `: type `v''"
    }
    local native_sort : sortedby
    local native_state `c(rngstate)'
    quietly save "`expected'"
    restore
    quietly set rngstate `state'
    _ct_output `prefix' creplace `statement'
    local candidate_rc = r(rc)
    local candidate_output `"`r(text)'"'
    local candidate_types
    foreach v of varlist _all {
        local candidate_types "`candidate_types' `: type `v''"
    }
    local candidate_sort : sortedby
    local candidate_state `c(rngstate)'
    capture noisily {
        if "`allowerror'" == "" assert `native_rc' == 0
        assert `native_rc' == `candidate_rc'
        assert `"`macval(native_output)'"' == `"`macval(candidate_output)'"'
        assert "`native_types'" == "`candidate_types'"
        assert "`native_sort'" == "`candidate_sort'"
        assert "`native_state'" == "`candidate_state'"
        quietly cf _all using "`expected'", all
    }
    if _rc test_fail `"`prefix' replace `statement'"' "r(`=_rc')"
    else test_pass `"`prefix' replace `statement'"'
end

* _cr_missing_rows varlist: rows 1-27 of each variable get the missing codes
* ., .a, ..., .z
capture program drop _cr_missing_rows
program define _cr_missing_rows
    syntax varlist
    local row 0
    foreach code in "" `c(alpha)' {
        local ++row
        foreach v of local varlist {
            quietly replace `v' = .`code' in `row'
        }
    }
end

* _cr_direct plugin varlist, target(#) expr() [where() scalars() done(#)]:
* calls the creplace plugin directly with the locals creplace.ado passes it.
* plugin must be defined in the do-file itself (_ctools_load, then program
* plugin, plugin using("`__ctools_plugin'")): a plugin program defined inside
* a program is gone once that program returns
* (double target: the target'th variable of varlist; where() is the if
* condition; scalars() the scalars bound to literals) and asserts that it
* reported done (1: executed in C, 0: refused before any write)
capture program drop _cr_direct
program define _cr_direct
    syntax anything, target(integer) expr(string asis) ///
        [where(string asis) scalars(string) done(integer 1)]
    gettoken plugin __cr_vars : anything
    local __cr_vars `__cr_vars'
    local __cr_target `target'
    local __cr_type double
    local __cr_expr `"`expr'"'
    local __cr_if `"`where'"'
    local __cr_scalars `scalars'
    local __cr_done 0
    plugin call `plugin' `__cr_vars', "creplace"
    assert `__cr_done' == `done'
end
