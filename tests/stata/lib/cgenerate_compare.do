* cgenerate_compare.do: helpers of tests/stata/commands/cgenerate/. Load with
* do, after validate_setup.do and logged_output.do (for _ct_output).

* _cg_compare statement [prefix] [allowerror] [route]: runs [prefix] generate
* and [prefix] cgenerate on copies of the data from the same RNG state; the
* check "[prefix] generate statement" passes with the same return code,
* output, variable order, storage types, display formats, value and variable
* labels, sort order, c(changed), RNG state and data, every numeric value
* bit for bit (the sign of zero and each missing code included). Without
* allowerror the native call must succeed. route "c" also requires that
* cgenerate ran in C (CTOOLS_cgenerate_route c; the default leaves the route
* to the size crossover).
capture program drop _cg_compare
program define _cg_compare
    args statement prefix allowerror route
    di as text `"CHECK N=`=_N': `prefix' generate `statement'"'
    tempfile expected
    local state `c(rngstate)'
    * sorts that break ties at random (bysort) draw from the sort seed
    local sortstate
    capture local sortstate `c(sortrngstate)'
    preserve
    _ct_output `prefix' generate `statement'
    local native_rc = r(rc)
    local native_output `"`r(text)'"'
    _cg_describe
    local native_desc `"`r(desc)'"'
    local native_sort : sortedby
    local native_state `c(rngstate)'
    local native_changed = c(changed)
    quietly save "`expected'"
    restore, preserve
    quietly set rngstate `state'
    if "`sortstate'" != "" quietly set sortrngstate `sortstate'
    global CTOOLS_cgenerate_used
    if "`route'" == "c" global CTOOLS_cgenerate_route c
    _ct_output `prefix' cgenerate `statement'
    local candidate_rc = r(rc)
    local candidate_output `"`r(text)'"'
    global CTOOLS_cgenerate_route
    local used "$CTOOLS_cgenerate_used"
    _cg_describe
    local candidate_desc `"`r(desc)'"'
    local candidate_sort : sortedby
    local candidate_state `c(rngstate)'
    local candidate_changed = c(changed)
    local what
    capture noisily {
        local what "native return code `native_rc'"
        if "`allowerror'" == "" assert `native_rc' == 0
        local what "return codes `native_rc' and `candidate_rc'"
        assert `native_rc' == `candidate_rc'
        local what `"output: [`macval(native_output)'] [`macval(candidate_output)']"'
        assert `"`macval(native_output)'"' == `"`macval(candidate_output)'"'
        local what `"variables: [`macval(native_desc)'] [`macval(candidate_desc)']"'
        assert `"`macval(native_desc)'"' == `"`macval(candidate_desc)'"'
        local what "sort order: [`native_sort'] [`candidate_sort']"
        assert "`native_sort'" == "`candidate_sort'"
        local what "RNG state"
        assert "`native_state'" == "`candidate_state'"
        local what "c(changed): `native_changed' `candidate_changed'"
        assert `native_changed' == `candidate_changed'
        local what "route: `used'"
        if "`route'" == "c" & !`native_rc' assert "`used'" == "c"
        local what "data (cf)"
        quietly cf _all using "`expected'", all
        local what "bits"
        _cg_bits "`expected'"
    }
    local rc = _rc
    restore
    if `rc' {
        di as error `"  differs in `macval(what)'"'
        test_fail `"`prefix' generate `statement'"' "r(`rc')"
    }
    else test_pass `"`prefix' generate `statement'"'
end

* _cg_close statement [route] [tol]: as _cg_compare for a statement that
* creates v in fast mode, where ctools' kernels may change the last bits of
* exp(), ln(), sin() and the like: the same return code, output, variables,
* RNG state and route, the same missing values (each code) and zeros (each
* sign) as generate, and every other value within relative tol (default
* 1e-15) of generate's.
capture program drop _cg_close
program define _cg_close
    args statement route tol
    if "`tol'" == "" local tol 1e-15
    di as text `"CHECK N=`=_N': generate `statement' (fast mode, within `tol')"'
    tempfile expected
    local state `c(rngstate)'
    preserve
    _ct_output generate `statement'
    local native_rc = r(rc)
    local native_output `"`r(text)'"'
    _cg_describe
    local native_desc `"`r(desc)'"'
    local native_state `c(rngstate)'
    if !`native_rc' {
        quietly keep v
        rename v __cg_native
        quietly save "`expected'"
    }
    restore, preserve
    quietly set rngstate `state'
    global CTOOLS_cgenerate_used
    if "`route'" == "c" global CTOOLS_cgenerate_route c
    _ct_output cgenerate `statement'
    local candidate_rc = r(rc)
    local candidate_output `"`r(text)'"'
    global CTOOLS_cgenerate_route
    local used "$CTOOLS_cgenerate_used"
    _cg_describe
    local candidate_desc `"`r(desc)'"'
    local candidate_state `c(rngstate)'
    local what
    capture noisily {
        local what "native return code `native_rc'"
        assert `native_rc' == 0
        local what "return codes `native_rc' and `candidate_rc'"
        assert `native_rc' == `candidate_rc'
        local what `"output: [`macval(native_output)'] [`macval(candidate_output)']"'
        assert `"`macval(native_output)'"' == `"`macval(candidate_output)'"'
        local what `"variables: [`macval(native_desc)'] [`macval(candidate_desc)']"'
        assert `"`macval(native_desc)'"' == `"`macval(candidate_desc)'"'
        local what "RNG state"
        assert "`native_state'" == "`candidate_state'"
        local what "route: `used'"
        if "`route'" == "c" assert "`used'" == "c"
        quietly merge 1:1 _n using "`expected'", nogenerate
        local what "missing values"
        quietly count if (v >= .) != (__cg_native >= .) | (__cg_native >= . & v != __cg_native)
        assert r(N) == 0
        local what "zeros or their signs"
        quietly count if (v == 0) != (__cg_native == 0) | ///
            (v == 0 & atan2(v, -1) != atan2(__cg_native, -1))
        assert r(N) == 0
        local what "a relative difference above `tol'"
        quietly count if __cg_native < . & __cg_native != 0 & ///
            abs(v - __cg_native) > `tol' * abs(__cg_native)
        assert r(N) == 0
    }
    local rc = _rc
    restore
    if `rc' {
        di as error `"  differs in `macval(what)'"'
        test_fail `"generate `statement' (fast)"' "r(`rc')"
    }
    else test_pass `"generate `statement' (fast)"'
end

* _cg_describe: r(desc) lists every variable's name, type, display format,
* value label and variable label, in order
capture program drop _cg_describe
program define _cg_describe, rclass
    local desc
    if c(k) > 0 {
        foreach v of varlist _all {
            local desc `"`macval(desc)'|`v' `: type `v'' `: format `v'' [`: value label `v''] [`: variable label `v'']"'
        }
    }
    return local desc `"`macval(desc)'"'
end

* _cg_bits file: every numeric variable agrees with the same variable of
* file bit for bit. cf already compared values (== tells the missing codes
* apart); atan2(v, -1) tells -0 (-pi) from +0 (+pi).
capture program drop _cg_bits
program define _cg_bits
    args file
    if c(k) == 0 exit
    local numeric
    foreach v of varlist _all {
        if substr("`: type `v''", 1, 3) != "str" local numeric `numeric' `v'
    }
    if "`numeric'" == "" exit
    preserve
    local i 0
    foreach v of local numeric {
        local ++i
        rename `v' __cg_mine`i'
    }
    quietly merge 1:1 _n using `"`file'"', keepusing(`numeric') nogenerate
    local i 0
    foreach v of local numeric {
        local ++i
        quietly count if __cg_mine`i' == 0 & atan2(__cg_mine`i', -1) != atan2(`v', -1)
        if r(N) {
            di as error "`v': the sign of zero differs in `r(N)' observations"
            exit 9
        }
    }
    restore
end

* _cg_missing_rows varlist: rows 1-27 of each variable get the missing codes
* ., .a, ..., .z
capture program drop _cg_missing_rows
program define _cg_missing_rows
    syntax varlist
    local row 0
    foreach code in "" `c(alpha)' {
        local ++row
        foreach v of local varlist {
            quietly replace `v' = .`code' in `row'
        }
    }
end
