* cstatsby_helpers.do: comparisons with statsby for tests/stata/commands/cstatsby/.
* Load with do, after validate_setup.do. Uses _cc_meta from ccollapse_helpers.do
* (the dataset as describe shows it, value labels included).
do "tests/stata/lib/ccollapse_helpers.do"

* cstatsby reports its route in global CTOOLS_cstatsby_route
global CTOOLS_cstatsby_report 1

* The result variables compared exactly: by() variables, counts and degrees
* of freedom. The others to 7 significant figures (1e-7 relative), and to the
* resolution of float storage (2e-7) for float variables, where two sums in a
* different order can round to neighbouring floats.
capture program drop _csb_exact
program define _csb_exact, rclass
    args v by
    local exact 0
    if `: list v in by' local exact 1
    local label : variable label `v'
    if inlist(`"`label'"', "r(N)", "e(N)", "e(df_r)", "e(df_m)", "e(rank)", "e(N_clust)") local exact 1
    return scalar exact = `exact'
end

* What statsby (or cstatsby) leaves: r() results, e(cmd), e(N), e(b), c(changed)
capture program drop _csb_state
program define _csb_state, rclass
    local sig `"N_groups=`=r(N_groups)' N_subsets=`=r(N_subsets)' by=<`r(by)'>"'
    local sig `"`sig' e(cmd)=<`e(cmd)'> e(N)=`=e(N)'"'
    capture confirm matrix e(b)
    if !_rc {
        tempname b
        matrix `b' = e(b)
        local sig `"`sig' e(b):`: colfullnames `b''="'
        forval j = 1/`=colsof(`b')' {
            local sig `"`sig' `: di %12.6g `b'[1,`j']'"'
        }
    }
    return local sig `"`sig'"'
end

* _csb_pair "name" route [cstatsby-only options] : <statsby arguments>
* runs statsby and cstatsby on the data in memory (each from the same e()
* results) and compares the return codes and, after success, the result
* datasets in full: observations and their order, names, types, formats,
* variable and value labels, characteristics, the data label, the sort
* marker, c(changed), the values, r(), e(cmd), e(N) and e(b). route is the
* route cstatsby must take (fast, generic, statsby; any: no check). route/ties
* compares the rows in the order of all their values: statsby's last sort
* (by the by() variables) puts rows with the same by() values, which total
* and subsets make with missing keys, in a random order.
capture program drop _csb_pair
program define _csb_pair
    gettoken name 0 : 0
    gettoken route 0 : 0
    local ties = strpos("`route'", "/ties") > 0
    local route : subinstr local route "/ties" ""
    gettoken extra 0 : 0, parse(":")
    if `"`extra'"' == ":" local extra
    else gettoken colon 0 : 0, parse(":")
    local args `"`0'"'
    _on_colon_parse `args'
    local before `"`s(before)'"'
    local after `"`s(after)'"'
    if `"`extra'"' != "" {
        if strpos(`"`before'"', ",") local before `"`before' `extra'"'
        else local before `"`before', `extra'"'
    }
    local why
    tempname base
    capture estimates store `base'
    local hasbase = !_rc
    preserve
    capture statsby `args'
    local rc_ref = _rc
    if !`rc_ref' {
        _csb_state
        local state_ref `"`r(sig)'"'
        local changed_ref = c(changed)
        _cc_meta
        local meta_ref `"`r(sig)'"'
        local i 0
        foreach v of varlist _all {
            local ++i
            rename `v' __r`i'
        }
        if `ties' sort _all, stable
        tempfile ref
        quietly save `"`ref'"'
    }
    restore, preserve
    if `hasbase' quietly estimates restore `base'
    else ereturn clear
    global CTOOLS_cstatsby_route
    capture cstatsby `before' : `after'
    local rc_new = _rc
    local by `"`r(by)'"'
    local took "$CTOOLS_cstatsby_route"
    if `rc_ref' != `rc_new' local why "return codes `rc_ref' (statsby) and `rc_new' (cstatsby)"
    else if `rc_ref' local why "statsby failed with r(`rc_ref'), so nothing was compared (errors go through _csb_error)"
    else if "`route'" != "any" & "`took'" != "`route'" local why "route `took', expected `route'"
    else {
        _csb_state
        local state_new `"`r(sig)'"'
        _cc_meta
        if `"`r(sig)'"' != `"`meta_ref'"' {
            local why `"description: `r(sig)' instead of `meta_ref'"'
        }
        else if c(changed) != `changed_ref' local why "c(changed) `c(changed)' instead of `changed_ref'"
        else if `"`state_new'"' != `"`state_ref'"' local why `"results `state_new' instead of `state_ref'"'
        else {
            unab mine : _all
            local by : list mine & by
            if `ties' sort _all, stable
            quietly merge 1:1 _n using `"`ref'"', nogenerate
            local i 0
            foreach v of local mine {
                local ++i
                _csb_exact `v' `"`by'"'
                capture confirm string variable `v'
                if !_rc | r(exact) quietly count if `v' != __r`i'
                else {
                    local t = cond("`: type `v''" == "float", 2e-7, 1e-7)
                    quietly count if `v' != __r`i' & ///
                        !(abs(`v' - __r`i') <= `t' * max(abs(`v'), abs(__r`i')))
                }
                if r(N) & `"`why'"' == "" local why "`r(N)' values of `v' differ"
            }
        }
    }
    restore
    if `hasbase' quietly estimates restore `base'
    if `"`why'"' == "" test_pass `"`name'"'
    else test_fail `"`name'"' `"`why'"'
end

* _csb_saved "name" route [cstatsby-only options] : <statsby arguments>
* with saving(@) standing for the file: compares the two saved files in
* full, as _csb_pair compares the datasets, and the data each command
* leaves in memory: their signature, sort marker and order of id.
capture program drop _csb_saved
program define _csb_saved
    gettoken name 0 : 0
    gettoken route 0 : 0
    * route/anyorder: data without a sort order, which statsby's sort leaves
    * with tied observations in a random order: compared sorted by id
    local anyorder = strpos("`route'", "/anyorder") > 0
    local route : subinstr local route "/anyorder" ""
    gettoken extra 0 : 0, parse(":")
    if `"`extra'"' == ":" local extra
    else gettoken colon 0 : 0, parse(":")
    local args `"`0'"'
    tempfile fref fnew
    local aref : subinstr local args "@" `"`fref'"', all
    local anew : subinstr local args "@" `"`fnew'"', all
    _on_colon_parse `anew'
    local before `"`s(before)'"'
    local after `"`s(after)'"'
    if `"`extra'"' != "" local before `"`before' `extra'"'
    local why
    preserve
    capture statsby `aref'
    local rc_ref = _rc
    if !`rc_ref' {
        local sort_ref : sortedby
        if `anyorder' sort id, stable
        quietly datasignature
        local sig_ref `r(datasignature)'
        tempvar ord
        quietly gen long `ord' = id
        mata: st_local("ids_ref", strofreal(hash1(invtokens(strofreal(st_data(., "`ord'")')))))
        drop `ord'
        _csb_state
        local state_ref `"`r(sig)'"'
    }
    restore, preserve
    global CTOOLS_cstatsby_route
    capture cstatsby `before' : `after'
    local rc_new = _rc
    local took "$CTOOLS_cstatsby_route"
    if `rc_ref' != `rc_new' local why "return codes `rc_ref' (statsby) and `rc_new' (cstatsby)"
    else if `rc_ref' local why "statsby failed with r(`rc_ref'), so nothing was compared"
    else if "`route'" != "any" & "`took'" != "`route'" local why "route `took', expected `route'"
    else {
        local sort_new : sortedby
        if `anyorder' sort id, stable
        quietly datasignature
        local sig_new `r(datasignature)'
        tempvar ord
        quietly gen long `ord' = id
        mata: st_local("ids_new", strofreal(hash1(invtokens(strofreal(st_data(., "`ord'")')))))
        drop `ord'
        _csb_state
        local state_new `"`r(sig)'"'
        if "`sort_new'" != "`sort_ref'" local why "data left sorted by <`sort_new'>, statsby <`sort_ref'>"
        else if "`sig_new'" != "`sig_ref'" local why "the data left in memory differ"
        else if "`ids_new'" != "`ids_ref'" local why "the data left in memory are in another order"
        else if `"`state_new'"' != `"`state_ref'"' local why `"results `state_new' instead of `state_ref'"'
        else {
            use `"`fref'"', clear
            _cc_meta
            local meta_ref `"`r(sig)'"'
            local i 0
            foreach v of varlist _all {
                local ++i
                rename `v' __r`i'
            }
            tempfile ref
            quietly save `"`ref'"'
            use `"`fnew'"', clear
            _cc_meta
            if `"`r(sig)'"' != `"`meta_ref'"' local why `"saved file: `r(sig)' instead of `meta_ref'"'
            else {
                unab mine : _all
                quietly merge 1:1 _n using `"`ref'"', nogenerate
                local i 0
                foreach v of local mine {
                    local ++i
                    capture confirm string variable `v'
                    if !_rc quietly count if `v' != __r`i'
                    else {
                        local t = cond("`: type `v''" == "float", 2e-7, 1e-7)
                        quietly count if `v' != __r`i' & ///
                            !(abs(`v' - __r`i') <= `t' * max(abs(`v'), abs(__r`i')))
                    }
                    if r(N) & `"`why'"' == "" local why "`r(N)' values of `v' differ in the saved file"
                }
            }
        }
    }
    restore
    if `"`why'"' == "" test_pass `"`name'"'
    else test_fail `"`name'"' `"`why'"'
end

* What a command prints, and its return code. Must run with output on.
capture program drop _csb_output
program define _csb_output, rclass
    _ct_loud _csb_output
    tempfile log
    tempname handle
    quietly log using `"`log'"', text replace name(__csb_output) nomsg
    capture noisily `0'
    local rc = _rc
    quietly log close __csb_output
    file open `handle' using `"`log'"', read text
    file read `handle' line
    local text
    while r(eof) == 0 {
        local text `"`text';`macval(line)'"'
        file read `handle' line
    }
    file close `handle'
    return local text `"`text'"'
    return scalar rc = `rc'
end

* _csb_print "name" : <statsby arguments>
* both commands print the same (legend, dots, notes, messages) and return
* the same code
capture program drop _csb_print
program define _csb_print
    _ct_loud _csb_print
    gettoken name 0 : 0
    gettoken colon 0 : 0, parse(":")
    local args `"`0'"'
    preserve
    noisily _csb_output statsby `args'
    local rc_ref = r(rc)
    local text_ref `"`r(text)'"'
    restore, preserve
    noisily _csb_output cstatsby `args'
    local rc_new = r(rc)
    local text_new `"`r(text)'"'
    restore
    if `rc_ref' != `rc_new' {
        test_fail `"`name'"' "return codes `rc_ref' (statsby) and `rc_new' (cstatsby)"
    }
    else if `"`text_ref'"' != `"`text_new'"' {
        test_fail `"`name'"' `"printed `text_new' instead of `text_ref'"'
    }
    else test_pass `"`name'"'
end

* _csb_error "name" : <statsby arguments>
* both commands fail with the same return code and message, and leave the
* data as they were
capture program drop _csb_error
program define _csb_error
    _ct_loud _csb_error
    gettoken name 0 : 0
    gettoken colon 0 : 0, parse(":")
    local args `"`0'"'
    preserve
    noisily _csb_output statsby `args'
    local rc_ref = r(rc)
    local text_ref `"`r(text)'"'
    quietly datasignature
    local after_ref `r(datasignature)'
    restore, preserve
    noisily _csb_output cstatsby `args'
    local rc_new = r(rc)
    local text_new `"`r(text)'"'
    quietly datasignature
    local after_new `r(datasignature)'
    restore
    if `rc_ref' == 0 | `rc_ref' != `rc_new' {
        test_fail `"`name'"' "return codes `rc_ref' (statsby) and `rc_new' (cstatsby)"
    }
    else if `"`text_ref'"' != `"`text_new'"' {
        test_fail `"`name'"' `"message `text_new' instead of `text_ref'"'
    }
    else if "`after_ref'" != "`after_new'" test_fail `"`name'"' "the data left differ"
    else test_pass `"`name'"'
end
