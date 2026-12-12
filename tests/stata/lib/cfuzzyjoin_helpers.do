* cfuzzyjoin_helpers.do: comparison helpers of tests/stata/commands/cfuzzyjoin/
* (against reclink 1.7, matchit 1.5.2 and strgroup 1.0.4 from SSC). Load with
* do, after validate_setup.do.

* _cfj_rows v1 [v2 ...] : "a" "b" ... makes a dataset of string variables
* v1 v2 ... from the quoted values, row by row (input cannot be used inside a
* program, and its end line would end one)
capture program drop _cfj_rows
program define _cfj_rows
    gettoken vars 0 : 0, parse(":")
    gettoken colon 0 : 0, parse(":")
    clear
    foreach v of local vars {
        quietly gen str244 `v' = ""
    }
    local i 0
    while `"`0'"' != "" {
        local ++i
        quietly set obs `i'
        foreach v of local vars {
            gettoken s 0 : 0
            quietly replace `v' = `"`s'"' in `i'
        }
    }
    quietly compress
end

* r(desc): names, storage types, formats, value labels, variable labels, then
* the characteristics (notes included) of each variable, in sorted order, and
* the value-label names
capture program drop _cfj_describe
program define _cfj_describe, rclass
    local d
    foreach v of varlist _all {
        local d `d' `v':`: type `v'':`: format `v'':`: value label `v'':`: var label `v''
        local chars : char `v'[]
        local chars : list sort chars
        foreach c of local chars {
            local d `d' `v'[`c']=`: char `v'[`c']'
        }
    }
    quietly label dir
    local labels `r(names)'
    local labels : list sort labels
    local d `d' labels:`labels'
    return local desc `"`d'"'
end

* strgroup and cfuzzyjoin group on the data in memory: the same return code
* and the same group numbers. Leaves the data with __g2 and __g1 when both
* succeed.
capture program drop _cfj_gpar
program define _cfj_gpar
    syntax anything(name=var) [if] [in], testname(string) [opts(string asis) by(varlist)]
    tempfile data ref
    quietly save `data'
    local byp
    if "`by'" != "" local byp by `by':
    capture `byp' strgroup `var' `if' `in', gen(__g1) `opts' force
    local rc1 = _rc
    if !`rc1' {
        keep __g1
        quietly save `ref'
    }
    quietly use `data', clear
    capture `byp' cfuzzyjoin group `var' `if' `in', gen(__g2) `opts'
    local rc2 = _rc
    if `rc1' != `rc2' {
        test_fail "`testname'" "strgroup r(`rc1'), cfuzzyjoin r(`rc2')"
        exit
    }
    if `rc1' {
        test_pass "`testname'"
        exit
    }
    quietly merge 1:1 _n using `ref', nogen
    capture assert __g1 == __g2
    if _rc {
        quietly count if __g1 != __g2
        test_fail "`testname'" "`r(N)' group numbers differ from strgroup"
    }
    else test_pass "`testname'"
end

* matchit and cfuzzyjoin match on two columns: the same scores (to tol,
* relative, when given). When matchit fails, cfuzzyjoin must fail with the
* same code. The data are left as they were.
capture program drop _cfj_cpar
program define _cfj_cpar
    syntax varlist(min=2 max=2), testname(string) [opts(string asis) tol(real 0)]
    tempfile data ref
    quietly save `data'
    capture matchit `varlist', `opts' gen(__s1)
    local rc1 = _rc
    if `rc1' {
        quietly use `data', clear
        capture cfuzzyjoin match `varlist', `opts' gen(__s2)
        if _rc == `rc1' test_pass "`testname'"
        else test_fail "`testname'" "matchit r(`rc1'), cfuzzyjoin r(`=_rc')"
        quietly use `data', clear
        exit
    }
    keep __s1
    quietly save `ref'
    quietly use `data', clear
    capture cfuzzyjoin match `varlist', `opts' gen(__s2)
    if _rc {
        test_fail "`testname'" "cfuzzyjoin r(`=_rc')"
        quietly use `data', clear
        exit
    }
    quietly merge 1:1 _n using `ref', nogen
    if `tol' == 0 capture assert __s1 == __s2
    else capture assert reldif(__s1, __s2) <= `tol'
    if _rc {
        quietly count if !(reldif(__s1, __s2) <= `tol')
        test_fail "`testname'" "`r(N)' scores differ from matchit"
    }
    else test_pass "`testname'"
    quietly use `data', clear
end

* matchit and cfuzzyjoin match with using: the same return code, pairs,
* scores, variable names, storage types and formats (rows sorted on all
* variables, so duplicated identifiers are compared too; with tol, scores to
* tol relative, pairs matched on the two identifiers). The data are left as
* they were.
capture program drop _cfj_ipar
program define _cfj_ipar
    syntax anything(name=vars), using(string) testname(string) [opts(string asis) tol(real 0)]
    tempfile data ref
    quietly save `data'
    capture matchit `vars' using `"`using'"', `opts' override
    local rc1 = _rc
    if !`rc1' {
        quietly describe, varlist
        local v1 `r(varlist)'
        local t1
        foreach v of local v1 {
            local t1 `t1' `: type `v'':`: format `v''
        }
        local N1 = _N
        local sortv : word 1 of `v1'
        local sortu : word 3 of `v1'
        if `tol' == 0 sort _all
        else sort `sortv' `sortu'
        quietly save `ref'
    }
    quietly use `data', clear
    capture cfuzzyjoin match `vars' using `"`using'"', `opts' override
    local rc2 = _rc
    if `rc1' != `rc2' {
        test_fail "`testname'" "matchit r(`rc1'), cfuzzyjoin r(`rc2')"
        quietly use `data', clear
        exit
    }
    if `rc1' {
        test_pass "`testname'"
        quietly use `data', clear
        exit
    }
    quietly describe, varlist
    local v2 `r(varlist)'
    local t2
    foreach v of local v2 {
        local t2 `t2' `: type `v'':`: format `v''
    }
    if "`v1'" != "`v2'" | "`t1'" != "`t2'" | `N1' != _N {
        test_fail "`testname'" "variables [`v1'] [`t1'] N=`N1' vs [`v2'] [`t2'] N=`=_N'"
        quietly use `data', clear
        exit
    }
    if `tol' == 0 {
        sort _all
        capture cf _all using `ref'
        local rc = _rc
    }
    else {
        sort `sortv' `sortu'
        local sc : word 5 of `v2'
        rename `sc' __mine
        quietly merge 1:1 `sortv' `sortu' using `ref'
        capture assert _merge == 3 & reldif(__mine, `sc') <= `tol'
        local rc = _rc
    }
    if `rc' test_fail "`testname'" "pairs or scores differ from matchit"
    else test_pass "`testname'"
    quietly use `data', clear
end

* reclink and cfuzzyjoin link: the same return code, variables (order,
* types, formats, labels, characteristics) and observations. The data are
* left as they were.
capture program drop _cfj_lpar
program define _cfj_lpar
    syntax anything(name=vars), using(string) testname(string) opts(string asis) ///
        idm(name) idu(name)
    tempfile data ref
    quietly save `data'
    capture reclink `vars' using `"`using'"', idm(`idm') idu(`idu') `opts'
    local rc1 = _rc
    if !`rc1' {
        _cfj_describe
        local d1 `"`r(desc)'"'
        sort `idm' `idu'
        quietly save `ref'
    }
    quietly use `data', clear
    capture cfuzzyjoin link `vars' using `"`using'"', idm(`idm') idu(`idu') `opts'
    local rc2 = _rc
    if `rc1' != `rc2' {
        test_fail "`testname'" "reclink r(`rc1'), cfuzzyjoin r(`rc2')"
        quietly use `data', clear
        exit
    }
    if `rc1' {
        test_pass "`testname'"
        quietly use `data', clear
        exit
    }
    _cfj_describe
    local d2 `"`r(desc)'"'
    if `"`d1'"' != `"`d2'"' {
        test_fail "`testname'" `"variables differ: [`d1'] [`d2']"'
        quietly use `data', clear
        exit
    }
    sort `idm' `idu'
    capture cf _all using `ref'
    if _rc test_fail "`testname'" "observations differ from reclink"
    else test_pass "`testname'"
    quietly use `data', clear
end
