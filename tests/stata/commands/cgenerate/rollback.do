do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/rollback_helpers.do"
set seed 61822

* A failure after the new variable exists, inside the plugin (after it has
* written every row) or as Break would stop the call, leaves the data as
* they were: no new variable, the same values, sort order and c(changed).
* cgenerate has no snapshot or fast option, so only the default mode runs.
clear
quietly set obs 3000
quietly gen double x = rnormal()
quietly gen long g = ceil(_n / 25)
quietly gen str12 s = "id" + string(_n)
label define glbl 1 "one"
label values g glbl
sort g
global CTOOLS_cgenerate_route c
foreach fault in write break {
    foreach stmt in "y = x * 2 + 1" "double y = sum(x) if x > 0" "byte y:glbl = x > 0, before(x)" `"y = s + "!""' `"str4 y = upper(s), after(g)"' `"y = s == "id7""' {
        _ctools_rb_case, cmd(cgenerate `stmt') global(CTOOLS_cgenerate_fault) ///
            fault(`fault') rc(`=cond("`fault'" == "write", 459, 1)') modes(default) ///
            testname("`fault': `stmt'")
    }
    _ctools_rb_case, cmd(by g: cgenerate y = x[_n-1]) global(CTOOLS_cgenerate_fault) ///
        fault(`fault') rc(`=cond("`fault'" == "write", 459, 1)') modes(default) ///
        testname("`fault': by g: y = x[_n-1]")
}
global CTOOLS_cgenerate_route

* The plugin keeps no values after a failed store: the next call starts clean.
global CTOOLS_cgenerate_route c
global CTOOLS_cgenerate_fault write
capture cgenerate y = s + "?"
local rc = _rc
global CTOOLS_cgenerate_fault
capture noisily {
    assert `rc' == 459
    confirm new variable y
    cgenerate y = s + "?"
    assert y == s + "?"
}
local rc = _rc
global CTOOLS_cgenerate_route
if `rc' test_fail "a failed store frees the kept values" "r(`rc')"
else test_pass "a failed store frees the kept values"

* A dataset with observations and no variables. Stata discards the
* observations, the data label, notes and characteristics along with the last
* variable, and cgenerate dropped the variable it had made whenever the plugin
* refused a statement or failed: generate then ran on 0 observations and the
* call returned 0.
capture program drop _cg_novars
program define _cg_novars
    clear
    quietly set obs 3000
    label data `"label with "quotes""'
    char _dta[one] "1"
    char _dta[two] `"a "quoted" value"'
    note: first note
    note: second note
end
global CTOOLS_cgenerate_route c

* The plugin refuses these after the variable exists: generate's result,
* return code and random-number state
foreach stmt in "double y = runiform() if runiform() < .5" "double y = _n if sum(_n) > 5" ///
    "y = rnormal(sum(1), 1)" "double y = sum(sum(_n))" "y = runiform(1)" {
    foreach cmd in generate cgenerate {
        _cg_novars
        set seed 7788
        capture `cmd' `stmt'
        local rc_`cmd' = _rc
        local rng_`cmd' `"`c(rngstate)'"'
        local chars_`cmd' : char _dta[]
        _ctools_rb_state
        local state_`cmd' `"`r(state)'"'
    }
    mata: st_local("same", strofreal(st_local("state_generate") == st_local("state_cgenerate")))
    if `rc_generate' == `rc_cgenerate' & _N == 3000 & `same' & ///
        "`chars_generate'" == "`chars_cgenerate'" & `"`rng_generate'"' == `"`rng_cgenerate'"' {
        test_pass "no variables, refused: `stmt'"
    }
    else test_fail "no variables, refused: `stmt'" ///
        "r(`rc_cgenerate') for r(`rc_generate'), _N = `=_N', same state: `same'"
}

* A failure after the variable exists leaves the dataset as it was
foreach fault in write break {
    foreach stmt in "y = _n * 2" "double y = rnormal()" `"y = "a" + "b""' {
        _cg_novars
        local chars : char _dta[]
        _ctools_rb_state
        local before `"`r(state)'"'
        local rng `"`c(rngstate)'"'
        global CTOOLS_cgenerate_fault `fault'
        capture cgenerate `stmt'
        local rc = _rc
        global CTOOLS_cgenerate_fault
        local chars_now : char _dta[]
        _ctools_rb_state
        local after `"`r(state)'"'
        mata: st_local("same", strofreal(st_local("before") == st_local("after")))
        if `rc' == cond("`fault'" == "write", 459, 1) & `same' & ///
            "`chars'" == "`chars_now'" & `"`rng'"' == `"`c(rngstate)'"' {
            test_pass "no variables, `fault': `stmt'"
        }
        else test_fail "no variables, `fault': `stmt'" "r(`rc'), _N = `=_N', same state: `same'"
    }
}

* e(sample) can be all there is: posting it turns the only variable into a
* hidden one, which is lost with the last variable too
clear
quietly set obs 3000
generate byte touse = _n <= 1200
ereturn post, esample(touse)
capture noisily {
    cgenerate double y = _n if sum(_n) > 5
    assert _N == 3000 & y == _n if _n > 2
    count if e(sample)
    assert r(N) == 1200
}
if _rc test_fail "no variables but e(sample)" "r(`=_rc')"
else test_pass "no variables but e(sample)"
global CTOOLS_cgenerate_route

print_summary "cgenerate rollback"
global CTOOLS_TEST_COMPLETE "checks"
