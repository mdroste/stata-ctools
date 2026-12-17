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

print_summary "cgenerate rollback"
global CTOOLS_TEST_COMPLETE "checks"
