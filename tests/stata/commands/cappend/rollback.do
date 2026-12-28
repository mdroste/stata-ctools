* A cappend that fails or is interrupted after it has started changing the
* data leaves the master exactly as it was, without a snapshot of the data
* (the default), with option snapshot, and changed with option fast
* (_ctools_rb_case). The validation hook $CTOOLS_cappend_fault fails the call
* at each step: after the generate() marker (gen), after the variables
* append would widen are widened (widen), after the template's append
* (schema), after set obs (setobs), inside the plugin after half of
* the observations are written (store, as on memory: r(920)), after a file
* that goes to append (native) and after the last file (post).
do "tests/stata/lib/validate_setup.do"
do "tests/stata/lib/rollback_helpers.do"
set seed 20261216

tempfile u u2 ustrl master
quietly {
    * a file that promotes, adds variables, labels, notes and characteristics
    clear
    set obs 4000
    gen double x = runiform()
    gen str20 s = "using " + string(_n)
    gen long n = _n
    gen byte lab = mod(_n, 3)
    label define lu 0 "zero" 1 "one" 2 "two"
    label values lab lu
    label variable n "new in the file"
    note: a note of the file
    note x: a note on x
    char x[from] "the file"
    char _dta[from] "the file"
    save `u', replace
    * a second file with different promotions
    clear
    set obs 300
    gen float y = _n
    gen str30 s = "second"
    save `u2', replace
    * a file with a strL (it goes to append)
    clear
    set obs 200
    gen strL big = "a strL value " + string(_n)
    gen double x = -_n
    save `ustrl', replace
    * the master: labels, notes, characteristics, a data label, a sort order
    * (the strL first: the variables after the first one to widen are
    * copied, and a strL among them leaves the widening to the template)
    clear
    set obs 500
    gen strL mbig = "master strL " + string(_n)
    gen byte x = mod(_n, 100)
    gen str3 s = "m"
    gen int y = _n
    label define lm 1 "master one"
    label values x lm
    label variable x "the master's x"
    label data "the master"
    note: a master note
    note x: master note on x
    char x[mine] "master char"
    char _dta[mine] "master data char"
    sort y
    save `master', replace
}

* (the hook keeps these small files on the plugin)
global CTOOLS_cappend_route any
foreach fault in gen widen schema setobs store post {
    local rc = cond("`fault'" == "store", 920, 1)
    _ctools_rb_case, cmd(cappend using `u' `u2', generate(src)) ///
        global(CTOOLS_cappend_fault) fault(`fault') rc(`rc') testname("`fault'")
}
foreach fault in widen schema setobs store post {
    local rc = cond("`fault'" == "store", 920, 1)
    _ctools_rb_case, cmd(cappend using `u2' `u', nonotes) ///
        global(CTOOLS_cappend_fault) fault(`fault') rc(`rc') testname("`fault', no generate()")
}
foreach fault in native post {
    _ctools_rb_case, cmd(cappend using `ustrl' `u', force) ///
        global(CTOOLS_cappend_fault) fault(`fault') rc(1) testname("`fault', a file with a strL")
}
* Retain the metadata-bearing fixture to exercise repeated templates.
tempfile usame
quietly {
    use `master', clear
    keep in 1/200
    drop mbig
    replace y = -y
    save `usame', replace
}
foreach fault in gen schema setobs store post {
    local rc = cond("`fault'" == "store", 920, 1)
    _ctools_rb_case, cmd(cappend using `usame' `usame' `usame', generate(src)) ///
        global(CTOOLS_cappend_fault) fault(`fault') rc(`rc') testname("`fault', files with metadata")
}
foreach fault in schema setobs store {
    local rc = cond("`fault'" == "store", 920, 1)
    _ctools_rb_case, cmd(cappend using `usame' `usame' `u' `usame', nonotes) ///
        global(CTOOLS_cappend_fault) fault(`fault') rc(`rc') ///
        testname("`fault', files with metadata before a template")
}
* Fresh files without the master's notes and characteristics take the
* same-schema route. The batch is allocated and written in one call.
tempfile queued
quietly {
    clear
    set obs 200
    gen byte x = mod(_n, 100)
    gen str3 s = "u"
    gen int y = -_n
    save `queued'
    use `master', clear
}
global CTOOLS_cappend_route same
foreach fault in setobs store post {
    local rc = cond("`fault'" == "store", 920, 1)
    _ctools_rb_case, cmd(cappend using `queued' `queued' `queued', generate(src)) ///
        global(CTOOLS_cappend_fault) fault(`fault') rc(`rc') testname("`fault', queued same-schema files")
}
global CTOOLS_cappend_route any
foreach fault in setobs store batch_schema {
    local rc = cond("`fault'" == "store", 920, 1)
    _ctools_rb_case, cmd(cappend using `queued' `queued' `u' `queued', nonotes) ///
        global(CTOOLS_cappend_fault) fault(`fault') rc(`rc') ///
        testname("`fault', two queued files before a template")
}
* the template widens when a strL follows the first variable to widen
quietly {
    use `master', clear
    order mbig, last
    save `master', replace
}
foreach fault in schema store {
    local rc = cond("`fault'" == "store", 920, 1)
    _ctools_rb_case, cmd(cappend using `u' `u2', generate(src)) ///
        global(CTOOLS_cappend_fault) fault(`fault') rc(`rc') testname("`fault', the template widens")
}

global CTOOLS_cappend_route

* an error of append's own checks after the first change (the template's
* append rejects keep()) leaves the master as it was and nothing behind
quietly use `master', clear
capture cappend using `u' `u2', keep(nosuch) force
local rc = _rc
local left : all globals "CTOOLS_u_cappend*"
capture cf _all using `master', all
if `rc' == 111 & !_rc & "`left'" == "" test_pass "error of append's checks"
else test_fail "error of append's checks" "r(`rc'), cf r(`=_rc'), globals `left'"

print_summary "cappend rollback"
global CTOOLS_TEST_COMPLETE "checks"
